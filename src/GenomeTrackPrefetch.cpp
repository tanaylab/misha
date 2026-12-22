/*
 * GenomeTrackPrefetch.cpp
 *
 * gtrack.prefetch: reads the files of tracks into the page cache, in large reads by several threads
 * (as PyMisha's gtrack_prefetch).
 */

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <system_error>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <unordered_map>
#include <vector>

#include "port.h"

#include "GenomeTrack.h"
#include "GIntervalsFetcher1D.h"
#include "GIntervalsFetcher2D.h"
#include "TrackIndex.h"
#include "TrackIndex2D.h"
#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

namespace {

// the size of a read, and of the buffer of a thread
const uint64_t PREFETCH_CHUNK = 4 << 20;
const uint64_t PREFETCH_BUF = 256 << 10;

struct Range {
	uint64_t start;
	uint64_t end;
};

// What a part of a track file holds: a chromosome (chromid2 == -1) or a chromosome pair
struct Part {
	string   path;
	uint64_t offset;
	uint64_t length;
	int      chromid1;
	int      chromid2;
};

// The intervals of the scope: the starts and ends on each chromosome (both sides of 2D
// intervals), and the chromosome pairs of 2D intervals
struct Scope {
	unordered_map<int, vector<Range>> by_chrom;
	set<pair<int, int>>               pairs;
	bool                              is_2d{false};
};

uint64_t file_size(const string &path)
{
	struct stat st;
	if (stat(path.c_str(), &st))
		verror("Failed to read %s: %s", path.c_str(), strerror(errno));
	return st.st_size;
}

// The 4-byte bin size at the start of a Dense track's data
uint32_t read_bin_size(const string &path, uint64_t offset)
{
	int fd = open(path.c_str(), O_RDONLY);
	if (fd < 0)
		verror("Failed to read %s: %s", path.c_str(), strerror(errno));
	uint32_t bin_size = 0;
	ssize_t n = pread(fd, &bin_size, sizeof(bin_size), offset);
	close(fd);
	if (n != (ssize_t)sizeof(bin_size) || !bin_size)
		verror("Invalid format of a dense track file %s", path.c_str());
	return bin_size;
}

// The parts of the files of the track at dir: its data of each chromosome (pair), and its index
void track_parts(IntervUtils &iu, const string &dir, bool &is_2d, bool &is_dense, vector<Part> &parts, vector<Part> &whole)
{
	const GenomeTrack::ChromFiles &files = iu.get_chrom_files(dir);
	GenomeTrack::Type type = GenomeTrack::get_type(files);
	is_2d = GenomeTrack::is_2d(type);
	is_dense = type == GenomeTrack::FIXED_BIN;
	const GenomeChromKey &chromkey = iu.get_chromkey();
	const int num_chroms = (int)chromkey.get_num_chroms();
	const string idx_path = dir + "/track.idx";
	struct stat st;

	if (!stat(idx_path.c_str(), &st)) {
		const string dat_path = dir + "/track.dat";
		whole.push_back({ idx_path, 0, (uint64_t)st.st_size, -1, -1 });
		if (is_2d) {
			auto index = TrackIndex2D::get_track_index_2d(dir);
			if (!index)
				verror("Failed to read the index of %s", dir.c_str());
			for (const Track2DPairEntry &e : index->entries()) {
				if (e.length && (int)e.chrom1_id < num_chroms && (int)e.chrom2_id < num_chroms)
					parts.push_back({ dat_path, e.offset, e.length, (int)e.chrom1_id, (int)e.chrom2_id });
			}
		} else {
			auto index = GenomeTrack::get_track_index(dir);
			if (!index)
				verror("Failed to read the index of %s", dir.c_str());
			for (const TrackContigEntry &e : index->get_all_entries()) {
				if (e.length && (int)e.chrom_id < num_chroms)
					parts.push_back({ dat_path, e.offset, e.length, (int)e.chrom_id, -1 });
			}
		}
		return;
	}

	if (is_2d) {
		for (const auto &p : files.chrom_pairs()) {
			string path = files.path(p.first, p.second);
			parts.push_back({ path, 0, file_size(path), p.first, p.second });
		}
	} else {
		for (int chromid : files.chromids()) {
			string path = files.path(chromid);
			parts.push_back({ path, 0, file_size(path), chromid, -1 });
		}
	}
}

bool wanted(const Scope *scope, const Part &part)
{
	if (!scope)
		return true;
	if (part.chromid2 >= 0 && scope->is_2d)
		return scope->pairs.count(make_pair(part.chromid1, part.chromid2)) > 0;
	return scope->by_chrom.count(part.chromid1) && (part.chromid2 < 0 || scope->by_chrom.count(part.chromid2));
}

}  // namespace

extern "C" {

// The files of the tracks at _dirs (or their parts that _intervals touch) read with _threads threads;
// returns the number of bytes read
SEXP gtrack_prefetch(SEXP _dirs, SEXP _intervals, SEXP _threads, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_dirs))
			verror("Track directories argument must be a vector of strings");
		if (!Rf_isInteger(_threads) || Rf_length(_threads) != 1 || INTEGER(_threads)[0] < 1)
			verror("threads must be a positive integer");
		const unsigned num_threads = INTEGER(_threads)[0];

		IntervUtils iu(_envir);

		unique_ptr<Scope> scope;
		if (!Rf_isNull(_intervals)) {
			scope.reset(new Scope());
			GIntervalsFetcher1D *intervals1d = NULL;
			GIntervalsFetcher2D *intervals2d = NULL;
			iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
			unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
			unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
			if (intervals1d) {
				for (intervals1d->begin_iter(); !intervals1d->isend(); intervals1d->next()) {
					const GInterval &i = intervals1d->cur_interval();
					scope->by_chrom[i.chromid].push_back({ (uint64_t)i.start, (uint64_t)i.end });
				}
			}
			if (intervals2d) {
				for (intervals2d->begin_iter(); !intervals2d->isend(); intervals2d->next()) {
					const GInterval2D &i = intervals2d->cur_interval();
					scope->is_2d = true;
					scope->by_chrom[i.chromid1()].push_back({ (uint64_t)i.start1(), (uint64_t)i.end1() });
					scope->by_chrom[i.chromid2()].push_back({ (uint64_t)i.start2(), (uint64_t)i.end2() });
					scope->pairs.insert(make_pair(i.chromid1(), i.chromid2()));
				}
			}
		}

		// the ranges to read of each file
		map<string, vector<Range>> ranges;
		for (int itrack = 0; itrack < Rf_length(_dirs); ++itrack) {
			const string dir = CHAR(STRING_ELT(_dirs, itrack));
			bool is_2d, is_dense;
			vector<Part> parts, whole;

			track_parts(iu, dir, is_2d, is_dense, parts, whole);
			for (const Part &w : whole)
				ranges[w.path].push_back({ w.offset, w.offset + w.length });

			for (const Part &part : parts) {
				if (!wanted(scope.get(), part))
					continue;
				if (!scope || !is_dense || is_2d) {
					ranges[part.path].push_back({ part.offset, part.offset + part.length });
					continue;
				}
				// A Dense track: a 4-byte header (the bin size), then a float per bin. The bins of the
				// intervals, rounded out to reads of PREFETCH_CHUNK bytes.
				const uint64_t bin_size = read_bin_size(part.path, part.offset);
				const uint64_t num_bins = part.length >= 4 ? (part.length - 4) / 4 : 0;
				const uint64_t data = part.offset + 4;
				for (const Range &r : scope->by_chrom[part.chromid1]) {
					uint64_t lo = data + 4 * min(r.start / bin_size, num_bins);
					uint64_t hi = data + 4 * min((r.end + bin_size - 1) / bin_size, num_bins);
					lo = max(lo / PREFETCH_CHUNK * PREFETCH_CHUNK, part.offset);
					hi = min((hi + PREFETCH_CHUNK - 1) / PREFETCH_CHUNK * PREFETCH_CHUNK, part.offset + part.length);
					if (hi > lo)
						ranges[part.path].push_back({ lo, hi });
				}
			}
		}

		// merged where they overlap or touch, and cut into reads of at most PREFETCH_CHUNK bytes
		struct Task {
			const string *path;
			uint64_t      offset;
			uint64_t      length;
		};
		vector<Task> tasks;
		uint64_t total = 0;
		for (auto &f : ranges) {
			vector<Range> &spans = f.second;
			sort(spans.begin(), spans.end(), [](const Range &a, const Range &b) { return a.start < b.start; });
			vector<Range> merged;
			for (const Range &s : spans) {
				if (s.end <= s.start)
					continue;
				if (!merged.empty() && s.start <= merged.back().end)
					merged.back().end = max(merged.back().end, s.end);
				else
					merged.push_back(s);
			}
			for (const Range &m : merged) {
				for (uint64_t o = m.start; o < m.end; o += PREFETCH_CHUNK) {
					tasks.push_back({ &f.first, o, min(PREFETCH_CHUNK, m.end - o) });
					total += tasks.back().length;
				}
			}
		}

		// (allocated through misha, inside the RdbInitializer scope)
		SEXP answer = rprotect_ptr(RSaneAllocVector(REALSXP, 1));
		REAL(answer)[0] = 0;
		if (tasks.empty())
			return answer;

		// The threads take the reads in order; they touch no R object. The calling thread reports the
		// progress and checks for an interrupt, which stops them.
		atomic<size_t> next_task(0);
		atomic<uint64_t> done(0);
		atomic<bool> stop(false);
		string error;
		std::mutex error_mutex;

		auto worker = [&]() {
			vector<char> buf(PREFETCH_BUF);
			for (size_t t; !stop && (t = next_task++) < tasks.size(); ) {
				const Task &task = tasks[t];
				int fd = open(task.path->c_str(), O_RDONLY);
				if (fd < 0) {
					std::lock_guard<std::mutex> lock(error_mutex);
					if (error.empty())
						error = "Failed to read " + *task.path + ": " + strerror(errno);
					stop = true;
					break;
				}
				for (uint64_t left = task.length, off = task.offset; left && !stop; ) {
					ssize_t n = pread(fd, buf.data(), min(left, (uint64_t)buf.size()), off);
					if (n < 0) {
						if (errno == EINTR)
							continue;
						int err = errno;
						std::lock_guard<std::mutex> lock(error_mutex);
						if (error.empty())
							error = "Failed to read " + *task.path + ": " + strerror(err);
						stop = true;
						break;
					}
					if (!n)
						break;
					left -= n;
					off += n;
					done += n;
				}
				close(fd);
			}
		};

		vector<thread> threads;
		struct Joiner {
			vector<thread> &threads;
			atomic<bool> &stop;
			~Joiner()
			{
				stop = true;
				for (thread &t : threads) {
					if (t.joinable())
						t.join();
				}
			}
		} joiner{ threads, stop };

		// as many as the system starts (a limit of processes or threads on a shared machine)
		for (unsigned i = 0; i < min((size_t)num_threads, tasks.size()); ++i) {
			try {
				threads.emplace_back(worker);
			} catch (const std::system_error &) {
				if (threads.empty())
					verror("Failed to start a thread to read the track files");
				break;
			}
		}

		Progress_reporter progress;
		progress.init(total, PREFETCH_CHUNK);
		uint64_t reported = 0;
		for (;;) {
			bool running = next_task < tasks.size() && !stop;
			if (!running) {
				for (thread &t : threads)
					t.join();
			} else
				std::this_thread::sleep_for(std::chrono::milliseconds(50));
			uint64_t d = done;
			progress.report(d - reported);
			reported = d;
			if (!running)
				break;
			check_interrupt();
		}
		progress.report_last();

		if (!error.empty())
			verror("%s", error.c_str());

		REAL(answer)[0] = (double)done;
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}
