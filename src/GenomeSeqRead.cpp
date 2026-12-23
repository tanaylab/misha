#include <cstdint>
#include <cstring>
#include <ctime>
#include "GIntervalsBigSet1D.h"
#include "GenomeSeqFetch.h"
#include "GenomeIndex.h"
#include "ReadAhead.h"
#include "rdbinterval.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

// Cost of one interval expressed in "range" units so it can be summed with interval lengths:
// a seek plus BufferedFile's 128 KB read-ahead window (see BufferedFile::read). On a cold page
// cache that dominates no matter how few bases were asked for, so balancing kids by bases alone
// would badly skew a many-small-intervals workload.
static const uint64_t SEQ_INTERVAL_OVERHEAD = 131072;

// Whether distributing pays depends almost entirely on whether the pages are already cached: a
// cold read costs milliseconds, a cached one well under a microsecond, and forking a process
// costs ~10 ms. That is a four-orders-of-magnitude spread, so no static interval count can
// decide it -- instead the first few intervals are read serially and timed.
static const uint64_t SEQ_PROBE_INTERVALS = 16;
static const uint64_t SEQ_MIN_INTERVALS4MT = 500;    // below this even a cold read cannot repay a fork
static const double   SEQ_PROBE_MIN_USEC = 100.;     // per interval, above which we are I/O bound
static const double   SEQ_MIN_USEC4PROCESS = 100000.;  // give each kid ~10x the cost of forking it
// An upper bound on what a read served from the page cache costs per byte (measured 0.2-0.35 ns;
// 1.8-3.2 ns from a cold NFS): the probe counts only the time beyond it, so a long interval read
// from the cache does not look I/O bound.
static const double   SEQ_CACHED_USEC_PER_BYTE = 0.001;

// One shared-memory record: [uint64 original row index][uint64 sequence length][length bytes]
static const uint64_t SEQ_REC_HEADER = 2 * sizeof(uint64_t);

// Reads are served out of BufferedFile's read-ahead window, so the unit of I/O cost is a window
// miss, not an interval: 5000 tiled 200 bp intervals over 1 Mb touch 8 windows, not 5000. Counting
// the windows a (sorted) interval range spans lets the probe below extrapolate by window instead of
// by interval. Timing per interval and scaling by interval count overestimates a clustered set by
// however many intervals share a window - measured 4.9x SLOWER than sequential on a cold tiled scan
// before this was accounted for.
static uint64_t count_readahead_windows(GIntervals::const_iterator ibegin, GIntervals::const_iterator iend)
{
	uint64_t windows = 0;
	int last_chromid = -1;
	int64_t last_window = -1;

	for (GIntervals::const_iterator iinterv = ibegin; iinterv != iend; ++iinterv) {
		int64_t first = iinterv->start / (int64_t)SEQ_INTERVAL_OVERHEAD;
		int64_t last = max(iinterv->end - 1, iinterv->start) / (int64_t)SEQ_INTERVAL_OVERHEAD;

		if (iinterv->chromid != last_chromid) {
			windows += last - first + 1;
			last_chromid = iinterv->chromid;
			last_window = last;
		} else {
			// intervals are sorted, so only the part past the previous interval is a fresh miss
			int64_t from = max(first, last_window + 1);

			if (last >= from)
				windows += last - from + 1;
			if (last > last_window)
				last_window = last;
		}
	}

	return windows;
}

// Reads the sequences of intervals, from where its iteration stands to its end, the first skip of
// them left out, a part at a time: the intervals of a part, of about ReadAhead::buffer_bytes() of
// sequence and at most SEQ_PART_INTERVALS of them, are asked for ahead
// (GenomeSeqFetch::ask_read_ahead) and then read in their order. f(interval, buf) gets each one.
static const size_t SEQ_PART_INTERVALS = 65536;

template <class F>
static void read_in_parts(GIntervalsFetcher1D &intervals, uint64_t skip, GenomeSeqFetch &seqfetch,
						  const GenomeChromKey &chromkey, vector<char> &buf, F &&f)
{
	const uint64_t part_bytes = ReadAhead::buffer_bytes();
	vector<GInterval> part;

	while (!intervals.isend()) {
		part.clear();
		uint64_t bytes = 0;
		for (; !intervals.isend() && part.size() < SEQ_PART_INTERVALS && (part.empty() || bytes < part_bytes); intervals.next()) {
			if (skip) {
				--skip;
				continue;
			}
			part.push_back(intervals.cur_interval());
			bytes += (uint64_t)max<int64_t>(0, part.back().end - part.back().start);
		}

		uint64_t budget = part_bytes;
		seqfetch.ask_read_ahead(part.data(), part.size(), chromkey, budget);
		for (const GInterval &interval : part) {
			seqfetch.read_interval(interval, chromkey, buf);
			f(interval, buf);
		}
	}
}

// gseq.extract.probe.usec overrides SEQ_PROBE_MIN_USEC: 0 always distributes (which is how the
// tests reach the parallel path on a cached example genome), a huge value never does.
static double get_probe_min_usec()
{
	SEXP opt = Rf_GetOption1(Rf_install("gseq.extract.probe.usec"));

	if (Rf_isReal(opt) && Rf_length(opt) == 1 && !ISNAN(REAL(opt)[0]))
		return REAL(opt)[0];
	if (Rf_isInteger(opt) && Rf_length(opt) == 1 && INTEGER(opt)[0] != NA_INTEGER)
		return (double)INTEGER(opt)[0];
	return SEQ_PROBE_MIN_USEC;
}

extern "C" {

SEXP gseqread(SEXP _intervals, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		iu.set_record_func("gseq.extract");
		GIntervalsFetcher1D *intervals = NULL;
		iu.convert_rintervs(_intervals, &intervals, NULL);
		unique_ptr<GIntervalsFetcher1D> intervals_guard(intervals);
		intervals->sort();

		uint64_t num_intervs = intervals->size();
		if (!num_intervs)
			return R_NilValue;

		// The strings of the sequences: the object of each, its place in the vector and the terminating zero,
		// rounded up as R allocates them. Measured: 95 bytes a sequence of 20 bases.
		auto seqs_bytes = [num_intervs](uint64_t num_bases) { return num_bases + num_intervs * 80; };
		uint64_t max_total_seqlen = 0;

		SEXP answer;
		rprotect(answer = RSaneAllocVector(STRSXP, num_intervs));

		string seqdir = string(rdb::get_groot(_envir)) + "/seq";
		GenomeSeqFetch seqfetch;
		seqfetch.set_seqdir(seqdir);

		vector<char> buf;
		// Reserve based on a heuristic: start with 256KB and grow as needed
		buf.reserve(262144);

		uint64_t seqlen = 0;
		uint64_t num_probed = 0;
		int num_kids = 0;

		// Only in-memory interval sets are distributed; big sets stay on the serial path.
		GIntervals *plain_intervals = dynamic_cast<GIntervals *>(intervals);

		// The size of the whole result, checked before any read on either path: a sequence is never
		// longer than its interval. (Read up to the limit first, the call took seconds to fail and
		// named the size read so far.)
		if (plain_intervals) {
			uint64_t max_seqlen = 0, max_interv_len = 0;
			for (GIntervals::const_iterator iinterv = plain_intervals->begin(); iinterv != plain_intervals->end(); ++iinterv) {
				max_seqlen += (uint64_t)iinterv->range();
				max_interv_len = max(max_interv_len, (uint64_t)iinterv->range());
			}
			iu.verify_max_data_size(max_seqlen, "Result sequence");
			max_total_seqlen = max_seqlen;
			iu.verify_memory_now("gseq.extract", num_intervs, (seqs_bytes(max_seqlen) + max_interv_len) / num_intervs, "sequences");
		} else
			// a base in the sequence read and in its string
			iu.set_record_bytes("gseq.extract", 2, "bases", 1);

		// A kid must not fork again: the nested distribute_task would find the outer job's shared
		// memory already mapped and reuse its record size and offsets.
		if (iu.get_multitasking() && !RdbInitializer::is_kid() &&
			plain_intervals && num_intervs >= SEQ_MIN_INTERVALS4MT) {
			struct timespec read_start, read_end;
			double read_usec = 0.;

			// The probed sequences are kept, so a probe that decides against forking costs nothing.
			// Only the reads are timed: the strings are made here, in one process, either way.
			num_probed = min(num_intervs, SEQ_PROBE_INTERVALS);

			for (uint64_t i = 0; i < num_probed; ++i) {
				const GInterval &interval = (*plain_intervals)[i];

				clock_gettime(CLOCK_REALTIME, &read_start);
				seqfetch.read_interval(interval, iu.get_chromkey(), buf);
				clock_gettime(CLOCK_REALTIME, &read_end);
				// CLOCK_REALTIME to match the rest of misha (macOS builds shim it); a backwards NTP
				// step would only cost us one missed chance to distribute, so clamp and move on.
				read_usec += max(0., (read_end.tv_sec - read_start.tv_sec) * 1000000. +
										 (read_end.tv_nsec - read_start.tv_nsec) / 1000.);
				seqlen += buf.size();
				SET_STRING_ELT(answer, iu.get_orig_interv_idx(interval),
							   RSaneMkCharLenCE(buf.empty() ? "" : &buf[0], (int)buf.size(), CE_NATIVE));
			}

			iu.verify_max_data_size(seqlen, "Result sequence");

			// The time beyond what reading the same bytes from the page cache costs: the I/O
			// waits that distributing overlaps. A cached read costs per byte, not per interval,
			// so without this a long interval (~0.5 Mb) crosses the threshold even from the cache.
			double probe_usec = max(0., read_usec - SEQ_CACHED_USEC_PER_BYTE * (double)seqlen);

			// Cost per read-ahead window, extrapolated over the windows the whole set spans, then
			// amortised back over the intervals. A clustered set has far fewer windows than
			// intervals and so lands below the threshold, which is what keeps it sequential.
			uint64_t probe_windows = count_readahead_windows(plain_intervals->begin(),
															 plain_intervals->begin() + num_probed);
			uint64_t total_windows = count_readahead_windows(plain_intervals->begin(),
															 plain_intervals->end());
			double usec_per_interv = probe_usec / (double)max<uint64_t>(1, probe_windows) *
									 (double)total_windows / (double)num_intervs;

			double probe_min_usec = get_probe_min_usec();

			// In several processes the sequences are also in the kids' memory, whose vectors double as they grow,
			// and in the shared memory: where there is no place for those, one process reads them.
			const bool fits_shared = !iu.memory_budget() ||
				2 * (max_total_seqlen + num_intervs * SEQ_REC_HEADER) + seqs_bytes(max_total_seqlen) <= iu.memory_budget();

			if (usec_per_interv >= probe_min_usec && fits_shared) {
				// A zero threshold means "always distribute"; otherwise scale the number of kids to
				// the measured cost so each one gets meaningfully more work than forking it costs.
				double kids_by_cost = usec_per_interv * num_intervs / SEQ_MIN_USEC4PROCESS;
				uint64_t desired_kids = probe_min_usec > 0 ?
					(uint64_t)min(kids_by_cost, (double)MAX_KIDS) : (uint64_t)MAX_KIDS;

				num_kids = iu.prepare4multitasking_whole_intervals(plain_intervals->begin() + num_probed,
																   plain_intervals->end(),
																   SEQ_INTERVAL_OVERHEAD, desired_kids);
			}
		}

		if (num_kids > 1) {
			uint64_t num_distributed = num_intervs - num_probed;

			// A sequence is never longer than its interval, so this bounds the shared memory. (The
			// sequences themselves were checked against gmax.data.size above, before the per-record
			// headers, which would otherwise push an over-budget call past the limit only once the
			// kids have done all the I/O, with the generic shared-memory message.)
			uint64_t max_res_bytes = num_distributed * SEQ_REC_HEADER;
			for (GIntervals::const_iterator iinterv = plain_intervals->begin() + num_probed; iinterv != plain_intervals->end(); ++iinterv)
				max_res_bytes += (uint64_t)iinterv->range();

			// Shared memory big enough for the whole result may not be available even though the
			// sequential path would have coped; fall through to it rather than failing outright,
			// the same way gscreen/gextract retry without multitasking.
			bool do_child;
			try {
				do_child = iu.distribute_task(0, 1, rdb::MT_MODE_MMAP, max_res_bytes);
			} catch (TGLException &e) {
				// Only safe while nothing has been forked; the mmap happens before the first
				// launch_process(), so get_num_kids() is still 0. If that ever stops holding,
				// re-reading everything serially would race the orphaned children.
				if (!strstr(e.msg(), "Failed to allocate shared memory") || get_num_kids())
					throw;
				num_kids = 0;
				do_child = false;
			}

			if (num_kids > 1 && do_child) { // child
				GIntervalsFetcher1D *kid_intervals = iu.get_kid_intervals1d();
				uint64_t kid_num_intervs = kid_intervals->size();
				uint64_t num_read = 0;
				vector<char> packed;

				// The seqfetch above was opened before the fork, and forked processes SHARE the
				// file offset of an inherited descriptor -- concurrent seeks would hand a kid
				// another kid's bytes. Open our own.
				GenomeSeqFetch kid_seqfetch;
				kid_seqfetch.set_seqdir(seqdir);

				kid_intervals->begin_iter();
				read_in_parts(*kid_intervals, 0, kid_seqfetch, iu.get_chromkey(), buf, [&](const GInterval &interval, const vector<char> &seq) {
					uint64_t idx = iu.get_orig_interv_idx(interval);
					uint64_t len = seq.size();
					size_t offset = packed.size();

					packed.resize(offset + SEQ_REC_HEADER + len);
					memcpy(&packed[offset], &idx, sizeof(idx));
					memcpy(&packed[offset + sizeof(idx)], &len, sizeof(len));
					if (len)
						memcpy(&packed[offset + SEQ_REC_HEADER], &seq[0], len);

					if (++num_read % 128 == 0)
						update_progress((unsigned char)(100 * num_read / max<uint64_t>(1, kid_num_intervs)));

					check_interrupt();
				});

				void *res = allocate_res(packed.size());
				if (!packed.empty())
					memcpy(res, &packed[0], packed.size());

				rreturn(R_NilValue);
			}
		}

		if (num_kids > 1) {
			// parent: reassemble the kids' records into the original row order
			uint64_t num_distributed = num_intervs - num_probed;
			uint64_t num_unpacked = 0;

			for (int ikid = 0; ikid < get_num_kids(); ++ikid) {
				const char *ptr = (const char *)get_kid_res(ikid);
				const char *end = ptr + get_kid_res_size(ikid);

				while (ptr < end) {
					uint64_t idx, len;

					if ((uint64_t)(end - ptr) < SEQ_REC_HEADER)
						verror("Truncated sequence record from process %d", ikid);
					memcpy(&idx, ptr, sizeof(idx));
					memcpy(&len, ptr + sizeof(idx), sizeof(len));
					ptr += SEQ_REC_HEADER;

					if (idx >= num_intervs || (uint64_t)(end - ptr) < len)
						verror("Corrupted sequence record from process %d", ikid);

					SET_STRING_ELT(answer, idx, RSaneMkCharLenCE(ptr, (int)len, CE_NATIVE));
					ptr += len;
					++num_unpacked;
				}
			}

			if (num_unpacked != num_distributed)
				verror("Got sequences for %llu intervals out of %llu",
					   (unsigned long long)num_unpacked, (unsigned long long)num_distributed);

			return answer;
		}

		// the intervals the probe above read (and kept) are left out
		intervals->begin_iter();
		read_in_parts(*intervals, num_probed, seqfetch, iu.get_chromkey(), buf, [&](const GInterval &interval, const vector<char> &seq) {
			seqlen += seq.size();
			iu.verify_max_data_size(seqlen, "Result sequence");
			// Avoid strlen by constructing string with known length
			SET_STRING_ELT(answer, iu.get_orig_interv_idx(interval),
						   RSaneMkCharLenCE(seq.empty() ? "" : &seq[0], (int)seq.size(), CE_NATIVE));
			check_interrupt();
		});
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

// Validate genome index file (called during gdb.init)
// Throws error if index is corrupt or has checksum mismatch. Returns the contig names and lengths
// in chrom id order, list(name, length), for gsetroot() to match against chrom_sizes.txt.
SEXP gseq_validate_index(SEXP _seqdir, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_seqdir) || Rf_length(_seqdir) != 1)
			verror("seqdir argument must be a string");

		const char *seqdir = CHAR(STRING_ELT(_seqdir, 0));
		string idx_path = string(seqdir) + "/genome.idx";

		// Try to load index - will throw TGLException if corrupt
		GenomeIndex index;
		index.load(idx_path);

		const vector<ContigIndexEntry> &entries = index.get_all_entries();
		SEXP names = rprotect_ptr(RSaneAllocVector(STRSXP, entries.size()));
		SEXP lengths = rprotect_ptr(RSaneAllocVector(REALSXP, entries.size()));
		for (const ContigIndexEntry &entry : entries) {
			if (entry.chromid >= entries.size())
				verror("Chrom id %u in %s is out of range (%zu contigs)", entry.chromid, idx_path.c_str(), entries.size());
			SET_STRING_ELT(names, entry.chromid, RSaneMkChar(entry.name.c_str()));
			REAL(lengths)[entry.chromid] = (double)entry.length;
		}
		SEXP answer = rprotect_ptr(RSaneAllocVector(VECSXP, 2));
		SET_VECTOR_ELT(answer, 0, names);
		SET_VECTOR_ELT(answer, 1, lengths);
		SEXP answer_names = rprotect_ptr(RSaneAllocVector(STRSXP, 2));
		SET_STRING_ELT(answer_names, 0, RSaneMkChar("name"));
		SET_STRING_ELT(answer_names, 1, RSaneMkChar("length"));
		Rf_setAttrib(answer, R_NamesSymbol, answer_names);
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

}
