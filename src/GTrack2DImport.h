#ifndef GTRACK2DIMPORT_H_
#define GTRACK2DIMPORT_H_

#include <cstdint>
#include <functional>
#include <set>
#include <string>
#include <vector>

#include "rdbutils.h"
#include "UnknownChroms.h"

// Shared by gtrack_2d_import, gtrack_import_contacts and the import of cooler files (GTrack2DImportCool.cpp),
// whose stage 1 is in R (track-cool.R). They run in three stages:
//   1. read the input files and split the records into intermediate binary files, one per
//      chromosome pair and kid;
//   2. split each chromosome pair whose quad tree has several subtrees (see pair_num_subtrees)
//      into one file per subtree, so that its memory can be estimated by its largest subtree;
//   3. build the quad tree of each chromosome pair from its intermediate or subtree files.
// With multitasking on, stage 1 runs in kids that each read a contiguous block of the input files,
// and stages 2 and 3 in kids that each take the next chromosome pair, one pair at a time. A pair's
// intermediate files are read back in kid order, which is input file order, so every quad tree gets
// its records in the same order as a serial run and the track files come out byte-identical,
// whichever kid splits or builds the pair.

namespace rdb { class IntervUtils; }

struct PairFiles {
	int                      chromid1;
	int                      chromid2;
	int64_t                  size;   // total size of the intermediate files in bytes
	std::vector<std::string> files;  // intermediate files ordered by kid
};

// A record of an intermediate file of rectangles: the four coordinates and the value
const int64_t INTERVAL_RECORD_SIZE = 4 * sizeof(int64_t) + sizeof(float);

// Peak memory of building a quad tree of rectangles, in bytes per rectangle (see POINT_MEM in GTrack2DImport.cpp)
const uint64_t RECT_MEM = 104;

inline void write_interval(BufferedFile &f, int64_t start1, int64_t end1, int64_t start2, int64_t end2, float val)
{
	f.write(&start1, sizeof(start1));
	f.write(&end1, sizeof(end1));
	f.write(&start2, sizeof(start2));
	f.write(&end2, sizeof(end2));
	f.write(&val, sizeof(val));
	if (f.error())
		rdb::verror("Writing file %s: %s\n", f.file_name().c_str(), strerror(errno));
}

inline bool read_interval(BufferedFile &f, int64_t &start1, int64_t &end1, int64_t &start2, int64_t &end2, float &val)
{
	f.read(&start1, sizeof(start1));
	f.read(&end1, sizeof(end1));
	f.read(&start2, sizeof(start2));
	f.read(&end2, sizeof(end2));
	f.read(&val, sizeof(val));

	if (f.eof())
		return false;

	if (f.error())
		rdb::verror("Reading file %s: %s\n", f.file_name().c_str(), strerror(errno));

	return true;
}

// Calls f on every interval of the intermediate files, in order, and deletes each file once it is read
template <typename F>
void for_each_interval(const std::vector<std::string> &files, F f)
{
	int64_t start1, end1, start2, end2;
	float val;

	for (const std::string &fname : files) {
		BufferedFile file;

		if (file.open(fname.c_str(), "r"))
			rdb::verror("Opening an intermediate file %s: %s\n", fname.c_str(), strerror(errno));

		while (read_interval(file, start1, end1, start2, end2, val)) {
			f(start1, end1, start2, end2, val);
			rdb::check_interrupt();
		}
		file.close();
		unlink(fname.c_str());
	}
}

// Number of kids to split num_tasks tasks between: 1 when multitasking is off
int import_num_kids(const rdb::IntervUtils &iu, uint64_t num_tasks);

// Splits the input files into at most num_kids contiguous blocks balanced by size.
// Block k is files [bounds[k], bounds[k + 1]); the number of blocks is bounds.size() - 1.
std::vector<int> split_files(const std::vector<int64_t> &sizes, int num_kids);

// Intermediate file of a chromosome pair written by a kid in stage 1
std::string pair_file_name(const std::string &dirname, int chromid1, int chromid2, int kid);

// Collects the intermediate files that stage 1 left in dirname, ordered by chromosome pair
std::vector<PairFiles> list_pair_files(const std::string &dirname);

// The chromosomes that a kid of stage 1 met: the ids of the names it resolved, and the names it could not
// resolve. A kid hands them to the parent in a file (save), and the parent merges the files of all the kids
// (load_kid_chroms) to report them as the 1D importers do. The unresolved names are kept in order of
// appearance: the distinct names up to one more than UnknownChroms tracks, so that the merged UnknownChroms
// knows when names were left out, and every name that looks like a primary chromosome.
struct KidChroms {
	std::vector<char>        matched;  // by chromosome id
	std::set<std::string>    seen;
	std::vector<std::string> names;

	// Notes a chromosome name of the input and what it resolved to (a negative id if nothing)
	void note(int chromid, const std::string &chrom) {
		if (chromid < 0)
			record(chrom);
		else {
			if ((size_t)chromid >= matched.size())
				matched.resize(chromid + 1);
			matched[chromid] = 1;
		}
	}
	void record(const std::string &chrom);
	void save(const std::string &dirname, int kid) const;
};

// Merges what the kids of stage 1 saved into matched (chromosome ids) and unknown, and removes their files
void load_kid_chroms(const std::string &dirname, int num_kids, std::set<int> &matched, UnknownChroms &unknown);

// Number of distinct chromosomes in the chromosome pairs: those that got data
uint64_t pairs_num_chroms(const std::vector<PairFiles> &pairs);

// What the messages about unknown chromosomes call the input files: the file, or the first one and a count
std::string import_src_name(const std::vector<std::string> &files);

// Anonymous shared memory, zeroed, that forked kids inherit. Unmapped by the parent when it goes out of scope
// (a kid ends without unwinding).
struct SharedMem {
	void  *addr;
	size_t size;

	SharedMem(size_t _size);
	~SharedMem();
	SharedMem(const SharedMem &) = delete;
	SharedMem &operator=(const SharedMem &) = delete;
};

// Runs work(kid) for each kid - in forked kids when num_kids > 1, in this process otherwise -
// and returns the byte each work() returned. With throttle, a kid is suspended while the kids together
// use more than gmax.mem.usage (see RdbInitializer::report_alloc).
std::vector<char> run_kids(rdb::IntervUtils &iu, int num_kids, const std::function<char(int)> &work, bool throttle = true);

// Number of subtrees of the quad tree of a chromosome pair of num_records records: num_records / gmax.data.size
// rounded down to a power of 4, at least 1; under the memory limit of a job also as many as let the pair, of
// bytes_per_record bytes a record (see pair_mem), be built within half of gmax.mem.usage
int64_t pair_num_subtrees(const rdb::IntervUtils &iu, int64_t num_records, uint64_t bytes_per_record);

// Name of the file that holds the records of subtree isubtree of a chromosome pair (stage 2)
std::string subtree_file_name(const std::string &dirname, int chromid1, int chromid2, int64_t isubtree);

// Stage 2: runs split(pair) for every pair in num_kids kids (see run_kids), largest first, and returns what
// each call returned, in the order of pairs
std::vector<uint64_t> split_pairs(rdb::IntervUtils &iu, const std::vector<PairFiles> &pairs, int num_kids,
								  const std::function<uint64_t(const PairFiles &)> &split);

// Estimated peak memory in bytes of building a chromosome pair whose largest subtree holds num_records records,
// bytes_per_record each. The serializer holds one subtree at a time.
uint64_t pair_mem(uint64_t num_records, uint64_t bytes_per_record);

// Stage 3: runs build(pair) for every pair in num_kids kids (see run_kids). Each kid takes the next pair,
// largest first, and a pair starts only when its estimated memory mem[pair] fits into gmax.mem.usage
// together with the estimates of the pairs being built. A smaller pair that fits may start while a larger
// one waits. A pair whose estimate exceeds gmax.mem.usage is built alone.
// The throttle of run_kids is off here: it keeps one kid running and suspends the others, and if the kid
// it keeps is one waiting for memory, the suspended kids never resume.
void build_pairs(rdb::IntervUtils &iu, const std::vector<PairFiles> &pairs, const std::vector<uint64_t> &mem, int num_kids,
				 const std::function<void(const PairFiles &)> &build);

// Stages 2 and 3 of an import, each in an RdbInitializer of its own: splits the pairs of several subtrees, then
// builds the pairs. num_subtrees(pair), split(pair) and build(pair) are the import's (see split_pairs and
// build_pairs); record_size is the size of a record of the pairs' files, and bytes_per_record its memory estimate.
void split_and_build(SEXP envir, const std::vector<PairFiles> &pairs, int64_t record_size,
					 const std::function<int64_t(rdb::IntervUtils &, const PairFiles &)> &num_subtrees,
					 const std::function<uint64_t(rdb::IntervUtils &, const PairFiles &)> &split, uint64_t bytes_per_record,
					 const std::function<void(rdb::IntervUtils &, const PairFiles &)> &build);

#endif
