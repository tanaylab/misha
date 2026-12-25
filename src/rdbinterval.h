/*
 * rdbinterval.h
 *
 * Created on: Jun 3, 2010
 * Author: hoichman
 */

#ifndef RDBINTERVAL_H_
#define RDBINTERVAL_H_

#include <cassert>
#include <cstdint>
#include <inttypes.h>
#include <sys/types.h>

#include <vector>

using namespace std;

// Forward declare MultitaskingMode enum from rdb namespace
// (defined in rdbutils.h which includes this file)
namespace rdb {
	enum MultitaskingMode : int;
}

#include <list>
#include <memory>
#include <set>

#include "DiagonalBand.h"
#include "GenomeChromKey.h"
#include "GIntervals.h"
#include "GIntervals2D.h"
#include "TrackExpressionIterator.h"

#ifndef R_NO_REMAP
#  define R_NO_REMAP
#endif
#include <R.h>
#include <Rinternals.h>

// Undefine R macros that conflict with C++ standard library
#ifdef length
#undef length
#endif
#ifdef error
#undef error
#endif
#ifdef warning
#undef warning
#endif

#include "GenomeTrack.h"
#include "ConfigurationManager.h"
#include "DataFrameUtils.h"
#include "IntervalValidator.h"
#include "ChainIntervalConverter.h"
#include "IntervalConverter.h"

namespace rdb {

//------------------------------------- IntervalPval ----------------------------------------------

struct IntervalPval : public GInterval {
	enum { PVAL = GInterval::NUM_COLS, NUM_COLS };

	static const char *COL_NAMES[NUM_COLS];

	double     minpval;

	IntervalPval(int _chromid, int64_t _start, int64_t _end, char _strand, double _minpval) :
		GInterval(_chromid, _start, _end, _strand), minpval(_minpval) {}
};


//------------------------------------- ChainInterval ---------------------------------------------

struct ChainInterval : public GInterval {
	enum Errors { BAD_INTERVAL };
	enum { STRAND = GInterval::NUM_COLS, CHROM_SRC, START_SRC, END_SRC, STRAND_SRC, CHAIN_ID, SCORE, NUM_COLS };

	struct SrcCompare {
		bool operator()(const ChainInterval &obj1, const ChainInterval &obj2) const;
	};

	struct SetCompare {
		bool operator()(const ChainInterval &obj1, const ChainInterval &obj2) const;
	};

	bool operator<(const ChainInterval &interv) const {
		return chromid < interv.chromid || (chromid == interv.chromid && start < interv.start) || (chromid == interv.chromid && start == interv.start && end < interv.end);
	}

	static const char *COL_NAMES[NUM_COLS];

	int     chromid_src;
	int64_t start_src;
	int64_t end_src;
	int64_t strand_src;
	int64_t chain_id;     // Monotonically increasing ID for stable sorting
	double  score;        // Chain alignment score from header

	ChainInterval() : GInterval(), chromid_src(-1), start_src(-1), end_src(-1), strand_src(-1), chain_id(-1), score(0.0) {}

	ChainInterval(int _chromid, int64_t _start, int64_t _end, int _chromid_src, int64_t _start_src) :
		GInterval(_chromid, _start, _end, 0), chromid_src(_chromid_src), start_src(_start_src),
		end_src(_start_src + (_end - _start)), strand_src(0), chain_id(-1), score(0.0) {}

	ChainInterval(int _chromid, int64_t _start, int64_t _end, int _strand_tgt, int _chromid_src, int64_t _start_src, int64_t _strand_src) :
		GInterval(_chromid, _start, _end, _strand_tgt), chromid_src(_chromid_src), start_src(_start_src),
		end_src(_start_src + (_end - _start)), strand_src(_strand_src), chain_id(-1), score(0.0) {}

	string tostring(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom) const;

	void verify(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom, bool check_chrom_boundary = true) const;

	// Helper function to compute end_src with overflow safety checks (debug builds)
	static inline int64_t end_src_of(const ChainInterval& c) {
		const int64_t len = c.end - c.start;
		assert(len >= 0 && "Chain interval has negative length");
		// Check for overflow: if adding len would overflow, result would be less than start_src
		assert(c.start_src + len >= c.start_src && "Overflow in end_src calculation");
		return c.start_src + len;
	}

	// returns true if source interval overlaps the given interval
	bool do_overlap_src(const GInterval &interv) const {
		return chromid_src == interv.chromid && max(start_src, interv.start) < min(end_src, interv.end);
	}
};

struct ChainMappingMetadata {
	double  score;
	int64_t chain_id;
	int     chromid_src;
	int64_t start_src;
	int64_t end_src;

	ChainMappingMetadata() : score(0.0), chain_id(0), chromid_src(-1), start_src(-1), end_src(-1) {}
	ChainMappingMetadata(double _score, int64_t _chain_id, int _chromid_src, int64_t _start_src, int64_t _end_src) : 
		score(_score), chain_id(_chain_id), chromid_src(_chromid_src), start_src(_start_src), end_src(_end_src) {}
};


//------------------------------------- ChainIntervals --------------------------------------------

class ChainIntervals : public std::vector<ChainInterval> {
public:
	enum Errors { OVERLAPPING_INTERVAL, UNSORTED_INTERVALS };

	ChainIntervals() : std::vector<ChainInterval>(), m_tgt_overlap_policy("keep") {}
	ChainIntervals(size_type n) : std::vector<ChainInterval>(n), m_tgt_overlap_policy("keep") {}
	ChainIntervals(const std::vector<ChainInterval> &v) : std::vector<ChainInterval>(v), m_tgt_overlap_policy("keep") {}

	void sort_by_src() { sort(begin(), end(), ChainInterval::SrcCompare()); }
	void sort_by_tgt() { sort(begin(), end()); }

	void set_tgt_overlap_policy(const string &policy) { m_tgt_overlap_policy = policy; }
	const string& get_tgt_overlap_policy() const { return m_tgt_overlap_policy; }

	// Verifies that there are no overlaps between the source intervals; if intervals overlap an exception is thrown.
	// Intervals are expected to be already sorted by source.
	void verify_no_src_overlaps(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom) const;

	// Verifies that there are no overlaps between the target intervals; if intervals overlap an exception is thrown.
	// Intervals are expected to be already sorted by target.
	void verify_no_tgt_overlaps(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom) const;

	// Handles source overlaps according to the specified policy.
	// Policy: "error" - throw exception, "keep" - allow overlaps, "discard" - remove the source bases
	// covered by more than one interval, "discard_intervals" - remove all overlapping intervals.
	// Intervals are expected to be already sorted by source.
	void handle_src_overlaps(const string &policy, const GenomeChromKey &chromkey, const vector<string> &src_id2chrom);

	// Handles target overlaps according to the specified policy.
	// Policies:
	//   "keep"        - keep overlaps unchanged (no trimming)
	//   "error"       - throw on the first target overlap
	//   "discard"     - segment the union and drop the overlapped segments from every chain
	//   "discard_intervals" - drop any interval that participates in a target overlap
	//   "auto_first"  - segment the union and keep the smallest chain_id in each overlapped segment
	//   "auto_longer" - segment the union and keep the longest span in each overlapped segment (ties: score, then chain_id)
	//   "auto_score"  - segment the union and keep the highest score in each overlapped segment (ties: span, then chain_id)
	//   "agg"         - segment the union and keep all chains for overlapped segments (parallel slices)
	// Intervals are expected to be already sorted by target.
	void handle_tgt_overlaps(const string &policy, const GenomeChromKey &chromkey, const vector<string> &src_id2chrom);

	const_iterator map_interval(const GInterval &src_interval, GIntervals &tgt_intervs, const_iterator hint, std::vector<ChainMappingMetadata> *metadata = NULL);

	// Build auxiliary structures for efficient source interval mapping
	void buildSrcAux();

	// Get first/last indices for a given source chromosome
	inline size_t chromFirst(int chromid_src) const { return m_chrom_first[chromid_src]; }
	inline size_t chromLastExcl(int chromid_src) const { return m_chrom_last_excl[chromid_src]; }

private:
	// Auxiliary structures for efficient source interval mapping
	std::vector<int64_t> m_pmax_end_src;        // prefix-max of end_src per chromosome
	std::vector<size_t>  m_chrom_first;         // first index per chromid_src
	std::vector<size_t>  m_chrom_last_excl;     // exclusive last index per chromid_src
	int                  m_max_src_chromid = -1; // max source chromosome id
	string               m_tgt_overlap_policy;   // target overlap policy for score-based selection

	bool check_first_overlap_src(const const_iterator &iinterval1, const GInterval &interval2) {
		if (!iinterval1->do_overlap_src(interval2))
			return false;
		// iinterval1 overlaps; the fast path in map_interval may only trust it when
		// it is the FIRST overlapping chain in this source chromosome. With
		// overlapping source chains (src_overlap_policy = "keep") end_src is not
		// monotone in start order, so a wider EARLIER chain can also overlap while
		// the immediate predecessor does not. Checking only iinterval1-1 then
		// skipped that earlier chain. Use the per-chrom prefix-max of end_src
		// (buildSrcAux): iinterval1 is leftmost iff no earlier chain in the chrom
		// reaches past interval2.start.
		const int chrom = iinterval1->chromid_src;
		if (chrom >= 0 && chrom <= m_max_src_chromid &&
		    !m_chrom_first.empty() && (size_t)chrom < m_chrom_first.size() &&
		    m_chrom_first[chrom] != (size_t)-1 && !m_pmax_end_src.empty()) {
			const size_t idx = (size_t)(iinterval1 - begin());
			const size_t first = m_chrom_first[chrom];
			if (idx <= first)
				return true; // first chain in this source chromosome
			return m_pmax_end_src[idx - 1] <= interval2.start;
		}
		// Auxiliary structures not built: fall back to the predecessor-only check.
		return iinterval1 == begin() || !(iinterval1 - 1)->do_overlap_src(interval2);
	}

	const_iterator add2tgt(const_iterator hint, const GInterval &src_interval, GIntervals &tgt_intervs, std::vector<ChainMappingMetadata> *metadata);
};


//------------------------------------- IntervUtils -----------------------------------------------

// The error of a 2D computation over the deferred whole-genome 2D scope (IntervUtils::set_deferred_2d_scope)
static constexpr const char *DEFERRED_2D_SCOPE_MSG =
	"The whole-genome 2D scope of a database with more than getOption(\"gmulticontig.2d.threshold\") contigs is not built "
	"by default, and a 2D computation over it would miss the trans chromosome pairs. Set "
	"options(gmulticontig.2d.mode = \"full\") for all chromosome pairs, options(gmulticontig.2d.mode = \"diagonal\") "
	"for the cis pairs only, or give the 2D intervals explicitly.";

class IntervUtils {
public:
	enum TrackType { TRACK1D, TRACK2D };
	enum IntervsType { INTERVS1D = 0x1, INTERVS2D = 0x2 };

	IntervUtils(SEXP envir);
	~IntervUtils();

	SEXP get_env() const { return m_envir; }

	// The literal edits by iterator row that gextract() left for this call in GVTRACK_ROW_EDITS, by
	// virtual track name (R/vtrack-edits.R), or R_NilValue. They belong to this call: the first
	// request takes them and hides the variable, so that a query started from R code that the scan
	// runs (a track expression, a function source) does not find them, and ~IntervUtils puts the
	// variable back for a call that takes this one's place (rdb::SingleShard).
	SEXP row_edits();

	// Get all the intervals that cover the whole genome
	void get_all_genome_intervs(GIntervals &intervals) const;

	// Get all 2d intervals that cover the whole genome
	void get_all_genome_intervs(GIntervals2D &intervals) const;

	// Read-only accessors backed by a process-wide cache keyed on the
	// ALLGENOME SEXP. Building these structures touches every contig of
	// the genome (~1.28M for Phylo447 mammals); reuse the cached object
	// when only read access is needed.
	const GIntervals   &get_all_genome_intervs_cached1d() const;
	const GIntervals2D &get_all_genome_intervs_cached2d() const;

	GIntervalsFetcher1D *get_kid_intervals1d();

	// The share of the 1D scope that each of the kids has: 1 / num_kids for a 2D scope
	vector<double> get_kids_scope_share() const;

	GIntervalsFetcher2D *get_kid_intervals2d();

	// Set when the whole-genome scope of a genome above gmulticontig.2d.threshold contigs was taken,
	// whose 2D part is a placeholder (gsetroot()): converted as no 2D intervals. A computation that
	// iterates in 2D over it gets them built (build_deferred_2d_scope), or stops.
	void set_deferred_2d_scope() const { m_deferred_2d_scope = true; }
	void clear_deferred_2d_scope() const { m_deferred_2d_scope = false; }
	bool deferred_2d_scope() const { return m_deferred_2d_scope; }

	// The whole-genome 2D intervals, into `intervals`, built in options(gmulticontig.2d.mode)
	// (.gintervals.2d.whole_genome); false, and nothing built, when the option is not set. Not in a
	// multitasking child: the parent builds them before it divides the scope (prepare4multitasking).
	bool build_deferred_2d_scope(GIntervals2D &intervals) const;

	unsigned get_rintervs_type_mask(SEXP rintervals, const char *error_msg_prefix = "") const {
		return m_interval_converter.get_rintervs_type_mask(rintervals, error_msg_prefix);
	}

	// Converts R intervals (data frame with 4 columns or a string marking the filename) to a vector of Intervals.
	// Returns R intervals in the form of data frame.
	// If skip_missing_chroms is true and chromkey is provided, intervals with chromosomes not in chromkey are silently skipped.
	SEXP convert_rintervs(SEXP rintervals, GIntervals *intervals, GIntervals2D *intervals2d, bool null_if_interv_nonexist = false,
						  const GenomeChromKey *chromkey = NULL, const char *error_msg_prefix = "", unsigned *pintervs_type_mask = NULL, bool verify = true, bool skip_missing_chroms = false) const {
		return m_interval_converter.convert_rintervs(rintervals, intervals, intervals2d, null_if_interv_nonexist, chromkey, error_msg_prefix, pintervs_type_mask, verify, skip_missing_chroms);
	}

	// Returns intervals type mask
	unsigned convert_rintervs(SEXP rintervals, GIntervalsFetcher1D **intervals, GIntervalsFetcher2D **intervals2d, bool null_if_interv_nonexist = false,
							  const GenomeChromKey *chromkey = NULL, const char *error_msg_prefix = "", bool verify = true) const {
		return m_interval_converter.convert_rintervs(rintervals, intervals, intervals2d, null_if_interv_nonexist, chromkey, error_msg_prefix, verify);
	}

	// Converts a vector of Intervals to R (data frame with 3 columns: chrom, start, end)
	SEXP convert_intervs(GIntervalsFetcher1D *intervals, unsigned num_cols = GInterval::NUM_COLS, bool null_if_empty = true, bool use_original_index = false) const {
		return m_interval_converter.convert_intervs(intervals, num_cols, null_if_empty, use_original_index);
	}

	// Converts a vector of Intervals to R (data frame with 6 columns: chrom1, start1, end1, chrom2, start2, end2)
	SEXP convert_intervs(GIntervalsFetcher2D *intervals, unsigned num_cols = GInterval2D::NUM_COLS, bool null_if_empty = true, bool use_original_index = false) const {
		return m_interval_converter.convert_intervs(intervals, num_cols, null_if_empty, use_original_index);
	}

	// Converts R chain intervals to a vector of ChainIntervals
	void convert_rchain_intervs(SEXP chain, ChainIntervals &chain_intervs, vector<string> &src_id2chrom) {
		m_chain_converter.convert_rchain_intervs(chain, chain_intervs, src_id2chrom);
	}

	// Converts a vector of ChainIntervals to R
	SEXP convert_chain_intervs(const ChainIntervals &chain_intervs, vector<string> &src_id2chrom) {
		return m_chain_converter.convert_chain_intervs(chain_intervs, src_id2chrom);
	}

	DiagonalBand convert_band(SEXP rband);

	// Creates a data frame with given number or rows and columns. The data frame returned is still half baked.
	// Column names and the columns themselves must be defined later manually or via define_data_frame_cols.
	// If attrs_src is not R_NilValue, the attributes of the new data frame are copied from it.
	SEXP create_data_frame(int numrows, int numcols, SEXP attrs_src = R_NilValue) {
		return DataFrameUtils::create_data_frame(numrows, numcols, attrs_src);
	}

	// Copies columns definitions from src (must be a data frame) to tgt starting from column 'tgt_col_offset'.
	// tgt must be created by create_data_frame().
	// No column values are copied though. This function creates only the vectors of columns and copies column names.
	void define_data_frame_cols(SEXP src, vector<SEXP> &src_cols, SEXP tgt, vector<SEXP> &tgt_cols, int tgt_col_offset) {
		DataFrameUtils::define_data_frame_cols(src, src_cols, tgt, tgt_cols, tgt_col_offset);
	}

	// Copies a row (values, not the definition) from src data frame to tgt data frame.
	// Before calling this function src columns must be defined in tgt by calling define_data_frame_cols().
	void copy_data_frame_row(const vector<SEXP> &src_cols, int src_row, const vector<SEXP> &tgt_cols, int tgt_row, int tgt_col_offset) {
		DataFrameUtils::copy_data_frame_row(src_cols, src_row, tgt_cols, tgt_row, tgt_col_offset);
	}

	void copy_data_frame_rows(const vector<SEXP> &src_cols, int src_row, int num_rows, const vector<SEXP> &tgt_cols, int tgt_row, int tgt_col_offset) {
		DataFrameUtils::copy_data_frame_rows(src_cols, src_row, num_rows, tgt_cols, tgt_row, tgt_col_offset);
	}

	// Sets NAN at the given row and column of a data frame
	void set_data_frame_val_nan(const vector<SEXP> &tgt_cols, int tgt_row, int tgt_col) {
		DataFrameUtils::set_data_frame_val_nan(tgt_cols, tgt_row, tgt_col);
	}

	// Verifies that the number of bins in each interval does not exceed the limit
	void restrict_bins(int64_t maxbins, GIntervals &intervals, unsigned binsize) const {
		m_validator.restrict_bins(maxbins, intervals, binsize);
	}

	// Returns true if multitasking is switched on
	bool get_multitasking() const { return m_config.get_multitasking(); }

	// Returns absolute maximal number of concurrently opened processes for parallel computation
	uint64_t get_max_processes() const { return m_config.get_max_processes(); }

	// Returns the maximal number of concurrently opened processes per core for parallel computation
	uint64_t get_max_processes2core() const { return m_config.get_max_processes2core(); }

	// Returns minimal scope range per process for parallel computation
	uint64_t get_min_scope4process() const { return m_config.get_min_scope4process(); }

	// Returns minimal sequence workload per process for parallel computation (for gseq.pwm, gseq.kmer)
	uint64_t get_min_seqs_work4process() const { return m_config.get_min_seqs_work4process(); }

	// Returns the upper limit for data size
	uint64_t get_max_data_size() const { return m_config.get_max_data_size(); }

	// Returns the upper limit for memory usage
	uint64_t get_max_mem_usage() const { return m_config.get_max_mem_usage(); }

	// Size in bytes of the multitasking shared memory that distribute_task() maps when the size
	// asked for by the data size limit cannot be mapped, or is more than the memory limit of the
	// process's cgroup allows (see there)
	uint64_t get_ram_shm_size() const;

	// True when gmax.data.size sets no limit (Inf, 2^53 or more, or unset)
	bool is_data_size_unlimited() const;

	// The size, in records of record_size bytes, of a fixed-size buffer a kid hands over through
	// the shared memory (a quantile or correlation sample), when num_bufs such buffers go into
	// it: gmax.data.size / num_kids, at most max_size. With no limit, or one so large that memory for
	// all the buffers cannot be mapped, the buffers split the RAM-sized arena instead. Under a
	// memory limit of the process's cgroup, which kills a process that exceeds it, the kids'
	// buffers, their copy in the arena and its fixed-size part (fixed_size bytes per kid) fit
	// into get_ram_shm_size() together.
	uint64_t get_kid_buf_size(unsigned num_kids, uint64_t num_bufs, uint64_t record_size, uint64_t fixed_size = 0,
							  uint64_t max_size = numeric_limits<uint64_t>::max()) const;

	// num_records (an estimate of the records of a result), or 0 (not known) when shared memory for
	// that many cannot be mapped: gmax.data.size then sizes it in distribute_task(), which falls back
	// to get_ram_shm_size(). For callers that do not back off their estimate.
	uint64_t mappable_records(uint64_t num_records, uint64_t record_size) const;

	// Returns the threshold for creating a big intervals set
	uint64_t get_big_intervals_size() const { return m_config.get_big_intervals_size(); }

	// Returns the size of the buffer used to store highest/lowest values for high-precision computation of quantiles
	uint64_t get_quantile_edge_data_size() const { return m_config.get_quantile_edge_data_size(); }

	// Returns multiplier for inflating multitask max_records estimates
	double get_multitask_max_records_factor() const { return m_config.get_multitask_max_records_factor(); }

	// Selects the appropriate multitasking mode based on estimated result size
	// is_deterministic: true if result size can be known precisely before running
	// estimated_size: estimated number of result records (intervals, values, etc.)
	rdb::MultitaskingMode select_multitasking_mode(bool is_deterministic, uint64_t estimated_size) const {
		return m_config.select_multitasking_mode(is_deterministic, estimated_size);
	}

	// Returns the chunk size of 2D track
	uint64_t get_track_chunk_size() const { return m_config.get_track_chunk_size(); }

	// Returns the chunk size of 2D track
	uint64_t get_track_num_chunks() const { return m_config.get_track_num_chunks(); }

	// Estimates total number of iterator bins for simple numeric iterators.
	// Returns 0 if the iterator type is not supported for fast estimation.
	uint64_t estimate_num_bins(SEXP iterator_policy, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d) const;

	// Returns true if iterator is 1D
	bool is_1d_iterator(SEXP rtrack_expr, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP riterator);

	// Verifies that the data size, a number of records, does not exceed the maximum allowed.
	// If check_all_kids == true then the limit is checked cumulatively for all child processes.
	// suggestion: a line the error message lists first among the suggestions, or NULL; unit: what
	// the message calls the records.
	void verify_max_data_size(uint64_t data_size, const char *data_name = "Result", bool check_all_kids = true,
							  const char *suggestion = NULL, const char *unit = "records") {
		m_config.verify_max_data_size(data_size, data_name, check_all_kids, suggestion, unit);
	}

	// The memory limit of the job: see ConfigurationManager
	uint64_t memory_budget() const { return m_config.memory_budget(); }
	void set_record_bytes(const char *func, uint64_t record_bytes, const char *unit = "rows", uint64_t collected_bytes = 0) const {
		m_config.set_record_bytes(func, record_bytes, unit, collected_bytes);
	}
	void set_record_func(const char *func) const { m_config.set_record_func(func); }
	void verify_collected(uint64_t num_records) const { m_config.verify_collected(num_records); }
	void verify_memory(uint64_t num_records) const { m_config.verify_memory(num_records); }
	void verify_memory_now(const char *func, uint64_t num_records, uint64_t record_bytes, const char *unit = "rows") const {
		m_config.verify_memory_now(func, num_records, record_bytes, unit);
	}
	void verify_kids_memory() const { m_config.verify_kids_memory(); }
	uint64_t max_memory_records() const { return m_config.max_memory_records(); }
	// The most scope intervals of a chromosome pair that a 2D iterator holds in a quad tree, in each of the processes:
	// 160 bytes each while the vectors of the tree grow
	uint64_t max_scope_tree_size() const {
		return memory_budget() ? max_sample_size(160, get_multitasking() ? get_max_processes() : 1) : get_max_data_size();
	}
	uint64_t max_window_sample() const { return m_config.max_window_sample(); }
	uint64_t max_sample_size(uint64_t value_bytes, uint64_t num_processes = 1, uint64_t other_bytes = 0) const {
		return m_config.max_sample_size(value_bytes, num_processes, other_bytes);
	}

	// returns true if the intervals set should be saved in a big set
	bool needs_bigset(uint64_t num_intervs) { return num_intervs > get_big_intervals_size(); }

	uint64_t get_orig_interv_idx(const GInterval &interval) const { return (uint64_t)interval.udata; }
	uint64_t get_orig_interv_idx(const GInterval2D &interval) const { return (uint64_t)interval.udata(); }

	int chrom2id(const string &chrom) const { return m_chrom_key.chrom2id(chrom); }
	const string &id2chrom(int id) const { return m_chrom_key.id2chrom(id); }

	const GenomeChromKey &get_chromkey() const { return m_chrom_key; }

	// The per-chromosome files of a track or intervals set directory, listed at the first request and
	// kept for the rest of the call, so that every reader in the call opens the same files. Code that
	// changes the files of a directory lists it itself (GenomeTrack::ChromFiles).
	const GenomeTrack::ChromFiles &get_chrom_files(const string &dir) const;

	bool track_exists(const char *track_name);

	// Returns the number of parallel processes that would be opened by distribute_task, or 0 if
	// the scope is empty.
	//
	// A return value of 1 means the whole scope landed in a single shard: distribute_task would
	// fork exactly one kid, which is pure overhead (fork + shared memory + wait, no parallelism).
	// Callers should treat 1 as "run the scope in this process" -- see the call sites for the two
	// shapes this takes. Do NOT fold that test in here by returning 0: the chromosome-path callers
	// read 0 as "empty scope" and would start returning NULL for single-chromosome scopes.
	//
	// split_motif_by_bp: the caller's result does not depend on where the scope is split (gextract
	// rows), so when the expressions hold a PWM, PWM edit-distance or Potts virtual track a
	// fixed-bin range split may size the kids by bp alone (see split_by_bp below).
	int prepare4multitasking(SEXP track_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band = R_NilValue,
							 bool allow_multichrom_1d_range_split = false, bool split_motif_by_bp = false);

	// same as the previous function but designated for cases when there's no track expression.
	// split_align_1d controls optional intra-chrom sharding alignment (0 disables intra-chrom splitting).
	// split_by_bp: the work grows with bp rather than with bins (a motif scan), so
	// the range split drops its cap of one kid per 50000 bins and keeps only the bp floor per kid.
	int prepare4multitasking(GIntervalsFetcher1D *scope1D, GIntervalsFetcher2D *scope2d, int64_t split_align_1d = 0,
							 bool allow_multichrom_1d_range_split = false, bool split_by_bp = false);

	// Splits [ibegin, iend) into contiguous chunks of WHOLE intervals, one per kid, balanced by
	// range() + interval_overhead. Unlike the two functions above it can split inside a chromosome
	// but never cuts an interval, so each interval's udata (its original row index) still maps to
	// exactly one result slot -- which is what per-interval results such as gseq.extract need.
	// interval_overhead models the fixed per-interval cost (seek + read-ahead) in range units.
	// desired_kids is capped by max_processes and by the number of intervals.
	// Returns the number of planned kids, or 0 if that comes out below 2.
	int prepare4multitasking_whole_intervals(GIntervals::const_iterator ibegin, GIntervals::const_iterator iend,
											 uint64_t interval_overhead, uint64_t desired_kids);

	// multi-tasking: divides intervals and forks child processes each with its own kid_intervals.
	// Returns true if a child, false if a parent.
	bool distribute_task(uint64_t res_const_size,    // data size in bytes for all the result
						 uint64_t res_record_size);  // size in bytes per datum in the result

	// Overload with explicit mode parameter (for future use)
	bool distribute_task(uint64_t res_const_size,    // data size in bytes for all the result
						 uint64_t res_record_size,   // size in bytes per datum in the result
						 rdb::MultitaskingMode mode);
	// Overload with explicit mode and max record count (caps shared memory allocation).
	// num_results: the records are those of this many results (gcor's pairs), each of which
	// gmax.data.size limits on its own, as in one process. The shared memory then holds
	// num_results times the limit, and the kids' records together are checked against that while
	// they run; the caller checks each result once they are done.
	bool distribute_task(uint64_t res_const_size,    // data size in bytes for all the result
						 uint64_t res_record_size,   // size in bytes per datum in the result
						 rdb::MultitaskingMode mode,
						 uint64_t max_records,       // max number of result records (0 = use gmax.data.size)
						 unsigned num_results = 1);

private:
	// Held by reference so a process-static cache can share a single
	// GenomeChromKey across IntervUtils instances (avoids ~5M hash inserts
	// per C++ entry on million-contig genomes). Declared FIRST so it is
	// initialized before m_validator binds to it. See get_or_build_chrom_key.
	const GenomeChromKey         &m_chrom_key;
	SEXP                          m_envir;
	SEXP                          m_allgenome;
	SEXP                          m_row_edits{NULL};   // NULL until row_edits() is asked
	int                           m_num_planned_kids;
	vector<GIntervalsFetcher1D *> m_kids_intervals1d;
	vector<GIntervalsFetcher2D *> m_kids_intervals2d;
	GIntervalsFetcher1D          *m_kid_intervals1d;
	GIntervalsFetcher2D          *m_kid_intervals2d;
	ConfigurationManager          m_config;
	IntervalValidator             m_validator;
	ChainIntervalConverter         m_chain_converter;
	IntervalConverter              m_interval_converter;
	mutable bool                   m_deferred_2d_scope{false};
	mutable map<string, GenomeTrack::ChromFiles> m_chrom_files;

	SEXP get_rallgenome1d() const { return VECTOR_ELT(m_allgenome, 0); }
	SEXP get_rallgenome2d() const { return VECTOR_ELT(m_allgenome, 1); }

	// Build (or look up in the static cache) a GenomeChromKey for the
	// current envir's ALLGENOME / CHROM_ALIAS. Returned reference is owned
	// by the cache and is stable for the lifetime of the matching SEXPs.
	static const GenomeChromKey &get_or_build_chrom_key(SEXP envir);
};

}


//-------------------------------------- IMPLEMENTATION --------------------------------------------------

inline bool rdb::ChainInterval::SrcCompare::operator()(const ChainInterval &obj1, const ChainInterval &obj2) const
{
	// Primary: source chromosome
	if (obj1.chromid_src != obj2.chromid_src)
		return obj1.chromid_src < obj2.chromid_src;

	// Secondary: source start position
	if (obj1.start_src != obj2.start_src)
		return obj1.start_src < obj2.start_src;

	// Tertiary: source end position (for deterministic ordering with same start)
	if (obj1.end_src != obj2.end_src)
		return obj1.end_src < obj2.end_src;

	// Quaternary: target chromosome
	if (obj1.chromid != obj2.chromid)
		return obj1.chromid < obj2.chromid;

	// Quinary: target start position
	if (obj1.start != obj2.start)
		return obj1.start < obj2.start;

	// Final tiebreaker: chain_id (ensures total order and reproducibility)
	return obj1.chain_id < obj2.chain_id;
}

inline bool rdb::ChainInterval::SetCompare::operator()(const ChainInterval &obj1, const ChainInterval &obj2) const
{
	return obj1.chromid < obj2.chromid || (obj1.chromid == obj2.chromid && obj1.start < obj2.start) ||
		(obj1.chromid == obj2.chromid && obj1.start == obj2.start && obj1.end < obj2.end);
}

inline string rdb::ChainInterval::tostring(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom) const
{
    char buf[1000];
    snprintf(buf, sizeof(buf), "(%s, %" PRId64 ", %" PRId64 ") <- (%s, %" PRId64 ", %" PRId64 ") [chain_id=%" PRId64 ", score=%.0f]",
             chromkey.id2chrom(chromid).c_str(), start, end, src_id2chrom[chromid_src].c_str(), start_src, end_src, chain_id, score);
    return string(buf);
}


inline void rdb::ChainInterval::verify(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom, bool check_chrom_boundary) const
{
	if (start < 0)
		TGLError<ChainInterval>(BAD_INTERVAL, "Chain interval %s: start coordinate must be greater or equal than zero", tostring(chromkey, src_id2chrom).c_str());
	if (start >= end)
		TGLError<ChainInterval>(BAD_INTERVAL, "Interval %s: start coordinate must be lesser than end coordinate", tostring(chromkey, src_id2chrom).c_str());
	if (check_chrom_boundary && (uint64_t)end > chromkey.get_chrom_size(chromid))
		TGLError<ChainInterval>(BAD_INTERVAL, "Interval %s: end coordinate exceeds chromosome boundaries", tostring(chromkey, src_id2chrom).c_str());
	if (start_src < 0)
		TGLError<ChainInterval>(BAD_INTERVAL, "Chain interval %s: source start coordinate must be greater or equal than zero", tostring(chromkey, src_id2chrom).c_str());
}

#endif /* GENOMETRACKTYPES_H_ */
