#ifndef TRACKEXPRESSIONSCANNER_H_
#define TRACKEXPRESSIONSCANNER_H_

#include <cstdint>
#include <ctype.h>

#include <vector>
#include <string>
#include <unordered_map>

#include "GenomeTrack.h"
#include "GenomeTrackFixedBin.h"
#include "TrackExpressionVars.h"
#include "rdbinterval.h"
#include "rdbutils.h"

#include "TrackExpressionIterator.h"

using namespace std;
using namespace rdb;

class TrackExprScanner {
public:
	TrackExprScanner(rdb::IntervUtils &iu);
	~TrackExprScanner();

	const vector<string> &get_track_exprs() const { return m_track_exprs; }
	const vector<string> &get_chroms() const { return m_chroms; }

	void check(string &track_expr, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band = R_NilValue);
	void check(const vector<string> &track_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band = R_NilValue);
	void check(SEXP track_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band = R_NilValue);
	bool begin(string &track_expr, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band = R_NilValue);
	bool begin(const vector<string> &track_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band = R_NilValue);
	bool begin(SEXP track_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band = R_NilValue);
	// Evaluate exactly these rows, in this order, with (*subs)[i] applied to
	// the sequence while row i's variables are computed (gextract.variants).
	// Call before begin(); begin()'s iterator policy is then ignored.
	void set_rows(const GIntervals *rows, const vector<SeqSubstitution> *subs) { m_rows = rows; m_row_subs = subs; }

	bool next();
	bool isend() { return m_isend; }

	void report_progress(bool do_report_progress) { m_do_report_progress = do_report_progress; }

	// returns the result of last evaluation of track expression as REAL
	double last_real(int track_expr_idx) const;

	// The evaluated rows from the current one to the end of the batch, for a caller that copies
	// them a batch at a time: batch_size() rows, each expression's values (checked as last_real()
	// checks them) and, for a 1D iterator, the intervals' 1-based chrom ids, starts and ends and
	// the scope intervals. skip_batch() steps past them as batch_size() calls of next() would.
	unsigned batch_size() const { return m_eval_buf_size - m_eval_buf_idx; }
	const double *batch_reals(int track_expr_idx) const;
	const int *batch_chroms1d() const { return m_1d.expr_itr_intervals_chroms + m_eval_buf_idx; }
	const double *batch_starts1d() const { return m_1d.expr_itr_intervals_starts + m_eval_buf_idx; }
	const double *batch_ends1d() const { return m_1d.expr_itr_intervals_ends + m_eval_buf_idx; }
	const GInterval *batch_scope_intervals1d() const { return &m_1d.expr_itr_scope_intervals[m_eval_buf_idx]; }
	bool skip_batch() { m_eval_buf_idx = m_eval_buf_size - 1; return next_batch(); }

	// returns the result of last evaluation of track expression as LOGICAL
	// 1 = true, 0 = false, -1 = NA
	int    last_logical(int track_expr_idx) const;

	const GInterval   &last_interval1d() const { return m_1d.expr_itr_intervals[m_eval_buf_idx]; }
	const GInterval2D &last_interval2d() const { return m_2d.expr_itr_intervals[m_eval_buf_idx]; }

	const GInterval   &last_scope_interval1d() const { return m_1d.expr_itr_scope_intervals[m_eval_buf_idx]; }
	const GInterval2D &last_scope_interval2d() const { return m_2d.expr_itr_scope_intervals[m_eval_buf_idx]; }

	int64_t last_scope_idx() const { 
		if (m_eval_buf_idx >= m_expr_itr_scope_idx.size()) return -1;
		return m_expr_itr_scope_idx[m_eval_buf_idx]; 
	}

	int64_t last_scope_chrom_idx() const { 
		if (m_eval_buf_idx >= m_expr_itr_scope_chrom_idx.size()) return -1;
		return m_expr_itr_scope_chrom_idx[m_eval_buf_idx]; 
	}

	const TrackExpressionIteratorBase *get_iterator() { return m_expr_itr; }
	// The iterator create_expr_iterator() determined from the tracks of the expressions when no
	// iterator was given: the bin size of a fixed-bin iterator (-1 for another iterator), and the
	// track it was determined from
	int64_t implicit_binsize() const { return m_implicit_binsize; }
	const string &implicit_track() const { return m_implicit_track; }
	bool has_motif_vars() const { return m_expr_vars.has_motif_vars(); }

	// Gets the tracks names that appear in the track expression, returns a TrackExpressionIterator after begin is being called.
	// In addition returns the intervals that are used by the iterator (if the iterator is of INTERVALS type).
	TrackExpressionIteratorBase *create_expr_iterator(SEXP rtrack_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d,
													  SEXP iterator_policy, SEXP band, bool call_begin = true);

private:
	const GIntervals              *m_rows{NULL};
	const vector<SeqSubstitution> *m_row_subs{NULL};

	rdb::IntervUtils &m_iu;

	vector<string>   m_track_exprs;	

	vector<SEXP>     m_eval_exprs;
	vector<SEXP>     m_eval_bufs;
	vector<double *> m_eval_doubles;
	vector<int *>    m_eval_ints;
	unsigned         m_eval_buf_idx;
	unsigned         m_eval_buf_limit;
	unsigned         m_eval_buf_size;

	vector<string>  m_chroms;
	int             m_last_progress_reported;
	uint64_t          m_num_evals;
	int             m_report_step;
	uint64_t        m_last_report_clock;
	SEXP            m_rexpr_itr_intervals;
	vector<int64_t> m_expr_itr_scope_idx;
	vector<int64_t> m_expr_itr_scope_chrom_idx;
	bool            m_isend;
	bool            m_do_report_progress;
	// whether eval_next() fills the 1D buffers with fill_bins_bulk() (see can_fill_bins_bulk())
	bool            m_bulk_bins{false};
	// whether fill_bins_bulk() sets the values with set_vars_minmax() rather than set_vars_bins()
	bool            m_bulk_minmax{false};
	// whether eval_next() sets a batch's values after its intervals (see can_fill_intervals_bulk())
	bool            m_bulk_intervals{false};
	// fill_bins_bulk(): the runs of bins of the buffer, each of one scope interval (num_bins 0: the
	// one slot of an empty scope interval); with set_vars_read_ahead(), the pieces of one chromosome
	// of the buffer that are read ahead
	struct Bulk_run {
		unsigned first;
		int64_t  first_bin;
		unsigned num_bins;
	};
	vector<Bulk_run> m_bulk_runs;
	vector<GInterval> m_ahead;
	// whether eval_next() sets the values of the 1D buffer's slots after its intervals, with
	// set_vars_read_ahead(): any other 1D buffer whose variables read a dense track
	bool            m_read_ahead_slots{false};

	struct {
		GIntervals   intervals;  // iterator intervals
		int          cur_chromid;
		GIntervals   expr_itr_intervals;
		GIntervals   expr_itr_scope_intervals;
		int          *expr_itr_intervals_chroms;
		double       *expr_itr_intervals_starts;
		double       *expr_itr_intervals_ends;
	} m_1d;

	struct {
		GIntervals2D  intervals;  // iterator intervals
		int           cur_chromid1;
		int           cur_chromid2;
		GIntervals2D  expr_itr_intervals;
		GIntervals2D  expr_itr_scope_intervals;
		int          *expr_itr_intervals_chroms1;
		double       *expr_itr_intervals_starts1;
		double       *expr_itr_intervals_ends1;
		int          *expr_itr_intervals_chroms2;
		double       *expr_itr_intervals_starts2;
		double       *expr_itr_intervals_ends2;
	} m_2d;

	DiagonalBand                 m_band;
	TrackExpressionIteratorBase *m_expr_itr;
	TrackExpressionVars          m_expr_vars;
	int64_t                      m_implicit_binsize{-1};
	string                       m_implicit_track;

	static const int INIT_REPORT_STEP;
	static const unsigned DEFAULT_EVAL_BUF_SIZE;
	static const int REPORT_INTERVAL; // report interval in milliseconds
	static const int MIN_REPORT_INTERVAL; // report interval in milliseconds

	void convert_rtrack_exprs(SEXP rtrack_exprs, vector<string> &track_exprs);
	void define_r_vars(unsigned eval_buf_limit);
	SEXP eval_expr(unsigned iexpr);
	static unsigned get_eval_buf_size();

	bool next_batch();
	bool eval_next();
	void fill_slot1d(unsigned idx, bool set_vars = true);
	bool can_fill_bins_bulk() const;
	bool can_fill_intervals_bulk() const;
	void fill_bins_bulk();
	void set_vars_read_ahead();
	void report_progress();

	void verify_1d_iter(GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d) const;
	void verify_2d_iter(GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d) const;
	void build_deferred_2d_scope(GIntervalsFetcher2D *scope2d) const;

	TrackExpressionIteratorBase *create_expr_iterator(SEXP giterator, const TrackExpressionVars &vars, const vector<string> &track_exprs,
													  GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d,
													  GIntervals &intervals1d, GIntervals2D &intervals2d, const DiagonalBand &band, bool call_begin = true);
};


//------------------------------ IMPLEMENTATION ----------------------------------------

// A step to the next interval of the evaluated batch is inline, the rest is next_batch(): a scan
// of a 1 bp track takes a step per base pair. The memory limiter of the child processes
// (monitor_memusage) is asked once a batch, in next_batch(), and not at every step: it reads the
// shared counters, which took a child 15 to 27% of the CPU time of a scan of a dense track.
inline bool TrackExprScanner::next()
{
	if (!m_isend && m_eval_buf_idx + 1 < m_eval_buf_size) {
		++m_eval_buf_idx;
		return true;
	}
	return next_batch();
}

inline double TrackExprScanner::last_real(int idx) const
{
	return *batch_reals(idx);
}

inline const double *TrackExprScanner::batch_reals(int idx) const
{
    if (m_eval_exprs[idx] != R_NilValue && !Rf_isReal(m_eval_bufs[idx])) {
        if (RdbInitializer::is_kid()) 
            verror("Expression \"%s\" does not produce a numeric result.", m_track_exprs[idx].c_str());
        else {
            // Avoid nested unprotected calls: use helper
            define_in_misha(m_iu.get_env(), "GERROR_EXPR", m_eval_exprs[idx]);
            verror("Expression \"%s\" does not produce a numeric result.\n"
                    "The result of the last expression evaluation was saved in GERROR_EXPR variable.", m_track_exprs[idx].c_str());
        }
    }
	return m_eval_doubles[idx] + m_eval_buf_idx;
}

inline int TrackExprScanner::last_logical(int idx) const
{
    if (m_eval_exprs[idx] == R_NilValue)
        verror("Expression \"%s\" does not produce a logical result", m_track_exprs[idx].c_str());

    if (!Rf_isLogical(m_eval_bufs[idx])) {
        if (RdbInitializer::is_kid()) 
            verror("Expression \"%s\" does not produce a logical result\n", m_track_exprs[idx].c_str());
        else {
            define_in_misha(m_iu.get_env(), "GERROR_EXPR", m_eval_exprs[idx]);
            verror("Expression \"%s\" does not produce a logical result\n"
                    "The result of the last expression evaluation was saved in GERROR_EXPR variable.", m_track_exprs[idx].c_str());
        }
    }
    return m_eval_ints[idx][m_eval_buf_idx];
}

#endif /* TRACKEXPRESSIONSCANNER_H_ */
