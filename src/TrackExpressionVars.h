/*
 * TrackExpressionVars.h
 *
 *  Created on: Feb 9, 2012
 *      Author: hoichman
 */

#ifndef TRACKEXPRESSIONVARS_H_
#define TRACKEXPRESSIONVARS_H_

#include <cstdint>
#include <vector>
#include <string>
#include <string.h>
#include <memory>
#include <unordered_map>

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

#include "BinFinder.h"
#include "Filter.h"
#include "FilterRegistry.h"
#include "GenomeTrack.h"
#include "GenomeTrackArrays.h"
#include "GenomeTrackInMemory.h"
#include "GInterval.h"
#include "GInterval2D.h"
#include "SegmentFinder.h"
#include "TrackExpressionIteratorBase.h"
#include "PWMScorer.h"
#include "PottsScorer.h"
#include "PWMEditDistanceScorer.h"
#include "PWMLseEditDistanceScorer.h"
#include "KmerCounter.h"
#include "MaskedBpCounter.h"
#include "GenomeSeqFetch.h"
#include "rdbinterval.h"
#include "rdbutils.h"

// Forward declarations to avoid circular dependency
class GenomeTrackFixedBin;
class TrackVarProcessor;
class IntervVarProcessor;
class ValueVarProcessor;
class SequenceVarProcessor;

using namespace std;

class TrackExpressionVars {
public:
	void set_substitution(const SeqSubstitution &sub);

	// Whether a sequence virtual track has edits by iterator row
	bool has_row_edits() const { return m_has_row_edits; }
	// The row (0-based) of the caller's intervals of the interval that set_vars() is given
	// next: a sequence virtual track with edits by iterator row reads that row's edits.
	void set_edit_row(int64_t row) { m_edit_row = row; }

    struct Binned_pv {
   		vector<double> bins;
        BinFinder  binfinder;
    };

    struct Iterator_modifier1D {
        enum Dimension { DIM_NONE, DIM1, DIM2 };

        Dimension dim;
        int64_t   sshift;
        int64_t   eshift;
        GInterval interval;
        bool      out_of_range;

        Iterator_modifier1D() : dim(DIM_NONE), sshift(0), eshift(0), out_of_range(false) {}
        bool operator==(const Iterator_modifier1D &o) const;

        void transform(const GInterval &interv, const GenomeChromKey &chromkey);
        void transform(const GInterval2D &interv, const GenomeChromKey &chromkey);
    };

    typedef vector<Iterator_modifier1D> Iterator_modifiers1D;

    struct Iterator_modifier2D {
        int64_t     sshift1;
        int64_t     eshift1;
        int64_t     sshift2;
        int64_t     eshift2;
        GInterval2D interval;
        bool        out_of_range;

        Iterator_modifier2D() : sshift1(0), eshift1(0), sshift2(0), eshift2(0), out_of_range(false) {}
        bool operator==(const Iterator_modifier2D &o) const;

        void transform(const GInterval2D &interv, const GenomeChromKey &chromkey);
    };

    typedef vector<Iterator_modifier2D> Iterator_modifiers2D;

    struct Track_n_imdf {
        string               name;
        std::shared_ptr<GenomeTrack> track;
        GenomeTrack::Type    type;
        vector<unsigned>     slice;
        GenomeTrackArrays::SliceFunctions slice_func;
        double               slice_percentile;
        Iterator_modifier1D *imdf1d{NULL};
        Iterator_modifier2D *imdf2d{NULL};
        bool                 has_only_sequence_functions{false};
        // read_ahead(): the dense track of this name through which its shifts are read ahead (the track
        // of its first Track_n_imdf, set by start_chrom(); null when there is nothing to read ahead)
        GenomeTrackFixedBin *read_ahead_track{nullptr};
    };

    typedef vector<Track_n_imdf> Track_n_imdfs;

    struct Track_var {
        enum Val_func
        {
            REG,
            REG_MIN,
            REG_MAX,
            REG_NEAREST,
            STDDEV,
            SUM,
            LSE,
            QUANTILE,
            PV,
            PV_MIN,
            PV_MAX,
            WEIGHTED_SUM,
            OCCUPIED_AREA,
            PWM,
            PWM_MAX,
            PWM_MAX_POS,
            PWM_COUNT,
            KMER_COUNT,
            KMER_FRAC,
            MASKED_COUNT,
            MASKED_FRAC,
            MAX_POS_ABS,
            MAX_POS_REL,
            MIN_POS_ABS,
            MIN_POS_REL,
            EXISTS,
            SIZE,
            SAMPLE,
            SAMPLE_POS_ABS,
            SAMPLE_POS_REL,
            FIRST,
            FIRST_POS_ABS,
            FIRST_POS_REL,
            LAST,
            LAST_POS_ABS,
            LAST_POS_REL,
            PWM_EDIT_DISTANCE,
            PWM_EDIT_DISTANCE_POS,
            PWM_MAX_EDIT_DISTANCE,
            PWM_EDIT_DISTANCE_LSE,
            PWM_EDIT_DISTANCE_LSE_POS,
            PWM_N_MUTATIONS,
            // FUNC_NAMES below is indexed by this enum, so new values are
            // APPENDED here and their names appended there. Inserting one
            // mid-enum silently renames every later function.
            POTTS,
            POTTS_MAX,
            POTTS_MAX_POS,
            POTTS_COUNT,
            NUM_FUNCS
        };

        static const char *FUNC_NAMES[NUM_FUNCS];

        string              var_name;
        SEXP                rvar{R_NilValue};
        double             *var;
        Val_func            val_func;
        double              percentile;
        bool                requires_pv;
        Binned_pv           pv_binned;
        Track_n_imdf       *track_n_imdf;
        std::unique_ptr<PWMScorer> pwm_scorer;
        std::unique_ptr<PottsScorer> potts_scorer;
        std::unique_ptr<PWMEditDistanceScorer> pwm_edit_distance_scorer;
        std::unique_ptr<PWMLseEditDistanceScorer> pwm_lse_edit_distance_scorer;
        std::unique_ptr<KmerCounter> kmer_counter;
        std::unique_ptr<MaskedBpCounter> masked_counter;
        char strand;
        // When the virtual track is sequence-based (PWM/KMER) we may still
        // have per-vtrack iterator modifiers; store them here.
        Iterator_modifier1D *seq_imdf1d{NULL};
        // Filter for masking genomic regions (applied after iterator modifiers)
        std::shared_ptr<Genome1DFilter> filter;
        // The fetcher a sequence-based virtual track reads through: the shared one, or its
        // own when it has edits (has_edits)
        GenomeSeqFetch *seqfetch{NULL};
        bool has_edits{false};
    };

    typedef vector<Track_var> Track_vars;

    struct Interv_var {
        enum Val_func { DIST, DIST_CENTER, DIST_EDGE, COVERAGE, NEIGHBOR_COUNT, NUM_FUNCS };

        static const char *FUNC_NAMES[NUM_FUNCS];

        string                     var_name;
        SEXP                       rvar{R_NilValue};
        double                    *var;
        Iterator_modifier1D       *imdf1d;
        Val_func                   val_func;

        GIntervals                 sintervs;
        GIntervals                 eintervs;
        // neighbor.count: running max of eintervs' ends, restarted on each chromosome
        vector<int64_t>            emax_end;
        GIntervals::const_iterator siinterv;
        GIntervals::const_iterator eiinterv;
        double                     dist_margin;
        // Per-chromosome nearest-neighbor index for the distance family
        // (distance / distance.center / distance.edge). Built lazily during the
        // genome walk and rebuilt when the chromosome changes. Replaces the old
        // greedy sequential scan that returned non-nearest intervals on
        // overlapping / nested source sets.
        std::unique_ptr<SegmentFinder<GInterval>> finder;
        int                        finder_chromid{-1};
        // Filter for masking genomic regions (applied after iterator modifiers)
        std::shared_ptr<Genome1DFilter> filter;
    };

    typedef vector<Interv_var> Interv_vars;

    struct Value_var {
        enum Val_func {
            AVG, MIN, MAX, STDDEV, SUM, LSE, QUANTILE,
            NEAREST,
            EXISTS, SIZE,
            FIRST, LAST, SAMPLE,
            FIRST_POS_ABS, FIRST_POS_REL,
            LAST_POS_ABS, LAST_POS_REL,
            SAMPLE_POS_ABS, SAMPLE_POS_REL,
            MIN_POS_ABS, MIN_POS_REL,
            MAX_POS_ABS, MAX_POS_REL,
            WEIGHTED_SUM,
            NUM_FUNCS
        };

        static const char *FUNC_NAMES[NUM_FUNCS];

        string                     var_name;
        SEXP                       rvar{R_NilValue};
        double                    *var;
        Iterator_modifier1D       *imdf1d;
        Val_func                   val_func;
        double                     percentile;

        // Track object that holds the intervals and values
        std::shared_ptr<GenomeTrackInMemory> track;

        // Filter for masking genomic regions (applied after iterator modifiers)
        std::shared_ptr<Genome1DFilter> filter;
    };

    typedef vector<Value_var> Value_vars;

    // A virtual track whose source is an R function of the iterator intervals: its values are
    // computed a buffer at a time (set_function_vars), not per interval.
    struct Function_var {
        string                     var_name;
        SEXP                       rvar{R_NilValue};
        double                    *var{NULL};
        int64_t                    sshift{0};
        int64_t                    eshift{0};
        std::shared_ptr<Genome1DFilter> filter;
        // this query's literal edits of a table by iterator row (R_NilValue: another table or none)
        SEXP                       row_edits{R_NilValue};
    };

    typedef vector<Function_var> Function_vars;

	TrackExpressionVars(rdb::IntervUtils &iu);
	~TrackExpressionVars();

	unsigned get_num_track_vars() const { return m_track_vars.size(); }
	unsigned get_num_interv_vars() const { return m_interv_vars.size(); }
	unsigned get_num_value_vars() const { return m_value_vars.size(); }
	bool has_function_vars() const { return !m_function_vars.empty(); }
	const Function_vars &function_vars() const { return m_function_vars; }

	// Sets slots 0, ..., num_intervals - 1 of every function variable: the function is called once
	// on the intervals, shifted and cut to their chromosome (an interval left empty gets NaN and
	// is not passed). scope_intervals holds the scope interval of each slot and scope_idx its
	// index. subs, if not NULL, holds one substitution per scope interval (gextract.variants).
	void set_function_vars(const GInterval *intervals, unsigned num_intervals, const GInterval *scope_intervals,
						   const int64_t *scope_idx, const vector<SeqSubstitution> *subs);

	const string &get_track_name(unsigned ivar) const { return m_track_vars[ivar].track_n_imdf->name; }
	GenomeTrack::Type get_track_type(unsigned ivar) const { return m_track_vars[ivar].track_n_imdf->type; }

	void parse_exprs(const vector<string> &track_exprs);
	void init(const TrackExpressionIteratorBase &expr_itr);
	// whether any track variable scores a motif along the sequence (PWM, PWM edit distance,
	// Potts): work that grows with bp, not with iterator bins
	bool has_motif_vars() const;
	void define_r_vars(unsigned size);
    const Track_var *var(const char *var_name) const;

    bool is_seq_variable(unsigned ivar) const;

    // Per sequence vtrack, (lo, hi) such that a bin [s, e) reads [s + lo, e + hi):
    // its iterator shifts plus the scorer's read_extension(). Used by gextract.variants.
    std::vector<std::pair<int64_t, int64_t>> seq_read_offsets() const;

    // Helper methods to check variable function types
    static bool is_sequence_based_function(Track_var::Val_func func);
    static bool is_pwm_function(Track_var::Val_func func);
    static bool is_potts_function(Track_var::Val_func func);
    static bool is_kmer_function(Track_var::Val_func func);
    static bool is_masked_function(Track_var::Val_func func);
    static bool is_pwm_edit_distance_function(Track_var::Val_func func);
    static bool is_pwm_lse_edit_distance_function(Track_var::Val_func func);

	void set_vars(const GInterval &interval, unsigned idx);
	// object_val: not NULL if the interval is a part of one object of the iterator's track
	// (TrackExpression2DIterator::last_value), which is its value
	void set_vars(const GInterval2D &interval, const DiagonalBand &band, unsigned idx, const float *object_val = NULL);

	// Whether every variable is a track named as is - a dense track that is not a virtual track,
	// so no function, shift, filter or percentile - and there are no sequence, interval or value
	// variables. The value of an interval is then the mean of the track's bins it overlaps (see
	// TrackExprScanner::fill_bins_bulk).
	bool dense_tracks_only() const;

	// For dense_tracks_only() variables: sets slots idx, idx + 1, ... of every variable as set_vars()
	// sets them for intervals[0], intervals[1], ... (num_bins of them), the intervals of bins
	// first_bin, first_bin + 1, ... of a fixed-bin iterator of bin size bin_size, clipped to one
	// scope interval.
	void set_vars_bins(const GInterval *intervals, int64_t first_bin, int64_t bin_size, unsigned num_bins, unsigned idx);

	// For dense_tracks_only() variables: sets slots 0, ..., num_intervals - 1 of every variable as
	// set_vars() sets them for intervals[0], ..., intervals[num_intervals - 1], any 1D intervals. What
	// the intervals of each chromosome read is asked for ahead first (read_ahead).
	void set_vars_intervals(const GInterval *intervals, unsigned num_intervals);

	// Whether set_vars() reads a dense track: a track named as is or the source of a 1D virtual track
	bool reads_dense_tracks() const;

	// Asks the kernel to read ahead what the dense tracks, shifted or not, will read for these 1D
	// intervals, all of one chromosome, before any of it is read (ReadAhead.h), opening that
	// chromosome as set_vars() opens it; budget is lowered by the bytes asked for. What all the shifts
	// of a track read is asked for at once.
	void read_ahead(const GInterval *intervals, unsigned num_intervals, uint64_t &budget);

	// Whether every variable is the avg, sum, min or max of a dense track (a virtual track, shifted
	// or not, or the track named as is) with no filter, percentile, slice or 2D shift, there are no
	// sequence, interval or value variables, and the functions of every track and shift hold min or
	// max and one more: read_interval() then reduces each interval in one loop over its bins
	// (GenomeTrackFixedBin::read_interval), whatever the order of the variables.
	bool minmax_tracks_only() const;

	// For minmax_tracks_only() variables: sets slots idx, ..., idx + num_intervals - 1 of every
	// variable as set_vars() sets them for intervals[0], ..., intervals[num_intervals - 1], 1D
	// intervals of one chromosome.
	void set_vars_minmax(const GInterval *intervals, unsigned num_intervals, unsigned idx);

private:
    rdb::IntervUtils &m_iu;
    string                  m_groot;
	Track_vars              m_track_vars;
	Interv_vars             m_interv_vars;
	Value_vars              m_value_vars;
	Function_vars           m_function_vars;
	Track_n_imdfs           m_track_n_imdfs;
	Iterator_modifiers1D    m_imdfs1d;
	Iterator_modifiers2D    m_imdfs2d;
	GInterval               m_interval1d;
	GInterval2D             m_interval2d;
	DiagonalBand            m_band;

	// The iterator's own 2D track read without a shift, if the iterator gives the values of its objects
	// (TrackExpression2DIterator::value_track), and the value of the current object or NULL
	Track_n_imdf           *m_object_track{NULL};
	const float            *m_object_val{NULL};
	// The dim field keeps the DIM1 and DIM2 projections of one track apart: a master of an indexed
	// track moves to another chromosome when its projection does, and the other projection may stay
	// where it is.
	struct BackendKey {
		GenomeTrack::Type type;
		int chromid;
		std::string filename;
		int dim;  // Iterator_modifier1D::Dimension (DIM_NONE for 1D iterators)

		bool operator==(const BackendKey &other) const {
			return type == other.type && chromid == other.chromid && filename == other.filename && dim == other.dim;
		}
	};

	struct BackendKeyHash {
		size_t operator()(const BackendKey &k) const {
			size_t h = std::hash<int>()(static_cast<int>(k.type));
			h ^= std::hash<int>()(k.chromid) * 2654435761ULL;
			h ^= std::hash<std::string>()(k.filename) * 40503ULL;
			h ^= std::hash<int>()(k.dim) * 2246822519ULL;
			return h;
		}
	};

	std::unordered_map<BackendKey, std::shared_ptr<GenomeTrack>, BackendKeyHash> m_shared_1d_track_masters;

	// Persistent cache for indexed track backends, keyed by {type, track_dir, dim}.
	// Survives reset_shared_1d_track_masters() so that mmap can be reused across
	// chromosome transitions instead of re-mapping the entire track.dat each time.
	// The dim field distinguishes DIM1/DIM2 projections in 2D iterators so that
	// each projection gets its own master with independent chromosome state.
	struct IndexedBackendKey {
		GenomeTrack::Type type;
		std::string track_dir;
		int dim;  // Iterator_modifier1D::Dimension (DIM_NONE for 1D iterators)

		bool operator==(const IndexedBackendKey &other) const {
			return type == other.type && track_dir == other.track_dir && dim == other.dim;
		}
	};

	struct IndexedBackendKeyHash {
		size_t operator()(const IndexedBackendKey &k) const {
			size_t h = std::hash<int>()(static_cast<int>(k.type));
			h ^= std::hash<std::string>()(k.track_dir) * 40503ULL;
			h ^= std::hash<int>()(k.dim) * 2246822519ULL;
			return h;
		}
	};

	std::unordered_map<IndexedBackendKey, std::shared_ptr<GenomeTrack>, IndexedBackendKeyHash> m_indexed_track_backends;

	// Shared sequence fetcher for all sequence-based vtracks to enable caching
	GenomeSeqFetch          m_shared_seqfetch;
	SeqSubstitution         m_substitution;
	// The fetchers of the sequence virtual tracks that have edits, one each
	std::vector<std::unique_ptr<GenomeSeqFetch>> m_edit_seqfetches;
	// The literal edits by iterator row of this query, by the R table they were read from
	std::unordered_map<SEXP, std::shared_ptr<const SeqRowEdits>> m_row_edit_tables;
	bool                    m_has_row_edits{false};
	int64_t                 m_edit_row{-1};
	// A virtual track with edits by iterator row that the query left without literal edits
	string                  m_unresolved_row_edits;

	// Processors for different variable types (using pointers to avoid circular dependency)
	std::unique_ptr<TrackVarProcessor>       m_track_processor;
	std::unique_ptr<IntervVarProcessor>      m_interv_processor;
	std::unique_ptr<ValueVarProcessor>       m_value_processor;
	std::unique_ptr<SequenceVarProcessor>    m_sequence_processor;

	// Set by init(): whether any track variable is sequence based (PWM, k-mer, ...) and
	// whether any is not. set_vars() runs for every iterator interval, so it skips the
	// processors that have nothing to do.
	bool                                     m_has_sequence_vars{true};
	bool                                     m_has_track_vars{true};

	std::vector<float>                       m_bin_vals;  // set_vars_bins
	std::vector<float>                       m_minmax_vals;  // set_vars_minmax

	void                 parse_imdf(SEXP rvtrack, const string &vtrack, Iterator_modifier1D *imdf1d, Iterator_modifier2D *imdf2d);
	Iterator_modifier1D *add_imdf(const Iterator_modifier1D &imdf1d);
	Iterator_modifier2D *add_imdf(const Iterator_modifier2D &imdf2d);
	Track_n_imdf        &add_track_n_imdf(const string &track, GenomeTrack::Type track_type,
										  const vector<unsigned> &slice, GenomeTrackArrays::SliceFunctions slice_func, double slice_percentile,
										  const Iterator_modifier1D &imdf1d, const Iterator_modifier2D &imdf2d);
	Track_var           &add_track_var(const string &track);
	SEXP                 vtrack_row_edits(const string &vtrack);
	GenomeSeqFetch      *vtrack_seqfetch(Track_var &var, SEXP rvtrack, const string &vtrack);
	void                 add_vtrack_var(const string &track, SEXP rvtrack);
	Track_var           &add_vtrack_var_src_track(SEXP rvtrack, const string &vtrack, const string &track);
	Interv_var          &add_vtrack_var_src_interv(SEXP rvtrack, const string &vtrack, GIntervals &intervs1d, GIntervals2D &intervs2d);
	Value_var           &add_vtrack_var_src_value(SEXP rvtrack, const string &vtrack, GIntervals &intervs, vector<float> &vals);
	// Template function for attaching filter to any variable type with a 'filter' member
	template<typename VarType>
	void                 attach_filter_to_var(SEXP rvtrack, const string &vtrack, VarType &var);
	void                 register_track_functions();
	bool                 is_sequence_track_n_imdf(const Track_n_imdf &track_n_imdf) const;
	void                 reset_shared_1d_track_masters();
	std::shared_ptr<GenomeTrack> init_1d_track_with_shared_backend(const std::string &filename, int chromid, GenomeTrack::Type type, int dim);

	void start_chrom(const GInterval &interval);
	void start_chrom(const GInterval2D &interval);
	void set_vars(unsigned idx);


	bool is_var(const string &str, uint64_t start, uint64_t end) const { return (!start || !rdb::is_R_var_char(str[start - 1])) && (end == str.size() || !rdb::is_R_var_char(str[end])); }

    static int findListElementIndex(SEXP list, const char* name) {
        SEXP names = Rf_getAttrib(list, R_NamesSymbol);
        if (names == R_NilValue)
            rdb::verror("List must have named elements");
            
        int len = Rf_length(list);
        for (int i = 0; i < len; i++) {
            if (strcmp(CHAR(STRING_ELT(names, i)), name) == 0)
                return i;
        }
        return -1;  // Element not found
    }
};


// -------------------------------------------------- IMPLEMENTATION -------------------------------------------------------

inline bool TrackExpressionVars::Iterator_modifier1D::operator==(const Iterator_modifier1D &o) const
{
	return dim == o.dim && sshift == o.sshift && eshift == o.eshift;
}

inline void TrackExpressionVars::Iterator_modifier1D::transform(const GInterval &interv, const GenomeChromKey &chromkey)
{
	interval.chromid = interv.chromid;
	interval.start = max(interv.start + sshift, (decltype(interv.start + sshift))0);
	interval.end = min(interv.end + eshift, (int64_t)chromkey.get_chrom_size(interv.chromid));
	interval.strand = interv.strand;
	out_of_range = interval.start >= interval.end;
}

inline void TrackExpressionVars::Iterator_modifier1D::transform(const GInterval2D &interv, const GenomeChromKey &chromkey)
{
	return dim == DIM1 ?
			transform(GInterval(interv.chromid1(), interv.start1(), interv.end1(), 0), chromkey) :
				transform(GInterval(interv.chromid2(), interv.start2(), interv.end2(), 0), chromkey);
}

inline bool TrackExpressionVars::Iterator_modifier2D::operator==(const Iterator_modifier2D &o) const
{
	return sshift1 == o.sshift1 && eshift1 == o.eshift1 && sshift2 == o.sshift2 && eshift2 == o.eshift2;
}

inline void TrackExpressionVars::Iterator_modifier2D::transform(const GInterval2D &interv, const GenomeChromKey &chromkey)
{
	int64_t start1 = max(interv.start1() + sshift1, (decltype(interv.start1() + sshift1))0);
	int64_t end1 = min(interv.end1() + eshift1, (int64_t)chromkey.get_chrom_size(interv.chromid1()));
	int64_t start2 = max(interv.start2() + sshift2, (decltype(interv.start2() + sshift2))0);
	int64_t end2 = min(interv.end2() + eshift2, (int64_t)chromkey.get_chrom_size(interv.chromid2()));
	interval.set(interv.chromid1(), start1, end1, interv.chromid2(), start2, end2);
	out_of_range = start1 >= end1 || start2 >= end2;
}

inline const TrackExpressionVars::Track_var *TrackExpressionVars::var(const char *var_name) const
{
    for (Track_vars::const_iterator ivar = m_track_vars.begin(); ivar != m_track_vars.end(); ivar++) {
        if (ivar->var_name == var_name)
            return &*ivar;
    }
    return NULL;
}

inline bool TrackExpressionVars::is_seq_variable(unsigned ivar) const {
    return m_track_vars[ivar].val_func == Track_var::PWM ||
           m_track_vars[ivar].val_func == Track_var::PWM_MAX ||
           m_track_vars[ivar].val_func == Track_var::PWM_MAX_POS ||
           m_track_vars[ivar].val_func == Track_var::PWM_COUNT ||
           m_track_vars[ivar].val_func == Track_var::KMER_COUNT ||
           m_track_vars[ivar].val_func == Track_var::KMER_FRAC ||
           m_track_vars[ivar].val_func == Track_var::MASKED_COUNT ||
           m_track_vars[ivar].val_func == Track_var::MASKED_FRAC ||
           m_track_vars[ivar].val_func == Track_var::PWM_EDIT_DISTANCE ||
           m_track_vars[ivar].val_func == Track_var::PWM_EDIT_DISTANCE_POS ||
           m_track_vars[ivar].val_func == Track_var::PWM_MAX_EDIT_DISTANCE ||
           m_track_vars[ivar].val_func == Track_var::PWM_EDIT_DISTANCE_LSE ||
           m_track_vars[ivar].val_func == Track_var::PWM_EDIT_DISTANCE_LSE_POS ||
           m_track_vars[ivar].val_func == Track_var::PWM_N_MUTATIONS ||
           m_track_vars[ivar].val_func == Track_var::POTTS ||
           m_track_vars[ivar].val_func == Track_var::POTTS_MAX ||
           m_track_vars[ivar].val_func == Track_var::POTTS_MAX_POS ||
           m_track_vars[ivar].val_func == Track_var::POTTS_COUNT;
}

inline bool TrackExpressionVars::has_motif_vars() const {
    for (const Track_var &var : m_track_vars) {
        if (is_pwm_function(var.val_func) || is_pwm_edit_distance_function(var.val_func) || is_potts_function(var.val_func))
            return true;
    }
    return false;
}

// Helper methods to check variable function types
inline bool TrackExpressionVars::is_sequence_based_function(Track_var::Val_func func) {
    return func == Track_var::PWM || func == Track_var::PWM_MAX ||
           func == Track_var::PWM_MAX_POS || func == Track_var::PWM_COUNT ||
           func == Track_var::KMER_COUNT || func == Track_var::KMER_FRAC ||
           func == Track_var::MASKED_COUNT || func == Track_var::MASKED_FRAC ||
           func == Track_var::PWM_EDIT_DISTANCE ||
           func == Track_var::PWM_EDIT_DISTANCE_POS ||
           func == Track_var::PWM_MAX_EDIT_DISTANCE ||
           func == Track_var::PWM_EDIT_DISTANCE_LSE ||
           func == Track_var::PWM_EDIT_DISTANCE_LSE_POS ||
           func == Track_var::PWM_N_MUTATIONS ||
           func == Track_var::POTTS || func == Track_var::POTTS_MAX ||
           func == Track_var::POTTS_MAX_POS || func == Track_var::POTTS_COUNT;
}

inline bool TrackExpressionVars::is_pwm_function(Track_var::Val_func func) {
    return func == Track_var::PWM || func == Track_var::PWM_MAX ||
           func == Track_var::PWM_MAX_POS || func == Track_var::PWM_COUNT;
}

inline bool TrackExpressionVars::is_potts_function(Track_var::Val_func func) {
    return func == Track_var::POTTS || func == Track_var::POTTS_MAX ||
           func == Track_var::POTTS_MAX_POS || func == Track_var::POTTS_COUNT;
}

inline bool TrackExpressionVars::is_pwm_edit_distance_function(Track_var::Val_func func) {
    return func == Track_var::PWM_EDIT_DISTANCE ||
           func == Track_var::PWM_EDIT_DISTANCE_POS ||
           func == Track_var::PWM_MAX_EDIT_DISTANCE ||
           func == Track_var::PWM_EDIT_DISTANCE_LSE ||
           func == Track_var::PWM_EDIT_DISTANCE_LSE_POS ||
           func == Track_var::PWM_N_MUTATIONS;
}

inline bool TrackExpressionVars::is_pwm_lse_edit_distance_function(Track_var::Val_func func) {
    return func == Track_var::PWM_EDIT_DISTANCE_LSE ||
           func == Track_var::PWM_EDIT_DISTANCE_LSE_POS;
}

inline bool TrackExpressionVars::is_kmer_function(Track_var::Val_func func) {
    return func == Track_var::KMER_COUNT || func == Track_var::KMER_FRAC;
}

inline bool TrackExpressionVars::is_masked_function(Track_var::Val_func func) {
    return func == Track_var::MASKED_COUNT || func == Track_var::MASKED_FRAC;
}

#endif /* TRACKEXPRESSIONVARS_H_ */
