#ifndef PWM_SCORER_H_
#define PWM_SCORER_H_

#include <string>
#include <memory>
#include <vector>
#include <deque>
#include <limits>
#include "GenomeSeqScorer.h"
#include "DnaPSSM.h"
#include "utils/RunningLogSumExp.h"
#include "utils/RunningMaxDeque.h"
#include "PwmFastScan.h"

class PWMScorer : public GenomeSeqScorer
{
public:
    enum ScoringMode
    {
        TOTAL_LIKELIHOOD,   // Integrated log-likelihood across all positions
        MAX_LIKELIHOOD,     // Maximum log-likelihood score
        MAX_LIKELIHOOD_POS, // Position of maximum log-likelihood
        MOTIF_COUNT         // Count of positions exceeding threshold
    };

    PWMScorer(const DnaPSSM &pssm, const std::string &genome_root, bool extend = true,
              ScoringMode mode = TOTAL_LIKELIHOOD, char strand = 1,
              const std::vector<float>& spat_factor = std::vector<float>(),
              int spat_bin_size = 1, float score_thresh = 0.0f);

    // Constructor with shared sequence fetcher for caching
    PWMScorer(const DnaPSSM &pssm, GenomeSeqFetch* shared_seqfetch, bool extend = true,
              ScoringMode mode = TOTAL_LIKELIHOOD, char strand = 1,
              const std::vector<float>& spat_factor = std::vector<float>(),
              int spat_bin_size = 1, float score_thresh = 0.0f);

    // Score a genomic interval using the PWM
    double score_interval(const GInterval &interval, const GenomeChromKey &chromkey) override;

    // Create PSSM from R matrix with columns A, C, G, T
    static DnaPSSM create_pssm_from_matrix(SEXP matrix);

    // Invalidate sliding window cache
    void invalidate_cache();

    // Best per-anchor score seen by the LAST score_interval() call in
    // MAX_LIKELIHOOD_POS mode, or -inf when that call found no scorable
    // anchor (and so returned NaN). A position on its own cannot be compared
    // between two intervals, so an aggregation over a gvtrack.filter's parts
    // needs the score to decide which part's position to report - the same
    // role PWMLseEditDistanceScorer::get_last_*() and
    // PottsScorer::get_last_max_score() play for their families. Only
    // MAX_LIKELIHOOD_POS maintains it; every other mode returns its score
    // directly.
    double get_last_max_score() const { return m_last_max_score; }

    // One window that passes the threshold of a MOTIF_COUNT scorer: exactly
    // the windows pwm.count counts over the same interval.
    struct Hit {
        int64_t start;   // genomic start of the window (0-based)
        int64_t end;     // start + motif length
        int strand;      // 1 or -1: the strand read alone, or the better one under bidirect
        float score;     // the thresholded score (strand union under bidirect)
    };

    // Append the hits of a MOTIF_COUNT scorer over `interval` to `hits`, in
    // ascending genomic order. Returns false where score_interval() would
    // return NaN (no anchor).
    bool collect_hits(const GInterval &interval, const GenomeChromKey &chromkey, std::vector<Hit> &hits);

protected:
    int64_t pattern_length() const override { return (int64_t)m_pssm.size(); }

private:
    // Sliding window cache for contiguous intervals
    struct SlideCache {
        int chromid = -1;
        char strand_mode = 0;     // 1=plus, -1=minus, 0=both
        bool valid = false;
        // Geometry is recorded even when the aggregators are not built, so the
        // NEXT call can measure a stride and decide to build them. Without the
        // split, declining once left the cache invalid, the following call saw
        // stride == 0 again, and an overlapping-window scan never bootstrapped
        // - 1.1 Mb windows stepping 1 kb ran 24x slower than master.
        bool populated = false;
        int64_t last_interval_start = -1;
        int64_t last_interval_end = -1;
        size_t last_i_min = 0;
        size_t last_i_max = 0;
        size_t window_size = 0;
        size_t pos0 = 0;
        size_t stride = 0;

        // Mode-specific aggregators
        RunningLogSumExp rlse;
        RunningMaxDeque  rmax;
        std::deque<uint8_t> hits;
        int hit_count = 0;
    };

    // Spatial sliding window cache with bin-aware delta updates
    struct SpatSlideCache {
        // Geometry / semantics
        int chromid = -1;
        char strand_mode = 0;
        int64_t last_interval_start = -1;
        int64_t last_interval_end = -1;
        size_t last_i_min = 0;
        size_t last_i_max = 0;
        size_t W = 0;          // window length (# evaluated positions)
        int B = 1;             // spatial bin size (bp)
        size_t bins = 0;       // number of spatial bins we maintain
        bool valid = false;

        // Ring buffer head: j=0 (new window) is ring index 'head'
        size_t head = 0;

        // Motif caches (contiguous, hot arrays)
        std::vector<float> motif_fwd;    // size W (log-like)
        std::vector<float> motif_rc;     // size W (log-like)
        std::vector<uint8_t> has_fwd;    // 0/1 per j
        std::vector<uint8_t> has_rc;     // 0/1

        // TOTAL (log-sum-exp) per-bin accumulators
        std::vector<double> bin_anchor;  // a_b
        std::vector<double> bin_sum_fwd; // s_b^f = sum exp(m_fwd - a_b)
        std::vector<double> bin_sum_rc;  // s_b^r = sum exp(m_rc  - a_b)
        std::vector<uint8_t> bin_dirty;  // 1 if this bin must be recomputed from scratch

        // MAX / MAX_POS per-bin max of motif-only
        struct BinMax {
            float val = -std::numeric_limits<float>::infinity();
            int idx = -1;     // ring index
            int dir = +1;     // +1 or -1
        };
        std::vector<BinMax> bin_max;

        // COUNT per-bin hit counts (position-level)
        std::vector<int> bin_hits_pos;
    };

    // Sliding window methods
    // The largest window the sliding cache will materialise, in anchors.
    //
    // Seeding costs ~21 bytes per anchor (three vectors plus the two
    // aggregators), which used to be bounded because the scan itself stopped
    // after a million anchors. Removing that cap in 5.11.27 made the scan
    // correct and the allocation unbounded: a whole-chromosome iterator on
    // mm10 chr1 took `pwm` from 0.49 GB to 4.24 GB, and every forked process
    // pays it again. A window this large can only be reused by an iterator
    // whose next interval starts inside it, which no whole-chromosome or
    // tiling scan does - so past this size the cache is pure cost and the
    // answer is computed without it. The scan still covers every anchor.
    static const size_t MAX_CACHED_WINDOW_ANCHORS = 1000000;

    double score_with_sliding_window(const std::string& target, const GInterval& original_interval,
                                     const GInterval& expanded_interval,
                                     size_t i_min, size_t i_max, size_t motif_len,
                                     const GenomeChromKey& chromkey);
    double reduce_window(const std::string& target, const GInterval& expanded_interval,
                         size_t i_min, size_t i_max, size_t motif_len);
    double seed_sliding_window(const std::string& target, const GInterval& original_interval,
                              const GInterval& expanded_interval,
                              size_t i_min, size_t i_max, size_t motif_len, bool populate);
    double try_slide_window(const std::string& target, const GInterval& original_interval,
                           const GInterval& expanded_interval,
                           size_t i_min, size_t i_max, size_t motif_len, size_t stride,
                           const GenomeChromKey& chromkey);

    // Scores of the anchors ahead of a plus-strand pwm slide (see scores_ahead())
    struct AheadScores {
        int chromid = -1;             // -1: none
        int64_t start = 0;            // genomic start of the anchor of vals[0]
        std::vector<char> letters;    // the read
        std::string seq;              // the same letters
        std::vector<float> vals;      // one value per anchor whose window fits in seq
    };
    static const size_t kAheadAnchors = 4096;
    const float* scores_ahead(const std::string& target, const GInterval& expanded_interval,
                              size_t in_lo, size_t n, const GenomeChromKey& chromkey);

    // Spatial sliding window methods
    bool can_use_spatial_sliding(const GInterval& orig, const GInterval& expd,
                                 size_t i_min, size_t i_max, size_t motif_len,
                                 size_t& stride) const;

    void spat_seed(const std::string& target, const GInterval& expd,
                   size_t i_min, size_t i_max, size_t motif_len);

    // i_in_target: sequence offset of the anchor entering the window on THIS
    // one-position step. The caller advances by `stride` positions by calling
    // this `stride` times, so it differs per call and cannot be derived from
    // i_min/i_max alone.
    void spat_slide_once(const std::string& target, const GInterval& expd,
                         size_t i_min, size_t i_max, size_t motif_len,
                         size_t i_in_target);

    // Answers (return the window's score for the current mode)
    double spat_answer_TOTAL();
    double spat_answer_MAX();
    double spat_answer_MAXPOS(const std::string& target, const GInterval& expd, size_t motif_len, size_t i_min);
    double spat_answer_COUNT() const;

    // Ring buffer and bin helpers
    inline size_t ring_idx_from_j(size_t j) const;
    inline size_t j_from_ring_idx(size_t ridx) const;
    inline size_t bin_of_j(size_t j) const;

    void compute_motif_at(const std::string& target, size_t i_in_target,
                          float& fwd, float& rc, uint8_t& has_fwd, uint8_t& has_rc);

    // TOTAL per-bin maintenance
    void bin_total_recompute(size_t b);
    void bin_total_add(size_t b, float m, bool is_rc);
    void bin_total_remove(size_t b, float m, bool is_rc);

    // MAX / MAX_POS per-bin maintenance
    // exclude_ridx: a ring slot to ignore during the rescan. The element being
    // evicted or moved to another bin is still physically in the ring and still
    // maps into this bin, so without excluding it the rescan simply re-selects it.
    void bin_max_maybe_recompute(size_t b, int exclude_ridx = -1);
    void bin_max_consider(size_t b, float m, int ridx, int dir);

    // COUNT helper
    inline bool is_hit(float m, size_t b) const;
    inline float combined_motif_score(size_t ridx) const;
    
    // Scoring methods
    double score_without_spatial(const std::string& target, int64_t motif_length);
    double score_with_spatial(const std::string& target, int64_t motif_length);
    
    // Motif counting
    double count_motif_hits_no_spatial(const std::string& target, size_t motif_length);
    double count_motif_hits_with_spatial(const std::string& target, size_t motif_length);
    
    // Position finding
    double get_max_likelihood_pos_with_spatial(const std::string& target, size_t motif_length);
    double compute_position_result(size_t index, size_t target_length, size_t motif_length, int direction) const;
    
    // Window skipping for the thresholded and maximum modes (PwmFastScan.h).
    // The scanner proves which windows cannot reach a cut; the survivors are
    // scored by the unchanged code, so every result is bit-identical.
    void init_bound_scanner();
    template <class Fn>
    void visit_anchors(const std::string& target, size_t lo, size_t hi, bool tf, bool tr,
                       const double& cut, Fn&& fn);
    // Which strands of the TARGET a scan reads, given the strands it reads in
    // original-genome meaning (the target is reverse-complemented on the minus
    // strand): tf for calc_like(), tr for calc_like_rc().
    void target_strands(bool scan_fwd, bool scan_rev, bool& tf, bool& tr) const;
    // DnaPSSM::max_like_match() with skipping: the same result, bit for bit.
    size_t max_like_match_fast(const std::string& target, float& best_logp, int& best_dir,
                               bool combine_strands);
    // The anchors of `target` that pass the MOTIF_COUNT threshold, with their score and strand.
    void hits_in_range(const std::string& target, size_t lo, size_t hi,
                       std::vector<size_t>& idx, std::vector<float>& score, std::vector<int>& dir);
    // Geometry shared by score_interval() and collect_hits(): reads the target of
    // `expanded_interval` and the anchor range inside it. Returns 0 when there are
    // anchors, 1 for NaN with the caches kept, 2 for NaN with the caches dropped.
    int prepare_target(const GInterval& interval, const GenomeChromKey& chromkey,
                       const GInterval& expanded_interval, std::string& target,
                       size_t& i_min, size_t& i_max);

    // Block scoring for the loops that score every anchor. score_block() gives
    // the calc_like() and calc_like_rc() of up to kScoreBlock consecutive
    // anchors, bit for bit; for_scored_anchors() walks a range through it.
    static const size_t kScoreBlock = 256;
    void init_block_tables();
    void score_block(const std::string& target, size_t i0, size_t n, bool want_rc, float* fwd, float* rc);
    template <class Fn>
    void for_scored_anchors(const std::string& target, size_t lo, size_t hi, bool want_rc, bool descending,
                            Fn&& fn);

    // Utilities
    inline float get_spatial_log_factor(size_t pos_index) const;
    inline size_t spat_pos(size_t i) const;

    // Core members
    DnaPSSM m_pssm;
    ScoringMode m_mode;
    float m_score_thresh = 0.0f;

    // See get_last_max_score(). Reset at the top of every score_interval().
    double m_last_max_score = -std::numeric_limits<double>::infinity();

    // spat_min/spat_max as given: offsets of the first and last anchor from the interval start, in forward
    // order. On the minus strand the target is reverse-complemented, and score_interval() sets m_pssm's range
    // to the same anchors in target indices.
    int m_fwd_min_range = 0;
    int m_fwd_max_range = DnaPSSM::NO_RANGE_CAP;

    // Spatial weighting
    bool m_use_spat = false;
    std::vector<float> m_spat_log_factors;
    int m_spat_bin_size = 1;

    // Window skipping (see init_bound_scanner)
    pwm_fast_scan::BoundScanner m_bound;
    float m_spat_log_max = 0.0f;   // the largest spatial log factor, 0 without spatial weights

    // Block scoring (see init_block_tables)
    bool m_block_ok = false;
    std::vector<float> m_block_wf;       // 5 weights per column: A, C, G, T, any other letter
    std::vector<float> m_block_wr;       // the same for calc_like_rc(): column m-1-k, complemented
    std::vector<uint8_t> m_block_codes;  // the letter codes of one block

    // Cache
    SlideCache m_slide;
    AheadScores m_ahead;
    SpatSlideCache m_spat_slide;
};

#endif // PWM_SCORER_H_
