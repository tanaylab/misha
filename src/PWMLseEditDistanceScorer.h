#ifndef PWM_LSE_EDIT_DISTANCE_SCORER_H_
#define PWM_LSE_EDIT_DISTANCE_SCORER_H_

#include <string>
#include <vector>
#include <cmath>
#include <limits>
#include <queue>
#include "GenomeSeqScorer.h"
#include "DnaPSSM.h"
#include "PWMEditDistanceScorer.h"

/**
 * PWMLseEditDistanceScorer: Computes LSE-mode edit distance for PWM.
 *
 * Given an interval with sequence, the LSE score is F = log(sum(exp(S_p)))
 * where S_p is the PWM score at start position p. This scorer finds the
 * minimum number of base edits (substitutions) to bring F above or below
 * score.thresh, depending on the direction parameter.
 *
 * Algorithm:
 *  - Exhaustive search for k <= 2 (O(RL^2), provably optimal)
 *  - Beam search with partition function tracking for k >= 3 (heuristic)
 *
 * Supported return modes:
 *  - LSE_EDIT_DISTANCE:     minimum edits to reach the threshold
 *  - LSE_EDIT_DISTANCE_POS: position of the most impactful single edit
 */
class PWMLseEditDistanceScorer : public GenomeSeqScorer
{
public:
    enum class Mode {
        LSE_EDIT_DISTANCE,
        LSE_EDIT_DISTANCE_POS
    };

    using Direction = PWMEditDistanceScorer::Direction;

    /**
     * Constructor
     * @param pssm The Position-Specific Scoring Matrix
     * @param shared_seqfetch Shared sequence fetcher for caching
     * @param threshold LSE score threshold to reach
     * @param max_edits Maximum edits to consider (-1 = unlimited)
     * @param extend Allow motif to extend beyond interval boundaries
     * @param strand Strand mode (0=both, 1=forward, -1=reverse)
     * @param mode Return mode
     * @param score_min Minimum LSE score filter (NaN = no filter)
     * @param score_max Maximum LSE score filter (NaN = no filter)
     * @param direction ABOVE = min edits to bring F >= threshold;
     *                  BELOW = min edits to bring F <= threshold
     */
    PWMLseEditDistanceScorer(const DnaPSSM& pssm,
                             GenomeSeqFetch* shared_seqfetch,
                             float threshold,
                             int max_edits = -1,
                             bool extend = true,
                             char strand = 0,
                             Mode mode = Mode::LSE_EDIT_DISTANCE,
                             float score_min = std::numeric_limits<float>::quiet_NaN(),
                             float score_max = std::numeric_limits<float>::quiet_NaN(),
                             Direction direction = Direction::ABOVE);

    /**
     * Score a genomic interval - returns minimum edits or position
     */
    double score_interval(const GInterval& interval, const GenomeChromKey& chromkey) override;

    float get_last_min_edits() const { return m_last_min_edits; }

protected:
    int64_t pattern_length() const override { return (int64_t)m_pssm.length(); }

private:
    DnaPSSM m_pssm;
    float m_threshold;
    double m_target = 0.0;  // the threshold of the search at hand (edit_search_threshold() for a single window)
    int m_max_edits;
    Mode m_mode;
    Direction m_direction;
    float m_score_min;
    float m_score_max;
    float m_last_min_edits;

    // Precomputed tables
    std::vector<float> m_col_max_scores;  // max score per column
    std::vector<float> m_col_min_scores;  // min score per column (for BELOW direction)
    float m_S_max;                        // sum of column maxima
    float m_S_min;                        // sum of column minima (for BELOW direction)

    /**
     * Precompute column maxima (called once in constructor)
     */
    void precompute_tables();

    /**
     * Convert base character to index (A=0, C=1, G=2, T=3, unknown=4)
     */
    inline int base_to_index(char base) const {
        switch (base) {
            case 'A': case 'a': return 0;
            case 'C': case 'c': return 1;
            case 'G': case 'g': return 2;
            case 'T': case 't': return 3;
            default: return 4;
        }
    }

    inline char complement_base(char base) const {
        switch (base) {
            case 'A': case 'a': return 'T';
            case 'C': case 'c': return 'G';
            case 'G': case 'g': return 'C';
            case 'T': case 't': return 'A';
            default: return 'N';
        }
    }

    inline bool should_scan_forward() const {
        return m_pssm.is_bidirect() || m_strand >= 0;
    }

    inline bool should_scan_reverse() const {
        return m_pssm.is_bidirect() || m_strand <= 0;
    }

    /**
     * Encode position (1-based, signed by strand when bidirect)
     */
    double encode_position(size_t index, size_t target_length, size_t motif_length, int direction) const;


    // best_pos is double: a float holds integers exactly only up to 2^24 (~16.7 Mb)
    struct LseResult {
        float min_edits = std::numeric_limits<float>::quiet_NaN();
        double best_pos = std::numeric_limits<double>::quiet_NaN();
        int best_edit_index = -1;    // genomic index of best single edit
        int best_edit_direction = 1; // direction for the best single edit position
    };

    /**
     * Core LSE edit distance algorithm for one strand direction.
     * @param seq The full sequence string
     * @param interval_length Length of the original interval
     * @param reverse Whether to reverse-complement
     * @return LseResult with min_edits and best position
     */
    LseResult compute_lse_edit_distance(const std::string& seq,
                                         size_t interval_length,
                                         bool reverse,
                                         bool joint = false);

    // Windows of one search: forward windows w = p for each start p, and, in a joint search (bidirect), the
    // reverse-strand windows w = N + p of the same starts, read on the same forward sequence, so that one
    // substitution changes both strands and F is the strand-combined LSE the pwm vtrack returns.
    int m_ndirs = 1;

    // m_logp[i * 5 + b]: log-probability of base b (0-3) in motif column i; b = 4 is an unknown base (the
    // column mean, as single precision computed it before)
    std::vector<double> m_logp;

    // A PSSM with zeros (and no prior): log(0) is kept in m_logp as LOG_ZERO, so far below any score that
    // the weight of a window holding a zero is 0, yet finite: substituting the zero away gives the window
    // its score back. Scores of LOG_ZERO / 2 or less stand for -Inf.
    static constexpr double LOG_ZERO = -1e6;

    // Z less a change that leaves this part of it or less is mostly the rounding error of the
    // subtraction: the weights are summed anew instead.
    static constexpr double MIN_Z_LEFT = 1e-3;
    bool m_has_zeros = false;

    // F once base y is substituted at q, or its highest window score if no window has a weight then (a
    // value <= LOG_ZERO / 2, which still tells edit sets that leave fewer zeros from others)
    double edited_F(int q, int y, const std::vector<int>& seq_bases, const std::vector<double>& S_p,
                    const std::vector<double>& A_p, double Z, double m, double dz, int N, int L) const;

    // exp and expm1 of what substituting base y (0-3) for base cur (0-4) adds to the score of a window that
    // reads the position in column col, at sub_idx(col, cur, y). Empty for a PSSM with zeros, whose
    // searches go through the scores.
    std::vector<double> m_sub_exp;
    std::vector<double> m_sub_expm1;
    static inline size_t sub_idx(int col, int cur, int y) { return (static_cast<size_t>(col) * 5 + cur) * 4 + y; }

    // The index of that entry for window w and a substitution of y for cur at sequence position q: a
    // reverse-strand window reads the complements
    inline size_t sub_idx_of(int w, int q, int cur, int y, int N, int L) const {
        if (w < N)
            return sub_idx(q - w, cur, y);
        return sub_idx(L - 1 - (q - (w - N)), cur == 4 ? 4 : 3 - cur, 3 - y);
    }

    // Score of window w at sequence position q holding base b
    inline double win_score(int w, int q, int b, int N, int L) const {
        if (w < N)
            return m_logp[(q - w) * 5 + b];
        return m_logp[(L - 1 - (q - (w - N))) * 5 + (b == 4 ? 4 : 3 - b)];
    }

    // Reported position of an edit at q to base y. direction is the pass (1 or -1) of a one-strand search;
    // 0 marks a joint search, where the edit moves both strands and is signed by the one it moves more.
    double edit_position(int q, int y, const std::vector<int>& seq_bases, const std::vector<double>& S_p,
                         const std::vector<double>& A_p, double m, int N, int L, int direction) const;

    /**
     * Initialize per-start scores and partition function
     * @param seq_bases Resolved sequence bases (already reverse-complemented if needed)
     * @param N Number of starts
     * @param[out] S_p Per-start scores
     * @param[out] A_p Shifted weights exp(S_p - m)
     * @param[out] Z Partition function sum
     * @param[out] m Shift (max S_p)
     * @param[out] F LSE score log(Z) + m
     */
    void init_partition(const std::vector<int>& seq_bases,
                        int N, int L,
                        std::vector<double>& S_p,
                        std::vector<double>& A_p,
                        double& Z, double& m, double& F) const;

    /**
     * Compute DeltaZ for a single edit at position q -> base y
     * @param q Genomic position (0-based in resolved sequence)
     * @param y_idx Target base index (0-3)
     * @param seq_bases Current resolved sequence bases
     * @param S_p Current per-start scores
     * @param A_p Current shifted weights
     * @param m Current shift
     * @param N Number of starts
     * @param L Motif length
     * @return Change in Z from this edit
     */
    double compute_delta_z(int q, int y_idx,
                           const std::vector<int>& seq_bases,
                           const std::vector<double>& S_p,
                           const std::vector<double>& A_p,
                           double m,
                           int N, int L) const;

    /**
     * Apply an edit: update seq_bases, A_p, Z, S_p
     * @param[in,out] Z_peak The highest Z since it was last summed over the windows: its rounding error
     *                is relative to that. Where little of it is left, everything is computed from S_p anew.
     */
    void apply_edit(int q, int y_idx,
                    std::vector<int>& seq_bases,
                    std::vector<double>& S_p,
                    std::vector<double>& A_p,
                    double& Z, double& Z_peak, double& m,
                    int N, int L);

    /**
     * Try exhaustive k=1: check all single edits
     * @return number of edits (1) if found, or NaN if no single edit suffices
     */
    LseResult try_k1_exhaustive(const std::vector<int>& seq_bases,
                                 const std::vector<double>& S_p,
                                 const std::vector<double>& A_p,
                                 double Z, double m, double F,
                                 int N, int L,
                                 size_t target_length, size_t motif_length,
                                 int direction) const;

    /**
     * Try exhaustive k=2: check all pairs of edits
     */
    LseResult try_k2_exhaustive(const std::vector<int>& seq_bases,
                                 const std::vector<double>& S_p,
                                 const std::vector<double>& A_p,
                                 double Z, double m, double F,
                                 int N, int L, int R,
                                 size_t target_length, size_t motif_length,
                                 int direction) const;

    /**
     * Beam search for k >= 3: the best edit sets of d substitutions at d distinct positions, for d = 1, 2,
     * ..., until one reaches the threshold. The count it returns is an upper bound on the minimum, and NaN
     * means it found no solution within max_edits.
     */
    LseResult beam_search(const std::vector<int>& seq_bases,
                          const std::vector<double>& S_p,
                          const std::vector<double>& A_p,
                          double Z, double m,
                          int N, int L, int R,
                          int direction);
};

#endif // PWM_LSE_EDIT_DISTANCE_SCORER_H_
