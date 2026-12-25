#ifndef R_NO_REMAP
#  define R_NO_REMAP
#endif

#include <cstdint>
#include "CpuCount.h"
#include "port.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <climits>
#include <cstring>
#include <unistd.h>

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Arith.h>

#include "DnaPSSM.h"
#include "PWMScorer.h"
#include "PwmCoreParams.h"
#include "PwmFastScan.h"
#include "GenomeUtils.h"
#include "rdbinterval.h"
#include "rdbutils.h"

static const double kLogQuarter = std::log(0.25);

// Enum for PWM scoring mode — avoids string comparison in hot loops
enum PwmMode { PWM_LSE, PWM_MAX, PWM_COUNT, PWM_POS };

static PwmMode parse_pwm_mode(const std::string& mode) {
    if (mode == "lse") return PWM_LSE;
    if (mode == "max") return PWM_MAX;
    if (mode == "count") return PWM_COUNT;
    if (mode == "pos") return PWM_POS;
    return PWM_MAX; // default
}

// Helper struct for score results
struct ScoreResult {
    double value;
    bool has_pos;
    int pos_1based;
    int strand;  // +1 or -1

    ScoreResult() : value(0.0), has_pos(false), pos_1based(NA_INTEGER), strand(1) {}
};

// Gap character set for fast lookup
struct GapCharset {
    bool is_gap[256];

    GapCharset() {
        for (int i = 0; i < 256; ++i) {
            is_gap[i] = false;
        }
    }

    void add_gap_char(char c) {
        // (sequences are compared in upper case)
        is_gap[::toupper(static_cast<unsigned char>(c))] = true;
    }
};

// Neutral character set for fast O(1) lookup
struct NeutralCharset {
    bool is_neutral[256];

    NeutralCharset() {
        for (int i = 0; i < 256; ++i) {
            is_neutral[i] = false;
        }
    }

    void add_neutral_char(char c) {
        // (sequences are compared in upper case)
        is_neutral[::toupper(static_cast<unsigned char>(c))] = true;
    }

    bool check(char c) const {
        return is_neutral[static_cast<unsigned char>(c)];
    }
};

// Gap projector: creates a compacted view of a sequence with gaps removed
struct GapProjector {
    std::string comp;                // compacted sequence (non-gap bases, uppercased)
    std::vector<int> log_to_phys;    // mapping from logical (compacted) to physical indices (0-based)

    // Build projector from a physical range (inclusive, 0-based)
    static GapProjector build(const std::string& full, const GapCharset& gaps,
                             int phys_lo0, int phys_hi0) {
        GapProjector gp;
        gp.comp.reserve(phys_hi0 - phys_lo0 + 1);
        gp.log_to_phys.reserve(phys_hi0 - phys_lo0 + 1);

        for (int i = phys_lo0; i <= phys_hi0; ++i) {
            char c = full[i];
            if (!gaps.is_gap[static_cast<unsigned char>(c)]) {
                gp.comp.push_back(::toupper(c));
                gp.log_to_phys.push_back(i);
            }
        }

        return gp;
    }

    // Find first logical index j where log_to_phys[j] >= phys0
    // Returns -1 if no such index exists
    int first_log_ge_phys(int phys0) const {
        auto it = std::lower_bound(log_to_phys.begin(), log_to_phys.end(), phys0);
        if (it == log_to_phys.end()) return -1;
        return static_cast<int>(it - log_to_phys.begin());
    }

    // Find last logical index j such that log_to_phys[j+w-1] <= phys0
    // Returns -1 if no such index exists
    int last_log_window_end_le_phys(int phys0, int w) const {
        if (static_cast<int>(comp.size()) < w) return -1;

        // We need log_to_phys[j+w-1] <= phys0
        // So we need j+w-1 <= index where log_to_phys[index] <= phys0
        // Which means j <= (index - w + 1)
        auto it = std::upper_bound(log_to_phys.begin(), log_to_phys.end(), phys0);
        if (it == log_to_phys.begin()) return -1;
        --it;  // Now points to last element <= phys0

        int max_end_idx = static_cast<int>(it - log_to_phys.begin());
        int j_max = max_end_idx - w + 1;

        if (j_max < 0) return -1;
        return j_max;
    }
};

// Helper to convert R character to upper case std::string
static std::string r_string_to_upper(const char* cstr) {
    std::string s(cstr);
    std::transform(s.begin(), s.end(), s.begin(), ::toupper);
    return s;
}

// Helper to get integer from SEXP with bounds checking
static int get_int_elem(SEXP r_vec, int idx, int default_val) {
    if (Rf_isNull(r_vec) || Rf_length(r_vec) == 0) {
        return default_val;
    }
    int len = Rf_length(r_vec);
    int actual_idx = idx % len;  // recycle
    int val = INTEGER(r_vec)[actual_idx];
    return (val == NA_INTEGER) ? default_val : val;
}

// Allowed window starts (0-based) for a 1-based ROI, by the rule of the
// sequence virtual tracks (KmerCounter, PWMScorer): a window is anchored at its
// first base, which must not lie before the ROI, and it may run at most
// extend_val bases past the ROI end, never past the end of the sequence.
// extend = TRUE is w - 1, so every anchor in the ROI is allowed. With gaps,
// only non-gap bases count toward extend_val. start_max0 is returned as if the
// sequence held no gaps: the gap paths read start_max0 + w - 1 as the last
// base a window may cover.
static void compute_bounds(const std::string& seq, int w, int roi_start, int roi_end, int extend_val,
                           const GapCharset* gaps, int& start_min0, int& start_max0) {
    const int last0 = static_cast<int>(seq.length()) - 1;
    int end_lim0 = roi_end - 1;
    if (gaps == nullptr) {
        end_lim0 = static_cast<int>(std::min<int64_t>(last0, static_cast<int64_t>(end_lim0) + extend_val));
    } else {
        for (int left = extend_val; left > 0 && end_lim0 < last0;) {
            if (!gaps->is_gap[static_cast<unsigned char>(seq[++end_lim0])]) --left;
        }
    }
    start_min0 = roi_start - 1;
    start_max0 = end_lim0 - w + 1;
}

// Calls fn(s) for the window starts s in [lo, hi] of `data` (len letters) that
// may reach `cut` on a strand the scan reads, skipping only windows that provably
// cannot (PwmFastScan.h); every start without a scanner or for a short range.
// fn returns false to stop the scan early, which makes this return false.
template <class Fn>
static bool scan_pwm_windows(pwm_fast_scan::BoundScanner* bound, const char* data, size_t len,
                             int lo, int hi, int w, bool use_fwd, bool use_rc,
                             const double& cut, Fn&& fn)
{
    if (lo > hi)
        return true;
    const size_t n = size_t(hi - lo) + 1;
    if (!bound || !bound->usable() || lo < 0 || n < pwm_fast_scan::kMinWindows || size_t(hi) + size_t(w) > len) {
        for (int s0 = lo; s0 <= hi; ++s0)
            if (!fn(s0))
                return false;
        return true;
    }
    bool ok = true;
    bound->scan(data + lo, n, use_fwd, use_rc, cut, [&](size_t x) {
        if (ok && !fn(lo + int(x)))
            ok = false;
    });
    return ok;
}

// A window-skipping scanner for gseq.pwm's thresholded and maximum modes over
// the exact float log-probabilities window_log_prob_ptr() adds, or none when
// MISHA_DISABLE_PWM_SKIP=1 (for differential testing).
static void init_gseq_bound(pwm_fast_scan::BoundScanner& bound, const DnaPSSM& pssm)
{
    const char* disable_env = std::getenv("MISHA_DISABLE_PWM_SKIP");
    if (disable_env && std::string(disable_env) == "1")
        return;
    const int w = pssm.size();
    std::vector<float> logp((size_t)w * 4);
    for (int c = 0; c < w; ++c)
        for (int b = 0; b < 4; ++b)
            logp[(size_t)c * 4 + b] = pssm[c].get_log_prob_from_code(b);
    bound.init(logp.data(), w);
}

// Score PWM over a range (with optional gap support)
static ScoreResult score_pwm_over_range(
    const std::string& seq,
    int start_min0, int start_max0,
    const std::string& mode,
    int roi_start1,
    const PwmCoreParams& params,
    bool skip_gaps = false,
    const GapCharset* gaps = nullptr,
    const NeutralCharset* neutral_chars = nullptr,
    NeutralPolicy neutral_policy = NEUTRAL_POLICY_AVERAGE,
    pwm_fast_scan::BoundScanner* bound = nullptr
) {
    ScoreResult result;
    int w = params.pssm.size();
    bool use_spat = !params.spat_log_factors.empty();
    PwmMode pwm_mode = parse_pwm_mode(mode);

    // Window skipping for "count", "max" and "pos": a window is scored only if
    // it can reach the threshold or beat the best so far. Not for "lse", which
    // needs every window, nor with neutral characters, whose windows score
    // outside the scanner's alphabet (and can turn the whole result NA).
    if (pwm_mode == PWM_LSE || neutral_chars != nullptr)
        bound = nullptr;
    double spat_log_max = 0.0;
    if (use_spat)
        spat_log_max = *std::max_element(params.spat_log_factors.begin(), params.spat_log_factors.end());
    const bool scan_fwd_strand = params.strand_mode >= 0;
    const bool scan_rev_strand = (params.bidirect || params.strand_mode <= 0) && params.strand_mode != 1;
    double cut = -std::numeric_limits<double>::infinity();
    if (pwm_mode == PWM_COUNT)
        cut = pwm_fast_scan::strand_cut(params.score_thresh, params.bidirect ? 2 : 1, spat_log_max);
    // the cut that beats a best of `best`
    auto best_cut = [&](double best) {
        return pwm_fast_scan::strand_cut(best, (pwm_mode == PWM_MAX && params.bidirect) ? 2 : 1, spat_log_max);
    };

    auto log_sum_exp_add = [](double a, double b) -> double {
        if (a == R_NegInf) return b;
        if (b == R_NegInf) return a;
        if (a > b) {
            return a + log1p(exp(b - a));
        } else {
            return b + log1p(exp(a - b));
        }
    };

    auto make_na_result = [&]() {
        ScoreResult na;
        na.value = R_NaReal;
        na.has_pos = false;
        na.pos_1based = NA_INTEGER;
        na.strand = 1;
        return na;
    };

    // The score of a window whose character at idx cannot be scored: NaN under the "na" policy when a
    // neutral character stands after it (one before it has ended the window with NaN already)
    auto unscorable = [&](const char* window_start, int idx) -> double {
        if (neutral_chars && neutral_policy == NEUTRAL_POLICY_NA) {
            for (++idx; idx < w; ++idx)
                if (neutral_chars->check(window_start[idx]))
                    return std::numeric_limits<double>::quiet_NaN();
        }
        return R_NegInf;
    };

    // Allocation-free window scoring using const char* and O(1) lookup tables
    auto window_log_prob_ptr = [&](const char* window_start, bool reverse) -> double {
        double logp = 0.0;
        if (!reverse) {
            for (int idx = 0; idx < w; ++idx) {
                unsigned char c = (unsigned char)window_start[idx];
                if (neutral_chars && neutral_chars->check(c)) {
                    if (neutral_policy == NEUTRAL_POLICY_AVERAGE) {
                        logp += params.pssm[idx].get_avg_log_prob();
                    } else if (neutral_policy == NEUTRAL_POLICY_LOG_QUARTER) {
                        logp += kLogQuarter;
                    } else {
                        return std::numeric_limits<double>::quiet_NaN();
                    }
                } else {
                    int code = DnaLookupTables::BASE_ENCODE[c];
                    if (code < 0) return unscorable(window_start, idx);
                    logp += params.pssm[idx].get_log_prob_from_code(code);
                }
            }
        } else {
            for (int idx = 0; idx < w; ++idx) {
                unsigned char c = (unsigned char)window_start[idx];
                int rev_idx = w - idx - 1;
                if (neutral_chars && neutral_chars->check(c)) {
                    if (neutral_policy == NEUTRAL_POLICY_AVERAGE) {
                        logp += params.pssm[rev_idx].get_avg_log_prob();
                    } else if (neutral_policy == NEUTRAL_POLICY_LOG_QUARTER) {
                        logp += kLogQuarter;
                    } else {
                        return std::numeric_limits<double>::quiet_NaN();
                    }
                } else {
                    int code = DnaLookupTables::COMPLEMENT_ENCODE[c];
                    if (code < 0) return unscorable(window_start, idx);
                    logp += params.pssm[rev_idx].get_log_prob_from_code(code);
                }
            }
        }
        return logp;
    };

    // No window start allowed (an ROI shorter than the motif, or spat.min past
    // the last start): NA in every mode, count included, as the pwm virtual
    // tracks give for an interval without an anchor - there is nothing to count.
    // Checked before the gap path too, whose projector over
    // [start_min0, start_max0 + w - 1] would get a negative size.
    if (start_max0 < start_min0) {
        result.value = R_NaReal;
        return result;
    }

    if (!skip_gaps || gaps == nullptr) {
        double best_score = R_NegInf;
        int best_start0 = -1;
        int best_strand = 1;
        double total = R_NegInf;
        int count = 0;

        // Get pointer to sequence data for allocation-free scanning
        const char* seq_data = seq.data();

        const bool complete = scan_pwm_windows(bound, seq_data, seq.length(), start_min0, start_max0, w,
                                               scan_fwd_strand, scan_rev_strand, cut, [&](int s0) -> bool {
            int offset_from_roi = (s0 + 1) - roi_start1;
            float spat_log = 0.0f;
            if (use_spat) {
                int spat_bin = offset_from_roi / params.spat_bin_size;
                if (spat_bin < 0) spat_bin = 0;
                if (spat_bin >= (int)params.spat_log_factors.size()) {
                    spat_bin = params.spat_log_factors.size() - 1;
                }
                spat_log = params.spat_log_factors[spat_bin];
            }

            // Use pointer arithmetic instead of substr to avoid allocation
        const char* window_start = seq_data + s0;

        double fwd_score = R_NegInf;
        double rev_score = R_NegInf;
        bool fwd_eval = false;
        bool rev_eval = false;

        if (params.strand_mode >= 0) {
            fwd_score = window_log_prob_ptr(window_start, false);
            fwd_eval = true;
        }

        // NOTE: with !bidirect and strand_mode == 0 this evaluates the reverse
        // strand, and PWM_MAX/PWM_POS below then use it while PWM_LSE/PWM_COUNT
        // re-gate on `strand_mode >= 0` and do not - one call answering -15.8050
        // under lse and -0.2377 under max. That combination is refused by
        // gseq.pwm(), gseq.potts() and the virtual tracks, so it is unreachable;
        // if a caller is ever allowed to pass it again, fix this gate (and its
        // twin in the spatial branch below) rather than inherit the asymmetry.
        if ((params.bidirect || params.strand_mode <= 0) && params.strand_mode != 1) {
            rev_score = window_log_prob_ptr(window_start, true);
            rev_eval = true;
        }

        if ((fwd_eval && std::isnan(fwd_score)) || (rev_eval && std::isnan(rev_score))) {
            return false;
        }

            if (use_spat) {
                if (fwd_score > R_NegInf) fwd_score += spat_log;
                if (rev_score > R_NegInf) rev_score += spat_log;
            }

            if (pwm_mode == PWM_LSE) {
                if (params.bidirect) {
                    total = log_sum_exp_add(total, fwd_score);
                    total = log_sum_exp_add(total, rev_score);
                } else {
                    double this_score = (params.strand_mode >= 0) ? fwd_score : rev_score;
                    total = log_sum_exp_add(total, this_score);
                }
            } else if (pwm_mode == PWM_MAX) {
                // Under bidirect the two strands are two readings of the same
                // anchor, so they are combined by log-sum-exp before the
                // maximum over anchors - the union the pwm.max virtual track
                // takes. PWM_POS below still maximises across the strands,
                // because it has to name one; that asymmetry is the pwm
                // family's own (pwm.max combines, pwm.max.pos does not).
                double this_score = params.bidirect
                                        ? log_sum_exp_add(fwd_score, rev_score)
                                        : std::max(fwd_score, rev_score);
                if (this_score > best_score) {
                    best_score = this_score;
                    cut = best_cut(best_score);
                }
            } else if (pwm_mode == PWM_COUNT) {
                if (params.bidirect) {
                    // One anchor is at most one hit: the strands are combined
                    // before the threshold rather than thresholded apart, so a
                    // window whose reverse complement also matches is not
                    // counted twice. Same union as the pwm.count virtual track.
                    if (log_sum_exp_add(fwd_score, rev_score) >= params.score_thresh) count++;
                } else {
                    double one = (params.strand_mode >= 0) ? fwd_score : rev_score;
                    if (one >= params.score_thresh) count++;
                }
            } else if (pwm_mode == PWM_POS) {
                if (fwd_score > best_score ||
                    (fwd_score == best_score && s0 < best_start0) ||
                    (fwd_score == best_score && s0 == best_start0 && best_strand == -1)) {
                    best_score = fwd_score;
                    best_start0 = s0;
                    best_strand = 1;
                }
                if (rev_score > best_score ||
                    (rev_score == best_score && s0 < best_start0)) {
                    best_score = rev_score;
                    best_start0 = s0;
                    best_strand = -1;
                }
                cut = best_cut(best_score);
            }
            return true;
        });
        if (!complete) {
            return make_na_result();
        }

        if (pwm_mode == PWM_LSE) {
            result.value = total;
        } else if (pwm_mode == PWM_MAX) {
            result.value = best_score;
        } else if (pwm_mode == PWM_COUNT) {
            result.value = count;
        } else if (pwm_mode == PWM_POS) {
            // no scorable window (every score -Inf, which the tie rule above can still select): no position
            if (best_start0 >= 0 && std::isfinite(best_score)) {
                result.has_pos = true;
                result.pos_1based = best_start0 + 1;
                result.strand = best_strand;
            }
            result.value = best_score;
        }

        return result;

    } else {
        int end_lim_phys0 = start_max0 + w - 1;

        GapProjector gp = GapProjector::build(seq, *gaps, start_min0, end_lim_phys0);

        int j_min = gp.first_log_ge_phys(start_min0);
        int j_max = gp.last_log_window_end_le_phys(end_lim_phys0, w);

        // fewer than w non-gap bases: no window, so NA, count included
        if (j_min < 0 || j_max < j_min || static_cast<int>(gp.comp.size()) < w) {
            result.value = R_NaReal;
            return result;
        }

        double best_score = R_NegInf;
        int best_j = -1;
        int best_strand = 1;
        double total = R_NegInf;
        int count = 0;

        // Get pointer to compacted sequence data for allocation-free scanning
        const char* gp_data = gp.comp.data();

        const bool complete = scan_pwm_windows(bound, gp_data, gp.comp.length(), j_min, j_max, w,
                                               scan_fwd_strand, scan_rev_strand, cut, [&](int j) -> bool {
            int start_phys0 = gp.log_to_phys[j];
            int start_phys1 = start_phys0 + 1;

            int offset_from_roi = start_phys1 - roi_start1;
            float spat_log = 0.0f;
            if (use_spat) {
                int spat_bin = offset_from_roi / params.spat_bin_size;
                if (spat_bin < 0) spat_bin = 0;
                if (spat_bin >= (int)params.spat_log_factors.size()) {
                    spat_bin = params.spat_log_factors.size() - 1;
                }
                spat_log = params.spat_log_factors[spat_bin];
            }

            // Use pointer arithmetic instead of substr to avoid allocation
            const char* window_start = gp_data + j;

            double fwd_score = R_NegInf;
            double rev_score = R_NegInf;
            bool fwd_eval = false;
            bool rev_eval = false;

            if (params.strand_mode >= 0) {
                fwd_score = window_log_prob_ptr(window_start, false);
                fwd_eval = true;
            }

            if ((params.bidirect || params.strand_mode <= 0) && params.strand_mode != 1) {
                rev_score = window_log_prob_ptr(window_start, true);
                rev_eval = true;
            }

            if ((fwd_eval && std::isnan(fwd_score)) || (rev_eval && std::isnan(rev_score))) {
                return false;
            }

            if (use_spat) {
                if (fwd_score > R_NegInf) fwd_score += spat_log;
                if (rev_score > R_NegInf) rev_score += spat_log;
            }

            if (pwm_mode == PWM_LSE) {
                if (params.bidirect) {
                    total = log_sum_exp_add(total, fwd_score);
                    total = log_sum_exp_add(total, rev_score);
                } else {
                    double this_score = (params.strand_mode >= 0) ? fwd_score : rev_score;
                    total = log_sum_exp_add(total, this_score);
                }
            } else if (pwm_mode == PWM_MAX) {
                // Under bidirect the two strands are two readings of the same
                // anchor, so they are combined by log-sum-exp before the
                // maximum over anchors - the union the pwm.max virtual track
                // takes. PWM_POS below still maximises across the strands,
                // because it has to name one; that asymmetry is the pwm
                // family's own (pwm.max combines, pwm.max.pos does not).
                double this_score = params.bidirect
                                        ? log_sum_exp_add(fwd_score, rev_score)
                                        : std::max(fwd_score, rev_score);
                if (this_score > best_score) {
                    best_score = this_score;
                    cut = best_cut(best_score);
                }
            } else if (pwm_mode == PWM_COUNT) {
                if (params.bidirect) {
                    // One anchor is at most one hit: the strands are combined
                    // before the threshold rather than thresholded apart, so a
                    // window whose reverse complement also matches is not
                    // counted twice. Same union as the pwm.count virtual track.
                    if (log_sum_exp_add(fwd_score, rev_score) >= params.score_thresh) count++;
                } else {
                    double one = (params.strand_mode >= 0) ? fwd_score : rev_score;
                    if (one >= params.score_thresh) count++;
                }
            } else if (pwm_mode == PWM_POS) {
                if (fwd_score > best_score ||
                    (fwd_score == best_score && start_phys0 < (best_j >= 0 ? gp.log_to_phys[best_j] : INT_MAX)) ||
                    (fwd_score == best_score && start_phys0 == (best_j >= 0 ? gp.log_to_phys[best_j] : 0) && best_strand == -1)) {
                    best_score = fwd_score;
                    best_j = j;
                    best_strand = 1;
                }
                if (rev_score > best_score ||
                    (rev_score == best_score && start_phys0 < (best_j >= 0 ? gp.log_to_phys[best_j] : INT_MAX))) {
                    best_score = rev_score;
                    best_j = j;
                    best_strand = -1;
                }
                cut = best_cut(best_score);
            }
            return true;
        });
        if (!complete) {
            return make_na_result();
        }

        if (pwm_mode == PWM_LSE) {
            result.value = total;
        } else if (pwm_mode == PWM_MAX) {
            result.value = best_score;
        } else if (pwm_mode == PWM_COUNT) {
            result.value = count;
        } else if (pwm_mode == PWM_POS) {
            // no scorable window (every score -Inf, which the tie rule above can still select): no position
            if (best_j >= 0 && std::isfinite(best_score)) {
                result.has_pos = true;
                result.pos_1based = gp.log_to_phys[best_j] + 1;
                result.strand = best_strand;
            }
            result.value = best_score;
        }

        return result;
    }
}



// Score k-mer over a range (with optional gap support)
// Returns count or fraction depending on return_frac
static ScoreResult score_kmer_over_range(
    const std::string& seq,
    int start_min0, int start_max0,
    const std::string& kmer,
    int strand_mode,
    bool return_frac,
    bool skip_gaps = false,
    const GapCharset* gaps = nullptr
) {
    ScoreResult result;
    int w = kmer.length();

    std::string kmer_upper = kmer;
    std::transform(kmer_upper.begin(), kmer_upper.end(), kmer_upper.begin(), ::toupper);

    // Compute reverse complement if needed
    std::string kmer_rc;
    if (strand_mode <= 0) {  // reverse or both
        kmer_rc = seq2reverse_complementary(kmer_upper);
    }

    // As in the kmer.count / kmer.frac virtual tracks (KmerCounter), strand 0
    // sums the matches of the two strands, so a palindromic k-mer counts twice
    // per site, and frac divides by the starts of both strands.
    const int nstrands = strand_mode == 0 ? 2 : 1;

    // Branch on gap-skipping mode
    if (!skip_gaps || gaps == nullptr) {
        // ========== Original contiguous path ==========
        // Handle empty range
        if (start_max0 < start_min0) {
            result.value = 0.0;
            return result;
        }

        int64_t count = 0;
        int64_t nstarts = (int64_t)(start_max0 - start_min0 + 1) * nstrands;

        // Scan all allowed starts
        for (int s0 = start_min0; s0 <= start_max0; ++s0) {
            bool match_fwd = false;
            bool match_rev = false;

            // Check forward strand
            if (strand_mode >= 0) {
                match_fwd = (seq.compare(s0, w, kmer_upper) == 0);
            }

            // Check reverse strand
            if (strand_mode <= 0) {
                match_rev = (seq.compare(s0, w, kmer_rc) == 0);
            }

            count += match_fwd + match_rev;
        }

        if (return_frac && nstarts > 0) {
            result.value = static_cast<double>(count) / static_cast<double>(nstarts);
        } else {
            result.value = count;
        }
        return result;

    } else {
        // ========== Gap-skipping path ==========
        // Compute the full physical range that windows can span
        int end_lim_phys0 = start_max0 + w - 1;

        // Build gap projector over the full physical range
        GapProjector gp = GapProjector::build(seq, *gaps, start_min0, end_lim_phys0);

        // Compute logical bounds
        int j_min = gp.first_log_ge_phys(start_min0);
        int j_max = gp.last_log_window_end_le_phys(end_lim_phys0, w);

        // Check if we have enough non-gap bases
        if (j_min < 0 || j_max < j_min || static_cast<int>(gp.comp.size()) < w) {
            result.value = 0.0;
            return result;
        }

        int64_t count = 0;
        int64_t nstarts = (int64_t)(j_max - j_min + 1) * nstrands;

        // Scan logical starts
        for (int j = j_min; j <= j_max; ++j) {
            bool match_fwd = false;
            bool match_rev = false;

            // Check forward strand
            if (strand_mode >= 0) {
                match_fwd = (gp.comp.compare(j, w, kmer_upper) == 0);
            }

            // Check reverse strand
            if (strand_mode <= 0) {
                match_rev = (gp.comp.compare(j, w, kmer_rc) == 0);
            }

            count += match_fwd + match_rev;
        }

        if (return_frac && nstarts > 0) {
            result.value = static_cast<double>(count) / static_cast<double>(nstarts);
        } else {
            result.value = count;
        }
        return result;
    }
}

extern "C" {

// Main PWM scoring function
SEXP C_gseq_pwm(SEXP r_seqs, SEXP r_pssm, SEXP r_mode, SEXP r_bidirect,
                SEXP r_strand_mode, SEXP r_score_thresh,
                SEXP r_roi_start, SEXP r_roi_end, SEXP r_extend,
                SEXP r_spat_params, SEXP r_return_strand,
                SEXP r_skip_gaps, SEXP r_gap_chars, SEXP r_prior,
                SEXP r_neutral_chars, SEXP r_neutral_policy) {
    try {
        // check_interrupt() reads a flag only misha's own SIGINT handler sets, and that
        // handler is installed by RdbInitializer. Without one here the checks below would
        // be dead on both paths that reach this function - the raw .Call taken when
        // gmultitasking is FALSE, and C_gseq_pwm_multitask's serial fallback, which runs
        // after its own RdbInitializer has been destroyed - and worse, they would read a
        // stale flag left set by whatever misha call was interrupted last. Nested inside a
        // multitasking child this is just a reference count: the child's SIGINT handling
        // is R's, and the parent kills the fleet on Ctrl-C.
        RdbInitializer rdb_init;

        // Validate and extract inputs
        if (!Rf_isString(r_seqs)) {
            rdb::verror("seqs must be a character vector");
        }
        if (!Rf_isMatrix(r_pssm) || !Rf_isReal(r_pssm)) {
            rdb::verror("pssm must be a numeric matrix");
        }

        int n_seqs = Rf_length(r_seqs);
        std::string mode = CHAR(STRING_ELT(r_mode, 0));
        if (n_seqs == 0) {
            return Rf_allocVector(mode == "scores" ? VECSXP : REALSXP, 0);
        }

        // Extract core PWM parameters
        bool return_strand = Rf_asLogical(r_return_strand);

        PwmCoreParams core;
        core.pssm = PWMScorer::create_pssm_from_matrix(r_pssm);
        int w = core.pssm.size();

        core.prior = Rf_asReal(r_prior);
        core.apply_prior();

        core.bidirect = Rf_asLogical(r_bidirect);
        core.strand_mode = Rf_asInteger(r_strand_mode);
        core.score_thresh = Rf_asReal(r_score_thresh);

        pwm_fast_scan::BoundScanner bound;
        if (mode != "lse")
            init_gseq_bound(bound, core.pssm);

        int extend_val;
        if (Rf_isLogical(r_extend)) {
            if (!rdb::is_true_or_false(r_extend))
                rdb::verror("extend must be FALSE, TRUE, or a non-negative integer");
            extend_val = LOGICAL(r_extend)[0] ? (w - 1) : 0;
        } else {
            extend_val = Rf_asInteger(r_extend);
            if (extend_val == NA_INTEGER)
                rdb::verror("extend must be FALSE, TRUE, or a non-negative integer");
            if (extend_val < 0) extend_val = 0;
        }
        core.extend = extend_val;

        bool skip_gaps = Rf_asLogical(r_skip_gaps);
        GapCharset gap_charset;
        if (skip_gaps && !Rf_isNull(r_gap_chars) && Rf_isString(r_gap_chars)) {
            int n_gaps = Rf_length(r_gap_chars);
            for (int i = 0; i < n_gaps; ++i) {
                const char* gap_str = CHAR(STRING_ELT(r_gap_chars, i));
                if (gap_str && gap_str[0] != '\0') {
                    gap_charset.add_gap_char(gap_str[0]);
                }
            }
        }

        NeutralCharset neutral_charset;
        bool has_neutral_chars = false;
        if (!Rf_isNull(r_neutral_chars) && Rf_isString(r_neutral_chars)) {
            int n_chars = Rf_length(r_neutral_chars);
            if (n_chars > 0) {
                has_neutral_chars = true;
                for (int i = 0; i < n_chars; ++i) {
                    const char* ch = CHAR(STRING_ELT(r_neutral_chars, i));
                    if (ch && ch[0] != '\0') {
                        neutral_charset.add_neutral_char(ch[0]);
                    }
                }
            }
        }

        NeutralPolicy neutral_policy = NEUTRAL_POLICY_AVERAGE;
        if (!Rf_isNull(r_neutral_policy) && Rf_isString(r_neutral_policy) && Rf_length(r_neutral_policy) > 0) {
            std::string policy = CHAR(STRING_ELT(r_neutral_policy, 0));
            if (policy == "average") {
                neutral_policy = NEUTRAL_POLICY_AVERAGE;
            } else if (policy == "log_quarter") {
                neutral_policy = NEUTRAL_POLICY_LOG_QUARTER;
            } else if (policy == "na") {
                neutral_policy = NEUTRAL_POLICY_NA;
            } else {
                rdb::verror("Unknown neutral_chars_policy value: %s", policy.c_str());
            }
        }
        core.neutral_policy = neutral_policy;

        std::vector<float> spat_factors;
        int spat_bin_size = 1;
        if (!Rf_isNull(r_spat_params) && Rf_isNewList(r_spat_params)) {
            SEXP spat_factor = VECTOR_ELT(r_spat_params, 0);
            SEXP spat_bin = VECTOR_ELT(r_spat_params, 1);

            if (!Rf_isNull(spat_factor) && Rf_length(spat_factor) > 0) {
                if (!Rf_isReal(spat_factor))
                    rdb::verror("spat.factor must be a numeric vector");
                int n_spat = Rf_length(spat_factor);
                spat_factors.resize(n_spat);
                double* spat_vals = REAL(spat_factor);
                for (int i = 0; i < n_spat; ++i) {
                    spat_factors[i] = static_cast<float>(spat_vals[i]);
                }
            }

            if (!Rf_isNull(spat_bin) && Rf_length(spat_bin) > 0) {
                spat_bin_size = std::max(1, Rf_asInteger(spat_bin));
            }
        }

        if (!spat_factors.empty()) {
            core.set_spatial_factors(spat_factors, spat_bin_size);
        }

        // spat.min / spat.max: 1-based positions counted from the ROI start, as
        // spat_min / spat_max are counted from the interval start in the pwm
        // virtual tracks. Windows must lie inside them, and spatial bins count
        // from spat.min.
        int spat_min = NA_INTEGER, spat_max = NA_INTEGER;
        if (!Rf_isNull(r_spat_params) && Rf_isNewList(r_spat_params) && Rf_length(r_spat_params) >= 4) {
            SEXP smin = VECTOR_ELT(r_spat_params, 2);
            SEXP smax = VECTOR_ELT(r_spat_params, 3);
            if (!Rf_isNull(smin)) spat_min = Rf_asInteger(smin);
            if (!Rf_isNull(smax)) spat_max = Rf_asInteger(smax);
        }

        if (mode == "scores") {
            // One vector per sequence: the score of the window anchored at each base, NaN where
            // no window is anchored. Same float terms and order as the pwm virtual track at
            // iterator = 1: calc_like forward, calc_like_rc for the reverse strand under
            // bidirect, and calc_like over the reverse-complemented sequence for strand = -1
            // alone (calc_like_rc adds the same terms in the opposite order).
            SEXP r_list;
            PROTECT(r_list = rdb::RSaneAllocVector(VECSXP, n_seqs)); // rchk: protect
            for (int i = 0; i < n_seqs; ++i) {
                rdb::check_interrupt();
                const SEXP r_seq = STRING_ELT(r_seqs, i);
                if (r_seq == NA_STRING) {
                    SEXP na;
                    PROTECT(na = Rf_ScalarReal(NA_REAL)); // rchk: protect
                    SET_VECTOR_ELT(r_list, i, na);
                    UNPROTECT(1); // rchk: unprotect:1 (na)
                    continue;
                }
                const std::string seq(CHAR(r_seq));
                const int L = seq.length();
                SEXP r_scores;
                PROTECT(r_scores = rdb::RSaneAllocVector(REALSXP, L)); // rchk: protect
                SET_VECTOR_ELT(r_list, i, r_scores);
                UNPROTECT(1); // rchk: unprotect:1 (r_scores)
                double* out = REAL(r_scores);
                std::fill(out, out + L, R_NaN);

                int roi_start = std::max(get_int_elem(r_roi_start, i, 1), 1);
                int roi_end = std::min(get_int_elem(r_roi_end, i, L), L);
                if (roi_start > roi_end)
                    continue;
                int start_min0, start_max0;
                compute_bounds(seq, w, roi_start, roi_end, extend_val, nullptr, start_min0, start_max0);

                const bool bidirect = core.bidirect;
                const bool reverse_only = !bidirect && core.strand_mode == -1;
                const std::string rc = reverse_only ? seq2reverse_complementary(seq) : std::string();
                const std::string::const_iterator fwd = seq.begin();
                for (int j = start_min0; j <= start_max0; ++j) {
                    if ((j & 0xFFFFF) == 0)
                        rdb::check_interrupt();
                    std::string::const_iterator pos = fwd + j;
                    float val;
                    if (bidirect) {
                        float tr;
                        core.pssm.calc_like(pos, val);
                        core.pssm.calc_like_rc(pos, tr);
                        log_sum_log(val, tr);
                    } else if (reverse_only) {
                        std::string::const_iterator rpos = rc.begin() + (L - j - w);
                        core.pssm.calc_like(rpos, val);
                    } else {
                        core.pssm.calc_like(pos, val);
                    }
                    out[j] = val;
                }
            }
            UNPROTECT(1); // rchk: unprotect:1 (r_list)
            return r_list;
        }

// Prepare result vectors
        SEXP r_result = R_NilValue;
        SEXP r_pos = R_NilValue;
        SEXP r_strand_out = R_NilValue;

        if (mode == "pos") {
            PROTECT(r_pos = rdb::RSaneAllocVector(INTSXP, n_seqs)); // rchk: protect
            if (return_strand) {
                PROTECT(r_strand_out = rdb::RSaneAllocVector(INTSXP, n_seqs)); // rchk: protect
            }
        } else {
            PROTECT(r_result = rdb::RSaneAllocVector(REALSXP, n_seqs)); // rchk: protect
        }
        
        // Process each sequence
        for (int i = 0; i < n_seqs; ++i) {
            // Two static loads per sequence, against a whole-sequence PWM scan and the
            // std::string copy on the next line - unmeasurable, and the only granularity
            // at which a scan of millions of sequences can be interrupted at all.
            rdb::check_interrupt();

            // An NA sequence, or an ROI with no base in the sequence, has no window: NA in every
            // mode, count included (CHAR() of an NA is the string "NA", which would be scanned)
            const SEXP r_seq = STRING_ELT(r_seqs, i);
            std::string seq = r_seq == NA_STRING ? std::string() : r_string_to_upper(CHAR(r_seq));
            int L = seq.length();
            
            // Get ROI bounds
            int roi_start = get_int_elem(r_roi_start, i, 1);
            int roi_end = get_int_elem(r_roi_end, i, L);
            
            // Validate bounds
            if (roi_start < 1) roi_start = 1;
            if (roi_end > L) roi_end = L;
            if (r_seq == NA_STRING || roi_start > roi_end) {
                if (mode == "pos") {
                    INTEGER(r_pos)[i] = NA_INTEGER;
                    if (return_strand) INTEGER(r_strand_out)[i] = NA_INTEGER;
                } else {
                    REAL(r_result)[i] = R_NaReal;
                }
                continue;
            }
            
            // Compute allowed window starts
            int start_min0, start_max0;
            compute_bounds(seq, w, roi_start, roi_end, extend_val, skip_gaps ? &gap_charset : nullptr,
                           start_min0, start_max0);
            int bin_origin = roi_start;
            if (spat_min != NA_INTEGER) {
                // (spat_min may be as large as an int can be)
                bin_origin = (int)std::min<int64_t>((int64_t)roi_start + spat_min - 1, INT_MAX);
                start_min0 = std::max(start_min0, bin_origin - 1);
            }
            if (spat_max != NA_INTEGER)
                start_max0 = (int)std::min<int64_t>(start_max0, (int64_t)roi_start + spat_max - 1 - w);

            // Score the sequence
            ScoreResult result = score_pwm_over_range(
                seq, start_min0, start_max0, mode, bin_origin, core,
                skip_gaps, skip_gaps ? &gap_charset : nullptr,
                has_neutral_chars ? &neutral_charset : nullptr,
                core.neutral_policy,
                &bound
            );
            
            // Store result
            if (mode == "pos") {
                INTEGER(r_pos)[i] = result.pos_1based;
                if (return_strand) {
                    INTEGER(r_strand_out)[i] = result.has_pos ? result.strand : NA_INTEGER;
                }
            } else {
                REAL(r_result)[i] = result.value;
            }
        }
        
        // Return appropriate structure
        if (mode == "pos") {
            if (return_strand) {
                // Return data.frame with pos and strand
                SEXP df;
                PROTECT(df = Rf_allocVector(VECSXP, 2)); // rchk: protect
                SET_VECTOR_ELT(df, 0, r_pos);
                SET_VECTOR_ELT(df, 1, r_strand_out);

                SEXP names;
                PROTECT(names = Rf_allocVector(STRSXP, 2)); // rchk: protect
                SET_STRING_ELT(names, 0, Rf_mkChar("pos"));
                SET_STRING_ELT(names, 1, Rf_mkChar("strand"));
                Rf_setAttrib(df, R_NamesSymbol, names);

                UNPROTECT(4); // rchk: unprotect:4 (r_pos, r_strand_out, df, names)
                return df;
            } else {
                UNPROTECT(1); // rchk: unprotect:1 (r_pos)
                return r_pos;
            }
        } else {
            UNPROTECT(1); // rchk: unprotect:1 (r_result)
            return r_result;
        }
        
    } catch (TGLException &e) {
        // rerror(), not Rf_error(): inside a multitasking child an Rf_error() longjmps
        // back into R and the child escapes into the caller's session. rerror() hands
        // the message to the parent through shared memory and exits the child.
        rdb::rerror("%s", e.msg());
    } catch (std::exception& e) {
        rdb::rerror("Error in C_gseq_pwm: %s", e.what());
    } catch (...) {
        rdb::rerror("Unknown error in C_gseq_pwm");
    }
    return R_NilValue;
}

// The windows gseq.pwm(mode = "count") counts in each sequence, without gaps,
// spatial weights or neutral characters (pwm_fast_scan::seq_hits()). Returns a
// list of seq_idx (1-based), start, end (1-based, inclusive), strand and score.
SEXP C_gseq_pwm_hits(SEXP r_seqs, SEXP r_pssm, SEXP r_score_thresh, SEXP r_bidirect,
                     SEXP r_strand, SEXP r_roi_start, SEXP r_roi_end, SEXP r_extend,
                     SEXP r_prior) {
    try {
        RdbInitializer rdb_init;

        if (!Rf_isString(r_seqs))
            rdb::verror("seqs must be a character vector");
        if (!Rf_isMatrix(r_pssm) || !Rf_isReal(r_pssm))
            rdb::verror("pssm must be a numeric matrix");

        PwmCoreParams core;
        core.pssm = PWMScorer::create_pssm_from_matrix(r_pssm);
        core.prior = Rf_asReal(r_prior);
        core.apply_prior();
        const int w = core.pssm.size();
        const bool bidirect = Rf_asLogical(r_bidirect);
        const int strand = Rf_asInteger(r_strand);
        const double thresh = Rf_asReal(r_score_thresh);

        int extend_val;
        if (Rf_isLogical(r_extend)) {
            if (!rdb::is_true_or_false(r_extend))
                rdb::verror("extend must be FALSE, TRUE, or a non-negative integer");
            extend_val = LOGICAL(r_extend)[0] ? (w - 1) : 0;
        } else {
            extend_val = Rf_asInteger(r_extend);
            if (extend_val == NA_INTEGER)
                rdb::verror("extend must be FALSE, TRUE, or a non-negative integer");
            if (extend_val < 0) extend_val = 0;
        }

        std::vector<float> logp((size_t)w * 4);
        for (int c = 0; c < w; ++c)
            for (int b = 0; b < 4; ++b)
                logp[(size_t)c * 4 + b] = core.pssm[c].get_log_prob_from_code(b);
        pwm_fast_scan::BoundScanner bound;
        init_gseq_bound(bound, core.pssm);

        std::vector<int> idx, starts, ends, strands;
        std::vector<double> scores;
        std::vector<pwm_fast_scan::SeqHit> hits;
        const int n_seqs = Rf_length(r_seqs);
        for (int i = 0; i < n_seqs; ++i) {
            rdb::check_interrupt();
            const SEXP r_seq = STRING_ELT(r_seqs, i);
            if (r_seq == NA_STRING)
                continue;
            const char* seq = CHAR(r_seq);
            const int L = (int)strlen(seq);
            int roi_start = get_int_elem(r_roi_start, i, 1);
            int roi_end = get_int_elem(r_roi_end, i, L);
            if (roi_start < 1) roi_start = 1;
            if (roi_end > L) roi_end = L;
            if (roi_start > roi_end)
                continue;
            int start_min0, start_max0;
            compute_bounds(std::string(seq, L), w, roi_start, roi_end, extend_val, nullptr, start_min0, start_max0);
            hits.clear();
            pwm_fast_scan::seq_hits(&bound, logp.data(), w, seq, (size_t)L, start_min0, start_max0,
                                    bidirect, strand, thresh, hits);
            for (const pwm_fast_scan::SeqHit& h : hits) {
                idx.push_back(i + 1);
                starts.push_back((int)h.start + 1);
                ends.push_back((int)h.start + w);
                strands.push_back(h.strand);
                scores.push_back(h.score);
            }
        }

        const size_t n = idx.size();
        SEXP out = rdb::rprotect_ptr(rdb::RSaneAllocVector(VECSXP, 5));
        SEXP names = rdb::rprotect_ptr(rdb::RSaneAllocVector(STRSXP, 5));
        const char* cols[5] = {"seq_idx", "start", "end", "strand", "score"};
        for (int k = 0; k < 5; ++k) {
            SET_STRING_ELT(names, k, rdb::RSaneMkChar(cols[k]));
            SEXP col = rdb::RSaneAllocVector(k == 4 ? REALSXP : INTSXP, n);
            SET_VECTOR_ELT(out, k, col);
            const std::vector<int>* iv = k == 0 ? &idx : k == 1 ? &starts : k == 2 ? &ends : &strands;
            for (size_t j = 0; j < n; ++j) {
                if (k == 4)
                    REAL(col)[j] = scores[j];
                else
                    INTEGER(col)[j] = (*iv)[j];
            }
        }
        Rf_setAttrib(out, R_NamesSymbol, names);
        return out;
    } catch (TGLException &e) {
        rdb::rerror("%s", e.msg());
    } catch (std::exception& e) {
        rdb::rerror("Error in C_gseq_pwm_hits: %s", e.what());
    }
    return R_NilValue;
}

// Main k-mer scoring function
SEXP C_gseq_kmer(SEXP r_seqs, SEXP r_kmer, SEXP r_mode, SEXP r_strand_mode,
                 SEXP r_roi_start, SEXP r_roi_end, SEXP r_extend,
                 SEXP r_skip_gaps, SEXP r_gap_chars) {
    try {
        // See C_gseq_pwm: the interrupt flag exists only while an RdbInitializer does.
        // Rf_error() would longjmp past it, so validation reports through verror().
        RdbInitializer rdb_init;

        // Validate and extract inputs
        if (!Rf_isString(r_seqs)) {
            rdb::verror("seqs must be a character vector");
        }
        if (!Rf_isString(r_kmer) || Rf_length(r_kmer) != 1) {
            rdb::verror("kmer must be a single character string");
        }

        int n_seqs = Rf_length(r_seqs);
        if (n_seqs == 0) {
            return Rf_allocVector(REALSXP, 0);
        }

        // Extract parameters
        std::string kmer = CHAR(STRING_ELT(r_kmer, 0));
        std::transform(kmer.begin(), kmer.end(), kmer.begin(), ::toupper);
        int w = kmer.length();

        std::string mode = CHAR(STRING_ELT(r_mode, 0));
        int strand_mode = Rf_asInteger(r_strand_mode);

        // Handle extend parameter
        int extend_val;
        if (Rf_isLogical(r_extend)) {
            if (!rdb::is_true_or_false(r_extend))
                rdb::verror("extend must be FALSE, TRUE, or a non-negative integer");
            extend_val = LOGICAL(r_extend)[0] ? (w - 1) : 0;
        } else {
            extend_val = Rf_asInteger(r_extend);
            if (extend_val == NA_INTEGER)
                rdb::verror("extend must be FALSE, TRUE, or a non-negative integer");
            if (extend_val < 0) extend_val = 0;
        }

        // Extract gap parameters
        bool skip_gaps = Rf_asLogical(r_skip_gaps);
        GapCharset gap_charset;
        if (skip_gaps && !Rf_isNull(r_gap_chars) && Rf_isString(r_gap_chars)) {
            int n_gaps = Rf_length(r_gap_chars);
            for (int i = 0; i < n_gaps; ++i) {
                const char* gap_str = CHAR(STRING_ELT(r_gap_chars, i));
                if (gap_str && gap_str[0] != '\0') {
                    gap_charset.add_gap_char(gap_str[0]);
                }
            }
        }
        
        // Prepare result vector
        SEXP r_result;
        PROTECT(r_result = rdb::RSaneAllocVector(REALSXP, n_seqs));
        
        // Process each sequence
        for (int i = 0; i < n_seqs; ++i) {
            rdb::check_interrupt();

            // an NA sequence is NA (CHAR() of it is the string "NA", which would be counted)
            if (STRING_ELT(r_seqs, i) == NA_STRING) {
                REAL(r_result)[i] = R_NaReal;
                continue;
            }
            std::string seq = r_string_to_upper(CHAR(STRING_ELT(r_seqs, i)));
            int L = seq.length();
            
            // Get ROI bounds
            int roi_start = get_int_elem(r_roi_start, i, 1);
            int roi_end = get_int_elem(r_roi_end, i, L);
            
            // Validate bounds
            if (roi_start < 1) roi_start = 1;
            if (roi_end > L) roi_end = L;
            if (roi_start > roi_end || L < w) {
                REAL(r_result)[i] = 0.0;
                continue;
            }
            
            // Compute allowed window starts
            int start_min0, start_max0;
            compute_bounds(seq, w, roi_start, roi_end, extend_val, skip_gaps ? &gap_charset : nullptr,
                           start_min0, start_max0);
            
            // Score the sequence
            bool return_frac = (mode == "frac");
            ScoreResult result = score_kmer_over_range(
                seq, start_min0, start_max0, kmer, strand_mode, return_frac,
                skip_gaps, skip_gaps ? &gap_charset : nullptr
            );
            
            REAL(r_result)[i] = result.value;
        }
        
        UNPROTECT(1);
        return r_result;
        
    } catch (TGLException &e) {
        // The RdbInitializer above lives inside the try, so it is already destroyed here
        // and Rf_error()'s longjmp has nothing of misha's left to skip.
        Rf_error("%s", e.msg());
    } catch (std::exception& e) {
        Rf_error("Error in C_gseq_kmer: %s", e.what());
    } catch (...) {
        Rf_error("Unknown error in C_gseq_kmer");
    }
    return R_NilValue;
}

// Multi-tasking version of C_gseq_pwm
SEXP C_gseq_pwm_multitask(SEXP r_seqs, SEXP r_pssm, SEXP r_mode, SEXP r_bidirect,
                          SEXP r_strand_mode, SEXP r_score_thresh,
                          SEXP r_roi_start, SEXP r_roi_end, SEXP r_extend,
                          SEXP r_spat_params, SEXP r_return_strand,
                          SEXP r_skip_gaps, SEXP r_gap_chars, SEXP r_prior,
                          SEXP r_neutral_chars, SEXP r_neutral_policy, SEXP _envir) {
    bool single_shard = false;

    try {
        // Every misha entry point needs this: it owns the PROTECT counter that
        // IntervUtils' constructor pins ALLGENOME on, the child processes launched
        // below, and the signal handlers that make Ctrl-C work.
        RdbInitializer rdb_init;

        // Basic validation
        if (!Rf_isString(r_seqs)) {
            rdb::verror("seqs must be a character vector");
        }
        if (!Rf_isMatrix(r_pssm) || !Rf_isReal(r_pssm)) {
            rdb::verror("pssm must be a numeric matrix");
        }

        int n_seqs = Rf_length(r_seqs);
        if (n_seqs == 0) {
            return Rf_allocVector(REALSXP, 0);
        }

        // Get parameters for workload estimation
        int w = Rf_nrows(r_pssm);  // PSSM width
        bool bidirect = Rf_asLogical(r_bidirect);
        int strand_mode = Rf_asInteger(r_strand_mode);

        // Estimate average sequence length (sample first few)
        int sample_size = std::min(100, n_seqs);
        uint64_t total_len = 0;
        for (int i = 0; i < sample_size; ++i) {
            const char* seq_str = CHAR(STRING_ELT(r_seqs, i));
            total_len += strlen(seq_str);
        }
        uint64_t avg_len = (sample_size > 0) ? (total_len / sample_size) : 100;

        // Estimate total workload: n_seqs × avg_length × pssm_width × strands
        uint64_t total_work = (uint64_t)n_seqs * avg_len * w;
        if (bidirect || strand_mode == 0) {
            total_work *= 2;
        }

        // "lse" scores every window in full. The other modes skip the windows that cannot
        // change the result, and take about a quarter of the time.
        std::string mode = CHAR(STRING_ELT(r_mode, 0));
        if (mode == "lse")
            total_work *= 4;

        // Get threshold from options
        rdb::IntervUtils iu(_envir);
        uint64_t min_work = iu.get_min_seqs_work4process();

        // The number of processes that the work is worth. Each process costs about as much
        // time as scoring min_work, so n processes take work / n + n * min_work, which is
        // least at n = sqrt(work / min_work) (every process then has at least min_work).
        // All the processes of a large machine took longer than one process on anything but
        // the largest inputs. With fewer than three, the time saved is less than what a
        // multitasked call costs before its first process starts: the sequential version
        // runs (see the rdb::SingleShard handler below - the serial entry point must not
        // run while our RdbInitializer is still alive).
        uint64_t worth_processes = (uint64_t)sqrt((double)total_work / (double)std::max<uint64_t>(min_work, 1));
        if (worth_processes < 3)
            throw rdb::SingleShard();

        // Get number of processes
        int num_cores = process_cpu_count();
        int max_processes = std::min(
            (int)iu.get_max_processes2core() * num_cores,
            (int)iu.get_max_processes()
        );
        int num_processes = std::min(std::min(max_processes, n_seqs), (int)MAX_KIDS);
        num_processes = (int)std::min<uint64_t>(num_processes, worth_processes);

        // Not enough work to parallelize
        if (num_processes <= 1)
            throw rdb::SingleShard();

        // Determine result types
        bool return_strand = Rf_asLogical(r_return_strand);
        bool is_pos_mode = (mode == "pos");

        // One record per sequence: a position, a position plus a strand, or a score.
        uint64_t rec_size = is_pos_mode ?
            (return_strand ? 2 * sizeof(int) : sizeof(int)) : sizeof(double);

        int chunk_size = (n_seqs + num_processes - 1) / num_processes;
        num_processes = (n_seqs + chunk_size - 1) / chunk_size;  // chunking may need fewer kids
        uint64_t kid_res_size = (uint64_t)chunk_size * rec_size;

        // Fixed slab per kid (res_var_size = 0): the result is one record per input
        // sequence, so its size is known before the fork, and misha's per-record data
        // limit has nothing to guard - R is already holding every input sequence.
        rdb::prepare4multitasking(kid_res_size, 0, kid_res_size * num_processes,
                                  iu.get_max_mem_usage(), num_processes);
        rdb::warn_if_forks_are_slow(iu.get_env(), num_processes);

        for (int proc_id = 0; proc_id < num_processes; ++proc_id) {
            // (the kids read no files, so their start is not staggered)
            if (!rdb::launch_process(false)) {  // child process: score our chunk into shared memory
                int start_idx = proc_id * chunk_size;
                int end_idx = std::min(start_idx + chunk_size, n_seqs);
                int chunk_len = end_idx - start_idx;

                SEXP r_seqs_chunk = PROTECT(rdb::RSaneAllocVector(STRSXP, chunk_len));
                for (int i = start_idx; i < end_idx; ++i) {
                    SET_STRING_ELT(r_seqs_chunk, i - start_idx, STRING_ELT(r_seqs, i));
                }

                // Create corresponding ROI subsets if needed
                SEXP r_roi_start_chunk = R_NilValue;
                SEXP r_roi_end_chunk = R_NilValue;

                if (!Rf_isNull(r_roi_start) && Rf_length(r_roi_start) > 1) {
                    r_roi_start_chunk = PROTECT(rdb::RSaneAllocVector(INTSXP, chunk_len));
                    for (int i = start_idx; i < end_idx; ++i) {
                        INTEGER(r_roi_start_chunk)[i - start_idx] =
                            INTEGER(r_roi_start)[i % Rf_length(r_roi_start)];
                    }
                } else {
                    r_roi_start_chunk = PROTECT(r_roi_start);
                }

                if (!Rf_isNull(r_roi_end) && Rf_length(r_roi_end) > 1) {
                    r_roi_end_chunk = PROTECT(rdb::RSaneAllocVector(INTSXP, chunk_len));
                    for (int i = start_idx; i < end_idx; ++i) {
                        INTEGER(r_roi_end_chunk)[i - start_idx] =
                            INTEGER(r_roi_end)[i % Rf_length(r_roi_end)];
                    }
                } else {
                    r_roi_end_chunk = PROTECT(r_roi_end);
                }

                // Call sequential version on chunk
                SEXP chunk_result = C_gseq_pwm(
                    r_seqs_chunk, r_pssm, r_mode, r_bidirect, r_strand_mode,
                    r_score_thresh, r_roi_start_chunk, r_roi_end_chunk, r_extend,
                    r_spat_params, r_return_strand, r_skip_gaps,
                    r_gap_chars, r_prior, r_neutral_chars, r_neutral_policy
                );

                void *res = rdb::allocate_res(0);

                if (is_pos_mode && return_strand) {
                    int *pos_mem = (int *)res;
                    int *strand_mem = pos_mem + chunk_len;
                    memcpy(pos_mem, INTEGER(VECTOR_ELT(chunk_result, 0)), chunk_len * sizeof(int));
                    memcpy(strand_mem, INTEGER(VECTOR_ELT(chunk_result, 1)), chunk_len * sizeof(int));
                } else if (is_pos_mode) {
                    memcpy(res, INTEGER(chunk_result), chunk_len * sizeof(int));
                } else {
                    memcpy(res, REAL(chunk_result), chunk_len * sizeof(double));
                }

                UNPROTECT(3);  // seqs_chunk, roi_start_chunk, roi_end_chunk
                rexit();
            }
        }

        rdb::wait_for_kids(iu);

        if (rdb::get_num_kids() != num_processes)
            rdb::verror("Got results from %d child processes out of %d",
                        rdb::get_num_kids(), num_processes);

        // Assemble final result from the kids' slabs
        SEXP result;
        SEXP r_pos = R_NilValue;
        SEXP r_strand_out = R_NilValue;
        SEXP r_result = R_NilValue;
        int num_protected = 1;

        if (is_pos_mode) {
            PROTECT(r_pos = rdb::RSaneAllocVector(INTSXP, n_seqs));
            if (return_strand) {
                PROTECT(r_strand_out = rdb::RSaneAllocVector(INTSXP, n_seqs));
                num_protected = 2;
            }
        } else {
            PROTECT(r_result = rdb::RSaneAllocVector(REALSXP, n_seqs));
        }

        for (int ikid = 0; ikid < num_processes; ++ikid) {
            const void *res = rdb::get_kid_res(ikid);
            int start_idx = ikid * chunk_size;
            int chunk_len = std::min(start_idx + chunk_size, n_seqs) - start_idx;

            if (is_pos_mode && return_strand) {
                const int *pos_mem = (const int *)res;
                memcpy(INTEGER(r_pos) + start_idx, pos_mem, chunk_len * sizeof(int));
                memcpy(INTEGER(r_strand_out) + start_idx, pos_mem + chunk_len, chunk_len * sizeof(int));
            } else if (is_pos_mode) {
                memcpy(INTEGER(r_pos) + start_idx, res, chunk_len * sizeof(int));
            } else {
                memcpy(REAL(r_result) + start_idx, res, chunk_len * sizeof(double));
            }
        }

        if (is_pos_mode && return_strand) {
            SEXP df = PROTECT(Rf_allocVector(VECSXP, 2));
            SET_VECTOR_ELT(df, 0, r_pos);
            SET_VECTOR_ELT(df, 1, r_strand_out);

            SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
            SET_STRING_ELT(names, 0, Rf_mkChar("pos"));
            SET_STRING_ELT(names, 1, Rf_mkChar("strand"));
            Rf_setAttrib(df, R_NamesSymbol, names);

            result = df;
            UNPROTECT(2 + num_protected);
        } else {
            result = is_pos_mode ? r_pos : r_result;
            UNPROTECT(num_protected);
        }

        return result;

    } catch (rdb::SingleShard &) {
        single_shard = true;
    } catch (TGLException &e) {
        rdb::rerror("%s", e.msg());
    } catch (std::exception& e) {
        rdb::rerror("Error in C_gseq_pwm_multitask: %s", e.what());
    } catch (...) {
        rdb::rerror("Unknown error in C_gseq_pwm_multitask");
    }

    // Forking would buy no parallelism, so run the serial entry point - the very path
    // gmultitasking = FALSE takes. It must happen out here, after the try block has
    // destroyed our RdbInitializer: C_gseq_pwm reports errors through rdb::rerror,
    // whose Rf_errorcall longjmps straight back to R. Called from inside the try block
    // that longjmp would skip ~RdbInitializer, leaving s_ref_count stuck above zero -
    // misha's SIGINT/SIGCHLD handlers then stay installed and the shared memory and
    // file descriptors of the session are never released (see rdb::SingleShard).
    if (single_shard)
        return C_gseq_pwm(r_seqs, r_pssm, r_mode, r_bidirect, r_strand_mode,
                          r_score_thresh, r_roi_start, r_roi_end, r_extend,
                          r_spat_params, r_return_strand, r_skip_gaps,
                          r_gap_chars, r_prior, r_neutral_chars, r_neutral_policy);

    return R_NilValue;
}

}  // extern "C"
