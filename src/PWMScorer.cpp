#include "PWMScorer.h"
#include <algorithm>
#include <limits>
#include <stdlib.h>
#include <cstring> // For strcmp
#include <cmath>   // For log
#include <cstddef> // For ptrdiff_t

// Forward declaration for log_sum_log (defined in util.h)
extern inline void log_sum_log(float& a, float b);

// Helpers that return scores in ORIGINAL-genome strand meaning
// When strand_mode == -1, target is reverse-complemented, so we need to invert the functions
static inline float score_forward_original(const DnaPSSM& pssm,
                                           const std::string& target,
                                           size_t i,
                                           char strand_mode) {
    float s = 0.f;
    auto it = target.begin() + i;
    if (strand_mode == -1) {
        // target is reverse-complemented -> forward(original) == rc(target)
        pssm.calc_like_rc(it, s);
    } else {
        pssm.calc_like(it, s);
    }
    return s;
}

static inline float score_reverse_original(const DnaPSSM& pssm,
                                           const std::string& target,
                                           size_t i,
                                           char strand_mode) {
    float s = 0.f;
    auto it = target.begin() + i;
    if (strand_mode == -1) {
        // target is reverse-complemented -> reverse(original) == forward(target)
        pssm.calc_like(it, s);
    } else {
        pssm.calc_like_rc(it, s);
    }
    return s;
}

// Genomic start of the motif window anchored at target index i.
// On the minus strand the target is reverse-complemented, so its indices run
// against the genome: index i covers [end - i - motif_len, end - i).
static inline int64_t anchor_genomic_pos(const GInterval& expanded, size_t i,
                                         size_t motif_len, char strand_mode)
{
    return (strand_mode == -1)
        ? (expanded.end - int64_t(motif_len) - int64_t(i))
        : (expanded.start + int64_t(i));
}

// Inverse of anchor_genomic_pos()
static inline size_t anchor_target_index(const GInterval& expanded, int64_t genomic_pos,
                                         size_t motif_len, char strand_mode)
{
    return (strand_mode == -1)
        ? size_t(expanded.end - int64_t(motif_len) - genomic_pos)
        : size_t(genomic_pos - expanded.start);
}

// pos_value_with_spat() of an anchor whose calc_like() and calc_like_rc() on
// the target are tf and tr (tr is read only when bidirectional)
static inline float pos_value_from(bool bidirect, float tf, float tr,
                                   char strand_mode,      // 1=plus, -1=minus
                                   float spat_log)        // log(spatial_factor)
{
    // Score in ORIGINAL-genome meaning to match non-sliding implementations.
    // On the minus strand the target is reverse-complemented, so the original
    // forward strand is calc_like_rc() of the target and the reverse one calc_like().
    float val;
    if (bidirect) {
        // LSE union of forward & reverse
        val = (strand_mode == -1) ? tr : tf;
        log_sum_log(val, (strand_mode == -1) ? tf : tr);
    } else {
        // Single selected strand: calc_like() of the target on either strand
        val = tf;
    }
    return val + spat_log;
}

// Compute log-likelihood at position i with spatial weighting
// Combines forward and reverse complement strands using logsumexp if bidirectional
// This is used for TOTAL_LIKELIHOOD mode
static inline float pos_value_with_spat(const DnaPSSM& pssm,
                                        const std::string& target,
                                        size_t i,
                                        char strand_mode,      // 1=plus, -1=minus
                                        float spat_log)        // log(spatial_factor)
{
    std::string::const_iterator it = target.begin() + i;
    float tf = 0.f, tr = 0.f;
    pssm.calc_like(it, tf);
    if (pssm.is_bidirect())
        pssm.calc_like_rc(it, tr);
    return pos_value_from(pssm.is_bidirect(), tf, tr, strand_mode, spat_log);
}

// Compute best log-likelihood and its direction at position i with spatial weighting
// For MAX_LIKELIHOOD, MAX_LIKELIHOOD_POS, and MOTIF_COUNT modes
// Returns the best value and sets best_dir to 1 (forward) or -1 (reverse)
// NOTE: For bidirectional PSSMs, ALWAYS checks both strands (ignoring strand_mode)
// to match the behavior of DnaPSSM::max_like_match()
// NOTE: When strand_mode == -1, the target is already reverse-complemented, so we need
// to invert the direction: calc_like() scores the reverse strand, calc_like_rc() scores forward
static inline float pos_value_with_dir(const DnaPSSM& pssm,
                                       const std::string& target,
                                       size_t i,
                                       char strand_mode,
                                       float spat_log,
                                       int& best_dir)
{
    float best_val = -std::numeric_limits<float>::infinity();
    best_dir = 1;

    // For bidirectional PSSMs, always evaluate both strands (matching max_like_match behavior)
    // For non-bidirectional PSSMs, respect strand_mode
    bool check_forward = pssm.is_bidirect() || (strand_mode != -1);
    bool check_reverse = pssm.is_bidirect() || (strand_mode != 1);

    // Evaluate forward strand
    if (check_forward) {
        float val_f = score_forward_original(pssm, target, i, strand_mode) + spat_log;
        if (val_f > best_val) {
            best_val = val_f;
            best_dir = 1;
        }
    }

    // Evaluate reverse strand
    if (check_reverse) {
        float val_rc = score_reverse_original(pssm, target, i, strand_mode) + spat_log;
        if (val_rc > best_val) {
            best_val = val_rc;
            best_dir = -1;
        }
    }

    return best_val;
}

PWMScorer::PWMScorer(const DnaPSSM& pssm, const std::string& genome_root, bool extend,
                     ScoringMode mode, char strand,
                     const std::vector<float>& spat_factor, int spat_bin_size, float score_thresh)
    : GenomeSeqScorer(genome_root, extend, strand), m_pssm(pssm), m_mode(mode), m_score_thresh(score_thresh)
{
    m_fwd_min_range = m_pssm.get_min_range();
    m_fwd_max_range = m_pssm.get_max_range();
    if (!spat_factor.empty()) {
        m_use_spat = true;
        m_spat_bin_size = std::max(1, spat_bin_size);

        // Precompute log of spatial factors
        m_spat_log_factors.resize(spat_factor.size());
        for (size_t i = 0; i < spat_factor.size(); ++i) {
            m_spat_log_factors[i] = std::log(std::max(1e-30f, spat_factor[i]));
        }
    }
    init_bound_scanner();
    init_block_tables();
}

PWMScorer::PWMScorer(const DnaPSSM& pssm, GenomeSeqFetch* shared_seqfetch, bool extend,
                     ScoringMode mode, char strand,
                     const std::vector<float>& spat_factor, int spat_bin_size, float score_thresh)
    : GenomeSeqScorer(shared_seqfetch, extend, strand), m_pssm(pssm), m_mode(mode), m_score_thresh(score_thresh)
{
    m_fwd_min_range = m_pssm.get_min_range();
    m_fwd_max_range = m_pssm.get_max_range();
    if (!spat_factor.empty()) {
        m_use_spat = true;
        m_spat_bin_size = std::max(1, spat_bin_size);

        // Precompute log of spatial factors
        m_spat_log_factors.resize(spat_factor.size());
        for (size_t i = 0; i < spat_factor.size(); ++i) {
            m_spat_log_factors[i] = std::log(std::max(1e-30f, spat_factor[i]));
        }
    }
    init_bound_scanner();
    init_block_tables();
}

void PWMScorer::init_block_tables()
{
    // calc_like() adds column k's weight of the k-th letter, and calc_like_rc()
    // column m-1-k's weight of its complement, from 0. Both answer -inf for a
    // window with a letter other than A, C, G or T; adding a weight of -inf
    // for such a letter answers the same unless a weight is NaN or +inf, which
    // then leaves every anchor to calc_like() and calc_like_rc() themselves.
    const size_t m = m_pssm.size();
    const float inf = std::numeric_limits<float>::infinity();
    m_block_wf.assign(m * 5, -inf);
    m_block_wr.assign(m * 5, -inf);
    m_block_ok = true;
    for (size_t k = 0; k < m; ++k) {
        for (int b = 0; b < 4; ++b) {
            const float w = m_pssm[(int)k].get_log_prob_from_code(b);
            if (std::isnan(w) || w == inf)
                m_block_ok = false;
            m_block_wf[k * 5 + b] = w;
            m_block_wr[(m - 1 - k) * 5 + (3 - b)] = w;
        }
    }
    m_block_codes.resize(kScoreBlock + m);
}

// out[j] = 0 + w[0][codes[j]] + w[1][codes[j + 1]] + ..., the columns in order,
// for j < n. Eight anchors at a time, each with its own accumulator: the eight
// sums are independent, where one anchor at a time is a chain of m dependent
// additions.
static inline void sum_tiles(const float* w, const uint8_t* codes, size_t n, size_t m, float* out)
{
    size_t j = 0;
    for (; j + 8 <= n; j += 8) {
        const uint8_t* c = codes + j;
        float a0 = 0.f, a1 = 0.f, a2 = 0.f, a3 = 0.f, a4 = 0.f, a5 = 0.f, a6 = 0.f, a7 = 0.f;
        for (size_t k = 0; k < m; ++k, ++c) {
            const float* wk = w + k * 5;
            a0 += wk[c[0]]; a1 += wk[c[1]]; a2 += wk[c[2]]; a3 += wk[c[3]];
            a4 += wk[c[4]]; a5 += wk[c[5]]; a6 += wk[c[6]]; a7 += wk[c[7]];
        }
        out[j] = a0; out[j + 1] = a1; out[j + 2] = a2; out[j + 3] = a3;
        out[j + 4] = a4; out[j + 5] = a5; out[j + 6] = a6; out[j + 7] = a7;
    }
    for (; j < n; ++j) {
        float a = 0.f;
        for (size_t k = 0; k < m; ++k)
            a += w[k * 5 + codes[j + k]];
        out[j] = a;
    }
}

// calc_like() into fwd[j] and, when want_rc, calc_like_rc() into rc[j], for the
// anchors i0 + j, j < n <= kScoreBlock, bit for bit: every anchor adds the
// same floats in the same order as those functions do. The block's letters
// are encoded once, where each window read and encoded all m of its own.
void PWMScorer::score_block(const std::string& target, size_t i0, size_t n, bool want_rc, float* fwd, float* rc)
{
    const size_t m = m_pssm.size();
    if (!m_block_ok) {
        for (size_t j = 0; j < n; ++j) {
            std::string::const_iterator it = target.begin() + i0 + j;
            m_pssm.calc_like(it, fwd[j]);
            if (want_rc)
                m_pssm.calc_like_rc(it, rc[j]);
        }
        return;
    }
    const unsigned char* lc = pwm_fast_scan::detail::letter_codes();
    const char* s = target.data() + i0;
    uint8_t* codes = m_block_codes.data();
    for (size_t j = 0; j + 1 < n + m; ++j)
        codes[j] = lc[(unsigned char)s[j]];
    sum_tiles(m_block_wf.data(), codes, n, m, fwd);
    if (want_rc)
        sum_tiles(m_block_wr.data(), codes, n, m, rc);
}

// Calls fn(i, tf, tr) for every anchor i in [lo, hi], in ascending order, or
// descending when `descending`, with tf and tr its calc_like() and (when
// want_rc) calc_like_rc() on the target. Every window must fit in the target.
template <class Fn>
void PWMScorer::for_scored_anchors(const std::string& target, size_t lo, size_t hi, bool want_rc,
                                   bool descending, Fn&& fn)
{
    if (lo > hi)
        return;
    float fwd[kScoreBlock], rc[kScoreBlock];
    const float* tr = want_rc ? rc : fwd;   // not read without want_rc
    const size_t total = hi - lo + 1;
    for (size_t done = 0; done < total;) {
        const size_t n = (total - done < kScoreBlock) ? total - done : kScoreBlock;
        const size_t i0 = descending ? hi + 1 - done - n : lo + done;
        score_block(target, i0, n, want_rc, fwd, rc);
        if (descending) {
            for (size_t j = n; j-- > 0;)
                fn(i0 + j, fwd[j], tr[j]);
        } else {
            for (size_t j = 0; j < n; ++j)
                fn(i0 + j, fwd[j], tr[j]);
        }
        done += n;
    }
}

void PWMScorer::init_bound_scanner()
{
    // Only the thresholded and maximum modes can skip a window; the
    // log-sum-exp needs every one.
    m_spat_log_max = 0.0f;
    if (m_use_spat && !m_spat_log_factors.empty())
        m_spat_log_max = *std::max_element(m_spat_log_factors.begin(), m_spat_log_factors.end());
    if (m_mode == TOTAL_LIKELIHOOD || m_pssm.size() == 0)
        return;
    // MISHA_DISABLE_PWM_SKIP=1 scores every window, for differential testing
    const char* disable_env = std::getenv("MISHA_DISABLE_PWM_SKIP");
    if (disable_env && std::string(disable_env) == "1")
        return;
    // The exact float weights calc_like() and calc_like_rc() add
    const size_t m = m_pssm.size();
    std::vector<float> logp(m * 4);
    for (size_t c = 0; c < m; ++c)
        for (int s = 0; s < 4; ++s)
            logp[c * 4 + s] = m_pssm[(int)c].get_log_prob_from_code(s);
    m_bound.init(logp.data(), (int)m);
}

void PWMScorer::target_strands(bool scan_fwd, bool scan_rev, bool& tf, bool& tr) const
{
    const bool minus = (m_strand == -1);
    tf = (scan_fwd && !minus) || (scan_rev && minus);
    tr = (scan_fwd && minus) || (scan_rev && !minus);
}

// The BoundScanner codes of the last letters a scan of this thread read. The
// pwm virtual tracks of one interval scan the same letters one after another,
// and a code depends on the letters alone, not on the motif. Reuse is decided
// by comparing the letters, so a different interval, chromosome, strand or
// sequence is encoded anew.
namespace {
struct ScanCodes {
    std::string seq;              // the letters
    std::vector<uint16_t> codes;  // codes[p] for p < seq.size(), letters past the end read as A
};
}

// Letters beyond this are scanned without keeping their codes (3 bytes a letter)
static const size_t kMaxCachedLetters = size_t(1) << 22;

// Codes for the nlet letters at s, valid for BoundScanner::scan(): the cached
// codes when their letters begin with these (a longer read serves a shorter
// motif), extended when these begin with the cached letters (a longer motif
// after a shorter one), else encoded anew.
static const uint16_t* scan_codes(const char* s, size_t nlet)
{
    static thread_local ScanCodes c;
    const size_t have = c.seq.size();
    if (have >= nlet && std::memcmp(c.seq.data(), s, nlet) == 0)
        return c.codes.data();
    size_t from = 0;
    if (have > 0 && have < nlet && std::memcmp(c.seq.data(), s, have) == 0) {
        // the last kQ - 1 codes read past the old end
        from = have > size_t(pwm_fast_scan::detail::kQ - 1) ? have - (pwm_fast_scan::detail::kQ - 1) : 0;
        c.seq.append(s + have, nlet - have);
    } else {
        c.seq.assign(s, nlet);
    }
    c.codes.resize(nlet);
    pwm_fast_scan::detail::encode(s, nlet, from, nlet - from, c.codes.data() + from);
    return c.codes.data();
}

// Calls fn(i) for every anchor i in [lo, hi] that may reach `cut` on a target
// strand it reads (tf: calc_like, tr: calc_like_rc); the others provably score
// below it there. Without a usable scanner, or for a range too short to pay for
// the codes, every anchor is visited.
template <class Fn>
void PWMScorer::visit_anchors(const std::string& target, size_t lo, size_t hi, bool tf, bool tr,
                              const double& cut, Fn&& fn)
{
    if (lo > hi)
        return;
    const size_t n = hi - lo + 1;
    if (!m_bound.usable() || n < pwm_fast_scan::kMinWindows || hi + m_pssm.size() > target.size()) {
        for (size_t i = lo; i <= hi; ++i)
            fn(i);
        return;
    }
    const char* s = target.data() + lo;
    const size_t nlet = n + m_pssm.size() - 1;
    if (nlet > kMaxCachedLetters)
        m_bound.scan(s, n, tf, tr, cut, [&](size_t x) { fn(lo + x); });
    else
        m_bound.scan(scan_codes(s, nlet), n, tf, tr, cut, [&](size_t x) { fn(lo + x); });
}

size_t PWMScorer::max_like_match_fast(const std::string& target, float& best_logp, int& best_dir,
                                      bool combine_strands)
{
    // DnaPSSM::max_like_match(), anchor by anchor: the forward strand always,
    // the reverse too when bidirectional, combined by log-sum-exp or the better
    // one taken; only a strictly greater value replaces the best.
    if (m_pssm.get_min_range() < 0) {
        std::string::const_iterator p = m_pssm.max_like_match(target, best_logp, best_dir, combine_strands);
        return size_t(p - target.begin());
    }
    best_logp = -std::numeric_limits<float>::infinity();
    if (target.length() < m_pssm.size())
        return 0;
    const bool bidirect = m_pssm.is_bidirect();
    const size_t lo = size_t(m_pssm.get_min_range());
    const size_t hi = m_pssm.max_offset(target.length());
    size_t best_pos = 0;
    double cut = -std::numeric_limits<double>::infinity();
    visit_anchors(target, lo, hi, true, bidirect, cut, [&](size_t i) {
        std::string::const_iterator it = target.begin() + i;
        float logp = 0;
        m_pssm.calc_like(it, logp);
        float total_logp = logp;
        int cur_dir = 1;
        if (bidirect) {
            float rlogp = 0;
            m_pssm.calc_like_rc(it, rlogp);
            if (combine_strands) {
                log_sum_log(total_logp, rlogp);
                cur_dir = 0;
            } else if (rlogp > logp) {
                total_logp = rlogp;
                cur_dir = -1;
            }
        }
        if (total_logp > best_logp) {
            best_logp = total_logp;
            best_pos = i;
            best_dir = cur_dir;
            cut = pwm_fast_scan::strand_cut(best_logp, (bidirect && combine_strands) ? 2 : 1, 0.0);
        }
    });
    return best_pos;
}

void PWMScorer::hits_in_range(const std::string& target, size_t lo, size_t hi,
                              std::vector<size_t>& idx, std::vector<float>& score, std::vector<int>& dir)
{
    // The anchors count_motif_hits_*() count, scored the same way
    const bool scan_both = m_pssm.is_bidirect();
    const bool scan_fwd  = scan_both || (m_strand == 1);
    const bool scan_rev  = scan_both || (m_strand == -1);
    bool tf, tr;
    target_strands(scan_fwd, scan_rev, tf, tr);
    const double cut = pwm_fast_scan::strand_cut(m_score_thresh, (scan_fwd && scan_rev) ? 2 : 1,
                                                 m_use_spat ? m_spat_log_max : 0.0f);
    visit_anchors(target, lo, hi, tf, tr, cut, [&](size_t i) {
        const float spat_log = m_use_spat ? get_spatial_log_factor(spat_pos(i)) : 0.0f;
        float comb = -std::numeric_limits<float>::infinity();
        float f = comb, rc = comb;
        bool have = false;
        if (scan_fwd) {
            f = score_forward_original(m_pssm, target, i, m_strand);
            comb = f;
            have = true;
        }
        if (scan_rev) {
            rc = score_reverse_original(m_pssm, target, i, m_strand);
            if (have) log_sum_log(comb, rc); else { comb = rc; have = true; }
        }
        const float v = m_use_spat ? comb + spat_log : comb;
        if (v >= m_score_thresh) {
            idx.push_back(i);
            score.push_back(v);
            // the strand read alone, or under bidirect the better one (forward on a tie),
            // as pwm.max.pos picks it
            dir.push_back(scan_both ? (rc > f ? -1 : 1) : (m_strand == -1 ? -1 : 1));
        }
    });
}

bool PWMScorer::collect_hits(const GInterval& interval, const GenomeChromKey& chromkey, std::vector<Hit>& hits)
{
    const int64_t motif_length = m_pssm.size();
    GInterval expanded_interval = calculate_expanded_interval(interval, chromkey, motif_length);
    expanded_interval.strand = m_strand;
    if (!m_extend && (expanded_interval.end - expanded_interval.start) < motif_length)
        return false;

    std::string target;
    size_t i_min = 0, i_max = 0;
    if (prepare_target(interval, chromkey, expanded_interval, target, i_min, i_max) != 0)
        return false;

    std::vector<size_t> idx;
    std::vector<float> score;
    std::vector<int> dir;
    hits_in_range(target, i_min, i_max, idx, score, dir);

    // ascending genomic order: on the minus strand the target runs against the genome
    const size_t n = idx.size();
    for (size_t k = 0; k < n; ++k) {
        const size_t j = (m_strand == -1) ? n - 1 - k : k;
        Hit h;
        h.start = anchor_genomic_pos(expanded_interval, idx[j], (size_t)motif_length, m_strand);
        h.end = h.start + motif_length;
        h.strand = dir[j];
        h.score = score[j];
        hits.push_back(h);
    }
    return true;
}

void PWMScorer::invalidate_cache()
{
    m_slide.valid = false;
    m_slide.populated = false;
    m_slide.stride = 0;
    m_spat_slide.valid = false;
}

// Get spatial log factor for a given position index
inline float PWMScorer::get_spatial_log_factor(size_t pos_index) const
{
    if (!m_use_spat || m_spat_log_factors.empty()) {
        return 0.0f;
    }
    
    const int bin_sz = std::max(1, m_spat_bin_size);
    size_t bin = pos_index / size_t(bin_sz);
    if (bin >= m_spat_log_factors.size()) {
        bin = m_spat_log_factors.size() - 1;
    }
    return m_spat_log_factors[bin];
}

// Spatial position of the anchor at target index i: its offset from the first anchor of the scan range in
// forward (genomic) order, so spatial bins count from the interval's 5' start on either strand. On the minus
// strand the target is reverse-complemented and that anchor sits at the range's last target index.
inline size_t PWMScorer::spat_pos(size_t i) const
{
    if (m_strand == -1)
        return size_t(m_pssm.get_max_range()) - i;
    return i - size_t(std::max(0, m_pssm.get_min_range()));
}

// Compute position result with strand and direction adjustments
double PWMScorer::compute_position_result(size_t index, size_t target_length, 
                                         size_t motif_length, int direction) const
{
    // A target shorter than the motif has no window at all; max_like_match()
    // returns begin() with -Inf. Report NaN rather than a fabricated position
    // (extend = FALSE already returns NaN for this case).
    if (target_length < motif_length) {
        return std::numeric_limits<float>::quiet_NaN();
    }

    // double, not float: a position is an exact integer only up to 2^24 in
    // binary32, so on an interval longer than ~16.7 Mb a reported position was
    // rounded to an even neighbour. Scores are still accumulated in float, so
    // widening the return type alone leaves every score bit-identical.
    double pos_result = double(index) + 1.0; // 1-based

    if (m_strand == -1) {
        // target is reverse-complemented: a window at target index `index` covers
        // forward-strand 0-based [target_length - index - motif_length, ...), so the
        // 1-based forward offset is target_length - index - motif_length + 1.
        // signed arithmetic: index + motif_length <= target_length holds at every
        // call site, but an unsigned underflow here would read as a huge position.
        pos_result = double(std::ptrdiff_t(target_length) - std::ptrdiff_t(index) - std::ptrdiff_t(motif_length)) + 1.0;
    }
    
    if (m_pssm.is_bidirect()) {
        pos_result = pos_result * direction;
    }
    
    return pos_result;
}

// Count motif hits without spatial weighting
double PWMScorer::count_motif_hits_no_spatial(const std::string& target, size_t motif_length)
{
    if (motif_length <= 0 || target.empty() || target.length() < motif_length) {
        return 0.0f;
    }

    // Decide which strands to scan:
    // - If bidirect, scan both strands regardless of m_strand
    // - If not bidirect, scan the strand indicated by m_strand (1 or -1)
    const bool scan_both = m_pssm.is_bidirect();
    const bool scan_fwd  = scan_both || (m_strand == 1);
    const bool scan_rev  = scan_both || (m_strand == -1);

    int count = 0;
    // Only anchors inside the spat_min/spat_max window
    const size_t lo = std::max(0, m_pssm.get_min_range());
    const size_t max_pos = m_pssm.max_offset(target.length());

    // Per-position union (LSE) across permitted strands, over the anchors that
    // can reach the threshold (visit_anchors skips only provable misses)
    bool tf, tr;
    target_strands(scan_fwd, scan_rev, tf, tr);
    const double cut = pwm_fast_scan::strand_cut(m_score_thresh, (scan_fwd && scan_rev) ? 2 : 1, 0.0);
    visit_anchors(target, lo, max_pos, tf, tr, cut, [&](size_t i) {
        float comb = -std::numeric_limits<float>::infinity();
        bool have = false;
        if (scan_fwd) {
            comb = score_forward_original(m_pssm, target, i, m_strand);
            have = true;
        }
        if (scan_rev) {
            float rc = score_reverse_original(m_pssm, target, i, m_strand);
            if (have) log_sum_log(comb, rc); else { comb = rc; have = true; }
        }
        if (comb >= m_score_thresh) count++;
    });

    return static_cast<float>(count);
}

// Count motif hits with spatial weighting
double PWMScorer::count_motif_hits_with_spatial(const std::string& target, size_t motif_length)
{
    if (target.length() < motif_length) {
        return 0.0f;
    }

    // Decide which strands to scan (same rules as non-spatial)
    const bool scan_both = m_pssm.is_bidirect();
    const bool scan_fwd  = scan_both || (m_strand == 1);
    const bool scan_rev  = scan_both || (m_strand == -1);

    int count = 0;
    // Only anchors inside the spat_min/spat_max window
    const size_t lo = std::max(0, m_pssm.get_min_range());
    const size_t max_pos = m_pssm.max_offset(target.length());

    // Per-position union (LSE) across permitted strands, with spatial offset.
    // Bins count from the window start, as in the other spatial paths.
    bool tf, tr;
    target_strands(scan_fwd, scan_rev, tf, tr);
    const double cut = pwm_fast_scan::strand_cut(m_score_thresh, (scan_fwd && scan_rev) ? 2 : 1, m_spat_log_max);
    visit_anchors(target, lo, max_pos, tf, tr, cut, [&](size_t i) {
        float spat_log = get_spatial_log_factor(spat_pos(i));
        float comb = -std::numeric_limits<float>::infinity();
        bool have = false;
        if (scan_fwd) {
            comb = score_forward_original(m_pssm, target, i, m_strand);
            have = true;
        }
        if (scan_rev) {
            float rc = score_reverse_original(m_pssm, target, i, m_strand);
            if (have) log_sum_log(comb, rc); else { comb = rc; have = true; }
        }
        if (comb + spat_log >= m_score_thresh) count++;
    });

    return static_cast<float>(count);
}

// Get max likelihood position with spatial weighting
double PWMScorer::get_max_likelihood_pos_with_spatial(const std::string& target, size_t motif_length)
{
    if (target.length() < motif_length) {
        return std::numeric_limits<float>::quiet_NaN();
    }

    float best_val = -std::numeric_limits<float>::infinity();
    size_t best_index = 0;
    int best_dir = 1;

    size_t max_i_idx = m_pssm.max_offset(target.size());
    size_t min_i_idx = std::min<size_t>(std::max(0, m_pssm.get_min_range()), max_i_idx);

    // For bidirectional PSSMs, always check both strands (matching max_like_match behavior)
    // For non-bidirectional PSSMs, respect m_strand
    bool check_forward = m_pssm.is_bidirect() || (m_strand != -1);
    bool check_reverse = m_pssm.is_bidirect() || (m_strand != 1);

    // Only an anchor that can beat the best so far is scored
    bool tf, tr;
    target_strands(check_forward, check_reverse, tf, tr);
    double cut = -std::numeric_limits<double>::infinity();
    visit_anchors(target, min_i_idx, max_i_idx, tf, tr, cut, [&](size_t i) {
        float spat_log = get_spatial_log_factor(spat_pos(i));

        // Forward strand. Must go through the *_original helpers: when m_strand == -1
        // the target is already reverse-complemented, so calc_like() on it would score
        // the original MINUS strand while reporting best_dir = 1.
        if (check_forward) {
            float val = score_forward_original(m_pssm, target, i, m_strand) + spat_log;
            if (val > best_val) {
                best_val = val;
                best_index = i;
                best_dir = 1;
            }
        }

        // Reverse strand
        if (check_reverse) {
            float val_rc = score_reverse_original(m_pssm, target, i, m_strand) + spat_log;
            if (val_rc > best_val) {
                best_val = val_rc;
                best_index = i;
                best_dir = -1;
            }
        }
        cut = pwm_fast_scan::strand_cut(best_val, 1, m_spat_log_max);
    });

    m_last_max_score = best_val;
    if (!std::isfinite(best_val)) {
        // No anchor was scorable: NaN, as in score_without_spatial(). best_index
        // is still 0 here and would report a made-up position.
        return std::numeric_limits<double>::quiet_NaN();
    }
    return compute_position_result(best_index, target.length(), motif_length, best_dir);
}

// Score without spatial weighting
double PWMScorer::score_without_spatial(const std::string& target, int64_t motif_length)
{
    if (m_mode == TOTAL_LIKELIHOOD) {
        float energy;
        m_pssm.integrate_like(target, energy);
        return energy;
    }
    
    if (m_mode == MOTIF_COUNT) {
        return count_motif_hits_no_spatial(target, motif_length);
    }
    
    // MAX_LIKELIHOOD or MAX_LIKELIHOOD_POS
    float best_logp;
    int best_dir = 1; // max_like_match() returns early without setting it
    bool combine_strands = (m_mode == MAX_LIKELIHOOD);
    size_t pos_idx = max_like_match_fast(target, best_logp, best_dir, combine_strands);

    if (m_mode == MAX_LIKELIHOOD) {
        return best_logp;
    }
    
    // MAX_LIKELIHOOD_POS
    m_last_max_score = best_logp;
    if (!std::isfinite(best_logp)) {
        // No anchor was scorable, so there is no position to name. NaN is what
        // the rest of the family answers here, and what the docs promise;
        // best_pos is target.begin() in this case, so reporting it would give
        // a confident 1.
        return std::numeric_limits<double>::quiet_NaN();
    }
    return compute_position_result(pos_idx, target.length(), motif_length, best_dir);
}

// Score with spatial weighting
double PWMScorer::score_with_spatial(const std::string& target, int64_t motif_length)
{
    if (m_spat_log_factors.empty()) {
        return std::numeric_limits<float>::quiet_NaN();
    }

    if (m_mode == TOTAL_LIKELIHOOD || m_mode == MAX_LIKELIHOOD) {
        // Per anchor: the strand union (or the selected strand) plus its spatial weight; then log-sum-exp
        // (pwm) or maximum (pwm.max) over the anchors of the scan range.
        float energy = -std::numeric_limits<float>::infinity();
        if (target.length() < size_t(motif_length))
            return energy;
        const size_t lo = std::max(0, m_pssm.get_min_range());
        const size_t hi = m_pssm.max_offset(target.length());
        const bool bidirect = m_pssm.is_bidirect();
        if (m_mode == TOTAL_LIKELIHOOD) {
            for_scored_anchors(target, lo, hi, bidirect, false, [&](size_t i, float tf, float tr) {
                const float spat = get_spatial_log_factor(spat_pos(i));
                // An anchor far below the running total adds +0.0f to it:
                // log_sum_log() would add logf(1 + expf(d)) with d < -17.5,
                // where expf(d) < 2^-25, 1 + expf(d) is exactly 1 in float. Its strand
                // union is at most the larger strand plus log 2 (and roundings
                // well under 0.1 at |energy| < 1e6), so the larger strand
                // decides without the union's expf and logf.
                const float bound = (bidirect ? std::max(tf, tr) : tf) + spat;
                if (std::isfinite(bound) && !std::isnan(tf) && !std::isnan(tr) && std::isfinite(energy) &&
                    std::fabs(energy) < 1e6f && bound < energy - 18.5f) {
                    energy += 0.0f;
                    return;
                }
                const float v = pos_value_from(bidirect, tf, tr, m_strand, spat);
                log_sum_log(energy, v);
            });
            return energy;
        }
        // pwm.max: only an anchor that can beat the best so far is scored
        bool tf, tr;
        target_strands(bidirect || m_strand != -1, bidirect || m_strand == -1, tf, tr);
        double cut = -std::numeric_limits<double>::infinity();
        visit_anchors(target, lo, hi, tf, tr, cut, [&](size_t i) {
            const float v = pos_value_with_spat(m_pssm, target, i, m_strand, get_spatial_log_factor(spat_pos(i)));
            if (v > energy) {
                energy = v;
                cut = pwm_fast_scan::strand_cut(energy, bidirect ? 2 : 1, m_spat_log_max);
            }
        });
        return energy;
    }

    if (m_mode == MOTIF_COUNT) {
        return count_motif_hits_with_spatial(target, motif_length);
    }

    // MAX_LIKELIHOOD_POS
    return get_max_likelihood_pos_with_spatial(target, motif_length);
}

// The values pos_value_from() gives, without a spatial term, for the n anchors
// at target indices in_lo .. in_lo + n - 1 of a plus-strand target, taken from
// scores computed ahead, or nullptr. A short slide would otherwise score its
// few incoming anchors in a call of its own, encoding motif_len - 1 letters
// past them each time; the scores ahead cover the next kAheadAnchors anchors
// in one pass. A value depends only on the letters of its window, and the
// stored letters must equal the target's, so a read that differs (another
// sequence, a substituted base) is scored as before.
const float* PWMScorer::scores_ahead(const std::string& target, const GInterval& expanded_interval,
                                     size_t in_lo, size_t n, const GenomeChromKey& chromkey)
{
    // Not past the read asked for while reads depend on the interval scored
    if (n >= kScoreBlock || m_seqfetch_ptr->exact_reads())
        return nullptr;
    const size_t m = m_pssm.size();
    const size_t nlet = n + m - 1;
    const int64_t g = expanded_interval.start + int64_t(in_lo);
    AheadScores& a = m_ahead;
    auto covers = [&]() {
        return a.chromid == expanded_interval.chromid && g >= a.start &&
               g + int64_t(n) <= a.start + int64_t(a.vals.size());
    };
    if (!covers()) {
        a.chromid = -1;
        GInterval ahead = expanded_interval;
        ahead.start = g;
        ahead.end = std::min<int64_t>(g + int64_t(kAheadAnchors + m - 1),
                                      chromkey.get_chrom_size(expanded_interval.chromid));
        if (ahead.end - ahead.start < int64_t(nlet))
            return nullptr;
        try {
            m_seqfetch_ptr->read_interval(ahead, chromkey, a.letters);
        } catch (TGLException&) {
            return nullptr;
        }
        if (a.letters.size() < nlet)
            return nullptr;
        a.seq.assign(a.letters.begin(), a.letters.end());
        a.vals.resize(a.seq.size() - m + 1);
        const bool bidirect = m_pssm.is_bidirect();
        for_scored_anchors(a.seq, 0, a.vals.size() - 1, bidirect, false, [&](size_t i, float tf, float tr) {
            a.vals[i] = pos_value_from(bidirect, tf, tr, m_strand, 0.0f);
        });
        a.chromid = expanded_interval.chromid;
        a.start = g;
    }
    const size_t off = size_t(g - a.start);
    if (std::memcmp(a.seq.data() + off, target.data() + in_lo, nlet) != 0)
        return nullptr;
    return a.vals.data() + off;
}

// Try to advance the sliding window by stride positions
double PWMScorer::try_slide_window(const std::string& target,
                                  const GInterval& original_interval,
                                  const GInterval& expanded_interval,
                                  size_t i_min, size_t i_max, size_t motif_len, size_t stride,
                                  const GenomeChromKey& chromkey)
{
    const size_t W = m_slide.window_size;
    const size_t first_incoming_pos = m_slide.pos0 + W;
    const size_t tlen = target.size();
    char strand_mode = m_strand;

    if (m_mode == TOTAL_LIKELIHOOD) {
        // With END-only extension policy (correct behavior):
        // Plus strand: new anchors appear at high target indices (close to i_max).
        // Minus strand: target is reverse-complemented, so new anchors appear at low indices (close to i_min).
        //
        // Difference is in deque management due to RC reversal:
        // Plus strand: target forward, old at front, new at back → pop front, push back
        // Minus strand: target RC'd, old at back, new at front → pop back, push front

        const bool bidirect = m_pssm.is_bidirect();
        if (m_strand == -1) {
            // Minus strand: pop from back (lowest genomic starts), push new anchors to front.
            for (size_t k = 0; k < stride; ++k) {
                m_slide.rlse.pop_back();
            }

            // New anchors on minus strand reside at the lowest target indices (i_min, i_min+1, ...),
            // so push them in reverse order to keep the deque in ascending target-index order.
            if (i_min + stride - 1 + motif_len > tlen) {
                return std::numeric_limits<float>::quiet_NaN();
            }
            for_scored_anchors(target, i_min, i_min + stride - 1, bidirect, true,
                               [&](size_t incoming_i, float tf, float tr) {
                const size_t k = incoming_i - i_min + 1;
                float val = pos_value_from(bidirect, tf, tr, strand_mode,
                                           get_spatial_log_factor(first_incoming_pos + (stride - k)));
                m_slide.rlse.push_front(val);
            });
        } else {
            // Plus strand: pop from front, push to back.
            //
            // A tile (stride == window) pops every value. The last pop always
            // takes the maximum, the only entry left in maxdq, and resums an
            // empty window: M = -inf, sum_scaled = 0, both deques empty, with W
            // and steps_since_refresh untouched. Setting that state directly
            // skips the exp of every earlier pop. This needs maxdq to match the
            // window by value, which a NaN value breaks; m_block_ok rules out
            // the NaN and +inf weights that could produce one.
            RunningLogSumExp& rlse = m_slide.rlse;
            if (m_block_ok && stride == rlse.window.size()) {
                rlse.window.clear();
                rlse.maxdq.clear();
                rlse.M = -std::numeric_limits<double>::infinity();
                rlse.sum_scaled = 0.0;
            } else {
                for (size_t k = 0; k < stride; ++k)
                    rlse.pop_front();
            }

            // Push incoming values from the right side
            if (i_max + motif_len > tlen) {
                return std::numeric_limits<float>::quiet_NaN();
            }
            const size_t in_lo = i_max - (stride - 1);
            const float* ahead = m_use_spat ? nullptr : scores_ahead(target, expanded_interval, in_lo, stride, chromkey);
            if (ahead) {
                for (size_t k = 0; k < stride; ++k)
                    m_slide.rlse.push(ahead[k]);
            } else {
                for_scored_anchors(target, in_lo, i_max, bidirect, false,
                                   [&](size_t incoming_i, float tf, float tr) {
                    const size_t k = incoming_i - in_lo;
                    float val = pos_value_from(bidirect, tf, tr, strand_mode,
                                               get_spatial_log_factor(first_incoming_pos + k));
                    m_slide.rlse.push(val);
                });
            }
        }

        // Update cache state
        m_slide.pos0 += stride;
        m_slide.last_interval_start = original_interval.start;
        m_slide.last_interval_end = original_interval.end;
        m_slide.last_i_min = i_min;
        m_slide.last_i_max = i_max;
        m_slide.stride = stride;

        return (float)m_slide.rlse.value();
    }

    if (m_mode == MAX_LIKELIHOOD) {
        // Pop outgoing values - advance base by stride.
        // RunningMaxDeque is keyed on genomic position and evicts from the low
        // end, so the deque must be in ascending genomic order. On the minus
        // strand that is DESCENDING target index, because the target is
        // reverse-complemented.
        m_slide.rmax.pop_front(m_slide.rmax.base_genomic_pos + stride);

        // Push incoming values (log-summed strands, like TOTAL_LIKELIHOOD).
        // Plus strand: the new anchors sit at the high target indices (near
        // i_max). Minus strand: at the low ones (near i_min), and they must be
        // pushed high index first so genomic position still ascends.
        //
        // NOTE the spatial factor below is indexed by k, i.e. in the loop's own
        // order, while the minus-strand incoming_i runs DOWNWARD. That pairs
        // spatial slot `first_incoming_pos + k` with target index
        // `i_min + stride-1-k`, which is only the right pairing because this
        // whole function is reached exclusively when m_use_spat is false (the
        // spatial modes go through can_use_spatial_sliding/spat_slide_once in
        // score_interval), so get_spatial_log_factor() returns 0 here for every
        // k. If that guard ever moves, this ordering has to be revisited: the
        // TOTAL_LIKELIHOOD branch above walks k from stride down to 1 and uses
        // `first_incoming_pos + (stride - k)` for exactly this reason.
        const bool bidirect = m_pssm.is_bidirect();
        const bool is_minus = (strand_mode == -1);
        const size_t in_lo = is_minus ? i_min : i_max - (stride - 1);
        const size_t in_hi = in_lo + (stride - 1);
        if (in_hi + motif_len > tlen) {
            return std::numeric_limits<float>::quiet_NaN();
        }
        for_scored_anchors(target, in_lo, in_hi, bidirect, is_minus,
                           [&](size_t incoming_i, float tf, float tr) {
            const size_t k = is_minus ? in_hi - incoming_i : incoming_i - in_lo;
            float val = pos_value_from(bidirect, tf, tr, strand_mode,
                                       get_spatial_log_factor(first_incoming_pos + k));
            int64_t genomic_pos = anchor_genomic_pos(expanded_interval, incoming_i, motif_len, strand_mode);
            m_slide.rmax.push(val, 1, genomic_pos);  // Direction doesn't matter for MAX_LIKELIHOOD
        });

        // Update cache state
        m_slide.pos0 += stride;
        m_slide.last_interval_start = original_interval.start;
        m_slide.last_interval_end = original_interval.end;
        m_slide.last_i_min = i_min;
        m_slide.last_i_max = i_max;
        m_slide.stride = stride;

        return m_slide.rmax.value();
    }

    // CURRENTLY UNREACHABLE, kept deliberately. score_interval() routes this
    // mode away from the non-spatial slide entirely - "if (!m_use_spat &&
    // m_mode != MAX_LIKELIHOOD_POS)" - so pwm.max.pos without spatial params is
    // answered by score_without_spatial() and with them by the spatial slide.
    // Left in place, and kept correct, rather than deleted: it is the branch
    // that would run if that routing ever changed, and PWMScorer is shared with
    // pymisha, where the routing is not guaranteed to stay identical. The
    // spatial-factor ordering note on the MAX_LIKELIHOOD branch above applies
    // here too.
    if (m_mode == MAX_LIKELIHOOD_POS) {
        // Pop outgoing values - advance base by stride
        m_slide.rmax.pop_front(m_slide.rmax.base_genomic_pos + stride);

        // Push incoming values with strand direction and genomic position.
        // Same index/eviction geometry as MAX_LIKELIHOOD above.
        for (size_t k = 0; k < stride; ++k) {
            size_t incoming_i = (strand_mode == -1)
                ? (i_min + (stride - 1 - k))
                : (i_max - (stride - 1 - k));
            if (incoming_i + motif_len > tlen) {
                return std::numeric_limits<float>::quiet_NaN();
            }
            int best_dir = 1;
            float val = pos_value_with_dir(m_pssm, target, incoming_i, strand_mode,
                                           get_spatial_log_factor(first_incoming_pos + k),
                                           best_dir);
            int64_t genomic_pos = anchor_genomic_pos(expanded_interval, incoming_i, motif_len, strand_mode);
            m_slide.rmax.push(val, best_dir, genomic_pos);
        }

        // Update cache state
        m_slide.pos0 += stride;
        m_slide.last_interval_start = original_interval.start;
        m_slide.last_interval_end = original_interval.end;
        m_slide.last_i_min = i_min;
        m_slide.last_i_max = i_max;
        m_slide.stride = stride;

        // MAX_LIKELIHOOD_POS: Get genomic position directly from deque
        int64_t best_genomic_pos = m_slide.rmax.argmax_genomic_position();
        int best_dir = m_slide.rmax.argmax_direction();

        m_last_max_score = m_slide.rmax.value();

        // Convert genomic position to index in target string
        size_t pos_in_target = anchor_target_index(expanded_interval, best_genomic_pos, motif_len, strand_mode);

        // Use compute_position_result like the non-sliding implementation
        return compute_position_result(pos_in_target, target.length(), motif_len, best_dir);
    }

    if (m_mode == MOTIF_COUNT) {
        bool is_minus = (strand_mode == -1);

        const bool scan_both = m_pssm.is_bidirect();
        const bool scan_fwd  = scan_both || (strand_mode == 1);
        const bool scan_rev  = scan_both || (strand_mode == -1);

        if (is_minus) {
            // Minus strand: pop from back, push to front
            for (size_t k = 0; k < stride && !m_slide.hits.empty(); ++k) {
                m_slide.hit_count -= m_slide.hits.back();
                m_slide.hits.pop_back();
            }
        } else {
            // Plus strand: pop from front, push to back
            for (size_t k = 0; k < stride && !m_slide.hits.empty(); ++k) {
                m_slide.hit_count -= m_slide.hits.front();
                m_slide.hits.pop_front();
            }
        }

        // The incoming anchors: near i_min on the minus strand (the target is
        // reverse-complemented), near i_max on the plus strand.
        const size_t in_lo = is_minus ? i_min : i_max - (stride - 1);
        const size_t in_hi = is_minus ? i_min + (stride - 1) : i_max;
        if (in_hi + motif_len > tlen) {
            return std::numeric_limits<float>::quiet_NaN();
        }

        // Union hits (0/1 per anchor, by target index); an anchor that cannot
        // reach the threshold is a 0 without being scored.
        std::vector<uint8_t> inc(stride, 0);
        bool tf, tr;
        target_strands(scan_fwd, scan_rev, tf, tr);
        const double cut = pwm_fast_scan::strand_cut(m_score_thresh, (scan_fwd && scan_rev) ? 2 : 1,
                                                     m_use_spat ? m_spat_log_max : 0.0f);
        visit_anchors(target, in_lo, in_hi, tf, tr, cut, [&](size_t incoming_i) {
            const size_t d = incoming_i - in_lo;
            // spatial slot: walking forward in genomic order from the old window's edge
            float spat_log = get_spatial_log_factor(first_incoming_pos + (is_minus ? (stride - 1 - d) : d));

            float comb = -std::numeric_limits<float>::infinity();
            bool have = false;
            if (scan_fwd) {
                float f = score_forward_original(m_pssm, target, incoming_i, strand_mode);
                comb = f; have = true;
            }
            if (scan_rev) {
                float rc = score_reverse_original(m_pssm, target, incoming_i, strand_mode);
                if (have) log_sum_log(comb, rc); else { comb = rc; have = true; }
            }

            inc[d] = ((comb + spat_log) >= m_score_thresh) ? 1 : 0;
        });

        if (is_minus) {
            // pushed at the front highest target index first, so the deque stays ascending
            for (size_t k = stride; k > 0; --k) {
                m_slide.hits.push_front(inc[k - 1]);
                m_slide.hit_count += inc[k - 1];
            }
        } else {
            for (size_t k = 0; k < stride; ++k) {
                m_slide.hits.push_back(inc[k]);
                m_slide.hit_count += inc[k];
            }
        }

        // Update cache state
        m_slide.pos0 += stride;
        m_slide.last_interval_start = original_interval.start;
        m_slide.last_interval_end = original_interval.end;
        m_slide.last_i_min = i_min;
        m_slide.last_i_max = i_max;
        m_slide.stride = stride;

        return (float)m_slide.hit_count;
    }

    return std::numeric_limits<float>::quiet_NaN();
}

// Initialize/seed the sliding window
// The window's answer without materialising the window.
//
// Every loop below is the corresponding loop in seed_sliding_window(), with the
// push_back replaced by a scalar update, so the two agree by construction
// rather than by a second derivation. Used where the cache would not be reused
// (see MAX_CACHED_WINDOW_ANCHORS), which is exactly where building it is pure
// cost - at ~21 bytes per anchor, 4.2 GB on a whole mm10 chr1.
double PWMScorer::reduce_window(const std::string& target,
                                const GInterval& expanded_interval,
                                size_t i_min, size_t i_max, size_t motif_len)
{
    const char strand_mode = m_strand;

    if (m_mode == MAX_LIKELIHOOD) {
        // The running maximum below, over the anchors that can beat the best so
        // far: a skipped anchor scores strictly below it, and only a strictly
        // greater value replaces it.
        const bool bidirect = m_pssm.is_bidirect();
        bool tf, tr;
        target_strands(bidirect || strand_mode != -1, bidirect || strand_mode == -1, tf, tr);
        float best = -std::numeric_limits<float>::infinity();
        double cut = -std::numeric_limits<double>::infinity();
        visit_anchors(target, i_min, i_max, tf, tr, cut, [&](size_t i) {
            const float v = pos_value_with_spat(m_pssm, target, i, strand_mode,
                                                get_spatial_log_factor(i - i_min));
            if (v > best) {
                best = v;
                cut = pwm_fast_scan::strand_cut(best, bidirect ? 2 : 1, m_use_spat ? m_spat_log_max : 0.0f);
            }
        });
        return best;
    }

    if (m_mode == TOTAL_LIKELIHOOD) {
        // A streaming log-sum-exp with the same max shift RunningLogSumExp::init()
        // applies, over the same per-anchor value.
        const bool bidirect = m_pssm.is_bidirect();
        double M = -std::numeric_limits<double>::infinity();
        double sum = 0.0;
        for_scored_anchors(target, i_min, i_max, bidirect, false, [&](size_t i, float tf, float tr) {
            const float v = pos_value_from(bidirect, tf, tr, strand_mode,
                                           get_spatial_log_factor(i - i_min));
            if (!std::isfinite(v)) return;   // -inf contributes nothing
            if (double(v) > M) {
                if (std::isfinite(M)) sum *= std::exp(M - double(v));
                else sum = 0.0;
                M = v;
            }
            sum += std::exp(double(v) - M);
        });
        // (float), because the populating path returns RunningLogSumExp's
        // value through the same cast. Without it `pwm` became path-dependent
        // by ~2e-07 - under an ulp, but master answered the same number
        // whichever path ran, and that is worth keeping.
        return std::isfinite(M) ? (float)(M + std::log(sum))
                                : -std::numeric_limits<double>::infinity();
    }

    if (m_mode == MAX_LIKELIHOOD_POS) {
        float best = -std::numeric_limits<float>::infinity();
        int best_dir = 1;
        size_t best_i = i_min;
        bool any = false;
        for (size_t i = i_min; i <= i_max; ++i) {
            int dir = 1;
            const float v = pos_value_with_dir(m_pssm, target, i, strand_mode,
                                               get_spatial_log_factor(i - i_min), dir);
            // On a tie this keeps the FIRST anchor in ASCENDING TARGET INDEX.
            // RunningMaxDeque, seeded in ascending GENOMIC order, keeps the
            // first in that order - the same anchor on the plus strand and the
            // opposite one on the minus, where the target is reverse
            // complemented. Unreachable in misha (MAX_LIKELIHOOD_POS never
            // takes this path) but PWMScorer is shared with pymisha, so the
            // minus-strand case is matched explicitly rather than left to
            // differ if the routing ever changes.
            const bool takes = !any || v > best ||
                               (v == best && m_strand == -1);
            if (takes) { best = v; best_dir = dir; best_i = i; any = true; }
        }
        m_last_max_score = best;
        if (!std::isfinite(best))
            return std::numeric_limits<double>::quiet_NaN();
        return compute_position_result(best_i, target.length(), motif_len, best_dir);
    }

    if (m_mode == MOTIF_COUNT) {
        const bool scan_both = m_pssm.is_bidirect();
        const bool scan_fwd  = scan_both || (strand_mode == 1);
        const bool scan_rev  = scan_both || (strand_mode == -1);
        size_t count = 0;
        bool tf, tr;
        target_strands(scan_fwd, scan_rev, tf, tr);
        const double cut = pwm_fast_scan::strand_cut(m_score_thresh, (scan_fwd && scan_rev) ? 2 : 1,
                                                     m_use_spat ? m_spat_log_max : 0.0f);
        visit_anchors(target, i_min, i_max, tf, tr, cut, [&](size_t i) {
            const size_t pos0_local = i - i_min;
            const float spat_log = get_spatial_log_factor(pos0_local);
            float comb = -std::numeric_limits<float>::infinity();
            bool have = false;
            if (scan_fwd) { comb = score_forward_original(m_pssm, target, i, strand_mode); have = true; }
            if (scan_rev) {
                const float rc = score_reverse_original(m_pssm, target, i, strand_mode);
                if (have) log_sum_log(comb, rc); else { comb = rc; have = true; }
            }
            if ((comb + spat_log) >= m_score_thresh) ++count;
        });
        return (double)count;
    }

    return std::numeric_limits<double>::quiet_NaN();
}

double PWMScorer::seed_sliding_window(const std::string& target,
                                     const GInterval& original_interval,
                                     const GInterval& expanded_interval,
                                     size_t i_min, size_t i_max, size_t motif_len,
                                     bool populate)
{
    char strand_mode = m_strand;

    if (!populate) {
        // The same scan, reduced into scalars instead of into three vectors and
        // two aggregators. The GEOMETRY is still recorded - only the
        // aggregators are skipped - so the next call can measure a stride
        // against it and populate if a slide turns out to be possible.
        m_slide.valid = true;
        m_slide.populated = false;
        m_slide.chromid = original_interval.chromid;
        m_slide.strand_mode = strand_mode;
        m_slide.last_interval_start = original_interval.start;
        m_slide.last_interval_end = original_interval.end;
        m_slide.last_i_min = i_min;
        m_slide.last_i_max = i_max;
        m_slide.window_size = i_max - i_min + 1;
        m_slide.pos0 = 0;
        m_slide.stride = 0;
        return reduce_window(target, expanded_interval, i_min, i_max, motif_len);
    }

    // Compute all values for the window
    std::vector<float> vals;
    std::vector<int> dirs;  // strand directions
    std::vector<int64_t> genomic_positions;  // genomic coordinates for each position
    vals.reserve(i_max - i_min + 1);
    dirs.reserve(i_max - i_min + 1);
    genomic_positions.reserve(i_max - i_min + 1);

    size_t pos0 = 0;

    // Use appropriate helper based on mode
    if (m_mode == TOTAL_LIKELIHOOD || m_mode == MAX_LIKELIHOOD) {
        // Use log-sum for TOTAL_LIKELIHOOD and MAX_LIKELIHOOD
        // MAX_LIKELIHOOD finds the max of the combined (log-summed) strand likelihoods
        const bool bidirect = m_pssm.is_bidirect();
        for_scored_anchors(target, i_min, i_max, bidirect, false, [&](size_t i, float tf, float tr) {
            float v = pos_value_from(bidirect, tf, tr, strand_mode,
                                     get_spatial_log_factor(pos0 + (i - i_min)));
            vals.push_back(v);
            dirs.push_back(1);  // Direction doesn't matter for these modes
            genomic_positions.push_back(anchor_genomic_pos(expanded_interval, i, motif_len, strand_mode));
        });
    } else if (m_mode == MAX_LIKELIHOOD_POS) {
        // Need best score and direction per position
        for (size_t i = i_min; i <= i_max; ++i) {
            int best_dir = 1;
            float v = pos_value_with_dir(m_pssm, target, i, strand_mode,
                                         get_spatial_log_factor(pos0 + (i - i_min)),
                                         best_dir);
            vals.push_back(v);
            dirs.push_back(best_dir);
            genomic_positions.push_back(anchor_genomic_pos(expanded_interval, i, motif_len, strand_mode));
        }
    } else { // MOTIF_COUNT: handled separately below (per-position union)
        // no-op: we don't need vals/dirs here
    }

    size_t W = (m_mode == MOTIF_COUNT) ? (i_max - i_min + 1) : vals.size();

    // Store geometry (using original interval for cache coherency)
    m_slide.valid = true;
    m_slide.chromid = original_interval.chromid;
    m_slide.strand_mode = strand_mode;
    m_slide.last_interval_start = original_interval.start;
    m_slide.last_interval_end = original_interval.end;
    m_slide.last_i_min = i_min;
    m_slide.last_i_max = i_max;
    m_slide.window_size = W;
    m_slide.pos0 = 0;
    m_slide.stride = 0;
    m_slide.populated = true;

    // RunningMaxDeque must be seeded in ascending genomic order, which on the
    // minus strand is descending target index (the target is reverse-
    // complemented). RunningLogSumExp is indexed by target position instead, so
    // vals itself stays in ascending target-index order for TOTAL_LIKELIHOOD.
    auto seed_rmax = [&]() {
        if (strand_mode == -1) {
            m_slide.rmax.clear();
            for (size_t k = vals.size(); k > 0; --k) {
                m_slide.rmax.push(vals[k - 1], dirs[k - 1], genomic_positions[k - 1]);
            }
        } else {
            m_slide.rmax.init(vals, dirs, genomic_positions);
        }
    };

    // Seed aggregators based on mode
    if (m_mode == TOTAL_LIKELIHOOD) {
        m_slide.rlse.init(vals);
        return (float)m_slide.rlse.value();
    }

    if (m_mode == MAX_LIKELIHOOD) {
        seed_rmax();
        return m_slide.rmax.value();
    }

    // Unreachable for the same reason as try_slide_window()'s MAX_LIKELIHOOD_POS
    // branch (see the note there), and kept for the same reason.
    if (m_mode == MAX_LIKELIHOOD_POS) {
        seed_rmax();

        // MAX_LIKELIHOOD_POS: Get genomic position directly from deque
        int64_t best_genomic_pos = m_slide.rmax.argmax_genomic_position();
        int best_dir = m_slide.rmax.argmax_direction();

        m_last_max_score = m_slide.rmax.value();

        // Convert genomic position to index in target string
        size_t pos_in_target = anchor_target_index(expanded_interval, best_genomic_pos, motif_len, strand_mode);

        // Use compute_position_result like the non-sliding implementation
        return compute_position_result(pos_in_target, target.length(), motif_len, best_dir);
    }

    if (m_mode == MOTIF_COUNT) {
        m_slide.hits.clear();
        m_slide.hit_count = 0;

        const bool scan_both = m_pssm.is_bidirect();
        const bool scan_fwd  = scan_both || (strand_mode == 1);
        const bool scan_rev  = scan_both || (strand_mode == -1);

        // One 0/1 per anchor in ascending target order; an anchor that cannot
        // reach the threshold is a 0 without being scored.
        std::vector<uint8_t> hitv(i_max - i_min + 1, 0);
        bool tf, tr;
        target_strands(scan_fwd, scan_rev, tf, tr);
        const double cut = pwm_fast_scan::strand_cut(m_score_thresh, (scan_fwd && scan_rev) ? 2 : 1,
                                                     m_use_spat ? m_spat_log_max : 0.0f);
        visit_anchors(target, i_min, i_max, tf, tr, cut, [&](size_t i) {
            const size_t pos0_local = i - i_min;
            float spat_log = get_spatial_log_factor(pos0_local);

            float comb = -std::numeric_limits<float>::infinity();
            bool have = false;
            if (scan_fwd) {
                float f = score_forward_original(m_pssm, target, i, strand_mode);
                comb = f; have = true;
            }
            if (scan_rev) {
                float rc = score_reverse_original(m_pssm, target, i, strand_mode);
                if (have) log_sum_log(comb, rc); else { comb = rc; have = true; }
            }

            hitv[pos0_local] = ((comb + spat_log) >= m_score_thresh) ? 1 : 0;
        });
        for (uint8_t hit : hitv) {
            m_slide.hits.push_back(hit);
            m_slide.hit_count += hit;
        }
        return (float)m_slide.hit_count;
    }

    return std::numeric_limits<float>::quiet_NaN();
}

// Try to use sliding window optimization
double PWMScorer::score_with_sliding_window(const std::string& target,
                                           const GInterval& original_interval,
                                           const GInterval& expanded_interval,
                                           size_t i_min, size_t i_max, size_t motif_len,
                                           const GenomeChromKey& chromkey)
{
    char strand_mode = m_strand;

    // Calculate stride based on original interval movement
    size_t stride = 0;
    if (m_slide.valid) {
        int64_t step_start = original_interval.start - m_slide.last_interval_start;
        int64_t step_end = original_interval.end - m_slide.last_interval_end;
        if (step_start > 0 && step_start == step_end) {
            stride = static_cast<size_t>(step_start);
        }
    }

    // Check if we can slide
    bool stride_ok = m_slide.valid &&
                     stride > 0 &&
                     stride <= m_slide.window_size &&
                     (m_slide.stride == 0 || stride == m_slide.stride);

    bool can_slide =
        m_slide.valid && m_slide.populated &&
        m_slide.chromid == original_interval.chromid &&
        m_slide.strand_mode == strand_mode &&
        stride_ok &&
        (i_min == m_slide.last_i_min) &&
        (i_max == m_slide.last_i_max);

    // Try to slide if possible
    if (can_slide) {
        // double for the same reason the signatures are, though NOT because a
        // position flows through here: score_interval() routes MAX_LIKELIHOOD_POS
        // away from this path entirely ("!m_use_spat && m_mode !=
        // MAX_LIKELIHOOD_POS"), so the value is always a score. Widened to keep
        // the local from being the one narrowing left in a chain that is
        // otherwise double, if that routing ever changes - the sibling in
        // PottsScorer::seed_sliding_window() IS on the position path and was
        // load-bearing.
        double result = try_slide_window(target, original_interval, expanded_interval, i_min, i_max, motif_len, stride, chromkey);
        if (!std::isnan(result)) {
            return result;
        }
        // If sliding failed, fall through to re-seeding
    }

    // Seed or re-seed the window.
    //
    // Populate the aggregators only where a later slide could reuse an anchor,
    // and only where keeping the window is affordable. A stride at or beyond
    // the window size shares nothing with its predecessor; a window past
    // MAX_CACHED_WINDOW_ANCHORS cannot be reused by any iterator that would
    // also fit in memory. stride == 0 means "no usable history yet" - the
    // first call of a scan - where there is nothing to predict from, so the
    // size bound decides (pwm.max aside, below). PottsScorer::score_with_sliding_window()
    // makes the same decision, minus the size bound, which it needs too.
    // With a known stride the window demonstrably WILL be reused - `stride <
    // window` says the next interval starts inside it - so it is kept whatever
    // its size: refusing there costs a full re-scan per interval, and 1.1 Mb
    // windows stepping 1 kb ran 12.8x slower for the sake of 5-37 MB.
    //
    // A decline still records the geometry, so a scan whose next interval
    // starts inside this window populates on that call instead, at the price
    // of scanning its first window twice. Below the size bound the other
    // modes populate at once, which saves a sliding scan that second pass.
    // pwm.max declines the first call outright: its populate scores every
    // anchor, and so does each of its slides, while reduce_window() skips the
    // anchors BoundScanner proves below the running best and returns the same
    // maximum, so a tiled scan (stride == window) never builds the deque. The
    // size bound keeps out the gigabyte case: a whole-chromosome iterator has
    // no shift, so its window is as wide as its interval and nothing can slide
    // onto it.
    const size_t window = i_max - i_min + 1;
    const bool populate = (stride == 0) ? (m_mode != MAX_LIKELIHOOD && window <= MAX_CACHED_WINDOW_ANCHORS)
                                        : (stride < window);
    return seed_sliding_window(target, original_interval, expanded_interval, i_min, i_max, motif_len, populate);
}

int PWMScorer::prepare_target(const GInterval& interval, const GenomeChromKey& chromkey,
                              const GInterval& expanded_interval, std::string& target,
                              size_t& i_min, size_t& i_max)
{
    // Read sequence
    std::vector<char> seq;
    m_seqfetch_ptr->read_interval(expanded_interval, chromkey, seq);
    target.assign(seq.begin(), seq.end());

    const size_t tlen = target.size();
    const size_t motif_len = m_pssm.size();

    // Shorter than the motif only at a chromosome end, where the END padding is clipped: no
    // anchor, so NaN as for any interval without one, pwm.count included (nothing to count)
    if (tlen < motif_len)
        return 1;

    // On the minus strand the target is reverse-complemented: put the spat_min/spat_max range, which
    // counts from the interval start, onto the target indices of the same anchors.
    if (m_strand == -1) {
        const int64_t last = int64_t(tlen) - int64_t(motif_len);
        const int64_t fmin = std::max(0, m_fwd_min_range);
        const int64_t fmax = std::min<int64_t>(m_fwd_max_range, last);
        if (fmin > fmax)
            return 2;
        m_pssm.set_range(int(last - fmax), int(last - fmin));
    }

    // Calculate allowed start range
    i_min = std::max(0, m_pssm.get_min_range());
    i_max = m_pssm.max_offset(tlen);

    // Clamp the scanning window to anchors whose starts fall inside the iterator
    const int64_t interval_len = interval.end - interval.start;
    if (interval_len > 0) {
        const int64_t extra_left = std::max<int64_t>(0, interval.start - expanded_interval.start);
        const int64_t max_valid = static_cast<int64_t>(tlen - motif_len);

        auto clamp_index = [&](int64_t idx) -> size_t {
            if (idx < 0) {
                return 0;
            }
            if (idx > max_valid) {
                return static_cast<size_t>(std::max<int64_t>(0, max_valid));
            }
            return static_cast<size_t>(idx);
        };

        // For all strand modes, motif anchors start at extra_left in the fetched sequence
        // (since we extend END only, extra_left is always 0 when extend=true)
        int64_t desired_min = extra_left;
        int64_t desired_max = desired_min + interval_len - 1;

        size_t clamped_min = clamp_index(desired_min);
        size_t clamped_max = clamp_index(desired_max);

        if (clamped_min <= clamped_max) {
            i_min = std::max(i_min, clamped_min);
            i_max = std::min(i_max, clamped_max);
        } else {
            i_min = clamped_min;
            i_max = clamped_min;
        }
    }

    // No anchor inside both the iterator and the spat_min/spat_max
    // window (spat_min past a short bin's end): NaN, as for any
    // interval with no anchor. This used to reset i_min to 0 and scan
    // anchors outside the window. The caches are dropped, so the next
    // interval reseeds rather than slides from a window it did not see.
    if (i_min > i_max)
        return 2;
    return 0;
}

double PWMScorer::score_interval(const GInterval& interval, const GenomeChromKey& chromkey)
{
    // Calculate expanded interval to include full motif coverage
    // Every early return below leaves this at -inf, which is what
    // get_last_max_score() promises for a call that found no scorable anchor.
    m_last_max_score = -std::numeric_limits<double>::infinity();

    int64_t motif_length = m_pssm.size();
    GInterval expanded_interval = calculate_expanded_interval(interval, chromkey, motif_length);
    expanded_interval.strand = m_strand;

    // Check if interval is too small for motif
    if (!m_extend && (expanded_interval.end - expanded_interval.start) < motif_length) {
        return std::numeric_limits<float>::quiet_NaN();
    }

    try {
        std::string target;
        size_t i_min = 0, i_max = 0;
        const int prep = prepare_target(interval, chromkey, expanded_interval, target, i_min, i_max);
        if (prep == 2) {
            m_slide.valid = false;
            m_spat_slide.valid = false;
        }
        if (prep != 0)
            return std::numeric_limits<float>::quiet_NaN();

        const size_t motif_len = m_pssm.size();

        // Try spatial sliding window optimization
        if (m_use_spat) {
            size_t stride = 0;
            if (can_use_spatial_sliding(interval, expanded_interval, i_min, i_max, motif_len, stride)) {
                if (stride == 0) {
                    // Need to seed
                    spat_seed(target, expanded_interval, i_min, i_max, motif_len);
                } else {
                    // Can slide - loop stride times to handle stride>1.
                    // Step s brings in one anchor: walking forward from the
                    // old window's edge to the new one. Plus strand takes
                    // them at the high (i_max) end, minus strand - whose
                    // target is reverse-complemented - at the low (i_min) end.
                    for (size_t s = 0; s < stride; ++s) {
                        const size_t i_in_target = (m_strand == -1)
                            ? (i_min + (stride - 1 - s))
                            : (i_max - (stride - 1 - s));
                        spat_slide_once(target, expanded_interval, i_min, i_max, motif_len, i_in_target);
                        if (!m_spat_slide.valid) {
                            // Sliding failed, reseed
                            spat_seed(target, expanded_interval, i_min, i_max, motif_len);
                            break;
                        }
                    }
                }

                // Update cache state
                m_spat_slide.last_interval_start = interval.start;
                m_spat_slide.last_interval_end = interval.end;
                m_spat_slide.last_i_min = i_min;
                m_spat_slide.last_i_max = i_max;

                // Return answer based on mode
                switch (m_mode) {
                    case TOTAL_LIKELIHOOD:   return spat_answer_TOTAL();
                    case MAX_LIKELIHOOD:     return spat_answer_MAX();
                    case MAX_LIKELIHOOD_POS: return spat_answer_MAXPOS(target, expanded_interval, motif_len, i_min);
                    case MOTIF_COUNT:        return spat_answer_COUNT();
                    default: break;
                }
            }

            // Fallback to standard spatial scoring
            return score_with_spatial(target, motif_length);
        }

        // Non-spatial sliding window optimization (original code)
        if (!m_use_spat && m_mode != MAX_LIKELIHOOD_POS) {
            return score_with_sliding_window(target, interval, expanded_interval, i_min, i_max, motif_len, chromkey);
        }

        // Standard scoring without sliding window optimization
        if (m_use_spat) {
            return score_with_spatial(target, motif_length);
        } else {
            return score_without_spatial(target, motif_length);
        }

    } catch (TGLException &e) {
        if (GenomeSeqFetch::is_fasta_read_error(e))
            throw;
        return std::numeric_limits<float>::quiet_NaN();
    }
}

// ============================================================================
// Spatial Sliding Window Implementation
// ============================================================================

// Ring buffer and bin helpers
inline size_t PWMScorer::ring_idx_from_j(size_t j) const {
    return (m_spat_slide.head + j) % m_spat_slide.W;
}

inline size_t PWMScorer::j_from_ring_idx(size_t ridx) const {
    const size_t W = m_spat_slide.W;
    return (ridx + W - m_spat_slide.head) % W;
}

// Map j to spatial bin index, clamped to last bin (bins-1)
inline size_t PWMScorer::bin_of_j(size_t j) const {
    size_t b = j / (size_t)m_spat_slide.B;
    if (b >= m_spat_slide.bins) b = m_spat_slide.bins - 1;
    return b;
}

// Compute motif(s) at target offset `i_in_target` (0-based in expanded interval)
void PWMScorer::compute_motif_at(const std::string& target, size_t i_in_target,
                                 float& fwd, float& rc, uint8_t& has_f, uint8_t& has_r) {
    has_f = 0; has_r = 0;
    fwd = -std::numeric_limits<float>::infinity();
    rc = -std::numeric_limits<float>::infinity();

    // Respect strand / bidirect rules
    const bool check_fwd = (m_pssm.is_bidirect() || m_strand != -1);
    const bool check_rc  = (m_pssm.is_bidirect() || m_strand != +1);

    if (check_fwd) {
        fwd = score_forward_original(m_pssm, target, i_in_target, m_strand);
        has_f = 1;
    }
    if (check_rc) {
        rc = score_reverse_original(m_pssm, target, i_in_target, m_strand);
        has_r = 1;
    }
}

// COUNT helper: is this motif score a hit in bin b?
inline bool PWMScorer::is_hit(float m, size_t b) const {
    if (!std::isfinite(m)) return false;
    const float Lb = m_spat_log_factors[b];
    return (m + Lb) >= m_score_thresh;
}

inline float PWMScorer::combined_motif_score(size_t ridx) const {
    const SpatSlideCache& S = m_spat_slide;
    bool have = false;
    float combined = -std::numeric_limits<float>::infinity();

    if (S.has_fwd[ridx]) {
        combined = S.motif_fwd[ridx];
        have = true;
    }
    if (S.has_rc[ridx]) {
        if (have) {
            log_sum_log(combined, S.motif_rc[ridx]);
        } else {
            combined = S.motif_rc[ridx];
            have = true;
        }
    }
    return have ? combined : -std::numeric_limits<float>::infinity();
}

// TOTAL per-bin LSE maintenance
void PWMScorer::bin_total_recompute(size_t b) {
    SpatSlideCache& S = m_spat_slide;
    const size_t j0 = b * (size_t)S.B;
    const size_t j1 = (b == S.bins - 1) ? (S.W - 1) : (std::min(S.W, (b+1)*(size_t)S.B) - 1);

    double a = -std::numeric_limits<double>::infinity();
    // find joint anchor (max over all strands present in bin)
    for (size_t j = j0; j <= j1; ++j) {
        const size_t ridx = ring_idx_from_j(j);
        if (S.has_fwd[ridx]) a = std::max(a, (double)S.motif_fwd[ridx]);
        if (S.has_rc[ridx])  a = std::max(a, (double)S.motif_rc[ridx]);
    }
    if (!std::isfinite(a)) a = -std::numeric_limits<double>::infinity(); // empty bin

    double sf = 0.0, sr = 0.0;
    if (std::isfinite(a)) {
        for (size_t j = j0; j <= j1; ++j) {
            const size_t ridx = ring_idx_from_j(j);
            if (S.has_fwd[ridx]) sf += std::exp((double)S.motif_fwd[ridx] - a);
            if (S.has_rc[ridx])  sr += std::exp((double)S.motif_rc[ridx]  - a);
        }
    }
    S.bin_anchor[b] = a;
    S.bin_sum_fwd[b] = sf;
    S.bin_sum_rc[b]  = sr;
    S.bin_dirty[b] = 0;
}

// Add a single motif value to bin b; rebase if it becomes new anchor
void PWMScorer::bin_total_add(size_t b, float m, bool is_rc) {
    SpatSlideCache& S = m_spat_slide;
    double& a  = S.bin_anchor[b];
    double& sf = S.bin_sum_fwd[b];
    double& sr = S.bin_sum_rc[b];
    if (!std::isfinite(m)) return;

    if (!std::isfinite(a)) {
        a = m;
        if (is_rc) sr = 1.0; else sf = 1.0;
        return;
    }

    if ((double)m <= a) {
        double e = std::exp((double)m - a);
        if (is_rc) sr += e; else sf += e;
    } else {
        // new anchor -> rescale
        double scale = std::exp(a - (double)m);
        sf *= scale; sr *= scale; a = m;
        if (is_rc) sr += 1.0; else sf += 1.0;
    }
}

// Remove a single motif value from bin b
void PWMScorer::bin_total_remove(size_t b, float m, bool is_rc) {
    SpatSlideCache& S = m_spat_slide;
    if (!std::isfinite(m)) return;
    double& a  = S.bin_anchor[b];
    double& sf = S.bin_sum_fwd[b];
    double& sr = S.bin_sum_rc[b];

    if (!std::isfinite(a)) return;

    const double e = std::exp((double)m - a);
    if (is_rc) { sr -= e; if (sr < 0) sr = 0; }
    else       { sf -= e; if (sf < 0) sf = 0; }

    // If we removed (one of) the anchor elements, sums may get tiny/inaccurate — mark dirty.
    if (e > 0.5 || sf + sr < 1e-12) S.bin_dirty[b] = 1;
}

// MAX / MAX_POS per-bin maintenance
void PWMScorer::bin_max_maybe_recompute(size_t b, int exclude_ridx) {
    SpatSlideCache& S = m_spat_slide;
    const size_t j0 = b * (size_t)S.B;
    const size_t j1 = (b == S.bins - 1) ? (S.W - 1) : (std::min(S.W, (b+1)*(size_t)S.B) - 1);

    float best = -std::numeric_limits<float>::infinity();
    int best_idx = -1;
    int best_dir = +1;

    // For MAX_LIKELIHOOD with bidirectional, use LSE of strands (matching legacy behavior)
    // For MAX_LIKELIHOOD_POS, pick the best single strand to track direction
    const bool use_lse = (m_mode == MAX_LIKELIHOOD && m_pssm.is_bidirect());

    for (size_t j = j0; j <= j1; ++j) {
        const size_t ridx = ring_idx_from_j(j);
        if ((int)ridx == exclude_ridx) continue;

        if (use_lse && S.has_fwd[ridx] && S.has_rc[ridx]) {
            // Combine forward and reverse using log-sum-exp
            float combined = S.motif_fwd[ridx];
            log_sum_log(combined, S.motif_rc[ridx]);
            if (combined > best) {
                best = combined;
                best_idx = (int)ridx;
                best_dir = +1;  // Direction doesn't matter for MAX_LIKELIHOOD
            }
        } else {
            // MAX_POS or single strand: pick the best strand
            if (S.has_fwd[ridx] && S.motif_fwd[ridx] > best) {
                best = S.motif_fwd[ridx];
                best_idx = (int)ridx;
                best_dir = +1;
            }
            if (S.has_rc[ridx] && S.motif_rc[ridx] > best) {
                best = S.motif_rc[ridx];
                best_idx = (int)ridx;
                best_dir = -1;
            }
        }
    }
    S.bin_max[b] = { best, best_idx, best_dir };
}

void PWMScorer::bin_max_consider(size_t b, float m, int ridx, int dir) {
    SpatSlideCache& S = m_spat_slide;
    if (m > S.bin_max[b].val) {
        S.bin_max[b] = { m, ridx, dir };
    }
}

// Initialize the spatial sliding cache
void PWMScorer::spat_seed(const std::string& target, const GInterval& expd,
                          size_t i_min, size_t i_max, size_t motif_len) {
    SpatSlideCache& S = m_spat_slide;
    S.valid = false;
    S.head = 0;

    S.W = i_max - i_min + 1;
    S.B = m_spat_bin_size;
    const size_t spat_len = m_spat_log_factors.size();
    S.bins = std::min((size_t)std::ceil((double)S.W / (double)S.B), spat_len);

    // Allocate contiguous buffers
    S.motif_fwd.assign(S.W, -std::numeric_limits<float>::infinity());
    S.motif_rc.assign(S.W, -std::numeric_limits<float>::infinity());
    S.has_fwd.assign(S.W, 0);
    S.has_rc.assign(S.W, 0);

    S.bin_anchor.assign(S.bins, -std::numeric_limits<double>::infinity());
    S.bin_sum_fwd.assign(S.bins, 0.0);
    S.bin_sum_rc.assign(S.bins, 0.0);
    S.bin_dirty.assign(S.bins, 0);

    S.bin_max.assign(S.bins, SpatSlideCache::BinMax{});
    S.bin_hits_pos.assign(S.bins, 0);

    // Fill motifs at j=0..W-1
    for (size_t j = 0; j < S.W; ++j) {
        const size_t i = i_min + j; // offset inside target/expanded
        if (i + motif_len > target.size()) {
            break; // Safety check
        }
        float fwd, rc;
        uint8_t hf, hr;
        compute_motif_at(target, i, fwd, rc, hf, hr);
        S.motif_fwd[j] = fwd;
        S.motif_rc[j] = rc;
        S.has_fwd[j] = hf;
        S.has_rc[j] = hr;
    }

    // Build per-bin aggregates
    for (size_t b = 0; b < S.bins; ++b) {
        bin_total_recompute(b);      // sets anchor/sums from the current j-range in bin b
        bin_max_maybe_recompute(b);  // sets max/idx/dir for bin b

        // COUNT: compute initial counts using combined (per-position) scores
        int cpos = 0;
        const size_t j_start = b * (size_t)S.B;
        // The last bin absorbs every position past bins*B: `bins` is capped at the
        // length of the spatial profile, so when the profile is shorter than the
        // window, bins*B < W and those positions clamp into it (see bin_of_j).
        // bin_total_recompute and bin_max_maybe_recompute already special-case this.
        const size_t j_end   = (b == S.bins - 1) ? S.W : std::min(S.W, (b+1)*(size_t)S.B);
        for (size_t j = j_start; j < j_end; ++j) {
            const size_t ridx = ring_idx_from_j(j);
            const float combined = combined_motif_score(ridx);
            if (is_hit(combined, b)) {
                ++cpos;
            }
        }
        S.bin_hits_pos[b] = cpos;
    }

    S.strand_mode = m_strand;
    S.chromid = expd.chromid;
    S.valid = true;
}

// Slide the spatial window by one position
void PWMScorer::spat_slide_once(const std::string& target, const GInterval& expd,
                                size_t i_min, size_t i_max, size_t motif_len,
                                size_t i_in_target) {
    SpatSlideCache& S = m_spat_slide;
    const size_t W = S.W;
    const int B = S.B;

    // Strand-specific sliding direction:
    // Plus strand: target is forward, sliding forward means j=0 goes out, j=W-1 comes in
    // Minus strand: target is RC'd, sliding forward means j=W-1 goes out, j=0 comes in
    const bool is_minus = (m_strand == -1);

    // 1) OUTGOING position
    const size_t j_out = is_minus ? (W - 1) : 0;
    {
        const size_t ridx_out = ring_idx_from_j(j_out);
        const size_t b_out = bin_of_j(j_out);

        // TOTAL remove
        if (S.has_fwd[ridx_out]) bin_total_remove(b_out, S.motif_fwd[ridx_out], false);
        if (S.has_rc[ridx_out])  bin_total_remove(b_out, S.motif_rc[ridx_out],  true);

        // MAX remove if outgoing was argmax (needs re-scan)
        if (S.bin_max[b_out].idx == (int)ridx_out) {
            bin_max_maybe_recompute(b_out, (int)ridx_out);
        }

        // COUNT decrement hits if this position contributed under bin b_out
        const float combined_out = combined_motif_score(ridx_out);
        if (is_hit(combined_out, b_out)) {
            S.bin_hits_pos[b_out]--;
        }
    }

    // 2) BOUNDARY MOVERS
    // Plus strand: When j→j-1 (sliding forward), boundaries at j=B, 2B, 3B, ... cross to adjacent bin
    // Minus strand: When j→j+1 (sliding forward with RC), boundaries at j=B-1, 2B-1, ... cross to adjacent bin
    // Restrict to respect clamping
    const size_t max_mover_j = std::min(W, S.bins * (size_t)B);

    // Collect boundary positions that will cross bins after head advance
    std::vector<size_t> boundary_j_vals;
    if (is_minus) {
        // For minus strand, check j=B-1, 2B-1, 3B-1, ... (they become j=B, 2B, 3B after head decrement)
        for (size_t j_old = (size_t)B - 1; j_old < max_mover_j && j_old < W; j_old += (size_t)B) {
            // Skip the outgoing position (j_out = W-1) to avoid double-processing
            if (j_old + 1 == W) {
                break;
            }
            boundary_j_vals.push_back(j_old);
        }
    } else {
        // For plus strand, check j=B, 2B, 3B, ... (they become j=B-1, 2B-1, 3B-1 after head increment)
        for (size_t j_old = (size_t)B; j_old < max_mover_j; j_old += (size_t)B) {
            boundary_j_vals.push_back(j_old);
        }
    }

    // Order matters for the per-bin MAX, which is rescanned by j-range while the
    // adds are made by bin. A mover must not be written into a bin that a later
    // mover will then rescan and clear. Minus strand moves j -> j+1, so walk it
    // in descending j; plus strand moves j -> j-1 and is already ascending.
    if (is_minus) {
        std::reverse(boundary_j_vals.begin(), boundary_j_vals.end());
    }

    for (size_t j_old : boundary_j_vals) {
        const size_t ridx = ring_idx_from_j(j_old);
        const size_t b_old = bin_of_j(j_old);
        const size_t j_new = is_minus ? ((j_old + 1) % W) : ((j_old + W - 1) % W);
        const size_t b_new = bin_of_j(j_new);

        if (b_new == b_old) continue; // no bin change

        // move TOTAL contributions: old bin -> new bin
        if (S.has_fwd[ridx]) {
            bin_total_remove(b_old, S.motif_fwd[ridx], false);
            bin_total_add(b_new,  S.motif_fwd[ridx], false);
        }
        if (S.has_rc[ridx]) {
            bin_total_remove(b_old, S.motif_rc[ridx],  true);
            bin_total_add(b_new,  S.motif_rc[ridx],  true);
        }

        // move MAX participation
        if (S.bin_max[b_old].idx == (int)ridx) {
            bin_max_maybe_recompute(b_old, (int)ridx);
        }

        // consider as candidate in new bin (motif-only)
        // For MAX_LIKELIHOOD with bidirectional, use LSE; for MAX_POS, consider each strand
        const bool use_lse = (m_mode == MAX_LIKELIHOOD && m_pssm.is_bidirect());
        if (use_lse && S.has_fwd[ridx] && S.has_rc[ridx]) {
            float combined = S.motif_fwd[ridx];
            log_sum_log(combined, S.motif_rc[ridx]);
            bin_max_consider(b_new, combined, (int)ridx, +1);
        } else {
            if (S.has_fwd[ridx]) bin_max_consider(b_new, S.motif_fwd[ridx], (int)ridx, +1);
            if (S.has_rc[ridx])  bin_max_consider(b_new, S.motif_rc[ridx],  (int)ridx, -1);
        }

        // COUNT: re-evaluate hit against new bin threshold (position-level)
        const float combined = combined_motif_score(ridx);
        const bool was_hit = is_hit(combined, b_old);
        const bool now_hit = is_hit(combined, b_new);
        if (was_hit) {
            S.bin_hits_pos[b_old]--;
        }
        if (now_hit) {
            S.bin_hits_pos[b_new]++;
        }
    }

    // 3) ADVANCE HEAD (j relabel)
    // Plus strand: j→j-1 means head advances forward (increment)
    // Minus strand: j→j+1 means head advances backward (decrement) due to RC reversal
    if (is_minus) {
        S.head = (S.head + W - 1) % W;  // decrement
    } else {
        S.head = (S.head + 1) % W;       // increment
    }

    // 4) INCOMING position
    const size_t j_in = is_minus ? 0 : (W - 1);
    {
        const size_t ridx_in = ring_idx_from_j(j_in);
        // i_in_target comes from the caller: sliding by `stride` walks `stride`
        // distinct new anchors, so it is NOT i_min + j_in (that is fixed and
        // would read the same base on every step of the walk).
        if (i_in_target + motif_len > target.size()) {
            // Safety: mark invalid if we're out of bounds
            S.valid = false;
            return;
        }

        float fwd, rc;
        uint8_t hf, hr;
        compute_motif_at(target, i_in_target, fwd, rc, hf, hr);

        S.motif_fwd[ridx_in] = fwd;
        S.has_fwd[ridx_in] = hf;
        S.motif_rc[ridx_in]  = rc;
        S.has_rc[ridx_in]  = hr;

        const size_t b_in = bin_of_j(j_in);

        // TOTAL add
        if (hf) bin_total_add(b_in, fwd, false);
        if (hr) bin_total_add(b_in, rc,  true);

        // MAX consider
        // For MAX_LIKELIHOOD with bidirectional, use LSE; for MAX_POS, consider each strand
        const bool use_lse = (m_mode == MAX_LIKELIHOOD && m_pssm.is_bidirect());
        if (use_lse && hf && hr) {
            float combined = fwd;
            log_sum_log(combined, rc);
            bin_max_consider(b_in, combined, (int)ridx_in, +1);
        } else {
            if (hf) bin_max_consider(b_in, fwd, (int)ridx_in, +1);
            if (hr) bin_max_consider(b_in, rc,  (int)ridx_in, -1);
        }

        // COUNT add (position-level)
        const float combined_in = combined_motif_score(ridx_in);
        if (is_hit(combined_in, b_in)) {
            S.bin_hits_pos[b_in]++;
        }
    }
}

// Answer functions
double PWMScorer::spat_answer_TOTAL() {
    SpatSlideCache& S = m_spat_slide;

    // Recompute dirty bins (rare)
    for (size_t b = 0; b < S.bins; ++b) {
        if (S.bin_dirty[b]) bin_total_recompute(b);
    }

    // A = max_b (a_b + L_b)
    double A = -std::numeric_limits<double>::infinity();
    for (size_t b = 0; b < S.bins; ++b) {
        const double Lb = (double)m_spat_log_factors[b];
        A = std::max(A, S.bin_anchor[b] + Lb);
    }
    if (!std::isfinite(A)) return -std::numeric_limits<float>::infinity();

    // sum_b exp(a_b + L_b - A) * (s_f + s_r)
    double Ssum = 0.0;
    for (size_t b = 0; b < S.bins; ++b) {
        const double Lb = (double)m_spat_log_factors[b];
        const double w  = std::exp( (S.bin_anchor[b] + Lb) - A );
        Ssum += w * (S.bin_sum_fwd[b] + S.bin_sum_rc[b]);
    }
    if (Ssum <= 0.0) return (float)A; // degenerate
    return (float)(A + std::log(Ssum));
}

double PWMScorer::spat_answer_MAX() {
    SpatSlideCache& S = m_spat_slide;
    float best = -std::numeric_limits<float>::infinity();
    for (size_t b = 0; b < S.bins; ++b) {
        const float cand = S.bin_max[b].val + m_spat_log_factors[b];
        if (cand > best) best = cand;
    }
    return best;
}

double PWMScorer::spat_answer_MAXPOS(const std::string& target,
                                    const GInterval& expd, size_t motif_len, size_t i_min) {
    SpatSlideCache& S = m_spat_slide;

    // Find best bin then best overall (include spatial log)
    float best_val = -std::numeric_limits<float>::infinity();
    int best_idx = -1;
    int best_dir = +1;
    for (size_t b = 0; b < S.bins; ++b) {
        const float cand = S.bin_max[b].val + m_spat_log_factors[b];
        if (cand > best_val) {
            best_val = cand;
            best_idx = S.bin_max[b].idx;
            best_dir = S.bin_max[b].dir;
        }
    }
    if (best_idx < 0) return std::numeric_limits<float>::quiet_NaN();
    // Publish the part's max score for the filter aggregation to compare parts
    // by (see get_last_max_score()). Read-only side channel: no spatial cache
    // state, control flow or answer depends on it. Removing this line makes a
    // filtered pwm.max.pos with spat_factor report the wrong part - covered by
    // "pwm.max.pos with spat_factor aggregates by score across a filter's
    // parts" in tests/testthat/test-pwm-filter-aggregation.R.
    m_last_max_score = best_val;

    // Convert ring index to relative j, then to absolute target index
    const size_t j = j_from_ring_idx((size_t)best_idx);
    const size_t target_idx = i_min + j;

    // Use existing position computation
    return compute_position_result(target_idx, target.length(), motif_len, best_dir);
}

double PWMScorer::spat_answer_COUNT() const {
    const SpatSlideCache& S = m_spat_slide;
    int total = 0;
    for (size_t b = 0; b < S.bins; ++b) {
        total += S.bin_hits_pos[b];
    }
    return (float)total;
}

// Check if we can use spatial sliding window optimization
bool PWMScorer::can_use_spatial_sliding(const GInterval& orig, const GInterval& expd,
                                        size_t i_min, size_t i_max, size_t motif_len,
                                        size_t& stride) const {
    // Must have spatial enabled
    if (!m_use_spat) return false;

    // Mode must be supported
    if (m_mode != TOTAL_LIKELIHOOD && m_mode != MAX_LIKELIHOOD &&
        m_mode != MAX_LIKELIHOOD_POS && m_mode != MOTIF_COUNT) {
        return false;
    }

    // Check for environment variable to disable
    const char* disable_env = std::getenv("MISHA_DISABLE_SPATIAL_SLIDING");
    if (disable_env && std::string(disable_env) == "1") {
        return false;
    }

    // Not on the minus strand: its target is reverse-complemented, and the cache's bins run in target order,
    // while spatial bins count from the interval's 5' start (spat_pos()). score_with_spatial() handles it.
    if (m_strand == -1) return false;

    // MAX modes now correctly use LSE for bidirectional motifs
    // (no restriction needed)

    const size_t W = i_max - i_min + 1;
    if (W == 0) return false;

    // If not valid, we can't slide (but we can seed)
    if (!m_spat_slide.valid) {
        stride = 0;
        return true; // we'll seed
    }

    // Check geometry consistency
    if (m_spat_slide.chromid != orig.chromid) return false;
    if (m_spat_slide.strand_mode != m_strand) return false;
    if (m_spat_slide.W != W) return false;

    // Calculate stride from original interval movement
    int64_t step_start = orig.start - m_spat_slide.last_interval_start;
    int64_t step_end = orig.end - m_spat_slide.last_interval_end;

    // Must be consistent forward movement
    if (step_start != step_end || step_start <= 0) return false;

    stride = static_cast<size_t>(step_start);

    // Stride must be reasonable (not larger than window)
    if (stride > W) return false;

    // Limit maximum stride to avoid excessive looping.
    // This is a heuristic: for very large strides (e.g., >100bp), the cost of
    // looping `spat_slide_once` `stride` times can exceed the cost of a full re-seed.
    // Falling back to reseeding is safer and often faster in such cases.
    if (stride > 100) return false;

    // Check i_min, i_max consistency
    if (i_min != m_spat_slide.last_i_min || i_max != m_spat_slide.last_i_max) {
        return false;
    }

    return true;
}

DnaPSSM PWMScorer::create_pssm_from_matrix(SEXP matrix)
{
    DnaPSSM pssm;
    int row_num = Rf_nrows(matrix);
    pssm.resize(row_num);

    // Extract column names from matrix
    SEXP dimnames = Rf_getAttrib(matrix, R_DimNamesSymbol);
    if (Rf_isNull(dimnames) || VECTOR_ELT(dimnames, 1) == R_NilValue) {
        rdb::verror("PWM matrix must have column names 'A', 'C', 'G', and 'T'");
    }

    SEXP colnames = VECTOR_ELT(dimnames, 1);
    if (!Rf_isString(colnames) || Rf_length(colnames) != 4) {
        rdb::verror("PWM matrix must have exactly 4 columns labeled 'A', 'C', 'G', and 'T'");
    }

    // Map column names to indices
    int a_idx = -1, c_idx = -1, g_idx = -1, t_idx = -1;
    for (int i = 0; i < 4; i++) {
        const char *name = CHAR(STRING_ELT(colnames, i));
        if (strcmp(name, "A") == 0) a_idx = i;
        else if (strcmp(name, "C") == 0) c_idx = i;
        else if (strcmp(name, "G") == 0) g_idx = i;
        else if (strcmp(name, "T") == 0) t_idx = i;
    }

    // Verify we found all required indices
    if (a_idx == -1 || c_idx == -1 || g_idx == -1 || t_idx == -1) {
        rdb::verror("PWM matrix must have columns labeled 'A', 'C', 'G', and 'T'");
    }

    double *matrix_ptr = REAL(matrix);

    // Extract probabilities for each position
    for (int i = 0; i < row_num; i++) {
        float pa = matrix_ptr[i + a_idx * row_num];  // Get A probability for position i
        float pc = matrix_ptr[i + c_idx * row_num];  // Get C probability for position i
        float pg = matrix_ptr[i + g_idx * row_num];  // Get G probability for position i
        float pt = matrix_ptr[i + t_idx * row_num];  // Get T probability for position i
        
        pssm[i] = DnaProbVec(pa, pc, pg, pt);
    }

    return pssm;
}
