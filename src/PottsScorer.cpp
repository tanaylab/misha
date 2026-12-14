#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

#include "PottsScorer.h"
#include "util.h" // log_sum_log

PottsScorer::PottsScorer(const PottsModel &model, const std::string &genome_root,
                         bool extend, ScoringMode mode, bool bidirect, char strand,
                         double score_thresh, int max_edits)
    : GenomeSeqScorer(genome_root, extend, strand), m_model(model), m_rc(model.rc()),
      m_mode(mode), m_bidirect(bidirect), m_score_thresh(score_thresh), m_max_edits(max_edits)
{
}

PottsScorer::PottsScorer(const PottsModel &model, GenomeSeqFetch *shared_seqfetch,
                         bool extend, ScoringMode mode, bool bidirect, char strand,
                         double score_thresh, int max_edits)
    : GenomeSeqScorer(shared_seqfetch, extend, strand), m_model(model), m_rc(model.rc()),
      m_mode(mode), m_bidirect(bidirect), m_score_thresh(score_thresh), m_max_edits(max_edits)
{
}

void PottsScorer::invalidate_cache()
{
    // Called from both TrackExpressionVars::start_chrom() overloads. The
    // chromid guard in score_with_sliding_window() would catch a chromosome
    // change on its own; this also drops the deques, so a scan does not carry
    // one chromosome's window's worth of memory into the next.
    m_slide.valid = false;
    m_slide.populated = false;
    m_slide.stride = 0;
    m_slide.rlse.clear();
    m_slide.rmax.clear();
    m_slide.hits.clear();
    m_slide.hit_count = 0;

    // The seed scratch is one entry per anchor in the last seeded window, which
    // is one iterator interval's worth - a whole chromosome, if that is what the
    // iterator was. Released here rather than kept the way m_codes is, so a
    // scan that opens with one huge interval does not hold that buffer for the
    // life of the scorer. It costs one allocation per chromosome.
    std::vector<float>().swap(m_win_val);
    std::vector<int8_t>().swap(m_win_dir);
    std::vector<uint8_t>().swap(m_win_hit);
}

double PottsScorer::anchor_value(size_t i, bool union_max, int &dir) const
{
    const int8_t *c = m_c + i;
    const int8_t *bc = m_bc + i;
    // When m_strand == -1 the fetched target is already reverse-complemented,
    // so the ORIGINAL forward strand is what the twin reads off it, and vice
    // versa. Same inversion as PWMScorer's score_{forward,reverse}_original().
    const bool check_fwd = m_bidirect || m_strand != -1;
    const bool check_rev = m_bidirect || m_strand == -1;

    double f = -std::numeric_limits<double>::infinity();
    double r = -std::numeric_limits<double>::infinity();
    if (check_fwd)
        f = (m_strand == -1) ? m_rc.score_codes(c, bc) : m_model.score_codes(c, bc);
    if (check_rev)
        r = (m_strand == -1) ? m_model.score_codes(c, bc) : m_rc.score_codes(c, bc);

    dir = 1;
    if (check_fwd && check_rev) {
        if (union_max) {
            if (r > f) {
                dir = -1;
                return r;
            }
            return f;
        }
        double u = f;
        log_sum_log(u, r);
        return u;
    }
    if (check_fwd)
        return f;
    dir = -1;
    return r;
}

void PottsScorer::anchor_values4(size_t i, bool union_max, double u[4], int dir[4]) const
{
    // anchor_value() for the anchors i .. i + 3, every window scorable.
    const int8_t *c = m_c + i;
    const int8_t *bc = m_bc + i;
    const bool check_fwd = m_bidirect || m_strand != -1;
    const bool check_rev = m_bidirect || m_strand == -1;

    double f[4], r[4];
    if (check_fwd)
        (m_strand == -1 ? m_rc : m_model).score_codes4(c, bc, f);
    if (check_rev)
        (m_strand == -1 ? m_model : m_rc).score_codes4(c, bc, r);

    for (int k = 0; k < 4; ++k) {
        dir[k] = 1;
        if (check_fwd && check_rev) {
            if (union_max) {
                if (r[k] > f[k]) {
                    dir[k] = -1;
                    u[k] = r[k];
                } else {
                    u[k] = f[k];
                }
            } else {
                double x = f[k];
                log_sum_log(x, r[k]);
                u[k] = x;
            }
        } else if (check_fwd) {
            u[k] = f[k];
        } else {
            dir[k] = -1;
            u[k] = r[k];
        }
    }
}

double PottsScorer::compute_position_result(size_t index, size_t target_length,
                                           size_t motif_length, int direction) const
{
    if (target_length < motif_length)
        return std::numeric_limits<float>::quiet_NaN();

    // double, not float: a position is an exact integer only up to 2^24 in
    // binary32, so on an interval longer than ~16.7 Mb a reported position was
    // rounded to an even neighbour - 16777216 where 16777218 was right. Scores
    // are still accumulated in float, so widening the return type alone leaves
    // every score bit-identical.
    double pos_result = double(index) + 1.0; // 1-based

    if (m_strand == -1) {
        // The target is reverse-complemented: a window at target index `index`
        // covers forward-strand 0-based [target_length - index - motif_length, ...),
        // so the 1-based forward offset is that plus one. Signed arithmetic
        // because an unsigned underflow here would read as a huge position.
        pos_result = double(std::ptrdiff_t(target_length) - std::ptrdiff_t(index) -
                           std::ptrdiff_t(motif_length)) + 1.0;
    }

    if (m_bidirect)
        pos_result = pos_result * direction;

    return pos_result;
}

// Task 6's anchor loop, unchanged but for MAX_LIKELIHOOD_POS's tie-break, which
// is described where it happens below.
double PottsScorer::score_direct(size_t i_min, size_t i_max, size_t motif_len, size_t tlen,
                                bool fill_window)
{
    // The block codes of every window scored below.
    block_codes_for(i_min, i_max + motif_len);
    const bool union_max = (m_mode == MAX_LIKELIHOOD_POS);
    double acc = -std::numeric_limits<double>::infinity();
    bool have_acc = false;
    double best = -std::numeric_limits<double>::infinity();
    int count = 0;
    bool any = false;

    // MAX_LIKELIHOOD_POS's argmax is tracked separately from `best`, and
    // deliberately not the same way.
    //
    // `best` is a double, and its tie-break is "first anchor scanned wins",
    // which is the lowest TARGET index - the lowest genomic start going forward
    // and the HIGHEST in the reverse orientation, where the fetched target is
    // reverse-complemented. RunningMaxDeque cannot reproduce either: it stores
    // float, and its front is the earliest-pushed among equals, which is the
    // lowest genomic start in both orientations.
    //
    // Two rules for one question is how a cache returns a plausible wrong
    // answer, so this loop uses the deque's: maximise the FLOAT value, break a
    // tie on the lowest window slot. Slot 0 is the lowest genomic start, so
    // that is the deque's rule exactly, and the seeded, the slid and the
    // un-populated paths then all name the same anchor. Measured before this
    // was made single-valued: an all-tied model scanned with iterator = 10 and
    // no iterator shift, on the reverse orientation, reported position 10 from
    // the contiguous scan and 1 from the same intervals fetched one at a
    // time - 19 of 20 bins.
    //
    // It costs one float and one size_t comparison per anchor, against ~110
    // table lookups. The alternative - populating the window whatever the
    // stride, so the deque always has the answer - reintroduces the ~17%
    // overhead the un-populated path exists to avoid.
    float pos_best = -std::numeric_limits<float>::infinity();
    size_t pos_slot = 0;
    size_t pos_i = 0;
    int pos_dir = 1;

    if (fill_window) {
        const size_t W = i_max - i_min + 1;
        // An unscorable anchor keeps the identity these slots are filled with:
        // -INFINITY for a log-sum-exp and for a maximum, 0 for a hit count.
        // The running structures are fixed-size windows, so such an anchor
        // cannot simply be omitted without breaking the stride arithmetic.
        if (m_mode == MOTIF_COUNT) {
            m_win_hit.assign(W, 0);
        } else {
            m_win_val.assign(W, -std::numeric_limits<float>::infinity());
            if (m_mode == MAX_LIKELIHOOD_POS)
                m_win_dir.assign(W, 1);
        }
    }

    // Everything one scorable anchor contributes, in anchor order.
    auto consume = [&](size_t i, double u, int dir) {
        const size_t s = (m_strand == -1) ? (i_max - i) : (i - i_min);
        if (u > best)
            best = u;
        if (m_mode == MAX_LIKELIHOOD_POS) {
            const float v = (float)u;
            if (!any || v > pos_best || (v == pos_best && s < pos_slot)) {
                pos_best = v;
                pos_slot = s;
                pos_i = i;
                pos_dir = dir;
            }
        }
        any = true;
        if (m_mode == TOTAL_LIKELIHOOD) {
            // Seeded from the first scorable anchor rather than from -inf:
            // util.h's double log_sum_log() (util.h:57) has no isinf()
            // guard, unlike the float overload at util.h:16, so
            // log_sum_log(-inf, -inf) computes exp(NaN) = NaN. Every u here
            // is finite by construction, but seeding this way means the
            // accumulator can never touch that path. Same guard as
            // C_gseq_potts.
            if (!have_acc) {
                acc = u;
                have_acc = true;
            } else {
                log_sum_log(acc, u);
            }
        } else if (m_mode == MOTIF_COUNT && u >= m_score_thresh) {
            ++count;
        }
        if (fill_window) {
            if (m_mode == MOTIF_COUNT) {
                m_win_hit[s] = (u >= m_score_thresh) ? 1 : 0;
            } else {
                m_win_val[s] = (float)u;
                if (m_mode == MAX_LIKELIHOOD_POS)
                    m_win_dir[s] = (int8_t)dir;
            }
        }
    };

    for (size_t i = i_min; i <= i_max; ++i) {
        // A Potts has no prior, so an ambiguous base leaves the anchor
        // unscorable rather than charged some fallback energy. The prefix
        // sum makes that an O(1) test.
        if (m_nb[i + motif_len] - m_nb[i] != 0)
            continue;
        // Four anchors at once where all four windows are scorable (one prefix
        // count covers them): anchor_values4() gives the values four
        // anchor_value() calls would, and consume() takes them in order.
        if (i + 3 <= i_max && m_nb[i + 3 + motif_len] - m_nb[i] == 0) {
            double u4[4];
            int d4[4];
            anchor_values4(i, union_max, u4, d4);
            for (int k = 0; k < 4; ++k)
                consume(i + k, u4[k], d4[k]);
            i += 3;
            continue;
        }
        int dir = 1;
        const double u = anchor_value(i, union_max, dir); // sets dir: not in consume()'s arguments
        consume(i, u, dir);
    }

    // Not for MOTIF_COUNT: PottsScorer.h promises it is left at -inf there,
    // and slid_answer() honours that. Setting it here made the value
    // path-dependent - direct path a real maximum, slid path -inf - for the
    // cross-part aggregation hook score_potts_var() reads it through.
    if (any && m_mode != MOTIF_COUNT)
        m_last_max_score = best;

    switch (m_mode) {
    case MOTIF_COUNT:
        return (float)count;
    case TOTAL_LIKELIHOOD:
        return any ? (float)acc : std::numeric_limits<float>::quiet_NaN();
    case MAX_LIKELIHOOD:
        return any ? (float)best : std::numeric_limits<float>::quiet_NaN();
    case MAX_LIKELIHOOD_POS:
        return any ? compute_position_result(pos_i, tlen, motif_len, pos_dir)
                   : std::numeric_limits<float>::quiet_NaN();
    }
    return std::numeric_limits<float>::quiet_NaN();
}

double PottsScorer::score_one_edit(size_t i_min, size_t i_max, size_t motif_len)
{
    // Same strand handling as anchor_value(): with strand -1 the target is
    // already reverse-complemented, so the twin reads the original forward
    // strand. Under bidirect one base changes both strands, so both are
    // recomputed for the same substitution before they are combined.
    const bool check_fwd = m_bidirect || m_strand != -1;
    const bool check_rev = m_bidirect || m_strand == -1;
    const PottsModel &mf = (m_strand == -1) ? m_rc : m_model;
    const PottsModel &mr = (m_strand == -1) ? m_model : m_rc;
    auto combine = [&](double f, double r) {
        if (check_fwd && check_rev) {
            double u = f;
            log_sum_log(u, r);
            return u;
        }
        return check_fwd ? f : r;
    };

    block_codes_for(i_min, i_max + motif_len);
    const int W = (int)motif_len;
    double best = -std::numeric_limits<double>::infinity();
    bool any = false;

    if (!(check_fwd && check_rev)) {
        // One strand: the best substitution is the anchor's score plus its
        // largest delta, and PottsModel::best_delta() returns exactly the
        // largest delta_codes() the loop below would find, so this is the same
        // number, without a combine() and a branch per pair per substitution.
        const PottsModel &mm = check_fwd ? mf : mr;
        for (size_t i = i_min; i <= i_max; ++i) {
            if (m_nb[i + motif_len] - m_nb[i] != 0)
                continue;
            const int8_t *c = m_c + i;
            double a = mm.score_codes(c, m_bc + i);
            const double u = a + mm.best_delta(c);
            if (u > a)
                a = u;
            if (a > best)
                best = a;
            any = true;
        }
        if (any)
            m_last_max_score = best;
        return any ? (float)best : std::numeric_limits<float>::quiet_NaN();
    }

    for (size_t i = i_min; i <= i_max; ++i) {
        if (m_nb[i + motif_len] - m_nb[i] != 0)
            continue;
        const int8_t *c = m_c + i;
        const int8_t *bc = m_bc + i;
        const double f = check_fwd ? mf.score_codes(c, bc) : 0.0;
        const double r = check_rev ? mr.score_codes(c, bc) : 0.0;
        double a = combine(f, r);
        for (int j = 0; j < W; ++j)
            for (int b = 0; b < 4; ++b) {
                if (b == c[j])
                    continue;
                const double u = combine(check_fwd ? f + mf.delta_codes(c, j, b) : 0.0,
                                         check_rev ? r + mr.delta_codes(c, j, b) : 0.0);
                if (u > a)
                    a = u;
            }
        if (a > best)
            best = a;
        any = true;
    }
    if (any)
        m_last_max_score = best;
    return any ? (float)best : std::numeric_limits<float>::quiet_NaN();
}

double PottsScorer::slid_answer(const GInterval &expanded_interval, size_t motif_len,
                               size_t tlen)
{
    // BOTH aggregators report -inf, not NaN, for a window whose every anchor
    // was pushed as -INFINITY: RunningLogSumExp::value() short-circuits on a
    // non-finite max, and RunningMaxDeque::value() returns -inf on an empty
    // deque. An interval with no scorable anchor is NaN - 0 for potts.count -
    // which is what the direct path returns, so the mapping has to happen
    // here. An -Inf leaking out instead would survive arithmetic rather than
    // poison it, which is the harder failure to notice. "-inf can only mean
    // nothing scorable" is true by construction, not by assumption:
    // .coerce_potts_model() rejects a model whose worst-case window magnitude
    // does not fit in a float, so no anchor value can reach an infinity of its
    // own.
    switch (m_mode) {
    case MOTIF_COUNT:
        // No running maximum in this mode, so m_last_max_score is left alone.
        return (float)m_slide.hit_count;
    case TOTAL_LIKELIHOOD: {
        const double v = m_slide.rlse.value();
        if (!m_slide.rlse.maxdq.empty())
            m_last_max_score = m_slide.rlse.maxdq.front();
        return std::isfinite(v) ? (float)v : std::numeric_limits<float>::quiet_NaN();
    }
    case MAX_LIKELIHOOD: {
        const double v = m_slide.rmax.value();
        m_last_max_score = v;
        return std::isfinite(v) ? (float)v : std::numeric_limits<float>::quiet_NaN();
    }
    case MAX_LIKELIHOOD_POS: {
        const double v = m_slide.rmax.value();
        m_last_max_score = v;
        if (!std::isfinite(v))
            return std::numeric_limits<float>::quiet_NaN();
        // The deque holds absolute genomic starts, and the reported position is
        // an index into the CURRENT fetched target, so it has to be mapped back
        // through this call's expanded.start - the whole reason
        // RunningMaxDeque stores coordinates rather than indices.
        const int64_t off =
            m_slide.rmax.argmax_genomic_position() - int64_t(expanded_interval.start);
        const size_t i = (m_strand == -1)
                             ? (tlen - motif_len - (size_t)off)
                             : (size_t)off;
        return compute_position_result(i, tlen, motif_len,
                                       m_slide.rmax.argmax_direction());
    }
    }
    return std::numeric_limits<float>::quiet_NaN();
}

double PottsScorer::seed_sliding_window(const GInterval &original_interval,
                                       const GInterval &expanded_interval,
                                       size_t i_min, size_t i_max, size_t motif_len,
                                       size_t tlen, bool populate)
{
    const size_t W = i_max - i_min + 1;
    // double, not float: score_direct() returns the reported value, which for
    // MAX_LIKELIHOOD_POS is a position. Catching it in a float re-narrows what
    // compute_position_result() widened, and an odd position past 2^24 rounds
    // to its even neighbour on the way out.
    const double direct = score_direct(i_min, i_max, motif_len, tlen, populate);

    m_slide.valid = true;
    m_slide.populated = populate;
    m_slide.chromid = original_interval.chromid;
    m_slide.strand_mode = m_strand;
    m_slide.last_interval_start = original_interval.start;
    m_slide.last_interval_end = original_interval.end;
    m_slide.last_expanded_start = expanded_interval.start;
    m_slide.last_tlen = tlen;
    m_slide.last_i_min = i_min;
    m_slide.last_i_max = i_max;
    m_slide.window_size = W;
    m_slide.stride = 0;
    // Slot s of the window sits at win_lo_key + s, in either orientation.
    m_slide.win_lo_key =
        anchor_key(expanded_interval.start, slot_index(0, i_min, i_max), motif_len, tlen);

    if (!populate)
        return direct;

    switch (m_mode) {
    case TOTAL_LIKELIHOOD:
        m_slide.rlse.init(m_win_val); // exactly W long, in window-slot order
        return direct;

    case MAX_LIKELIHOOD:
    case MAX_LIKELIHOOD_POS:
        m_slide.rmax.clear();
        for (size_t s = 0; s < W; ++s) {
            const int dir = (m_mode == MAX_LIKELIHOOD_POS) ? int(m_win_dir[s]) : 1;
            m_slide.rmax.push(m_win_val[s], dir, m_slide.win_lo_key + int64_t(s));
        }
        // MAX_LIKELIHOOD's cached answer is the maximum of the same floats the
        // direct reduction maximised as doubles, and float() is monotone, so
        // the two are the same number and the direct one is returned.
        //
        // Both modes return score_direct()'s answer, and for both it is the
        // same number the deque would give.
        //
        // MAX_LIKELIHOOD: the cached value is the maximum of the same floats
        // the direct reduction maximised as doubles, and float() is monotone,
        // so max-of-floats == float(max-of-doubles).
        //
        // MAX_LIKELIHOOD_POS: score_direct() breaks its tie on the lowest
        // window slot precisely so this holds - see the comment on `pos_best`
        // there. Relative to Task 6 that means a tie names a different, equally
        // maximal anchor: measured over 72,000 scanned positions in repeat-rich
        // sequence at W = 4, 6, 8, 4,087 positions name a different anchor and
        // 0 report a different SCORE. Task 6's own tests already treat the
        // argmax index as undefined under a tie, and "lowest genomic start
        // wins" is one rule in both orientations where "lowest target index
        // wins" silently flips direction with the fetch - the artefact
        // .potts_params() works around by clamping strand to 1 under bidirect.
        return direct;

    case MOTIF_COUNT:
        m_slide.hits.assign(m_win_hit.begin(), m_win_hit.end());
        m_slide.hit_count = 0;
        for (size_t s = 0; s < W; ++s)
            m_slide.hit_count += m_win_hit[s];
        return direct;
    }
    return std::numeric_limits<float>::quiet_NaN();
}

double PottsScorer::try_slide_window(const GInterval &original_interval,
                                    const GInterval &expanded_interval,
                                    size_t i_min, size_t i_max, size_t motif_len,
                                    size_t tlen, size_t stride, bool &slid)
{
    slid = false;
    const size_t W = m_slide.window_size;

    // Every incoming target index lies in [i_min, i_max], so one bound check
    // covers them all - and it happens before anything is mutated, so a give-up
    // cannot leave the aggregators half-advanced.
    if (i_max + motif_len > tlen || stride >= W)
        return std::numeric_limits<float>::quiet_NaN();

    // The `stride` anchors leaving are the ones with the lowest genomic starts,
    // the `stride` arriving are the highest: slots [W - stride, W) of the NEW
    // window, whose genomic starts are win_lo_key + W ... win_lo_key + W +
    // stride - 1. In the forward orientation those are the target indices just
    // below i_max; in the reverse, where the target is reverse-complemented,
    // the ones just above i_min.
    const bool union_max = (m_mode == MAX_LIKELIHOOD_POS);

    // The block codes of the `stride` arriving anchors' windows only.
    const size_t first = slot_index(W - stride, i_min, i_max);
    const size_t last = slot_index(W - 1, i_min, i_max);
    const size_t lo = std::min(first, last);
    block_codes_for(lo, std::max(first, last) + motif_len);

    switch (m_mode) {
    case TOTAL_LIKELIHOOD: {
        // Decided BEFORE the first pop, so the guarantee stated above holds:
        // a give-up leaves the aggregators exactly as it found them. Only
        // m_nbad is read here, no anchor is scored, so the give-up path also
        // stops paying for `stride` scores it was about to throw away.
        // Correctness does not currently depend on this - can_slide forces
        // stride < W, so seed_sliding_window() always re-inits the
        // accumulator on the next call - but the invariant is what the
        // comment claims, and the next relaxation of `populate` would need it.
        if (!std::isfinite(m_slide.rlse.M)) {
            for (size_t k = 0; k < stride; ++k) {
                const size_t i = slot_index(W - stride + k, i_min, i_max);
                if (m_nb[i + motif_len] - m_nb[i] == 0)
                    return std::numeric_limits<float>::quiet_NaN(); // slid stays false
            }
        }

        for (size_t k = 0; k < stride; ++k)
            m_slide.rlse.pop_front();

        // RunningLogSumExp::push(-INFINITY) while its running maximum is
        // already -inf used to evaluate exp(-inf + inf) = NaN into sum_scaled,
        // where value()'s short-circuit on a non-finite maximum hid it until
        // the first FINITE push - after which the window reported NaN for the
        // rest of its life although it had scorable anchors. This is the call
        // site that reaches it with ordinary genomic N; pwm's per-anchor value
        // is -inf only for a zero-prior PSSM.
        //
        // It is now fixed at the source, in RunningLogSumExp.h's
        // scaled_contrib(), which pwm shares. The re-seed below is belt and
        // braces rather than the fix: a batch that brings the window from
        // entirely unscorable to holding a scorable anchor gives up and
        // rebuilds the accumulator from scratch, which is the right answer
        // either way and costs one comparison per slid batch. A window that
        // STAYS entirely unscorable is left alone - value() short-circuits on
        // the non-finite maximum and never reads sum_scaled - so a scan of an
        // assembly gap still slides.
        for (size_t k = 0; k < stride; ++k) {
            const size_t i = slot_index(W - stride + k, i_min, i_max);
            int dir = 1;
            const bool bad = (m_nb[i + motif_len] - m_nb[i] != 0);
            m_slide.rlse.push(bad ? -std::numeric_limits<float>::infinity()
                                  : (float)anchor_value(i, union_max, dir));
        }
        break;
    }

    case MAX_LIKELIHOOD:
    case MAX_LIKELIHOOD_POS:
        m_slide.rmax.pop_front(m_slide.win_lo_key + int64_t(stride));
        for (size_t k = 0; k < stride; ++k) {
            const size_t i = slot_index(W - stride + k, i_min, i_max);
            int dir = 1;
            const bool bad = (m_nb[i + motif_len] - m_nb[i] != 0);
            const float v = bad ? -std::numeric_limits<float>::infinity()
                                : (float)anchor_value(i, union_max, dir);
            m_slide.rmax.push(v, dir, m_slide.win_lo_key + int64_t(W) + int64_t(k));
        }
        break;

    case MOTIF_COUNT:
        for (size_t k = 0; k < stride && !m_slide.hits.empty(); ++k) {
            m_slide.hit_count -= m_slide.hits.front();
            m_slide.hits.pop_front();
        }
        for (size_t k = 0; k < stride; ++k) {
            const size_t i = slot_index(W - stride + k, i_min, i_max);
            int dir = 1;
            const bool bad = (m_nb[i + motif_len] - m_nb[i] != 0);
            // The threshold comparison stays in double, as it is in
            // score_direct(), so a cached count and a re-seeded one cannot
            // differ over an anchor sitting on the threshold.
            const uint8_t hit =
                (!bad && anchor_value(i, union_max, dir) >= m_score_thresh) ? 1
                                                                                     : 0;
            m_slide.hits.push_back(hit);
            m_slide.hit_count += hit;
        }
        break;
    }

    m_slide.win_lo_key += int64_t(stride);
    m_slide.last_interval_start = original_interval.start;
    m_slide.last_interval_end = original_interval.end;
    m_slide.last_expanded_start = expanded_interval.start;
    m_slide.stride = stride;
    slid = true;
    return slid_answer(expanded_interval, motif_len, tlen);
}

double PottsScorer::score_with_sliding_window(const GInterval &original_interval,
                                             const GInterval &expanded_interval,
                                             size_t i_min, size_t i_max, size_t motif_len,
                                             size_t tlen)
{
    size_t stride = 0;
    if (m_slide.valid) {
        const int64_t step_start = original_interval.start - m_slide.last_interval_start;
        const int64_t step_end = original_interval.end - m_slide.last_interval_end;
        if (step_start > 0 && step_start == step_end)
            stride = (size_t)step_start;
    }

    const bool can_slide =
        m_slide.valid && m_slide.populated &&
        m_slide.chromid == original_interval.chromid &&
        m_slide.strand_mode == m_strand && stride > 0 &&
        // STRICTLY less, where PWMScorer allows stride == window_size. At
        // stride == window_size consecutive windows share no anchor, so a
        // "slide" evaluates the whole window again and pays the aggregator
        // churn on top. That is not a corner case: it is every scan with no
        // gvtrack.iterator shift, where the iterator intervals tile the genome
        // instead of overlapping. So the rule this guard now encodes is simply
        // "slide only where the windows overlap".
        stride < m_slide.window_size &&
        (m_slide.stride == 0 || stride == m_slide.stride) &&
        i_min == m_slide.last_i_min && i_max == m_slide.last_i_max &&
        // Neither of these is in PWMScorer's guard, and the genomic-key
        // arithmetic rests on both: the target has to be the same length, since
        // the reverse orientation keys an anchor on its distance from the
        // target's END, and it has to have moved by exactly `stride`, since
        // that is the amount every cached key is taken to have shifted by.
        // Both hold for a uniform iterator and neither is free to assume near a
        // chromosome edge.
        tlen == m_slide.last_tlen &&
        int64_t(expanded_interval.start) - m_slide.last_expanded_start == int64_t(stride);

    if (can_slide) {
        bool slid = false;
        const double result = try_slide_window(original_interval, expanded_interval, i_min,
                                              i_max, motif_len, tlen, stride, slid);
        if (slid)
            return result;
    }

    // Populate the aggregators only where a later slide could reuse an anchor.
    // A stride at or beyond the window size shares nothing with its
    // predecessor, so keeping the window would be pure overhead - measured at
    // ~17% on a no-shift iterator = 500 scan of hg38 chr1 before this test was
    // added. stride == 0 means "no usable history yet" (the first call of a
    // scan, or a non-monotone step), where there is nothing to predict from and
    // the window has to be built to have a chance of paying.
    // The size bound is PWMScorer::MAX_CACHED_WINDOW_ANCHORS's twin, and it is
    // the `stride == 0` arm that needs it: the first call of a scan has no
    // history to predict from, so without it a whole-chromosome iterator
    // populates a window of one anchor per base before discovering that
    // nothing will ever slide onto it. Measured at +276 MB for a 40 Mb
    // interval. Past this size no iterator that also fits in memory can start
    // its next interval inside the window, so the cache cannot pay.
    // Same rule as PWMScorer::score_with_sliding_window(); see the note there.
    // The size bound gates only the no-history arm, and even there an iterator
    // interval narrower than its window means a shift is in play and the next
    // window will overlap this one.
    const size_t W = i_max - i_min + 1;
    const bool populate = (stride == 0) ? (W <= MAX_CACHED_WINDOW_ANCHORS)
                                        : (stride < W);
    return seed_sliding_window(original_interval, expanded_interval, i_min, i_max,
                               motif_len, tlen, populate);
}

void PottsScorer::release_chunk()
{
    SeqChunk &ch = m_chunk;
    ch.chromid = -1;
    ch.run = 0;
    ch.next_len = CHUNK_MIN_LEN;
    std::vector<int8_t>().swap(ch.codes);
    std::vector<int32_t>().swap(ch.nbad);
    std::vector<int8_t>().swap(ch.block_codes);
}

void PottsScorer::block_codes_for(size_t lo, size_t hi)
{
    if (m_bc_ready)
        return;
    potts_block_codes(m_codes, m_block_codes, lo, hi);
    m_bc = m_block_codes.data(); // potts_block_codes() may have reallocated it
}

bool PottsScorer::target_from_chunk(const GInterval &expanded, const GenomeChromKey &chromkey)
{
    // The chunk holds the genome as it is; a read under a substitution must
    // see the substituted base, so it fetches. The chunk stays valid for the
    // calls after the substitution is cleared, since it was built without one.
    // The same for a read of an iterator row that has edits, or of a piece that
    // an edit changes the length of: it must see its own bases.
    if (m_seqfetch_ptr->has_substitution() || m_seqfetch_ptr->exact_reads())
        return false;

    SeqChunk &ch = m_chunk;
    const int64_t s = expanded.start;
    const int64_t e = expanded.end;
    const int64_t len = e - s;

    // A target that overlaps the previous one, further along: the bins of a
    // per-base scan, or windows that share bases.
    const bool overlaps = ch.last_chromid == expanded.chromid && s > ch.last_start && s < ch.last_end;
    ch.run = overlaps ? ch.run + 1 : 0;
    ch.last_chromid = expanded.chromid;
    ch.last_start = s;
    ch.last_end = e;
    if (len < (int64_t)m_model.width() || len > CHUNK_MAX_TARGET)
        return false;

    if (!(ch.chromid == expanded.chromid && s >= ch.start && e <= ch.end)) {
        // Not in the chunk. Build one only for a scan that has been reading
        // overlapping targets for a while: a short interval's few bins, or
        // targets with gaps between them, fetch their bases rather than encode
        // a chunk no call would read.
        if (ch.run < CHUNK_MIN_RUN) {
            ch.next_len = CHUNK_MIN_LEN;
            return false;
        }
        const int64_t chrom_size = (int64_t)chromkey.get_chrom_size(expanded.chromid);
        if (s < 0 || e > chrom_size)
            return false;
        if (ch.next_len < CHUNK_MIN_LEN)
            ch.next_len = CHUNK_MIN_LEN;
        const int64_t cend = std::min(chrom_size, s + std::max<int64_t>(len, (int64_t)ch.next_len));
        ch.next_len = std::min(ch.next_len * 2, CHUNK_MAX_LEN);

        std::vector<char> seq;
        try {
            m_seqfetch_ptr->read_interval(GInterval(expanded.chromid, s, cend, 0), chromkey, seq);
        } catch (TGLException &) {
            ch.chromid = -1;
            return false; // the fetch path reads it, and fails or not, as it always did
        }
        if ((int64_t)seq.size() < len) {
            // A per-chromosome sequence file shorter than the chromosome: the
            // fetch path returns what there is, and so must this call.
            ch.chromid = -1;
            return false;
        }

        const size_t n = seq.size();
        ch.codes.resize(n);
        if (m_strand == -1) {
            // The reverse complement of [s, s + n): position u reads the
            // complement of base n - 1 - u. basepair2complementary() swaps
            // ACGT and acgt and leaves every other byte as it is, so the code
            // of a complemented base is 3 - its code, and -1 stays -1.
            for (size_t u = 0; u < n; ++u) {
                const int8_t c = DnaLookupTables::BASE_ENCODE[(unsigned char)seq[n - 1 - u]];
                ch.codes[u] = c < 0 ? c : (int8_t)(3 - c);
            }
        } else {
            for (size_t u = 0; u < n; ++u)
                ch.codes[u] = DnaLookupTables::BASE_ENCODE[(unsigned char)seq[u]];
        }
        ch.nbad.resize(n + 1);
        ch.nbad[0] = 0;
        for (size_t u = 0; u < n; ++u)
            ch.nbad[u + 1] = ch.nbad[u] + (ch.codes[u] < 0 ? 1 : 0);
        // Every block code at once. Within a window they equal the fetched
        // target's; at a window's last base the fetched target has no next
        // base and counts 0 where the chunk has the genome's, but only the
        // trailing one-base block of an odd W reads that second base, and its
        // tables ignore it (PottsModel::build_blocked_tables()).
        potts_block_codes(ch.codes, ch.block_codes, 0, n);
        ch.chromid = expanded.chromid;
        ch.start = s;
        ch.end = s + (int64_t)n;
    }

    // Index 0 of the target is genomic s forward, and genomic e - 1
    // (complemented) on the reverse orientation.
    const size_t off = (m_strand == -1) ? (size_t)(ch.end - e) : (size_t)(s - ch.start);
    m_c = ch.codes.data() + off;
    m_nb = ch.nbad.data() + off;
    m_bc = ch.block_codes.data() + off;
    m_bc_ready = true;
    return true;
}

double PottsScorer::score_interval(const GInterval &interval, const GenomeChromKey &chromkey)
{
    m_last_max_score = -std::numeric_limits<double>::infinity();

    const int64_t motif_length = m_model.width();
    GInterval expanded = calculate_expanded_interval(interval, chromkey, motif_length);
    expanded.strand = m_strand;

    if (!m_extend && (expanded.end - expanded.start) < motif_length) {
        // Every early return drops the cache. The guard below cannot tell a
        // skipped interval from a contiguous step - expanded.start tracks
        // interval.start exactly, because extension is END-only - so a call
        // that answers without touching the window must not leave one behind
        // for its successor to slide off.
        invalidate_cache();
        return std::numeric_limits<float>::quiet_NaN();
    }

    try {
        const size_t motif_len = (size_t)motif_length;
        size_t tlen;
        if (target_from_chunk(expanded, chromkey)) {
            // Only taken for a target of at least motif_len bases within the
            // chromosome, which a fetch would return whole.
            tlen = (size_t)(expanded.end - expanded.start);
        } else {
            // Read into a buffer kept across calls and encoded where it lies:
            // no allocation and no copy per call. A large read is not kept.
            m_seqfetch_ptr->read_interval(expanded, chromkey, m_seq);
            tlen = m_seq.size();
            potts_encode(m_seq.data(), tlen, m_codes, m_nbad);
            if (m_seq.capacity() > SEQ_BUFFER_KEEP)
                std::vector<char>().swap(m_seq);
            m_c = m_codes.data();
            m_nb = m_nbad.data();
            m_bc_ready = false;
        }

        if (tlen < motif_len) {
            // No anchor of the model fits in what came back, so there is
            // nothing to count - which is not the same answer as a count of
            // zero. MOTIF_COUNT reports 0 for an interval whose anchors are
            // all unscorable (an assembly gap): it counted, and found none.
            // Here it could not count at all, and NaN says so, the same as the
            // other three modes and the same as the extend = FALSE guard
            // above.
            //
            // Reached with the DEFAULT extend = TRUE, not only through that
            // guard: the end padding is clipped at the contig boundary, so
            // every iterator interval within W - 1 bp of a chromosome end
            // arrives here.
            invalidate_cache();
            return std::numeric_limits<float>::quiet_NaN();
        }

        // Clamp to anchors whose STARTS fall inside the iterator interval.
        // Transliterated from PWMScorer::score_interval(); extension is
        // END-only, so extra_left is 0 whenever extend is true.
        size_t i_min = 0;
        size_t i_max = tlen - motif_len;
        const int64_t interval_len = interval.end - interval.start;
        if (interval_len > 0) {
            const int64_t extra_left = std::max<int64_t>(0, interval.start - expanded.start);
            const int64_t max_valid = (int64_t)(tlen - motif_len);
            auto clamp_index = [&](int64_t idx) -> size_t {
                if (idx < 0)
                    return 0;
                if (idx > max_valid)
                    return (size_t)std::max<int64_t>(0, max_valid);
                return (size_t)idx;
            };
            const size_t lo = clamp_index(extra_left);
            const size_t hi = clamp_index(extra_left + interval_len - 1);
            if (lo <= hi) {
                i_min = std::max(i_min, lo);
                i_max = std::min(i_max, hi);
            } else {
                // Unreachable as written: clamp_index() is monotone, so
                // interval_len > 0 forces lo <= hi. Kept because the sibling
                // has it.
                i_min = i_max = lo;
            }
        }
        // Also unreachable: lo <= max_valid, so i_min <= i_max above. If it
        // ever went live it would reset the scan to index 0 and score anchors
        // OUTSIDE the interval, which is why it is worth naming rather than
        // trusting - the sibling's identical line is the only reason it is
        // still here.
        if (i_min > i_max)
            i_min = 0;

        if (m_max_edits == 1) {
            // Not slid: an anchor's best edit depends on its whole window, and
            // with 1 bp bins the cache never populates anyway.
            invalidate_cache();
            return score_one_edit(i_min, i_max, motif_len);
        }

        return score_with_sliding_window(interval, expanded, i_min, i_max, motif_len, tlen);
    } catch (TGLException &e) {
        // Exactly what PWMScorer::score_interval() catches: a sequence read
        // that fails on one interval reports NaN rather than aborting the scan,
        // but nothing wider than a TGLException is swallowed.
        invalidate_cache();
        if (GenomeSeqFetch::is_fasta_read_error(e))
            throw;
        return std::numeric_limits<float>::quiet_NaN();
    }
}
