#ifndef RUNNING_LOG_SUM_EXP_H
#define RUNNING_LOG_SUM_EXP_H

#include <deque>
#include <cmath>
#include <limits>
#include <vector>

// Maintains logsumexp over a fixed-size sliding window in O(1) amortized time.
// Numerically stable via max-trick and single rescaling when max changes.
// Includes periodic recomputation to prevent numerical drift over very long runs.
struct RunningLogSumExp {
    // exp(x - M), with the x == M == -inf case contributing nothing instead of
    // exp(-inf + inf) == NaN. A NaN in sum_scaled is invisible while M stays
    // -inf, because value() short-circuits on a non-finite maximum, and then
    // surfaces on the first finite push - so a window that is entirely
    // unscorable and then gains a real value reports NaN for the rest of its
    // life. util.h's float log_sum_log() guards the same case.
    static double scaled_contrib(float x, double M) {
        return std::isfinite(M) ? std::exp(double(x) - M) : 0.0;
    }

    double M = -std::numeric_limits<double>::infinity(); // current max
    double sum_scaled = 0.0;                              // sum exp(x - M)
    std::deque<float> window;                             // raw values (ℓ_i)
    std::deque<float> maxdq;                              // monotonic decreasing queue of candidates for M
    bool maxdq_stale = false;                             // push_front() leaves maxdq to the next call that reads it
    size_t W = 0;                                         // target window size (optional)
    size_t steps_since_refresh = 0;                       // counter for numerical stability
    static constexpr size_t REFRESH_INTERVAL = 50000;    // recompute every 50k steps

    void clear() {
        M = -std::numeric_limits<double>::infinity();
        sum_scaled = 0.0;
        window.clear();
        maxdq.clear();
        maxdq_stale = false;
        W = 0;
        steps_since_refresh = 0;
    }

    // Initialize from a full window of values.
    void init(const std::vector<float>& vals) {
        clear();
        if (vals.empty()) return;
        W = vals.size();
        // Find M
        for (float v : vals) if (v > M) M = v;
        // Build sum_scaled and maxdq
        for (float v : vals) {
            sum_scaled += scaled_contrib(v, M);
            while (!maxdq.empty() && maxdq.back() < v) maxdq.pop_back();
            maxdq.push_back(v);
            window.push_back(v);
        }
    }

    // Recompute sum_scaled from scratch to prevent accumulated floating-point error
    // Called periodically during long runs (millions of slides)
    void refresh() {
        if (window.empty()) return;

        // Find new max
        M = -std::numeric_limits<double>::infinity();
        for (float v : window) {
            if (v > M) M = v;
        }

        // Recompute sum_scaled
        sum_scaled = 0.0;
        for (float v : window) {
            sum_scaled += scaled_contrib(v, M);
        }

        rebuild_maxdq();

        steps_since_refresh = 0;
    }

    // The queue push() would have built over the window as it stands. push_front()
    // does not keep it up to date: rebuilding it there cost O(window) per anchor.
    void rebuild_maxdq() {
        maxdq.clear();
        for (float v : window) {
            while (!maxdq.empty() && maxdq.back() < v) maxdq.pop_back();
            maxdq.push_back(v);
        }
        maxdq_stale = false;
    }

    // Recompute sum_scaled from the window against the current maxdq front,
    // leaving maxdq itself alone (its invariant survives a front/back pop).
    //
    // Needed because the incremental "subtract this element's contribution"
    // update cancels catastrophically whenever the element being removed
    // dominates the sum - above all when it IS the max. Rescaling to the new
    // max and then subtracting exp(x - M_new) is exact in real arithmetic, but
    // sum_scaled is then almost entirely the term being taken out: once
    // x - M_new passes about 37 the surviving terms sit below the double
    // epsilon relative to it, the subtraction yields 0, and the window's sum
    // never recovers. The symptom is a silently wrong finite value, or a
    // -inf that reads downstream as "nothing was scorable".
    inline void resum() {
        if (maxdq_stale) rebuild_maxdq();
        if (window.empty()) {
            M = -std::numeric_limits<double>::infinity();
            sum_scaled = 0.0;
            return;
        }
        if (maxdq.empty()) {
            M = -std::numeric_limits<double>::infinity();
            for (float v : window) if (double(v) > M) M = v;
        } else {
            M = double(maxdq.front());
        }
        if (!std::isfinite(M)) {
            sum_scaled = 0.0;
            return;
        }
        double s = 0.0;
        for (float v : window) s += std::exp(double(v) - M);
        sum_scaled = s;
    }

    // Subtract one element's contribution, falling back to a full resum when
    // that subtraction would be catastrophic. The cheap path is the common
    // one: a window whose max is not the element leaving loses a small term.
    inline void drop_term(float x) {
        if (!std::isfinite(M)) {
            sum_scaled = 0.0;
            return;
        }
        const double term = std::exp(double(x) - M);
        if (!(term < 0.5 * sum_scaled)) {
            resum();
            return;
        }
        sum_scaled -= term;
        if (sum_scaled < 0) sum_scaled = 0;
    }

    inline void push(float x) {
        // Periodic refresh for numerical stability
        if (++steps_since_refresh >= REFRESH_INTERVAL) {
            refresh();
        }

        if (maxdq_stale) rebuild_maxdq();

        // If we track W and caller wants fixed size behavior, they should pop beforehand.
        if (x > M) {
            // Rescale once
            if (std::isfinite(M)) sum_scaled *= std::exp(M - double(x));
            M = x;
        }
        sum_scaled += scaled_contrib(x, M);
        while (!maxdq.empty() && maxdq.back() < x) maxdq.pop_back();
        maxdq.push_back(x);
        window.push_back(x);
    }

    inline void pop_front() {
        if (maxdq_stale) rebuild_maxdq();
        float x = window.front();
        window.pop_front();
        // remove x from maxdq front if it matches
        if (!maxdq.empty() && maxdq.front() == x) {
            maxdq.pop_front();
            // The element leaving WAS the max, so the sum has to be rebuilt
            // against the new one rather than rescaled and decremented.
            resum();
            return;
        }
        drop_term(x);
    }

    inline void pop_back() {
        if (maxdq_stale) rebuild_maxdq();
        float x = window.back();
        window.pop_back();
        // remove x from maxdq back if it matches
        if (!maxdq.empty() && maxdq.back() == x) {
            maxdq.pop_back();
            // If maxdq is empty, we need to rebuild it from window
            if (maxdq.empty() && !window.empty()) {
                // Find new max and rebuild maxdq
                M = -std::numeric_limits<double>::infinity();
                for (float v : window) {
                    if (v > M) M = v;
                }
                sum_scaled = 0.0;
                for (float v : window) {
                    sum_scaled += scaled_contrib(v, M);
                    while (!maxdq.empty() && maxdq.back() < v) maxdq.pop_back();
                    maxdq.push_back(v);
                }
            } else {
                // x was a max candidate, so it can dominate the sum
                drop_term(x);
            }
        } else {
            drop_term(x);
        }
    }

    inline void push_front(float x) {
        // Periodic refresh for numerical stability
        if (++steps_since_refresh >= REFRESH_INTERVAL) {
            refresh();
        }

        // Add to front of window
        window.push_front(x);

        // Update M if needed
        if (x > M) {
            // Rescale once
            if (std::isfinite(M)) sum_scaled *= std::exp(M - double(x));
            M = x;
        }
        sum_scaled += scaled_contrib(x, M);

        // The queue is rebuilt by the next call that reads it, from the window
        // as it then stands, which is the queue this call would have built: a
        // run of push_front() calls costs one rebuild, not one per value.
        maxdq_stale = true;
    }

    inline double value() const {
        if (!std::isfinite(M)) return -std::numeric_limits<double>::infinity();
        return M + std::log(sum_scaled);
    }
};

#endif // RUNNING_LOG_SUM_EXP_H
