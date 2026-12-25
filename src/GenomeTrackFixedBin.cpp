#include <errno.h>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>

#include "TGLException.h"
#include "GenomeTrackFixedBin.h"
#include "TrackIndex.h"

namespace {
enum ReducerBits : uint32_t {
	RBIT_SUM = 1u << 0,
	RBIT_LSE = 1u << 1,
	RBIT_EXISTS = 1u << 2,
	RBIT_SIZE = 1u << 3
};
}

void GenomeTrackFixedBin::sync_master_state_from_dependent()
{
	if (!m_master_obj)
		return;

	bool changed = false;
	uint32_t new_bits = m_func_mask & ~m_master_obj->m_func_mask;
	if (new_bits) {
		m_master_obj->m_func_mask |= new_bits;
		changed = true;
	}

	if (m_use_quantile && !m_master_obj->m_use_quantile) {
		m_master_obj->m_use_quantile = true;
		m_master_obj->m_sp = m_sp;
		changed = true;
	}

	if (changed) {
		// Recompute path classification on the next call with the merged function set.
		m_master_obj->m_fast_path_mode = 0;
		m_master_obj->m_fast_reducer_bits = 0;
	}
}

GenomeTrack1D &GenomeTrackFixedBin::values_reader()
{
	if (!m_master_obj)
		return *this;
	if (!m_master_synced) {
		sync_master_state_from_dependent();
		m_master_synced = true;
	}
	return *m_master_obj;
}

void GenomeTrackFixedBin::copy_state_from_master()
{
	if (!m_master_obj)
		return;

	if (has_function(AVG))
		m_last_avg = m_master_obj->m_last_avg;
	if (has_function(MIN))
		m_last_min = m_master_obj->m_last_min;
	if (has_function(MAX))
		m_last_max = m_master_obj->m_last_max;
	if (has_function(MAX_POS))
		m_last_max_pos = m_master_obj->m_last_max_pos;
	if (has_function(MIN_POS))
		m_last_min_pos = m_master_obj->m_last_min_pos;
	if (has_function(NEAREST))
		m_last_nearest = m_master_obj->m_last_nearest;
	if (has_function(STDDEV))
		m_last_stddev = m_master_obj->m_last_stddev;
	if (has_function(SUM))
		m_last_sum = m_master_obj->m_last_sum;
	if (has_function(LSE))
		m_last_lse = m_master_obj->m_last_lse;
	if (has_function(EXISTS))
		m_last_exists = m_master_obj->m_last_exists;
	if (has_function(SIZE))
		m_last_size = m_master_obj->m_last_size;
	if (has_function(SAMPLE))
		m_last_sample = m_master_obj->m_last_sample;
	if (has_function(SAMPLE_POS))
		m_last_sample_pos = m_master_obj->m_last_sample_pos;
	if (has_function(FIRST))
		m_last_first = m_master_obj->m_last_first;
	if (has_function(FIRST_POS))
		m_last_first_pos = m_master_obj->m_last_first_pos;
	if (has_function(LAST))
		m_last_last = m_master_obj->m_last_last;
	if (has_function(LAST_POS))
		m_last_last_pos = m_master_obj->m_last_last_pos;
	if (has_function(WEIGHTED_SUM))
		m_last_weighted_sum = m_master_obj->m_last_weighted_sum;
	if (m_use_quantile)
		m_sp = m_master_obj->m_sp;
}

void GenomeTrackFixedBin::classify_fast_path_mode()
{
	m_sf_valid = false;
	m_sf_skip = 0;

	// Single-function fast path: if exactly one function is registered and no quantile,
	// we can run a tight loop for just that function.
	//
	// Exception: SUM/LSE/EXISTS/SIZE are reducer functions that mode 1
	// (read_interval_reducers_only) maintains incrementally with a sliding
	// window across consecutive overlapping interval reads. Routing a single
	// LSE through read_interval_single_function recomputes the whole window
	// from scratch on every step, which is dramatically slower for the windowed
	// vtrack scan pattern (e.g. func="lse" with sshift/eshift scanned bin-by-bin
	// genome-wide - the motif-energy quantile workload). Let those fall through
	// to the reducer classification so they keep the sliding-window fast path.
	//
	// WEIGHTED_SUM is computed apart from the other functions (read_interval_weighted_sum) and plays no
	// part in choosing their path.
	const uint32_t func_mask = m_func_mask & ~(1u << WEIGHTED_SUM);
	if (!m_use_quantile && __builtin_popcount(func_mask) == 1) {
		const Functions f = static_cast<Functions>(__builtin_ctz(func_mask));
		if (f != SUM && f != LSE && f != EXISTS && f != SIZE) {
			m_fast_path_mode = 3;
			m_single_func = f;
			return;
		}
	}

	bool reducer_only = !m_use_quantile;
	bool avg_nearest_only = !m_use_quantile;
	bool has_avg_nearest = false;
	uint32_t bits = 0;

	for (int i = 0; i < NUM_FUNCS; ++i) {
		if (!(func_mask & (1u << i)))
			continue;

		const int func = i;
		if (func == AVG || func == NEAREST)
			has_avg_nearest = true;
		else
			avg_nearest_only = false;

		if (!reducer_only)
			continue;

		switch (func) {
			case SUM: bits |= RBIT_SUM; break;
			case LSE: bits |= RBIT_LSE; break;
			case EXISTS: bits |= RBIT_EXISTS; break;
			case SIZE: bits |= RBIT_SIZE; break;
			default:
				reducer_only = false;
				break;
		}
	}

	if (reducer_only && bits != 0)
		m_fast_path_mode = 1;
	else if (avg_nearest_only && has_avg_nearest)
		m_fast_path_mode = 2;
	else
		m_fast_path_mode = -1;
	m_fast_reducer_bits = bits;
}

void GenomeTrackFixedBin::assign_single_bin_value(float value, double overlap_start)
{
	// A stored NaN is a bin without a value: no exists/size count, no positions.
	if (std::isnan(value)) {
		assign_single_bin_missing();
		return;
	}

	m_last_avg = value;
	m_last_min = m_last_max = m_last_nearest = m_last_sum = m_last_avg;
	m_last_stddev = numeric_limits<float>::quiet_NaN();

	if (has_function(LSE))
		m_last_lse = m_last_avg;
	if (has_function(MAX_POS))
		m_last_max_pos = overlap_start;
	if (has_function(MIN_POS))
		m_last_min_pos = overlap_start;
	if (has_function(EXISTS))
		m_last_exists = 1;
	if (has_function(SIZE))
		m_last_size = 1;
	if (has_function(SAMPLE))
		m_last_sample = m_last_avg;
	if (has_function(SAMPLE_POS))
		m_last_sample_pos = overlap_start;
	if (has_function(FIRST))
		m_last_first = m_last_avg;
	if (has_function(FIRST_POS))
		m_last_first_pos = overlap_start;
	if (has_function(LAST))
		m_last_last = m_last_avg;
	if (has_function(LAST_POS))
		m_last_last_pos = overlap_start;
	if (m_use_quantile && !std::isnan(m_last_avg))
		m_sp.add(m_last_avg, s_rnd_func);
}

void GenomeTrackFixedBin::assign_single_bin_missing()
{
	m_last_min = m_last_max = m_last_nearest = m_last_avg = m_last_stddev = m_last_sum = numeric_limits<float>::quiet_NaN();
	if (has_function(LSE))
		m_last_lse = numeric_limits<float>::quiet_NaN();
	if (has_function(MAX_POS))
		m_last_max_pos = numeric_limits<double>::quiet_NaN();
	if (has_function(MIN_POS))
		m_last_min_pos = numeric_limits<double>::quiet_NaN();
}

void GenomeTrackFixedBin::reset_sliding_window_state()
{
	m_lse_sliding_valid = false;
	m_sliding_sum = 0;
	m_sliding_sum_comp = 0;
	m_sliding_num_vs = 0;
	m_running_lse_initialized = false;
}

// The sliding helpers below run once per iterator step and are used only in this file: inlined, as
// the code they replace was.
#if defined(__GNUC__) || defined(__clang__)
#define MISHA_SLIDE_INLINE inline __attribute__((always_inline))
#else
#define MISHA_SLIDE_INLINE inline
#endif

// The sliding window state covers the previous window [m_lse_prev_sbin, m_lse_prev_ebin). It moves
// to [sbin, ebin) by dropping `drop` = sbin - m_lse_prev_sbin bins at the front and adding `add` =
// ebin - m_lse_prev_ebin at the back. The two counts may differ (a 32 bp iterator over 20 bp bins
// alternates 16- and 17-bin windows) unless `same_size`. The window may only move forward and not
// past its own end. (slide_window decides whether a window of another size is slid.)
MISHA_SLIDE_INLINE bool GenomeTrackFixedBin::sliding_step(int64_t sbin, int64_t ebin, bool same_size, int64_t &drop, int64_t &add) const
{
	const int64_t prev_window = m_lse_prev_ebin - m_lse_prev_sbin;
	drop = sbin - m_lse_prev_sbin;
	add = ebin - m_lse_prev_ebin;
	return drop >= 0 && add >= 0 && drop + add > 0 && drop <= prev_window && (!same_size || drop == add) &&
		(int64_t)m_lse_window_bins.size() == prev_window;
}

// Widens [lo_exp, hi_exp] to the exponent field of v (a subnormal counts as 1; NaN and zero add
// nothing). Returns whether it widened.
MISHA_SLIDE_INLINE bool GenomeTrackFixedBin::add_to_exp_range(float v, int &lo_exp, int &hi_exp)
{
	uint32_t u;
	memcpy(&u, &v, sizeof(u));
	int exp = (int)((u >> 23) & 0xffu);
	if (exp == 0xff || !(u << 1))
		return false;
	exp += !exp;
	if (exp >= lo_exp && exp <= hi_exp)
		return false;
	lo_exp = std::min(lo_exp, exp);
	hi_exp = std::max(hi_exp, exp);
	return true;
}

// Whether every sum of up to num_vals floats with exponent fields in [lo_exp, hi_exp] is a double.
// Such a float is a multiple of its unit in the last place, 2^(lo_exp - 150) at least, and below
// 2^(hi_exp - 126), so the sum is a multiple of 2^(lo_exp - 150) below num_vals * 2^(hi_exp - 126):
// a double when that spans at most 53 bits. Then every addition and subtraction of the sliding sum
// is exact, whatever their order.
MISHA_SLIDE_INLINE bool GenomeTrackFixedBin::sums_exact(int lo_exp, int hi_exp, int64_t num_vals)
{
	if (lo_exp > hi_exp)
		return true;
	const int log2n = num_vals > 1 ? 64 - __builtin_clzll((unsigned long long)(num_vals - 1)) : 0;
	return (int64_t)hi_exp - lo_exp + 24 + log2n <= 53;
}

// Whether the rounding errors of a sliding sum may show in sum, of a window of num_vals bins: it is far
// smaller than the largest value since the sum was last computed afresh, of exponent field hi_exp. A
// value of 1e18 that has left the window takes with it what the sum had of values near 1. The errors
// are about 2^-52 of the largest sum; below 2^-30 of it a float no longer hides them.
MISHA_SLIDE_INLINE bool GenomeTrackFixedBin::sum_is_lost(double sum, int hi_exp, int64_t num_vals)
{
	if (hi_exp < 0)
		return false;	// no value yet
	const uint64_t bits = (uint64_t)(hi_exp - 126 - 30 + 1023) << 52;
	double bound;		// 2^(hi_exp - 126 - 30)
	memcpy(&bound, &bits, sizeof(bound));
	return std::fabs(sum) < bound * (double)num_vals;
}

// Moves the sliding state (window bins, sum, count and, if need_lse, the running LSE) by `drop`
// bins at the front and `add` bins read from m_lse_prev_ebin on. The old bins leave before the new
// ones come in. Returns false if fewer than `add` bins can be read, or the sum is one to compute
// afresh (sum_is_lost): the window is then to be read whole.
//
// A window of another size than the last was read afresh before, and is slid only where that
// gives the same values to the bit (otherwise false is returned too): the count of values always;
// the sum (need_exact_sum) only while every sum of the values since it was last computed afresh
// is exact (sums_exact), as both are then the exact sum; the running LSE (need_lse) never, as it
// rounds differently slid than computed afresh. The exponent range is kept only while a sum is asked
// for.
MISHA_SLIDE_INLINE bool GenomeTrackFixedBin::slide_window(int64_t drop, int64_t add, bool need_lse, bool need_exact_sum)
{
	if (drop != add && (need_lse || (need_exact_sum && !m_sum_exact)))
		return false;

	// the common step of one bin is read as read_next_bin reads it, the others in bulk
	float one_val;
	const float *new_vals = &one_val;
	if (add == 1) {
		if (m_cur_coord != m_lse_prev_ebin * m_bin_size)
			goto_bin(m_lse_prev_ebin);
		if (!read_next_bin(one_val))
			return false;
	} else if (add) {
		m_scratch_bin_vals.clear();
		if (read_bins_bulk(m_lse_prev_ebin, add, m_scratch_bin_vals) != add)
			return false;
		new_vals = m_scratch_bin_vals.data();
	}

	if (need_exact_sum) {
		int lo_exp = m_sum_lo_exp;
		int hi_exp = m_sum_hi_exp;
		bool widened = false;
		for (int64_t i = 0; i < add; ++i)
			widened |= add_to_exp_range(new_vals[i], lo_exp, hi_exp);
		// m_sum_exact covers up to twice the window's values, all that a step between windows of
		// its size holds: such a step needs a new check only if the range widens
		const int64_t window = m_lse_prev_ebin - m_lse_prev_sbin;
		if (drop != add) {
			if (!sums_exact(lo_exp, hi_exp, std::max(window + add, 2 * (window - drop + add))))
				return false;
		} else if (widened && m_sum_exact)
			m_sum_exact = sums_exact(lo_exp, hi_exp, 2 * window);
		m_sum_lo_exp = lo_exp;
		m_sum_hi_exp = hi_exp;
	}

	for (int64_t i = 0; i < drop; ++i) {
		float old_val = m_lse_window_bins.front();
		m_lse_window_bins.pop_front();
		if (!std::isnan(old_val)) {
			kahan_sub_from_sliding_sum(old_val);
			--m_sliding_num_vs;
			if (need_lse)
				m_running_lse.pop_front();
		}
	}

	for (int64_t i = 0; i < add; ++i) {
		float new_val = new_vals[i];
		m_lse_window_bins.push_back(new_val);
		if (!std::isnan(new_val)) {
			kahan_add_to_sliding_sum(new_val);
			++m_sliding_num_vs;
			if (need_lse)
				m_running_lse.push(new_val);
		}
	}
	return !need_exact_sum || m_sum_exact || !sum_is_lost(m_sliding_sum, m_sum_hi_exp, (int64_t)m_lse_window_bins.size());
}

void GenomeTrackFixedBin::read_interval_reducers_only(const GInterval &interval)
{
	const bool need_sum = (m_fast_reducer_bits & RBIT_SUM) != 0;
	const bool need_lse = (m_fast_reducer_bits & RBIT_LSE) != 0;
	const bool need_exists = (m_fast_reducer_bits & RBIT_EXISTS) != 0;
	const bool need_size = (m_fast_reducer_bits & RBIT_SIZE) != 0;
	if (!need_lse)
		m_running_lse_initialized = false;

	auto assign_from_state = [&]() {
		if (m_sliding_num_vs > 0) {
			if (need_sum)
				m_last_sum = (float)m_sliding_sum;
			if (need_lse)
				m_last_lse = m_running_lse.window.empty() ? numeric_limits<float>::quiet_NaN() : (float)m_running_lse.value();
			if (need_exists)
				m_last_exists = 1;
		} else {
			if (need_sum)
				m_last_sum = numeric_limits<float>::quiet_NaN();
			if (need_lse)
				m_last_lse = numeric_limits<float>::quiet_NaN();
			if (need_exists)
				m_last_exists = 0;
		}
		if (need_size)
			m_last_size = m_sliding_num_vs;
	};

	auto assign_single_value = [&](bool have_value, float v) {
		bool has_num = have_value && !std::isnan(v);
		if (need_sum)
			m_last_sum = has_num ? v : numeric_limits<float>::quiet_NaN();
		if (need_lse)
			m_last_lse = has_num ? v : numeric_limits<float>::quiet_NaN();
		if (need_exists)
			m_last_exists = has_num ? 1 : 0;
		if (need_size)
			m_last_size = has_num ? 1 : 0;
	};

	// Common case: iterator advances exactly one dense bin.
	if (interval.start == m_cur_coord && interval.end == m_cur_coord + m_bin_size) {
		float v = numeric_limits<float>::quiet_NaN();
		bool have_value = read_next_bin(v);
		if (have_value) {
			m_cached_bin_idx = (int64_t)(interval.start / m_bin_size);
			m_cached_bin_val = v;
			m_cache_valid = true;
		}
		assign_single_value(have_value, v);
		m_lse_sliding_valid = false;
		m_sliding_sum = 0;
		m_sliding_sum_comp = 0;
		m_sliding_num_vs = 0;
		m_running_lse_initialized = false;
		return;
	}

	int64_t sbin = (int64_t)(interval.start / m_bin_size);
	int64_t ebin = (int64_t)ceil(interval.end / (double)m_bin_size);

	if (ebin == sbin + 1) {
		float v = numeric_limits<float>::quiet_NaN();
		bool have_value = false;

		if (m_cache_valid && m_cached_bin_idx == sbin) {
			v = m_cached_bin_val;
			m_cur_coord = (sbin + 1) * m_bin_size;
			have_value = true;
		} else {
			if (m_cur_coord != sbin * m_bin_size)
				goto_bin(sbin);
			if (read_next_bin(v)) {
				have_value = true;
				m_cached_bin_idx = sbin;
				m_cached_bin_val = v;
				m_cache_valid = true;
			}
		}

		assign_single_value(have_value, v);
		m_lse_sliding_valid = false;
		m_sliding_sum = 0;
		m_sliding_sum_comp = 0;
		m_sliding_num_vs = 0;
		m_running_lse_initialized = false;
		return;
	}

	const int64_t window_size = ebin - sbin;

	int64_t drop, add;
	if (m_lse_sliding_valid && window_size > 0 && (!need_lse || m_running_lse_initialized) &&
		sliding_step(sbin, ebin, false, drop, add) && slide_window(drop, add, need_lse, need_sum)) {
		assign_from_state();
		m_lse_prev_sbin = sbin;
		m_lse_prev_ebin = ebin;
		m_lse_sliding_valid = true;
		m_cached_bin_idx = ebin - 1;
		m_cached_bin_val = m_lse_window_bins.back();
		m_cache_valid = true;
		return;
	}

	// Fallback: full window read.
	m_scratch_bin_vals.clear();
	int64_t bins_read = read_bins_bulk(sbin, window_size, m_scratch_bin_vals);
	auto& bin_vals = m_scratch_bin_vals;

	if (need_lse)
		m_running_lse.clear();
	m_sliding_sum = 0;
	m_sliding_sum_comp = 0;
	m_sliding_num_vs = 0;
	m_lse_window_bins.clear();
	start_sum_range();
	for (int64_t i = 0; i < bins_read; ++i) {
		float v = bin_vals[i];
		m_lse_window_bins.push_back(v);
		if (!std::isnan(v)) {
			kahan_add_to_sliding_sum(v);
			if (need_sum)
				add_to_exp_range(v, m_sum_lo_exp, m_sum_hi_exp);
			++m_sliding_num_vs;
			if (need_lse)
				m_running_lse.push(v);
		}
	}
	m_sum_exact = need_sum && sums_exact(m_sum_lo_exp, m_sum_hi_exp, 2 * bins_read);
	m_running_lse_initialized = need_lse;

	if (bins_read > 0) {
		m_cached_bin_idx = sbin + bins_read - 1;
		m_cached_bin_val = bin_vals[bins_read - 1];
		m_cache_valid = true;
	}

	assign_from_state();
	m_lse_prev_sbin = sbin;
	m_lse_prev_ebin = ebin;
	m_lse_sliding_valid = bins_read == window_size && window_size > 0;
}

void GenomeTrackFixedBin::read_interval_avg_nearest_only(const GInterval &interval)
{
	if (interval.start == m_cur_coord && interval.end == m_cur_coord + m_bin_size) {
		if (read_next_bin(m_last_avg)) {
			m_last_min = m_last_max = m_last_nearest = m_last_sum = m_last_avg;
			m_last_stddev = numeric_limits<float>::quiet_NaN();
		} else {
			m_last_min = m_last_max = m_last_nearest = m_last_avg = m_last_stddev = m_last_sum = numeric_limits<float>::quiet_NaN();
		}
		return;
	}

	int64_t sbin = (int64_t)(interval.start / m_bin_size);
	int64_t ebin = (int64_t)ceil(interval.end / (double)m_bin_size);

	if (ebin == sbin + 1) {
		goto_bin(sbin);
		if (read_next_bin(m_last_avg)) {
			m_last_min = m_last_max = m_last_nearest = m_last_sum = m_last_avg;
			m_last_stddev = numeric_limits<float>::quiet_NaN();
		} else {
			m_last_min = m_last_max = m_last_nearest = m_last_avg = m_last_stddev = m_last_sum = numeric_limits<float>::quiet_NaN();
		}
	} else {
		uint64_t num_vs = 0;
		double stddev_mean = 0;
		double stddev_m2 = 0;
		float v;

		double sum_accum = 0;
		m_last_min = numeric_limits<float>::max();
		m_last_max = -numeric_limits<float>::max();

		goto_bin(sbin);
		for (int64_t bin = sbin; bin < ebin; ++bin) {
			if (read_next_bin(v) && !std::isnan(v)) {
				sum_accum += v;
				m_last_min = min(m_last_min, v);
				m_last_max = max(m_last_max, v);
				++num_vs;
				const double delta = v - stddev_mean;
				stddev_mean += delta / static_cast<double>(num_vs);
				const double delta2 = v - stddev_mean;
				stddev_m2 += delta * delta2;
			}
		}

		m_last_sum = (float)sum_accum;
		if (num_vs > 0) {
			m_last_avg = m_last_nearest = (float)(sum_accum / num_vs);
			m_last_stddev = num_vs > 1 ? sqrt(stddev_m2 / static_cast<double>(num_vs - 1)) : numeric_limits<float>::quiet_NaN();
		} else {
			m_last_avg = m_last_nearest = m_last_min = m_last_max = m_last_sum = numeric_limits<float>::quiet_NaN();
			m_last_stddev = numeric_limits<float>::quiet_NaN();
		}
	}
}

// read_interval_single_function() reads each window whole. A window of a mapped track that
// continues the one of the last call is not read whole again where what was kept of the last one
// gives the same result to the bit:
// - AVG, NEAREST (slide_single_sum): the sum, less the values that left and plus those that came,
//   when every sum of that many values of their exponent range is exact (sums_exact): then both
//   this and the sum of the window in bin order are the exact sum. Otherwise the window is summed
//   afresh, and so are the next windows, as many as it has bins.
// - MIN, MAX (slide_single_extreme): the first of the equal extremes of the window, which is the
//   front of the values that no later value of the window exceeds, or is below.
// A window continues the last one when it starts and ends no earlier, starts no later than that
// one ends, and what is new or gone is at most a quarter of it. The bins of a mapped chromosome stay at
// m_mmap_data until the next init_read(), which forgets the window.
inline bool GenomeTrackFixedBin::continues_single_window(const float *bin_vals, int64_t sbin, int64_t bins_read) const
{
	if (!m_sf_valid || !m_mmap_data || bin_vals != m_mmap_data + sbin || bins_read <= 0)
		return false;
	const int64_t drop = sbin - m_sf_sbin;
	const int64_t add = sbin + bins_read - m_sf_ebin;
	return drop >= 0 && add >= 0 && drop <= m_sf_ebin - m_sf_sbin && 4 * (drop + add) <= bins_read;
}

inline void GenomeTrackFixedBin::keep_single_window(const float *bin_vals, int64_t sbin, int64_t bins_read)
{
	m_sf_valid = m_mmap_data && bin_vals == m_mmap_data + sbin && bins_read > 0;
	m_sf_sbin = sbin;
	m_sf_ebin = sbin + bins_read;
}

// Both for a window that continues the last one (continues_single_window)
bool GenomeTrackFixedBin::slide_single_sum(const float *bin_vals, int64_t sbin, int64_t bins_read, double &sum, uint64_t &num_vs)
{
	if (m_sf_skip > 0) {
		--m_sf_skip;
		return false;
	}

	const int64_t ebin = sbin + bins_read;

	if (!m_sf_range_known) {
		m_sf_lo_exp = INT_MAX;
		m_sf_hi_exp = INT_MIN;
		for (int64_t bin = m_sf_sbin; bin < m_sf_ebin; ++bin)
			add_to_exp_range(m_mmap_data[bin], m_sf_lo_exp, m_sf_hi_exp);
		m_sf_range_known = true;
	}
	for (int64_t bin = m_sf_ebin; bin < ebin; ++bin)
		add_to_exp_range(m_mmap_data[bin], m_sf_lo_exp, m_sf_hi_exp);

	if (!sums_exact(m_sf_lo_exp, m_sf_hi_exp, ebin - m_sf_sbin)) {
		m_sf_skip = bins_read;
		return false;
	}

	sum = m_sf_sum;
	num_vs = m_sf_num;
	for (int64_t bin = m_sf_sbin; bin < sbin; ++bin) {
		if (std::isfinite(m_mmap_data[bin])) {
			sum -= m_mmap_data[bin];
			--num_vs;
		}
	}
	for (int64_t bin = m_sf_ebin; bin < ebin; ++bin) {
		if (std::isfinite(m_mmap_data[bin])) {
			sum += m_mmap_data[bin];
			++num_vs;
		}
	}
	m_sf_sum = sum;
	m_sf_num = num_vs;
	m_sf_sbin = sbin;
	m_sf_ebin = ebin;
	return true;
}

bool GenomeTrackFixedBin::slide_single_extreme(const float *bin_vals, int64_t sbin, int64_t bins_read, bool maximum, float &extreme)
{
	// Equal values are all kept, so the front is the first of the equal extremes, as a loop over
	// the window with a strict comparison finds it
	auto push = [&](int64_t bin) {
		const float v = m_mmap_data[bin];
		if (!std::isfinite(v))
			return;
		while (!m_sf_extremes.empty() && (maximum ? m_sf_extremes.back().second < v : m_sf_extremes.back().second > v))
			m_sf_extremes.pop_back();
		m_sf_extremes.emplace_back(bin, v);
	};
	const int64_t ebin = sbin + bins_read;

	if (!m_sf_extremes_known) {
		m_sf_extremes.clear();
		for (int64_t bin = m_sf_sbin; bin < m_sf_ebin; ++bin)
			push(bin);
		m_sf_extremes_known = true;
	}
	while (!m_sf_extremes.empty() && m_sf_extremes.front().first < sbin)
		m_sf_extremes.pop_front();
	for (int64_t bin = m_sf_ebin; bin < ebin; ++bin)
		push(bin);

	extreme = m_sf_extremes.empty() ? numeric_limits<float>::quiet_NaN() : m_sf_extremes.front().second;
	m_sf_sbin = sbin;
	m_sf_ebin = ebin;
	return true;
}

void GenomeTrackFixedBin::read_interval_single_function(const GInterval &interval)
{
	int64_t sbin = (int64_t)(interval.start / m_bin_size);
	int64_t ebin = (int64_t)ceil(interval.end / (double)m_bin_size);

	// Read all bins in the interval: in place when the track is mapped, where a stored inf is still inf,
	// so the loops below skip what is not finite (read_bins_bulk makes an inf NaN)
	int64_t bins_read = 0;
	const float *bin_vals = mapped_bins(sbin, ebin - sbin, bins_read);
	if (!bin_vals) {
		m_scratch_bin_vals.clear();
		bins_read = read_bins_bulk(sbin, ebin - sbin, m_scratch_bin_vals);
		bin_vals = m_scratch_bin_vals.data();
	}

	if (bins_read > 0) {
		const float last_v = bin_vals[bins_read - 1];
		m_cached_bin_idx = sbin + bins_read - 1;
		m_cached_bin_val = std::isinf(last_v) ? numeric_limits<float>::quiet_NaN() : last_v;
		m_cache_valid = true;
	}

	switch (m_single_func) {
	case AVG:
	case NEAREST: {
		uint64_t num_vs = 0;
		double sum_accum = 0;
		if (!continues_single_window(bin_vals, sbin, bins_read) || !slide_single_sum(bin_vals, sbin, bins_read, sum_accum, num_vs)) {
			for (int64_t i = 0; i < bins_read; ++i) {
				if (std::isfinite(bin_vals[i])) {
					sum_accum += bin_vals[i];
					++num_vs;
				}
			}
			keep_single_window(bin_vals, sbin, bins_read);
			m_sf_sum = sum_accum;
			m_sf_num = num_vs;
			m_sf_range_known = false;
		}
		if (num_vs > 0) {
			m_last_avg = m_last_nearest = (float)(sum_accum / num_vs);
			m_last_sum = (float)sum_accum;
		} else {
			m_last_avg = m_last_nearest = m_last_sum = numeric_limits<float>::quiet_NaN();
		}
		m_last_min = m_last_max = m_last_stddev = numeric_limits<float>::quiet_NaN();
		break;
	}
	case SUM: {
		double sum_accum = 0;
		uint64_t num_vs = 0;
		for (int64_t i = 0; i < bins_read; ++i) {
			if (std::isfinite(bin_vals[i])) {
				sum_accum += bin_vals[i];
				++num_vs;
			}
		}
		m_last_sum = num_vs > 0 ? (float)sum_accum : numeric_limits<float>::quiet_NaN();
		m_last_avg = m_last_nearest = m_last_min = m_last_max = m_last_stddev = numeric_limits<float>::quiet_NaN();
		break;
	}
	case LSE: {
		m_last_lse = -numeric_limits<float>::infinity();
		uint64_t num_vs = 0;
		for (int64_t i = 0; i < bins_read; ++i) {
			if (std::isfinite(bin_vals[i])) {
				lse_accumulate(m_last_lse, bin_vals[i]);
				++num_vs;
			}
		}
		if (num_vs == 0)
			m_last_lse = numeric_limits<float>::quiet_NaN();
		m_last_avg = m_last_nearest = m_last_min = m_last_max = m_last_sum = m_last_stddev = numeric_limits<float>::quiet_NaN();
		break;
	}
	case MIN: {
		if (!continues_single_window(bin_vals, sbin, bins_read) || !slide_single_extreme(bin_vals, sbin, bins_read, false, m_last_min)) {
			m_last_min = numeric_limits<float>::max();
			uint64_t num_vs = 0;
			for (int64_t i = 0; i < bins_read; ++i) {
				if (std::isfinite(bin_vals[i])) {
					if (bin_vals[i] < m_last_min)
						m_last_min = bin_vals[i];
					++num_vs;
				}
			}
			if (num_vs == 0)
				m_last_min = numeric_limits<float>::quiet_NaN();
			keep_single_window(bin_vals, sbin, bins_read);
			m_sf_extremes_known = false;
		}
		// Also compute avg/sum since the generic path does
		m_last_avg = m_last_nearest = m_last_max = m_last_sum = m_last_stddev = numeric_limits<float>::quiet_NaN();
		break;
	}
	case MAX: {
		if (!continues_single_window(bin_vals, sbin, bins_read) || !slide_single_extreme(bin_vals, sbin, bins_read, true, m_last_max)) {
			m_last_max = -numeric_limits<float>::max();
			uint64_t num_vs = 0;
			for (int64_t i = 0; i < bins_read; ++i) {
				if (std::isfinite(bin_vals[i])) {
					if (bin_vals[i] > m_last_max)
						m_last_max = bin_vals[i];
					++num_vs;
				}
			}
			if (num_vs == 0)
				m_last_max = numeric_limits<float>::quiet_NaN();
			keep_single_window(bin_vals, sbin, bins_read);
			m_sf_extremes_known = false;
		}
		m_last_avg = m_last_nearest = m_last_min = m_last_sum = m_last_stddev = numeric_limits<float>::quiet_NaN();
		break;
	}
	case EXISTS: {
		m_last_exists = 0;
		for (int64_t i = 0; i < bins_read; ++i) {
			if (std::isfinite(bin_vals[i])) {
				m_last_exists = 1;
				break;
			}
		}
		m_last_avg = m_last_nearest = m_last_min = m_last_max = m_last_sum = m_last_stddev = numeric_limits<float>::quiet_NaN();
		break;
	}
	case SIZE: {
		uint64_t num_vs = 0;
		for (int64_t i = 0; i < bins_read; ++i) {
			if (std::isfinite(bin_vals[i]))
				++num_vs;
		}
		m_last_size = num_vs;
		m_last_avg = m_last_nearest = m_last_min = m_last_max = m_last_sum = m_last_stddev = numeric_limits<float>::quiet_NaN();
		break;
	}
	case STDDEV: {
		uint64_t num_vs = 0;
		double stddev_mean = 0;
		double stddev_m2 = 0;
		for (int64_t i = 0; i < bins_read; ++i) {
			if (std::isfinite(bin_vals[i])) {
				++num_vs;
				const double delta = bin_vals[i] - stddev_mean;
				stddev_mean += delta / static_cast<double>(num_vs);
				const double delta2 = bin_vals[i] - stddev_mean;
				stddev_m2 += delta * delta2;
			}
		}
		m_last_stddev = num_vs > 1 ? sqrt(stddev_m2 / static_cast<double>(num_vs - 1)) : numeric_limits<float>::quiet_NaN();
		m_last_avg = m_last_nearest = m_last_min = m_last_max = m_last_sum = numeric_limits<float>::quiet_NaN();
		break;
	}
	default:
		// For less common functions (MAX_POS, MIN_POS, SAMPLE, SAMPLE_POS, FIRST, FIRST_POS,
		// LAST, LAST_POS), fall back to the generic path. This should not happen since
		// classify_fast_path_mode only sets mode 3 for popcount==1 and these functions
		// are handled, but as a safety net:
		m_fast_path_mode = -1;
		read_interval(interval);
		return;
	}

	// Reset sliding window state since single-function path doesn't maintain it
	m_lse_sliding_valid = false;
	m_running_lse_initialized = false;
}

void GenomeTrackFixedBin::read_interval(const GInterval &interval)
{
	if (m_master_obj) {
		values_reader().read_interval(interval);
		copy_state_from_master();
		return;
	}

	if (has_function(WEIGHTED_SUM)) {
		read_interval_weighted_sum(interval);
		if (m_func_mask == (1u << WEIGHTED_SUM) && !m_use_quantile)
			return;
	}

	if (m_fast_path_mode == 0)
		classify_fast_path_mode();

	if (m_fast_path_mode == 1) {
		read_interval_reducers_only(interval);
		return;
	}

	if (m_fast_path_mode == 2) {
		read_interval_avg_nearest_only(interval);
		return;
	}

	if (m_fast_path_mode == 3) {
		read_interval_single_function(interval);
		return;
	}

	if (m_use_quantile && !m_merging_parts)
		m_sp.reset();
	if (!has_function(LSE))
		m_running_lse_initialized = false;

	if (has_function(MIN_POS))
		m_last_min_pos = numeric_limits<double>::quiet_NaN();
	if (has_function(EXISTS))
		m_last_exists = 0;
	if (has_function(SIZE))
		m_last_size = 0;
	if (has_function(SAMPLE))
		m_last_sample = numeric_limits<float>::quiet_NaN();
	if (has_function(SAMPLE_POS))
		m_last_sample_pos = numeric_limits<double>::quiet_NaN();
	if (has_function(FIRST))
		m_last_first = numeric_limits<float>::quiet_NaN();
	if (has_function(FIRST_POS))
		m_last_first_pos = numeric_limits<double>::quiet_NaN();
	if (has_function(LAST))
		m_last_last = numeric_limits<float>::quiet_NaN();
	if (has_function(LAST_POS))
		m_last_last_pos = numeric_limits<double>::quiet_NaN();

	// optimization of the most common case when the expression iterator starts at 0 and steps by bin_size
	if (interval.start == m_cur_coord && interval.end == m_cur_coord + m_bin_size) {
		if (read_next_bin(m_last_avg)) {
			m_cached_bin_idx = (int64_t)(interval.start / m_bin_size);
			m_cached_bin_val = m_last_avg;
			m_cache_valid = true;
			assign_single_bin_value(m_last_avg, interval.start);
		} else {
			assign_single_bin_missing();
		}
		reset_sliding_window_state();
		return;
	}

	int64_t sbin = (int64_t)(interval.start / m_bin_size);
	int64_t ebin = (int64_t)ceil(interval.end / (double)m_bin_size);

	const bool single_bin = ebin == sbin + 1;
	float cached_val = numeric_limits<float>::quiet_NaN();
	bool use_cache = false;
	bool have_value = false;

	if (single_bin && m_cache_valid && m_cached_bin_idx == sbin) {
		cached_val = m_cached_bin_val;
		use_cache = true;
		have_value = true;
	}

	if (single_bin) {
		if (!use_cache) {
			if (m_cur_coord != sbin * m_bin_size)
				goto_bin(sbin);
			if (read_next_bin(m_last_avg)) {
				m_cached_bin_idx = sbin;
				m_cached_bin_val = m_last_avg;
				m_cache_valid = true;
				have_value = true;
			}
		} else {
			m_last_avg = cached_val;
			// Keep virtual cursor at the end of this bin to match read_next_bin behaviour
			m_cur_coord = (sbin + 1) * m_bin_size;
		}

		if (have_value) {
			double overlap_start = std::max(static_cast<double>(sbin * m_bin_size), static_cast<double>(interval.start));
			assign_single_bin_value(m_last_avg, overlap_start);
		} else {
			assign_single_bin_missing();
		}
		reset_sliding_window_state();
	} else {
		// MIN and/or MAX with no other function than AVG, NEAREST, SUM, EXISTS and SIZE, on a mapped track:
		// one pass over the mapped bins, giving what the loop below gives (the same values in the same order;
		// none of these functions slides)
		constexpr uint32_t minmax_mask = (1u << MIN) | (1u << MAX);
		constexpr uint32_t plain_mask = minmax_mask | (1u << AVG) | (1u << NEAREST) | (1u << SUM) |
			(1u << EXISTS) | (1u << SIZE) | (1u << WEIGHTED_SUM);
		if (m_mmap_data && !m_use_quantile && (m_func_mask & minmax_mask) && !(m_func_mask & ~plain_mask)) {
			// an unregistered MIN or MAX starts as NaN, which no comparison replaces
			float min_v = has_function(MIN) ? numeric_limits<float>::max() : numeric_limits<float>::quiet_NaN();
			float max_v = has_function(MAX) ? -numeric_limits<float>::max() : numeric_limits<float>::quiet_NaN();
			double sum_accum = 0;
			uint64_t num_vs = 0;
			// the bins read_bins_bulk reads: clamped to the samples, a stored inf is NaN
			const int64_t bins_read = std::min(ebin - sbin, m_num_samples - sbin);
			if (bins_read > 0) {
				const float *vals = m_mmap_data + sbin;
				for (int64_t i = 0; i < bins_read; ++i) {
					const float v = vals[i];
					if (std::isfinite(v)) {
						sum_accum += v;
						if (v < min_v)
							min_v = v;
						if (v > max_v)
							max_v = v;
						++num_vs;
					}
				}
				const float last_v = vals[bins_read - 1];
				m_cached_bin_idx = sbin + bins_read - 1;
				m_cached_bin_val = std::isinf(last_v) ? numeric_limits<float>::quiet_NaN() : last_v;
				m_cache_valid = true;
				m_cur_bin = sbin + bins_read;
				m_cur_coord = (sbin + bins_read) * m_bin_size;
			}

			if (num_vs > 0) {
				m_last_sum = (float)sum_accum;
				m_last_avg = m_last_nearest = (float)(sum_accum / num_vs);
				m_last_min = min_v;
				m_last_max = max_v;
			} else
				m_last_avg = m_last_nearest = m_last_sum = m_last_min = m_last_max = numeric_limits<float>::quiet_NaN();
			if (has_function(EXISTS))
				m_last_exists = num_vs > 0;
			if (has_function(SIZE))
				m_last_size = num_vs;
			m_lse_sliding_valid = false;
			m_running_lse_initialized = false;
			return;
		}

		uint64_t num_vs = 0;
		double stddev_mean = 0;
		double stddev_m2 = 0;
		double sum_accum = 0;
		const int64_t window_size = ebin - sbin;
		const bool simple_sliding_compatible =
			!m_use_quantile &&
			!has_function(MIN) &&
			!has_function(MAX) &&
			!has_function(MAX_POS) &&
			!has_function(MIN_POS) &&
			!has_function(STDDEV) &&
			!has_function(SAMPLE) &&
			!has_function(SAMPLE_POS) &&
			!has_function(FIRST) &&
			!has_function(FIRST_POS) &&
			!has_function(LAST) &&
			!has_function(LAST_POS);

		// Reuse scratch buffers for sampling (avoids per-call allocation)
		m_scratch_all_values.clear();
		m_scratch_all_positions.clear();

		const bool need_min = has_function(MIN) || has_function(MIN_POS);
		const bool need_max = has_function(MAX) || has_function(MAX_POS);
		m_last_min = need_min ? numeric_limits<float>::max() : numeric_limits<float>::quiet_NaN();
		m_last_max = need_max ? -numeric_limits<float>::max() : numeric_limits<float>::quiet_NaN();
		if (has_function(MAX_POS))
			m_last_max_pos = numeric_limits<double>::quiet_NaN();
		if (has_function(MIN_POS))
			m_last_min_pos = numeric_limits<double>::quiet_NaN();
		if (has_function(LSE))
			m_last_lse = -numeric_limits<float>::infinity();

		bool simple_sliding_used = false;
		int64_t drop, add;

		if (simple_sliding_compatible && m_lse_sliding_valid && window_size > 0 &&
			(!has_function(LSE) || m_running_lse_initialized) &&
			sliding_step(sbin, ebin, false, drop, add) && slide_window(drop, add, has_function(LSE), true)) {
			if (!m_lse_window_bins.empty()) {
				m_cached_bin_idx = ebin - 1;
				m_cached_bin_val = m_lse_window_bins.back();
				m_cache_valid = true;
			}

			if (m_sliding_num_vs > 0) {
				m_last_sum = (float)m_sliding_sum;
				if (has_function(AVG) || has_function(NEAREST))
					m_last_avg = m_last_nearest = (float)(m_sliding_sum / m_sliding_num_vs);
				if (has_function(LSE))
					m_last_lse = m_running_lse.window.empty()
						? numeric_limits<float>::quiet_NaN()
						: (float)m_running_lse.value();
				if (has_function(EXISTS))
					m_last_exists = 1;
			} else {
				m_last_sum = numeric_limits<float>::quiet_NaN();
				if (has_function(AVG) || has_function(NEAREST))
					m_last_avg = m_last_nearest = numeric_limits<float>::quiet_NaN();
				if (has_function(LSE))
					m_last_lse = numeric_limits<float>::quiet_NaN();
				if (has_function(EXISTS))
					m_last_exists = 0;
			}
			if (has_function(SIZE))
				m_last_size = m_sliding_num_vs;

			m_lse_prev_sbin = sbin;
			m_lse_prev_ebin = ebin;
			m_lse_sliding_valid = true;
			simple_sliding_used = true;
		}

		if (!simple_sliding_used) {
			// Bulk read all bins at once instead of one-by-one
			m_scratch_bin_vals.clear();
			int64_t bins_read = read_bins_bulk(sbin, window_size, m_scratch_bin_vals);
			auto& bin_vals = m_scratch_bin_vals;
			bool lse_sliding_used = false;

			if (has_function(LSE) && m_lse_sliding_valid && bins_read > 0 &&
				m_running_lse_initialized && !simple_sliding_compatible) {
				// the whole window is read already: the running LSE drops the bins that left it and
				// adds the last `add` ones (between windows of one size: see slide_window)
				if (sliding_step(sbin, ebin, true, drop, add) && bins_read == window_size) {
					for (int64_t i = 0; i < drop; i++) {
						float old_val = m_lse_window_bins.front();
						m_lse_window_bins.pop_front();
						if (!std::isnan(old_val))
							m_running_lse.pop_front();
					}
					for (int64_t i = bins_read - add; i < bins_read; i++) {
						float new_val = bin_vals[i];
						m_lse_window_bins.push_back(new_val);
						if (!std::isnan(new_val))
							m_running_lse.push(new_val);
					}
					// Extract result
					m_last_lse = m_running_lse.window.empty()
						? numeric_limits<float>::quiet_NaN()
						: (float)m_running_lse.value();

					lse_sliding_used = true;
				}
			}

			for (int64_t i = 0; i < bins_read; ++i) {
				int64_t bin = sbin + i;
				float v = bin_vals[i];

				m_cached_bin_idx = bin;
				m_cached_bin_val = v;
				m_cache_valid = true;

				if (!std::isnan(v)) {
					sum_accum += v;
					double bin_start = static_cast<double>(bin * m_bin_size);
					double overlap_start = std::max(bin_start, static_cast<double>(interval.start));
					if (need_min) {
						if (v < m_last_min) {
							m_last_min = v;
							if (has_function(MIN_POS))
								m_last_min_pos = overlap_start;
						} else if (has_function(MIN_POS) && v == m_last_min) {
							double candidate_pos = overlap_start;
							if (std::isnan(m_last_min_pos) || candidate_pos < m_last_min_pos)
								m_last_min_pos = candidate_pos;
						}
					}
					if (need_max) {
						if (v > m_last_max) {
							m_last_max = v;
							if (has_function(MAX_POS))
								m_last_max_pos = overlap_start;
						}
					}

					if (has_function(STDDEV)) {
						const double delta = v - stddev_mean;
						stddev_mean += delta / static_cast<double>(num_vs + 1);
						const double delta2 = v - stddev_mean;
						stddev_m2 += delta * delta2;
					}

					if (has_function(LSE) && !lse_sliding_used)
						lse_accumulate(m_last_lse, v);

					if (m_use_quantile && !std::isnan(v))
						m_sp.add(v, s_rnd_func);

					// New virtual track computations
					if (has_function(EXISTS))
						m_last_exists = 1;

					if (has_function(FIRST) && std::isnan(m_last_first))
						m_last_first = v;

					if (has_function(FIRST_POS) && std::isnan(m_last_first_pos))
						m_last_first_pos = overlap_start;

					if (has_function(LAST))
						m_last_last = v;

					if (has_function(LAST_POS))
						m_last_last_pos = overlap_start;

					if (has_function(SAMPLE))
						m_scratch_all_values.push_back(v);
					if (has_function(SAMPLE_POS))
						m_scratch_all_positions.push_back(overlap_start);

					++num_vs;
				}
			}

			// Finalize size
			if (has_function(SIZE))
				m_last_size = num_vs;

			// Sample from collected values
			if (has_function(SAMPLE) && !m_scratch_all_values.empty()) {
				int idx = (int)(s_rnd_func() * m_scratch_all_values.size());
				if (idx >= (int)m_scratch_all_values.size()) idx = (int)m_scratch_all_values.size() - 1;
				if (idx < 0) idx = 0;
				m_last_sample = m_scratch_all_values[idx];
			}

			if (has_function(SAMPLE_POS) && !m_scratch_all_positions.empty()) {
				int idx = (int)(s_rnd_func() * m_scratch_all_positions.size());
				if (idx >= (int)m_scratch_all_positions.size()) idx = (int)m_scratch_all_positions.size() - 1;
				if (idx < 0) idx = 0;
				m_last_sample_pos = m_scratch_all_positions[idx];
			}

			m_last_sum = (float)sum_accum;
			if (num_vs > 0)
				m_last_avg = m_last_nearest = (float)(sum_accum / num_vs);
			else {
				m_last_avg = m_last_nearest = m_last_sum = numeric_limits<float>::quiet_NaN();
				if (need_min)
					m_last_min = numeric_limits<float>::quiet_NaN();
				if (need_max)
					m_last_max = numeric_limits<float>::quiet_NaN();
				if (has_function(LSE))
					m_last_lse = numeric_limits<float>::quiet_NaN();
				if (has_function(MIN_POS))
					m_last_min_pos = numeric_limits<double>::quiet_NaN();
			}

			// Unbiased sample standard deviation via Welford's stable algorithm.
			if (has_function(STDDEV))
				m_last_stddev = num_vs > 1 ? sqrt(stddev_m2 / static_cast<double>(num_vs - 1)) : numeric_limits<float>::quiet_NaN();

			if (has_function(LSE) || simple_sliding_compatible) {
				if (!lse_sliding_used) {
					// Full computation was done; initialize sliding state from bin_vals
					m_running_lse.clear();
					m_lse_window_bins.clear();
					m_sliding_sum = 0;
					m_sliding_sum_comp = 0;
					m_sliding_num_vs = 0;
					start_sum_range();
					for (int64_t i = 0; i < bins_read; i++) {
						m_lse_window_bins.push_back(bin_vals[i]);
						if (!std::isnan(bin_vals[i])) {
							kahan_add_to_sliding_sum(bin_vals[i]);
							if (simple_sliding_compatible)
								add_to_exp_range(bin_vals[i], m_sum_lo_exp, m_sum_hi_exp);
							++m_sliding_num_vs;
							if (has_function(LSE))
								m_running_lse.push(bin_vals[i]);
						}
					}
					// (only the simple sliding above slides the sum)
					m_sum_exact = simple_sliding_compatible && sums_exact(m_sum_lo_exp, m_sum_hi_exp, 2 * bins_read);
					m_running_lse_initialized = has_function(LSE);
				}
				m_lse_prev_sbin = sbin;
				m_lse_prev_ebin = ebin;
				m_lse_sliding_valid = bins_read == window_size && window_size > 0;
			} else {
				m_lse_sliding_valid = false;
				m_running_lse_initialized = false;
			}
			}
		}
	}

void GenomeTrackFixedBin::read_interval_weighted_sum(const GInterval &interval)
{
	// Each bin that the interval touches adds its value times the bp it shares with the interval: the first
	// and the last bin may be cut, the bins between them count bin_size bp. The interval never runs past the
	// chromosome end, so the last bin of the chromosome, shorter than bin_size or not, is cut right too.
	// Reads the bins without moving the read cursor of the other functions when the track is mmap'd.
	m_last_weighted_sum = numeric_limits<double>::quiet_NaN();
	if (interval.start >= interval.end || !m_bin_size)
		return;

	const int64_t bin_size = m_bin_size;
	const int64_t sbin = interval.start / bin_size;
	int64_t ebin = (interval.end + bin_size - 1) / bin_size;
	const float *vals;

	if (m_mmap_data) {
		ebin = std::min(ebin, m_mmap_num_bins);
		vals = m_mmap_data + sbin;
	} else {
		m_scratch_wsum_vals.clear();
		ebin = sbin + read_bins_bulk(sbin, ebin - sbin, m_scratch_wsum_vals);
		vals = m_scratch_wsum_vals.data();
	}
	if (ebin <= sbin)
		return;

	auto overlap = [&](int64_t bin) {
		return (double)(std::min(interval.end, (bin + 1) * bin_size) - std::max(interval.start, bin * bin_size));
	};

	// a stored inf is read as NaN, as by read_next_bin
	double edges = 0, inner = 0;
	bool has_value = false;
	const int64_t num_bins = ebin - sbin;
	if (std::isfinite(vals[0])) {
		edges += vals[0] * overlap(sbin);
		has_value = true;
	}
	if (num_bins > 1 && std::isfinite(vals[num_bins - 1])) {
		edges += vals[num_bins - 1] * overlap(ebin - 1);
		has_value = true;
	}
	for (int64_t i = 1; i < num_bins - 1; ++i) {
		if (std::isfinite(vals[i])) {
			inner += vals[i];
			has_value = true;
		}
	}

	if (has_value)
		m_last_weighted_sum = edges + inner * bin_size;
}

double GenomeTrackFixedBin::last_max_pos() const
{
	return m_last_max_pos;
}

double GenomeTrackFixedBin::last_min_pos() const
{
	return m_last_min_pos;
}

int64_t GenomeTrackFixedBin::read_bins_bulk(int64_t start_bin, int64_t num_bins, std::vector<float> &vals)
{
	// a dependent object reads through its master and has no data of its own
	if (m_master_obj)
		return m_master_obj->read_bins_bulk(start_bin, num_bins, vals);

	if (num_bins <= 0) {
		vals.clear();
		return 0;
	}

	// Clamp to available samples
	int64_t available = m_num_samples - start_bin;
	if (available <= 0) {
		vals.clear();
		return 0;
	}
	int64_t to_read = std::min(num_bins, available);

	vals.resize(to_read);

	if (m_mmap_data) {
		// mmap path: direct memcpy from mapped region
		memcpy(vals.data(), m_mmap_data + start_bin, to_read * sizeof(float));
		m_cur_bin = start_bin + to_read;
	} else {
		if (m_cur_coord != start_bin * m_bin_size)
			goto_bin(start_bin);

		// Bulk read all bins in one syscall
		size_t bytes_to_read = to_read * sizeof(float);
		uint64_t bytes_read = m_bfile.read(vals.data(), bytes_to_read);

		if (bytes_read != bytes_to_read) {
			if (m_bfile.error())
				TGLError<GenomeTrackFixedBin>("Failed to read a dense track file %s: %s", m_bfile.file_name().c_str(), strerror(errno));
			to_read = bytes_read / sizeof(float);
			vals.resize(to_read);
		}
	}

	// Convert infinity to NaN (matching read_next_bin behavior)
	for (int64_t i = 0; i < to_read; ++i) {
		if (std::isinf(vals[i]))
			vals[i] = numeric_limits<float>::quiet_NaN();
	}

	// Update cursor position
	m_cur_coord = (start_bin + to_read) * m_bin_size;

	return to_read;
}

void GenomeTrackFixedBin::add_read_ahead(const GInterval *intervals, unsigned num_intervals, int64_t sshift,
                                         int64_t eshift, int64_t chrom_size)
{
	// a dependent object reads through its master's mapping
	GenomeTrackFixedBin *src = this;
	while (src->m_master_obj)
		src = src->m_master_obj;
	if (!src->m_mmap_data || !src->m_mmap.is_open() || !src->m_bin_size)
		return;

	const int64_t bin_size = (int64_t)src->m_bin_size;
	const uint64_t data = (uint64_t)((const unsigned char *)src->m_mmap_data - src->m_mmap.data());
	for (unsigned i = 0; i < num_intervals; ++i) {
		const int64_t s = std::max<int64_t>(0, intervals[i].start + sshift);
		const int64_t e = std::min<int64_t>(chrom_size, intervals[i].end + eshift);
		if (s >= e)
			continue;
		const int64_t sbin = s / bin_size;
		const int64_t ebin = std::min<int64_t>(src->m_mmap_num_bins, (e + bin_size - 1) / bin_size);
		if (sbin < ebin)
			src->m_ra_ranges.push_back({data + (uint64_t)sbin * sizeof(float), data + (uint64_t)ebin * sizeof(float)});
	}
}

void GenomeTrackFixedBin::ask_read_ahead(uint64_t &budget)
{
	GenomeTrackFixedBin *src = this;
	while (src->m_master_obj)
		src = src->m_master_obj;
	if (src->m_ra_ranges.empty())
		return;
	ReadAhead::ask(src->m_ra_ranges, src->m_mmap.data(), -1, src->m_ra_last, budget);
	src->m_ra_ranges.clear();
}

void GenomeTrackFixedBin::read_header_at_current_pos_(BufferedFile &bf)
{
	int32_t signature = 0;
	if (bf.read(&signature, sizeof(signature)) != sizeof(signature) || signature <= 0)
		TGLError<GenomeTrackFixedBin>("Invalid fixed-bin header in %s", bf.file_name().c_str());
	if (bf.read(&m_bin_size, sizeof(m_bin_size)) != sizeof(m_bin_size))
		TGLError<GenomeTrackFixedBin>("Invalid fixed-bin header in %s", bf.file_name().c_str());
}

void GenomeTrackFixedBin::init_read_metadata(const char *filename, int chromid, const ChromFiles *files)
{
	// Fast metadata-only path. Used by the create_expr_iterator validation
	// loop, which iterates every chromosome of every track but only consumes
	// get_bin_size() and get_num_samples(). The full init_read does an open +
	// mmap + madvise + close + munmap on every call; this version does at
	// most an open + read + close on the first chromosome of a track, then
	// just one hash lookup per subsequent chromosome (was a stat() per call;
	// get_track_index hits the process-static index cache).
	const std::string track_dir = GenomeTrack::get_track_dir(filename);

	if (get_track_index(track_dir)) {
		// Indexed path is rare for this caller; defer to the full init_read,
		// which already short-circuits via the persistent cache.
		init_read(filename, "rb", chromid, /* setup_mmap = */ false);
		return;
	}

	uint64_t total_bytes;
	if (files) {
		int64_t size = files->size(chromid);
		if (size < 0)
			TGLError<GenomeTrackFixedBin>("%s", strerror((int)-size));
		total_bytes = size;
	} else {
		struct stat file_st;
		if (stat(filename, &file_st) != 0)
			TGLError<GenomeTrackFixedBin>("%s", strerror(errno));
		total_bytes = file_st.st_size;
	}

	// bin_size is invariant across chromosomes of one track. Read it once;
	// reuse on subsequent chromosomes of the same gtrack_fbin instance.
	if (m_bin_size == 0) {
		BufferedFile bf;
		if (bf.open(filename, "rb"))
			TGLError<GenomeTrackFixedBin>("%s", strerror(errno));
		if (bf.read(&m_bin_size, sizeof(m_bin_size)) != sizeof(m_bin_size))
			TGLError<GenomeTrackFixedBin>("Invalid format of a dense track file %s", filename);
	}

	if (total_bytes < sizeof(m_bin_size))
		TGLError<GenomeTrackFixedBin>("Invalid format of a dense track file %s", filename);
	const uint64_t data_bytes = total_bytes - sizeof(m_bin_size);
	if (m_bin_size <= 0 || (data_bytes % sizeof(float)) != 0)
		TGLError<GenomeTrackFixedBin>("Invalid format of a dense track file %s", filename);

	m_num_samples = (int64_t)(data_bytes / sizeof(float));
	m_chromid = chromid;
}

void GenomeTrackFixedBin::init_read(const char *filename, const char *mode, int chromid, bool setup_mmap)
{
	// An indexed track whose track.idx another session replaced since this process cached it would
	// be read at the old offsets. The cached index is checked against the file once per track and
	// call, where the track's type is read (GenomeTrack::get_type); a size or signature error that is
	// still met (a track read without that, or replaced in between) has the read done once more
	// with the index as it is now and track.dat reopened (a handle or mapping kept open from before
	// may be the replaced file). An error with the current index is raised as it is.
	const std::string track_dir = GenomeTrack::get_track_dir(filename);
	try {
		init_read_once(filename, mode, chromid, setup_mmap);
	} catch (TGLException &) {
		if (!drop_stale_index(track_dir) && !m_dat_open && !m_mmap.is_open())
			throw;
		m_bfile.close();
		m_dat_open = false;
		m_mmap.close();
		m_mmap_path.clear();
		init_read_once(filename, mode, chromid, setup_mmap);
	}
}

void GenomeTrackFixedBin::init_read_once(const char *filename, const char *mode, int chromid, bool setup_mmap)
{
	m_base_offset = 0; // Reset for per-chromosome
	m_cur_coord = 0;
	uint64_t total_bytes = 0;
	m_cached_bin_idx = -1;
	m_cached_bin_val = numeric_limits<float>::quiet_NaN();
	m_cache_valid = false;
	m_sliding_sum = 0;
	m_sliding_sum_comp = 0;
	m_sliding_num_vs = 0;
	m_lse_sliding_valid = false;
	m_running_lse_initialized = false;
	m_sf_valid = false;
	m_sf_skip = 0;

	// Reset the mmap read window up front, BEFORE any early return. Otherwise a
	// reused object (indexed tracks keep one GenomeTrackFixedBin alive across all
	// chromosomes) that reads a non-empty chrom and then an empty/length-0 contig
	// would keep m_mmap_data / m_mmap_num_bins pointing at the previous chrom, and
	// read_next_bin/goto_bin (which bound on m_mmap_num_bins, not m_num_samples)
	// would return the previous chromosome's values instead of NA. Re-established
	// below for non-empty chromosomes.
	m_mmap_data = nullptr;
	m_mmap_num_bins = 0;
	m_cur_bin = 0;

	// Check for indexed format FIRST. get_track_index() hits the process-
	// static index cache (avoiding a stat() per chromosome transition on the
	// hot iterator path) and returns nullptr when the track has no index.
	const std::string track_dir = GenomeTrack::get_track_dir(filename);
	auto idx = get_track_index(track_dir);
	const std::string dat_path = track_dir + "/track.dat";

	if (idx) {
		// --- INDEXED PATH ---
		// track.dat stays mapped across the contigs of a track (below). The mapping then gives the
		// contig's header too, so a contig switch does not reopen the file to read 4 bytes. A mapping
		// exists only after a non-empty contig, so m_bin_size is set by then.
		const bool mapped = setup_mmap && strcmp(mode, "rb") == 0 && m_mmap.is_open() && m_mmap_path == dat_path;

		// Reopen file if: not open, path changed, or mode changed
		if (!mapped && (!m_dat_open || m_dat_path != dat_path || m_dat_mode != mode)) {
			m_bfile.close();
			if (m_bfile.open(dat_path.c_str(), mode))
				TGLError<GenomeTrackFixedBin>("Cannot open %s: %s", dat_path.c_str(), strerror(errno));
			m_dat_open = true;
			m_dat_path = dat_path;
			m_dat_mode = mode;
		}

		auto entry = idx->get_entry(chromid);
		if (!entry || entry->length == 0) {
			// Chromosome not in index or empty contig - treat as empty.
			// But still populate m_bin_size from the first non-empty entry,
			// otherwise gtrack.info on an indexed track whose probed chrom
			// has no data (e.g. produced by gtrack.copy with a destination
			// chrom that is not in the source's per-chrom file list) reports
			// bin_size = 0, and subsequent unguarded `/ m_bin_size` divisions
			// in the read paths (lines 236/249/402/450/652/663) trigger
			// SIGFPE.
			if (m_bin_size == 0) {
				for (const auto &e : idx->get_all_entries()) {
					if (e.length == 0) continue;
					if (m_bfile.seek(e.offset, SEEK_SET))
						TGLError<GenomeTrackFixedBin>("Failed to seek to offset %llu in %s",
							(unsigned long long)e.offset, dat_path.c_str());
					if (m_bfile.read(&m_bin_size, sizeof(m_bin_size)) != sizeof(m_bin_size))
						TGLError<GenomeTrackFixedBin>("Invalid fixed-bin header in %s", dat_path.c_str());
					break;
				}
				if (m_bin_size <= 0)
					TGLError<GenomeTrackFixedBin>("Dense track %s has no bin size: it was created without any chromosome", track_dir.c_str());
			}
			m_num_samples = 0;
			m_chromid = chromid;
			return;
		}

		if (entry->offset + entry->length > (mapped ? (uint64_t)m_mmap.size() : (uint64_t)m_bfile.file_size()))
			TGLError<GenomeTrackFixedBin>("Index entry of chromosome %d extends past the end of %s", chromid, dat_path.c_str());

		// For indexed format, read just bin_size (no signature)
		// The data was copied as-is from per-chromosome files which have: bin_size + values
		if (mapped) {
			if (entry->offset + sizeof(m_bin_size) > m_mmap.size())
				TGLError<GenomeTrackFixedBin>("Invalid fixed-bin header in %s", dat_path.c_str());
			memcpy(&m_bin_size, m_mmap.data() + entry->offset, sizeof(m_bin_size));
		} else {
			if (m_bfile.seek(entry->offset, SEEK_SET))
				TGLError<GenomeTrackFixedBin>("Failed to seek to offset %llu in %s",
					(unsigned long long)entry->offset, dat_path.c_str());
			if (m_bfile.read(&m_bin_size, sizeof(m_bin_size)) != sizeof(m_bin_size))
				TGLError<GenomeTrackFixedBin>("Invalid fixed-bin header in %s", dat_path.c_str());
		}

		m_base_offset = entry->offset; 
		total_bytes = entry->length;
	} else {
		// --- PER-CHROMOSOME PATH ---
		m_bfile.close();
		m_dat_open = false;

		if (m_bfile.open(filename, mode))
			TGLError<GenomeTrackFixedBin>("%s", strerror(errno));

		if (m_bfile.read(&m_bin_size, sizeof(m_bin_size)) != sizeof(m_bin_size)) {
			if (m_bfile.error())
				TGLError<GenomeTrackFixedBin>("Failed to read a dense track file %s: %s", filename, strerror(errno));
			TGLError<GenomeTrackFixedBin>("Invalid format of a dense track file %s", filename);
		}

		total_bytes = m_bfile.file_size();
	}

	// --- COMMON LOGIC ---
	const uint64_t header_size = sizeof(m_bin_size);
	if (total_bytes < header_size)
		TGLError<GenomeTrackFixedBin>("Invalid format of a dense track file %s", filename);
	const uint64_t data_bytes = total_bytes - header_size;

	if (m_bin_size <= 0 || (data_bytes % sizeof(float)) != 0)
		TGLError<GenomeTrackFixedBin>("Invalid format of a dense track file %s", filename);

	m_num_samples = (int64_t)(data_bytes / sizeof(float));
	m_chromid = chromid;

	// Set up mmap for read-only mode (naryn pattern)
	// For indexed format: reuse existing mmap if same file (avoid re-mmap per chromosome)
	// (m_mmap_data / m_mmap_num_bins / m_cur_bin were reset at the top of init_read.)
	if (setup_mmap && strcmp(mode, "rb") == 0 && m_num_samples > 0) {
		const std::string file_path = idx ? dat_path : std::string(filename);

		// Only re-mmap if file changed (indexed format reuses same track.dat)
		if (!m_mmap.is_open() || m_mmap_path != file_path) {
			m_mmap.close();
			m_mmap.open(file_path, true /* sequential */);
			m_mmap_path = file_path;
			m_ra_last = ReadAhead::Last();
		}

		if (m_mmap.is_open()) {
			const uint64_t data_offset = m_base_offset + sizeof(m_bin_size);
			if (data_offset + m_num_samples * sizeof(float) <= m_mmap.size()) {
				m_mmap_data = reinterpret_cast<const float *>(m_mmap.data() + data_offset);
				m_mmap_num_bins = m_num_samples;
			} else {
				m_mmap.close();  // file too small, fall back to BufferedFile
				m_mmap_path.clear();
			}
		}
	} else {
		// Write/update mode or empty: close any existing mmap
		if (m_mmap.is_open()) {
			m_mmap.close();
			m_mmap_path.clear();
		}
	}

	// When the mmap path is active, m_bfile is dead weight — read_next_bin
	// and read_bins_bulk both branch through m_mmap_data instead. Close it
	// so per-track FILE*s do not pile up across thousands of motif tracks
	// and overflow RLIMIT_NOFILE. On chrom transitions an indexed track
	// reads the header from the mapping; a per-chrom track reopens its file.
	if (m_mmap_data) {
		m_bfile.close();
		m_dat_open = false;
	}
}

void GenomeTrackFixedBin::init_write(const char *filename, unsigned bin_size, int chromid)
{
	m_num_samples = 0;
	m_cur_coord = 0;

	mode_t old_umask = umask(07);

	if (m_bfile.open(filename, "wb")) {
		umask(old_umask);
		TGLError<GenomeTrackFixedBin>("Opening a dense track file %s: %s", filename, strerror(errno));
	}

	umask(old_umask);

	m_bin_size = bin_size;
	if (m_bfile.write(&m_bin_size, sizeof(m_bin_size)) != sizeof(m_bin_size)) {
		if (m_bfile.error())
			TGLError<GenomeTrackFixedBin>("Failed to write a dense track file %s: %s", filename, strerror(errno));
		TGLError<GenomeTrackFixedBin>("Failed to write a dense track file %s", filename);
	}

	m_chromid = chromid;
}

void GenomeTrackFixedBin::pack_header(std::vector<char> &out, unsigned bin_size)
{
	// Must match init_write() above byte-for-byte. Currently a single
	// 4-byte `unsigned bin_size`. If the on-disk header ever grows, this
	// function and init_write() must change in lock-step.
	out.resize(sizeof(bin_size));
	std::memcpy(out.data(), &bin_size, sizeof(bin_size));
}
