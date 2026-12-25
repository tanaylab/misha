/*
 * GenomeTrackSparse.h
 *
 *  Created on: May 24, 2011
 *      Author: hoichman
 */

#ifndef GENOMETRACKSPARSE_H_
#define GENOMETRACKSPARSE_H_

#include <cmath>
#include <limits>
#include <vector>
#include <string>

#include "GenomeTrack1D.h"
#include "GIntervals.h"

// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class GenomeTrackSparse : public GenomeTrack1D {
public:
	GenomeTrackSparse();

	virtual void read_interval(const GInterval &interval);
	virtual double last_max_pos() const;
	virtual double last_min_pos() const;
	void set_master_obj(GenomeTrackSparse *master_obj) { m_master_obj = master_obj; m_master_synced = false; }

	void init_read(const char *filename, int chromid);
	void init_write(const char *filename, int chromid);

	void write_next_interval(const GInterval &interval, float val);

	// Append the per-chrom on-disk header bytes for a sparse track to
	// `out`. Must match init_write()/write_type() byte-for-byte so the
	// streaming indexed-direct writer (GenomeTrackIndexedWriter) can
	// emit the same bytes the legacy per-chrom-then-pack flow would
	// have produced. Currently a 4-byte int32_t format signature
	// (FORMAT_SIGNATURES[SPARSE] = -1).
	static void pack_header(std::vector<char> &out);

	// Append a single sparse on-disk record (start, end, val) to `out`.
	// Must match write_next_interval() byte-for-byte. Currently
	// int64_t start + int64_t end + float val = 20 bytes.
	static void pack_record(std::vector<char> &out, int64_t start, int64_t end, float val);

	const GIntervals &get_intervals();

	virtual bool item_at(int, int64_t coord, int64_t &start, int64_t &end) {
		const GIntervals &intervs = get_intervals();
		return interval_at(intervs.begin(), intervs.end(), coord, start, end);
	}
	const vector<float> &get_vals();

protected:
	static const int RECORD_SIZE;

	void init_read_once(const char *filename, int chromid);

	GIntervals    m_intervals;
	vector<float> m_vals;
	bool          m_loaded;
	int64_t       m_num_records;
	GIntervals::const_iterator m_icur_interval;
	double        m_last_min_pos;
	GenomeTrackSparse *m_master_obj{NULL};
	bool          m_master_synced{false};
	std::vector<char> m_read_chunk;
	int           m_fast_path_mode{0}; // 0=unknown, 1=avg/nearest-only fast path, -1=generic path

	// State for indexed "smart handle"
	std::string m_dat_path;
	std::string m_dat_mode;
	bool        m_dat_open{false};

	void read_file_into_mem();
	void calc_vals(const GInterval &interval);
	void calc_vals_avg_nearest_only(const GInterval &interval);
	bool check_first_overlap(const GIntervals::const_iterator &iinterval1, const GInterval &interval2);
	bool uses_avg_nearest_fast_path();
	void sync_master_state_from_dependent();
	void copy_state_from_master();
	GenomeTrack1D &values_reader() override;

	// Helper to parse header at current file position
	void read_header_at_current_pos_(BufferedFile &bf);

	// On-disk record size constant (matches RECORD_SIZE)
	static constexpr size_t kSparseRecBytes = sizeof(int64_t) * 2 + sizeof(float);
};


//------------------------------------ IMPLEMENTATION --------------------------------

inline bool GenomeTrackSparse::check_first_overlap(const GIntervals::const_iterator &iinterval1, const GInterval &interval2)
{
	return iinterval1->do_overlap(interval2) && (iinterval1 == m_intervals.begin() || !(iinterval1 - 1)->do_overlap(interval2));
}

inline bool GenomeTrackSparse::uses_avg_nearest_fast_path()
{
	if (m_fast_path_mode == 1)
		return true;
	if (m_fast_path_mode == -1)
		return false;

	if (m_use_quantile)
		return (m_fast_path_mode = -1), false;

	bool has_avg_or_nearest = false;
	for (int i = 0; i < NUM_FUNCS; ++i) {
		if (!(m_func_mask & (1u << i)))
			continue;

		if (i == AVG || i == NEAREST)
			has_avg_or_nearest = true;
		else
			return (m_fast_path_mode = -1), false;
	}

	m_fast_path_mode = has_avg_or_nearest ? 1 : -1;
	return has_avg_or_nearest;
}

inline void GenomeTrackSparse::calc_vals_avg_nearest_only(const GInterval &interval)
{
	uint64_t num_vs = 0;
	double sum_accum = 0;

	size_t idx = (size_t)(m_icur_interval - m_intervals.begin());
	for (; idx < m_intervals.size(); ++idx) {
		const GInterval &cur = m_intervals[idx];
		if (!cur.do_overlap(interval))
			break;

		float v = m_vals[idx];
		if (!std::isnan(v)) {
			sum_accum += v;
			++num_vs;
		}
	}

	m_last_sum = (float)sum_accum;
	if (num_vs > 0)
		m_last_avg = m_last_nearest = (float)(sum_accum / num_vs);
	else
		m_last_avg = m_last_nearest = m_last_sum = numeric_limits<float>::quiet_NaN();
}

inline void GenomeTrackSparse::calc_vals(const GInterval &interval)
{
	uint64_t num_vs = 0;
	double stddev_mean = 0;
	double stddev_m2 = 0;
	double sum_accum = 0;
	double wsum_accum = 0;
	float v;

	// For sampling, collect all values/positions
	vector<float> all_values;
	vector<double> all_positions;
	if (has_function(SAMPLE) || has_function(SAMPLE_POS))
		all_values.reserve(100);
	if (has_function(SAMPLE_POS))
		all_positions.reserve(100);

	m_last_min = numeric_limits<float>::max();
	m_last_max = -numeric_limits<float>::max();
	if (has_function(MAX_POS))
		m_last_max_pos = numeric_limits<double>::quiet_NaN();
	if (has_function(MIN_POS))
		m_last_min_pos = numeric_limits<double>::quiet_NaN();
	if (has_function(LSE))
		m_last_lse = -numeric_limits<float>::infinity();

	for (GIntervals::const_iterator iinterv = m_icur_interval; iinterv != m_intervals.end(); ++iinterv) {
		if (!iinterv->do_overlap(interval))
			break;

		v = m_vals[iinterv - m_intervals.begin()];
		if (!std::isnan(v)) {
			sum_accum += v;
			if (has_function(WEIGHTED_SUM))
				wsum_accum += (double)v * (std::min(iinterv->end, interval.end) - std::max(iinterv->start, interval.start));
			if (v < m_last_min) {
				m_last_min = v;
				if (has_function(MIN_POS))
					m_last_min_pos = std::max(iinterv->start, interval.start);
			} else if (has_function(MIN_POS) && v == m_last_min) {
				if (std::isnan(m_last_min_pos) || std::max(iinterv->start, interval.start) < m_last_min_pos)
					m_last_min_pos = std::max(iinterv->start, interval.start);
			}
			if (v > m_last_max) {
				m_last_max = v;
				if (has_function(MAX_POS))
					m_last_max_pos = std::max(iinterv->start, interval.start);
			}

			++num_vs;
			if (has_function(STDDEV)) {
				const double delta = v - stddev_mean;
				stddev_mean += delta / static_cast<double>(num_vs);
				const double delta2 = v - stddev_mean;
				stddev_m2 += delta * delta2;
			}

			if (has_function(LSE))
				lse_accumulate(m_last_lse, v);

			if (m_use_quantile)
				m_sp.add(v, s_rnd_func);

			// New virtual track computations
			if (has_function(EXISTS))
				m_last_exists = 1;

			if (has_function(FIRST) && std::isnan(m_last_first))
				m_last_first = v;

			if (has_function(FIRST_POS) && std::isnan(m_last_first_pos))
				m_last_first_pos = std::max(iinterv->start, interval.start);

			if (has_function(LAST))
				m_last_last = v;

			if (has_function(LAST_POS))
				m_last_last_pos = std::max(iinterv->start, interval.start);

			if (has_function(SAMPLE))
				all_values.push_back(v);
			if (has_function(SAMPLE_POS))
				all_positions.push_back(std::max(iinterv->start, interval.start));
		}
	}

	// Finalize size
	if (has_function(SIZE))
		m_last_size = num_vs;

	// Sample from collected values
	if (has_function(SAMPLE) && !all_values.empty()) {
		int idx = (int)(s_rnd_func() * all_values.size());
		if (idx >= (int)all_values.size()) idx = (int)all_values.size() - 1;
		if (idx < 0) idx = 0;
		m_last_sample = all_values[idx];
	}

	if (has_function(SAMPLE_POS) && !all_positions.empty()) {
		int idx = (int)(s_rnd_func() * all_positions.size());
		if (idx >= (int)all_positions.size()) idx = (int)all_positions.size() - 1;
		if (idx < 0) idx = 0;
		m_last_sample_pos = all_positions[idx];
	}

	m_last_sum = (float)sum_accum;
	if (num_vs > 0)
		m_last_avg = m_last_nearest = (float)(sum_accum / num_vs);
	else {
		m_last_avg = m_last_nearest = m_last_min = m_last_max = m_last_sum = numeric_limits<float>::quiet_NaN();
		if (has_function(LSE))
			m_last_lse = numeric_limits<float>::quiet_NaN();
		if (has_function(MIN_POS))
			m_last_min_pos = numeric_limits<double>::quiet_NaN();
	}
	if (has_function(WEIGHTED_SUM))
		m_last_weighted_sum = num_vs > 0 ? wsum_accum : numeric_limits<double>::quiet_NaN();

	// Unbiased sample standard deviation via Welford's stable algorithm.
	if (has_function(STDDEV))
		m_last_stddev = num_vs > 1 ? sqrt(stddev_m2 / static_cast<double>(num_vs - 1)) : numeric_limits<float>::quiet_NaN();
}

// Creates the files of the chromosomes of a sparse track that have no intervals, on
// options(gtrack.create.threads) threads (GenomeTrackCreateSparse.cpp)
void create_empty_sparse_files(const std::vector<std::string> &paths);

#endif /* GENOMETRACKSPARSE_H_ */
