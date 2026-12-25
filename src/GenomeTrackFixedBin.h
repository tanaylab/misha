/*
 * GenomeTrackFixedBin.h
 *
 *  Created on: May 15, 2011
 *      Author: hoichman
 */

#ifndef GENOMETRACKFIXEDBIN_H_
#define GENOMETRACKFIXEDBIN_H_

#include <cstdint>
#include <climits>
#include <cmath>
#include <cstring>
#include <cerrno>
#include <deque>
#include <limits>
#include <string>
#include <vector>

#include "GenomeTrack1D.h"
#include "MmapFile.h"
#include "ReadAhead.h"
#include "utils/RunningLogSumExp.h"

// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class GenomeTrackFixedBin : public GenomeTrack1D {
public:
	GenomeTrackFixedBin() : GenomeTrack1D(FIXED_BIN), m_bin_size(0), m_num_samples(0), m_cur_coord(0), m_last_min_pos(numeric_limits<double>::quiet_NaN()) {}

	void read_interval(const GInterval &interval) override;
	double last_max_pos() const override;
	double last_min_pos() const override;
	void set_master_obj(GenomeTrackFixedBin *master_obj) { m_master_obj = master_obj; m_master_synced = false; }

	void init_read(const char *filename, int chromid) { init_read(filename, "rb", chromid, true); }
	void init_write(const char *filename, unsigned bin_size, int chromid);

	void init_update(const char *filename, int chromid) { init_read(filename, "rb+", chromid, true); }

	// Pushes pending writes out of the 1 MiB stdio buffer and reports a short
	// write. Without this a full disk only surfaces at fclose() in the
	// destructor, where nothing can be thrown and the truncation is silent.
	void flush_writes()
	{
		if (m_bfile.opened() && m_bfile.flush())
			TGLError<GenomeTrackFixedBin>("Failed to write a dense track file %s: %s", m_bfile.file_name().c_str(), strerror(errno));
	}

	// Metadata-only init for callers that just need bin_size / num_samples
	// (e.g. the create_expr_iterator validation loop). Skips the mmap setup
	// and avoids re-reading the header on every chromosome of the same track —
	// bin_size is identical across chromosomes, so we cache it on the object
	// and only stat() subsequent files for size. With many tracks × many
	// chromosomes this dominated gextract setup time even after MAP_POPULATE
	// was removed.
	// files: the files of the track, which then give the size of the file (ChromFiles::size).
	void init_read_metadata(const char *filename, int chromid, const ChromFiles *files = NULL);

	// a dependent object reads through its master and has no bin size of its own
	unsigned get_bin_size() const { return m_master_obj ? m_master_obj->get_bin_size() : m_bin_size; }

	bool item_at(int chromid, int64_t coord, int64_t &start, int64_t &end) override {
		// a dependent object reads through its master and has no bin size of its own
		if (m_master_obj)
			return m_master_obj->item_at(chromid, coord, start, end);
		if (!m_bin_size)
			return false;
		start = coord - coord % m_bin_size;
		end = start + m_bin_size;
		return true;
	}
	int64_t  get_num_samples() const { return m_num_samples; }

	// Serialize the bytes that init_write() would write as the per-chrom
	// file header. Used by the streaming indexed writer to produce a
	// track.dat whose chunks are byte-identical to the corresponding
	// per-chrom files (so gtrack_pack_per_chrom_to_indexed output and
	// the direct-streaming output are bit-for-bit equal).
	//
	// Current header layout: a single 4-byte `unsigned bin_size`. No
	// signature or chromid is written for fixed-bin (the chromid lives
	// in the per-chrom filename for the per-chrom path, and in track.idx
	// for the indexed path). Keep this in sync with init_write().
	static void pack_header(std::vector<char> &out, unsigned bin_size);

	void goto_bin(uint64_t bin);

	bool read_next_bin(float &val);
	// Bulk read multiple bins into buffer, returns number of bins actually read
	int64_t read_bins_bulk(int64_t start_bin, int64_t num_bins, std::vector<float> &vals);
	// The bins read_bins_bulk would read, in place in the mapping: returns them and sets bins_read, or
	// returns nullptr when the track is not mapped. A stored inf is left as it is (read_bins_bulk gives NaN).
	const float *mapped_bins(int64_t start_bin, int64_t num_bins, int64_t &bins_read);
	// Adds the bins of these intervals of this chromosome, shifted by sshift and eshift and cut to
	// [0, chrom_size) as Iterator_modifier1D::transform shifts and cuts them, to what ask_read_ahead()
	// asks for. Nothing for a track that is not mapped. A dependent object adds to its master.
	void add_read_ahead(const GInterval *intervals, unsigned num_intervals, int64_t sshift, int64_t eshift,
	                    int64_t chrom_size);
	// Asks the kernel to read ahead the pages of all that was added since the last call (ReadAhead.h);
	// budget is lowered by the bytes asked for. Nothing when nothing was added.
	void ask_read_ahead(uint64_t &budget);
	void write_next_bin(float val);
	void write_next_bins(float *vals, uint64_t num_vals);

protected:
	unsigned  m_bin_size;
	int64_t   m_num_samples;
	int64_t   m_cur_coord;
	double    m_last_min_pos;
	int64_t   m_base_offset{0};
	int64_t   m_cached_bin_idx{-1};
	float     m_cached_bin_val{numeric_limits<float>::quiet_NaN()};
	bool      m_cache_valid{false};

	// State for indexed "smart handle"
	std::string m_dat_path;
	std::string m_dat_mode;
	bool        m_dat_open{false};

	void init_read(const char *filename, const char *mode, int chromid, bool setup_mmap = true);
	void init_read_once(const char *filename, const char *mode, int chromid, bool setup_mmap);

	// Helper to parse header at current file position
	void read_header_at_current_pos_(BufferedFile &bf);

	// Sliding window LSE state
	RunningLogSumExp m_running_lse;
	std::deque<float> m_lse_window_bins;
	int64_t m_lse_prev_sbin{-1};
	int64_t m_lse_prev_ebin{-1};
	double m_sliding_sum{0.0};
	double m_sliding_sum_comp{0.0};
	int64_t m_sliding_num_vs{0};
	bool m_lse_sliding_valid{false};
	bool m_running_lse_initialized{false};
	// The smallest and the largest exponent field of the values that entered the sliding sum since
	// it was last computed afresh, and whether every sum of them is exact (see slide_window)
	int m_sum_lo_exp{INT_MAX};
	int m_sum_hi_exp{INT_MIN};
	bool m_sum_exact{false};
	// read_interval_single_function() over a mapped track: the bins of the window of the last call
	// and what is kept of them for the next window when it continues that one (AVG and NEAREST:
	// the sum and the number of its values, and their exponent range once a window continued it;
	// MIN and MAX: the values that can still become the extreme, in bin order, once a window
	// continued it). m_sf_skip: windows left to compute afresh before the sum is slid again.
	bool m_sf_valid{false};
	int64_t m_sf_sbin{0};
	int64_t m_sf_ebin{0};
	double m_sf_sum{0};
	uint64_t m_sf_num{0};
	bool m_sf_range_known{false};
	int m_sf_lo_exp{INT_MAX};
	int m_sf_hi_exp{INT_MIN};
	int64_t m_sf_skip{0};
	bool m_sf_extremes_known{false};
	std::deque<std::pair<int64_t, float>> m_sf_extremes;
	int m_fast_path_mode{0}; // 0=unknown, 1=reducer-only fast path, 2=avg/nearest-only fast path, 3=single-function fast path, -1=generic path
	Functions m_single_func{AVG}; // used when m_fast_path_mode == 3
	uint32_t m_fast_reducer_bits{0};
	GenomeTrackFixedBin *m_master_obj{NULL};
	bool m_master_synced{false};

	// mmap-backed read path (naryn pattern): pointer dereference instead of fread
	MmapFile m_mmap;
	std::string m_mmap_path;  // track which file is mmap'd (avoid re-mmap on chrom switch)
	const float *m_mmap_data{nullptr};  // points to first bin value in mmap'd region
	int64_t m_mmap_num_bins{0};
	int64_t m_cur_bin{0};  // current bin index for mmap path
	// ask_read_ahead: what was asked for or skipped last in the mapping, and the ranges added for the
	// next call; both kept by the object that maps the file, the first for as long as it maps it
	ReadAhead::Last m_ra_last;
	std::vector<ReadAhead::Range> m_ra_ranges;

	// Scratch buffers reused across read_interval calls to avoid per-call heap allocation
	std::vector<float> m_scratch_all_values;
	std::vector<double> m_scratch_all_positions;
	std::vector<float> m_scratch_bin_vals;
	std::vector<float> m_scratch_wsum_vals;

	void read_interval_reducers_only(const GInterval &interval);
	void read_interval_avg_nearest_only(const GInterval &interval);
	void read_interval_single_function(const GInterval &interval);
	bool continues_single_window(const float *bin_vals, int64_t sbin, int64_t bins_read) const;
	bool slide_single_sum(const float *bin_vals, int64_t sbin, int64_t bins_read, double &sum, uint64_t &num_vs);
	bool slide_single_extreme(const float *bin_vals, int64_t sbin, int64_t bins_read, bool maximum, float &extreme);
	void keep_single_window(const float *bin_vals, int64_t sbin, int64_t bins_read);
	void read_interval_weighted_sum(const GInterval &interval);
	void sync_master_state_from_dependent();
	void copy_state_from_master();
	GenomeTrack1D &values_reader() override;
	void classify_fast_path_mode();
	void assign_single_bin_value(float value, double overlap_start);
	void assign_single_bin_missing();
	void reset_sliding_window_state();
	bool sliding_step(int64_t sbin, int64_t ebin, bool same_size, int64_t &drop, int64_t &add) const;
	bool slide_window(int64_t drop, int64_t add, bool need_lse, bool need_exact_sum);
	void start_sum_range() { m_sum_lo_exp = INT_MAX; m_sum_hi_exp = INT_MIN; }
	static bool add_to_exp_range(float v, int &lo_exp, int &hi_exp);
	static bool sums_exact(int lo_exp, int hi_exp, int64_t num_vals);
	static bool sum_is_lost(double sum, int hi_exp, int64_t num_vals);

	// Kahan compensated summation helpers for m_sliding_sum
	inline void kahan_add_to_sliding_sum(double value) {
		double y = value - m_sliding_sum_comp;
		double t = m_sliding_sum + y;
		m_sliding_sum_comp = (t - m_sliding_sum) - y;
		m_sliding_sum = t;
	}
	inline void kahan_sub_from_sliding_sum(double value) {
		kahan_add_to_sliding_sum(-value);
	}
};


//------------------------------ IMPLEMENTATION ------------------------------------

inline void GenomeTrackFixedBin::goto_bin(uint64_t bin)
{
	// Empty contig (e.g. a length-0 chrom in an indexed track.dat): there is no
	// data to position to. Skip the seek: for an indexed track m_bfile is the
	// shared track.dat and a seek would land in another chromosome's bytes; for a
	// per-chrom file it would seek past EOF and error. read_next_bin returns NA.
	if (m_num_samples == 0) {
		m_cur_bin = bin;
		m_cur_coord = bin * m_bin_size;
		return;
	}

	if (m_mmap_data) {
		m_cur_bin = bin;
	} else {
		if (m_bfile.seek((long)(m_base_offset + sizeof(m_bin_size) + (uint64_t)bin * sizeof(float)), SEEK_SET))
			TGLError<GenomeTrackFixedBin>("Failed to seek a dense track file %s: %s", m_bfile.file_name().c_str(), strerror(errno));
	}
	m_cur_coord = bin * m_bin_size;
}


inline const float *GenomeTrackFixedBin::mapped_bins(int64_t start_bin, int64_t num_bins, int64_t &bins_read)
{
	if (m_master_obj)
		return m_master_obj->mapped_bins(start_bin, num_bins, bins_read);
	if (!m_mmap_data)
		return nullptr;

	// clamped to the samples, and the cursor moved, as read_bins_bulk does
	bins_read = num_bins < m_num_samples - start_bin ? num_bins : m_num_samples - start_bin;
	if (bins_read <= 0) {
		bins_read = 0;
		return m_mmap_data;
	}
	m_cur_bin = start_bin + bins_read;
	m_cur_coord = m_cur_bin * m_bin_size;
	return m_mmap_data + start_bin;
}

inline bool GenomeTrackFixedBin::read_next_bin(float &val)
{
	// Empty contig: no data, so every read is "missing" (NA). This also stops the
	// bfile fallback from reading a neighbouring chromosome's bytes out of a shared
	// indexed track.dat (read_bins_bulk already clamps on m_num_samples). One extra
	// already-hot comparison; negligible on the non-empty path.
	if (m_num_samples == 0)
		return false;

	if (m_mmap_data) {
		if (m_cur_bin >= m_mmap_num_bins)
			return false;
		val = m_mmap_data[m_cur_bin++];
		if (isinf(val))
			val = numeric_limits<float>::quiet_NaN();
		m_cur_coord += m_bin_size;
		return true;
	}

	if (m_bfile.read(&val, sizeof(val)) != sizeof(val)) {
		if (m_bfile.error())
			TGLError<GenomeTrackFixedBin>("Failed to read a dense track file %s: %s", m_bfile.file_name().c_str(), strerror(errno));
		return false;
	}

	if (isinf(val))
		val = numeric_limits<float>::quiet_NaN();

	m_cur_coord += m_bin_size;
	return true;
}

inline void GenomeTrackFixedBin::write_next_bin(float val)
{
	if (m_bfile.write(&val, sizeof(val)) != sizeof(val)) {
		if (m_bfile.error())
			TGLError<GenomeTrackFixedBin>("Failed to write a dense track file %s: %s", m_bfile.file_name().c_str(), strerror(errno));
		TGLError<GenomeTrackFixedBin>("Failed to write a dense track file %s", m_bfile.file_name().c_str());
	}
	m_num_samples++;
	m_cur_coord += m_bin_size;
}

inline void GenomeTrackFixedBin::write_next_bins(float *vals, uint64_t num_vals)
{
	uint64_t size = sizeof(vals[0]) * num_vals;
	if (m_bfile.write(vals, size) != size) {
		if (m_bfile.error())
			TGLError<GenomeTrackFixedBin>("Failed to write a dense track file %s: %s", m_bfile.file_name().c_str(), strerror(errno));
		TGLError<GenomeTrackFixedBin>("Failed to write a dense track file %s", m_bfile.file_name().c_str());
	}
	m_num_samples += num_vals;
	m_cur_coord += m_bin_size * num_vals;
}

#endif /* GENOMETRACKFIXEDBIN_H_ */
