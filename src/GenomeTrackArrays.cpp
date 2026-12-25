#include <cstdint>
#include <cmath>
#include <sys/stat.h>
#include <sys/types.h>

#include "GenomeTrackArrays.h"
#include "TrackIndex.h"

const char *GenomeTrackArrays::SLICE_FUNCTION_NAMES[GenomeTrackArrays::NUM_S_FUNCS] = { "avg", "min", "max", "stddev", "sum", "quantile" };
const int GenomeTrackArrays::RECORD_SIZE = 2 * sizeof(int64_t) + sizeof(long);

GenomeTrackArrays::GenomeTrackArrays() :
	GenomeTrack1D(ARRAYS),
	m_master_obj(NULL),
	m_last_array_vals_idx((uint64_t)-1),
	m_loaded(false),
	m_is_writing(false),
	m_slice_function(S_AVG),
	m_slice_percentile(0.5)
{
	m_dependent_objs.push_back(this);
}

void GenomeTrackArrays::set_master_obj(GenomeTrackArrays *master_obj)
{
	m_master_obj = master_obj;
	m_master_obj->m_dependent_objs.push_back(this);
}

void GenomeTrackArrays::init_read(const char *filename, int chromid)
{
	// A stale cached track.idx (another session replaced the track): as GenomeTrackSparse::init_read
	const std::string track_dir = GenomeTrack::get_track_dir(filename);
	try {
		init_read_once(filename, chromid);
	} catch (TGLException &) {
		if (m_master_obj || (!drop_stale_index(track_dir) && !m_dat_open))
			throw;
		m_bfile.close();
		m_dat_open = false;
		init_read_once(filename, chromid);
	}
}

void GenomeTrackArrays::init_read_once(const char *filename, int chromid)
{
	finish_writing();
	m_base_offset = 0;
	m_loaded = false;
	m_is_writing = false;
	m_intervals.clear();
	m_vals_pos.clear();
	// read_array_vals() caches by the interval's index within the chromosome: index 0 of the next
	// chromosome is a different record
	m_last_array_vals_idx = (uint64_t)-1;

	if (!m_master_obj) {
		// Check for indexed format FIRST. get_track_index() hits the process-
		// static index cache (avoiding a stat() per chromosome transition on
		// the hot iterator path) and returns nullptr when there is no index.
		const std::string track_dir = GenomeTrack::get_track_dir(filename);
		auto idx = get_track_index(track_dir);

		if (idx) {
			// --- INDEXED PATH ---
			const std::string dat_path  = track_dir + "/track.dat";

			// Reopen file if path or mode changed
			if (!m_dat_open || m_dat_path != dat_path || m_dat_mode != "rb") {
				m_bfile.close();
				if (m_bfile.open(dat_path.c_str(), "rb"))
					TGLError<GenomeTrackArrays>("Cannot open %s: %s", dat_path.c_str(), strerror(errno));
				m_dat_open = true;
				m_dat_path = dat_path;
				m_dat_mode = "rb";
			}

			auto entry = idx->get_entry(chromid);
			if (!entry || entry->length == 0) {
				// Chromosome not in index or empty contig - treat as empty
				m_chromid = chromid;
				return;
			}

			if (entry->offset + entry->length > (uint64_t)m_bfile.file_size())
				TGLError<GenomeTrackArrays>("Index entry of chromosome %d extends past the end of %s", chromid, dat_path.c_str());
			if (m_bfile.seek(entry->offset, SEEK_SET))
				TGLError<GenomeTrackArrays>("Failed to seek to offset %llu in %s",
					(unsigned long long)entry->offset, dat_path.c_str());

			// Read the format signature (similar to read_type)
			int32_t signature = 0;
			if (m_bfile.read(&signature, sizeof(signature)) != sizeof(signature))
				TGLError<GenomeTrackArrays>("Failed to read arrays track header in %s", dat_path.c_str());
			if (signature != GenomeTrack::FORMAT_SIGNATURES[ARRAYS])
				TGLError<GenomeTrackArrays>("Invalid arrays track header in %s", dat_path.c_str());

			m_base_offset = entry->offset; 
		} else {
			// --- PER-CHROMOSOME PATH ---
			m_bfile.close();
			m_dat_open = false;
			read_type(filename);
		}
	}

	m_chromid = chromid;
}

void GenomeTrackArrays::init_write(const char *filename, int chromid)
{
	finish_writing();
	m_bfile.close();
	m_loaded = false;
	m_is_writing = true;
	m_intervals.clear();
	m_vals_pos.clear();
	write_type(filename);

	m_intervals_pos = m_bfile.tell();
	if (m_bfile.write(&m_intervals_pos, sizeof(m_intervals_pos)) != sizeof(m_intervals_pos)) {
		if (m_bfile.error())
			TGLError<GenomeTrackArrays>("Failed to write %s track file %s: %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str(), strerror(errno));
		TGLError<GenomeTrackArrays>("Failed to write %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
	}

	m_chromid = chromid;
}

void GenomeTrackArrays::finish_writing()
{
	if (!m_is_writing) 
		return;

	m_is_writing = false;

	// write the position of intervals in the file
	if (m_bfile.seek(m_intervals_pos, SEEK_SET))
		fail_writing();
	m_intervals_pos = m_bfile.file_size();
	if (m_bfile.write(&m_intervals_pos, sizeof(m_intervals_pos)) != sizeof(m_intervals_pos))
		fail_writing();

	// write the number of intervals
	if (m_bfile.seek(m_intervals_pos, SEEK_SET))
		fail_writing();
	uint64_t num_intervals = m_intervals.size();
	if (m_bfile.write(&num_intervals, sizeof(num_intervals)) != sizeof(num_intervals))
		fail_writing();

	// write the intervals
	for (GIntervals::const_iterator iinterv = m_intervals.begin(); iinterv != m_intervals.end(); ++iinterv) {
		uint64_t size = 0;
		size += m_bfile.write(&iinterv->start, sizeof(iinterv->start));
		size += m_bfile.write(&iinterv->end, sizeof(iinterv->end));
		size += m_bfile.write(&m_vals_pos[iinterv - m_intervals.begin()], sizeof(m_vals_pos.front()));

		if ((int)size != RECORD_SIZE)
			fail_writing();
	}

	// Push the footer out of the stdio buffer so that a short write (ENOSPC,
	// EDQUOT) is reported here rather than swallowed by fclose() in the
	// destructor, where nothing can be thrown.
	if (m_bfile.flush())
		fail_writing();
}

void GenomeTrackArrays::fail_writing()
{
	if (m_bfile.error())
		TGLError<GenomeTrackArrays>("Failed to write %s track file %s: %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str(), strerror(errno));
	TGLError<GenomeTrackArrays>("Failed to write %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
}

void GenomeTrackArrays::read_intervals_map()
{
	if (m_loaded)
		return;

	if (m_master_obj) {
		m_intervals = m_master_obj->m_intervals;
		m_vals_pos = m_master_obj->m_vals_pos;
		m_intervals_pos = m_master_obj->m_intervals_pos;
	} else {
		// read intervals position in the file (intervals appear after the values)
		if (m_bfile.read(&m_intervals_pos, sizeof(m_intervals_pos)) != sizeof(m_intervals_pos)) {
			if (m_bfile.error())
				TGLError<GenomeTrackArrays>("Failed to read %s track file %s: %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str(), strerror(errno));
			TGLError<GenomeTrackArrays>("Invalid format of %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
		}

		// Adjust m_intervals_pos by base_offset for indexed format
		if (m_base_offset > 0) {
			m_intervals_pos += m_base_offset;
		}

		// read number of intervals
		if (m_bfile.seek(m_intervals_pos, SEEK_SET))
			TGLError<GenomeTrackArrays>("Failed to read %s track file %s: %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str(), strerror(errno));

		uint64_t num_intervals;
		if (m_bfile.read(&num_intervals, sizeof(num_intervals)) != sizeof(num_intervals)) {
			if (m_bfile.error())
				TGLError<GenomeTrackArrays>("Failed to read %s track file %s: %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str(), strerror(errno));
			TGLError<GenomeTrackArrays>("Invalid format of %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
		}

		// a damaged count is an error, not the size of an allocation
		if (num_intervals > (uint64_t)(m_bfile.file_size() - m_bfile.tell()) / (3 * sizeof(int64_t)))
			TGLError<GenomeTrackArrays>("Invalid format of %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());

		// read the intervals
		m_intervals.resize(num_intervals);
		m_vals_pos.resize(num_intervals);

		for (int64_t i = 0; i < (int64_t)num_intervals; ++i) {
			GInterval &interval = m_intervals[i];

			if (m_bfile.read(&interval.start, sizeof(int64_t)) != sizeof(int64_t) ||
				m_bfile.read(&interval.end, sizeof(int64_t)) != sizeof(int64_t) ||
				m_bfile.read(&m_vals_pos[i], sizeof(long)) != sizeof(long))
			{
				if (m_bfile.error())
					TGLError<GenomeTrackArrays>("Failed to read %s track file %s: %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str(), strerror(errno));
				TGLError<GenomeTrackArrays>("Invalid format of %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
			}

			// Adjust m_vals_pos by base_offset for indexed format
			if (m_base_offset > 0) {
				m_vals_pos[i] += m_base_offset;
			}

			interval.chromid = m_chromid;

			if (interval.start < 0 || interval.start >= interval.end || (i && interval.start < m_intervals[i - 1].end) ||
				m_vals_pos[i] < 0 || m_vals_pos[i] >= m_bfile.file_size() || (i && m_vals_pos[i - 1] >= m_vals_pos[i]))
				TGLError<GenomeTrackArrays>("Invalid format of %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
		}
	}

	m_icur_interval = m_intervals.begin();
	m_loaded = true;
}

void GenomeTrackArrays::read_interval(const GInterval &interval)
{
	if (m_master_obj) 
		return;

	for (vector<GenomeTrackArrays *>::iterator itrack = m_dependent_objs.begin(); itrack != m_dependent_objs.end(); ++itrack) {
		(*itrack)->m_last_avg = (*itrack)->m_last_nearest = (*itrack)->m_last_min = (*itrack)->m_last_max = (*itrack)->m_last_stddev = (*itrack)->m_last_sum = numeric_limits<float>::quiet_NaN();
		(*itrack)->m_last_size = (*itrack)->m_last_exists = 0;
		if ((*itrack)->has_function(MAX_POS))
			(*itrack)->m_last_max_pos = numeric_limits<double>::quiet_NaN();
		if ((*itrack)->has_function(MIN_POS))
			(*itrack)->m_last_min_pos = numeric_limits<double>::quiet_NaN();
		(*itrack)->m_last_lse = (*itrack)->m_last_first = (*itrack)->m_last_last = (*itrack)->m_last_sample = numeric_limits<float>::quiet_NaN();
		(*itrack)->m_last_first_pos = (*itrack)->m_last_last_pos = (*itrack)->m_last_sample_pos = numeric_limits<double>::quiet_NaN();
		(*itrack)->m_last_weighted_sum = numeric_limits<double>::quiet_NaN();

		if ((*itrack)->m_use_quantile && !(*itrack)->m_merging_parts)
			(*itrack)->m_sp.reset();
	}

	if (!m_loaded)
		read_intervals_map();

	if (m_intervals.empty())
		return;

	if (m_intervals.front().start >= interval.end) {
		for (vector<GenomeTrackArrays *>::iterator itrack = m_dependent_objs.begin(); itrack != m_dependent_objs.end(); ++itrack) {
			if ((*itrack)->has_function(NEAREST))
				(*itrack)->m_last_nearest = (*itrack)->get_sliced_val(0);
		}
		return;
	}

	if (m_intervals.back().end <= interval.start) {
		for (vector<GenomeTrackArrays *>::iterator itrack = m_dependent_objs.begin(); itrack != m_dependent_objs.end(); ++itrack) {
			if ((*itrack)->has_function(NEAREST))
				(*itrack)->m_last_nearest = (*itrack)->get_sliced_val(m_vals_pos.size() - 1);
		}
		return;
	}

	if (check_first_overlap(m_icur_interval, interval))
		calc_vals(interval);
	else if (m_icur_interval + 1 < m_intervals.end() && check_first_overlap(m_icur_interval + 1, interval)) {
		++m_icur_interval;
		calc_vals(interval);
	} else {
		// run the binary search
		GIntervals::const_iterator istart_interval = m_intervals.begin();
		GIntervals::const_iterator iend_interval = m_intervals.end();

		while (iend_interval - istart_interval > 1) {
			GIntervals::const_iterator imid_interval = istart_interval + (iend_interval - istart_interval) / 2;

			if (check_first_overlap(imid_interval, interval)) {
				m_icur_interval = imid_interval;
				calc_vals(interval);
				break;
			}

			// is mid_interval < interval?
			if (GIntervals::compare_by_start_coord(*imid_interval, interval))
				istart_interval = imid_interval;
			else
				iend_interval = imid_interval;
		}

		if (iend_interval - istart_interval == 1 && check_first_overlap(istart_interval, interval)) {
			m_icur_interval = istart_interval;
			calc_vals(interval);
		} else if (iend_interval - istart_interval == 1) {
			// no overlap: with one, nearest is the average, which calc_vals has set
			for (vector<GenomeTrackArrays *>::iterator itrack = m_dependent_objs.begin(); itrack != m_dependent_objs.end(); ++itrack) {
				if ((*itrack)->has_function(NEAREST))
					(*itrack)->m_last_nearest = iend_interval == m_intervals.end() || interval.dist2interv(*istart_interval) <= interval.dist2interv(*iend_interval) ?
						(*itrack)->get_sliced_val(istart_interval - m_intervals.begin()) : (*itrack)->get_sliced_val(iend_interval - m_intervals.begin());
			}
		}
	}
}

double GenomeTrackArrays::last_max_pos() const
{
	return m_last_max_pos;
}

double GenomeTrackArrays::last_min_pos() const
{
	return m_last_min_pos;
}

void GenomeTrackArrays::write_next_interval(const GInterval &interval, const ArrayVals::const_iterator &iarray_vals_begin, const ArrayVals::const_iterator &iarray_vals_end)
{
	if (iarray_vals_begin == iarray_vals_end) 
		return;

	// add the intervals to the array: intervals are written later in finish_writing()
	m_intervals.push_back(interval);
	m_vals_pos.push_back(m_bfile.tell());

	// write the values
	unsigned num_non_nan_vals = 0;
	for (ArrayVals::const_iterator iarray_val = iarray_vals_begin; iarray_val != iarray_vals_end; ++iarray_val) {
		if (!std::isnan(iarray_val->val))
			++num_non_nan_vals;
	}

	if (m_bfile.write(&num_non_nan_vals, sizeof(num_non_nan_vals)) != sizeof(num_non_nan_vals))
		fail_writing();

	for (ArrayVals::const_iterator iarray_val = iarray_vals_begin; iarray_val != iarray_vals_end; ++iarray_val) {
		if (!std::isnan(iarray_val->val)) {
			if (m_bfile.write(&iarray_val->val, sizeof(iarray_val->val)) != sizeof(iarray_val->val) ||
				m_bfile.write(&iarray_val->idx, sizeof(iarray_val->idx)) != sizeof(iarray_val->idx))
				fail_writing();
		}
	}

	if (m_bfile.error())
		fail_writing();
}

const GIntervals &GenomeTrackArrays::get_intervals()
{
	read_intervals_map();
	return m_intervals;
}

void GenomeTrackArrays::read_array_vals(uint64_t idx)
{
	if (m_last_array_vals_idx != idx) {
		m_last_array_vals_idx = idx;
		m_bfile.seek(m_vals_pos[idx], SEEK_SET);

		unsigned num_vals = 0;
		m_bfile.read(&num_vals, sizeof(num_vals));

		if (num_vals > (uint64_t)(m_bfile.file_size() - m_bfile.tell()) / sizeof(ArrayVal))
			TGLError<GenomeTrackArrays>("Invalid format of %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
		m_array_vals.resize(num_vals);

		if (num_vals > 0) {
			static_assert(sizeof(ArrayVal) == sizeof(float) + sizeof(unsigned),
						  "ArrayVal must be packed for bulk read");
			size_t total_bytes = num_vals * sizeof(ArrayVal);
			if (m_bfile.read(m_array_vals.data(), total_bytes) != total_bytes) {
				if (m_bfile.error())
					TGLError<GenomeTrackArrays>("Failed to read %s track file %s: %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str(), strerror(errno));
				TGLError<GenomeTrackArrays>("Invalid format of %s track file %s", TYPE_NAMES[ARRAYS], m_bfile.file_name().c_str());
			}
		}

		for (vector<GenomeTrackArrays *>::iterator itrack = m_dependent_objs.begin() + 1; itrack < m_dependent_objs.end(); ++itrack) 
			(*itrack)->m_array_vals = m_array_vals;
	}
}

void GenomeTrackArrays::get_sliced_vals(GIntervals::const_iterator iinterval, vector<float> &vals, unsigned numcols)
{
	if (m_master_obj)
		m_master_obj->read_array_vals(iinterval - m_intervals.begin());
	else 
		read_array_vals(iinterval - m_intervals.begin());

	vals.resize(0);

	if (m_slice.empty()) {
		vals.resize(numcols, numeric_limits<float>::quiet_NaN());
		for (ArrayVals::const_iterator iarray_val = m_array_vals.begin(); iarray_val != m_array_vals.end(); ++iarray_val) {
			if (iarray_val->idx >= numcols) 
				TGLError<GenomeTrackArrays>("Track file %s: value index %d exceeds total number of columns %d",
											m_bfile.file_name().c_str(), iarray_val->idx, numcols);
			vals[iarray_val->idx] = iarray_val->val;
		}
	} else {
		for (uint64_t islice = 0; islice < m_slice.size(); ++islice)
			vals.push_back(get_array_val(islice));
	}
}

float GenomeTrackArrays::get_sliced_val(uint64_t idx)
{
	if (m_master_obj)
		m_master_obj->read_array_vals(idx);
	else 
		read_array_vals(idx);

	// calculate sliced value for all available array values
	if (m_slice.empty()) {
		switch (m_slice_function) {
		case S_AVG:
			{
				double sum = 0;
				for (ArrayVals::const_iterator iarray_val = m_array_vals.begin(); iarray_val != m_array_vals.end(); ++iarray_val)
					sum += iarray_val->val;
				return sum / m_array_vals.size();
			}
		case S_MIN:
			{
				float s_min = numeric_limits<float>::max();
				for (ArrayVals::const_iterator iarray_val = m_array_vals.begin(); iarray_val != m_array_vals.end(); ++iarray_val)
					s_min = min(iarray_val->val, s_min);
				return s_min;
			}
		case S_MAX:
			{
				float s_max = -numeric_limits<float>::max();
				for (ArrayVals::const_iterator iarray_val = m_array_vals.begin(); iarray_val != m_array_vals.end(); ++iarray_val)
					s_max = max(iarray_val->val, s_max);
				return s_max;
			}
		case S_STDDEV:
			{ 
				// unbiased standard deviation, sqrt(sum((x-mean)^2) / (N-1)), from sums shifted by the
				// first value: sum(x^2) - N*mean^2 cancels when the variance is small relative to mean^2
				if (m_array_vals.size() <= 1) 
					return numeric_limits<float>::quiet_NaN();

				double shift = m_array_vals.front().val;
				double shifted_sum = 0;
				double shifted_sq_sum = 0;

				for (ArrayVals::const_iterator iarray_val = m_array_vals.begin(); iarray_val != m_array_vals.end(); ++iarray_val) {
					double d = iarray_val->val - shift;
					shifted_sum += d;
					shifted_sq_sum += d * d;
				}

				double N = m_array_vals.size();
				double sq_dev_sum = shifted_sq_sum - shifted_sum * shifted_sum / N;
				return sqrt(max(sq_dev_sum, 0.) / (N - 1));
			}
		case S_SUM:
			{
				double sum = 0;
				for (ArrayVals::const_iterator iarray_val = m_array_vals.begin(); iarray_val != m_array_vals.end(); ++iarray_val)
					sum += iarray_val->val;
				return sum;
			}
		case S_QUANTILE:
			{
				m_slice_sp.reset();
				for (ArrayVals::const_iterator iarray_val = m_array_vals.begin(); iarray_val != m_array_vals.end(); ++iarray_val)
					m_slice_sp.add(iarray_val->val, s_rnd_func);
				bool is_estimated;
				return m_slice_sp.get_percentile(m_slice_percentile, is_estimated);
			}
		default:
			TGLError<GenomeTrackArrays>("Unrecognized slice function");
		}
	}

	// calculate sliced value for specified array values
	switch (m_slice_function) {
	case S_AVG:
		{
			double sum = 0;
			double N = 0;
			for (uint64_t islice = 0; islice < m_slice.size(); ++islice) {
				float v = get_array_val(islice);
				if (!std::isnan(v)) {
					sum += v;
					++N;
				}
				if (m_array_hints[islice] >= m_array_vals.size())
					break;
			}
			return N ? sum / N : numeric_limits<float>::quiet_NaN();
		}
	case S_MIN:
		{
			float s_min = numeric_limits<float>::max();
			for (uint64_t islice = 0; islice < m_slice.size(); ++islice) {
				float v = get_array_val(islice);
				if (!std::isnan(v))
					s_min = min(v, s_min);
				if (m_array_hints[islice] >= m_array_vals.size())
					break;
			}
			return s_min == numeric_limits<float>::max() ? numeric_limits<float>::quiet_NaN() : s_min;
		}
	case S_MAX:
		{
			float s_max = -numeric_limits<float>::max();
			for (uint64_t islice = 0; islice < m_slice.size(); ++islice) {
				float v = get_array_val(islice);
				if (!std::isnan(v))
					s_max = max(v, s_max);
				if (m_array_hints[islice] >= m_array_vals.size())
					break;
			}
			return s_max == -numeric_limits<float>::max() ? numeric_limits<float>::quiet_NaN() : s_max;
		}
	case S_STDDEV:
		{ 
			// unbiased standard deviation, sqrt(sum((x-mean)^2) / (N-1)), from sums shifted by the
			// first value: sum(x^2) - N*mean^2 cancels when the variance is small relative to mean^2
			double shift = 0;
			double shifted_sum = 0;
			double shifted_sq_sum = 0;
			double N = 0;

			for (uint64_t islice = 0; islice < m_slice.size(); ++islice) {
				float v = get_array_val(islice);
				if (!std::isnan(v)) {
					if (!N)
						shift = v;
					++N;
					double d = v - shift;
					shifted_sum += d;
					shifted_sq_sum += d * d;
				}
				if (m_array_hints[islice] >= m_array_vals.size())
					break;
			}

			if (N <= 1) 
				return numeric_limits<float>::quiet_NaN();

			double sq_dev_sum = shifted_sq_sum - shifted_sum * shifted_sum / N;
			return sqrt(max(sq_dev_sum, 0.) / (N - 1));
		}
	case S_SUM:
		{
			double sum = 0;
			double N = 0;
			for (uint64_t islice = 0; islice < m_slice.size(); ++islice) {
				float v = get_array_val(islice);
				if (!std::isnan(v)) {
					sum += v;
					++N;
				}
				if (m_array_hints[islice] >= m_array_vals.size())
					break;
			}
			return N ? sum : numeric_limits<float>::quiet_NaN();
		}
	case S_QUANTILE:
		{
			m_slice_sp.reset();
			for (uint64_t islice = 0; islice < m_slice.size(); ++islice) {
				float v = get_array_val(islice);
				if (!std::isnan(v))
					m_slice_sp.add(v, s_rnd_func);
				if (m_array_hints[islice] >= m_array_vals.size())
					break;
			}

			if (m_slice_sp.stream_size()) {
				bool is_estimated;
				return m_slice_sp.get_percentile(m_slice_percentile, is_estimated);
			}

			return numeric_limits<float>::quiet_NaN();
		}
	default:
		TGLError<GenomeTrackArrays>("Unrecognized slice function");
	}

    return numeric_limits<float>::quiet_NaN();
}

