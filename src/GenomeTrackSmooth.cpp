/*
 * GenomeTrackSmooth.cpp
 *
 *  Created on: May 16, 2010
 *      Author: hoichman
 */

#include <sys/stat.h>
#include <sys/types.h>

#include <cmath>
#include <stdio.h>

#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "rdbinterval.h"
#include "rdbutils.h"
#include "GenomeTrackFixedBin.h"
#include "TrackExpressionFixedBinIterator.h"
#include "TrackExpressionIterator.h"
#include "TrackExpressionScanner.h"

using namespace std;
using namespace rdb;

enum Smooth_type { LINEAR_RAMP, MEAN, NUM_SMOOTH_TYPES, INVALID_TYPE };

const char *SMOOTH_TYPE_NAMES[NUM_SMOOTH_TYPES] = { "LINEAR_RAMP", "MEAN" };

//---------------------------------- Smoother ----------------------------------

class Smoother {
protected:
	GenomeTrackFixedBin &m_gtrack;
	int m_sample_skip;
	bool m_smooth_nans;
	int m_counter;

	// An infinite value stays out of the running sums, where it would leave a NaN (inf - inf) behind:
	// they hold a 0 for it, with its weight, and the infinite values of the window are counted, and their signs summed.
	vector<signed char> m_inf_signs;   // of the samples of the window, by their index
	unsigned m_num_infs;
	int m_sum_inf_signs;

	// The new sample as the sums take it, which replaces the one at left_idx, the leftmost of the window
	double take_sample(double sample, unsigned left_idx)
	{
		return m_num_infs || std::isinf(sample) ? take_sample_infs(sample, left_idx) : sample;
	}

	// (apart, so that the scan of finite values stays as fast)
	double __attribute__((noinline)) take_sample_infs(double sample, unsigned left_idx)
	{
		signed char &sign = m_inf_signs[left_idx];
		if (sign) {
			--m_num_infs;
			m_sum_inf_signs -= sign;
		}
		sign = !std::isinf(sample) ? 0 : sample < 0 ? -1 : 1;
		if (!sign)
			return sample;
		++m_num_infs;
		m_sum_inf_signs += sign;
		return 0;
	}

	// The mean of the window, given that of its sums
	double window_mean(double mean) const
	{
		if (!m_num_infs)
			return mean;
		if ((unsigned)abs(m_sum_inf_signs) < m_num_infs)	// of both signs
			return numeric_limits<double>::quiet_NaN();
		return m_sum_inf_signs < 0 ? -numeric_limits<double>::infinity() : numeric_limits<double>::infinity();
	}

public:
	Smoother(GenomeTrackFixedBin &gtrack, int sample_skip, bool smooth_nans) : m_gtrack(gtrack), m_sample_skip(sample_skip), m_smooth_nans(smooth_nans), m_counter(0),
		m_num_infs(0), m_sum_inf_signs(0) {}
	virtual ~Smoother() {}

	virtual void set_next_sample(double sample) = 0;

	// Writes the samples that are right to the peak, after the last sample of a chromosome. (Not in the
	// destructor, which cannot report a failed write.)
	virtual void finish() = 0;
};


//---------------------------------- Linear_ramp_smoother ----------------------

class Linear_ramp_smoother : public Smoother {
	vector<double> m_vals;

	unsigned m_num_read_samples;
	unsigned m_num_samples;
	unsigned m_num_samples_aside;
	double   m_weight_thr;

	// left = samples left to the peak
	// right = peak sample + samples right to the peak
	unsigned m_left_nans;
	unsigned m_right_nans;
	double   m_left_weights_sum;
	double   m_right_weights_sum;
	double   m_left_vals_sum;
	double   m_right_vals_sum;
	double   m_left_weighted_vals_sum;
	double   m_right_weighted_vals_sum;

	unsigned m_left_idx;
	unsigned m_peak_idx;

public:
	Linear_ramp_smoother(GenomeTrackFixedBin &gtrack, unsigned wnd_size, double weight_thr, int sample_skip, bool smooth_nans, IntervUtils &iu);
	virtual void finish();

	virtual void set_next_sample(double sample);
};


Linear_ramp_smoother::Linear_ramp_smoother(GenomeTrackFixedBin &gtrack, unsigned wnd_size, double weight_thr, int sample_skip, bool smooth_nans, IntervUtils &iu) :
	Smoother(gtrack, sample_skip, smooth_nans)
{
	m_num_samples_aside = (unsigned)(0.5 * wnd_size / gtrack.get_bin_size() + 0.5);
	m_num_samples = 2 * m_num_samples_aside + 1;

	if (!m_num_samples_aside)
		verror("Smoothing window is narrow and does not cover any other values around the center");

	m_weight_thr = weight_thr * (m_num_samples_aside + 1);

	iu.verify_max_data_size(m_num_samples, "Smoothing window");
	m_vals.resize(m_num_samples, numeric_limits<double>::quiet_NaN());
	m_inf_signs.resize(m_num_samples, 0);

	m_left_nans = m_num_samples_aside;
	m_right_nans = m_num_samples_aside + 1;
	m_left_weights_sum = m_right_weights_sum = 0;
	m_left_vals_sum = m_right_vals_sum = 0;
	m_left_weighted_vals_sum = m_right_weighted_vals_sum = 0;

	m_left_idx = 0;
	m_peak_idx = m_left_idx + m_num_samples_aside;

	m_num_read_samples = 0;
}

void Linear_ramp_smoother::finish()
{
	for (unsigned i = 0; i <= m_num_samples_aside; ++i)
		set_next_sample(numeric_limits<double>::quiet_NaN());
}

void Linear_ramp_smoother::set_next_sample(double sample)
{
	if (m_num_read_samples > m_num_samples_aside) {
		float mean;
		double weight = m_left_weights_sum + m_right_weights_sum;

		if ((!m_smooth_nans && std::isnan(m_vals[m_peak_idx])) || !weight || weight < m_weight_thr)
			mean = numeric_limits<double>::quiet_NaN();
		else
			mean = window_mean((m_left_weighted_vals_sum + m_right_weighted_vals_sum) / weight);

		if (m_counter % m_sample_skip == 0)
    		m_gtrack.write_next_bin(mean);

		m_counter++;
	} else
		m_num_read_samples++;

	// shift all elements left to the peak one position left
	m_left_weights_sum -= m_num_samples_aside - m_left_nans;
	m_left_weighted_vals_sum -= m_left_vals_sum;

	// release the lefmost element
	if (std::isnan(m_vals[m_left_idx]))
		m_left_nans--;
	else
		m_left_vals_sum -= m_vals[m_left_idx];

	// shift the peak element left
	if (std::isnan(m_vals[m_peak_idx])) {
		m_left_nans++;
		m_right_nans--;
	}
	else {
		m_left_weights_sum += m_num_samples_aside;
		m_left_vals_sum += m_vals[m_peak_idx];
		m_left_weighted_vals_sum += m_vals[m_peak_idx] * m_num_samples_aside;

		m_right_weights_sum -= m_num_samples_aside + 1;
		m_right_vals_sum -= m_vals[m_peak_idx];
		m_right_weighted_vals_sum -= m_vals[m_peak_idx] * (m_num_samples_aside + 1);
	}

	// shift all elements right to the peak one position left
	m_right_weights_sum += m_num_samples_aside - m_right_nans;
	m_right_weighted_vals_sum += m_right_vals_sum;

	// add new element at the rightmost position
	sample = take_sample(sample, m_left_idx);
	if (std::isnan(sample))
		m_right_nans++;
	else {
		m_right_weights_sum++;
		m_right_vals_sum += sample;
		m_right_weighted_vals_sum += sample;
	}
	m_vals[m_left_idx] = sample;

	if (++m_left_idx >= m_num_samples) m_left_idx = 0;
	if (++m_peak_idx >= m_num_samples) m_peak_idx = 0;

	// over time the loss of precision in floating point operations is accumulated =>
	// recalculate all from scratch each 1/2 window size samples. m_counter counts
	// written samples only, so wait until the window is filled: recalculating on
	// every sample of the fill made each chromosome cost O(window^2).
	if (m_num_read_samples > m_num_samples_aside && m_counter % m_num_samples_aside == 0) {
		// m_left/right_weights_sum never lose precision since they are always updated with only integer values,
		// the rest should be recalculated
		double val;

		m_left_vals_sum = m_right_vals_sum = 0;
		m_left_weighted_vals_sum = m_right_weighted_vals_sum = 0;

		for (unsigned i = 1; i <= m_num_samples_aside; ++i) {
			// left of the peak
			val = m_vals[(m_peak_idx + m_num_samples - i) % m_num_samples];
			if (!std::isnan(val))
				m_left_vals_sum += val;
			m_left_weighted_vals_sum += m_left_vals_sum;

			// right of the peak
			val = m_vals[(m_peak_idx + i) % m_num_samples];
			if (!std::isnan(val))
				m_right_vals_sum += val;
			m_right_weighted_vals_sum += m_right_vals_sum;
		}

		// update the peak itself (it is counted at the right)
		val = m_vals[m_peak_idx];
		if (!std::isnan(val)) {
			m_right_weighted_vals_sum += val * (m_num_samples_aside + 1);
			m_right_vals_sum += val;
		}
	}
}


//---------------------------------- Mean_smoother ----------------------

class Mean_smoother : public Smoother {
	vector<double> m_vals;

	double   m_weight_thr;
	unsigned m_num_read_samples;
	unsigned m_num_samples;
	unsigned m_num_samples_aside;

	double   m_weights_sum;
	double   m_vals_sum;

	unsigned m_left_idx;
	unsigned m_peak_idx;

public:
	Mean_smoother(GenomeTrackFixedBin &gtrack, unsigned wnd_size, double weight_thr, int sample_skip, bool smooth_nans, IntervUtils &iu);
	virtual void finish();

	virtual void set_next_sample(double sample);
};


Mean_smoother::Mean_smoother(GenomeTrackFixedBin &gtrack, unsigned wnd_size, double weight_thr, int sample_skip, bool smooth_nans, IntervUtils &iu) :
	Smoother(gtrack, sample_skip, smooth_nans)
{
	m_weight_thr = weight_thr;
	m_num_samples_aside = (unsigned)(0.5 * wnd_size / gtrack.get_bin_size() + 0.5);
	m_num_samples = 2 * m_num_samples_aside + 1;

	if (!m_num_samples_aside)
		verror("Smoothing window is narrow and does not cover any other values around the center");

	iu.verify_max_data_size(m_num_samples, "Smoothing window");
	m_vals.resize(m_num_samples, numeric_limits<double>::quiet_NaN());
	m_inf_signs.resize(m_num_samples, 0);

	m_weights_sum = 0;
	m_vals_sum = 0;

	m_left_idx = 0;
	m_peak_idx = m_left_idx + m_num_samples_aside;

	m_num_read_samples = 0;
}

void Mean_smoother::finish()
{
	for (unsigned i = 0; i <= m_num_samples_aside; ++i)
		set_next_sample(numeric_limits<double>::quiet_NaN());
}

void Mean_smoother::set_next_sample(double sample)
{
	if (m_num_read_samples > m_num_samples_aside) {
		float mean = (!m_smooth_nans && std::isnan(m_vals[m_peak_idx])) || !m_weights_sum || m_weights_sum < m_weight_thr ? numeric_limits<double>::quiet_NaN() : window_mean(m_vals_sum / m_weights_sum);

		if (m_counter % m_sample_skip == 0)
    		m_gtrack.write_next_bin(mean);

		m_counter++;
	} else
		m_num_read_samples++;

	sample = take_sample(sample, m_left_idx);
	if (!std::isnan(m_vals[m_left_idx])) {
		m_weights_sum--;
		m_vals_sum -= m_vals[m_left_idx];
	}

	if (!std::isnan(sample)) {
		m_weights_sum++;
		m_vals_sum += sample;
	}

	m_vals[m_left_idx] = sample;

	if (++m_left_idx >= m_num_samples) m_left_idx = 0;
	if (++m_peak_idx >= m_num_samples) m_peak_idx = 0;

	// over time the loss of precision in floating point operations is accumulated =>
	// recalculate all from scratch each 1/2 window size samples. m_counter counts
	// written samples only, so wait until the window is filled: recalculating on
	// every sample of the fill made each chromosome cost O(window^2).
	if (m_num_read_samples > m_num_samples_aside && m_counter % m_num_samples_aside == 0) {
		m_vals_sum = 0;
		for (vector<double>::iterator i = m_vals.begin(); i != m_vals.end(); ++i) {
			if (!std::isnan(*i))
				m_vals_sum += *i;
		}
	}
}



//------------------------------------ gsmooth ----------------------------------

extern "C" {

SEXP gsmooth(SEXP _track, SEXP _expr, SEXP _winsize, SEXP _weight_thr, SEXP _smooth_nans, SEXP _type, SEXP _iterator_policy, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track) || Rf_length(_track) != 1)
			verror("Track argument is not a string");

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track expression argument is not a string");

		if (!is_num_vector(_winsize) || Rf_length(_winsize) != 1)
			verror("Winsize is not numeric");

		if (!is_num_vector(_weight_thr) || Rf_length(_weight_thr) != 1)
			verror("Weight threshold is not numeric");

		if (!is_true_or_false(_smooth_nans))
			verror("Smooth nans argument is not logical");

		if (!Rf_isString(_type) || Rf_length(_type) != 1)
			verror("Algorithm is not a string");

		const char *track = CHAR(STRING_ELT(_track, 0));
		double winsize = num_elt(_winsize, 0);
		double weight_thr = num_elt(_weight_thr, 0);
		bool smooth_nans = LOGICAL(_smooth_nans)[0];

		if (winsize < 0)
			verror ("Winsize cannot be a negative number");

		string type = CHAR(STRING_ELT(_type, 0));
		Smooth_type smooth_type = INVALID_TYPE;

		for (int i = 0; type[i]; ++i)
			type[i] = toupper(type[i]);

		for (int i = 0; i < NUM_SMOOTH_TYPES; ++i) {
			if (type == SMOOTH_TYPE_NAMES[i]) {
				smooth_type = (Smooth_type)i;
				break;
			}
		}

		if (smooth_type == INVALID_TYPE)
			verror("Unrecognized smoothing algorithm: %s\n", type.c_str());

		string dirname = create_track_dir(_envir, track);

		IntervUtils iu(_envir);
		int cur_scope_idx = -1;
		char filename[FILENAME_MAX];
		GenomeTrackFixedBin gtrack;
		GIntervals all_genome_intervs;
		iu.get_all_genome_intervs(all_genome_intervs);

		int num_kids = 0;

		if (iu.get_multitasking()) {
			num_kids = iu.prepare4multitasking(_expr, &all_genome_intervs, NULL, _iterator_policy);
			if (!num_kids)
				rreturn(R_NilValue);
		}

		// A single shard is the whole scope, so forking one kid buys no parallelism and
		// only costs a fork plus a wait: run it in this process instead.
		bool multitask = num_kids > 1;

		if (!multitask || iu.distribute_task(0, 0)) {  // worker process
			GIntervalsFetcher1D &scanner_intervals1d = multitask ? *iu.get_kid_intervals1d() : all_genome_intervs;
			unique_ptr<Smoother> smoother;

			// Constructed AFTER the fork: TrackExprScanner opens the genome sequence eagerly on an
			// indexed database, and forked processes share the file offset of an inherited
			// descriptor -- kids seeking concurrently would read each other's bytes.
			TrackExprScanner scanner(iu);

			scanner.begin(_expr, &scanner_intervals1d, NULL, _iterator_policy);

			if (scanner.get_iterator()->get_type() != TrackExpressionIteratorBase::FIXED_BIN)
				verror("gtrack.smooth() requires the iterator policy to be a fixed bin size.\n");

			unsigned bin_size = ((TrackExpressionFixedBinIterator *)scanner.get_iterator())->get_bin_size();

			for (; !scanner.isend(); scanner.next()) {
				if (cur_scope_idx != scanner.last_scope_idx()) {
					cur_scope_idx = scanner.last_scope_idx();

					// the previous chromosome's last bins, before gtrack.init_write() moves to the next one
					if (smoother)
						smoother->finish();

					snprintf(filename, sizeof(filename), "%s/%s", dirname.c_str(), iu.id2chrom(scanner.last_interval1d().chromid).c_str());
					gtrack.init_write(filename, bin_size, scanner.last_interval1d().chromid);

					if (smooth_type == LINEAR_RAMP)
						smoother.reset(new Linear_ramp_smoother(gtrack, (unsigned)winsize, weight_thr, 1, smooth_nans, iu));
					else if (smooth_type == MEAN)
						smoother.reset(new Mean_smoother(gtrack, (unsigned)winsize, weight_thr, 1, smooth_nans, iu));
				}

				smoother->set_next_sample(scanner.last_real(0));
			}

			if (smoother)
				smoother->finish();
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }

	rreturn(R_NilValue);
}

}
