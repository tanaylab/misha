/*
 * StreamPercentiler.h
 *
 *  Created on: Dec 8, 2011
 *      Author: hoichman
 */

#ifndef STREAMPERCENTILER_H_
#define STREAMPERCENTILER_H_

// StreamPercentiler returns the percentile of stream values.
// There is no real need to use StreamPercentiler if the number of values in the stream is small enough to fit the memory.
// Storing all the values in a vector, sorting them and then looking at index (=vector.size()*percentile) will have exactly the same effect.
//
// However things become trickier when the stream cannot fit into the physical memory.
//
// StreamPercentiler may calculate a percentile over the data that does not fit into the physical memory.
// This is done via random sampling of the data. StreamPercentiler also supports greater precision at the edges (i.e. close to 0 or to 1)
// where usually greater resolution is needed.
// The greater resolution at the edges is achieved by monitoring the N1 lowest and N2 highest values of the stream.
// During the construction of the object the user should supply the size of the buffer for random sampling as well as N1 and N2.

#include <cstdint>
#include <math.h>
#include <cmath>
#include "StreamSampler.h"

// Linear interpolation between two order statistics, as numpy's type-7 quantile.
// v1 * (1 - weight) + v2 * weight turns an infinite order statistic into NaN
// (inf * 0, or inf - inf), so the infinite cases are taken as their limits:
// equal values (both infinite included) give that value, a zero or one weight
// gives its own end, and an interpolation that touches an infinity gives it.
template <class T>
inline T quantile_interpolate(const T &v1, const T &v2, double weight)
{
	if (v1 == v2 || weight <= 0)
		return v1;
	if (weight >= 1)
		return v2;
	if (std::isinf((double)v1))
		return v1;
	if (std::isinf((double)v2))
		return v2;
	return (T)(v1 * (1 - weight) + v2 * weight);
}


template <class T>
class StreamPercentiler {
private:
	enum { LOWEST, HIGHEST, NUM_EXTREMES };

	// Comparator functors that preserve the original <= / >= semantics
	// while allowing the compiler to inline them in STL algorithm inner loops.
	struct MyLess    { bool operator()(const T &a, const T &b) const { return a <= b; } };
	struct MyGreater { bool operator()(const T &a, const T &b) const { return a >= b; } };

public:
	StreamPercentiler() { init(0, 0, 0, false); }
	StreamPercentiler(uint64_t rnd_sampling_buf_size, uint64_t lowest_vals_buf_size = 0, uint64_t highest_vals_buf_size = 0, bool do_reserve = false);

	void init(uint64_t rnd_sampling_buf_size, uint64_t lowest_vals_buf_size = 0, uint64_t highest_vals_buf_size = 0, bool do_reserve = false);
	void init_with_swap(uint64_t stream_size, vector<T> &samples, vector<T> &lowest_vals, vector<T> &highest_vals);

	void reset();

	uint64_t max_rnd_sampling_buf_size() const { return m_stream_sampler.max_reservoir_size(); }
	uint64_t cur_rnd_sampling_buf_size() const { return m_stream_sampler.cur_reservoir_size(); }
	uint64_t lowest_vals_buf_size() const { return m_extreme_vals_buf_size[LOWEST]; }
	uint64_t highest_vals_buf_size() const { return m_extreme_vals_buf_size[HIGHEST]; }

	const vector<T> &samples() const { return m_stream_sampler.samples(); }
	vector<T>       &samples_mutable() { return m_stream_sampler.samples(); }
	const vector<T> &lowest_vals() const { return m_extreme_vals[LOWEST]; }
	const vector<T> &highest_vals() const { return m_extreme_vals[HIGHEST]; }

	uint64_t add(const T &sample, double (*rnd_func)()); // adds a sample, returns the number of samples inserted so far

	uint64_t stream_size() const { return m_stream_sampler.stream_size(); }
	const T get_percentile(double percentile, bool &is_estimated);

private:
	StreamSampler<T> m_stream_sampler;
	uint64_t           m_extreme_vals_buf_size[NUM_EXTREMES];
	vector<T>        m_extreme_vals[NUM_EXTREMES];
	bool             m_stream_sealed;
	bool             m_heaps_activated;

	// Template helpers that let the compiler monomorphise STL calls per comparator.
	template <typename Compare>
	void init_heap_from_samples(int idx, Compare comp);

	template <typename Compare>
	void maintain_heap(int idx, const T &sample, Compare comp);
};


//------------------------------ IMPLEMENTATION ----------------------------------------

template <class T>
StreamPercentiler<T>::StreamPercentiler(uint64_t rnd_sampling_buf_size, uint64_t lowest_vals_buf_size, uint64_t highest_vals_buf_size, bool do_reserve)
{
	init(rnd_sampling_buf_size, lowest_vals_buf_size, highest_vals_buf_size, do_reserve);
}

template <class T>
void StreamPercentiler<T>::init(uint64_t rnd_sampling_buf_size, uint64_t lowest_vals_buf_size, uint64_t highest_vals_buf_size, bool do_reserve)
{
	m_stream_sampler.init(rnd_sampling_buf_size, do_reserve);
	m_extreme_vals_buf_size[LOWEST] = lowest_vals_buf_size;
	m_extreme_vals_buf_size[HIGHEST] = highest_vals_buf_size;

	if (do_reserve) {
		for (int i = 0; i < NUM_EXTREMES; ++i) {
			if (m_extreme_vals_buf_size[i])
				m_extreme_vals[i].reserve(m_extreme_vals_buf_size[i] + 1);
		}
	}

	reset();
}

template <class T>
void StreamPercentiler<T>::init_with_swap(uint64_t stream_size, vector<T> &samples, vector<T> &lowest_vals, vector<T> &highest_vals)
{
	sort(samples.begin(), samples.end());
	sort(lowest_vals.begin(), lowest_vals.end());
	sort(highest_vals.begin(), highest_vals.end());

	m_stream_sampler.init_with_swap(stream_size, samples);
	m_extreme_vals_buf_size[LOWEST] = lowest_vals.size();
	m_extreme_vals_buf_size[HIGHEST] = highest_vals.size();
	m_heaps_activated = !lowest_vals.empty() || !highest_vals.empty();
	m_extreme_vals[LOWEST].swap(lowest_vals);
	m_extreme_vals[HIGHEST].swap(highest_vals);
	m_stream_sealed = true;
}

template <class T>
void StreamPercentiler<T>::reset()
{
	m_stream_sampler.reset();
	m_extreme_vals[LOWEST].clear();
	m_extreme_vals[HIGHEST].clear();

	m_stream_sealed = false;
	m_heaps_activated = false;
}

template <class T>
template <typename Compare>
void StreamPercentiler<T>::init_heap_from_samples(int idx, Compare comp)
{
	if (!m_extreme_vals_buf_size[idx])
		return;

	if (m_extreme_vals_buf_size[idx] > m_stream_sampler.stream_size())
		m_extreme_vals[idx] = m_stream_sampler.samples();
	else {
		vector<T> &samples = m_stream_sampler.samples();

		m_extreme_vals[idx].reserve(m_extreme_vals_buf_size[idx] + 1);
		m_extreme_vals[idx].resize(m_extreme_vals_buf_size[idx]);

		// sort the first m_extreme_vals_buf_size[idx] elements, we can do it "in place" of stream_sampler buffer
		partial_sort(samples.begin(), samples.begin() + m_extreme_vals_buf_size[idx], samples.end(), comp);
		copy(samples.begin(), samples.begin() + m_extreme_vals_buf_size[idx], m_extreme_vals[idx].begin());
		make_heap(m_extreme_vals[idx].begin(), m_extreme_vals[idx].end(), comp);
	}
	m_heaps_activated = true;
}

template <class T>
template <typename Compare>
void StreamPercentiler<T>::maintain_heap(int idx, const T &sample, Compare comp)
{
	if (m_extreme_vals[idx].size() < m_extreme_vals_buf_size[idx] || comp(sample, m_extreme_vals[idx].front())) {
		m_extreme_vals[idx].push_back(sample);

		if (m_extreme_vals[idx].size() == m_extreme_vals_buf_size[idx])
			make_heap(m_extreme_vals[idx].begin(), m_extreme_vals[idx].end(), comp);
		else if (m_extreme_vals[idx].size() == m_extreme_vals_buf_size[idx] + 1) {
			push_heap(m_extreme_vals[idx].begin(), m_extreme_vals[idx].end(), comp);
			pop_heap(m_extreme_vals[idx].begin(), m_extreme_vals[idx].end(), comp);
			m_extreme_vals[idx].pop_back();
		}
	}
}

template <class T>
uint64_t StreamPercentiler<T>::add(const T &sample, double (*rnd_func)())
{
	m_stream_sealed = false;

	// the stream reached its limit and we need to add another element =>
	// it's time to create the heaps
	if (m_stream_sampler.stream_size() == m_stream_sampler.max_reservoir_size()) {
		init_heap_from_samples(LOWEST,  MyLess());
		init_heap_from_samples(HIGHEST, MyGreater());
	}

	uint64_t num_samples = m_stream_sampler.add(sample, rnd_func);

	if (m_heaps_activated) {
		maintain_heap(LOWEST,  sample, MyLess());
		maintain_heap(HIGHEST, sample, MyGreater());
	}

	return num_samples;
}

template <class T>
const T StreamPercentiler<T>::get_percentile(double percentile, bool &is_estimated)
{
	percentile = max(percentile, 0.);
	percentile = min(percentile, 1.);

	if (!m_stream_sealed) {
		vector<T> &samples = m_stream_sampler.samples();
		sort(samples.begin(), samples.end());

		// if stream size is smaller than the reservoir size, don't use the heaps
		if (m_stream_sampler.stream_size() > m_stream_sampler.max_reservoir_size()) {
			for (int i = 0; i < NUM_EXTREMES; ++i)
				sort(m_extreme_vals[i].begin(), m_extreme_vals[i].end());
		}

		m_stream_sealed = true;
	}

	if (m_stream_sampler.stream_size() <= m_stream_sampler.max_reservoir_size()) {
		double index = (m_stream_sampler.stream_size() - 1) * percentile;
		uint64_t index1 = (uint64_t)floor(index);
		uint64_t index2 = (uint64_t)ceil(index);
		double weight = index - index1;
		is_estimated = false;
		return quantile_interpolate(m_stream_sampler.samples()[index1], m_stream_sampler.samples()[index2], weight);
	}

	if (m_heaps_activated) {
		double index = (m_stream_sampler.stream_size() - 1) * percentile;
		uint64_t index1 = (uint64_t)floor(index);
		uint64_t index2 = (uint64_t)ceil(index);
		double weight = index - index1;
		T v1, v2;

		is_estimated = false;

		if (index1 < m_extreme_vals[LOWEST].size())
			v1 = m_extreme_vals[LOWEST][index1];
		else if (index1 >= m_stream_sampler.stream_size() - m_extreme_vals[HIGHEST].size())
			v1 = m_extreme_vals[HIGHEST][index1 - m_stream_sampler.stream_size() + m_extreme_vals[HIGHEST].size()];
		else {
			is_estimated = true;
			v1 = m_stream_sampler.samples()[(uint64_t)floor((m_stream_sampler.max_reservoir_size() - 1) * percentile)];
		}

		if (index2 < m_extreme_vals[LOWEST].size())
			v2 = m_extreme_vals[LOWEST][index2];
		else if (index2 >= m_stream_sampler.stream_size() - m_extreme_vals[HIGHEST].size())
			v2 = m_extreme_vals[HIGHEST][index2 - m_stream_sampler.stream_size() + m_extreme_vals[HIGHEST].size()];
		else {
			is_estimated = true;
			v2 = m_stream_sampler.samples()[(uint64_t)ceil((m_stream_sampler.max_reservoir_size() - 1) * percentile)];
		}

		return quantile_interpolate(v1, v2, weight);
	}

	double index = (m_stream_sampler.max_reservoir_size() - 1) * percentile;
	uint64_t index1 = (uint64_t)floor(index);
	uint64_t index2 = (uint64_t)ceil(index);
	double weight = index - index1;
	is_estimated = true;
	return quantile_interpolate(m_stream_sampler.samples()[index1], m_stream_sampler.samples()[index2], weight);
}

#endif /* STREAMPERCENTILER_H_ */
