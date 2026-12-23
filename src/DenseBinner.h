#ifndef DENSEBINNER_H_
#define DENSEBINNER_H_

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "AggregationHelpers.h"
#include "GenomeTrackFixedBin.h"
#include "rdbprogress.h"
#include "rdbutils.h"

using namespace std;

//----------------------------------------------------------------------------
// DenseBinner turns the records of a chromosome into the bins of a dense track as they arrive, and writes
// the bins a batch at a time. The records must be inside the chromosome and sorted by start (then by end);
// they may overlap. A bin is aggregated from the values of the records that overlap it, in their order,
// NaN values left out; the bases that no record with a value covers are one more contribution, of defval,
// unless it is NaN or the aggregation is the count. A bin without a contribution is NaN (0 for the count).
//
// Held are the records that reach into the next bin and, for the median, the contributions to the
// current one.

class DenseBinner {
public:
	// With raw_nan a weighted mean that is NaN (of Inf and -Inf) is written with the sign it was
	// computed with, as gtrack.import of the formats other than BED always wrote it.
	DenseBinner(GenomeTrackFixedBin &track, uint64_t binsize, uint64_t chromsize, double defval, AggregationType agg,
	            bool raw_nan, rdb::Progress_reporter &progress) :
		m_track(track), m_binsize(binsize), m_chromsize(chromsize), m_defval(defval), m_agg(agg), m_raw_nan(raw_nan),
		m_progress(progress)
	{
		m_bins.reserve(BATCH_SIZE);
		begin_bin(0);
	}

	// Finds out whether the order of equal intervals (which are summed in the order they come in) can
	// change a bin: see order_matters()
	void check_order() { m_check_order = true; }

	void add(uint64_t start, uint64_t end, float v)
	{
		if (std::isnan(v))
			return;
		while (m_bin_end <= start)
			next_bin();
		if (m_check_order)
			check_equal_intervals(start, end, v);
		contribute(start, end, v);
		if (end > m_bin_end)
			m_carried.push_back(Carried{ end, v });
	}

	void finish()
	{
		while (m_bin_start < m_chromsize)
			next_bin();
		write();
	}

	// Whether the bins written so far might differ had equal intervals come in another order. False only if
	// they would not. For the sums, that is when the contributions to a bin are multiples of a power of 2
	// that is not too small for their sum to be exact in any order.
	bool order_matters() const { return m_order_matters; }

private:
	static const size_t BATCH_SIZE = 10000;

	// A record that ends past the current bin
	struct Carried {
		uint64_t end;
		float    v;
	};

	GenomeTrackFixedBin    &m_track;
	const uint64_t          m_binsize;
	const uint64_t          m_chromsize;
	const double            m_defval;
	const AggregationType   m_agg;
	const bool              m_raw_nan;
	rdb::Progress_reporter &m_progress;
	vector<float>           m_bins;
	vector<Carried>         m_carried;

	// The current bin, and what aggregate_values() (AggregationHelpers.h) would compute from its
	// contributions, by the same arithmetic, as they arrive
	uint64_t                m_bin_start;
	uint64_t                m_bin_end;
	uint64_t                m_covered;       // bases under at least one record
	uint64_t                m_covered_end;
	uint64_t                m_num_contribs;
	double                  m_sum;
	double                  m_weight;
	double                  m_extreme;
	vector<pair<double, double>> m_contribs;   // (value, overlap), for the median

	bool                    m_check_order{false};
	bool                    m_order_matters{false};
	uint64_t                m_equal_start{0};    // the last interval and its first value
	uint64_t                m_equal_end{0};
	float                   m_equal_v{0};
	bool                    m_zero_seen[2]{false, false};   // 0 and -0 among its values
	uint64_t                m_reordered_end{0};  // the end of the equal intervals of different values
	double                  m_abs_sum;
	int                     m_min_exp;
	bool                    m_finite;

	bool is_sum() const
	{
		return m_agg == AggregationType::WEIGHTED_MEAN || m_agg == AggregationType::WEIGHTED_SUM ||
			m_agg == AggregationType::COVERAGE;
	}

	void begin_bin(uint64_t start)
	{
		m_bin_start = start;
		m_bin_end = min(start + m_binsize, m_chromsize);
		m_covered = 0;
		m_covered_end = start;
		m_num_contribs = 0;
		m_sum = 0;
		m_weight = 0;
		m_extreme = 0;
		m_contribs.clear();
		m_abs_sum = 0;
		m_min_exp = INT_MAX;
		m_finite = true;
	}

	void contribute(uint64_t start, uint64_t end, float v)
	{
		uint64_t overlap_start = max(start, m_bin_start);
		uint64_t overlap_end = min(end, m_bin_end);

		add_contribution(v, overlap_end - overlap_start);
		// overlap_start does not decrease along the sorted records
		if (overlap_end > m_covered_end) {
			m_covered += overlap_end - max(overlap_start, m_covered_end);
			m_covered_end = overlap_end;
		}
	}

	void add_contribution(double v, uint64_t overlap_len)
	{
		double term = 0;

		++m_num_contribs;
		switch (m_agg) {
		case AggregationType::WEIGHTED_MEAN:
			term = v * (double)overlap_len;
			m_weight += (double)overlap_len;
			break;
		case AggregationType::WEIGHTED_SUM:
			term = v * (double)overlap_len;
			break;
		case AggregationType::COVERAGE:
			term = v * ((double)overlap_len / (double)(m_bin_end - m_bin_start));
			break;
		case AggregationType::MAX:
			m_extreme = m_num_contribs == 1 ? v : std::max(m_extreme, v);
			return;
		case AggregationType::MIN:
			m_extreme = m_num_contribs == 1 ? v : std::min(m_extreme, v);
			return;
		case AggregationType::WEIGHTED_MEDIAN:
			m_contribs.emplace_back(v, (double)overlap_len);
			return;
		default:
			return;
		}
		m_sum += term;
		if (m_check_order && term) {
			if (std::isfinite(term)) {
				int exp;
				int64_t mantissa = (int64_t)ldexp(frexp(fabs(term), &exp), 53);
				m_min_exp = min(m_min_exp, exp - 53 + __builtin_ctzll(mantissa));
				m_abs_sum += fabs(term);
			} else
				m_finite = false;
		}
	}

	double aggregate()
	{
		if (m_agg == AggregationType::COUNT)
			return (double)m_num_contribs;
		if (!m_num_contribs)
			return numeric_limits<double>::quiet_NaN();
		switch (m_agg) {
		case AggregationType::WEIGHTED_MEAN:
			return m_sum / m_weight;
		case AggregationType::WEIGHTED_SUM:
		case AggregationType::COVERAGE:
			return m_sum;
		case AggregationType::MAX:
		case AggregationType::MIN:
			return m_extreme;
		case AggregationType::WEIGHTED_MEDIAN: {
			// lower weighted median: the overlaps are whole numbers, so their sums do not depend on the order
			sort(m_contribs.begin(), m_contribs.end(),
			     [](const pair<double, double> &a, const pair<double, double> &b) { return a.first < b.first; });
			double total = 0;
			for (const auto &c : m_contribs)
				total += c.second;
			double half = total / 2.0;
			double acc = 0;
			for (const auto &c : m_contribs) {
				acc += c.second;
				if (acc >= half)
					return c.first;
			}
			return m_contribs.back().first;
		}
		default:
			return numeric_limits<double>::quiet_NaN();
		}
	}

	void next_bin()
	{
		uint64_t bin_len = m_bin_end - m_bin_start;

		if (m_check_order && is_sum() && m_bin_start < m_reordered_end && m_finite && m_min_exp != INT_MAX &&
		    m_abs_sum >= ldexp(1., m_min_exp + 52))
			m_order_matters = true;

		if (m_covered < bin_len && !std::isnan(m_defval) && m_agg != AggregationType::COUNT)
			add_contribution(m_defval, bin_len - m_covered);

		double v = aggregate();
		if (std::isnan(v) && !(m_raw_nan && m_agg == AggregationType::WEIGHTED_MEAN && m_num_contribs))
			m_bins.push_back(numeric_limits<float>::quiet_NaN());
		else
			m_bins.push_back((float)v);

		begin_bin(m_bin_start + m_binsize);

		if (m_bin_start < m_chromsize && !m_carried.empty()) {
			size_t num_carried = 0;
			for (const Carried rec : m_carried) {
				if (rec.end > m_bin_start) {
					contribute(m_bin_start, rec.end, rec.v);
					m_carried[num_carried++] = rec;
				}
			}
			m_carried.resize(num_carried);
		}

		if (m_bins.size() >= BATCH_SIZE) {
			write();
			m_progress.report(0);
			rdb::check_interrupt();
		}
	}

	void check_equal_intervals(uint64_t start, uint64_t end, float v)
	{
		if (start != m_equal_start || end != m_equal_end) {
			m_equal_start = start;
			m_equal_end = end;
			m_equal_v = v;
			m_zero_seen[0] = m_zero_seen[1] = false;
		}
		if (v == 0) {
			// max, min and the median return the first of 0 and -0; a sum of both is 0 in any order
			m_zero_seen[std::signbit(v)] = true;
			if (m_zero_seen[0] && m_zero_seen[1] && !is_sum())
				m_order_matters = true;
		}
		if (v != m_equal_v)
			m_reordered_end = max(m_reordered_end, end);
	}

	void write()
	{
		if (!m_bins.empty())
			m_track.write_next_bins(m_bins.data(), m_bins.size());
		m_bins.clear();
	}
};

#endif /* DENSEBINNER_H_ */
