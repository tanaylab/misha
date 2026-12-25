/*
 * BinFinder.cpp
 *
 *  Created on: Dec 29, 2010
 *      Author: hoichman
 */

#include "BinFinder.h"

void BinFinder::init(const double *breaks, unsigned num_breaks, bool include_lowest, bool right)
{
	if (num_breaks < 2)
		TGLError<BinFinder>(BAD_NUM_BREAKS, "Invalid number of breaks %d", num_breaks);

	// NaN compares false with everything, so the checks below would let it through
	for (unsigned i = 0; i < num_breaks; ++i) {
		if (std::isnan(breaks[i]))
			TGLError<BinFinder>(NAN_BREAKS, "Breaks contain NA (break[%d])", i);
	}

	m_include_lowest = include_lowest;
    m_right = right;

	m_breaks.clear();
	m_breaks.reserve(num_breaks);
	m_breaks.push_back(breaks[0]);

	for (unsigned i = 1; i < num_breaks; ++i) {
		if (breaks[i] == breaks[i - 1])
			TGLError<BinFinder>(NOT_UNIQUE_BREAKS, "Breaks are not unique (break[%d]=break[%d]=%g)", i - 1, i, breaks[i]);

		if (breaks[i] < breaks[i - 1])
			TGLError<BinFinder>(UNSORTED_BREAKS, "Breaks are not sorted (break[%d]=%g, break[%d]=%g)", i - 1, breaks[i - 1], i, breaks[i]);

		m_breaks.push_back(breaks[i]);
	}

	// val2bin takes the break nearest to a value by arithmetic if that gives each break itself, with a
	// margin of 1/4 for the values between them. A NaN position (infinite breaks) fails the comparison.
	m_inv_binsize = (num_breaks - 1) / (breaks[num_breaks - 1] - breaks[0]);
	for (unsigned i = 0; i < num_breaks; ++i) {
		if (!(std::fabs((breaks[i] - breaks[0]) * m_inv_binsize - i) <= 0.25)) {
			m_inv_binsize = 0;
			break;
		}
	}
}
