/*
 * BinFinder.h
 *
 *  Created on: Dec 29, 2010
 *      Author: hoichman
 */

#ifndef BINFINDER_H_
#define BINFINDER_H_

#include <cmath>
#include <vector>

#include "TGLException.h"

// -------------------- BinFinder  -----------------------
// BinFinder is used to convert a value to bin given the division of break points.
// If the breaks are evenly spaced (see m_inv_binsize) the complexity is O(1), otherwise it is O(logN).
//
// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class BinFinder {
public:
	enum Errors { BAD_NUM_BREAKS, NOT_UNIQUE_BREAKS, UNSORTED_BREAKS, NAN_BREAKS };

	BinFinder() {}
	BinFinder(const std::vector<double> &breaks, bool include_lowest = false, bool right = true) { init(breaks, include_lowest, right); }
	BinFinder(const double *breaks, unsigned num_breaks, bool include_lowest = false, bool right = true) { init(breaks, num_breaks, include_lowest, right); }

	// Given x1, x2, x3, x4 as breaks the range is split to (x1,x2], (x2,x3], (x3,x4]
	// This is complient with R's "cut" function.
	// The breaks must be sorted and unique. There must be 2 or more breaks.
    // If right=false, then the break intervals are closed from the left: [x1,x2), [x2,x3), [x3,x4).
    // If include_lowest=true and right=true, then the first interval is closed from both sides: [x1,x2].
    // If include_lowest=true and right=false, then the last interval is closed from both sides: [x3,x4].
	void init(const std::vector<double> &breaks, bool include_lowest = false, bool right = true) { init(breaks.data(), (unsigned)breaks.size(), include_lowest, right); }
	void init(const double *breaks, unsigned num_breaks, bool include_lowest = false, bool right = true);

	// returns the bin or -1 if the value is out of range
	int val2bin(double val) const;

	const std::vector<double> &get_breaks() const { return m_breaks; }
	unsigned                   get_numbins() const { return m_breaks.size() - 1; }

private:
	std::vector<double> m_breaks;
	// (val - m_breaks[0]) * m_inv_binsize is the position of val among the breaks, and that of break i
	// is within 1/4 of i. 0 if the breaks are not evenly spaced.
	double              m_inv_binsize{0};
	bool                m_include_lowest{false};
    bool                m_right{true};
};


// -------------------- implementation  -----------------------

inline int BinFinder::val2bin(double val) const
{
    if (m_right) {
    	if (m_include_lowest && val == m_breaks.front())
    		return 0;

    	if (std::isnan(val) || val <= m_breaks.front() || val > m_breaks.back())
    		return -1;

    	if (m_inv_binsize) { // are we using the same bin size for all bins?
    		// The position is rounded, so a comparison with the nearest break decides.
    		int nearest = (int)((val - m_breaks.front()) * m_inv_binsize + 0.5);
    		return nearest - (val <= m_breaks[nearest]);
    	}

    	// perform binary search
    	unsigned start_bin = 0;
    	unsigned end_bin = get_numbins();

    	while (end_bin - start_bin > 1) {
    		unsigned middle_bin = (start_bin + end_bin) / 2;

    		if (val <= m_breaks[middle_bin])
    			end_bin = middle_bin;
    		else
    			start_bin = middle_bin;
    	}

    	return start_bin;
    }

    if (m_include_lowest && val == m_breaks.back())
        return m_breaks.size() - 2;

    if (std::isnan(val) || val < m_breaks.front() || val >= m_breaks.back())
        return -1;

    if (m_inv_binsize) { // are we using the same bin size for all bins?
        int nearest = (int)((val - m_breaks.front()) * m_inv_binsize + 0.5);
        return nearest - (val < m_breaks[nearest]);
    }

    // perform binary search
    unsigned start_bin = 0;
    unsigned end_bin = get_numbins();

    while (end_bin - start_bin > 1) {
        unsigned middle_bin = (start_bin + end_bin) / 2;

        if (val < m_breaks[middle_bin])
            end_bin = middle_bin;
        else
            start_bin = middle_bin;
    }

    return start_bin;
}

#endif /* BINFINDER_H_ */
