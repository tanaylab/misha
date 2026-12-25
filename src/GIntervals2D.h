#ifndef _GINTERVALS2D_H_INCLUDED_
#define _GINTERVALS2D_H_INCLUDED_

#include <cstdint>
#include "GIntervalsFetcher2D.h"

//------------------------------------- GIntervals2D ---------------------------------------------
// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class GIntervals2D : public std::vector<GInterval2D>, public GIntervalsFetcher2D {
public:
	GIntervals2D() : std::vector<GInterval2D>(), GIntervalsFetcher2D(INTERVALS2D), m_cur_chromid1(-1), m_cur_chromid2(-1) {}
	GIntervals2D(size_type n) : std::vector<GInterval2D>(n), GIntervalsFetcher2D(INTERVALS2D), m_cur_chromid1(-1), m_cur_chromid2(-1) {}
	GIntervals2D(const std::vector<GInterval2D> &v) : std::vector<GInterval2D>(v), GIntervalsFetcher2D(INTERVALS2D), m_cur_chromid1(-1), m_cur_chromid2(-1) {}

	void clear();

	//-------------------------------- GIntervalsFetcher2D interface -----------------------------------

	virtual GIntervalsFetcher2D *create_masked_copy(const set<ChromPair> &chrompairs_mask) const;

	virtual void seal();

	virtual uint64_t size() const { return std::vector<GInterval2D>::size(); }

	virtual uint64_t size(int chromid1, int chromid2) const;

	virtual int num_chrom_pairs() const;

	virtual double surface() const;                           // complexity: O(n)
	virtual double surface(int chromid1, int chromid2) const; // complexity: O(n)

	virtual void begin_iter();

	// intervals are expected to be sorted by chromosome!
	virtual void begin_chrom_iter(int chromid1, int chromid2);

	virtual bool next();
	virtual bool next_in_chrom();

	virtual bool isend() const { return m_iinterval >= end(); }
	virtual bool isend_chrom() const;

	virtual const_iterator get_chrom_begin() const;
	virtual const_iterator get_chrom_end() const;

	// the next chromosome pair that appears among the intervals
	virtual bool get_next_chroms(int *chromid1, int *chromid2);

	virtual uint64_t iter_index() const { return m_iinterval - begin(); }

	virtual uint64_t iter_chrom_index() const { return m_iter_chrom_index; }

	virtual const GInterval2D &cur_interval() const { return *m_iinterval; }

	virtual void sort(Compare_t = compare_for_sort);

	virtual void verify_no_overlaps(const GenomeChromKey &chromkey, const char *error_prefix = "") const;

private:
	mutable const_iterator m_iinterval;
	uint64_t                 m_iter_chrom_index;
	int                    m_cur_chromid1;
	int                    m_cur_chromid2;

	// The chromosome pairs that appear among the intervals, sorted, each with the index of its first interval.
	// Only these: a genome of many contigs has more pairs than an int can index.
	mutable vector<std::pair<ChromPair, uint64_t>> m_pairs;

	void build_chrom_map() const;

	// The index in m_pairs of the first pair that is not before the given one, m_pairs.size() if there is none.
	size_t first_pair(const ChromPair &pair) const;
};


//------------------------------------- IMPLEMENTATION ------------------------------------------

inline void GIntervals2D::clear()
{
	std::vector<GInterval2D>::clear();
	seal();
}

inline GIntervalsFetcher2D *GIntervals2D::create_masked_copy(const set<ChromPair> &chrompairs_mask) const
{
	GIntervals2D *obj = new GIntervals2D();
	for (const_iterator iinterv = begin(); iinterv < end(); ++iinterv) {
		if (chrompairs_mask.find(ChromPair(iinterv->chromid1(), iinterv->chromid2())) != chrompairs_mask.end())
			obj->push_back(*iinterv);
	}
	obj->seal();
	return obj;
}

inline void GIntervals2D::seal()
{
	m_pairs.clear();
	m_iinterval = begin();
}

inline uint64_t GIntervals2D::size(int chromid1, int chromid2) const
{
	const ChromPair pair(chromid1, chromid2);
	size_t i = first_pair(pair);
	if (i == m_pairs.size() || !(m_pairs[i].first == pair))
		return 0;
	return (i + 1 < m_pairs.size() ? m_pairs[i + 1].second : size()) - m_pairs[i].second;
}

inline int GIntervals2D::num_chrom_pairs() const
{
	build_chrom_map();
	return m_pairs.size();
}

inline void GIntervals2D::begin_iter()
{
	m_cur_chromid1 = -1;
	m_cur_chromid2 = -1;
	m_iinterval = begin();
	m_iter_chrom_index = 0;
}

inline bool GIntervals2D::next()
{
	++m_iinterval;
	bool retv = isend();
	if (!retv && m_iinterval->is_same_chrom(*(m_iinterval - 1)))
		++m_iter_chrom_index;
	else
		m_iter_chrom_index = 0;
	return !retv;
}

inline bool GIntervals2D::next_in_chrom()
{
	if (!isend_chrom())
		++m_iinterval;
	return !isend_chrom();
}

inline bool GIntervals2D::isend_chrom() const
{
	return m_cur_chromid1 < 0 || m_cur_chromid2 < 0 || m_iinterval >= end() ||
		m_iinterval->chromid1() != m_cur_chromid1 || m_iinterval->chromid2() != m_cur_chromid2;
}

inline bool GIntervals2D::get_next_chroms(int *chromid1, int *chromid2)
{
	size_t i = first_pair(ChromPair(*chromid1, *chromid2 + 1));
	if (i == m_pairs.size())
		return false;
	*chromid1 = m_pairs[i].first.chromid1;
	*chromid2 = m_pairs[i].first.chromid2;
	return true;
}

inline size_t GIntervals2D::first_pair(const ChromPair &pair) const
{
	build_chrom_map();
	return lower_bound(m_pairs.begin(), m_pairs.end(), pair,
					   [](const std::pair<ChromPair, uint64_t> &p, const ChromPair &v) { return p.first < v; }) - m_pairs.begin();
}

inline void GIntervals2D::build_chrom_map() const
{
	if (m_pairs.empty() && size()) {
		for (const_iterator iinterv = begin(); iinterv != end(); ++iinterv) {
			const ChromPair pair(iinterv->chromid1(), iinterv->chromid2());
			if (!m_pairs.empty() && m_pairs.back().first == pair)
				continue;
			if (!m_pairs.empty() && pair < m_pairs.back().first) {
				m_pairs.clear();
				TGLError<GIntervals2D>(UNSORTED_INTERVALS, "Intervals are not sorted");
			}
			m_pairs.push_back(std::make_pair(pair, (uint64_t)(iinterv - begin())));
		}
	}
}

#endif

