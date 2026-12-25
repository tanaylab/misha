/*
 * GenomeTrack2D.h
 *
 *  Created on: Jan 12, 2012
 *      Author: hoichman
 */

#ifndef GENOMETRACK2D_H_
#define GENOMETRACK2D_H_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <utility>

#include "BufferedFile.h"
#include "DiagonalBand.h"
#include "Rectangle.h"
#include "StreamPercentiler.h"

#include "GenomeTrack.h"
#include "GInterval2D.h"

using namespace std;

// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class GenomeTrack2D : public GenomeTrack {
public:
	// EXISTS and the functions after it are those of the objects: they count each object that intersects the interval
	// once, whatever part of it does, objects whose value is NaN included
	enum Functions { WEIGHTED_SUM, OCCUPIED_AREA, AVG, MIN, MAX, EXISTS, SIZE, FIRST, LAST, SAMPLE, NUM_FUNCS };

	GenomeTrack2D();

	virtual ~GenomeTrack2D() {}

	virtual void init_read(const char *filename, int chromid1, int chromid2);
	virtual void init_write(const char *filename, int chromid1, int chromid2);

	pair<int, int> get_chrom_ids() const { return pair<int, int>(m_chromid1, m_chromid2); }

	virtual void read_interval(const Rectangle &rectangle, const DiagonalBand &band) = 0;

	virtual bool begin_interval() = 0;

	// Iterates the objects of the pair that can intersect intervals lying inside box, in the order in which
	// begin_interval() gives them, reading only the part of the quad tree around box. Objects that do not
	// intersect box may be given too.
	virtual bool begin_interval(const Rectangle &box) = 0;

	// Iterates the objects of the pair that intersect the cells of the scope intervals that lie in the band (of an
	// empty area for none), in the order in which begin_interval() gives them, reading only the leaves of the quad
	// tree that hold them. Objects that do not intersect these cells may be given too.
	virtual bool begin_interval(const Rectangles &scope, const DiagonalBand &band);

	// The index of the scope interval of begin_interval(scope, band) that contains the object of cur_interval(), and
	// whether the band contains the object or there is no band, if they are known without looking at the scope:
	// that interval is then the only one of the scope that intersects the object. False otherwise.
	virtual bool cur_scope(uint64_t &idx, bool &in_band) { return false; }

	virtual bool next_interval() = 0;
	virtual bool is_end_interval() = 0;

	// Test-only: true makes begin_interval(box) iterate all the objects of the pair, and cur_object() return
	// false, so that every value comes from a query of the quad tree. Returns the previous setting.
	static bool set_whole_pair(bool whole_pair) { swap(s_whole_pair, whole_pair); return whole_pair; }

	const GInterval2D &cur_interval() const { return m_interval; }

	// The value of the object of cur_interval() and the arena of the leaf it was read from, if the object lies
	// inside that arena and no other object of the pair intersects it. False otherwise, and for the tracks
	// whose objects do not hold their values (computed tracks).
	virtual bool cur_object(float &val, Rectangle &leaf) { return false; }

	// Sets what read_interval(rectangle, band) reads when rectangle is a part of an object that cur_object()
	// gave, of value val, other than its whole leaf, without a query of the quad tree. Returns false, and
	// sets nothing, if the functions of the track need the query.
	virtual bool read_object(const Rectangle &rectangle, const DiagonalBand &band, float val) { return false; }

	void register_function(Functions func) { m_func_mask |= (1u << func); }
	bool has_function(Functions func) const { return (m_func_mask & (1u << func)) != 0; }

	// Quantiles of the values of the objects, each object once. Beyond rnd_sampling_buf_size values they are estimated
	// from a random sample of that size, as those of GenomeTrack1D.
	void register_quantile(uint64_t rnd_sampling_buf_size, uint64_t lowest_vals_buf_size, uint64_t highest_vals_buf_size) {
		m_sp.init(rnd_sampling_buf_size, lowest_vals_buf_size, highest_vals_buf_size);
		m_use_quantile = true;
	}

	float last_weighted_sum() const { return m_last_weighted_sum; }
	float last_occupied_area() const { return m_last_occupied_area; }
	float last_avg() const { return m_last_avg; }
	float last_min() const { return m_last_min; }
	float last_max() const { return m_last_max; }
	bool last_exists() const { return m_last_size > 0; }
	uint64_t last_size() const { return m_last_size; }
	float last_first() const { return m_last_first; }
	float last_last() const { return m_last_last; }
	float last_sample() const { return m_last_sample; }

	float last_quantile(double percentile) {
		bool is_estimated;
		return m_sp.stream_size() ? m_sp.get_percentile(percentile, is_estimated) : numeric_limits<float>::quiet_NaN();
	}

	const std::string &file_name() const { return m_bfile.file_name(); }

	// Returns true if the current chromosome pair has data available.
	// In indexed mode, m_bfile may stay open even for empty pairs,
	// so opened() alone is not sufficient.
	bool has_data_for_pair() const { return m_pair_has_data; }

protected:
	static bool  s_whole_pair;

	void init_read_once(const char *filename, int chromid1, int chromid2);

	uint32_t     m_func_mask{0};
	int          m_chromid1;
	int          m_chromid2;
	bool         m_loaded;

	int64_t      m_last_occupied_area;
	double       m_last_weighted_sum;
	float        m_last_avg;   // over the area that has a value: unlike m_last_occupied_area, without NaN-valued objects
	float        m_last_min;
	float        m_last_max;

	uint64_t     m_last_size{0};   // the objects read: 1 is enough if only EXISTS and FIRST are registered
	float        m_last_first{numeric_limits<float>::quiet_NaN()};
	float        m_last_last{numeric_limits<float>::quiet_NaN()};
	float        m_last_sample{numeric_limits<float>::quiet_NaN()};

	StreamPercentiler<float> m_sp;
	bool         m_use_quantile{false};

	GInterval2D  m_interval;

	// State for indexed "smart handle"
	std::string m_dat_path;
	bool        m_dat_open{false};
	bool        m_pair_has_data{false};  // true if current pair has data (replaces opened() check for 2D)
	int64_t     m_base_offset_2d{0};     // base offset for quad tree in indexed format

	bool has_object_functions() const { return m_use_quantile || (m_func_mask >> EXISTS) != 0; }
	bool has_only_object_functions() const { return has_object_functions() && !(m_func_mask & ((1u << EXISTS) - 1)); }

	// Computes the functions of the objects that intersect rect; qtree is NULL if the pair has no data
	template <class QTree>
	void read_objects(QTree *qtree, const Rectangle &rect, const DiagonalBand &band);

	// Implements begin_interval(box) for the iterator of a quad tree.
	//
	// The order is that of begin(): StatQuadTree and StatQuadTreeCachedSerializer split the arena of a node into quads
	// that partition it and store an object, under one id, in exactly the leaves whose arenas it intersects. An iterator
	// returns an object at the first leaf it visits that holds it, and an iterator with a query visits a subsequence of
	// the leaves. So the query must reach
	//   1. every object O that intersects an interval S inside box. The box lies in the root arena, so the leaf that
	//      holds a common cell of O and S holds O, and it intersects box.
	//   2. the first leaf of each such O. It intersects O, but maybe not box. Hence the query is box widened to the
	//      objects that intersect it. A point intersects one leaf only: for points, the query is box itself.
	// If box is not inside the root arena (the track was written for other chromosome sizes), all the objects are iterated.
	template <class QTree>
	bool begin_box(QTree &qtree, typename QTree::Iterator &iqtree, const Rectangle &box) const;

	GenomeTrack2D(Type type) : GenomeTrack(type), m_loaded(false), m_dat_open(false), m_pair_has_data(false), m_base_offset_2d(0) {}
};

template <class QTree>
void GenomeTrack2D::read_objects(QTree *qtree, const Rectangle &rect, const DiagonalBand &band)
{
	m_last_size = 0;
	m_last_first = m_last_last = m_last_sample = numeric_limits<float>::quiet_NaN();
	m_sp.reset();

	if (!qtree)
		return;

	const DiagonalBand *pband = band.is_non_empty_area() ? &band : NULL;
	const bool read_all = has_function(SIZE) || has_function(LAST) || has_function(SAMPLE) || m_use_quantile;

	qtree->for_each_object(rect, pband, [&](float val) {
		if (!m_last_size++)
			m_last_first = val;
		m_last_last = val;
		if (m_use_quantile && !std::isnan(val))
			m_sp.add(val, s_rnd_func);
		return read_all;
	});

	// the drawn object is reached by a second pass, so that the values need not be kept in memory
	if (has_function(SAMPLE) && m_last_size) {
		uint64_t skip = min((uint64_t)(s_rnd_func() * m_last_size), m_last_size - 1);
		qtree->for_each_object(rect, pband, [&](float val) {
			m_last_sample = val;
			return skip-- > 0;
		});
	}
}

inline bool GenomeTrack2D::begin_interval(const Rectangles &scope, const DiagonalBand &)
{
	Rectangle box(numeric_limits<int64_t>::max(), numeric_limits<int64_t>::max(), 0, 0);

	for (Rectangles::const_iterator irect = scope.begin(); irect != scope.end(); ++irect) {
		box.x1 = min(box.x1, irect->x1);
		box.y1 = min(box.y1, irect->y1);
		box.x2 = max(box.x2, irect->x2);
		box.y2 = max(box.y2, irect->y2);
	}
	return begin_interval(box);
}

template <class QTree>
bool GenomeTrack2D::begin_box(QTree &qtree, typename QTree::Iterator &iqtree, const Rectangle &box) const
{
	if (qtree.empty() || s_whole_pair || !box.is_inside(qtree.get_arena()) || qtree.get_arena().is_inside(box))
		return iqtree.begin();
	return iqtree.begin(m_type == POINTS ? box : qtree.objects_box(box));
}

#endif /* GENOMETRACK2D_H_ */
