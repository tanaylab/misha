/*
 * GenomeTrack2D.h
 *
 *  Created on: Jan 12, 2012
 *      Author: hoichman
 */

#ifndef GENOMETRACK2D_H_
#define GENOMETRACK2D_H_

#include <cstdint>
#include <string>
#include <utility>

#include "BufferedFile.h"
#include "DiagonalBand.h"
#include "Rectangle.h"

#include "GenomeTrack.h"
#include "GInterval2D.h"

using namespace std;

// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class GenomeTrack2D : public GenomeTrack {
public:
	enum Functions { WEIGHTED_SUM, OCCUPIED_AREA, AVG, MIN, MAX, NUM_FUNCS };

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

	virtual bool next_interval() = 0;
	virtual bool is_end_interval() = 0;

	// Test-only: true makes begin_interval(box) iterate all the objects of the pair. Returns the previous setting.
	static bool set_whole_pair(bool whole_pair) { swap(s_whole_pair, whole_pair); return whole_pair; }

	const GInterval2D &cur_interval() const { return m_interval; }

	void register_function(Functions func) { m_func_mask |= (1u << func); }
	bool has_function(Functions func) const { return (m_func_mask & (1u << func)) != 0; }

	float last_weighted_sum() const { return m_last_weighted_sum; }
	float last_occupied_area() const { return m_last_occupied_area; }
	float last_avg() const { return m_last_avg; }
	float last_min() const { return m_last_min; }
	float last_max() const { return m_last_max; }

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

	GInterval2D  m_interval;

	// State for indexed "smart handle"
	std::string m_dat_path;
	bool        m_dat_open{false};
	bool        m_pair_has_data{false};  // true if current pair has data (replaces opened() check for 2D)
	int64_t     m_base_offset_2d{0};     // base offset for quad tree in indexed format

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
bool GenomeTrack2D::begin_box(QTree &qtree, typename QTree::Iterator &iqtree, const Rectangle &box) const
{
	if (qtree.empty() || s_whole_pair || !box.is_inside(qtree.get_arena()) || qtree.get_arena().is_inside(box))
		return iqtree.begin();
	return iqtree.begin(m_type == POINTS ? box : qtree.objects_box(box));
}

#endif /* GENOMETRACK2D_H_ */
