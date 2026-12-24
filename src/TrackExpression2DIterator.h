#ifndef TRACKEXPRESSION2DITERATOR_H_
#define TRACKEXPRESSION2DITERATOR_H_

#include <cstdint>
#include "CpuCount.h"
#include "StatQuadTree.h"
#include "TrackExpressionIterator.h"

class TrackExpression2DIterator : public TrackExpressionIterator<GInterval2D, GIntervalsFetcher2D> {
public:
	TrackExpression2DIterator(Type type) : TrackExpressionIterator<GInterval2D, GIntervalsFetcher2D>(type) {}

	const DiagonalBand &get_band() const { return m_band; }

	// The directory of the 2D track whose objects the iterator gives, if last_value() can be true
	virtual const string *value_track() const { return NULL; }

	// True if the last interval is a part of one object of value_track(), of value val, that no other object of
	// the track intersects, and reading the track there (GenomeTrack2D::read_interval) gives what
	// GenomeTrack2D::read_object does
	virtual bool last_value(float &val) const { return false; }

protected:
	template<typename T>
	struct GInterval2DVal : public GInterval2D {
		T v;

		GInterval2DVal() {}
		GInterval2DVal(const GInterval2D &interval, const T &_v = T()) : GInterval2D(interval), v(_v) {}

		double val(const Rectangle &, void *) const { return v; }
		double val(const Rectangle &, const DiagonalBand &, void *) const { return v; }
	};

	typedef StatQuadTree<GInterval2DVal<float>, uint64_t> IntervalsQuadTree;

	DiagonalBand m_band;

	// The option that bounds the scope intervals held, for the error: see IntervUtils::max_scope_tree_size()
	static const char *scope_limit_option() { return process_memory_limit() ? "gmax.data.size or gmax.mem.usage" : "gmax.data.size"; }

	void begin(GIntervalsFetcher2D &scope, const DiagonalBand &band);
};


//--------------------------------- IMPLEMENTATION -------------------------------------

inline void TrackExpression2DIterator::begin(GIntervalsFetcher2D &scope, const DiagonalBand &band)
{
	m_band = band;
	TrackExpressionIterator<GInterval2D, GIntervalsFetcher2D>::begin(scope);
}

#endif /* TRACKEXPRESSION2DITERATOR_H_ */
