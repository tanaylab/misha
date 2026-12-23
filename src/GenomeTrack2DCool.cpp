/*
 * GenomeTrack2DCool.cpp
 *
 * The pixels of a cooler file from the contacts of POINTS tracks (gtrack.2d.export_cool, as PyMisha's
 * PMTrack2DCool.cpp): the points of a strip of rows of one chromosome, read from its pairs with itself
 * and with the chromosomes after it, summed by pixel and sorted by (bin1, bin2), the order of a
 * cooler's pixel table. Bin ids are 0-based and returned as doubles.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <new>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

#include "GenomeTrack.h"
#include "GenomeTrackRects.h"
#include "rdbinterval.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

namespace {

int64_t int_arg(SEXP x)
{
	if (!Rf_isReal(x) || Rf_xlength(x) != 1 || !(REAL(x)[0] >= 0) || REAL(x)[0] != floor(REAL(x)[0]) || REAL(x)[0] > 9e15)
		verror("Invalid cooler export arguments");
	return (int64_t)REAL(x)[0];
}

// A POINTS track whose chromosome pairs are opened one at a time
class PointsTrack {
public:
	PointsTrack(IntervUtils &iu, SEXP envir, const char *name) :
		m_iu(iu), m_path(track2path(envir, name)), m_files(iu.get_chrom_files(m_path)),
		m_indexed(!access((m_path + "/track.idx").c_str(), F_OK)),
		// each chunk of the tree is read once in a query: a few are kept, not the whole pair
		// (gtrack.num.chunks = 0)
		m_track(iu.get_track_chunk_size(), 64)
	{
		if (GenomeTrack::get_type(m_files) != GenomeTrack::POINTS)
			verror("Track %s is not a points track", name);
	}

	// Returns false if the pair has no points
	bool open(int chromid1, int chromid2)
	{
		if (!m_indexed && !m_files.exists(chromid1, chromid2))
			return false;
		const string filename = m_indexed ? m_path + "/" + GenomeTrack::get_2d_filename(m_iu.get_chromkey(), chromid1, chromid2)
										  : m_files.path(chromid1, chromid2);
		m_track.init_read(filename.c_str(), chromid1, chromid2);
		if (!m_track.has_data_for_pair())
			return false;
		m_track.load();
		return !m_track.get_qtree().empty();
	}

	GenomeTrackRectsPoints::QTree &qtree() { return m_track.get_qtree(); }

private:
	IntervUtils                   &m_iu;
	string                         m_path;
	const GenomeTrack::ChromFiles &m_files;
	bool                           m_indexed;
	GenomeTrackRectsPoints         m_track;
};

SEXP doubles(const vector<double> &v)
{
	SEXP res = rprotect_ptr(RSaneAllocVector(REALSXP, v.size()));
	copy(v.begin(), v.end(), REAL(res));
	return res;
}

SEXP pixel_list(const vector<double> &bin1, const vector<double> &bin2, const vector<double> &count, int size)
{
	SEXP res = rprotect_ptr(RSaneAllocVector(VECSXP, size));
	SET_VECTOR_ELT(res, 0, doubles(bin1));
	SET_VECTOR_ELT(res, 1, doubles(bin2));
	SET_VECTOR_ELT(res, 2, doubles(count));
	return res;
}

typedef pair<int64_t, double> Cell;

bool less_col(const Cell &a, const Cell &b) { return a.first < b.first; }

// Sorts the cells [begin, end) of a row by column and appends their sums by column
template <class Iter>
void add_row(Iter begin, Iter end, int64_t row, vector<double> &bin1, vector<double> &bin2, vector<double> &count)
{
	sort(begin, end, less_col);
	while (begin != end) {
		const int64_t col = begin->first;
		double sum = 0;
		for (; begin != end && begin->first == col; ++begin)
			sum += begin->second;
		bin1.push_back(row);
		bin2.push_back(col);
		count.push_back(sum);
	}
}

} // namespace

extern "C" {

// The number of points of the pairs (_chrom1, _chroms2[i]) of each of _tracks: a matrix with a row per
// chromosome of _chroms2 and a column per track, 0 where the track has no such pair
SEXP C_cool_num_points(SEXP _tracks, SEXP _chrom1, SEXP _chroms2, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;
		IntervUtils iu(_envir);

		if (!Rf_isString(_tracks) || !Rf_isString(_chrom1) || Rf_xlength(_chrom1) != 1 || !Rf_isString(_chroms2))
			verror("Invalid cooler export arguments");
		const int chromid1 = iu.chrom2id(CHAR(STRING_ELT(_chrom1, 0)));
		const int nchroms2 = Rf_length(_chroms2), ntracks = Rf_length(_tracks);
		SEXP res = rprotect_ptr(RSaneAllocVector(REALSXP, (uint64_t)nchroms2 * ntracks));
		for (int t = 0; t < ntracks; ++t) {
			PointsTrack track(iu, _envir, CHAR(STRING_ELT(_tracks, t)));
			for (int i = 0; i < nchroms2; ++i) {
				check_interrupt();
				REAL(res)[i + (uint64_t)t * nchroms2] =
					track.open(chromid1, iu.chrom2id(CHAR(STRING_ELT(_chroms2, i)))) ? (double)track.qtree().get_num_objs() : 0.;
			}
		}
		return res;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

// The pixels of the rows [_x0, _x1) of _chrom1, list(bin1, bin2, count, integral, num_points): each point
// (x, y) of the pairs (_chrom1, _chroms2[i]) of _tracks[i], x in [x0, x1), is summed into the pixel
// (row_offset + x / binsize, col_offsets[i] + y / binsize). A point with a NaN value is skipped, and so is
// a point with y < x of the chromosome with itself. The pixels are sorted by (bin1, bin2). integral: every
// value summed is a whole number. num_points: the points the pairs held in the strip, those skipped
// included. x0 must be a multiple of binsize, and x1 too unless it is the size of the chromosome.
SEXP C_cool_read(SEXP _tracks, SEXP _chrom1, SEXP _chroms2, SEXP _col_offsets, SEXP _binsize, SEXP _row_offset,
				 SEXP _x0, SEXP _x1, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;
		IntervUtils iu(_envir);

		const R_xlen_t n = Rf_xlength(_tracks);
		if (!Rf_isString(_tracks) || !Rf_isString(_chrom1) || Rf_xlength(_chrom1) != 1 || !Rf_isString(_chroms2) ||
			Rf_xlength(_chroms2) != n || !Rf_isReal(_col_offsets) || Rf_xlength(_col_offsets) != n)
			verror("Invalid cooler export arguments");
		const int64_t binsize = int_arg(_binsize), row_offset = int_arg(_row_offset), x0 = int_arg(_x0), x1 = int_arg(_x1);
		const int chromid1 = iu.chrom2id(CHAR(STRING_ELT(_chrom1, 0)));
		const int64_t length1 = iu.get_chromkey().get_chrom_size(chromid1);
		if (binsize < 1 || x1 <= x0 || x1 > length1 || x0 % binsize || (x1 % binsize && x1 != length1) ||
			(x1 - x0 + binsize - 1) / binsize > (int64_t)UINT32_MAX)
			verror("Invalid cooler export strip [%lld, %lld)", (long long)x0, (long long)x1);
		const int64_t nrows = (x1 - x0 + binsize - 1) / binsize;

		struct Hit {
			int64_t  col;
			float    val;
			uint32_t row;
		};
		vector<Hit> hits;
		bool integral = true;
		uint64_t num_points = 0;
		for (R_xlen_t i = 0; i < n; ++i) {
			const int chromid2 = iu.chrom2id(CHAR(STRING_ELT(_chroms2, i)));
			const int64_t col_offset = (int64_t)REAL(_col_offsets)[i];
			const bool cis = chromid1 == chromid2;
			PointsTrack track(iu, _envir, CHAR(STRING_ELT(_tracks, i)));
			check_interrupt();
			if (!track.open(chromid1, chromid2))
				continue;
			const Rectangle query(x0, cis ? x0 : 0, x1, iu.get_chromkey().get_chrom_size(chromid2));
			track.qtree().for_each_piece(
				[&](const Rectangle &arena) { return arena.do_intersect(query); },
				[&](const Rectangle &p, float val) {
					if (!p.is_inside(query))
						return;
					if (!(++num_points & 0xFFFFF))
						check_interrupt();
					if (std::isnan(val) || (cis && p.y1 < p.x1))
						return;
					if (integral && !(std::isfinite(val) && std::floor(val) == val))
						integral = false;
					hits.push_back({ col_offset + p.y1 / binsize, val, (uint32_t)((p.x1 - x0) / binsize) });
				});
		}

		// the hits by row (a counting sort), then each row by column
		vector<uint64_t> first(nrows + 1, 0);
		for (const Hit &h : hits)
			++first[h.row + 1];
		for (int64_t i = 0; i < nrows; ++i)
			first[i + 1] += first[i];
		vector<Cell> cells(hits.size());
		{
			vector<uint64_t> pos(first.begin(), first.end() - 1);
			for (const Hit &h : hits)
				cells[pos[h.row]++] = { h.col, h.val };
		}
		vector<Hit>().swap(hits);
		check_interrupt();

		vector<double> bin1, bin2, count;
		for (int64_t row = 0; row < nrows; ++row)
			add_row(cells.begin() + first[row], cells.begin() + first[row + 1], row_offset + x0 / binsize + row, bin1, bin2, count);

		SEXP res = pixel_list(bin1, bin2, count, 5);
		SET_VECTOR_ELT(res, 3, rprotect_ptr(Rf_ScalarLogical(integral)));
		SET_VECTOR_ELT(res, 4, rprotect_ptr(Rf_ScalarReal((double)num_points)));
		return res;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

// The pixels list(bin1, bin2, count) of a resolution _mult times coarser, summed from pixels sorted by
// (bin1, bin2) whose rows are bins of the chromosome of index _chrom (0-based): a bin i of chromosome c is
// bin child_offsets[c] + (i - parent_offsets[c]) / mult of the coarser one. The pixels returned are sorted
// by (bin1, bin2).
SEXP C_cool_coarsen(SEXP _bin1, SEXP _bin2, SEXP _count, SEXP _parent_offsets, SEXP _child_offsets, SEXP _chrom,
					SEXP _mult, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		const int64_t chrom = int_arg(_chrom), mult = int_arg(_mult);
		if (!Rf_isReal(_bin1) || !Rf_isReal(_bin2) || !Rf_isReal(_count) || !Rf_isReal(_parent_offsets) || !Rf_isReal(_child_offsets) ||
			Rf_xlength(_bin2) != Rf_xlength(_bin1) || Rf_xlength(_count) != Rf_xlength(_bin1) ||
			Rf_xlength(_child_offsets) != Rf_xlength(_parent_offsets) || chrom + 1 >= Rf_xlength(_parent_offsets) || mult < 1)
			verror("Invalid pixels to coarsen");
		const double *b1 = REAL(_bin1), *b2 = REAL(_bin2), *val = REAL(_count);
		const vector<int64_t> po(REAL(_parent_offsets), REAL(_parent_offsets) + Rf_xlength(_parent_offsets));
		const vector<int64_t> co(REAL(_child_offsets), REAL(_child_offsets) + Rf_xlength(_child_offsets));
		const size_t n = Rf_xlength(_bin1), nchroms = po.size() - 1;

		vector<double> bin1, bin2, count;
		vector<Cell> row;
		for (size_t i = 0; i < n;) {
			const int64_t crow = co[chrom] + ((int64_t)b1[i] - po[chrom]) / mult;
			row.clear();
			size_t c = 0;   // the chromosome of the column, found again at each parent row
			int64_t prev = -1;
			for (; i < n && co[chrom] + ((int64_t)b1[i] - po[chrom]) / mult == crow; ++i) {
				const int64_t col = (int64_t)b2[i];
				if (col < prev)
					c = 0;
				prev = col;
				while (c + 1 < nchroms && col >= po[c + 1])
					++c;
				row.push_back({ co[c] + (col - po[c]) / mult, val[i] });
			}
			add_row(row.begin(), row.end(), crow, bin1, bin2, count);
			check_interrupt();
		}
		return pixel_list(bin1, bin2, count, 3);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}
