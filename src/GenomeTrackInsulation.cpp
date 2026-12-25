/*
 * GenomeTrackInsulation.cpp
 *
 * gtrack.2d.gen_insu_track: the insulation of the cis contacts of 2D tracks, as a Dense track
 * (as PyMisha's PMInsulation.cpp).
 *
 * For a bin [s, e) of res bp, "big" sums the contacts of the square [s - scale, e + scale)^2 and
 * "ins" those of the rectangle [s - scale, e) x [s, e + scale), the contacts across the bin. Both
 * count only the cells (x, y) with min_diag_d < y - x <= 2 * scale, a point by its value and a
 * rectangle by its value times its area in the window and the band (weighted.sum). The bin gets
 * log2(ins / (big + k_reg)), NaN where either sum is 0.
 *
 * With ignore_below, which must leave something of a bin (res > ignore_below + 1), the cells are
 * those with max(min_diag_d, ignore_below) < y - x, and the windows are cut by ignore_below bases on
 * the two edges next to the diagonal: "ins" is of [s - scale, e - ignore_below) x
 * [s + ignore_below, e + scale). See window().
 *
 * One pass over the contacts of each chromosome's cis pair: a point lies in the windows of a run
 * of consecutive bins and is added to the run as a difference (+v at its first bin, -v after its
 * last). A rectangle adds its whole area to the run of bins whose windows hold it, and its part to
 * each of the few bins whose window edges cross it.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <new>
#include <string>
#include <type_traits>
#include <unistd.h>
#include <vector>

#include "GenomeTrack.h"
#include "GenomeTrackFixedBin.h"
#include "GenomeTrackRects.h"
#include "PairPrefetch.h"
#include "rdbinterval.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

namespace {

inline int64_t floor_div(int64_t a, int64_t b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }
inline int64_t ceil_div(int64_t a, int64_t b) { return -floor_div(-a, b); }

// A sum that carries its rounding error (Neumaier). A bin's sum is the running sum of the
// differences of all the bins before it, which add and take back every contact of the chromosome.
struct CompSum {
	double sum{0};
	double err{0};

	void add(double v)
	{
		const double t = sum + v;
		err += std::fabs(sum) >= std::fabs(v) ? (sum - t) + v : (v - t) + sum;
		sum = t;
	}
	void add(const CompSum &o)
	{
		add(o.sum);
		add(o.err);
	}
	double value() const { return sum + err; }
};

// The "big" and "ins" sums of the bins of one chromosome, as differences along the bins, with
// the number of contributions, so that a window with none sums to exactly 0
class InsuSums {
public:
	InsuSums(int64_t chrom_size, int64_t res, int64_t scale, const DiagonalBand &band, int64_t ignore_below) :
		m_size(chrom_size), m_res(res), m_scale(scale), m_nbins(ceil_div(chrom_size, res)), m_band(band),
		m_cut(ignore_below)
	{
		for (int w = 0; w < 2; ++w) {
			m_diff[w].assign(m_nbins + 1, CompSum());
			m_count[w].assign(m_nbins + 1, 0);
		}
	}

	// A point (x, y) of the band (so x < y)
	void add_point(int64_t x, int64_t y, double v)
	{
		// big: s - scale <= x and y < e + scale (the window's other two edges cannot
		// bind: a counted contact has y - x > ignore_below)
		add(BIG, floor_div(y - m_scale, m_res), floor_div(x + m_scale, m_res), v);
		// ins: s - scale <= x < e - cut and s + cut <= y < e + scale
		add(INS, std::max(floor_div(x + m_cut, m_res), floor_div(y - m_scale, m_res)),
			std::min(floor_div(x + m_scale, m_res), floor_div(y - m_cut, m_res)), v);
	}

	// A piece of a rectangle that meets the band
	void add_rect(Rectangle p, double v)
	{
		p = p.intersect(Rectangle(0, 0, m_size, m_size));
		if (!p.is_non_empty_area())
			return;
		const double whole = v * (double)band_area(p);
		// big: the bins whose square holds the piece, and those whose square meets it
		spread(BIG, p, v, whole,
			   ceil_div(std::max(p.x2 + m_cut, p.y2) - m_scale, m_res) - 1,
			   floor_div(std::min(p.x1, p.y1 - m_cut) + m_scale, m_res),
			   floor_div(std::max(p.x1, p.y1) - m_scale, m_res), floor_div(std::min(p.x2, p.y2) + m_scale - 1, m_res));
		// ins: the same for the rectangle [s - scale, e - cut) x [s + cut, e + scale)
		spread(INS, p, v, whole,
			   std::max(ceil_div(p.x2 + m_cut, m_res), ceil_div(p.y2 - m_scale, m_res)) - 1,
			   std::min(floor_div(p.x1 + m_scale, m_res), floor_div(p.y1 - m_cut, m_res)),
			   std::max(floor_div(p.x1, m_res), floor_div(p.y1 - m_scale, m_res)),
			   std::min(floor_div(p.x2 + m_scale - 1, m_res), floor_div(p.y2 - 1, m_res)));
	}

	// log2(ins / (big + k_reg)) per bin, NaN where ins or big is 0
	void values(double k_reg, std::vector<float> &out) const
	{
		out.resize(m_nbins);
		CompSum run[2];
		int64_t count[2] = {0, 0};
		int64_t inf[2][2] = {{0, 0}, {0, 0}};
		for (int64_t b = 0; b < m_nbins; ++b) {
			double sum[2];
			for (int w = 0; w < 2; ++w) {
				run[w].add(m_diff[w][b]);
				count[w] += m_count[w][b];
				sum[w] = count[w] ? run[w].value() : 0.;
				if (!m_inf[w][0].empty()) {
					for (int neg = 0; neg < 2; ++neg) {
						inf[w][neg] += m_inf[w][neg][b];
						if (inf[w][neg])
							sum[w] += neg ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
					}
				}
			}
			out[b] = sum[BIG] == 0 || sum[INS] == 0 ? std::numeric_limits<float>::quiet_NaN()
													: (float)std::log2(sum[INS] / (sum[BIG] + k_reg));
		}
		// a last bin of ignore_below + 1 bases or less: the band leaves nothing of it, and it has no value
		if (m_cut > 0 && m_nbins > 0 && m_size - (m_nbins - 1) * m_res <= m_cut + 1)
			out[m_nbins - 1] = std::numeric_limits<float>::quiet_NaN();
	}

private:
	enum { BIG, INS };

	int64_t m_size;
	int64_t m_res;
	int64_t m_scale;
	int64_t m_nbins;
	DiagonalBand m_band;
	int64_t m_cut;      // the bases left out of a bin's square at the diagonal, less than res
	std::vector<CompSum> m_diff[2];
	std::vector<int64_t> m_count[2];
	std::vector<int64_t> m_inf[2][2];  // the numbers of +Inf and of -Inf contributions, empty if there are none

	void add(int w, int64_t lo, int64_t hi, double v)
	{
		lo = std::max<int64_t>(lo, 0);
		hi = std::min(hi, m_nbins - 1);
		if (lo > hi)
			return;
		if (std::isinf(v)) {
			// as a difference it would leave NaN in every bin after its last
			for (std::vector<int64_t> &inf : m_inf[w])
				inf.resize(m_nbins + 1, 0);
			++m_inf[w][v < 0][lo];
			--m_inf[w][v < 0][hi + 1];
			return;
		}
		m_diff[w][lo].add(v);
		m_diff[w][hi + 1].add(-v);
		++m_count[w][lo];
		--m_count[w][hi + 1];
	}

	// The window w of bin b, cut to the chromosome as a virtual track's shifted iterator is.
	// The windows are those of [s, e - cut) x [s + cut, e), cut = ignore_below, whose edges are
	// shifted: the copies' iterator cut the bin's square to their band so. The 2D iterator of today
	// cuts it one base more, which leaves out the last base of the bin for x and the first for y;
	// the insulation keeps the whole square.
	Rectangle window(int w, int64_t b) const
	{
		const int64_t s = b * m_res, e = std::min(s + m_res, m_size);
		const int64_t cx2 = e - m_cut, cy1 = s + m_cut;
		const int64_t lo1 = std::max<int64_t>(s - m_scale, 0), hi1 = std::min(cx2 + m_scale, m_size);
		const int64_t lo2 = std::max<int64_t>(cy1 - m_scale, 0), hi2 = std::min(e + m_scale, m_size);
		return w == BIG ? Rectangle(lo1, lo2, hi1, hi2) : Rectangle(lo1, cy1, cx2, hi2);
	}

	// The cells of r in the band, as get_stat counts them
	int64_t band_area(Rectangle r) const
	{
		if (!r.is_non_empty_area())
			return 0;
		if (m_band.do_contain(r))
			return r.area();
		if (!m_band.do_intersect(r))
			return 0;
		m_band.shrink2intersected(r);
		return m_band.intersected_area(r);
	}

	// Adds piece p of value v to the bins of window w: the whole of it (v times its area in the
	// band) to the bins [hold_lo, hold_hi] whose windows hold it, and its part in the window to
	// the other bins of [meet_lo, meet_hi] whose windows may meet it (taken a bin wider on each
	// side: their part is computed, so a bin too many adds 0)
	void spread(int w, const Rectangle &p, double v, double whole, int64_t hold_lo, int64_t hold_hi,
				int64_t meet_lo, int64_t meet_hi)
	{
		meet_lo = std::max<int64_t>(meet_lo - 1, 0);
		meet_hi = std::min(meet_hi + 1, m_nbins - 1);
		hold_lo = std::max(hold_lo, meet_lo);
		hold_hi = std::min(hold_hi, meet_hi);
		auto part = [&](int64_t b) {
			const int64_t area = band_area(window(w, b).intersect(p));
			if (area)
				add(w, b, b, v * (double)area);
		};
		if (hold_lo <= hold_hi) {
			add(w, hold_lo, hold_hi, whole);
			for (int64_t b = meet_lo; b < hold_lo; ++b)
				part(b);
			for (int64_t b = hold_hi + 1; b <= meet_hi; ++b)
				part(b);
		} else {
			for (int64_t b = meet_lo; b <= meet_hi; ++b)
				part(b);
		}
	}
};

// Adds the contacts of a track's cis pair to sums
template <class Track>
void add_pair(IntervUtils &iu, const string &trackpath, bool indexed, int chromid, const DiagonalBand &band, InsuSums &sums)
{
	const GenomeTrack::ChromFiles &files = iu.get_chrom_files(trackpath);
	if (!indexed && !files.exists(chromid, chromid))
		return;
	const string filename = indexed ? trackpath + "/" + GenomeTrack::get_2d_filename(iu.get_chromkey(), chromid, chromid)
									: files.path(chromid, chromid);
	// each chunk of the tree is read once: a few are kept, not the whole pair (gtrack.num.chunks = 0)
	Track track(iu.get_track_chunk_size(), 64);
	track.init_read(filename.c_str(), chromid, chromid);
	if (!track.has_data_for_pair())
		return;
	// The band holds most of a contact map's pair, and the walk reads it in the order of the tree:
	// from a network file system it is read whole first
	prefetch_pair(trackpath, filename, indexed, chromid, chromid, 8);
	track.load();
	uint64_t num_pieces = 0;
	track.get_qtree().for_each_piece(
		[&](const Rectangle &arena) { return band.do_intersect(arena); },
		[&](const Rectangle &piece, float val) {
			if (!(++num_pieces & 0xFFFFF))
				check_interrupt();
			if (std::isnan(val) || val == 0 || !band.do_intersect(piece))
				return;
			if (is_same<Track, GenomeTrackRectsPoints>::value)
				sums.add_point(piece.x1, piece.y1, val);
			else
				sums.add_rect(piece, val);
		});
}

double number_arg(SEXP x)
{
	if (!Rf_isReal(x) || Rf_xlength(x) != 1)
		verror("Invalid insulation parameters");
	return REAL(x)[0];
}

} // namespace

extern "C" {

// Writes the Dense files of chromosomes _chroms into the directory _dir, from the contacts of _tracks
SEXP C_gen_insu_track(SEXP _tracks, SEXP _dir, SEXP _chroms, SEXP _scale, SEXP _res, SEXP _min_diag_d,
					  SEXP _ignore_below, SEXP _k_reg, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;
		IntervUtils iu(_envir);

		if (!Rf_isString(_tracks) || !Rf_isString(_dir) || Rf_xlength(_dir) != 1 || !Rf_isString(_chroms))
			verror("Invalid insulation arguments");
		const int64_t scale = (int64_t)number_arg(_scale), res = (int64_t)number_arg(_res),
					  min_diag_d = (int64_t)number_arg(_min_diag_d), ignore_below = (int64_t)number_arg(_ignore_below);
		const double k_reg = number_arg(_k_reg);
		if (scale < 1 || scale > ((int64_t)1 << 40) || res < 1 || res > UINT32_MAX || min_diag_d < 0 || min_diag_d >= 2 * scale ||
			ignore_below < 0 || ignore_below >= 2 * scale || (ignore_below > 0 && res <= ignore_below + 1))
			verror("Invalid insulation parameters");

		struct Source {
			string path;
			bool   indexed;
			bool   points;
		};
		vector<Source> sources;
		for (R_xlen_t i = 0; i < Rf_xlength(_tracks); ++i) {
			const string path = track2path(_envir, CHAR(STRING_ELT(_tracks, i)));
			const GenomeTrack::Type type = GenomeTrack::get_type(iu.get_chrom_files(path));
			if (type != GenomeTrack::POINTS && type != GenomeTrack::RECTS)
				verror("Track %s is not a 2D rectangles or points track", CHAR(STRING_ELT(_tracks, i)));
			sources.push_back({ path, !access((path + "/track.idx").c_str(), F_OK), type == GenomeTrack::POINTS });
		}

		// x - y in [-2 * scale, -min_diag_d): what the copies' two bands, c(-2 * scale, -ignore_below)
		// less c(-min_diag_d, -ignore_below), leave; the second only if min_diag_d > ignore_below
		const DiagonalBand band(-2 * scale, -std::max(min_diag_d, ignore_below));
		const string dir = CHAR(STRING_ELT(_dir, 0));
		GenomeTrackFixedBin out;
		vector<float> vals;
		for (R_xlen_t i = 0; i < Rf_xlength(_chroms); ++i) {
			const int chromid = iu.chrom2id(CHAR(STRING_ELT(_chroms, i)));
			InsuSums sums((int64_t)iu.get_chromkey().get_chrom_size(chromid), res, scale, band, ignore_below);
			for (const Source &s : sources) {
				if (s.points)
					add_pair<GenomeTrackRectsPoints>(iu, s.path, s.indexed, chromid, band, sums);
				else
					add_pair<GenomeTrackRectsRects>(iu, s.path, s.indexed, chromid, band, sums);
			}
			sums.values(k_reg, vals);
			const string path = dir + "/" + GenomeTrack::get_1d_filename(iu.get_chromkey(), chromid);
			out.init_write(path.c_str(), (unsigned)res, chromid);
			out.write_next_bins(vals.data(), vals.size());
			out.flush_writes();
			check_interrupt();
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}
