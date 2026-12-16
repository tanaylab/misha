// Centered cis pile-ups on POINTS tracks: each point of a chromosome's cis pair is read once and
// added to every anchor window that holds both of its coordinates. See gpileup() in R/pileup.R.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <climits>
#include <map>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "GenomeTrack.h"
#include "GenomeTrackRects.h"
#include "rdbinterval.h"
#include "rdbutils.h"
#include "TrackIndex2D.h"

using namespace std;
using namespace rdb;

namespace {

struct Window {
	int64_t start;   // left edge of the grid: center - radius - binsize / 2
	R_xlen_t row;    // output row (0 when the anchors are summed)
};

typedef vector<Window> Windows;

// Length of the union of the windows [start, start + span), cut to [0, length).
int64_t covered(const Windows &windows, int64_t span, int64_t length)
{
	int64_t total = 0, end = 0;
	for (const auto &w : windows) {
		const int64_t lo = max({w.start, end, (int64_t)0}), hi = min(w.start + span, length);
		if (hi > lo)
			total += hi - lo;
		end = max(end, hi);
	}
	return total;
}

// Reads bytes [offset, offset + length) of a file once, sequentially, into the page cache. The
// quad tree walk reads the pair in buffer-sized pieces in tree order, about 1.5 times its size;
// on NFS that is several times slower than this read followed by the walk from the cache.
void prefetch(const string &path, uint64_t offset, uint64_t length)
{
	int fd = open(path.c_str(), O_RDONLY);
	if (fd < 0)
		return;     // only a hint: the walk reads the file anyway
	vector<char> buf(16 << 20);
	for (uint64_t done = 0; done < length;) {
		ssize_t n = pread(fd, buf.data(), min<uint64_t>(buf.size(), length - done), offset + done);
		if (n <= 0)
			break;
		done += n;
		check_interrupt();
	}
	close(fd);
}

void pileup(GenomeTrackRectsPoints &track, const Windows &windows, int64_t step, int64_t side, bool upper,
			R_xlen_t cells, R_xlen_t nrows, double *out)
{
	const int64_t span = side * step;
	track.load();
	GenomeTrackRectsPoints::QTree::Iterator it(&track.get_qtree());
	uint64_t n = 0;
	for (bool more = it.begin(); more; more = it.next()) {
		if (!(++n % 1000000))
			check_interrupt();
		const double val = it->v;
		if (std::isnan(val))
			continue;
		const int64_t x = it->x, y = it->y;
		const int64_t lo = min(x, y), hi = max(x, y);
		// windows with start <= lo and start + span > hi, in ascending start
		auto w = upper_bound(windows.begin(), windows.end(), hi - span,
							 [](int64_t p, const Window &a) { return p < a.start; });
		for (; w != windows.end() && w->start <= lo; ++w) {
			const int64_t i = (x - w->start) / step, j = (y - w->start) / step;
			if (upper && j < i)
				continue;
			// upper-triangle packing skips the 0 + 1 + ... + i cells below the diagonal of rows 0..i
			const int64_t cell = i * side + j - (upper ? i * (i + 1) / 2 : 0);
			out[w->row + nrows * cell] += val;
		}
	}
}

} // namespace

extern "C" {

// _groups: list of character vectors (track names summed into one output group).
// _chroms, _centers: one entry per anchor. Returns array [anchor, cell, group], or [cell, group]
// with _pooled.
SEXP C_gpileup(SEXP _groups, SEXP _chroms, SEXP _centers, SEXP _binsize, SEXP _radius, SEXP _upper,
			   SEXP _pooled, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;
		IntervUtils iu(_envir);

		if (!Rf_isNewList(_groups) || !Rf_isString(_chroms) || !Rf_isReal(_centers) ||
			Rf_xlength(_chroms) != Rf_xlength(_centers))
			verror("Invalid gpileup arguments");
		const int64_t step = (int64_t)Rf_asReal(_binsize), radius = (int64_t)Rf_asReal(_radius);
		if (step < 1 || radius < 0 || radius % step || radius / step > 1000000)
			verror("Invalid pile-up dimensions");
		const bool upper = Rf_asLogical(_upper) == TRUE, pooled = Rf_asLogical(_pooled) == TRUE;
		const int64_t side = 2 * (radius / step) + 1;
		const R_xlen_t cells = upper ? side * (side + 1) / 2 : side * side;
		const R_xlen_t n = Rf_xlength(_centers), ngroups = Rf_xlength(_groups);
		const R_xlen_t nrows = pooled ? 1 : n;

		map<int, Windows> windows;
		for (R_xlen_t r = 0; r < n; ++r) {
			const int id = iu.chrom2id(CHAR(STRING_ELT(_chroms, r)));
			const double c = REAL(_centers)[r];
			if (!(c >= 0) || c >= (double)iu.get_chromkey().get_chrom_size(id) || c != floor(c))
				verror("Anchor %lld is outside its chromosome", (long long)r + 1);
			windows[id].push_back({(int64_t)c - radius - step / 2, pooled ? 0 : r});
		}
		for (auto &w : windows)
			stable_sort(w.second.begin(), w.second.end(), [](const Window &a, const Window &b) { return a.start < b.start; });

		if (n > INT_MAX || cells > INT_MAX || ngroups > INT_MAX)
			verror("gpileup result is too large");
		SEXP answer;
		if (pooled)
			answer = rprotect_ptr(Rf_allocMatrix(REALSXP, cells, ngroups));
		else {
			SEXP dims = rprotect_ptr(Rf_allocVector(INTSXP, 3));
			INTEGER(dims)[0] = n;
			INTEGER(dims)[1] = cells;
			INTEGER(dims)[2] = ngroups;
			answer = rprotect_ptr(Rf_allocArray(REALSXP, dims));
		}
		double *out = REAL(answer);
		fill(out, out + Rf_xlength(answer), 0.);

		for (R_xlen_t g = 0; g < ngroups; ++g) {
			SEXP names = VECTOR_ELT(_groups, g);
			if (!Rf_isString(names))
				verror("Expected track names");
			for (R_xlen_t t = 0; t < Rf_xlength(names); ++t) {
				const string trackpath = track2path(_envir, CHAR(STRING_ELT(names, t)));
				const GenomeTrack::ChromFiles &files = iu.get_chrom_files(trackpath);
				if (GenomeTrack::get_type(files) != GenomeTrack::POINTS)
					verror("gpileup requires a POINTS track, got %s", CHAR(STRING_ELT(names, t)));
				struct stat st;
				const bool indexed = !stat((trackpath + "/track.idx").c_str(), &st);
				for (const auto &w : windows) {
					const int id = w.first;
					if (!indexed && !files.exists(id, id))
						continue;
					const string filename = indexed ? trackpath + "/" + GenomeTrack::get_2d_filename(iu.get_chromkey(), id, id)
													: files.path(id, id);
					GenomeTrackRectsPoints track(iu.get_track_chunk_size(), iu.get_track_num_chunks());
					track.init_read(filename.c_str(), id, id);
					if (!track.has_data_for_pair())
						continue;
					// Windows covering half the chromosome read most of the pair: read it once first
					const int64_t size = iu.get_chromkey().get_chrom_size(id);
					if (2 * covered(w.second, side * step, size) >= size) {
						if (indexed) {
							auto idx = TrackIndex2D::get_track_index_2d(trackpath);
							const Track2DPairEntry *e = idx ? idx->get_entry(id, id) : NULL;
							if (e)
								prefetch(trackpath + "/track.dat", e->offset, e->length);
						} else if (!stat(filename.c_str(), &st))
							prefetch(filename, 0, st.st_size);
					}
						pileup(track, w.second, step, side, upper, cells, nrows, out + g * nrows * cells);
				}
			}
		}
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

} // extern "C"
