/*
 * GTrack2DImportCool.cpp
 *
 * gtrack.2d.import_cool, as PyMisha's gtrack_2d_import_cool: a RECTS track from the pixels of a cooler file. Stage 1
 * of the import (see GTrack2DImport.h) is in R (track-cool.R), which reads the file a part at a time and passes the
 * pixels to C_cool_split. Each pixel is a rectangle, its first bin on the pair's first chromosome. With a symmetric
 * matrix the file holds one triangle of it: a pixel off the diagonal is also written mirrored, in the same quad tree
 * in a cis pair and in the quad tree of the opposite pair in a trans pair.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <new>
#include <string>
#include <vector>

#include "rdbinterval.h"
#include "rdbutils.h"

#include "GenomeTrackRects.h"
#include "GTrack2DImport.h"

using namespace std;
using namespace rdb;

// GenomeTrackImportWig.cpp
void verify_chroms_matched(const GenomeChromKey &chromkey, const char *fname, const UnknownChroms &unknown, uint64_t num_matched, SEXP envir);
string format_chrom_names(const vector<string> &names, uint64_t total, bool truncated);
string format_alias_hint(SEXP envir);

namespace {

// A record of the intermediate files: the ids of the two bins (0-based) and the value
struct PixelRecord {
	uint32_t bin1;
	uint32_t bin2;
	float    val;
};

const int64_t PIXEL_RECORD_SIZE = sizeof(PixelRecord);

// Peak memory of building a chromosome pair, in bytes per pixel (see pair_mem): two rectangles, the pixel and its
// mirror image, in one quad tree or in two
const uint64_t PIXEL_MEM = 2 * RECT_MEM;

// How many names the refusal of a file with unknown chromosomes lists
const size_t MAX_LISTED_CHROMS = 50;

struct CoolBins {
	vector<int64_t> start;
	vector<int64_t> end;
	bool            symmetric;
};

// Number of rectangles in the (larger) quad tree of a pixel
int64_t pixel_num_rects(const CoolBins &bins, const PairFiles &pair_files)
{
	return bins.symmetric && pair_files.chromid1 == pair_files.chromid2 ? 2 : 1;
}

int64_t pixels_num_subtrees(const IntervUtils &iu, const CoolBins &bins, const PairFiles &pair_files)
{
	return pair_num_subtrees(iu, pair_files.size / PIXEL_RECORD_SIZE * pixel_num_rects(bins, pair_files), RECT_MEM);
}

// Calls f(rectangle, value) on every pixel of the intermediate files, in order, and deletes each file once it is read
template <typename F>
void for_each_pixel(const IntervUtils &iu, const CoolBins &bins, const PairFiles &pair_files, F f)
{
	const int64_t size1 = iu.get_chromkey().get_chrom_size(pair_files.chromid1);
	const int64_t size2 = iu.get_chromkey().get_chrom_size(pair_files.chromid2);

	auto check_bin = [&](uint32_t bin, int chromid, int64_t size) {
		if (bin >= bins.end.size())
			verror("Invalid bin %u in an intermediate file", bin);
		if (bins.end[bin] > size)
			verror("The bin (%s, %ld, %ld) of the cooler file exceeds the chromosome's size in the database, %ld",
				   iu.id2chrom(chromid).c_str(), (long)bins.start[bin], (long)bins.end[bin], (long)size);
	};

	for (const string &fname : pair_files.files) {
		BufferedFile file;
		PixelRecord rec;

		if (file.open(fname.c_str(), "r"))
			verror("Opening an intermediate file %s: %s\n", fname.c_str(), strerror(errno));

		while (file.read(&rec, sizeof(rec)) == sizeof(rec)) {
			check_bin(rec.bin1, pair_files.chromid1, size1);
			check_bin(rec.bin2, pair_files.chromid2, size2);
			f(Rectangle(bins.start[rec.bin1], bins.start[rec.bin2], bins.end[rec.bin1], bins.end[rec.bin2]), rec.val);
			check_interrupt();
		}
		if (file.error())
			verror("Reading file %s: %s\n", fname.c_str(), strerror(errno));
		file.close();
		unlink(fname.c_str());
	}
}

// Calls f on the rectangle, and on its mirror image if a cis pair holds it too
template <typename F>
void with_mirror(const CoolBins &bins, const PairFiles &pair_files, const Rectangle &rect, F f)
{
	f(rect);
	if (pixel_num_rects(bins, pair_files) == 2 && !(rect.x1 == rect.y1 && rect.x2 == rect.y2))
		f(Rectangle(rect.y1, rect.x1, rect.y2, rect.x2));
}

// STAGE 2 for a chromosome pair whose quad tree has several subtrees. The subtree files hold intervals, mirrored in
// a cis pair. Returns the number of pixels that the memory of the pair is estimated by: those of the largest subtree
// and those that cross a subtree border, which the serializer keeps until the pair ends.
uint64_t split_pair(const IntervUtils &iu, const string &dirname, const CoolBins &bins, const PairFiles &pair_files)
{
	int chromid1 = pair_files.chromid1;
	int chromid2 = pair_files.chromid2;
	int64_t num_subtrees = pixels_num_subtrees(iu, bins, pair_files);
	Rectangles subarenas = RectsQuadTreeCachedSerializer::split_arena(0, 0, iu.get_chromkey().get_chrom_size(chromid1),
																	   iu.get_chromkey().get_chrom_size(chromid2), num_subtrees);
	BufferedFiles subtrees_files(num_subtrees);
	vector<uint64_t> num_records(num_subtrees, 0);
	uint64_t num_border = 0;

	for (uint64_t i = 0; i < subtrees_files.size(); ++i) {
		string fname = subtree_file_name(dirname, chromid1, chromid2, i);

		subtrees_files[i] = new BufferedFile();
		if (subtrees_files[i]->open(fname.c_str(), "w"))
			verror("Opening an intermediate file %s: %s\n", fname.c_str(), strerror(errno));
	}

	for_each_pixel(iu, bins, pair_files, [&](const Rectangle &pixel, float val) {
		with_mirror(bins, pair_files, pixel, [&](const Rectangle &rect) {
			for (size_t i = 0; i < subarenas.size(); ++i) {
				if (rect.do_intersect(subarenas[i])) {
					write_interval(*subtrees_files[i], rect.x1, rect.x2, rect.y1, rect.y2, val);
					num_records[i]++;
					num_border += !rect.is_inside(subarenas[i]);
					break;
				}
			}
		});
	});

	for (uint64_t i = 0; i < subtrees_files.size(); ++i) {
		if (subtrees_files[i]->close())
			verror("Writing an intermediate file %s: %s\n", subtrees_files[i]->file_name().c_str(), strerror(errno));
	}

	uint64_t num_rects = *max_element(num_records.begin(), num_records.end()) + num_border;
	return num_rects / pixel_num_rects(bins, pair_files) + 1;
}

// STAGE 3 for one chromosome pair: builds its quad tree, and that of the opposite pair in a trans pair of a
// symmetric matrix, from its intermediate files, or from its subtree files if split_pair split it.
void write_pair(const IntervUtils &iu, const string &dirname, const CoolBins &bins, const PairFiles &pair_files)
{
	int chromid1 = pair_files.chromid1;
	int chromid2 = pair_files.chromid2;
	int64_t size1 = iu.get_chromkey().get_chrom_size(chromid1);
	int64_t size2 = iu.get_chromkey().get_chrom_size(chromid2);
	int64_t num_subtrees = pixels_num_subtrees(iu, bins, pair_files);
	bool both_pairs = bins.symmetric && chromid1 != chromid2;

	GenomeTrackRectsRects gtrack1(iu.get_track_chunk_size(), iu.get_track_num_chunks());
	GenomeTrackRectsRects gtrack2(iu.get_track_chunk_size(), iu.get_track_num_chunks());
	RectsQuadTreeCachedSerializer serializer1, serializer2;
	string filename = dirname + "/" + GenomeTrack::get_2d_filename(iu.get_chromkey(), chromid1, chromid2);

	gtrack1.init_write(filename.c_str(), chromid1, chromid2);
	gtrack1.init_serializer(serializer1, 0, 0, size1, size2, num_subtrees, true);

	if (both_pairs) {
		filename = dirname + "/" + GenomeTrack::get_2d_filename(iu.get_chromkey(), chromid2, chromid1);
		gtrack2.init_write(filename.c_str(), chromid2, chromid1);
		gtrack2.init_serializer(serializer2, 0, 0, size2, size1, num_subtrees, true);
	}

	auto insert = [&](const Rectangle &rect, float val) {
		serializer1.insert(RectsQuadTree::ValueType(rect.x1, rect.y1, rect.x2, rect.y2, val));
		if (both_pairs)
			serializer2.insert(RectsQuadTree::ValueType(rect.y1, rect.x1, rect.y2, rect.x2, val));
	};

	if (num_subtrees > 1) {
		for (int64_t i = 0; i < num_subtrees; ++i) {
			vector<string> srcs(1, subtree_file_name(dirname, chromid1, chromid2, i));

			for_each_interval(srcs, [&](int64_t start1, int64_t end1, int64_t start2, int64_t end2, float val) {
				insert(Rectangle(start1, start2, end1, end2), val);
			});
		}
	} else {
		for_each_pixel(iu, bins, pair_files, [&](const Rectangle &pixel, float val) {
			with_mirror(bins, pair_files, pixel, [&](const Rectangle &rect) { insert(rect, val); });
		});
	}

	serializer1.end();
	if (both_pairs)
		serializer2.end();
}

const char *string_arg(SEXP x)
{
	if (!Rf_isString(x) || Rf_length(x) != 1)
		verror("Invalid cooler import arguments");
	return CHAR(STRING_ELT(x, 0));
}

}

extern "C" {

// The database's chromosome id of each chromosome of a cooler file (aliases resolved), -1 where the database does not
// have it. _lengths: the sizes the file gives them. An error if no name is known, if one is not and _skip_unknown is
// FALSE, and if two are one chromosome; a warning if sizes differ.
SEXP C_cool_chroms(SEXP _names, SEXP _lengths, SEXP _srcname, SEXP _skip_unknown, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_names) || !Rf_isReal(_lengths) || Rf_length(_lengths) != Rf_length(_names) || !is_true_or_false(_skip_unknown))
			verror("Invalid cooler import arguments");

		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		const char *srcname = string_arg(_srcname);
		int num_chroms = Rf_length(_names);
		UnknownChroms unknown;
		map<int, string> matched;       // chromosome id -> its name in the file
		vector<string> missing;
		vector<string> mismatches;
		uint64_t num_missing = 0;
		uint64_t num_mismatches = 0;
		string duplicate;
		SEXP answer = rprotect_ptr(RSaneAllocVector(INTSXP, num_chroms));

		for (int i = 0; i < num_chroms; ++i) {
			const char *chrom = CHAR(STRING_ELT(_names, i));
			int chromid = chromkey.find_chromid(chrom);

			INTEGER(answer)[i] = chromid < 0 ? -1 : chromid;
			if (chromid < 0) {
				unknown.record(chrom);
				if (++num_missing <= MAX_LISTED_CHROMS)
					missing.push_back(chrom);
				continue;
			}

			auto res = matched.insert(make_pair(chromid, string(chrom)));
			if (!res.second && duplicate.empty())
				duplicate = "Chromosomes " + res.first->second + " and " + chrom + " of " + srcname + " are both chromosome " +
					iu.id2chrom(chromid) + " of the database";

			int64_t size = chromkey.get_chrom_size(chromid);
			if (REAL(_lengths)[i] != (double)size && ++num_mismatches <= (uint64_t)UnknownChroms::MAX_REPORTED) {
				char buf[200];

				snprintf(buf, sizeof(buf), " (%.0f bp in the file, %lld in the database)", REAL(_lengths)[i], (long long)size);
				mismatches.push_back(chrom + string(buf));
			}
		}

		verify_chroms_matched(chromkey, srcname, unknown, matched.size(), _envir);
		if (num_missing && !LOGICAL(_skip_unknown)[0])
			verror("%llu chromosome(s) of %s do not exist in the genome database: %s. To import the others, pass "
				   "skip_unknown_chroms = TRUE. %s",
				   (unsigned long long)num_missing, srcname, format_chrom_names(missing, num_missing, false).c_str(),
				   format_alias_hint(_envir).c_str());
		if (!duplicate.empty())
			verror("%s", duplicate.c_str());
		if (num_mismatches) {
			string msg = string(srcname) + " gives other chromosome sizes than the genome database for " +
				format_chrom_names(mismatches, num_mismatches, false) + ": it may have been made from another assembly";

			add_pending_diagnostic(_envir, "warning", msg.c_str());
		}
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}

	return R_NilValue;
}

// Adds pixels to the intermediate files of their chromosome pairs in _dirname, in their order: the ids of their bins
// (0-based) and their counts, as doubles. _weights: the factor of each bin by which its counts are multiplied, or
// NULL. _bin_chroms: the chromosome id of each bin, -1 for the bins to skip. Pixels whose value is 0 or not finite
// are left out. Of a symmetric matrix, the first bin is that of the smaller chromosome id.
SEXP C_cool_split(SEXP _dirname, SEXP _bin1, SEXP _bin2, SEXP _counts, SEXP _weights, SEXP _bin_chroms, SEXP _symmetric, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		uint64_t num_pixels = Rf_xlength(_bin1);
		uint64_t num_bins = Rf_xlength(_bin_chroms);

		if (!Rf_isReal(_bin1) || !Rf_isReal(_bin2) || !Rf_isReal(_counts) || (uint64_t)Rf_xlength(_bin2) != num_pixels ||
			(uint64_t)Rf_xlength(_counts) != num_pixels || !Rf_isInteger(_bin_chroms) || num_bins > UINT32_MAX ||
			(!Rf_isNull(_weights) && (!Rf_isReal(_weights) || (uint64_t)Rf_xlength(_weights) != num_bins)) || !is_true_or_false(_symmetric))
			verror("Invalid cooler import arguments");

		const string dirname = string_arg(_dirname);
		const double *ids1 = REAL(_bin1);
		const double *ids2 = REAL(_bin2);
		const double *counts = REAL(_counts);
		const double *weights = Rf_isNull(_weights) ? NULL : REAL(_weights);
		const int *bin_chroms = INTEGER(_bin_chroms);
		bool symmetric = LOGICAL(_symmetric)[0];
		map<pair<int, int>, vector<PixelRecord>> records;
		vector<PixelRecord> *pair_records = NULL;
		pair<int, int> last_pair(-1, -1);

		for (uint64_t i = 0; i < num_pixels; ++i) {
			if (!(ids1[i] >= 0 && ids1[i] < num_bins && ids2[i] >= 0 && ids2[i] < num_bins))
				verror("The pixel table names bins that the bin table does not have");

			uint32_t bin1 = (uint32_t)ids1[i];
			uint32_t bin2 = (uint32_t)ids2[i];
			double val = counts[i];

			if (weights) {
				val *= weights[bin1];
				val *= weights[bin2];
			}
			if (!std::isfinite(val) || !val || bin_chroms[bin1] < 0 || bin_chroms[bin2] < 0)
				continue;
			if (symmetric && bin_chroms[bin1] > bin_chroms[bin2])
				swap(bin1, bin2);

			pair<int, int> chroms(bin_chroms[bin1], bin_chroms[bin2]);
			if (chroms != last_pair) {
				pair_records = &records[chroms];
				last_pair = chroms;
			}
			pair_records->push_back(PixelRecord{bin1, bin2, (float)val});
		}
		check_interrupt();

		for (const auto &chroms_records : records) {
			const pair<int, int> &chroms = chroms_records.first;
			const vector<PixelRecord> &pixels = chroms_records.second;
			string filename = pair_file_name(dirname, chroms.first, chroms.second, 0);
			BufferedFile file;

			if (file.open(filename.c_str(), "ab"))
				verror("Writing an intermediate file %s: %s\n", filename.c_str(), strerror(errno));
			uint64_t size = pixels.size() * sizeof(PixelRecord);
			if (file.write(pixels.data(), size) != size || file.close())
				verror("Writing an intermediate file %s: %s\n", filename.c_str(), strerror(errno));
			check_interrupt();
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}

	return R_NilValue;
}

// Writes the pair files of a RECTS track into _dirname from the intermediate files that C_cool_split left there and
// removes them. _starts and _ends: the coordinates of the bins. _symmetric: each pixel is written mirrored too.
// Returns whether there was a pixel to write.
SEXP C_cool_import(SEXP _dirname, SEXP _starts, SEXP _ends, SEXP _symmetric, SEXP _envir)
{
	try {
		string dirname;
		CoolBins bins;
		vector<PairFiles> pairs;

		{
			RdbInitializer rdb_init;

			dirname = string_arg(_dirname);
			if (!Rf_isReal(_starts) || !Rf_isReal(_ends) || Rf_xlength(_starts) != Rf_xlength(_ends) || !is_true_or_false(_symmetric))
				verror("Invalid cooler import arguments");
			bins.start.assign(REAL(_starts), REAL(_starts) + Rf_xlength(_starts));
			bins.end.assign(REAL(_ends), REAL(_ends) + Rf_xlength(_ends));
			bins.symmetric = LOGICAL(_symmetric)[0];
			pairs = list_pair_files(dirname);
		}

		if (!pairs.empty())
			split_and_build(_envir, pairs, PIXEL_RECORD_SIZE,
				[&](IntervUtils &iu, const PairFiles &pair_files) { return pixels_num_subtrees(iu, bins, pair_files); },
				[&](IntervUtils &iu, const PairFiles &pair_files) { return split_pair(iu, dirname, bins, pair_files); },
				PIXEL_MEM,
				[&](IntervUtils &iu, const PairFiles &pair_files) { write_pair(iu, dirname, bins, pair_files); });

		return Rf_ScalarLogical(!pairs.empty());
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	} catch (const std::exception &e) {
		rerror("%s", e.what());
	}

	return R_NilValue;
}

}
