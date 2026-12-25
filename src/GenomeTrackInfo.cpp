/*
 * GenomeTrackInfo.cpp
 *
 *  Created on: Feb 20, 2012
 *      Author: hoichman
 */

#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>

#include "rdbutils.h"
#include "GenomeTrack.h"
#include "GenomeTrackFixedBin.h"
#include "TrackIndex.h"
#include "TrackIndex2D.h"

using namespace std;
using namespace rdb;

extern "C" {

SEXP gtrackinfo(SEXP _track, SEXP _validate, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		// check the arguments
		if (!Rf_isString(_track) || Rf_length(_track) != 1)
			verror("Track argument is not a string");

		bool validate = Rf_asLogical(_validate);

		const char *full_track_str = CHAR(STRING_ELT(_track, 0));

		enum { TYPE, DIM, SIZE, FORMAT, NUM_COLS };

		IntervUtils iu(_envir);
		SEXP answer, names, rtype, rdim, rsize, rformat;

		string trackpath(track2path(_envir, full_track_str));
		const GenomeTrack::ChromFiles &files = iu.get_chrom_files(trackpath);
		GenomeTrack::Type type = GenomeTrack::get_type(files);

		// Check if track uses indexed format
		string idx_path = trackpath + "/track.idx";
		struct stat idx_stat;
		bool is_indexed = (stat(idx_path.c_str(), &idx_stat) == 0);

		// If validation requested and track is indexed, validate the index file: a 2D track's
		// track.idx is a 2D index, with a header of its own
		if (validate && is_indexed) {
			const bool loaded = GenomeTrack::is_2d(type) ? TrackIndex2D().load(idx_path) : TrackIndex().load(idx_path);
			if (!loaded) {
				// Index exists but failed to load - this indicates corruption
				verror("Track index file exists but could not be loaded: %s", idx_path.c_str());
			}
		}

		// The type of an indexed track is that of its index, or sparse when the index cannot be read: an
		// empty track. A damaged index is an error, that of its reader.
		if (is_indexed && GenomeTrack::is_1d(type))
			GenomeTrack::get_track_index(trackpath);

		if (type == GenomeTrack::FIXED_BIN) {
			enum { BINSIZE = NUM_COLS, NUM_FIXED_BIN_COLS };

            answer = rprotect_ptr(RSaneAllocVector(VECSXP, NUM_FIXED_BIN_COLS));
            names = rprotect_ptr(RSaneAllocVector(STRSXP, NUM_FIXED_BIN_COLS));

			GenomeTrackFixedBin gtrack;
			const GIntervals &all_genome_intervs = iu.get_all_genome_intervs_cached1d();
			char filename[FILENAME_MAX];
            SEXP rbinsize;

			// gtrack.info probes a single chromosome just to read bin_size,
			// which is invariant across chromosomes. By convention it uses the
			// genome's first chrom, but a per-chromosome track may legitimately
			// have no file for that chrom (an empty contig / scaffold with no
			// signal). Probing it would error with "No such file or directory"
			// (and breaks gtrack.copy, which calls gtrack.info on the source).
			// Fall back to the first chrom that actually has a per-chrom file.
			// Indexed tracks have no per-chrom files at all and handle empty
			// leading chroms inside init_read (see GenomeTrackFixedBin.cpp), so
			// keep their original behavior of probing the first chrom.
			int probe_chromid = all_genome_intervs.front().chromid;
			if (!is_indexed) {
				for (GIntervals::const_iterator iinterv = all_genome_intervs.begin(); iinterv != all_genome_intervs.end(); ++iinterv) {
					if (files.exists(iinterv->chromid)) {
						probe_chromid = iinterv->chromid;
						break;
					}
				}
			}
			snprintf(filename, sizeof(filename), "%s", files.path(probe_chromid).c_str());

			gtrack.init_read(filename, probe_chromid);
            rbinsize = rprotect_ptr(Rf_ScalarInteger(gtrack.get_bin_size()));
			SET_VECTOR_ELT(answer, BINSIZE, rbinsize);
			SET_STRING_ELT(names, BINSIZE, Rf_mkChar("bin.size"));
		} else {
            answer = rprotect_ptr(RSaneAllocVector(VECSXP, NUM_COLS));
            names = rprotect_ptr(RSaneAllocVector(STRSXP, NUM_COLS));
		}

        rtype = rprotect_ptr(Rf_mkString(GenomeTrack::TYPE_NAMES[type]));
		SET_VECTOR_ELT(answer, TYPE, rtype);
		SET_STRING_ELT(names, TYPE, Rf_mkChar("type"));

        rdim = rprotect_ptr(Rf_ScalarInteger(GenomeTrack::is_1d(type) ? 1 : 2));
		SET_VECTOR_ELT(answer, DIM, rdim);
		SET_STRING_ELT(names, DIM, Rf_mkChar("dimensions"));

		int64_t totsize = 0;
		struct stat buf;

		if (is_indexed) {
			// For indexed tracks, sum track.dat + track.idx
			string dat_path = trackpath + "/track.dat";
			if (stat(dat_path.c_str(), &buf) == 0) {
				totsize += buf.st_size;
			}
			totsize += idx_stat.st_size;
		} else {
			// For per-chromosome tracks, sum the per-chromosome files that are not symlinks, as master listed
			// no symlinks. The files read are checked as the readers check them (a conflict, a symlink to a
			// file that cannot be reached); a symlink that cannot be reached and is not read is passed over,
			// and any other file that cannot be stat'ed stops (gtrack.copy relies on that before it removes
			// an existing destination).
			if (GenomeTrack::is_1d(type))
				files.chromids();
			else
				files.chrom_pairs();
			vector<string> paths;
			vector<int64_t> sizes;
			for (const GenomeTrack::ChromFiles::File &file : files.files())
				paths.push_back(trackpath + "/" + file.name);
			GenomeTrack::file_sizes(paths, sizes);
			for (size_t i = 0; i < paths.size(); ++i) {
				if (files.files()[i].link)
					continue;
				if (sizes[i] < 0)
					verror("Cannot stat %s: %s", paths[i].c_str(), strerror((int)-sizes[i]));
				totsize += sizes[i];
			}
		}

        rsize = rprotect_ptr(Rf_ScalarReal(totsize));
		SET_VECTOR_ELT(answer, SIZE, rsize);
		SET_STRING_ELT(names, SIZE, Rf_mkChar("size.in.bytes"));

		// Add format field
		rformat = rprotect_ptr(Rf_mkString(is_indexed ? "indexed" : "per-chromosome"));
		SET_VECTOR_ELT(answer, FORMAT, rformat);
		SET_STRING_ELT(names, FORMAT, Rf_mkChar("format"));

		Rf_setAttrib(answer, R_NamesSymbol, names);

		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

}
