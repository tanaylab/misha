#include <atomic>
#include <cstdint>
#include "GdbPublishLock.h"
#include "GenomeTrack.h"
#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"
#include "ReplaceFile.h"
#include "WorkerThreads.h"

using namespace rdb;

struct TrackIdxVal {
	int trackidx;
	string val;

	TrackIdxVal(int _trackidx, const char *_val) : trackidx(_trackidx), val(_val) {}
};

typedef list<TrackIdxVal> TrackIdxVals;

typedef unordered_map<string, TrackIdxVals> AttrsMap;

struct SortAttrs {
	bool operator()(AttrsMap::const_iterator iattr1,  AttrsMap::const_iterator iattr2) {
		return iattr1->second.size() > iattr2->second.size() || (iattr1->second.size() == iattr2->second.size() && iattr1->first < iattr2->first);
	}
};

// Why the attributes file at path cannot be replaced (an errno), or 0
static int attrs_file_access(const string &path)
{
	string target = link_target(path);

	int err = check_writable(target);
	return err && err != ENOENT ? err : check_writable(target.substr(0, target.rfind('/') + 1));
}

// Applies row itrack of the table to the attributes of a track. With replace_all only the read-only
// ones are left of those the track had. A read-only attribute is not changed: if check, a table that
// changes one is an error.
static void update_track_attrs(SEXP _attrs, SEXP _attr_names, int itrack, const char *trackname, bool replace_all,
							   const set<string> &read_only_attrs, bool check, GenomeTrack::TrackAttrs &track_attrs)
{
	if (replace_all) {
		for (GenomeTrack::TrackAttrs::iterator itrack_attr = track_attrs.begin(); itrack_attr != track_attrs.end(); ) {
			if (read_only_attrs.find(itrack_attr->first) == read_only_attrs.end())
				itrack_attr = track_attrs.erase(itrack_attr);
			else
				++itrack_attr;
		}
	}

	for (int iattr = 0; iattr < Rf_length(_attr_names); ++iattr) {
		const char *attrname = CHAR(STRING_ELT(_attr_names, iattr));
		SEXP rval = STRING_ELT(VECTOR_ELT(_attrs, iattr), itrack);
		// a missing value removes the attribute, as an empty one does
		const char *val = rval == NA_STRING ? "" : CHAR(rval);

		if (read_only_attrs.find(attrname) != read_only_attrs.end()) {
			GenomeTrack::TrackAttrs::const_iterator itrack_attr = track_attrs.find(attrname);
			if (check && (itrack_attr == track_attrs.end() ? "" : itrack_attr->second) != val)
				verror("Attempt to change read-only attribute %s for track %s", attrname, trackname);
		} else if (*val)
			track_attrs[attrname] = val;
		else
			track_attrs.erase(attrname);
	}
}

extern "C" {

SEXP gget_tracks_attrs(SEXP _tracks, SEXP _attrs, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_tracks))
			verror("Tracks argument must be a vector of strings");

		if (!Rf_isNull(_attrs) && (!Rf_isString(_attrs) || Rf_length(_attrs) < 1))
			verror("Attributes names argument must be a string");

		IntervUtils iu(_envir);
		AttrsMap attrs;

		if (!Rf_isNull(_attrs)) {
			for (int i = 0; i < Rf_length(_attrs); ++i) 
				attrs[CHAR(STRING_ELT(_attrs, i))] = TrackIdxVals();
		}

		Progress_reporter progress;
		progress.init(Rf_length(_tracks), 1);

		// The attributes files are read a batch of tracks at a time, by several threads: on a network file
		// system each is an open and a read that wait for the server (tens of milliseconds for a track that
		// was not looked at before). The threads call nothing of R; the paths are made here first. The
		// attributes are then taken a track after another as before, and an error is that of the first
		// track that has one.
		const int BATCH = 256;
		const int TRACKS_PER_THREAD = 4;
		const unsigned MAX_THREADS = 16;
		vector<string> paths;
		vector<GenomeTrack::TrackAttrs> batch_attrs;
		vector<string> batch_errors;

		for (int itrack = 0; itrack < Rf_length(_tracks); ++itrack) {
			if (itrack % BATCH == 0) {
				int batch_size = min(BATCH, Rf_length(_tracks) - itrack);
				paths.resize(batch_size);
				batch_attrs.assign(batch_size, GenomeTrack::TrackAttrs());
				batch_errors.assign(batch_size, string());
				for (int i = 0; i < batch_size; ++i) {
					try {
						paths[i] = track2attrs_path(_envir, CHAR(STRING_ELT(_tracks, itrack + i)));
					} catch (TGLException &e) {
						batch_errors[i] = e.msg();
					}
				}

				atomic<int> next{0};
				run_in_threads(min(MAX_THREADS, (unsigned)(batch_size / TRACKS_PER_THREAD)), [&]() {
					for (int i = next.fetch_add(1); i < batch_size; i = next.fetch_add(1)) {
						if (!batch_errors[i].empty())
							continue;
						try {
							GenomeTrack::load_attrs("", paths[i].c_str(), batch_attrs[i]);
						} catch (TGLException &e) {
							batch_errors[i] = e.msg();
						}
					}
				});
			}

			if (!batch_errors[itrack % BATCH].empty())
				TGLError("%s", batch_errors[itrack % BATCH].c_str());
			const GenomeTrack::TrackAttrs &track_attrs = batch_attrs[itrack % BATCH];

			for (GenomeTrack::TrackAttrs::const_iterator itrack_attr = track_attrs.begin(); itrack_attr != track_attrs.end(); ++itrack_attr) {
				AttrsMap::iterator iattr = attrs.find(itrack_attr->first);

				if (iattr == attrs.end()) {
					if (Rf_isNull(_attrs)) 
						iattr = attrs.insert(pair<string, TrackIdxVals>(itrack_attr->first, TrackIdxVals())).first;
					else
						continue;
				}

				iattr->second.push_back(TrackIdxVal(itrack, itrack_attr->second.c_str()));
			}
			progress.report(1);
			check_interrupt();
		}
		progress.report_last();

		if (attrs.empty()) 
			return R_NilValue;

		// if all attributes should be returned, then sort them by popularity
		vector<AttrsMap::const_iterator> sorted_attrs;

		if (Rf_isNull(_attrs)) {
			for (unordered_map<string, TrackIdxVals>::const_iterator iattr = attrs.begin(); iattr != attrs.end(); ++iattr) 
				sorted_attrs.push_back(iattr);
			sort(sorted_attrs.begin(), sorted_attrs.end(), SortAttrs());
		} else {
			for (int i = 0; i < Rf_length(_attrs); ++i) 
				sorted_attrs.push_back(attrs.find(CHAR(STRING_ELT(_attrs, i))));
		}

		SEXP rattrs, rattr;
		SEXP rrow_names, rcol_names;

		rprotect(rattrs = RSaneAllocVector(VECSXP, sorted_attrs.size()));
		Rf_setAttrib(rattrs, R_ClassSymbol, Rf_mkString("data.frame"));
		Rf_setAttrib(rattrs, R_NamesSymbol, (rcol_names = RSaneAllocVector(STRSXP, sorted_attrs.size())));
		Rf_setAttrib(rattrs, R_RowNamesSymbol, (rrow_names = RSaneAllocVector(STRSXP, Rf_length(_tracks))));

		for (int itrack = 0; itrack < Rf_length(_tracks); ++itrack)
			SET_STRING_ELT(rrow_names, itrack, STRING_ELT(_tracks, itrack));

		for (uint64_t i = 0; i < sorted_attrs.size(); ++i) {
            rprotect(rattr = RSaneAllocVector(STRSXP, Rf_length(_tracks)));

			for (int itrack = 0; itrack < Rf_length(_tracks); ++itrack) 
				SET_STRING_ELT(rattr, itrack, Rf_mkChar(""));

			for (TrackIdxVals::const_iterator iattr = sorted_attrs[i]->second.begin(); iattr != sorted_attrs[i]->second.end(); ++iattr) 
				SET_STRING_ELT(rattr, iattr->trackidx, Rf_mkChar(iattr->val.c_str()));

			SET_STRING_ELT(rcol_names, i, Rf_mkChar(sorted_attrs[i]->first.c_str()));
            SET_VECTOR_ELT(rattrs, i, rattr);
		}

		return rattrs;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gset_tracks_attrs(SEXP _attrs, SEXP _replace, SEXP _read_only_attrs, SEXP _wait, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isLogical(_replace) || Rf_length(_replace) != 1)
			verror("remove.others argument must be logical"); 

		if (!Rf_isVector(_attrs))
			verror("Invalid format of attributes");

		if (!Rf_isNull(_read_only_attrs) && !Rf_isString(_read_only_attrs))
			verror("Invalid format of read-only attributes");

		if (!Rf_isReal(_wait) || Rf_length(_wait) != 1)
			verror("Invalid time to wait for a lock");
		
		SEXP rattr_names, rtracknames;

		rattr_names = Rf_getAttrib(_attrs, R_NamesSymbol);
		rtracknames = Rf_getAttrib(_attrs, R_RowNamesSymbol);
		// Both names objects are read throughout the itrack loop below, so they must stay
		// protected for the whole call. ~RdbInitializer releases them; do NOT runprotect()
		// them here - a count-based unprotect would pop IntervUtils' ALLGENOME pin instead.
		rprotect(rattr_names);
		rprotect(rtracknames);

		if (!Rf_isString(rattr_names) || !Rf_isString(rtracknames) || Rf_length(rattr_names) != Rf_length(_attrs))
			verror("Invalid format of attributes");

		for (int iattr = 0; iattr < Rf_length(_attrs); ++iattr) {
			SEXP rattr = VECTOR_ELT(_attrs, iattr);
			if (!Rf_isString(rattr) || Rf_length(rattr) != Rf_length(rtracknames))
				verror("Invalid format of attributes");
		}

		IntervUtils iu(_envir);
		GenomeTrack::TrackAttrs track_attrs;
		Progress_reporter progress;
		progress.init(2 * (uint64_t)Rf_length(rtracknames), 1);
		set<string> read_only_attrs;
		bool replace_all = (bool)LOGICAL(_replace)[0];

		if (!Rf_isNull(_read_only_attrs)) {
			for (int i = 0; i < Rf_length(_read_only_attrs); ++i) 
				read_only_attrs.insert(CHAR(STRING_ELT(_read_only_attrs, i)));
		}

		// A table that replaces all the attributes needs none of the old ones, which may be unreadable
		bool load_old = !replace_all || !read_only_attrs.empty();
		vector<bool> skip(Rf_length(rtracknames), false);

		// every row is checked before any is written
		for (int itrack = 0; itrack < Rf_length(rtracknames); ++itrack) {
			const char *trackname = CHAR(STRING_ELT(rtracknames, itrack));
			string path = track2attrs_path(_envir, trackname);
			int access_err = attrs_file_access(path);

			track_attrs.clear();
			if (access_err)
				refresh_dir(path.substr(0, path.rfind('/') + 1));
			if (load_old)
				GenomeTrack::load_attrs(trackname, path.c_str(), track_attrs);

			GenomeTrack::TrackAttrs old_attrs(track_attrs);
			update_track_attrs(_attrs, rattr_names, itrack, trackname, replace_all, read_only_attrs, true, track_attrs);

			// attributes that cannot be written are an error only if the table changes them
			if (access_err) {
				if (!load_old || track_attrs != old_attrs)
					verror("Failed to write attributes file %s: %s", path.c_str(), strerror(access_err));
				skip[itrack] = true;
			}
			progress.report(1);
			check_interrupt();
		}

		for (int itrack = 0; itrack < Rf_length(rtracknames); ++itrack) {
			if (!skip[itrack]) {
				const char *trackname = CHAR(STRING_ELT(rtracknames, itrack));
				string path = track2attrs_path(_envir, trackname);
				AttributesLock lock(path, REAL(_wait)[0]);

				track_attrs.clear();
				if (load_old)
					GenomeTrack::load_attrs(trackname, path.c_str(), track_attrs);

				GenomeTrack::TrackAttrs old_attrs(track_attrs);
				update_track_attrs(_attrs, rattr_names, itrack, trackname, replace_all, read_only_attrs, false, track_attrs);
				if (!load_old || track_attrs != old_attrs)
					GenomeTrack::save_attrs(trackname, path.c_str(), track_attrs);
			}
			progress.report(1);
			check_interrupt();
		}
		progress.report_last();
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

}

