#include <algorithm>
#include <atomic>
#include <cstdint>
#include <dirent.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>

#include "rdbutils.h"
#include "WorkerThreads.h"

using namespace std;
using namespace rdb;

namespace {

// A directory of the scan: its path, the directory it was found in (-1 for the root of the scan), and its
// device and inode, by which a link that leads back to one of the directories above it is found
struct ScanDir {
	string path;
	int    parent;
	dev_t  dev;
	ino_t  ino;
};

// What a directory holds: the tracks and interval sets (paths), the entries that are directories to be
// scanned, and the entries that may be such directories (links, and all entries where the listing gives no
// types), which stat() tells
struct ScanListing {
	vector<string> tracks;
	vector<string> intervs;
	vector<string> dirs;
	vector<string> unknown;
};

bool has_ext(const char *name, size_t len, const string &ext)
{
	return len > ext.size() && !strcmp(name + len - ext.size(), ext.c_str());
}

// Calls work(i) for each i below n, by up to 16 threads when n is over one
template <class Work> void for_each_in_threads(size_t n, const Work &work)
{
	atomic<size_t> next{0};
	run_in_threads((unsigned)min<size_t>(16, n), [&]() {
		for (size_t i = next.fetch_add(1); i < n; i = next.fetch_add(1))
			work(i);
	});
}

// The tracks and the interval sets under dir, as paths. An entry named *.track or *.interv is a track or an
// interval set unless the rest of its name has a dot, and is not looked into; any other entry with a dot in
// its name is passed over; the rest are scanned if they are directories, links to directories included,
// unless a link leads back to a directory above it. A directory that cannot be read is passed over.
// The directories of one depth are listed by several threads, and so are the entries that have to be looked
// at with stat(): on a network file system each listing and each stat() waits for the server, and a large
// database has thousands of directories. The threads call nothing of R.
void scan_tracks_n_intervals(const char *root, vector<string> &tracks, vector<string> &intervs)
{
	vector<ScanDir> dirs;
	dirs.push_back({ root, -1, 0, 0 });

	for (size_t level_start = 0; level_start < dirs.size(); ) {
		size_t level_end = dirs.size();
		vector<ScanListing> listings(level_end - level_start);

		for_each_in_threads(listings.size(), [&](size_t i) {
			ScanDir &dir = dirs[level_start + i];
			ScanListing &listing = listings[i];
			DIR *d = opendir(dir.path.c_str());
			struct stat st;

			if (!d)
				return;
			if (fstat(dirfd(d), &st)) {
				closedir(d);
				return;
			}
			dir.dev = st.st_dev;
			dir.ino = st.st_ino;
			// (the directories above this one were listed before its depth was started)
			for (int iup = dir.parent; iup >= 0; iup = dirs[iup].parent) {
				if (dirs[iup].dev == dir.dev && dirs[iup].ino == dir.ino) {
					closedir(d);
					return;
				}
			}

			while (struct dirent *entry = readdir(d)) {
				const char *name = entry->d_name;
				size_t len = strlen(name);

				if (!strcmp(name, ".") || !strcmp(name, ".."))
					continue;

				bool is_track = has_ext(name, len, rdb::TRACK_FILE_EXT);
				if (is_track || has_ext(name, len, rdb::INTERV_FILE_EXT)) {
					size_t stem = len - (is_track ? rdb::TRACK_FILE_EXT : rdb::INTERV_FILE_EXT).size();
					if (find(name, name + stem, '.') == name + stem)
						(is_track ? listing.tracks : listing.intervs).push_back(dir.path + "/" + name);
					continue;
				}

				// skip directories that have "." in their names (if not skipped these names will make a mess while trying to resolve a track/interv name)
				if (find(name, name + len, '.') != name + len)
					continue;

				if (entry->d_type == DT_DIR)
					listing.dirs.push_back(dir.path + "/" + name);
				else if (entry->d_type == DT_LNK || entry->d_type == DT_UNKNOWN)
					listing.unknown.push_back(dir.path + "/" + name);
			}
			closedir(d);
		});

		vector<pair<size_t, const string *>> unknown;
		for (size_t i = 0; i < listings.size(); ++i) {
			for (const string &path : listings[i].unknown)
				unknown.push_back({ i, &path });
		}
		vector<char> is_dir(unknown.size(), 0);
		for_each_in_threads(unknown.size(), [&](size_t i) {
			struct stat st;
			is_dir[i] = !stat(unknown[i].second->c_str(), &st) && S_ISDIR(st.st_mode);
		});
		for (size_t i = 0; i < unknown.size(); ++i) {
			if (is_dir[i])
				listings[unknown[i].first].dirs.push_back(*unknown[i].second);
		}

		for (size_t i = 0; i < listings.size(); ++i) {
			tracks.insert(tracks.end(), listings[i].tracks.begin(), listings[i].tracks.end());
			intervs.insert(intervs.end(), listings[i].intervs.begin(), listings[i].intervs.end());
			for (const string &path : listings[i].dirs)
				dirs.push_back({ path, (int)(level_start + i), 0, 0 });
		}
		level_start = level_end;
	}
}

}

extern "C" {

SEXP gfind_tracks_n_intervals(SEXP _dir, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

        // check the arguments
		if (!Rf_isString(_dir) || Rf_length(_dir) != 1)
			verror("Dir argument argument is not a string");

		const char *dir = CHAR(STRING_ELT(_dir, 0));
		IntervUtils iu(_envir);

        vector<string> tracks;
        vector<string> intervs;

        scan_tracks_n_intervals(dir, tracks, intervs);

		SEXP answer;
		SEXP rtracks;
		SEXP rintervs;

		rprotect(rtracks = RSaneAllocVector(STRSXP, tracks.size()));
		for (vector<string>::iterator itrack = tracks.begin(); itrack < tracks.end(); ++itrack) {
			itrack->resize(itrack->size() - rdb::TRACK_FILE_EXT.size());
			for (uint64_t pos = itrack->find_first_of('/'); pos != string::npos; pos = itrack->find_first_of('/', pos + 1))
				itrack->at(pos) = '.';
			SET_STRING_ELT(rtracks, itrack - tracks.begin(), Rf_mkChar(itrack->c_str() + strlen(dir) + 1));
		}

		rprotect(rintervs = RSaneAllocVector(STRSXP, intervs.size()));
		for (vector<string>::iterator iinterv = intervs.begin(); iinterv < intervs.end(); ++iinterv) {
			iinterv->resize(iinterv->size() - rdb::INTERV_FILE_EXT.size());
			for (uint64_t pos = iinterv->find_first_of('/'); pos != string::npos; pos = iinterv->find_first_of('/', pos + 1))
				iinterv->at(pos) = '.';
			SET_STRING_ELT(rintervs, iinterv - intervs.begin(), Rf_mkChar(iinterv->c_str() + strlen(dir) + 1));
		}

		rprotect(answer = RSaneAllocVector(VECSXP, 2));
		SET_VECTOR_ELT(answer, 0, rtracks);
		SET_VECTOR_ELT(answer, 1, rintervs);

		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

}
