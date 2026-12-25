/*
 * GenomeTrack2DIndexedFormat.cpp
 *
 * Converts per-chromosome-pair 2D tracks (RECTS/POINTS) to indexed format
 * (track.dat + track.idx). Uses raw byte copy of per-pair files.
 */

#include <cstdint>
#include <errno.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#include <vector>
#include <string>
#include <algorithm>
#include <memory>

#include "GenomeTrack.h"
#include "ReplaceFile.h"
#include "TrackIndex2D.h"
#include "CRC64.h"
#include "BufferedFile.h"
#include "TGLException.h"
#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

// Helper function to copy file contents (raw byte copy)
static bool copy_file_contents_2d(const string &src, FILE *dest, uint64_t &bytes_written) {
    FILE *src_fp = fopen(src.c_str(), "rb");
    if (!src_fp) {
        TGLError<GenomeTrack>("Failed to open %s: %s", src.c_str(), strerror(errno));
    }

    // Get file size
    if (fseek(src_fp, 0, SEEK_END) != 0) {
        fclose(src_fp);
        TGLError<GenomeTrack>("Failed to seek to end of %s", src.c_str());
    }
    uint64_t file_size = ftello(src_fp);
    if (fseek(src_fp, 0, SEEK_SET) != 0) {
        fclose(src_fp);
        TGLError<GenomeTrack>("Failed to seek to start of %s", src.c_str());
    }

    // Copy in chunks
    const size_t BUFFER_SIZE = 1024 * 1024; // 1MB buffer
    char *buffer = new char[BUFFER_SIZE];
    uint64_t total_read = 0;

    while (total_read < file_size) {
        size_t to_read = min((uint64_t)BUFFER_SIZE, file_size - total_read);
        size_t read_bytes = fread(buffer, 1, to_read, src_fp);
        if (read_bytes != to_read) {
            delete[] buffer;
            fclose(src_fp);
            TGLError<GenomeTrack>("Failed to read from %s", src.c_str());
        }

        size_t written = fwrite(buffer, 1, read_bytes, dest);
        if (written != read_bytes) {
            delete[] buffer;
            fclose(src_fp);
            TGLError<GenomeTrack>("Failed to write to track.dat");
        }

        total_read += read_bytes;
    }

    delete[] buffer;
    fclose(src_fp);
    bytes_written = file_size;
    return true;
}

extern "C" {

SEXP gtrack2d_convert_to_indexed(SEXP _track, SEXP _remove_old, SEXP _envir) {
    // Declare paths outside try block for cleanup access
    string dat_path_tmp;
    string idx_path_tmp;
    // the index and data of an indexed track, set aside until the new ones are in place
    string old_idx_path;
    string old_dat_path;

    try {
        RdbInitializer rdb_init;

        // Parse arguments
        if (!Rf_isString(_track) || Rf_length(_track) != 1) {
            verror("Track name must be a string");
        }
        string track = CHAR(STRING_ELT(_track, 0));

        bool remove_old = Rf_asLogical(_remove_old);

        // Get track directory, where every reader finds the track (also after gdir.cd())
        string track_dir = track2path(_envir, track);

        // Get chromosome key for resolving chrom names
        IntervUtils iu(_envir);
        const GenomeChromKey &chromkey = iu.get_chromkey();

        // Determine track type (must be RECTS or POINTS)
        GenomeTrack::Type track_type_enum = GenomeTrack::get_type(track_dir.c_str(), chromkey);
        MishaTrack2DType track_type_2d = MishaTrack2DType::RECTS; // initialized to suppress warning

        switch (track_type_enum) {
            case GenomeTrack::RECTS:
                track_type_2d = MishaTrack2DType::RECTS;
                break;
            case GenomeTrack::POINTS:
                track_type_2d = MishaTrack2DType::POINTS;
                break;
            default:
                verror("Only 2D tracks (rectangles, points) can be converted with this function");
        }

        // Check if already in indexed format
        string idx_path = track_dir + "/track.idx";
        string dat_path = track_dir + "/track.dat";
        struct stat st;
        if (stat(idx_path.c_str(), &st) == 0) {
            string extract_error;
            vector<string> extracted;
            // Already indexed. Before removing, check if per-pair files exist.
            // If not (removed by previous remove.old=TRUE), extract them from track.dat.
            try {
                auto old_idx = TrackIndex2D::get_track_index_2d(track_dir);
                if (old_idx && old_idx->is_loaded()) {
                    // Check which per-pair files exist
                    bool have_pair_files = false;
                    string missing_pair_file;
                    // the files the packing below finds, also those named by aliases (e.g. "2-X" for chr2-chrX)
                    const GenomeTrack::ChromFiles pair_files(chromkey, track_dir, true);
                    for (const auto &entry : old_idx->entries()) {
                        if (pair_files.exists(entry.chrom1_id, entry.chrom2_id))
                            have_pair_files = true;
                        else if (missing_pair_file.empty())
                            missing_pair_file = GenomeTrack::get_2d_filename(chromkey, entry.chrom1_id, entry.chrom2_id);
                    }

                    // Only some of the pairs have a file: packing them would replace track.dat, and lose the data of
                    // the other pairs. Refuse before anything is changed.
                    if (have_pair_files && !missing_pair_file.empty())
                        extract_error = "Track " + track + " is indexed and has per-pair files for only some of its chromosome pairs (" +
                            missing_pair_file + " is one that is missing): converting it would lose the data of the pairs without a file. "
                            "Remove the per-pair files and run it again to extract all the pairs from track.dat.";

                    if (!have_pair_files) {
                        // Extract per-pair data from track.dat back to per-pair files
                        unique_ptr<FILE, int (*)(FILE *)> dat_fp(fopen(dat_path.c_str(), "rb"), fclose);
                        if (dat_fp) {
                            for (const auto &entry : old_idx->entries()) {
                                string pair_file = track_dir + "/" + GenomeTrack::get_2d_filename(chromkey, entry.chrom1_id, entry.chrom2_id);
                                vector<char> buf(entry.length);
                                if (fseek(dat_fp.get(), entry.offset, SEEK_SET) || fread(buf.data(), 1, entry.length, dat_fp.get()) != entry.length) {
                                    extract_error = "Failed to read " + dat_path;
                                    break;
                                }
                                FILE *pf = fopen(pair_file.c_str(), "wb");
                                if (pf)
                                    extracted.push_back(pair_file);
                                bool written = pf && fwrite(buf.data(), 1, entry.length, pf) == entry.length;
                                if ((pf && fclose(pf)) || !written) {
                                    extract_error = "Failed to write " + pair_file + ": " + strerror(errno);
                                    break;
                                }
                            }
                        }
                    }
                }
            } catch (const bad_alloc &) {
                extract_error = "Out of memory extracting the pairs of " + dat_path;
            } catch (...) {
                // If index is corrupted, just proceed - per-pair files might still exist
                if (!extracted.empty())
                    extract_error = "Failed to extract the pairs of " + dat_path;
            }
            // Pairs cut short or missing (a full disk, too little memory) would be packed as they are and the old data
            // removed, also by a later run, which does not extract again when it finds pair files
            if (!extract_error.empty()) {
                for (const string &file : extracted)
                    unlink(file.c_str());
                TGLError<GenomeTrack>("%s", extract_error.c_str());
            }

            // Set the old index and data aside, hidden from the listing; they are put back if the conversion fails
            if (rename(idx_path.c_str(), (track_dir + "/.track.idx.old").c_str()))
                TGLError<GenomeTrack>("Failed to rename %s: %s", idx_path.c_str(), strerror(errno));
            old_idx_path = track_dir + "/.track.idx.old";
            old_dat_path = track_dir + "/.track.dat.old";
            rename(dat_path.c_str(), old_dat_path.c_str());
            // Clear the index cache so stale entries are not used
            TrackIndex2D::clear_cache();
        }

        // The per-pair files, listed once. Not the call's listing: the conversion writes into the directory.
        const GenomeTrack::ChromFiles files(chromkey, track_dir);
        for (const GenomeTrack::ChromFiles::File &file : files.files()) {
            if (!file.link && file.chromid1 < 0)
                verror("Track %s: file %s is not named by a chromosome pair", track.c_str(), file.name.c_str());
        }

        // Sorted by (chromid1, chromid2) for deterministic output
        const vector<pair<int, int>> chrom_pairs = files.chrom_pairs();

        if (chrom_pairs.empty()) {
            verror("No valid chromosome pair files found in track directory %s", track_dir.c_str());
        }

        // Prepare temporary file paths
        dat_path_tmp = staging_name(track_dir + "/track.dat");
        idx_path_tmp = staging_name(track_dir + "/track.idx");

        // Open temporary data file
        FILE *dat_fp = fopen(dat_path_tmp.c_str(), "wb");
        if (!dat_fp) {
            TGLError<GenomeTrack>("Failed to create %s: %s", dat_path_tmp.c_str(), strerror(errno));
        }

        // Collect index entries and concatenate pair file contents
        vector<Track2DPairEntry> entries;
        uint64_t current_offset = 0;

        for (const auto &chrom_pair : chrom_pairs) {
            int chromid1 = chrom_pair.first;
            int chromid2 = chrom_pair.second;
            string pair_file = files.path(chromid1, chromid2);

            Track2DPairEntry entry(chromid1, chromid2, current_offset, 0);

            uint64_t bytes_written = 0;
            if (copy_file_contents_2d(pair_file, dat_fp, bytes_written)) {
                entry.length = bytes_written;
                current_offset += bytes_written;
            }

            entries.push_back(entry);
        }

        // Check the writes, the size of track.dat and the index while they are still in the temporary files:
        // once they are renamed into place, the per-pair files and the old index and data are removed.
        int dat_err = fclose_synced(dat_fp);
        if (dat_err) {
            TGLError<GenomeTrack>("Failed to write %s: %s", dat_path_tmp.c_str(), strerror(dat_err));
        }

        struct stat dat_stat;
        if (stat(dat_path_tmp.c_str(), &dat_stat) != 0) {
            TGLError<GenomeTrack>("Failed to stat %s after conversion", dat_path_tmp.c_str());
        }

        if ((uint64_t)dat_stat.st_size != current_offset) {
            TGLError<GenomeTrack>("track.dat size mismatch: expected %llu bytes, got %llu bytes",
                (unsigned long long)current_offset, (unsigned long long)dat_stat.st_size);
        }

        // Write index file using TrackIndex2D::write_index()
        TrackIndex2D::write_index(idx_path_tmp, track_type_2d, entries);

        // Validate by loading the index and checking entries
        TrackIndex2D loaded_idx;
        if (!loaded_idx.load(idx_path_tmp) || !loaded_idx.is_loaded()) {
            TGLError<GenomeTrack>("Failed to validate 2D track index after conversion for %s", track_dir.c_str());
        }

        if (loaded_idx.num_entries() != entries.size()) {
            TGLError<GenomeTrack>("2D track index entry count mismatch: expected %u, got %u",
                (unsigned)entries.size(), (unsigned)loaded_idx.num_entries());
        }

        // Verify each entry matches
        for (const auto &entry : entries) {
            const Track2DPairEntry *loaded_entry = loaded_idx.get_entry(entry.chrom1_id, entry.chrom2_id);
            if (!loaded_entry) {
                TGLError<GenomeTrack>("2D track index missing pair (%u,%u) after conversion",
                    entry.chrom1_id, entry.chrom2_id);
            }
            if (loaded_entry->offset != entry.offset || loaded_entry->length != entry.length) {
                TGLError<GenomeTrack>("2D track index offset/length mismatch for pair (%u,%u): "
                    "expected offset=%llu length=%llu, got offset=%llu length=%llu",
                    entry.chrom1_id, entry.chrom2_id,
                    (unsigned long long)entry.offset, (unsigned long long)entry.length,
                    (unsigned long long)loaded_entry->offset, (unsigned long long)loaded_entry->length);
            }
        }

        // Atomic rename: track.dat first, then track.idx
        if (rename(dat_path_tmp.c_str(), dat_path.c_str()) != 0) {
            TGLError<GenomeTrack>("Failed to rename %s to %s: %s",
                dat_path_tmp.c_str(), dat_path.c_str(), strerror(errno));
        }

        if (rename(idx_path_tmp.c_str(), idx_path.c_str()) != 0) {
            TGLError<GenomeTrack>("Failed to rename %s to %s: %s",
                idx_path_tmp.c_str(), idx_path.c_str(), strerror(errno));
        }
        TrackIndex2D::clear_cache();

        // Remove old per-pair files if requested, also those that the packed ones hid
        if (remove_old) {
            for (const GenomeTrack::ChromFiles::File &file : files.files()) {
                if (!file.link || file.chromid1 >= 0)  // not a symlink the conversion ignored
                    unlink((track_dir + "/" + file.name).c_str());
            }
        }

        if (!old_idx_path.empty()) {
            unlink(old_idx_path.c_str());
            unlink(old_dat_path.c_str());
        }

        return R_NilValue;

    } catch (TGLException &e) {
        // The conversion failed: the old index and data come back
        if (!old_idx_path.empty()) {
            string dir = old_idx_path.substr(0, old_idx_path.rfind('/'));
            rename(old_dat_path.c_str(), (dir + "/track.dat").c_str());
            rename(old_idx_path.c_str(), (dir + "/track.idx").c_str());
            TrackIndex2D::clear_cache();
        }
        // Clean up temporary files on error
        if (!dat_path_tmp.empty()) unlink(dat_path_tmp.c_str());
        if (!idx_path_tmp.empty()) unlink(idx_path_tmp.c_str());
        verror("%s", e.msg());
    } catch (const bad_alloc &e) {
        // The conversion failed: the old index and data come back
        if (!old_idx_path.empty()) {
            string dir = old_idx_path.substr(0, old_idx_path.rfind('/'));
            rename(old_dat_path.c_str(), (dir + "/track.dat").c_str());
            rename(old_idx_path.c_str(), (dir + "/track.idx").c_str());
            TrackIndex2D::clear_cache();
        }
        // Clean up temporary files on error
        if (!dat_path_tmp.empty()) unlink(dat_path_tmp.c_str());
        if (!idx_path_tmp.empty()) unlink(idx_path_tmp.c_str());
        verror("Out of memory");
    }

    return R_NilValue;
}

} // extern "C"
