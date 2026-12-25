/*
 * GenomeTrackIndexedFormat.cpp
 *
 * Converts per-chromosome tracks to indexed format
 */

#include <cstdint>
#include <errno.h>
#include <fcntl.h>
#include <memory>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#include <vector>
#include <string>
#include <algorithm>

#include "GenomeTrack.h"
#include "ReplaceFile.h"
#include "TrackIndex.h"
#include "TrackIndexWriter.h"
#include "BufferedFile.h"
#include "TGLException.h"
#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

// Helper function to copy file contents
static bool copy_file_contents(const string &src, FILE *dest, uint64_t &bytes_written) {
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

    // Copy in chunks. vector, not new[]: check_interrupt() below throws, and so does
    // every TGLError on this path.
    const size_t BUFFER_SIZE = 1024 * 1024; // 1MB buffer
    vector<char> buffer(BUFFER_SIZE);
    uint64_t total_read = 0;

    while (total_read < file_size) {
        // One flag test per megabyte copied: a single chromosome of a multi-GB track is
        // minutes of work on its own, so the per-chromosome check in the caller is not
        // granular enough to make Ctrl-C usable. The throw leaves src_fp open; the
        // caller's ~RdbInitializer closes every descriptor the call opened, which is
        // what the rest of this file's error paths rely on too.
        check_interrupt();

        size_t to_read = min((uint64_t)BUFFER_SIZE, file_size - total_read);
        size_t read_bytes = fread(buffer.data(), 1, to_read, src_fp);
        if (read_bytes != to_read) {
            fclose(src_fp);
            TGLError<GenomeTrack>("Failed to read from %s", src.c_str());
        }

        size_t written = fwrite(buffer.data(), 1, read_bytes, dest);
        if (written != read_bytes) {
            fclose(src_fp);
            TGLError<GenomeTrack>("Failed to write to track.dat");
        }

        total_read += read_bytes;
    }

    fclose(src_fp);
    bytes_written = file_size;
    return true;
}

extern "C" {

SEXP gtrack_convert_to_indexed_format(SEXP _track, SEXP _remove_old, SEXP _envir) {
    // Declare paths outside try block for cleanup access
    string dat_path_tmp;
    string idx_path_tmp;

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

        // Get chromosome list
        IntervUtils iu(_envir);
        const GenomeChromKey &chromkey = iu.get_chromkey();

        // an indexed track lists no chromosome files (ChromFiles): packing none would replace its data
        struct stat idx_stat;
        if (stat((track_dir + "/track.idx").c_str(), &idx_stat) == 0)
            verror("Track %s is in the indexed format already", track.c_str());

        // The chromosome files, listed once. Not the call's listing: the conversion writes into the directory.
        const GenomeTrack::ChromFiles files(chromkey, track_dir);
        for (const GenomeTrack::ChromFiles::File &file : files.files()) {
            if (!file.link && file.chromid < 0)
                verror("Track %s: file %s is not named by a chromosome", track.c_str(), file.name.c_str());
        }

        // Determine track type from first chromosome file
        GenomeTrack::Type track_type_enum = GenomeTrack::get_type(files);
        MishaTrackType track_type = MishaTrackType::DENSE;

        switch (track_type_enum) {
            case GenomeTrack::FIXED_BIN:
                track_type = MishaTrackType::DENSE;
                break;
            case GenomeTrack::SPARSE:
                track_type = MishaTrackType::SPARSE;
                break;
            case GenomeTrack::ARRAYS:
                track_type = MishaTrackType::ARRAY;
                break;
            default:
                verror("Only 1D tracks (dense, sparse, array) can be converted");
        }

        // Prepare paths
        dat_path_tmp = staging_name(track_dir + "/track.dat");
        idx_path_tmp = staging_name(track_dir + "/track.idx");
        string dat_path = track_dir + "/track.dat";
        string idx_path = track_dir + "/track.idx";

        // Open temporary files, closed when an error (or an interrupt) unwinds. RdbInitializer closes
        // the descriptor of a FILE left open, not the FILE: its buffered bytes stay, and exit() writes
        // them to whatever file holds that descriptor number then.
        std::unique_ptr<FILE, int (*)(FILE *)> dat_fp(fopen(dat_path_tmp.c_str(), "wb"), &fclose);
        if (!dat_fp) {
            TGLError<GenomeTrack>("Failed to create %s: %s", dat_path_tmp.c_str(), strerror(errno));
        }

        std::unique_ptr<FILE, int (*)(FILE *)> idx_fp(fopen(idx_path_tmp.c_str(), "wb"), &fclose);
        if (!idx_fp) {
            TGLError<GenomeTrack>("Failed to create %s: %s", idx_path_tmp.c_str(), strerror(errno));
        }

        // Write index header (checksum=0 for now; patched at end via
        // TrackIndexWriter::finalize_checksum). Shared format definition
        // lives in TrackIndexWriter / TrackIndex.h.
        TrackIndexWriter::write_header(idx_fp.get(), track_type, chromkey.get_num_chroms());

        // Collect entries and concatenate files
        vector<TrackContigEntry> entries;
        uint64_t current_offset = 0;

        for (int chromid = 0; chromid < (int)chromkey.get_num_chroms(); chromid++) {
            check_interrupt();

            string chrom_name = chromkey.id2chrom(chromid);
            bool found = files.exists(chromid);
            string chr_file = files.path(chromid);

            TrackContigEntry entry;
            entry.chrom_id = chromid;
            entry.offset = current_offset;
            entry.length = 0;
            entry.reserved = 0;

            uint64_t bytes_written = 0;
            if (found && copy_file_contents(chr_file, dat_fp.get(), bytes_written)) {
                entry.length = bytes_written;
                current_offset += bytes_written;
            }

            // Write entry to index via shared writer.
            try {
                TrackIndexWriter::write_entry(idx_fp.get(), entry);
            } catch (TGLException &) {
                TGLError<GenomeTrack>("Failed to write index entry for chromosome %s", chrom_name.c_str());
            }

            entries.push_back(entry);
        }

        // Compute and patch checksum via shared writer.
        TrackIndexWriter::finalize_checksum(idx_fp.get(), entries);

        // Check the writes and the size of track.dat while they are still in the temporary files: once
        // they are renamed into place, the per-chromosome files are removed.
        int dat_err = fclose_synced(dat_fp.release());
        int idx_err = fclose_synced(idx_fp.release());

        if (dat_err || idx_err) {
            TGLError<GenomeTrack>("Failed to write %s: %s", (dat_err ? dat_path_tmp : idx_path_tmp).c_str(),
                strerror(dat_err ? dat_err : idx_err));
        }

        struct stat dat_stat;
        if (stat(dat_path_tmp.c_str(), &dat_stat) != 0) {
            TGLError<GenomeTrack>("Failed to stat %s after conversion", dat_path_tmp.c_str());
        }

        if ((uint64_t)dat_stat.st_size != current_offset) {
            TGLError<GenomeTrack>("track.dat size mismatch: expected %llu bytes, got %llu bytes",
                (unsigned long long)current_offset, (unsigned long long)dat_stat.st_size);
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

        // Remove old per-chromosome files if requested, also those that the packed ones hid
        if (remove_old) {
            for (const GenomeTrack::ChromFiles::File &file : files.files()) {
                if (!file.link || file.chromid >= 0)  // not a symlink the conversion ignored
                    unlink((track_dir + "/" + file.name).c_str());
            }
        }

        return R_NilValue;

    } catch (TGLException &e) {
        // Clean up temporary files on error
        unlink(dat_path_tmp.c_str());
        unlink(idx_path_tmp.c_str());
        verror("%s", e.msg());
    } catch (const bad_alloc &e) {
        // Clean up temporary files on error
        unlink(dat_path_tmp.c_str());
        unlink(idx_path_tmp.c_str());
        verror("Out of memory");
    }

    return R_NilValue;
}

/**
 * Creates an empty indexed track (track.idx + track.dat with no data)
 * This is used for empty tracks created by liftover or other operations
 */
// No check_interrupt() here, unlike the other conversion entry points: this one has no
// loop at all - three file operations and a 16-byte header - so there is no window for an
// interrupt to land in, and a check right after the constructor would read a flag the
// constructor has just zeroed.
SEXP gtrack_create_empty_indexed(SEXP _track, SEXP _envir) {
    try {
        RdbInitializer rdb_init;

        if (!Rf_isString(_track) || Rf_length(_track) != 1)
            verror("Track argument is not a string");

        const char *trackstr = CHAR(STRING_ELT(_track, 0));
        IntervUtils iu(_envir);

        string trackpath(track2path(_envir, trackstr));
        string idx_path = trackpath + "/track.idx";
        string dat_path = trackpath + "/track.dat";

        // Create empty track.dat file
        FILE *dat_fp = fopen(dat_path.c_str(), "wb");
        if (!dat_fp) {
            TGLError<GenomeTrack>("Failed to create %s: %s", dat_path.c_str(), strerror(errno));
        }
        fclose(dat_fp);

        // Create track.idx with empty contig list (closed when an error unwinds, as in
        // gtrack_convert_to_indexed_format)
        std::unique_ptr<FILE, int (*)(FILE *)> idx_fp(fopen(idx_path.c_str(), "wb"), &fclose);
        if (!idx_fp) {
            unlink(dat_path.c_str());
            TGLError<GenomeTrack>("Failed to create %s: %s", idx_path.c_str(), strerror(errno));
        }

        // Write index header with track type SPARSE and 0 contigs.
        // CRC64-ECMA of an empty sequence is 0, so leaving the
        // placeholder checksum=0 (which TrackIndexWriter::write_header
        // writes) is correct here - no entries to checksum, no
        // finalize_checksum call needed.
        TrackIndexWriter::write_header(idx_fp.get(), MishaTrackType::SPARSE, 0);

        fclose(idx_fp.release());

        return R_NilValue;
    } catch (TGLException &e) {
        verror("%s", e.msg());
    } catch (const bad_alloc &e) {
        verror("Out of memory");
    }

    return R_NilValue;
}

} // extern "C"
