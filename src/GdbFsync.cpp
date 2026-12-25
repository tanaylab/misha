/*
 * fsync a staged directory tree, or a single directory entry, from R.
 *
 * The staged writers (R/track-create-atomic.R, GenomeTrackModify's Stager)
 * commit with rename(), which is atomic with respect to other *processes*
 * but says nothing about stable storage: after a power loss or a kernel
 * panic the committed name can point at partially written data. Closing
 * that hole needs an fsync of every staged file, of the staging directory,
 * and - after the rename - of the parent directory that now holds the new
 * name. R has no fsync, hence this .Call.
 *
 * Cost, measured 2026-08-24 on a 1.28 GB dense track (77 s to create):
 * nil on the lab NFS (the client already flushes at close()), nil on
 * tmpfs, ~0.35 s per GB on local ext4. Under 1% either way, so this is
 * unconditional rather than an option.
 *
 * Exposed as .gdb.fsync(path, recursive).
 */

#include <dirent.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>

#include <cerrno>
#include <cstring>
#include <string>
#include <vector>

#include "GdbFsync.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

// fsync one already-existing path. A directory fsync is best-effort: some
// filesystems answer EINVAL, which means "not supported", not "lost data".
static void fsync_one(const string &path, bool is_dir)
{
    int fd = open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        if (is_dir && errno == EACCES)   // unreadable dir: nothing we can do
            return;
        verror("Failed to open %s for fsync: %s", path.c_str(), strerror(errno));
    }

    int rc = fsync(fd);
    int err = errno;
    close(fd);

    if (rc != 0 && !(is_dir && err == EINVAL))
        verror("Failed to fsync %s: %s", path.c_str(), strerror(err));
}

// Depth-first: files before the directory that names them, children before
// the parent, so a surviving directory entry always points at synced data.
static void fsync_tree(const string &dir)
{
    vector<string> files, subdirs;

    DIR *d = opendir(dir.c_str());
    if (!d)
        verror("Failed to open directory %s: %s", dir.c_str(), strerror(errno));

    // Collect first, act after closedir: verror() unwinds and would leak the
    // handle otherwise.
    for (struct dirent *e = readdir(d); e; e = readdir(d)) {
        if (!strcmp(e->d_name, ".") || !strcmp(e->d_name, ".."))
            continue;

        string path = dir + "/" + e->d_name;
        struct stat st;
        if (lstat(path.c_str(), &st))
            continue;                    // vanished under us; nothing to sync

        if (S_ISDIR(st.st_mode))
            subdirs.push_back(path);
        else if (S_ISREG(st.st_mode))
            files.push_back(path);
    }
    closedir(d);

    for (vector<string>::const_iterator i = files.begin(); i != files.end(); ++i)
        fsync_one(*i, false);
    for (vector<string>::const_iterator i = subdirs.begin(); i != subdirs.end(); ++i)
        fsync_tree(*i);

    fsync_one(dir, true);
}

void copy_file(const string &src, const string &dst, mode_t mask, bool sync)
{
    int in = ::open(src.c_str(), O_RDONLY);
    if (in < 0)
        verror("Cannot open %s: %s", src.c_str(), strerror(errno));

    int out = ::open(dst.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0666);
    if (out < 0) {
        int err = errno;
        ::close(in);
        verror("Cannot create %s: %s", dst.c_str(), strerror(err));
    }

    // The copy carries the original's permissions rather than whatever the umask happens to be.
    struct stat st;
    if (!::fstat(in, &st))
        (void)::fchmod(out, st.st_mode & mask);

    vector<char> buf(1 << 20);
    while (1) {
        ssize_t nread = ::read(in, &buf[0], buf.size());
        if (nread < 0) {
            if (errno == EINTR)
                continue;
            int err = errno;
            ::close(in);
            ::close(out);
            verror("Reading %s: %s", src.c_str(), strerror(err));
        }
        if (!nread)
            break;

        ssize_t written = 0;
        while (written < nread) {
            ssize_t n = ::write(out, &buf[written], nread - written);
            if (n < 0) {
                if (errno == EINTR)
                    continue;
                int err = errno;
                ::close(in);
                ::close(out);
                verror("Writing %s: %s", dst.c_str(), strerror(err));
            }
            written += n;
        }

        // A multi-GB track.dat must stay interruptible. check_interrupt()
        // throws TGLException, which unwinds through the guards below and
        // leaves the copy for R to remove.
        try {
            check_interrupt();
        } catch (...) {
            ::close(in);
            ::close(out);
            throw;
        }
    }

    ::close(in);
    // a deferred ENOSPC/EDQUOT surfaces here, reported once
    int err = sync && fsync(out) ? errno : 0;
    if (::close(out) && !err)
        err = errno;
    if (err)
        verror("Writing %s: %s", dst.c_str(), strerror(err));
}

extern "C" {

// Copies each file _src to _dest, synced, with its permission bits that the umask leaves
SEXP gdb_copy_files(SEXP _src, SEXP _dest, SEXP _envir)
{
    try {
        RdbInitializer rdb_init;

        if (!Rf_isString(_src) || !Rf_isString(_dest) || Rf_length(_src) != Rf_length(_dest))
            verror("'src' and 'dest' must be character vectors of one length");

        mode_t um = umask(0);
        umask(um);
        for (int i = 0; i < Rf_length(_src); ++i)
            copy_file(CHAR(STRING_ELT(_src, i)), CHAR(STRING_ELT(_dest, i)), 0777 & ~um, true);
    } catch (TGLException &e) {
        rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
    return R_NilValue;
}

SEXP gdb_fsync(SEXP _path, SEXP _recursive, SEXP _envir)
{
    try {
        if (!Rf_isString(_path) || Rf_length(_path) < 1)
            verror("'path' must be a character vector");
        if (!Rf_isLogical(_recursive) || Rf_length(_recursive) != 1)
            verror("'recursive' must be a single logical");

        const bool recursive = LOGICAL(_recursive)[0] == TRUE;
        const int n = Rf_length(_path);

        for (int i = 0; i < n; ++i) {
            const char *path = CHAR(STRING_ELT(_path, i));
            if (path == NULL || path[0] == '\0')
                continue;

            struct stat st;
            if (stat(path, &st))
                verror("Failed to stat %s: %s", path, strerror(errno));

            if (recursive && S_ISDIR(st.st_mode))
                fsync_tree(path);
            else
                fsync_one(path, S_ISDIR(st.st_mode));
        }
    } catch (TGLException &e) {
        rerror("%s", e.msg());
    }
    return R_NilValue;
}

}
