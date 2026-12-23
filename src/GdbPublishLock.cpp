/*
 * The locks on files of a database that several processes write: that of the publications
 * (gtrack.writer, gintervals.save) into a tracks directory, and those of attributes files. Each is
 * flock() on a lock file kept in the directory, the file PyMisha locks too.
 * R has no flock, hence the .Call entry points. They hold no RdbInitializer, so the
 * descriptor of a held lock outlives the call (an RdbInitializer closes the descriptors opened
 * under it).
 *
 * The descriptors of the held locks are kept here, each with the process that took it and the
 * token of its holder in R (R/db-publish-lock.R), and are released by path and token. R therefore
 * never holds a descriptor that an interrupt could lose: it names the lock in its handle before it
 * asks for it, and releasing a lock that the handle does not hold does nothing.
 */

#include "GdbPublishLock.h"
#include "ReplaceFile.h"
#include "rdbutils.h"

#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include <map>
#include <string>

#include <R.h>
#include <Rinternals.h>

namespace {

struct HeldLock {
    pid_t pid;
    int fd;
    dev_t dev;
    ino_t ino;
    std::string token;
};

std::map<std::string, HeldLock> s_held;

bool held_here(const struct stat &st)
{
    for (std::map<std::string, HeldLock>::const_iterator held = s_held.begin(); held != s_held.end(); ++held) {
        if (held->second.pid == getpid() && held->second.dev == st.st_dev && held->second.ino == st.st_ino)
            return true;
    }
    return false;
}

std::string dir_of(const std::string &path)
{
    size_t slash = path.rfind('/');
    return slash == std::string::npos ? "." : path.substr(0, slash + 1);
}

}

// No R call in here: an R error would jump over the destructors of the strings.
int gdb_trylock(const char *path, const char *token, char *err, size_t errlen)
{
    std::map<std::string, HeldLock>::iterator held = s_held.find(path);
    if (held != s_held.end()) {
        if (held->second.pid == getpid())
            return LOCK_OURS;
        // the copy of a descriptor of the process this one was forked from: that process holds the lock
        close(held->second.fd);
        s_held.erase(held);
    }

    bool read_only = false;
    int fd = open(path, O_RDWR | O_CREAT | O_CLOEXEC | O_NOFOLLOW, 0666);
    if (fd < 0 && (errno == EACCES || errno == EROFS)) {
        fd = open(path, O_RDONLY | O_CLOEXEC | O_NOFOLLOW);
        read_only = true;
    }
    if (fd < 0) {
        snprintf(err, errlen, "Failed to open the lock file %s: %s", path, strerror(errno));
        return LOCK_FAILED;
    }

    if (flock(fd, LOCK_EX | LOCK_NB)) {
        int flock_errno = errno;
        // (held by this process under another spelling of the path)
        struct stat busy;
        bool ours = flock_errno == EWOULDBLOCK && !fstat(fd, &busy) && held_here(busy);
        close(fd);
        if (ours)
            return LOCK_OURS;
        if (flock_errno == EWOULDBLOCK || flock_errno == EINTR)
            return LOCK_BUSY;
        if (read_only && flock_errno == EBADF)
            snprintf(err, errlen, "Failed to lock %s: the lock file is not writable by this user, and this file system "
                     "does not lock a file opened for reading", path);
        else
            snprintf(err, errlen, "Failed to lock %s: %s", path, strerror(flock_errno));
        return LOCK_FAILED;
    }

    // a lock taken on a file that was removed or replaced meanwhile is no lock: try again
    struct stat named, locked;
    if (lstat(path, &named) || fstat(fd, &locked) || named.st_dev != locked.st_dev || named.st_ino != locked.st_ino) {
        close(fd);
        return LOCK_BUSY;
    }

    refresh_dir(dir_of(path));

    HeldLock lock;
    lock.pid = getpid();
    lock.fd = fd;
    lock.dev = locked.st_dev;
    lock.ino = locked.st_ino;
    lock.token = token;
    s_held[path] = lock;
    return LOCK_TAKEN;
}

void gdb_unlock(const char *path, const char *token)
{
    std::map<std::string, HeldLock>::iterator held = s_held.find(path);
    if (held != s_held.end() && held->second.pid == getpid() && held->second.token == token) {
        close(held->second.fd);
        s_held.erase(held);
    }
}

void refresh_dir(const std::string &dir)
{
    int fd = open(dir.c_str(), O_RDONLY | O_CLOEXEC);
    if (fd >= 0)
        close(fd);
}

std::string attributes_lock_path(const std::string &attrs_path)
{
    std::string target = link_target(attrs_path);
    size_t slash = target.rfind('/');
    std::string name = slash == std::string::npos ? target : target.substr(slash + 1);
    return target.substr(0, target.size() - name.size()) + "." + name.substr(name.rfind('.') + 1) + ".lock";
}

AttributesLock::AttributesLock(const std::string &attrs_path, double wait) : m_path(attributes_lock_path(attrs_path))
{
    char err[2048];
    struct timespec start, now;

    clock_gettime(CLOCK_MONOTONIC, &start);
    while (1) {
        // LOCK_OURS: held by the R code that called (.gdb.with_attributes_lock), which releases it
        int res = gdb_trylock(m_path.c_str(), "attributes", err, sizeof(err));
        if (res == LOCK_FAILED)
            rdb::verror("%s", err);
        if (res != LOCK_BUSY)
            return;

        clock_gettime(CLOCK_MONOTONIC, &now);
        if (now.tv_sec - start.tv_sec + (now.tv_nsec - start.tv_nsec) / 1e9 > wait)
            rdb::verror("Another process keeps the lock of the attributes at %s: waited %g seconds for it",
                   dir_of(m_path).c_str(), wait);
        rdb::check_interrupt();
        // 5 to 30 ms, so that the processes that wait do not ask at once
        usleep((5 + getpid() % 26) * 1000);
    }
}

AttributesLock::~AttributesLock()
{
    gdb_unlock(m_path.c_str(), "attributes");
}

namespace {

const char *string_arg(SEXP arg, const char *name)
{
    if (!Rf_isString(arg) || Rf_length(arg) != 1 || STRING_ELT(arg, 0) == NA_STRING)
        Rf_error("%s must be a character string", name);
    return Rf_translateChar(STRING_ELT(arg, 0));
}

}

extern "C" {

// Takes the lock on `path` (created if missing) for the holder `token`, without waiting:
// 1 when taken, 0 when another process holds it, 2 when this process holds it already.
SEXP C_gpublish_trylock(SEXP _path, SEXP _token)
{
    const char *path = R_ExpandFileName(string_arg(_path, "path"));
    const char *token = string_arg(_token, "token");
    static char err[2048];

    int res = gdb_trylock(path, token, err, sizeof(err));
    if (res == LOCK_FAILED)
        Rf_error("%s", err);
    return Rf_ScalarInteger(res);
}

// Releases the lock on `path` if this process holds it for `token`.
SEXP C_gpublish_unlock(SEXP _path, SEXP _token)
{
    const char *path = R_ExpandFileName(string_arg(_path, "path"));
    const char *token = string_arg(_token, "token");

    gdb_unlock(path, token);
    return R_NilValue;
}

// The lock file of the attributes file at _path
SEXP C_gattributes_lock_path(SEXP _path)
{
    const char *path = R_ExpandFileName(string_arg(_path, "path"));
    static char res[PATH_MAX];

    snprintf(res, sizeof(res), "%s", attributes_lock_path(path).c_str());
    return Rf_mkString(res);
}

}
