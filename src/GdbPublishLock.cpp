/*
 * The lock that serializes publications (gtrack.writer, gintervals.save) into a tracks directory
 * across processes: flock() on a lock file kept in that directory, the file PyMisha locks too.
 * R has no flock, hence these two .Call entry points. They hold no RdbInitializer, so the
 * descriptor of a held lock outlives the call (an RdbInitializer closes the descriptors opened
 * under it).
 *
 * The descriptors of the held locks are kept here, each with the process that took it and the
 * token of its holder in R (R/db-publish-lock.R), and are released by path and token. R therefore
 * never holds a descriptor that an interrupt could lose: it names the lock in its handle before it
 * asks for it, and releasing a lock that the handle does not hold does nothing.
 */

#include <errno.h>
#include <fcntl.h>
#include <stdio.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>

#include <map>
#include <string>

#include <R.h>
#include <Rinternals.h>

namespace {

struct HeldLock {
    pid_t pid;
    int fd;
    std::string token;
};

std::map<std::string, HeldLock> s_held;

enum { LOCK_BUSY = 0, LOCK_TAKEN = 1, LOCK_OURS = 2, LOCK_FAILED = -1 };

// No R call in here: an R error would jump over the destructors of the strings.
int trylock(const char *path, const char *token, char *err, size_t errlen)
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
    int fd = open(path, O_RDWR | O_CREAT | O_CLOEXEC, 0666);
    if (fd < 0 && (errno == EACCES || errno == EROFS)) {
        fd = open(path, O_RDONLY | O_CLOEXEC);
        read_only = true;
    }
    if (fd < 0) {
        snprintf(err, errlen, "Failed to open the publication lock %s: %s", path, strerror(errno));
        return LOCK_FAILED;
    }

    if (flock(fd, LOCK_EX | LOCK_NB)) {
        int flock_errno = errno;
        close(fd);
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
    if (stat(path, &named) || fstat(fd, &locked) || named.st_dev != locked.st_dev || named.st_ino != locked.st_ino) {
        close(fd);
        return LOCK_BUSY;
    }

    HeldLock lock;
    lock.pid = getpid();
    lock.fd = fd;
    lock.token = token;
    s_held[path] = lock;
    return LOCK_TAKEN;
}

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

    int res = trylock(path, token, err, sizeof(err));
    if (res == LOCK_FAILED)
        Rf_error("%s", err);
    return Rf_ScalarInteger(res);
}

// Releases the lock on `path` if this process holds it for `token`.
SEXP C_gpublish_unlock(SEXP _path, SEXP _token)
{
    const char *path = R_ExpandFileName(string_arg(_path, "path"));
    const char *token = string_arg(_token, "token");

    std::map<std::string, HeldLock>::iterator held = s_held.find(path);
    if (held != s_held.end() && held->second.pid == getpid() && held->second.token == token) {
        close(held->second.fd);
        s_held.erase(held);
    }
    return R_NilValue;
}

}
