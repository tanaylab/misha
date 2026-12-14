/*
 * The lock that serializes publications (gtrack.writer, gintervals.save) into a tracks directory
 * across processes: flock() on a lock file kept in that directory, the file PyMisha locks too.
 * R has no flock, hence these two .Call entry points. They hold no RdbInitializer, so the
 * descriptor of a held lock outlives the call (an RdbInitializer closes the descriptors opened
 * under it); the waiting and the in-process bookkeeping are in R (R/db-publish-lock.R).
 */

#include <errno.h>
#include <fcntl.h>
#include <string.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>

#include <R.h>
#include <Rinternals.h>

extern "C" {

// Takes the lock on `path` (created if missing) without waiting: the descriptor that holds it,
// or -1 when another process holds it.
SEXP C_gpublish_trylock(SEXP _path)
{
    if (!Rf_isString(_path) || Rf_length(_path) != 1 || STRING_ELT(_path, 0) == NA_STRING)
        Rf_error("path must be a character string");
    const char *path = R_ExpandFileName(Rf_translateChar(STRING_ELT(_path, 0)));

    int fd = open(path, O_RDWR | O_CREAT | O_CLOEXEC, 0666);
    if (fd < 0 && (errno == EACCES || errno == EROFS))
        fd = open(path, O_RDONLY | O_CLOEXEC);
    if (fd < 0)
        Rf_error("Failed to open the publication lock %s: %s", path, strerror(errno));

    if (flock(fd, LOCK_EX | LOCK_NB)) {
        int err = errno;
        close(fd);
        if (err == EWOULDBLOCK || err == EINTR)
            return Rf_ScalarInteger(-1);
        Rf_error("Failed to lock %s: %s", path, strerror(err));
    }

    // a lock taken on a file that was removed or replaced meanwhile is no lock: try again
    struct stat named, held;
    if (stat(path, &named) || fstat(fd, &held) || named.st_dev != held.st_dev || named.st_ino != held.st_ino) {
        close(fd);
        return Rf_ScalarInteger(-1);
    }
    return Rf_ScalarInteger(fd);
}

// Releases a lock taken by C_gpublish_trylock.
SEXP C_gpublish_unlock(SEXP _fd)
{
    if (Rf_isInteger(_fd) && Rf_length(_fd) == 1 && INTEGER(_fd)[0] >= 0)
        close(INTEGER(_fd)[0]);
    return R_NilValue;
}

}
