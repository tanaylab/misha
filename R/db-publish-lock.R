# The lock that serializes publications into a tracks directory: gtrack.writer and
# gintervals.save hold it while they check that a name is free and publish under it, and the
# writer while it rolls back. Another process waits for it up to .gdb.publish_wait seconds; a
# publication started while this process holds it (from code that runs inside one) is refused
# at once, since waiting for itself would never end. The lock file is the one PyMisha locks,
# so the two exclude each other.

.gdb.publish_lock_name <- ".pymisha-publish.lock"
.gdb.publish_wait <- 60

# The lock file of the namespace that `path` is published in: the tracks directory above it, or,
# when that is not writable, the highest writable directory between it and `path`. NA when none is
# writable: nothing is published there, and the caller's own checks say so.
.gdb.publish_lock_path <- function(path) {
    path <- file.path(normalizePath(dirname(path), mustWork = FALSE), basename(path))
    parents <- character(0)
    dir <- dirname(path)
    repeat {
        parents <- c(parents, dir)
        if (basename(dir) == "tracks" || dirname(dir) == dir) {
            break
        }
        dir <- dirname(dir)
    }
    if (basename(dir) != "tracks") {
        parents <- dirname(path)
    }
    for (dir in rev(parents)) {
        if (dir.exists(dir) && file.access(dir, 2) == 0) {
            return(file.path(dir, .gdb.publish_lock_name))
        }
    }
    NA_character_
}

# Takes the locks of the namespaces of `paths`; returns a handle for .gdb.publish_unlock.
.gdb.publish_lock <- function(paths) {
    locks <- vapply(paths, .gdb.publish_lock_path, character(1), USE.NAMES = FALSE)
    locks <- sort(unique(locks[!is.na(locks)]))
    handle <- new.env(parent = emptyenv())
    handle$fds <- integer(0)
    handle$keys <- character(0)
    ok <- FALSE
    on.exit(if (!ok) .gdb.publish_unlock(handle))
    for (lock in locks) {
        key <- paste(Sys.getpid(), lock)
        if (key %in% .misha$.GPUBLISHING) {
            stop(sprintf("A publication is already in progress at %s", dirname(lock)), call. = FALSE)
        }
        deadline <- Sys.time() + .gdb.publish_wait
        repeat {
            fd <- .gwith_umask(.Call("C_gpublish_trylock", lock, PACKAGE = "misha"))
            if (fd >= 0) {
                break
            }
            if (Sys.time() > deadline) {
                stop(sprintf("A publication is already in progress at %s", dirname(lock)), call. = FALSE)
            }
            Sys.sleep(0.1)
        }
        handle$fds <- c(handle$fds, fd)
        handle$keys <- c(handle$keys, key)
        .misha$.GPUBLISHING <- c(.misha$.GPUBLISHING, key)
    }
    ok <- TRUE
    handle
}

# Releases the locks of a handle; releasing them again does nothing.
.gdb.publish_unlock <- function(handle) {
    for (fd in handle$fds) {
        .Call("C_gpublish_unlock", fd, PACKAGE = "misha")
    }
    .misha$.GPUBLISHING <- setdiff(.misha$.GPUBLISHING, handle$keys)
    handle$fds <- integer(0)
    handle$keys <- character(0)
    invisible()
}
