# The lock that serializes publications into a tracks directory: gtrack.writer and
# gintervals.save hold it while they check that a name is free and rename what they wrote into
# place, and the writer while it rolls back. What is published is written before the lock is
# taken, under a name of its own, so the lock is held for the checks and the renames only.
# Another process waits for it up to .gdb.publish_wait seconds; a publication started while this
# process holds it (from code that runs inside one) is refused at once, since waiting for itself
# would never end. The lock file is the one PyMisha locks, so the two exclude each other.

.gdb.publish_lock_name <- ".pymisha-publish.lock"
.gdb.publish_wait <- 60

# The lock file of the namespace that `path` is published in, by PyMisha's rule: that of the tracks
# directory above it, or, when that is not writable, of the highest writable directory between it
# and `path`. When none is writable the lock of the directory of `path`, which then fails to open.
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
    file.path(dirname(path), .gdb.publish_lock_name)
}

# 1 when the lock was taken for the holder `token`, 0 when another process holds it, 2 when this
# process holds it already
.gdb.publish_trylock <- function(lock, token) {
    .gwith_umask(.Call("C_gpublish_trylock", lock, token, PACKAGE = "misha"))
}

# Evaluates `expr` under the locks of the namespaces of `paths`. The locks are released when it
# ends, by an error or an interrupt too, at whatever point: the handle names each lock before it
# asks for it, and the descriptor of a lock is kept with that name in C (src/GdbPublishLock.cpp).
# Fails with a condition of class gpublish_lock_error when a lock is not obtained.
.gdb.with_publish_lock <- function(paths, expr) {
    handle <- new.env(parent = emptyenv())
    handle$token <- sprintf("%d%s", Sys.getpid(), basename(tempfile("")))
    handle$locks <- character(0)
    on.exit(.gdb.publish_unlock(handle))
    .gdb.publish_lock(handle, paths)
    expr
}

.gdb.publish_lock_error <- function(msg) {
    stop(structure(class = c("gpublish_lock_error", "error", "condition"), list(message = msg, call = NULL)))
}

.gdb.publish_lock <- function(handle, paths) {
    locks <- sort(unique(vapply(paths, .gdb.publish_lock_path, character(1), USE.NAMES = FALSE)))
    for (lock in locks) {
        deadline <- Sys.time() + .gdb.publish_wait
        repeat {
            handle$locks <- union(handle$locks, lock)
            status <- tryCatch(.gdb.publish_trylock(lock, handle$token), error = function(e) {
                .gdb.publish_lock_error(sprintf("Cannot publish into %s: %s", dirname(lock), conditionMessage(e)))
            })
            if (status == 1) {
                break
            }
            if (status == 2) {
                .gdb.publish_lock_error(sprintf(
                    "A publication is already in progress at %s in this process: one cannot be started from inside another",
                    dirname(lock)
                ))
            }
            if (Sys.time() > deadline) {
                .gdb.publish_lock_error(sprintf(
                    "A publication is already in progress at %s: waited %s seconds for another process to end it",
                    dirname(lock), format(.gdb.publish_wait)
                ))
            }
            Sys.sleep(0.1)
        }
    }
    invisible(handle)
}

# Releases the locks of a handle; releasing them again, or a lock that was not obtained, does nothing.
.gdb.publish_unlock <- function(handle) {
    for (lock in handle$locks) {
        .Call("C_gpublish_unlock", lock, handle$token, PACKAGE = "misha")
    }
    handle$locks <- character(0)
    invisible()
}

# The files that lock the attributes of a track and of the interval sets of a directory. A copy of
# the directory leaves them out.
.gdb.attributes_lock_names <- c(".attributes.lock", ".iattr.lock")

# The lock file, in a track's directory, of the calls that change its data files in place. PyMisha locks
# the same file.
.gdb.track_data_lock_name <- ".data.lock"

# Evaluates `expr`, which copies, changes and renames back the data files of the track at `track_dir`
# (gtrack.modify), or converts them to the indexed format, under the lock of these files: a second such call,
# which would replace the files of the first with its own, waits, and works on what the first one wrote (a
# conversion has to look again whether the track is converted). The wait has no limit,
# since a call holds the lock as long as it reads and writes the track; the lock of a process that ends is
# released. After .gdb.publish_wait seconds a message says what is waited for. Under a lock this process
# holds already `expr` is just evaluated.
.gdb.with_track_data_lock <- function(track_dir, expr) {
    handle <- new.env(parent = emptyenv())
    handle$token <- sprintf("%d%s", Sys.getpid(), basename(tempfile("")))
    handle$locks <- file.path(normalizePath(track_dir), .gdb.track_data_lock_name)
    on.exit(.gdb.publish_unlock(handle))
    said_at <- Sys.time() + .gdb.publish_wait
    while (.gdb.publish_trylock(handle$locks, handle$token) == 0) {
        if (Sys.time() > said_at) {
            message(sprintf("Waiting for another process that changes the track at %s", dirname(handle$locks)))
            said_at <- Inf
        }
        Sys.sleep(0.1)
    }
    # what was kept of the files is as they were before the last holder of the lock changed them
    .gdb.invalidate_dir_cache(track_dir)
    # the temporary files of a conversion that was killed
    try(.gdb.trash_sweep_old(track_dir), silent = TRUE)
    expr
}

# Evaluates `expr`, which reads, changes and writes the attributes file at `path`, under the lock of that
# file (attributes_lock_path() in src/GdbPublishLock.h): it waits for another process up to
# .gdb.publish_wait seconds. Under a lock this process holds already `expr` is just evaluated. The
# attributes of tracks are locked where they are written, in C++ (gset_tracks_attrs).
# The conversion of a big interval set to the indexed format holds these locks too (.gdb.with_conversion_lock).
.gdb.with_attributes_lock <- function(path, expr) {
    .gdb.with_lock_file(.Call("C_gattributes_lock_path", path, PACKAGE = "misha"), "Another process keeps the lock of the attributes", expr)
}

# Evaluates `expr`, which converts the big interval set at `set_dir` to the indexed format, under the locks
# that gintervals.update() takes, in its order: that of the attributes of the small sets of the parent
# directory, then that of the set's own attributes, inside it. PyMisha takes the same two. `expr` has to look
# again whether the set is converted: another process may have done it before the locks were obtained. The
# temporary files of conversions that were killed are removed first. A user who may not write the first
# lock, or the parent directory where there is none yet, converts under the second alone.
.gdb.with_conversion_lock <- function(set_dir, expr) {
    convert <- function() {
        .gdb.with_attributes_lock(file.path(set_dir, ".iattr"), {
            try(.gdb.trash_sweep_old(set_dir), silent = TRUE)
            expr
        })
    }
    parent <- sub("\\.interv$", ".iattr", set_dir)
    if (.gdb.may_lock(.Call("C_gattributes_lock_path", parent, PACKAGE = "misha"))) {
        .gdb.with_attributes_lock(parent, convert())
    } else {
        convert()
    }
}

# Whether this user has the permissions to take the lock file `lock` (tried, since a file system may or may
# not lock a file that can only be read)
.gdb.may_lock <- function(lock) {
    token <- sprintf("%d%s", Sys.getpid(), basename(tempfile("")))
    on.exit(.Call("C_gpublish_unlock", lock, token, PACKAGE = "misha"))
    tryCatch(
        {
            .gdb.publish_trylock(lock, token)
            TRUE
        },
        error = function(e) file.access(if (file.exists(lock)) lock else dirname(lock), 2) == 0
    )
}

# Evaluates `expr`, which converts the sequence of the database at `groot` to the indexed format, under
# the lock of its seq/ (where a link leads): the publication lock file, in seq/ itself. PyMisha locks
# the same file.
.gdb.with_genome_lock <- function(groot, expr) {
    lock <- file.path(normalizePath(file.path(groot, "seq"), mustWork = TRUE), .gdb.publish_lock_name)
    .gdb.with_lock_file(lock, "Another process is converting the genome to the indexed format", expr)
}

# Evaluates `expr` under the lock file `lock`; `busy` says what another process does while it holds it
.gdb.with_lock_file <- function(lock, busy, expr) {
    handle <- new.env(parent = emptyenv())
    handle$token <- sprintf("%d%s", Sys.getpid(), basename(tempfile("")))
    handle$locks <- lock
    on.exit(.gdb.publish_unlock(handle))
    deadline <- Sys.time() + .gdb.publish_wait
    while (.gdb.publish_trylock(handle$locks, handle$token) == 0) {
        if (Sys.time() > deadline) {
            stop(sprintf(
                "%s at %s: waited %s seconds for it",
                busy, dirname(handle$locks), format(.gdb.publish_wait)
            ), call. = FALSE)
        }
        Sys.sleep((5 + Sys.getpid() %% 26) / 1000)
    }
    expr
}
