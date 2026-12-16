#' Creates 'Dense' tracks one chromosome at a time
#'
#' Returns a writer that creates one or more 'Dense' tracks from values given
#' one chromosome at a time, such as the predictions of a model with one column
#' per output. Only the chromosome being written is held in memory.
#'
#' The writer has three functions:
#' \describe{
#'   \item{\code{write(chrom, starts, ends, values)}}{writes one chromosome of
#'     every track. 'starts' and 'ends' are the intervals the values cover; they
#'     need not follow the bins of the tracks: each bin gets what
#'     \code{\link{gtrack.create_dense}} gives it for these intervals and values
#'     (the mean of the values weighted by their overlap with the bin, \code{NaN}
#'     where no value covers it). 'values' has a row per interval and a column per
#'     track, in the order of 'tracks'; a writer of one track also takes a vector.
#'     \code{NaN} and \code{NA} are missing values; infinite values are written as
#'     missing values. An interval whose start is greater than its end is an
#'     error. An interval that runs past the end of the chromosome is clipped
#'     to it, and an empty one (zero length, or wholly past the end) is dropped. Chromosome aliases are resolved
#'     (\code{1} for \code{chr1}); a chromosome the database does not have is
#'     skipped with a warning. Writing a chromosome twice is an error.}
#'   \item{\code{close(attrs = NULL)}}{creates the tracks. A chromosome that was
#'     never written is all \code{NaN}. 'attrs' are added to (and override) the
#'     attributes given to \code{gtrack.writer}, for values computed while
#'     writing. All the tracks appear together, or none of them if
#'     \code{close} fails.}
#'   \item{\code{abort()}}{discards what was written; no track is created and
#'     the tracks that were to be overwritten are left as they were. It does
#'     nothing once the writer is closed or aborted, so it can be registered
#'     with \code{on.exit} as soon as the writer is made (see the examples), to
#'     leave nothing behind when the code that writes fails.}
#' }
#'
#' \code{write} and \code{close} work only while the database the writer was
#' created in is the working one: after \code{\link{gsetroot}} to another
#' database they stop with an error and keep what was written, so that the
#' writer can be closed once its database is set again.
#'
#' The track names are relative to the directory (\code{\link{gdir.cd}}) the
#' writer was created in, whatever the working directory is when \code{write},
#' \code{close} or \code{abort} run. If that directory is removed, only
#' \code{abort} works; if it was renamed, \code{abort} cannot find the
#' hidden directory the tracks are written into (see below) and warns, naming
#' it.
#'
#' \code{write}, \code{close} and \code{abort} work only in the process that
#' created the writer: called from another process, such as a process forked
#' by \code{parallel::mclapply}, they stop with an error, since what that
#' process writes would be lost. A forked process that ends, or garbage
#' collects its copy of the writer, leaves what was written as it is.
#'
#' The data files of a track are those \code{\link{gtrack.create_dense}} writes
#' for the same intervals and values. The attributes are those
#' \code{\link{gtrack.import}} sets (\code{created.by}, \code{created.date},
#' \code{created.user} and \code{description}) and 'attrs'; unlike
#' \code{gtrack.create_dense}, the writer does not set the \code{type} and
#' \code{binsize} attributes (\code{\link{gtrack.info}} reads both from the
#' track itself).
#'
#' The tracks are written into hidden directories next to the tracks they will
#' become, and renamed into place by \code{close}. A writer that is neither
#' closed nor aborted leaves them behind until it is garbage collected or the
#' session ends. Directories left by a process that is gone (on the same host)
#' or older than a day are removed by \code{\link{gdb.init}} when they are in
#' the top-level tracks directory, and by the next track created in their
#' directory otherwise.
#'
#' With \code{overwrite = TRUE} a track that is replaced is kept under a hidden
#' name until the new one is in place; if the process is killed at that moment,
#' the next writer of that track puts the old one back.
#'
#' The writer checks its track names and renames its tracks into place under a
#' lock on the tracks directory (a hidden file, \code{.pymisha-publish.lock},
#' that PyMisha locks too), which \code{\link{gintervals.save}} takes as well:
#' a writer or a save of another process waits for it, up to 60 seconds, and
#' then finds the names this one published taken. The lock is held for the
#' checks and the renames only; the tracks are completed (chromosomes that were
#' not written, attributes, the indexed format) before it is taken. A
#' \code{close} that does not get the lock, because another process holds it
#' for longer or because it was called by code that runs inside another
#' publication of this process, fails and leaves the writer open: call
#' \code{close} again, or \code{abort}. A writer that fails while publishing
#' removes only the tracks it renamed into place and puts the old ones back; an
#' old track that cannot be put back stays under its hidden name, which the
#' error gives.
#'
#' The lock is taken with \code{flock}. On a file system mounted with locks
#' local to each host (NFS with \code{local_lock=flock} or \code{nolock})
#' processes on different hosts do not exclude each other.
#'
#' On an indexed database the tracks are written in the indexed format.
#'
#' @param tracks names of the tracks to create
#' @param binsize bin size of the tracks
#' @param description a character string description, set on every track
#' @param overwrite if \code{TRUE}, existing tracks are replaced when the writer
#' is closed; otherwise an existing track is an error
#' @param attrs attributes to set on the tracks: a named list (or named vector)
#' of attribute values. A value that is a named vector or list is looked up by
#' track name, so each track can get its own value. \code{NULL} and \code{NA}
#' values are skipped.
#' @return A writer: an environment of class \code{gtrack.writer} with the
#' functions \code{write}, \code{close} and \code{abort}.
#' @seealso \code{\link{gtrack.create_dense}}, \code{\link{gtrack.import_parquet}}
#' @keywords ~create ~dense ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' write_predictions <- function() {
#'     w <- gtrack.writer(c("pred_a", "pred_b"), binsize = 1000)
#'     # nothing is left behind if anything below fails
#'     on.exit(w$abort())
#'     for (chrom in c("chr1", "chr2")) {
#'         starts <- seq(0, 499000, by = 1000)
#'         preds <- matrix(runif(2 * length(starts)), ncol = 2)
#'         w$write(chrom, starts, starts + 1000, preds)
#'     }
#'     w$close(attrs = list(model = "example"))
#' }
#' write_predictions()
#' gextract(c("pred_a", "pred_b"), gintervals(1, 0, 5000))
#' gtrack.rm("pred_a", force = TRUE)
#' gtrack.rm("pred_b", force = TRUE)
#'
#' @export gtrack.writer
gtrack.writer <- function(tracks = NULL, binsize = NULL, description = "", overwrite = FALSE, attrs = NULL) {
    if (is.null(tracks) || is.null(binsize)) {
        stop("Usage: gtrack.writer(tracks, binsize, description = \"\", overwrite = FALSE, attrs = NULL)", call. = FALSE)
    }
    .gcheckroot()

    if (!is.character(tracks) || anyNA(tracks)) {
        stop("tracks must be a character vector of track names", call. = FALSE)
    }
    if (!length(tracks)) {
        stop("No tracks to write", call. = FALSE)
    }
    twice <- unique(tracks[duplicated(tracks)])
    if (length(twice)) {
        stop(sprintf("Track named more than once: %s", paste(twice, collapse = ", ")), call. = FALSE)
    }
    bad <- !grepl("^[A-Za-z][A-Za-z0-9_.]*$", tracks, perl = TRUE)
    if (any(bad)) {
        stop(sprintf(
            "Invalid track name(s): %s (a letter, then letters, digits, _ or .)",
            paste0("\"", tracks[bad], "\"", collapse = ", ")
        ), call. = FALSE)
    }
    if (!is.numeric(binsize) || length(binsize) != 1 || is.na(binsize) || binsize <= 0 || binsize != round(binsize)) {
        stop("binsize must be a positive integer", call. = FALSE)
    }
    if (!is.character(description) || length(description) != 1) {
        stop("description must be a character string", call. = FALSE)
    }
    .gtrack.writer.check_attrs(attrs)

    # A track of the working database is replaced; a track of another database (a dataset) is shadowed by
    # the new one, as the other creating functions do. The names are checked under the publication lock,
    # so that no other writer is between moving a track aside and renaming its new one in.
    finals <- vapply(tracks, .gtrack.writer.target, character(1), USE.NAMES = FALSE)
    replaced <- .gdb.with_publish_lock(finals, {
        .gtrack.writer.recover(tracks, finals)
        replaced <- overwrite & vapply(finals, .gtrack.writer.exists, logical(1), USE.NAMES = FALSE)
        for (i in which(!replaced)) {
            .gtrack.writer.target(tracks[i], confirm = TRUE)
        }
        replaced
    })

    staging <- character(0)
    tryCatch(
        {
            for (parent in unique(dirname(finals))) {
                try(.gdb.trash_sweep_old(parent), silent = TRUE)
            }
            for (final in finals) {
                stage_dir <- file.path(dirname(final), .gdb.staging_name(basename(final)))
                if (!.gwith_umask(dir.create(stage_dir, mode = "0777"))) {
                    stop(sprintf("Failed to create a directory %s", stage_dir), call. = FALSE)
                }
                staging <- c(staging, stage_dir)
            }
        },
        error = function(e) {
            for (stage_dir in staging) {
                .gdb.trash(stage_dir)
            }
            stop(conditionMessage(e), call. = FALSE)
        }
    )

    sizes <- gintervals.all()
    w <- new.env(parent = emptyenv())
    state <- new.env(parent = emptyenv())
    state$root <- get("GROOT", envir = .misha)
    state$gwd <- get("GWD", envir = .misha)
    state$tracks <- tracks
    state$finals <- finals
    state$staging <- staging
    state$replaced <- replaced
    state$binsize <- binsize
    state$description <- description
    state$attrs <- attrs
    state$chrom_sizes <- stats::setNames(as.numeric(sizes$end), as.character(sizes$chrom))
    state$written <- character(0)
    state$closed <- FALSE
    state$pid <- Sys.getpid()

    w$write <- function(chrom, starts, ends, values) {
        .gtrack.writer.write(state, chrom, starts, ends, values)
    }
    w$close <- function(attrs = NULL) {
        .gtrack.writer.close(state, attrs)
    }
    w$abort <- function() {
        .gtrack.writer.abort(state)
    }
    # a forked process that holds a copy of the writer leaves the staging to the process that created it
    reg.finalizer(state, function(state) {
        if (identical(Sys.getpid(), state$pid)) {
            .gtrack.writer.abort(state)
        }
    }, onexit = TRUE)
    class(w) <- "gtrack.writer"
    w
}

#' @export
print.gtrack.writer <- function(x, ...) {
    state <- environment(x$write)$state
    status <- if (state$closed) "closed" else sprintf("%d chromosome(s) written", length(state$written))
    cat(sprintf(
        "gtrack.writer of %s (binsize %s): %s\n",
        paste(state$tracks, collapse = ", "), format(state$binsize), status
    ))
    invisible(x)
}

# Old tracks that a writer killed during its swap left under their hidden names: put back if the track
# is missing. Returns the others, which the writer removes when it closes. An old track whose name an
# interval set took meanwhile is neither: it stays under its hidden name. Called under the publication
# lock, when no other writer is in the middle of a swap; gintervals.save calls it too, before it accepts
# a name, so that a set is not saved under the name of a track that is about to be put back.
.gtrack.writer.recover <- function(tracks, finals) {
    stale <- character(0)
    for (i in seq_along(tracks)) {
        for (aside in .gtrack.writer.asides(finals[i])) {
            if (.gtrack.writer.exists(finals[i])) {
                stale <- c(stale, aside)
            } else if (!file.exists(sub("\\.track$", ".interv", finals[i])) && .gtrack.writer.rename(aside, finals[i])) {
                .gdb.invalidate_dir_cache(finals[i])
                .gdb.add_track(tracks[i])
            }
        }
    }
    stale
}

# The hidden names that a writer gives the old copy of a track it replaces
.gtrack.writer.aside <- function(final) {
    file.path(dirname(final), sprintf(".%s.replaced.%d", basename(final), Sys.getpid()))
}

# The old copies left at a track's path, PyMisha's (pid and a random suffix) included
.gtrack.writer.asides <- function(final) {
    prefix <- sprintf(".%s.replaced.", basename(final))
    files <- list.files(dirname(final), all.files = TRUE, no.. = TRUE)
    files <- files[startsWith(files, prefix) & grepl("^[0-9]+(\\.[0-9a-f]+)?$", substring(files, nchar(prefix) + 1))]
    file.path(dirname(final), files)
}

# Removes an old copy of a track: a track that is a link is replaced as the link itself
.gtrack.writer.remove <- function(path) {
    if (.gtrack.writer.is_link(path)) {
        unlink(path)
    } else {
        .gdb.trash(path)
    }
}

# Whether a path exists, a symbolic link to nothing included
.gtrack.writer.exists <- function(path) {
    file.exists(path) || .gtrack.writer.is_link(path)
}

.gtrack.writer.is_link <- function(path) {
    link <- Sys.readlink(path)
    !is.na(link) && nzchar(link)
}

# Where a new track is created (the working database, not a dataset that holds a track of that name).
# With confirm, also checks that the track can be created (.gconfirmtrackcreate).
.gtrack.writer.target <- function(track, confirm = FALSE) {
    if (confirm) {
        .gconfirmtrackcreate(track)
    } else {
        track_db <- get("GTRACK_DATASET", envir = .misha)
        if (!is.null(track_db) && track %in% names(track_db)) {
            assign("GTRACK_DATASET", track_db[names(track_db) != track], envir = .misha)
            on.exit(assign("GTRACK_DATASET", track_db, envir = .misha), add = TRUE)
        }
    }
    .track_dir(track)
}

.gtrack.writer.check_attrs <- function(attrs) {
    if (is.null(attrs)) {
        return(invisible())
    }
    if (!(is.list(attrs) || is.atomic(attrs)) || is.null(names(attrs)) || any(names(attrs) == "") || anyNA(names(attrs))) {
        stop("attrs must be a named list or vector of attribute values", call. = FALSE)
    }
    invisible()
}

# Stops unless this is the process that created the writer: what another (forked) process writes
# would not be recorded in the writer of this one
.gtrack.writer.check_pid <- function(state) {
    if (!identical(Sys.getpid(), state$pid)) {
        stop(sprintf(
            "This writer was created in another process (pid %d): write from the process that created it",
            state$pid
        ), call. = FALSE)
    }
    invisible()
}

# Stops unless the working database is the one the writer was created in; the writer stays usable
.gtrack.writer.check_root <- function(state) {
    root <- if (exists("GROOT", envir = .misha)) get("GROOT", envir = .misha) else NULL
    if (!identical(root, state$root)) {
        stop(sprintf(
            "The writer was created in the database %s, but the working database is %s: call gsetroot(\"%s\") before writing to or closing it",
            state$root, if (is.null(root)) "not set" else root, state$root
        ), call. = FALSE)
    }
    invisible()
}

# Stops if the directory the writer was created in (the one its track names are relative to) was removed
.gtrack.writer.check_dir <- function(state) {
    if (!dir.exists(state$gwd)) {
        stop(sprintf(
            "The directory %s that the writer was created in no longer exists: the writer can only be aborted",
            state$gwd
        ), call. = FALSE)
    }
    invisible()
}

# The attributes of one track: a value that has names is looked up by the track's name
.gtrack.writer.track_attrs <- function(attrs, track) {
    res <- list()
    for (name in names(attrs)) {
        v <- attrs[[name]]
        if (!is.null(names(v))) {
            v <- if (track %in% names(v)) v[[track]] else NULL
        }
        if (is.null(v) || length(v) != 1 || is.na(v)) {
            if (length(v) > 1) {
                stop(sprintf("Attribute %s: a value per track must be named by track", name), call. = FALSE)
            }
            next
        }
        res[[name]] <- as.character(v)
    }
    if (length(res)) res else NULL
}

.gtrack.writer.write <- function(state, chrom, starts, ends, values) {
    .gtrack.writer.check_pid(state)
    if (state$closed) {
        stop("The writer is closed", call. = FALSE)
    }
    .gtrack.writer.check_root(state)
    .gtrack.writer.check_dir(state)
    if (length(chrom) != 1 || is.na(chrom)) {
        stop("chrom must be one chromosome name", call. = FALSE)
    }
    name <- tryCatch(as.character(.gchroms(as.character(chrom))), error = function(e) NA_character_)
    if (is.na(name) || !(name %in% names(state$chrom_sizes))) {
        warning(sprintf("chromosome %s is not in the database and is not written", chrom), call. = FALSE)
        return(invisible(FALSE))
    }
    if (name %in% state$written) {
        stop(sprintf("chromosome %s was already written", name), call. = FALSE)
    }

    if (!is.numeric(starts) || !is.numeric(ends) || length(starts) != length(ends) || !is.null(dim(starts)) || !is.null(dim(ends))) {
        stop("starts and ends must be numeric vectors of one length", call. = FALSE)
    }
    if (is.data.frame(values)) {
        values <- as.matrix(values)
    }
    if (is.null(dim(values))) {
        values <- matrix(values, ncol = 1)
    }
    if (!(is.numeric(values) || is.logical(values)) || length(dim(values)) != 2 ||
        nrow(values) != length(starts) || ncol(values) != length(state$tracks)) {
        stop(sprintf(
            "values must have a row per interval and a column per track (%d intervals, %d tracks); got %s",
            length(starts), length(state$tracks),
            if (is.null(dim(values))) sprintf("length %d", length(values)) else paste(dim(values), collapse = " x ")
        ), call. = FALSE)
    }
    if (anyNA(starts) || anyNA(ends)) {
        stop("starts and ends must not be NA", call. = FALSE)
    }
    if (any(starts != floor(starts)) || any(ends != floor(ends))) {
        stop("starts and ends must be whole numbers", call. = FALSE)
    }
    if (length(starts) && min(starts) < 0) {
        stop("starts must not be negative", call. = FALSE)
    }
    reversed <- which(starts > ends)
    if (length(reversed)) {
        i <- reversed[1]
        stop(sprintf(
            "Interval (%s, %s, %s): start coordinate must not be greater than end coordinate",
            name, format(starts[i], scientific = FALSE), format(ends[i], scientific = FALSE)
        ), call. = FALSE)
    }

    size <- state$chrom_sizes[[name]]
    ends <- pmin(ends, size)
    keep <- ends > starts
    storage.mode(values) <- "double"
    if (!all(keep)) {
        starts <- starts[keep]
        ends <- ends[keep]
        values <- values[keep, , drop = FALSE]
    }
    # an infinite value is a missing value, which gtrack.create_dense would spread over its bins
    values[is.infinite(values)] <- NaN
    values[is.na(values)] <- NaN

    intervals <- data.frame(chrom = rep(name, length(starts)), start = as.numeric(starts), end = as.numeric(ends))
    .gcall(
        "gtrack_create_dense_chroms", state$staging, intervals, values, name, state$binsize, NaN,
        "weighted.mean", .misha_env()
    )
    state$written <- c(state$written, name)
    invisible(TRUE)
}

.gtrack.writer.abort <- function(state) {
    .gtrack.writer.check_pid(state)
    if (state$closed) {
        return(invisible(FALSE))
    }
    state$closed <- TRUE
    found <- dir.exists(state$staging)
    for (stage_dir in state$staging[found]) {
        .gdb.trash(stage_dir)
    }
    # the directory of the staging was renamed or removed: under a new name the staging is still there
    for (stage_dir in state$staging[!found & !dir.exists(dirname(state$staging))]) {
        warning(sprintf(
            "Could not remove the staging directory %s: %s no longer exists (if it was renamed, remove the hidden directory under its new name)",
            stage_dir, dirname(stage_dir)
        ), call. = FALSE)
    }
    invisible(TRUE)
}

# What close() does before it takes the publication lock, in the staging directories only: fills the
# chromosomes that were not written, packs the tracks of an indexed database, writes the attributes
# and syncs. A close() that is called again after it failed to get the lock does the first two once.
.gtrack.writer.stage <- function(state, track_attrs) {
    staging <- state$staging
    if (!isTRUE(state$staged)) {
        unwritten <- setdiff(names(state$chrom_sizes), state$written)
        if (length(unwritten)) {
            .gcall(
                "gtrack_create_dense_chroms", staging, data.frame(chrom = character(0), start = numeric(0), end = numeric(0)),
                matrix(numeric(0), 0, length(staging)), unwritten, state$binsize, NaN, "weighted.mean", .misha_env()
            )
            state$written <- c(state$written, unwritten)
        }
        if (.gdb.is_indexed()) {
            chroms <- as.character(get("ALLGENOME", envir = .misha)[[1]]$chrom)
            for (stage_dir in staging) {
                other <- setdiff(list.files(stage_dir, all.files = TRUE, no.. = TRUE), c(chroms, ".attributes"))
                if (length(other)) {
                    stop(sprintf("File %s of %s is not named by a chromosome", other[1], stage_dir), call. = FALSE)
                }
                .gtrack.pack_per_chrom_to_indexed(stage_dir, chroms, "dense")
            }
        }
        state$staged <- TRUE
    }
    for (i in seq_along(staging)) {
        .gtrack.writer.stage_attrs(
            staging[i], state$tracks[i], state$description,
            sprintf("gtrack.writer(\"%s\", binsize = %s)", state$tracks[i], format(state$binsize, scientific = FALSE)),
            track_attrs[[i]]
        )
        .gdb.fsync(staging[i], recursive = TRUE)
    }
    invisible()
}

# Writes the attributes file of a track that is still in its staging directory: the attributes that
# .gtrack_set_created_attrs gives a created track, in the file format of GenomeTrack::save_attrs
# (name and value, each ended by a zero byte, by name). A read-only attribute is refused as there.
.gtrack.writer.stage_attrs <- function(stage_dir, track, description, created_by, attrs) {
    values <- list(
        created.by = created_by, created.date = date(), created.user = Sys.getenv("USER"),
        description = description
    )
    readonly <- gdb.get_readonly_attrs()
    for (name in names(attrs)) {
        value <- as.character(attrs[[name]])
        if (name %in% readonly && !identical(value, as.character(values[[name]] %||% ""))) {
            stop(sprintf("Attempt to change read-only attribute %s for track %s", name, track), call. = FALSE)
        }
        values[[name]] <- value
    }
    values <- vapply(values, function(v) as.character(v)[1], character(1))
    values <- values[!is.na(values) & nzchar(values)]
    values <- values[order(names(values), method = "radix")]
    path <- file.path(stage_dir, ".attributes")
    unlink(path)
    if (length(values)) {
        con <- .gwith_umask(file(path, "wb"))
        on.exit(close(con))
        writeBin(as.vector(rbind(names(values), unname(values))), con, useBytes = TRUE)
    }
    invisible()
}

.gtrack.writer.rename <- function(from, to) {
    suppressWarnings(file.rename(from, to))
}

# Publishes the staged tracks; called under the publication lock, which is held from the checks of
# the names to the end of a rollback: no other writer publishes one of these names between the check
# and the rename, or removes a track this one put back. An error after the first rename takes back
# what was published and puts the old copies back.
.gtrack.writer.publish <- function(state, asides) {
    tracks <- state$tracks
    finals <- state$finals
    staging <- state$staging
    stale <- .gtrack.writer.recover(tracks, finals)
    moved <- rep(FALSE, length(tracks))
    published <- rep(FALSE, length(tracks))
    ids <- rep(NA_character_, length(tracks))
    done <- FALSE
    failure <- NULL
    kept <- character(0)
    tryCatch(
        {
            # a track or an interval set created meanwhile, by another writer or session, is not replaced
            for (i in seq_along(tracks)) {
                if (file.exists(sub("\\.track$", ".interv", finals[i]))) {
                    stop(sprintf("Interval %s already exists", tracks[i]), call. = FALSE)
                }
                if (!state$replaced[i] && .gtrack.writer.exists(finals[i])) {
                    stop(sprintf("Track %s already exists", tracks[i]), call. = FALSE)
                }
            }
            for (i in which(!state$replaced)) {
                .gconfirmtrackcreate(tracks[i])
            }
            for (i in seq_along(tracks)) {
                if (.gtrack.writer.exists(finals[i])) {
                    if (!state$replaced[i]) {
                        stop(sprintf("Refusing to overwrite existing %s", finals[i]), call. = FALSE)
                    }
                    if (!.gtrack.writer.rename(finals[i], asides[i])) {
                        stop(sprintf("Failed to rename %s -> %s", finals[i], asides[i]), call. = FALSE)
                    }
                    moved[i] <- TRUE
                }
                ids[i] <- .Call("C_gfile_ids", staging[i], PACKAGE = "misha")
                if (!.gtrack.writer.rename(staging[i], finals[i])) {
                    stop(sprintf("Failed to rename %s -> %s", staging[i], finals[i]), call. = FALSE)
                }
                published[i] <- TRUE
                .gdb.fsync(dirname(finals[i]))
                .gdb.invalidate_dir_cache(finals[i])
            }
            for (i in seq_along(tracks)) {
                .gdb.add_track(tracks[i])
            }
            done <- TRUE
        },
        error = function(e) {
            failure <<- e
        },
        finally = {
            if (!done) {
                kept <- .gtrack.writer.rollback(tracks, finals, asides, moved, published, ids)
                if (length(kept) && is.null(failure)) {
                    warning(.gtrack.writer.kept_message(kept), call. = FALSE)
                }
            }
        }
    )
    if (!is.null(failure)) {
        msg <- conditionMessage(failure)
        if (length(kept)) {
            msg <- paste0(msg, "\n", .gtrack.writer.kept_message(kept))
        }
        stop(msg, call. = FALSE)
    }
    for (old in c(asides[vapply(asides, .gtrack.writer.exists, logical(1))], stale)) {
        .gtrack.writer.remove(old)
    }
    invisible()
}

# Takes back a publication that failed. Only the tracks this writer renamed in are removed (the
# directory it renamed, not another one published at that name since), and the old copies are put
# back. An old copy that cannot be put back, because the rename fails or the name is taken, stays
# under its hidden name; returns those, named by their tracks.
.gtrack.writer.rollback <- function(tracks, finals, asides, moved, published, ids) {
    kept <- character(0)
    for (i in which(published | moved)) {
        if (published[i] && identical(.Call("C_gfile_ids", finals[i], PACKAGE = "misha"), ids[i])) {
            .gdb.trash(finals[i])
        }
        if (moved[i] && .gtrack.writer.exists(asides[i])) {
            if (.gtrack.writer.exists(finals[i]) || !.gtrack.writer.rename(asides[i], finals[i])) {
                kept[tracks[i]] <- asides[i]
            }
        }
        .gdb.invalidate_dir_cache(finals[i])
        if (!.gtrack.writer.exists(finals[i])) {
            try(.gdb.rm_track(tracks[i]), silent = TRUE)
        } else {
            try(.gdb.add_track(tracks[i]), silent = TRUE)
        }
    }
    kept
}

.gtrack.writer.kept_message <- function(kept) {
    paste(sprintf(
        "The previous copy of track %s could not be put back: it is kept at %s (rename it to %s to restore it)",
        names(kept), kept, sub("^\\.(.*)\\.replaced\\.[0-9a-f.]+$", "\\1", basename(kept))
    ), collapse = "\n")
}

.gtrack.writer.close <- function(state, attrs = NULL) {
    .gtrack.writer.check_pid(state)
    if (state$closed) {
        stop("The writer is closed", call. = FALSE)
    }
    .gtrack.writer.check_root(state)
    .gtrack.writer.check_dir(state)
    .gtrack.writer.check_attrs(attrs)
    all_attrs <- as.list(state$attrs)
    for (name in names(attrs)) {
        all_attrs[[name]] <- attrs[[name]]
    }
    tracks <- state$tracks
    finals <- state$finals
    asides <- vapply(finals, .gtrack.writer.aside, character(1), USE.NAMES = FALSE)
    track_attrs <- lapply(tracks, function(track) .gtrack.writer.track_attrs(all_attrs, track))

    # The track names are relative to the directory the writer was created in: the tracks are created
    # and listed there, and the user's directory is restored afterwards
    user_gwd <- get("GWD", envir = .misha)
    if (!identical(user_gwd, state$gwd)) {
        on.exit(.gdir.cd(user_gwd, FALSE), add = TRUE)
        .gdir.cd(state$gwd, FALSE)
    }

    # The writer is closed once it published, or failed in a way that leaves nothing to publish. While
    # it waits for the lock nothing was changed: a close() that does not get it (another process holds
    # it for too long, an interrupt, a close() from inside another publication) leaves the writer open,
    # to be closed again or aborted.
    step <- "stage"
    success <- FALSE
    tryCatch(
        {
            .gtrack.writer.stage(state, track_attrs)
            step <- "lock"
            .gdb.with_publish_lock(finals, {
                step <- "publish"
                .gtrack.writer.publish(state, asides)
            })
            success <- TRUE
        },
        finally = {
            if (success || step != "lock") {
                state$closed <- TRUE
            }
            if (!success && step != "lock") {
                for (stage_dir in state$staging[dir.exists(state$staging)]) {
                    .gdb.trash(stage_dir)
                }
            }
        }
    )
    invisible(tracks)
}
