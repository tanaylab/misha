# Track management functions (exists, path, ls, info, rm)

# Whether each of `names` is in the session's list of tracks: names %in% GTRACKS. %in% compares
# one name with every name of the list, 0.5 ms in a database of 68,000 tracks, and most functions
# that take a track name ask at least once. One name is looked up in the index of GTRACKS that
# track expressions are parsed with (C_gtrack_listed, which answers NULL when %in% is to be asked).
.gtrack_listed <- function(names) {
    gtracks <- get("GTRACKS", envir = .misha)
    if (is.character(names) && length(names) == 1L && is.character(gtracks)) {
        listed <- .Call("C_gtrack_listed", names, gtracks, PACKAGE = "misha")
        if (!is.null(listed)) {
            return(listed)
        }
    }
    names %in% gtracks
}

#' Tests for a track existence
#'
#' Tests for a track existence.
#'
#' This function returns 'TRUE' if a track exists in Genomic Database.
#'
#' @param track track name
#' @return 'TRUE' if a track exists. Otherwise 'FALSE'.
#' @seealso \code{\link{gtrack.ls}}, \code{\link{gtrack.info}},
#' \code{\link{gtrack.create}}, \code{\link{gtrack.rm}}
#' @keywords ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.exists("dense_track")
#'
#' @export gtrack.exists
gtrack.exists <- function(track = NULL) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.exists(track)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gtrack_listed(trackstr)
}


#' Returns the path on disk of a track
#'
#' Returns the path on disk of a track.
#'
#' This function returns the actual file system path where a track is stored.
#' The function works with a single track name or a vector of track names.
#'
#' @param track track name or a vector of track names
#' @return A character vector containing the full paths to the tracks on disk.
#' @seealso \code{\link{gtrack.exists}}, \code{\link{gtrack.ls}},
#' \code{\link{gintervals.path}}
#' @keywords ~track ~path
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.path("dense_track")
#' gtrack.path(c("dense_track", "sparse_track"))
#'
#' @export gtrack.path
gtrack.path <- function(track = NULL) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.path(track)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())

    # Handle vectorized input
    if (length(trackstr) == 0) {
        return(character(0))
    }

    # Use .track_dir function for each track
    paths <- vapply(trackstr, .track_dir, character(1), USE.NAMES = FALSE)

    paths
}

#' Returns the database/dataset path for a track
#'
#' Returns the path of the database or dataset containing a track.
#'
#' When datasets are loaded, tracks can come from either the working database
#' or from loaded datasets. This function returns the source path for each track.
#'
#' @param track track name or a vector of track names
#' @return Character vector of database/dataset paths. Returns NA for non-existent tracks.
#' @seealso \code{\link{gtrack.dbs}}, \code{\link{gtrack.exists}},
#' \code{\link{gtrack.ls}}, \code{\link{gdataset.ls}}
#' @keywords ~track ~database ~path
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.dataset("dense_track")
#'
#' @export gtrack.dataset
gtrack.dataset <- function(track = NULL) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.dataset(track)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    if (length(trackstr) == 0) {
        return(character(0))
    }

    track_db <- get("GTRACK_DATASET", envir = .misha)
    if (is.null(track_db) || length(track_db) == 0) {
        tracks <- get("GTRACKS", envir = .misha)
        groot <- get("GROOT", envir = .misha)
        return(ifelse(trackstr %in% tracks, groot, NA_character_))
    }

    unname(track_db[trackstr])
}

#' Returns the database paths that contain track(s)
#'
#' Returns all database paths that contain a version of a track.
#'
#' When datasets are loaded, a track may exist in multiple locations (working
#' database and/or datasets). This function computes on-demand and returns all
#' such paths, which is useful for debugging when using \code{force=TRUE} with
#' \code{gdataset.load()}.
#'
#' @param track track name or a vector of track names
#' @param dataframe return a data frame with columns \code{track} and \code{db}
#' instead of a named character vector.
#' @return A named character vector of database paths for each track. If
#' \code{dataframe} is TRUE, returns a data frame with columns \code{track} and
#' \code{db}, with multiple rows per track when it appears in multiple databases.
#' @seealso \code{\link{gtrack.dataset}}, \code{\link{gtrack.exists}},
#' \code{\link{gtrack.ls}}, \code{\link{gdataset.ls}}
#' @keywords ~track ~database ~path
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.dbs("dense_track")
#' gtrack.dbs(gtrack.ls(), dataframe = TRUE)
#'
#' @export gtrack.dbs
gtrack.dbs <- function(track = NULL, dataframe = FALSE) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.dbs(track)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gdb.resource_dbs_impl(trackstr, ".track", "track", dataframe, gtrack.dbs)
}

#' Returns information about a track
#'
#' Returns information about a track.
#'
#' Returns information about the track (type, dimensions, size in bytes, etc.).
#' The fields in the returned value vary depending on the type of the track.
#'
#' @param track track name
#' @param validate if TRUE, validates the track index file integrity (for indexed tracks). Default: FALSE
#' @return A list that contains track properties
#' @seealso \code{\link{gtrack.exists}}, \code{\link{gtrack.ls}}
#' @keywords ~track ~info ~property
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.info("dense_track")
#' gtrack.info("rects_track")
#'
#' @export gtrack.info
gtrack.info <- function(track = NULL, validate = FALSE) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.info(track)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    # Use context switching to ensure GWD points to the correct database
    .with_track_context(trackstr, function() {
        .gcall("gtrackinfo", trackstr, validate, .misha_env())
    })
}

#' Reads the files of tracks into the page cache
#'
#' Reads the files of tracks ahead of their use, so that later reads are
#' served from memory.
#'
#' A track file that is not in the operating system's page cache is read from
#' the disk or the file server when a function first needs it, a few pages at
#' a time. On a network file system this costs milliseconds per access, and a
#' scan along whole chromosomes, or of windows at scattered positions, then
#' waits on the file server for most of its time. This function reads the
#' files in large reads by several threads at once. The page cache belongs to
#' the machine: what is read here serves every process on it (multitasking
#' workers, other sessions) until the system needs the memory, and nothing on
#' other machines. The function holds no data itself.
#'
#' With \code{intervals}, a Dense track is read in the bins the intervals
#' overlap (rounded out to blocks of 4 MB of its file), Sparse and Array tracks
#' in the chromosomes the intervals touch, and a 2D track in the chromosome
#' pairs of 2D intervals, or in every pair of the chromosomes of 1D intervals.
#'
#' @param tracks track names: Dense, Sparse, Array and 2D tracks, per-chromosome
#' or indexed
#' @param intervals \code{NULL} (every file of the tracks), or intervals or the
#' name of an intervals set that limit the reading
#' @param threads the number of files or parts of files read at once; on a
#' network file system more threads read faster, up to tens
#' @return The number of bytes read.
#' @seealso \code{\link{gtrack.info}}, \code{\link{gdb.subset}}
#' @keywords ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.prefetch(c("dense_track", "sparse_track"))
#' gtrack.prefetch("dense_track", gintervals(1, 0, 10000))
#'
#' @export gtrack.prefetch
gtrack.prefetch <- function(tracks = NULL, intervals = NULL, threads = 32) {
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))
    if (is.null(tracks)) {
        stop("Usage: gtrack.prefetch(tracks, intervals = NULL, threads = 32)", call. = FALSE)
    }
    .gcheckroot()

    if (!is.character(tracks) || anyNA(tracks)) {
        stop("tracks must be a character vector of track names", call. = FALSE)
    }
    if (!is.numeric(threads) || length(threads) != 1 || is.na(threads) || threads < 1 || threads != floor(threads)) {
        stop("threads must be a positive integer", call. = FALSE)
    }
    tracks <- unique(tracks)
    missing <- setdiff(tracks, get("GTRACKS", envir = .misha))
    if (length(missing)) {
        stop(.with_unlisted_hint(sprintf("Track %s does not exist", missing[1]), missing[1]), call. = FALSE)
    }
    dirs <- vapply(tracks, .track_dir, character(1), USE.NAMES = FALSE)
    .gcall("gtrack_prefetch", dirs, intervals, as.integer(threads), .misha_env())
}

#' Returns a list of track names
#'
#' Returns a list of track names in Genomic Database.
#'
#' This function returns a list of tracks whose name or track attribute value
#' match a pattern (see 'grep'). If called without any arguments all tracks are
#' returned.
#'
#' If pattern is specified without a track attribute (i.e. in the form of
#' 'pattern', either positionally or via the 'pattern' argument) then filtering
#' is applied to the track names. If pattern is supplied with a track attribute
#' (i.e. in the form of 'name = pattern') then track attribute is matched
#' against the pattern.
#'
#' Multiple patterns are applied one after another. The resulted list of tracks
#' should match all the patterns.
#'
#' When multiple databases are connected, the 'db' parameter can be used to
#' filter tracks to only those from a specific database.
#'
#' @param ... additional arguments of either form 'pattern' (matched against
#' track names) or 'attribute = pattern' (matched against a track attribute
#' value)
#' @param pattern optional pattern to match against track names, equivalent to
#' passing it positionally (e.g. \code{gtrack.ls("den*")} and
#' \code{gtrack.ls(pattern = "den*")} are the same). Note that this means a
#' track attribute literally named "pattern" can no longer be filtered by name
#' via \code{...}; use \code{gtrack.ls()} followed by
#' \code{\link{gtrack.attr.get}} instead.
#' @param db optional database path to filter tracks. If specified, only tracks
#' from that database are returned.
#' @param ignore.case,perl,fixed,useBytes see 'grep'
#' @return An array that contains the names of tracks that match the supplied
#' patterns.
#' @seealso \code{\link{grep}}, \code{\link{gtrack.exists}},
#' \code{\link{gtrack.create}}, \code{\link{gtrack.rm}}, \code{\link{gtrack.dataset}}
#' @keywords ~intervals ~ls
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' # get all track names
#' gtrack.ls()
#'
#' # get track names that match the pattern "den*"
#' gtrack.ls("den*")
#'
#' # equivalent, using the 'pattern' argument
#' gtrack.ls(pattern = "den*")
#'
#' # get track names whose "created.by" attribute match the pattern
#' # "create_sparse"
#' gtrack.ls(created.by = "create_sparse")
#'
#' # get track names whose names match the pattern "den*" and whose
#' # "created.by" attribute match the pattern "track"
#' gtrack.ls("den*", created.by = "track")
#'
#' @export gtrack.ls
gtrack.ls <- function(..., pattern = NULL, db = NULL, ignore.case = FALSE, perl = FALSE, fixed = FALSE, useBytes = FALSE) {
    .gcheckroot()

    args <- list(...)

    # 'pattern' is a real formal (unlike the attribute filters below, which arrive
    # through ...) so it is matched by exact name and can no longer be captured as an
    # attribute filter for a track attribute literally named "pattern" (deliberate,
    # accepted tradeoff - see @param pattern above). Treat it exactly like an extra
    # unnamed/positional pattern.
    if (!is.null(pattern)) {
        args <- c(args, list(pattern))
    }

    tracks <- get("GTRACKS", envir = .misha)

    if (is.null(tracks) || !length(tracks)) {
        return(NULL)
    }

    # Filter by database if specified
    if (!is.null(db)) {
        db <- normalizePath(db, mustWork = FALSE)
        track_db <- get("GTRACK_DATASET", envir = .misha)
        if (is.null(track_db)) {
            # Single database: every track belongs to GROOT. (Without this the
            # filter below ran `NULL[tracks]` and dropped every track, so
            # gtrack.ls(db = GROOT) returned NULL.)
            if (!identical(db, get("GROOT", envir = .misha))) {
                return(NULL)
            }
        } else {
            db_by_track <- track_db[tracks]
            if (identical(db, get("GROOT", envir = .misha))) {
                # GTRACK_DATASET may be only partially populated (e.g. it lists
                # only tracks created this session); tracks with no entry are base
                # tracks that belong to GROOT, so keep NA alongside == GROOT.
                tracks <- tracks[is.na(db_by_track) | db_by_track == db]
            } else {
                tracks <- tracks[!is.na(db_by_track) & db_by_track == db]
            }
            if (length(tracks) == 0) {
                return(NULL)
            }
        }
    }

    if (length(args) >= 1) {
        attrs <- c()
        patterns <- c()

        # first filter out file names (this filtering is faster than filtering by track variable)
        for (i in seq_along(args)) {
            arg <- as.character(args[[i]])
            if (is.null(names(args)) || names(args)[i] == "") {
                tracks <- grep(arg, tracks, value = TRUE, ignore.case = ignore.case, perl = perl, fixed = fixed, useBytes = useBytes)
            } else {
                attrs <- c(attrs, names(args)[i])
                patterns <- c(patterns, as.character(args[[i]]))
            }
        }

        # filter out by attributes
        if (length(attrs)) {
            attrs_table <- .gcall("gget_tracks_attrs", tracks, attrs, .misha_env())
            if (is.null(attrs_table)) {
                return(NULL)
            }

            cols <- colnames(attrs_table)
            for (i in seq_along(attrs)) {
                idx <- match(attrs[i], cols)
                if (!is.na(idx)) {
                    attrs_table <- subset(attrs_table, grepl(patterns[i], attrs_table[, idx], ignore.case = ignore.case, perl = perl, fixed = fixed, useBytes = useBytes))
                    if (!nrow(attrs_table)) {
                        return(NULL)
                    }
                }
            }
            tracks <- rownames(attrs_table)
        }
    }

    tracks
}

#' Renames or moves a track
#'
#' Renames a track or moves it to a different namespace within the same database.
#'
#' This function renames a track or moves it to a different namespace (directory)
#' within the same database. The track cannot be moved to a different database.
#' Use \code{\link{gtrack.copy}} followed by \code{\link{gtrack.rm}} if you need
#' to move a track between databases.
#'
#' @param src source track name
#' @param dest destination track name
#' @return None.
#' @seealso \code{\link{gtrack.copy}}, \code{\link{gtrack.rm}},
#' \code{\link{gtrack.exists}}, \code{\link{gtrack.ls}}
#' @keywords ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.create_sparse("test_track", "Test", gintervals(1, 0, 100), 1)
#' gtrack.mv("test_track", "renamed_track")
#' gtrack.exists("renamed_track")
#' gtrack.rm("renamed_track", force = TRUE)
#'
#' @export gtrack.mv
gtrack.mv <- function(src = NULL, dest = NULL) {
    if (is.null(substitute(src)) || is.null(substitute(dest))) {
        stop("Usage: gtrack.mv(src, dest)", call. = FALSE)
    }
    .gcheckroot()

    srcname <- do.call(.gexpr2str, list(substitute(src)), envir = parent.frame())
    destname <- do.call(.gexpr2str, list(substitute(dest)), envir = parent.frame())

    if (srcname == destname) {
        stop("Source and destination track names are the same", call. = FALSE)
    }

    # Check source exists
    if (!.gtrack_listed(srcname)) {
        stop(.with_unlisted_hint(sprintf("Track %s does not exist", srcname), srcname), call. = FALSE)
    }

    # Check destination doesn't exist
    if (.gtrack_listed(destname)) {
        stop(sprintf("Track %s already exists", destname), call. = FALSE)
    }
    # (as .gconfirmtrackcreate(): a track and an interval set of one name make the database unloadable)
    if (destname %in% get("GINTERVS", envir = .misha)) {
        stop(sprintf("Interval %s already exists", destname), call. = FALSE)
    }

    src_dir <- .track_dir(srcname)
    src_db <- .gtrack_db_path(srcname)

    # Destination must be in the same database, by a name relative to where the source's is (GWD in a
    # subdirectory)
    if (!is.null(.gdb.gwd_db())) src_db <- NULL
    dest_dir <- .track_dir(destname, src_db)

    # Check write permission
    .gcheck_write_permission(src_dir, "rename track from")

    # Create destination parent directory if needed
    dest_parent <- dirname(dest_dir)
    if (!dir.exists(dest_parent)) {
        .gwith_umask(dir.create(dest_parent, recursive = TRUE, showWarnings = FALSE))
    }

    # Move the track directory
    success <- file.rename(src_dir, dest_dir)
    if (!success) {
        stop(sprintf("Failed to rename track %s to %s", srcname, destname), call. = FALSE)
    }

    # Clean up empty parent directories from source
    .cleanup_empty_dirs(dirname(src_dir))

    # The on-disk contents of both directories changed: src_dir no longer
    # exists, dest_dir now holds a possibly differently-formatted track.
    # Drop the process-static index-cache entries keyed by those paths so
    # readers don't route through the previous occupant's layout (a stale
    # entry makes gtrack.info() report the old track's type and gextract
    # open the wrong files).
    .gdb.invalidate_dir_cache(c(src_dir, dest_dir))

    # Update cache
    .gdb.rm_track(srcname)
    .gdb.add_track(destname, src_db)

    invisible()
}

#' Copies one or more tracks
#'
#' Creates a copy of an existing track, optionally to a different database.
#' Transparently handles format mismatches (per-chromosome vs indexed) and
#' chromosome-order differences between source and destination databases.
#'
#' Chromosomes that exist in the source database but not in the destination
#' are dropped with a warning.
#'
#' @details
#' For 2D tracks (rectangles, points), cross-database copy requires identical
#' chromosome order in source and destination. Format conversion (per-chromosome
#' to indexed) is supported only when the destination is the active database.
#'
#' @param src source track name(s). Either a single name or a character
#'   vector of names.
#' @param dest destination name. If \code{src} is a single name, this is the
#'   destination track name (defaults to \code{src}). If \code{src} is a
#'   vector, \code{dest} is treated as a namespace prefix (e.g. \code{"ns"}
#'   produces \code{"ns.track1"}, \code{"ns.track2"}, ...). NULL keeps each
#'   track's name.
#' @param db destination database root. Must be the current \code{GROOT} or a
#'   member of \code{GDATASETS}. NULL means the current working directory db.
#' @param overwrite if TRUE, replace an existing destination track.
#'
#' @return invisibly, the character vector of created track names.
#' @seealso \code{\link{gtrack.mv}}, \code{\link{gtrack.rm}}
#' @keywords ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.copy("dense_track", "dense_track_copy")
#' gtrack.exists("dense_track_copy")
#' gtrack.rm("dense_track_copy", force = TRUE)
#'
#' @export gtrack.copy
gtrack.copy <- function(src = NULL, dest = NULL, db = NULL, overwrite = FALSE) {
    if (is.null(substitute(src))) {
        stop("Usage: gtrack.copy(src, dest = NULL, db = NULL, overwrite = FALSE)", call. = FALSE)
    }
    .gcheckroot()

    # Resolve src names: support both unquoted single name (back-compat) and
    # character vectors.
    if (is.character(src)) {
        srcnames <- src
    } else {
        srcnames <- do.call(.gexpr2str, list(substitute(src)), envir = parent.frame())
    }

    if (length(srcnames) == 0) {
        return(invisible(character(0)))
    }

    if (is.null(dest)) {
        destnames <- srcnames
    } else if (length(srcnames) == 1) {
        destnames <- if (is.character(dest)) {
            if (length(dest) != 1) {
                stop("When copying a single track, 'dest' must be a single name or NULL.",
                    call. = FALSE
                )
            }
            dest
        } else {
            do.call(.gexpr2str, list(substitute(dest)), envir = parent.frame())
        }
    } else {
        if (!is.character(dest) || length(dest) != 1) {
            stop("When copying multiple tracks, 'dest' must be a single namespace prefix or NULL.",
                call. = FALSE
            )
        }
        prefix <- sub("\\.+$", "", dest)
        destnames <- paste(prefix, srcnames, sep = ".")
    }

    dest_db <- .gtrack.copy.resolve_dest_db(db)
    if (identical(dest_db, get("GROOT", envir = .misha))) {
        .gcheck_writable("create tracks")
    }
    .gcheck_write_permission(file.path(dest_db, "tracks"), "copy track to")

    # The destination, once for all tracks: its format, and its chrom order, read when a track first
    # needs it. A loaded dataset with no sequence of its own is in its database's format
    # (.gdb.is_indexed_at), which an indexed track is copied in; any other track goes into it as it
    # is, by its own seq/ (none: per-chromosome).
    dest_info <- new.env(parent = emptyenv())
    dest_info$db <- dest_db
    dest_info$indexed <- .gdb.is_indexed_at(dest_db)
    dest_info$seq_indexed <- all(file.exists(file.path(dest_db, "seq", c("genome.idx", "genome.seq"))))
    # A loaded dataset that numbers the chromosomes differently from the working database
    # (gdataset.load() keeps its order in GDATASET_CHROMS) is read with the session's chrom ids
    # but its own as a working database: it gets files named by chromosome, which read right in both.
    if (!is.null(get0("GDATASET_CHROMS", envir = .misha, ifnotfound = NULL)[[dest_db]])) {
        dest_info$indexed <- FALSE
        dest_info$seq_indexed <- FALSE
    }

    created <- character(0)
    for (i in seq_along(srcnames)) {
        created <- c(created, .gtrack.copy.one(srcnames[i], destnames[i], dest_info, overwrite))
    }

    invisible(created)
}

# Resolve the destination db path. NULL -> the db that owns the current GWD.
# Otherwise validate that the explicit path is loaded.
.gtrack.copy.resolve_dest_db <- function(db) {
    if (is.null(db)) {
        # in a subdirectory (gdir.cd()), the database whose names the session lists
        gwd_db <- .gdb.gwd_db()
        if (!is.null(gwd_db)) {
            if (is.na(gwd_db)) {
                stop("The working directory is in no loaded database; give the destination with db.", call. = FALSE)
            }
            return(gwd_db)
        }
        gwd <- get("GWD", envir = .misha)
        groot <- get("GROOT", envir = .misha)
        gdatasets <- get("GDATASETS", envir = .misha)
        if (is.null(gdatasets)) gdatasets <- character(0)
        for (g in c(groot, gdatasets)) {
            if (.gpath_is_within(gwd, file.path(g, "tracks"))) {
                return(g)
            }
        }
        return(groot)
    }
    db <- normalizePath(db, mustWork = TRUE)
    groot <- get("GROOT", envir = .misha)
    gdatasets <- get("GDATASETS", envir = .misha)
    if (is.null(gdatasets)) gdatasets <- character(0)
    if (!(db %in% c(groot, gdatasets))) {
        # Cross-genome destinations cannot be loaded via gdataset.load() (which
        # enforces matching chrom_sizes.txt). For gtrack.copy we only require
        # the destination to look like a valid misha db: chrom_sizes.txt and
        # tracks/ must exist. Other invariants (chrom names, indexed format)
        # are picked up by the pipeline.
        if (!file.exists(file.path(db, "chrom_sizes.txt"))) {
            stop(sprintf(
                "Destination db %s does not contain a chrom_sizes.txt file.",
                db
            ), call. = FALSE)
        }
        if (!dir.exists(file.path(db, "tracks"))) {
            stop(sprintf(
                "Destination db %s does not contain a tracks/ directory.",
                db
            ), call. = FALSE)
        }
    }
    db
}

# Copy a single track. Returns the destination track name on success.
.gtrack.copy.one <- function(srcname, destname, dest_info, overwrite) {
    dest_db <- dest_info$db
    if (!.gtrack_listed(srcname)) {
        stop(.with_unlisted_hint(sprintf("Track %s does not exist", srcname), srcname), call. = FALSE)
    }

    src_db <- .gtrack_db_path(srcname)
    if (is.null(src_db)) src_db <- get("GROOT", envir = .misha)

    src_dir <- .track_dir(srcname)
    dest_dir <- .track_dir(destname, dest_db)

    # the same name in the same database, or the same directory by two names (a linked directory,
    # another path to the database)
    if ((srcname == destname && identical(src_db, dest_db)) ||
        normalizePath(src_dir, mustWork = FALSE) == normalizePath(dest_dir, mustWork = FALSE)) {
        stop(sprintf("Source and destination are the same track: %s", srcname), call. = FALSE)
    }

    # a track and an interval set of one name make the database unloadable (as gtrack.mv)
    if ((dest_db %in% c(get("GROOT", envir = .misha), get("GDATASETS", envir = .misha)) && destname %in% get("GINTERVS", envir = .misha)) ||
        file.exists(.intervals_dir(destname, dest_db))) {
        stop(sprintf("Interval %s already exists", destname), call. = FALSE)
    }

    # Use the filesystem as the source of truth for "destination already exists".
    # An in-memory cache check is fragile when dest_db is not in GDATASETS.
    if (dir.exists(dest_dir) && !overwrite) {
        stop(sprintf(
            "Track %s already exists in %s; use overwrite=TRUE to replace.",
            destname, dest_db
        ), call. = FALSE)
    }

    src_indexed <- file.exists(file.path(src_dir, "track.idx"))
    dest_indexed <- if (src_indexed) dest_info$indexed else dest_info$seq_indexed
    info <- gtrack.info(srcname)
    is_2d <- info$type %in% c("rectangles", "points")

    # An indexed track (track.idx) is keyed by chrom ids: reading one takes the source's order (the
    # source is loaded: the order gsetroot() gave), writing one the destination's, and a 2D track
    # is copied in its own format, so an indexed one needs both. Per-chromosome files are copied by
    # name, by the chrom_sizes.txt names, as before, and need no order. Per-pair files are named by
    # the names gsetroot() gives, which the two databases have to share, in any order; a
    # destination that cannot show them (.gdb.chrom_names_at() stops for one without sequence) is
    # compared by its chrom_sizes.txt names.
    # The destination's names are read once, when a track first needs them
    if ((is_2d || dest_indexed) && is.null(dest_info$chroms)) {
        dest_info$chroms <- tryCatch(.gdb.chrom_names_at(dest_db), error = function(e) e)
    }
    order_known <- (is_2d || dest_indexed) && !inherits(dest_info$chroms, "error")
    if ((if (is_2d) src_indexed else dest_indexed) && !order_known) {
        stop(dest_info$chroms)
    }
    if (src_indexed || (is_2d && order_known)) {
        src_chroms <- .gdb.chrom_names_at(src_db)
    } else {
        src_chroms <- utils::read.csv(file.path(src_db, "chrom_sizes.txt"), sep = "\t", header = FALSE, colClasses = c("character", "numeric"))[[1]]
    }
    if (order_known) {
        dest_chroms <- dest_info$chroms
    } else {
        dest_chroms <- utils::read.csv(file.path(dest_db, "chrom_sizes.txt"), sep = "\t", header = FALSE, colClasses = c("character", "numeric"))[[1]]
    }

    # Every check that can stop the copy comes before the destination is touched (overwrite = TRUE
    # sets the track there aside, and puts it back if the copy fails later)
    if (is_2d && src_indexed && !identical(src_chroms, dest_chroms)) {
        stop(sprintf(
            "Cross-db copy of 2D track %s requires identical chromosome order in source and destination.",
            srcname
        ), call. = FALSE)
    }
    # (a loaded dataset's recorded order has its chrom_sizes.txt names, which may lack "chr")
    if (is_2d && !src_indexed && !setequal(sub("^chr", "", src_chroms), sub("^chr", "", dest_chroms))) {
        stop(sprintf(
            "Cross-db copy of 2D track %s requires the same chromosome names in source and destination.",
            srcname
        ), call. = FALSE)
    }
    if (is_2d && src_indexed && !dest_indexed) {
        stop(sprintf(
            "Cross-db copy of indexed 2D track %s into a per-chromosome database is not yet supported.",
            destname
        ), call. = FALSE)
    }
    if (is_2d && dest_indexed && !src_indexed && dest_db != get("GROOT", envir = .misha)) {
        # gtrack.2d.convert_to_indexed reads GROOT directly in C++, so it only works when dest_db
        # is the active database. Cross-db 2D conversion is a follow-up.
        stop(sprintf(
            "Cross-db copy of 2D track %s with format conversion to a non-active dataset is not yet supported.",
            destname
        ), call. = FALSE)
    }
    gwd_db <- .gdb.gwd_db()
    if (!is.null(gwd_db) && identical(gwd_db, dest_db) && !identical(.gdb.path_db(dest_dir), dest_db)) {
        # in a subdirectory (gdir.cd()), a name that leads into another database kept below it
        stop(sprintf("Track %s would be written inside another database under %s.", destname, get("GWD", envir = .misha)), call. = FALSE)
    }
    if (is_2d && dest_indexed && !src_indexed && !is.null(gwd_db) && !identical(gwd_db, dest_db)) {
        # converted by its name, which the session lists only under GWD (.gdb.add_track())
        stop(sprintf(
            "Copy of 2D track %s with format conversion into %s is not supported from a directory of another database; gdir.cd() into %s first.",
            destname, dest_db, file.path(dest_db, "tracks")
        ), call. = FALSE)
    }
    if (!is_2d) {
        # the per-chromosome files the copy would have (an indexed track splits into one per contig)
        # (by their chromosomes' names or their own, which the pipeline below matches too)
        src_files <- if (src_indexed) src_chroms else unlist(.gchrom_files(src_dir, FALSE)[c("chrom", "file")], use.names = FALSE)
        # a computed track's pair files, or none named by a chromosome: its files, as before
        if (!src_indexed && (info$type == "computed" || !length(src_files))) {
            src_files <- setdiff(list.files(src_dir), .TRACK_INTERNAL_FILES)
        }
        # matched as .gtrack.copy.match_chrom_alias() does (the name or its "chr" toggle), at once
        src_files <- unique(src_files)
        toggled <- ifelse(startsWith(src_files, "chr"), substring(src_files, 4), paste0("chr", src_files))
        if (length(src_files) && !any(src_files %in% dest_chroms | toggled %in% dest_chroms)) {
            stop(sprintf(
                "gtrack.copy(%s): no chromosomes from source database are present in destination; refusing to create empty track.",
                destname
            ), call. = FALSE)
        }
    }

    groot <- get("GROOT", envir = .misha)
    gdatasets <- get("GDATASETS", envir = .misha)
    if (is.null(gdatasets)) gdatasets <- character(0)
    dest_db_loaded <- dest_db %in% c(groot, gdatasets)

    dest_parent <- dirname(dest_dir)
    if (!dir.exists(dest_parent)) {
        .gwith_umask(dir.create(dest_parent, recursive = TRUE, showWarnings = FALSE))
    }
    # Leftovers of writers that died before they could clean up (.gdb.trash_sweep_old), as the creators do
    try(.gdb.trash_sweep_old(dest_parent), silent = TRUE)

    # The copy is made in a hidden staging directory and moved under the real name only once it is
    # complete, so that a copy killed at any point (SIGKILL, OOM: no handler runs) leaves at the real
    # name either the track that was there or the complete copy. A staging directory left by a killed
    # copy is removed by the next writer in the directory (.gdb.trash_sweep_old).
    stage_dir <- file.path(dest_parent, .gdb.staging_name(basename(dest_dir)))
    on.exit(
        if (dir.exists(stage_dir)) {
            .gdb.trash(stage_dir)
        },
        add = TRUE
    )
    # A 2D track converted to indexed is converted by its name (gtrack.2d.convert_to_indexed), so
    # once in place
    convert_2d <- is_2d && dest_indexed && !src_indexed
    .gtrack.copy.pipeline(
        src_dir, stage_dir, src_chroms, dest_chroms,
        src_indexed, dest_indexed, info$type, destname, dest_db
    )
    .gdb.fsync(stage_dir, recursive = TRUE)

    aside <- NULL
    success <- FALSE
    # the cache's dirty flag for the swap (.gdb.cache_mark_dirty): the name stays in .db.cache throughout,
    # so a copy killed before the flag is removed leaves the cache for the next session to rescan
    swap_mark <- NULL
    # whether this call's copy is at the real name: only then is what is there this call's to move away
    placed <- FALSE
    if (dir.exists(dest_dir)) {
        if (!overwrite) { # another session created it while this one copied
            stop(sprintf(
                "Track %s already exists in %s; use overwrite=TRUE to replace.",
                destname, dest_db
            ), call. = FALSE)
        }
        # The existing track is set aside until the copy is in place and has succeeded, and comes
        # back if any step fails (bypassing gtrack.rm, which insists the database is loaded). Its name
        # is a hidden one no cleanup removes (not a staging or trash name): if the copy is killed
        # between the two renames, it is the only copy of the track, kept there. If the copy fails
        # after another session's track took the name, that track replaced it, and it goes to the
        # trash.
        aside_path <- tempfile(".", dest_parent)
        tracks_before <- get("GTRACKS", envir = .misha)
        track_db_before <- get("GTRACK_DATASET", envir = .misha)
        # registered before the rename, so that an interrupt right after it still brings the track back
        on.exit(
            if (!success && !is.null(aside) && dir.exists(aside)) {
                # the failed copy is moved away first (it may not be removable at once, e.g. read-only
                # files kept by copy.mode), then the existing track comes back, with the session's
                # track list as it was. Only this call's copy: what another session put at the name
                # meanwhile stays, and replaced the track set aside, which goes to the trash.
                failed <- file.path(dest_parent, .gdb.staging_name(basename(dest_dir)))
                if (!placed || (dir.exists(dest_dir) && !suppressWarnings(file.rename(dest_dir, failed)))) {
                    failed <- NULL
                }
                # this call's copy, placed, still holds the name: it could not be moved away
                own_copy_there <- placed && is.null(failed) && dir.exists(dest_dir)
                if (!dir.exists(dest_dir) && suppressWarnings(file.rename(aside, dest_dir))) {
                    .gdb.invalidate_dir_cache(dest_dir)
                    assign("GTRACKS", tracks_before, envir = .misha)
                    assign("GTRACK_DATASET", track_db_before, envir = .misha)
                    # the track is back under its name, which .db.cache still lists unless a rescan ran
                    # meanwhile (it removes the swap's flag): only a flag still there shows that it did not
                    if (!.gdb.cache_clear_dirty(dest_db, swap_mark)) .gdb.cache_mark_dirty(dest_db)
                } else {
                    # the name may now hold nothing, or another session's track
                    .gdb.cache_mark_dirty(dest_db)
                    # (what holds the name now is a track this session lists, as it did)
                    if (dir.exists(dest_dir)) {
                        .gdb.invalidate_dir_cache(dest_dir)
                        assign("GTRACKS", tracks_before, envir = .misha)
                        assign("GTRACK_DATASET", track_db_before, envir = .misha)
                    }
                    if (dir.exists(dest_dir) && !own_copy_there) {
                        # given a staging name first, so that the sweep of staging directories removes it
                        # if the trash fails
                        replaced <- file.path(dest_parent, .gdb.staging_name(basename(dest_dir)))
                        if (!suppressWarnings(file.rename(aside, replaced))) {
                            replaced <- aside
                        }
                        .gdb.trash(replaced)
                        warning(sprintf("The copy over %s failed, and another session's track holds the name now; the track that was there was moved to the trash", dest_dir), call. = FALSE)
                    } else {
                        # (the name holds nothing, or this call's failed copy: the track set aside is the
                        # only copy of it)
                        warning(sprintf("The copy over %s failed; the track that was there is kept at %s", dest_dir, aside), call. = FALSE)
                    }
                }
                if (!is.null(failed) && dir.exists(failed)) {
                    .gdb.trash(failed)
                }
                .gdb.cache_clear_dirty(dest_db, swap_mark)
            },
            add = TRUE
        )
        # (made before the old track is moved: a kill right after the move finds the cache dirty)
        if (dest_db_loaded) {
            swap_mark <- .gdb.cache_mark_dirty(dest_db, legacy = FALSE)
        }
        # set before the rename, so that an interrupt right after it still finds the track there (unless the
        # name is taken: what is there is not this track)
        aside <- if (!file.exists(aside_path)) aside_path
        if (is.null(aside) || !suppressWarnings(file.rename(dest_dir, aside_path))) {
            aside <- NULL
            .gdb.cache_clear_dirty(dest_db, swap_mark)
            stop(sprintf(
                "Failed to set the existing destination %s aside; copy aborted.",
                dest_dir
            ), call. = FALSE)
        }
        .gdb.invalidate_dir_cache(dest_dir)
        # a loaded destination keeps the name in its lists and .db.cache (the copy takes it); an
        # unloaded one is rescanned when loaded
        if (!dest_db_loaded) {
            .gdb.cache_mark_dirty(dest_db)
        }
    }

    # (a name taken meanwhile by another writer is not replaced: a directory with files in it cannot be
    # renamed over)
    if (!suppressWarnings(file.rename(stage_dir, dest_dir))) {
        stop(sprintf("Failed to rename %s -> %s", stage_dir, dest_dir), call. = FALSE)
    }
    placed <- TRUE
    .gdb.fsync(dest_parent)
    .gdb.invalidate_dir_cache(dest_dir)
    # the name holds a complete track again (removed before .gdb.add_track, which leaves a dirty cache as it is)
    if (.gdb.cache_clear_dirty(dest_db, swap_mark)) {
        swap_mark <- NULL
    }
    tryCatch(
        {
            if (dest_db_loaded) {
                .gdb.add_track(destname, dest_db)
            } else {
                # Cross-db copy to an unloaded path: skip in-memory registration to
                # avoid state leakage; mark the dest db's cache dirty so a later
                # gsetroot/gdataset.load will pick up the new track on rescan.
                .gdb.cache_mark_dirty(dest_db)
            }
            if (convert_2d) {
                .with_db_context(dest_db, function() {
                    .gtrack.2d.convert_to_indexed(destname, remove.old = TRUE)
                })
            }
        },
        error = function(e) {
            # a copy that was not there before goes (a track set aside comes back on exit, above)
            if (is.null(aside)) {
                .gdb.trash(dest_dir)
                if (dest_db_loaded) {
                    .gdb.rm_track(destname, db = dest_db)
                }
            }
            stop(e)
        }
    )
    success <- TRUE
    if (!is.null(aside)) {
        # no longer needed: given a staging name first, so that the sweep of staging directories removes
        # it if the trash fails
        old <- file.path(dest_parent, .gdb.staging_name(basename(dest_dir)))
        if (!suppressWarnings(file.rename(aside, old))) {
            old <- aside
        }
        .gdb.trash(old)
    }
    destname
}

# The full per-track copy pipeline:
#   copy dir -> [decode if src indexed] -> [drop unmapped chroms] -> [encode if dest indexed]
.gtrack.copy.pipeline <- function(src_dir, dest_dir,
                                  src_chroms, dest_chroms,
                                  src_indexed, dest_indexed,
                                  track_type, destname, dest_db) {
    same_order <- identical(src_chroms, dest_chroms)

    # Fast path: same format + same chrom order
    if (same_order && (src_indexed == dest_indexed)) {
        .gtrack.copy.raw_dir(src_dir, dest_dir)
        return(invisible())
    }

    # 2D track: at this point we know either format or chrom order differs.
    # .gtrack.copy.one already stopped for differing chrom orders and for the format changes not
    # supported (indexed into per-chromosome, or into a database that is not the active one).
    # (converted to indexed by the caller, once in place: .gtrack.copy.one)
    if (track_type %in% c("rectangles", "points")) {
        .gtrack.copy.raw_dir(src_dir, dest_dir)
        return(invisible())
    }

    # 1D pipeline
    .gtrack.copy.raw_dir(src_dir, dest_dir)

    if (src_indexed) {
        .gtrack.split_indexed_to_per_chrom(dest_dir, src_chroms, remove_indexed = TRUE)
    } else {
        # the files the source is read from, by its canonical names; the files they hid go
        # (.gchrom_files)
        files <- .gchrom_files(src_dir, FALSE)
        # whether the destination has a name, as .gtrack.copy.match_chrom_alias() matches it (the name or its "chr" toggle)
        in_dest <- function(names) names %in% dest_chroms | ifelse(startsWith(names, "chr"), substring(names, 4), paste0("chr", names)) %in% dest_chroms
        # of the files of a chromosome with the same bytes (names of one file, or copies of them), one whose
        # own name the destination has, where neither the used one's name nor its chromosome's is there
        same_bytes <- function(f1, f2) {
            identical(readBin(f1, "raw", file.size(f1)), readBin(f2, "raw", file.size(f2)))
        }
        file_in_dest <- in_dest(files$file)
        others <- which(!files$used & file_in_dest)
        for (i in which(files$used & !in_dest(files$chrom) & !file_in_dest & files$chrom %in% files$chrom[others])) {
            for (j in others[files$chrom[others] == files$chrom[i]]) {
                if (same_bytes(file.path(src_dir, files$file[i]), file.path(src_dir, files$file[j]))) {
                    files$used[c(i, j)] <- c(FALSE, TRUE)
                    break
                }
            }
        }
        unlink(file.path(dest_dir, files$file[!files$used]))
        files <- files[files$used & files$file != files$chrom, ]
        # one whose own name the destination has, and its chromosome's name not (as "M" for chrMT into
        # a database with chrM), keeps its name, as before
        files <- files[in_dest(files$chrom) | !in_dest(files$file), ]
        if (!all(file.rename(file.path(dest_dir, files$file), file.path(dest_dir, files$chrom)))) {
            stop(sprintf("Failed to rename the chromosome files of %s in %s", destname, dest_dir), call. = FALSE)
        }
    }

    # Drop per-chrom files for chroms not in dest_chroms.
    # Tolerate the chr-prefix variant the indexed-conversion code already tolerates
    # (see src/GenomeTrackIndexedFormat.cpp:218-234).
    files_in_dir <- list.files(dest_dir, full.names = FALSE)
    dest_with_variants <- unique(c(
        dest_chroms,
        ifelse(startsWith(dest_chroms, "chr"), substr(dest_chroms, 4, nchar(dest_chroms)),
            paste0("chr", dest_chroms)
        )
    ))
    internal <- .TRACK_INTERNAL_FILES
    candidates_for_drop <- setdiff(files_in_dir, internal)
    dropped <- candidates_for_drop[!(candidates_for_drop %in% dest_with_variants)]
    if (length(dropped) > 0) {
        warning(sprintf(
            "gtrack.copy(%s): dropped chromosomes not present in destination: %s",
            destname, paste(dropped, collapse = ", ")
        ), call. = FALSE)
        for (f in dropped) unlink(file.path(dest_dir, f))
    }

    remaining_per_chrom_files <- setdiff(
        list.files(dest_dir, full.names = FALSE),
        internal
    )
    if (length(candidates_for_drop) > 0 && length(remaining_per_chrom_files) == 0) {
        unlink(dest_dir, recursive = TRUE)
        stop(sprintf(
            "gtrack.copy(%s): no chromosomes from source database are present in destination; refusing to create empty track.",
            destname
        ), call. = FALSE)
    }

    # Canonicalize remaining per-chrom filenames to dest's preferred form.
    # After the drop pass, surviving files may be named by src's convention
    # (e.g. "chr1") while dest expects another (e.g. "1"). Rename so the
    # pack helper or downstream readers find them.
    remaining <- setdiff(list.files(dest_dir, full.names = FALSE), internal)
    for (f in remaining) {
        canonical <- .gtrack.copy.match_chrom_alias(f, dest_chroms)
        if (!is.null(canonical) && canonical != f) {
            ok <- file.rename(file.path(dest_dir, f), file.path(dest_dir, canonical))
            if (!ok) {
                stop(sprintf(
                    "Failed to rename %s -> %s in %s",
                    f, canonical, dest_dir
                ), call. = FALSE)
            }
        }
    }

    if (dest_indexed) {
        if (track_type %in% c("dense", "sparse", "array")) {
            .gtrack.pack_per_chrom_to_indexed(dest_dir, dest_chroms, track_type)
        } else {
            # 2D types: fall back to the existing path. The 2D code currently has the
            # same GROOT-coupling caveat as the 1D path; for now require dest_db == GROOT
            # for 2D indexed conversion.
            stop(sprintf(
                "Cross-db copy of 2D track %s with format conversion to a non-active dataset is not yet supported.",
                destname
            ), call. = FALSE)
        }
    }
    invisible()
}

# Raw file copy of an entire .track directory.
.gtrack.copy.raw_dir <- function(src_dir, dest_dir) {
    if (!.gwith_umask(dir.create(dest_dir, showWarnings = FALSE)) && !dir.exists(dest_dir)) {
        stop(sprintf("Failed to create %s", dest_dir), call. = FALSE)
    }
    dirs <- setdiff(list.dirs(src_dir, full.names = FALSE, recursive = TRUE), "")
    files <- list.files(src_dir, all.files = TRUE, no.. = TRUE, recursive = TRUE)
    files <- files[!.gdb.is_writer_file(files)]
    # copied in C++, which reports an error that shows only when the copy is synced or closed (a full disk, a
    # quota); file.copy() does not
    tryCatch(
        .gwith_umask({
            for (dir in dirs) {
                if (!dir.create(file.path(dest_dir, dir), showWarnings = FALSE)) {
                    stop(sprintf("Failed to create %s", file.path(dest_dir, dir)), call. = FALSE)
                }
            }
            .gcall("gdb_copy_files", file.path(src_dir, files), file.path(dest_dir, files), .misha_env())
            for (dir in rev(dirs)) { # once filled: the source's may be read-only
                Sys.chmod(file.path(dest_dir, dir), file.mode(file.path(src_dir, dir)))
            }
        }),
        error = function(e) {
            unlink(dest_dir, recursive = TRUE)
            .gdb.invalidate_dir_cache(dest_dir)
            stop(sprintf("Failed to copy %s into %s: %s", src_dir, dest_dir, conditionMessage(e)), call. = FALSE)
        }
    )
    # dest_dir's layout is whatever we just copied in; a cache entry left
    # over from a previous track at this path would misroute reads.
    .gdb.invalidate_dir_cache(dest_dir)
}

# Given a per-chrom filename and the destination's chrom list, return the
# destination chrom name that this file represents (tolerating chr-prefix
# variation). Returns NULL if no match.
.gtrack.copy.match_chrom_alias <- function(filename, dest_chroms) {
    if (filename %in% dest_chroms) {
        return(filename)
    }
    # Try toggling the "chr" prefix
    if (startsWith(filename, "chr")) {
        stripped <- substring(filename, 4)
        if (stripped %in% dest_chroms) {
            return(stripped)
        }
    } else {
        prefixed <- paste0("chr", filename)
        if (prefixed %in% dest_chroms) {
            return(prefixed)
        }
    }
    NULL
}

# Temporarily switch GWD to where the given db's names are (.gdb.names_dir()) for the duration of
# fn(). NULL: GWD.
.with_db_context <- function(dest_db, fn) {
    correct_gwd <- .gdb.names_dir(dest_db)
    current_gwd <- get("GWD", envir = .misha)
    if (correct_gwd == current_gwd) {
        return(fn())
    }
    assign("GWD", correct_gwd, envir = .misha)
    on.exit(assign("GWD", current_gwd, envir = .misha), add = TRUE)
    fn()
}

#' Deletes a track
#'
#' Deletes a track.
#'
#' This function deletes a track from the Genomic Database. By default
#' 'gtrack.rm' requires the user to interactively confirm the deletion. Set
#' 'force' to 'TRUE' to suppress the user prompt.
#'
#' @param track track name
#' @param force if 'TRUE', suppresses user confirmation of a named track removal
#' @param db optional database path to delete the track from when multiple
#' databases are connected
#' @return None.
#' @seealso \code{\link{gtrack.exists}}, \code{\link{gtrack.ls}},
#' \code{\link{gtrack.create}}, \code{\link{gtrack.2d.create}},
#' \code{\link{gtrack.create_sparse}}, \code{\link{gtrack.smooth}}
#' @keywords ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.create("new_track", "Test track", "2 * dense_track")
#' gtrack.exists("new_track")
#' gtrack.rm("new_track", force = TRUE)
#' gtrack.exists("new_track")
#'
#' @export gtrack.rm
gtrack.rm <- function(track = NULL, force = FALSE, db = NULL) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.rm(track, force = FALSE, db = NULL)", call. = FALSE)
    }
    .gcheckroot()

    trackname <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    if (!is.null(db)) {
        db <- normalizePath(db, mustWork = FALSE)
        groot <- get("GROOT", envir = .misha)
        gdatasets <- get("GDATASETS", envir = .misha)
        if (is.null(gdatasets)) gdatasets <- character(0)
        groots <- c(groot, gdatasets)
        if (!(db %in% groots)) {
            stop(sprintf("Database %s is not connected", db), call. = FALSE)
        }
    }
    dirname <- .track_dir(trackname, db)

    # check whether track appears among GTRACKS
    if (!.gtrack_listed(trackname)) {
        if (force) {
            existed <- dir.exists(dirname)
            trashed <- .gdb.trash(dirname)
            if (existed && !trashed) {
                message(sprintf("Failed to delete track %s", trackname))
                return(invisible())
            }
            # a FASTA genome has no tracks and a private root that is not written
            if (!existed && .gdb.is_fasta_root(if (is.null(db)) get("GROOT", envir = .misha) else db)) {
                return(invisible())
            }
            .gdb.rm_track(trackname, trackdir = dirname, db = db)
            return(invisible())
        }
        msg <- sprintf("Track %s does not exist", trackname)
        # with db=, the hint is for a track on disk in that database only
        if (is.null(db) || dir.exists(dirname)) {
            msg <- .with_unlisted_hint(msg, trackname)
        }
        stop(msg, call. = FALSE)
    }

    if (!is.null(db) && !file.exists(dirname)) {
        if (force) {
            return(invisible())
        }
        stop(.with_unlisted_hint(sprintf("Track %s does not exist in database %s", trackname, db), trackname), call. = FALSE)
    }

    # Check write permission before attempting to delete
    .gcheck_write_permission(dirname, "delete track from")

    answer <- "N"
    if (force) {
        answer <- "Y"
    } else {
        if (!interactive()) {
            stop(sprintf("Refusing to delete track %s in non-interactive session without force = TRUE", trackname), call. = FALSE)
        }
        str <- sprintf("Are you sure you want to delete track %s (Y/N)? ", trackname)
        message(str)
        answer <- toupper(readLines(n = 1))
        if (!length(answer)) answer <- "N"
    }

    if (answer == "Y" || answer == "YES") {
        trashed <- .gdb.trash(dirname)
        if (!trashed) {
            message(sprintf("Failed to delete track %s", trackname))
        } else {
            .gdb.rm_track(trackname, trackdir = dirname, db = db)
        }
    }
}
