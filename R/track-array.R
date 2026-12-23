.gslice <- function(trackstr, slice) {
    res <- list()
    colnames <- .gtrack.array.get_colnames(trackstr)

    if (is.null(slice)) {
        res$slice <- NULL
        res$colnames <- names(colnames)
    } else if (typeof(slice) == "character") {
        slice <- unique(slice)
        res$slice <- colnames[slice]
        res$colnames <- names(res$slice)

        idx <- match(NA, res$slice)
        if (!is.na(idx)) {
            stop(sprintf("%s does not appear among the column names of track %s", slice[idx], trackstr), call. = FALSE)
        }
    } else if (is.numeric(slice) || is.integer(slice)) {
        if (anyNA(slice)) {
            stop("Slice indices must not be NA", call. = FALSE)
        }
        if (TRUE %in% (as.integer(slice) != slice)) {
            stop("Invalid type of slice parameter", call. = FALSE)
        }

        slice <- unique(slice)
        slice <- as.integer(slice)

        outofrange <- slice < 1 | slice > length(colnames)
        if (TRUE %in% outofrange) {
            stop(sprintf("Slice index %d is out of range for track %s", slice[match(TRUE, outofrange)], trackstr), call. = FALSE)
        }

        res$slice <- colnames[slice]
        res$colnames <- names(res$slice)
    } else {
        stop("Invalid type of slice parameter", call. = FALSE)
    }

    res
}

# .gtrack.create_test_arrays <- function(track, minsize, maxsize, intervals = get("ALLGENOME", envir = .misha), iterator = NULL) {
#     if (is.null(substitute(track))) {
#         stop("Usage: .gtrack.create_test_arrays(track, expr, iterator = NULL, band = NULL)", call. = FALSE)
#     }
#     .gcheckroot()

#     trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
#     .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())
#     trackdir <- .track_dir(trackstr)

#     direxisted <- file.exists(trackdir)

#     if (!is.na(match(trackstr, get("GTRACKS", envir = .misha)))) {
#         stop(sprintf("Track %s already exists", trackstr), call. = FALSE)
#     }

#     .gconfirmtrackcreate(trackstr)
#     success <- FALSE
#     tryCatch(
#         {
#             colnames <- .gcall("gcreate_arrays_track", trackstr, minsize, maxsize, "1", intervals, .iterator, .misha_env())
#             .gdb.add_track(trackstr)
#             .gtrack.array.set_colnames(trackstr, colnames, FALSE)
#             .gtrack.attr.set(trackstr, "created.by", ".gtrack.create_test_arrays", TRUE)
#             .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
#             success <- TRUE
#         },
#         finally = {
#             if (!success && !direxisted) {
#                 unlink(trackdir, recursive = TRUE)
#                 .gdb.rm_track(trackstr)
#             }
#         }
#     )
#     retv <- 0 # suppress return value
# }


.gtrack.array.get_colnames <- function(trackstr) {
    .gcheckroot()

    if (is.na(match(trackstr, get("GTRACKS", envir = .misha)))) {
        stop(.with_unlisted_hint(sprintf("Track %s does not exist", trackstr), trackstr), call. = FALSE)
    }

    if (.gcall_noninteractive(gtrack.info, trackstr)$type != "array") {
        stop("gtrack.array.get_colnames can only be applied to array tracks", call. = FALSE)
    }

    trackdir <- .track_dir(trackstr)
    filename <- paste(trackdir, ".colnames", sep = "/")

    if (!file.exists(filename)) {
        stop(sprintf("File %s does not exist", filename), call. = FALSE)
    }

    f <- file(filename, "rb")
    colnames <- unserialize(f)
    close(f)
    colnames
}

.gtrack.array.set_colnames <- function(trackstr, names, check_num_cols) {
    .gcheckroot()

    if (is.na(match(trackstr, get("GTRACKS", envir = .misha)))) {
        stop(.with_unlisted_hint(sprintf("Track %s does not exist", trackstr), trackstr), call. = FALSE)
    }

    if (typeof(names) != "character") {
        stop("names parameter must be a character vector", call. = FALSE)
    }

    if (.gcall_noninteractive(gtrack.info, trackstr)$type != "array") {
        stop("gtrack.array.set_colnames can only be applied to array tracks", call. = FALSE)
    }

    if ("" %in% names) {
        stop("Column names cannot be empty", call. = FALSE)
    }

    duplicated <- names[duplicated(names)]
    if (length(duplicated)) {
        stop(sprintf("Column %s appears more than once", duplicated[1]), call. = FALSE)
    }

    if (check_num_cols) {
        oldnames <- .gtrack.array.get_colnames(trackstr)
        if (length(oldnames) != length(names)) {
            stop(sprintf(
                "The number of columns in the track (%d) does not match the number of column names (%d)",
                length(oldnames), length(names)
            ), call. = FALSE)
        }
    }

    colnames <- as.integer(seq_along(names))
    names(colnames) <- names

    trackdir <- .track_dir(trackstr)
    filename <- paste(trackdir, ".colnames", sep = "/")
    .gwith_umask({
        .gserialize_file(colnames, filename)
    })
}


#' Returns values from 'Array' track
#'
#' Returns values from 'Array' track.
#'
#' This function returns the column values of an 'Array' track in the genomic
#' scope specified by 'intervals'. 'slice' parameter determines which columns
#' should appear in the result. The columns can be indicated by their names or
#' their indices. If 'slice' is 'NULL' the values of all track columns are
#' returned.
#'
#' The order inside the result might not be the same as the order of intervals.
#' An additional column 'intervalID' is added to the return value. Use this
#' column to refer to the index of the original interval from the supplied
#' 'intervals'.
#'
#' If 'file' parameter is not 'NULL' the result is saved to a tab-delimited
#' text file (without 'intervalID' column) rather than returned to the user.
#' This can be especially useful when the result is too big to fit into the
#' physical memory.  The resulted file can be used as an input for
#' 'gtrack.array.import' function.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. Similarly to 'file' parameter 'intervals.set.out' can be useful to
#' overcome the limits of the physical memory.
#'
#' @param track track name
#' @param slice a vector of column names or column indices or 'NULL'
#' @param intervals genomic scope for which the function is applied
#' @param file file name where the function result is to be saved. If 'NULL'
#' result is returned to the user.
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @return If 'file' and 'intervals.set.out' are 'NULL' a set of intervals with
#' additional columns for 'Array' track column values and 'intervalID'.
#' @seealso \code{\link{gextract}}, \code{\link{gtrack.array.get_colnames}},
#' \code{\link{gtrack.array.import}}
#' @keywords ~extract ~array
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.array.extract(
#'     "array_track", c("col3", "col5"),
#'     gintervals(1, 0, 2000)
#' )
#'
#' @export gtrack.array.extract
gtrack.array.extract <- function(track = NULL, slice = NULL, intervals = NULL, file = NULL, intervals.set.out = NULL) {
    if (is.null(substitute(track)) || is.null(intervals)) {
        stop("Usage: gtrack.array.extract(track, slice, intervals, file = NULL, intervals.set.out = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    slice <- .gslice(trackstr, slice)

    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())
    if (!is.null(intervals.set.out)) {
        fullpath <- .gintervals.check_new_set(intervals.set.out)
    }

    # intervals can be NULL if the function is piped with gscreen and the latter returns NULL
    success <- FALSE
    res <- NULL
    tryCatch(
        {
            if (!is.null(intervals)) {
                res <- .gcall("garrayextract", trackstr, slice$slice, slice$colnames, file, intervals, intervals.set.out, .misha_env())

                if (!is.null(intervals.set.out) && .gintervals.is_bigset(intervals.set.out, FALSE) && !.gintervals.needs_bigset(intervals.set.out)) {
                    .gintervals.big2small(intervals.set.out)
                }
            }

            success <- TRUE
        },
        finally = {
            if (!success && !is.null(intervals.set.out)) {
                unlink(fullpath, recursive = TRUE)
            }
        }
    )

    # refresh the list of GINTERVS, etc.
    if (!is.null(intervals.set.out)) {
        .gdb.add_intervals.set(intervals.set.out)
        retv <- 0 # suppress return value
    } else if (!is.null(file)) {
        retv <- 0
    } # suppress return value
    else {
        res
    }
}


#' Returns column names of array track
#'
#' Returns column names of array track.
#'
#' This function returns the column names of an array track.
#'
#' @param track track name
#' @return A character vector with column names.
#' @seealso \code{\link{gtrack.array.set_colnames}},
#' \code{\link{gtrack.array.extract}}, \code{\link{gvtrack.array.slice}},
#' \code{\link{gtrack.info}}
#' @keywords ~array ~columns
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gtrack.array.get_colnames("array_track")
#'
#' @export gtrack.array.get_colnames
gtrack.array.get_colnames <- function(track = NULL) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.array.get_colnames(track)", call. = FALSE)
    }

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    names(.gtrack.array.get_colnames(trackstr))
}


#' Creates an array track from array tracks or files
#'
#' Creates an array track from array tracks or files.
#'
#' This function creates a new 'Array' track from one or more "sources". Each
#' source can be either another 'Array' track or a tab-delimited file that
#' contains one-dimensional intervals and column values that should be added to
#' the newly created track. One can learn about the exact format of the file by
#' running 'gtrack.array.extract' or 'gextract' functions with a 'file'
#' parameter and inspecting the output file.
#'
#' There might be more than one source used to create the new track. In that
#' case the new track will contain the columns from all the sources. The
#' equally named columns are merged. Intervals that appear in one source but
#' not in the other are added and the values for the missing columns are set to
#' NaN. Intervals with all NaN values are not added. Partial overlaps between
#' two intervals from different sources are forbidden.
#'
#' Chromosome names in a file are matched as in \code{\link{gtrack.import}}:
#' through the chromosome alias chain, with the lines of other chromosomes
#' skipped and their names reported. A file that names chromosomes and matches
#' none of them is an error.
#'
#' As in \code{\link{gtrack.import}}, records of a file that run past the end
#' of their chromosome are clipped to it, and records that start at or past
#' the end are dropped, with one warning giving the counts.
#'
#' 'description' is added as a track attribute.
#'
#' @param track name of the newly created track
#' @param description a character string description
#' @param ... array track or name of a tab-delimited file
#' @return None.
#' @seealso \code{\link{gextract}}, \code{\link{gtrack.array.extract}},
#' \code{\link{gtrack.array.set_colnames}}, \code{\link{gtrack.rm}},
#' \code{\link{gtrack.info}}, \code{\link{gdir.create}}
#' @keywords ~array ~import ~create ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' f1 <- tempfile()
#' gextract("sparse_track", gintervals(1, 5000, 20000), file = f1)
#' f2 <- tempfile()
#' gtrack.array.extract("array_track", c("col2", "col3", "col4"),
#'     gintervals(1, 0, 20000),
#'     file = f2
#' )
#' f3 <- tempfile()
#' gtrack.array.extract("array_track", c("col1", "col3"),
#'     gintervals(1, 0, 20000),
#'     file = f3
#' )
#'
#' gtrack.array.import("test_track1", "Test array track 1", f1, f2)
#' gtrack.array.extract("test_track1", NULL, .misha$ALLGENOME)
#'
#' gtrack.array.import(
#'     "test_track2", "Test array track 2",
#'     "test_track1", f3
#' )
#' gtrack.array.extract("test_track2", NULL, .misha$ALLGENOME)
#'
#' gtrack.rm("test_track1", TRUE)
#' gtrack.rm("test_track2", TRUE)
#' unlink(c(f1, f2, f3))
#'
#' @export gtrack.array.import
gtrack.array.import <- function(track = NULL, description = NULL, ...) {
    args <- as.list(substitute(list(...)))[-1L]
    if (is.null(substitute(track)) || is.null(description) || !length(args)) {
        stop("Usage: gtrack.array.import(track, description, [src]+)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())

    srcs <- c()
    colnames <- list()
    for (src in args) {
        src <- do.call(.gexpr2str, list(src), envir = parent.frame())
        srcs <- c(srcs, src)
        if (is.na(match(src, get("GTRACKS", envir = .misha)))) {
            colnames[[length(colnames) + 1]] <- as.character(NULL)
        } else {
            if (.gcall_noninteractive(gtrack.info, src)$type != "array") {
                stop(sprintf("Track %s: only array tracks can be used as a source", src), call. = FALSE)
            }
            colnames[[length(colnames) + 1]] <- names(.gtrack.array.get_colnames(src))
        }
    }

    .gconfirmtrackcreate(trackstr)

    captured <- new.env(parent = emptyenv())
    .gtrack.create_atomic(trackstr, function() {
        captured$colnames <- .gcall("garrays_import", trackstr, srcs, colnames, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.array.set_colnames(trackstr, captured$colnames, FALSE)
            created.by <- sprintf("gtrack.array.import(\"%s\", description, src = c(\"%s\"))", trackstr, paste(srcs, collapse = "\", \""))
            .gtrack.attr.set(trackstr, "created.by", created.by, TRUE)
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
            if (.gdb.is_indexed()) {
                gtrack.convert_to_indexed(trackstr)
            }
            success <- TRUE
        },
        finally = {
            if (!success) {
                if (!.gdb.trash(final_dir) && dir.exists(final_dir)) {
                    warning(sprintf(
                        "Track %s post-create cleanup left residue at %s; manual cleanup required",
                        trackstr, final_dir
                    ), call. = FALSE)
                }
                try(.gdb.rm_track(trackstr), silent = TRUE)
            }
        }
    )
    invisible(0)
}


#' Creates an array track from intervals and a matrix of values
#'
#' Creates an 'Array' track from intervals and a matrix of values with a row
#' per interval and a column per array column.
#'
#' This is the in-memory counterpart of \code{\link{gtrack.array.import}}:
#' instead of files of tab-separated values, 'values' holds the values of the
#' intervals. The intervals need not be sorted, but must not overlap. 'NaN' and
#' 'NA' values are missing values: they are not stored, and an interval whose
#' every value is missing is not stored at all, as in
#' \code{\link{gtrack.array.import}}. Values are stored as 32-bit floats.
#'
#' 'description' is added as a track attribute. On an indexed database the track
#' is written in the indexed format.
#'
#' @param track track name
#' @param description a character string description
#' @param intervals a set of one-dimensional intervals
#' @param values a numeric matrix (or data frame) with a row per interval and a
#' column per array column (at least one); a numeric vector for a track of one
#' column
#' @param colnames the names of the array columns, one per column of 'values'.
#' Defaults to the column names of 'values'.
#' @return None.
#' @seealso \code{\link{gtrack.array.import}}, \code{\link{gtrack.array.extract}},
#' \code{\link{gtrack.array.get_colnames}}, \code{\link{gtrack.create_sparse}}
#' @keywords ~array ~create ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gintervals(1, c(0, 200, 1000), c(100, 300, 1100))
#' vals <- cbind(a = c(1, 2, NaN), b = c(4, NaN, 6))
#' gtrack.array.create("test_array", "Test array track", intervs, vals)
#' gtrack.array.extract("test_array", NULL, gintervals(1, 0, 2000))
#' gtrack.rm("test_array", force = TRUE)
#'
#' @export gtrack.array.create
gtrack.array.create <- function(track = NULL, description = NULL, intervals = NULL, values = NULL, colnames = base::colnames(values)) {
    if (is.null(substitute(track)) || is.null(description) || is.null(intervals) || is.null(values)) {
        stop("Usage: gtrack.array.create(track, description, intervals, values, colnames = colnames(values))", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())

    if (is.data.frame(values)) {
        values <- as.matrix(values)
    } else if (is.null(dim(values))) {
        values <- matrix(values, ncol = 1)
    }
    if (!is.numeric(values) && !is.logical(values) || length(dim(values)) != 2) {
        stop("values must be a numeric matrix with a row per interval and a column per array column", call. = FALSE)
    }
    if (!ncol(values)) {
        stop("values has no columns: an array track needs at least one column", call. = FALSE)
    }
    storage.mode(values) <- "double"

    if (!is.data.frame(intervals) || !all(c("chrom", "start", "end") %in% names(intervals))) {
        stop("intervals must be a set of one-dimensional intervals (chrom, start, end)", call. = FALSE)
    }
    if (!nrow(intervals)) {
        stop("intervals is empty", call. = FALSE)
    }
    if (nrow(values) != nrow(intervals)) {
        stop(sprintf(
            "The number of rows of values (%d) does not match the number of intervals (%d)",
            nrow(values), nrow(intervals)
        ), call. = FALSE)
    }
    if (is.null(colnames)) {
        stop("colnames must be given when values has no column names", call. = FALSE)
    }
    colnames <- as.character(colnames)
    if (length(colnames) != ncol(values)) {
        stop(sprintf(
            "The number of column names (%d) does not match the number of columns of values (%d)",
            length(colnames), ncol(values)
        ), call. = FALSE)
    }
    if (anyNA(colnames) || "" %in% colnames) {
        stop("Column names cannot be empty", call. = FALSE)
    }
    if (anyDuplicated(colnames)) {
        stop(sprintf("Column %s appears more than once", colnames[duplicated(colnames)][1]), call. = FALSE)
    }

    .gconfirmtrackcreate(trackstr)

    intervals <- data.frame(chrom = intervals$chrom, start = intervals$start, end = intervals$end)
    .gtrack.create_atomic(trackstr, function() {
        .gcall("garrays_create", trackstr, intervals, values, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.array.set_colnames(trackstr, colnames, FALSE)
            created.by <- sprintf(
                "gtrack.array.create(\"%s\", description, intervals, values, colnames = c(\"%s\"))",
                trackstr, paste(colnames, collapse = "\", \"")
            )
            .gtrack.attr.set(trackstr, "created.by", created.by, TRUE)
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
            if (.gdb.is_indexed()) {
                gtrack.convert_to_indexed(trackstr)
            }
            success <- TRUE
        },
        finally = {
            if (!success) {
                if (!.gdb.trash(final_dir) && dir.exists(final_dir)) {
                    warning(sprintf(
                        "Track %s post-create cleanup left residue at %s; manual cleanup required",
                        trackstr, final_dir
                    ), call. = FALSE)
                }
                try(.gdb.rm_track(trackstr), silent = TRUE)
            }
        }
    )
    invisible(0)
}


#' Sets column names of array track
#'
#' Sets column names of array track.
#'
#' This sets the column names of an array track.
#'
#' @param track track name
#' @param names vector of column names
#' @return None.
#' @seealso \code{\link{gtrack.array.get_colnames}},
#' \code{\link{gtrack.array.extract}}, \code{\link{gvtrack.array.slice}},
#' \code{\link{gtrack.info}}
#' @keywords ~array ~columns
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' old.names <- gtrack.array.get_colnames("array_track")
#' new.names <- paste("modified", old.names, sep = "_")
#' gtrack.array.set_colnames("array_track", new.names)
#' gtrack.array.get_colnames("array_track")
#' gtrack.array.set_colnames("array_track", old.names)
#' gtrack.array.get_colnames("array_track")
#'
#' @export gtrack.array.set_colnames
gtrack.array.set_colnames <- function(track = NULL, names = NULL) {
    if (is.null(substitute(track)) || is.null(names)) {
        stop("Usage: gtrack.array.set_colnames(track, names)", call. = FALSE)
    }

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gtrack.array.set_colnames(trackstr, names, TRUE)
}
