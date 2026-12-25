# Track modification functions (lookup, modify, smooth)

#' Creates a new track from a lookup table based on track expression
#'
#' Evaluates track expression and translates the values into bin indices that
#' are used in turn to retrieve values from a lookup table and create a track.
#'
#' This function evaluates the track expression for all iterator intervals and
#' translates this value into an index based on the breaks. This index is then
#' used to address the lookup table and create with its values a new track.
#' More than one 'expr'-'breaks' pair can be used. In that case 'lookup_table'
#' is addressed in a multidimensional manner, i.e. 'lookup_table[i1, i2, ...]'.
#'
#' The range of bins is determined by 'breaks' argument. For example: 'breaks =
#' c(x1, x2, x3, x4)' represents three different intervals (bins): (x1, x2],
#' (x2, x3], (x3, x4].
#'
#' If 'include.lowest' is 'TRUE' the the lowest value is included in the first
#' interval, i.e. in [x1, x2].
#'
#' 'force.binning' parameter controls what should be done when the value of
#' 'expr' exceeds the range determined by 'breaks'. If 'force.binning' is
#' 'TRUE' then values smaller than the minimal break will be translated to
#' index 1, and the values exceeding the maximal break will be translated to
#' index 'M-1' where 'M' is the number of breaks. If 'force.binning' is 'FALSE'
#' the out-of-range values will produce 'NaN' values.
#'
#' Regardless of 'force.binning' value if the value of 'expr' is 'NaN' then the
#' value in the track would be 'NaN' too.
#'
#' 'description' is added as a track attribute.
#'
#' @param track track name
#' @param description a character string description
#' @param lookup_table a multi-dimensional array containing the values that are
#' returned by the function
#' @param ... pairs of track expressions and breaks
#' @param include.lowest if 'TRUE', the lowest value of the range determined by
#' breaks is included
#' @param force.binning if 'TRUE', the values smaller than the minimal break
#' will be translated to index 1, and the values that exceed the maximal break
#' will be translated to index N-1 where N is the number of breaks. If 'FALSE'
#' the out-of-range values will produce NaN values.
#' @param iterator track expression iterator. If 'NULL' iterator is determined
#' implicitly based on track expressions.
#' @param band track expression band. If 'NULL' no band is used.
#' @return None.
#' @seealso \code{\link{glookup}}, \code{\link{gtrack.2d.create}},
#' \code{\link{gtrack.create_sparse}}, \code{\link{gtrack.smooth}},
#' \code{\link{gtrack.modify}}, \code{\link{gtrack.rm}},
#' \code{\link{gtrack.info}}, \code{\link{gdir.create}}
#' @keywords ~lookup ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' ## one-dimensional example
#' breaks1 <- seq(0.1, 0.2, length.out = 6)
#' gtrack.lookup(
#'     "lookup_track", "Test track", 1:5, "dense_track",
#'     breaks1
#' )
#' gtrack.rm("lookup_track", force = TRUE)
#'
#' ## two-dimensional example
#' t <- array(1:15, dim = c(5, 3))
#' breaks2 <- seq(0.31, 0.37, length.out = 4)
#' gtrack.lookup(
#'     "lookup_track", "Test track", t, "dense_track",
#'     breaks1, "2 * dense_track", breaks2
#' )
#' gtrack.rm("lookup_track", force = TRUE)
#'
#' @export gtrack.lookup
gtrack.lookup <- function(track = NULL, description = NULL, lookup_table = NULL, ..., include.lowest = FALSE, force.binning = TRUE, iterator = NULL, band = NULL) {
    args <- as.list(substitute(list(...)))[-1L]
    if (is.null(substitute(track)) || is.null(description) || is.null(lookup_table) || length(args) < 2 || length(args) %% 2 != 0) {
        stop("Usage: gtrack.lookup(track, description, lookup_table, [expr, breaks]+, include.lowest = FALSE, force.binning = TRUE, iterator = NULL, band = NULL)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())

    exprs <- c()
    breaks <- list()

    for (i in (0:(length(args) / 2 - 1))) {
        exprs <- append(exprs, do.call(.gexpr2str, list(args[[i * 2 + 1]]), envir = parent.frame()))
        breaks[[length(breaks) + 1]] <- eval.parent(args[[i * 2 + 2]])
    }

    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())

    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        stage_dir <- get(".create_dir_override", envir = .misha)
        .gcall("gtrack_bintransform", trackstr, exprs, breaks, include.lowest, force.binning, lookup_table, .iterator, band, .misha_env())
        # a 2D iterator that gave no rectangle writes no file (as in gtrack.create)
        if (!length(list.files(stage_dir))) {
            stop(sprintf("Track %s was not created: the iterator gave no rectangles", trackstr), call. = FALSE)
        }
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            created.by <- sprintf("gtrack.lookup(%s, description, lookup_table", trackstr)
            for (i in seq_along(exprs)) {
                created.by <- sprintf("%s, %s, breaks%d", created.by, exprs[i], i)
            }
            created.by <- sprintf("%s, include.lowest = %s, force.binning = %s)", created.by, include.lowest, force.binning)
            .gtrack.attr.set(trackstr, "created.by", created.by, TRUE)
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
            # These functions only create 1D tracks, so only convert 1D types
            if (.gdb.is_indexed()) {
                track_info <- gtrack.info(trackstr)
                if (track_info$type %in% c("dense", "sparse", "array")) {
                    .gtrack.convert_to_indexed(trackstr)
                }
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

#' Modifies track contents
#'
#' Modifies 'Dense' track contents.
#'
#' This function modifies the contents of a 'Dense' track by the values of
#' 'expr'. 'intervals' argument controls which portion of the track is
#' modified. The iterator policy is set internally to the bin size of the
#' track.
#'
#' The new values are written to a staging copy of the track's data files and
#' swapped in only once the whole modification has succeeded, so an interrupt
#' or an error leaves the track exactly as it was. The staging copy needs as
#' much free space as the part of the track being rewritten, which on a
#' database in indexed format is the track's whole data file.
#'
#' A call waits for another process that modifies the same track, and then
#' works on the track as that one left it.
#'
#' @param track track name
#' @param expr track expression
#' @param intervals genomic scope for which track is modified
#' @return None.
#' @seealso \code{\link{gtrack.create}}, \code{\link{gtrack.rm}}
#' @keywords ~modify ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gintervals(1, 300, 800)
#' gextract("dense_track", intervs)
#' gtrack.modify("dense_track", "dense_track * 2", intervs)
#' gextract("dense_track", intervs)
#' gtrack.modify("dense_track", "dense_track / 2", intervs)
#'
#' @export gtrack.modify
gtrack.modify <- function(track = NULL, expr = NULL, intervals = NULL) {
    if (is.null(substitute(track)) || is.null(substitute(expr))) {
        stop("Usage: gtrack.modify(track, expr, intervals = .misha$ALLGENOME)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))

    if (is.null(intervals)) {
        intervals <- get("ALLGENOME", envir = .misha)
    }

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    exprstr <- do.call(.gexpr2str, list(substitute(expr)), envir = parent.frame())

    # Staged, like every other writer: the C++ copies the data files the
    # modification touches into stage_dir, writes the new values there, and
    # renames them back over the originals only once the whole modification has
    # succeeded. Until then the track on disk is the old one, so an interrupt,
    # a bad expression or a full disk leaves it intact instead of durably
    # half-old/half-new under its real name.
    final_dir <- .track_dir(trackstr)
    # in a subdirectory (gdir.cd()), not an indexed track of no loaded database (reached through a link
    # or in a database kept below GWD), whose chromosome order the session may not know
    if (!is.null(.gdb.gwd_db()) && file.exists(file.path(final_dir, "track.idx")) && is.na(.gdb.path_db(final_dir))) {
        stop(sprintf("Track %s is in no loaded database; modify it in a session of the database it is in.", trackstr), call. = FALSE)
    }
    # one call at a time: each changes a copy of the track's data files and puts it in their place
    envir <- .misha_env() # (of the caller, whose variables the expression may use)
    .gdb.with_track_data_lock(final_dir, .gtrack.modify(trackstr, exprstr, intervals, final_dir, envir))

    retv <- 0 # suppress return value
}

# gtrack.modify(), its arguments checked, under the lock of the track's data
.gtrack.modify <- function(trackstr, exprstr, intervals, final_dir, envir) {
    parent <- dirname(final_dir)
    if (!dir.exists(parent)) {
        stop(sprintf("Parent directory %s does not exist", parent), call. = FALSE)
    }
    try(.gdb.trash_sweep_old(parent), silent = TRUE)
    stage_dir <- file.path(parent, .gdb.staging_name(basename(final_dir)))
    if (!.gwith_umask(dir.create(stage_dir, showWarnings = FALSE))) {
        stop(sprintf("Failed to create staging directory %s", stage_dir), call. = FALSE)
    }

    tryCatch(
        .gcall("gtrack_modify", trackstr, exprstr, intervals, iterator = trackstr, stage_dir, envir),
        finally = {
            unlink(stage_dir, recursive = TRUE, force = TRUE)
            # The staged copy was opened through the track-index cache under its
            # own path; drop the entry so nothing later resolves that dead dir.
            try(.gdb.invalidate_dir_cache(stage_dir), silent = TRUE)
            try(.gdb.invalidate_dir_cache(final_dir), silent = TRUE)
        }
    )

    str <- sprintf("gtrack.modify(%s, %s, intervs)", trackstr, exprstr)
    .gdb.with_attributes_lock(file.path(final_dir, ".attributes"), {
        created.by.str <- gtrack.attr.export(trackstr, "created.by")[1, 1]
        # [1,1] is a scalar (NA / "" when the attribute is absent), never NULL, so check
        # those too - otherwise the new provenance gets an "NA\n" prefix.
        if (is.null(created.by.str) || is.na(created.by.str) || !nzchar(created.by.str)) {
            created.by.str <- str
        } else {
            created.by.str <- paste(created.by.str, str, sep = "\n")
        }

        .gtrack.attr.set(trackstr, "created.by", created.by.str, TRUE)
    })
}

#' Creates a new track from smoothed values of track expression
#'
#' Creates a new track from smoothed values of track expression.
#'
#' This function creates a new 'Dense' track named 'track'. The values of the
#' track are results of smoothing the values of 'expr'.
#'
#' Each track value at coordinate 'C' is determined by smoothing non 'NaN'
#' values of 'expr' over the window around 'C'. The window size is controlled
#' by 'winsize' and is given in coordinate units (not in number of bins),
#' defining the total regions to be considered when smoothing (on both sides of
#' the central point).
#'
#' The window is a whole number of iterator bins: the central bin and 'k' bins
#' on each side, 2 * k + 1 bins in all, where k = winsize / (2 * binsize)
#' rounded to the nearest integer, a half rounded up ('binsize' being the bin
#' size of the iterator). The window can therefore be wider than 'winsize':
#' 'winsize = 100' with a 20 bp iterator gives k = 3 (2.5 rounded up), 7 bins
#' or 140 bp; 'winsize = 288' with a 32 bp iterator gives k = 5 (4.5 rounded
#' up), 11 bins or 352 bp, and 'winsize = 256' gives 9 bins. A 'winsize' below
#' the bin size (k = 0) is an error.
#'
#' Two different algorithms can be used for smoothing:
#'
#' "MEAN" - an arithmetic average.
#'
#' "LINEAR_RAMP" - a weighted arithmetic average, where the weights linearly
#' decrease as the distance from the center of the window increases.
#'
#' 'weight_thr' determines the function behavior when some of the values in the
#' window are missing or 'NaN' (missing values may occur at the edges of each
#' chromosome when the window covers an area beyond chromosome boundaries).
#' 'weight_thr' sets the weight sum threshold below which smoothing algorithm
#' returns 'NaN' rather than a smoothing value based on non 'NaN' values in the
#' window.
#'
#' 'smooth_nans' controls what would be the smoothed value if the central value
#' in the window is 'NaN'. If 'smooth_nans' is 'FALSE' then the smoothed value
#' is set to 'NaN' regardless of 'weight_thr' parameter. Otherwise it is
#' calculated normally.
#'
#' 'description' is added as a track attribute.
#'
#' Iterator policy must be of "fixed bin" type.
#'
#' @param track track name
#' @param description a character string description
#' @param expr track expression
#' @param winsize size of smoothing window
#' @param weight_thr smoothing weight threshold
#' @param smooth_nans if 'FALSE' track value is always set to 'NaN' if central
#' window value is 'NaN', otherwise it is calculated from the rest of non 'NaN'
#' values
#' @param alg smoothing algorithm - "MEAN" or "LINEAR_RAMP"
#' @param iterator track expression iterator of 'Fixed bin' type
#' @return None.
#' @seealso \code{\link{gtrack.create}}, \code{\link{gtrack.2d.create}},
#' \code{\link{gtrack.create_sparse}}, \code{\link{gtrack.modify}},
#' \code{\link{gtrack.rm}}, \code{\link{gtrack.info}},
#' \code{\link{gdir.create}}
#' @keywords ~smooth ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.smooth("smoothed_track", "Test track", "dense_track", 500)
#' gextract("dense_track", "smoothed_track", gintervals(1, 0, 1000))
#' gtrack.rm("smoothed_track", force = TRUE)
#'
#' @export gtrack.smooth
gtrack.smooth <- function(track = NULL, description = NULL, expr = NULL, winsize = NULL, weight_thr = 0, smooth_nans = FALSE, alg = "LINEAR_RAMP", iterator = NULL) {
    if (is.null(substitute(track)) || is.null(description) || is.null(substitute(expr)) || is.null(winsize)) {
        stop("Usage: gtrack.smooth(track, description, expr, winsize, weight_thr = 0, smooth_nans = FALSE, alg = \"LINEAR_RAMP\" (\"LINEAR_RAMP\" | \"MEAN\"), iterator = NULL)",
            call. = FALSE
        )
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    exprstr <- do.call(.gexpr2str, list(substitute(expr)), envir = parent.frame())
    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())

    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        .gcall("gsmooth", trackstr, exprstr, winsize, weight_thr, smooth_nans, alg, .iterator, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(
                trackstr, "created.by",
                sprintf("gtrack.smooth(%s, description, %s, %s, %s, %s, %s)", trackstr, exprstr, as.character(winsize), as.character(weight_thr), as.character(smooth_nans), alg), TRUE
            )
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
            # These functions only create 1D tracks, so only convert 1D types
            if (.gdb.is_indexed()) {
                track_info <- gtrack.info(trackstr)
                if (track_info$type %in% c("dense", "sparse", "array")) {
                    .gtrack.convert_to_indexed(trackstr)
                }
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
