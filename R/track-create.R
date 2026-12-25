# Track creation functions (create, create_pwm_energy, create_sparse)

#' Creates a track from a track expression
#'
#' Creates a track from a track expression.
#'
#' This function creates a new track named track. The values of the track are
#' determined by evaluation of 'expr' - a numeric track expression. The type of
#' the new track is determined by the type of the iterator. 'Fixed bin',
#' 'Sparse' or 'Rectangles' track can be created accordingly. 'description' is
#' added as a track attribute.
#'
#' When multiple databases are connected via \code{\link{gsetroot}}, the track
#' is created in the current working directory (.misha$GWD), which defaults to the
#' last connected database. Use \code{\link{gdir.cd}} with an absolute path to
#' change where new tracks are created.
#'
#' @param track track name
#' @param description a character string description
#' @param expr track expression
#' @param iterator track expression iterator. If 'NULL' iterator is determined
#' implicitly based on track expression.
#' @param band track expression band. If 'NULL' no band is used.
#' @return None.
#' @seealso \code{\link{gtrack.2d.create}}, \code{\link{gtrack.create_sparse}},
#' \code{\link{gtrack.smooth}}, \code{\link{gtrack.modify}},
#' \code{\link{gtrack.rm}}, \code{\link{gtrack.info}},
#' \code{\link{gdir.create}}
#' @keywords ~create ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' ## Creates a new track that is a sum of values from 'dense' and
#' ## 2 * non-nan values of 'sparse' track. The new track type is
#' ## Dense with a bin size that equals to '70'.
#' gtrack.create("mixed_track", "Test track",
#'     "dense_track +
#'               replace(sparse_track, is.nan(sparse_track), 0) * 2",
#'     iterator = 70
#' )
#' gtrack.info("mixed_track")
#' gtrack.rm("mixed_track", force = TRUE)
#'
#' @export gtrack.create
gtrack.create <- function(track = NULL, description = NULL, expr = NULL, iterator = NULL, band = NULL) {
    if (is.null(substitute(track)) || is.null(description) || is.null(substitute(expr))) {
        stop("Usage: gtrack.create(track, description, expr, iterator = NULL, band = NULL)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    exprstr <- do.call(.gexpr2str, list(substitute(expr)), envir = parent.frame())
    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        stage_dir <- get(".create_dir_override", envir = .misha)
        if (.ggetOption("gmultitasking")) {
            .gcall("gtrackcreate_multitask", trackstr, exprstr, .iterator, band, .misha_env())
        } else {
            .gcall("gtrackcreate", trackstr, exprstr, .iterator, band, .misha_env())
        }
        # a 2D iterator that gave no rectangle writes no file (a 1D track always has its files)
        if (!length(list.files(stage_dir))) {
            stop(sprintf("Track %s was not created: the iterator gave no rectangles", trackstr), call. = FALSE)
        }
    })

    # Past this point the final dir exists. Register, attribute it,
    # and possibly convert to indexed. If any post-rename step fails,
    # the track is in a partial state - clean up.
    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(
                trackstr, "created.by",
                sprintf("gtrack.create(%s, description, %s, iterator=%s)", trackstr, exprstr, deparse(substitute(iterator), width.cutoff = 500, nlines = 1)), TRUE
            )
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
            if (.gdb.is_indexed()) {
                track_info <- gtrack.info(trackstr)
                if (track_info$type %in% c("dense", "sparse", "array")) {
                    .gtrack.convert_to_indexed(trackstr)
                } else if (track_info$type %in% c("rectangles", "points")) {
                    .gtrack.2d.convert_to_indexed(trackstr, remove.old = TRUE)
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


#' Creates a new track from PSSM energy function
#'
#' Creates a new track from PSSM energy function.
#'
#' This function creates a new track with values of a PSSM energy function.
#' PSSM parameters (nucleotide probability per position and pluralization) are
#' determined by 'pssmset' key and data files ('pssmset.key' and
#' 'pssmset.data'). These two files must be located in 'GROOT/pssms' directory.
#' A line of the data file holds the PSSM id, the position (from 0) and the
#' numbers of A, C, G and T, which are not negative. The lines may be in any
#' order; a position without a line has equal probabilities.
#' The type of the created track is determined by the type of the iterator.
#' 'description' is added as a track attribute.
#'
#' Each value is the log-sum-exp of the PSSM log-likelihoods of the windows
#' starting in the iterator interval. A window holding \code{N} or any other
#' character that is not A, C, G or T is not scored, as in the \code{pwm}
#' virtual track. An interval none of whose windows can be scored gets \code{NaN}:
#' the \code{pwm} virtual track returns \code{-Inf} for it, and a track stores an
#' infinite value as \code{NaN}.
#'
#' @param track track name
#' @param description a character string description
#' @param pssmset name of PSSM set: 'pssmset.key' and 'pssmset.data' must be
#' presented in 'GROOT/pssms' directory
#' @param pssmid PSSM id
#' @param prior prior added to the probabilities of each position. The rows of
#' the PSSM are first divided by their sums, as in the \code{pwm} virtual track
#' @param iterator track expression iterator for the newly created track
#' @return None.
#' @seealso \code{\link{gtrack.create}}, \code{\link{gtrack.2d.create}},
#' \code{\link{gtrack.create_sparse}}, \code{\link{gtrack.smooth}},
#' \code{\link{gtrack.modify}}, \code{\link{gtrack.rm}},
#' \code{\link{gtrack.info}}, \code{\link{gdir.create}}
#' @keywords ~energy ~pssm ~pwm ~track
#' @examples
#' \donttest{
#' gdb.init_examples()
#' gtrack.create_pwm_energy("pwm_energy_track", "Test track", "pssm",
#'     3, 0.01,
#'     iterator = 100
#' )
#' gextract("pwm_energy_track", gintervals(1, 0, 1000))
#' }
#'
#' @export gtrack.create_pwm_energy
gtrack.create_pwm_energy <- function(track = NULL, description = NULL, pssmset = NULL, pssmid = NULL, prior = NULL, iterator = NULL) {
    if (is.null(substitute(track)) || is.null(description) || is.null(pssmset) || is.null(pssmid) || is.null(prior) || is.null(iterator)) {
        stop("Usage: gtrack.create_pwm_energy(track, description, pssmset, pssmid, prior, iterator)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())

    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        if (.ggetOption("gmultitasking")) {
            .gcall("gcreate_pwm_energy_multitask", trackstr, pssmset, pssmid, prior, .iterator, .misha_env())
        } else {
            .gcall("gcreate_pwm_energy", trackstr, pssmset, pssmid, prior, .iterator, .misha_env())
        }
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(
                trackstr, "created.by",
                sprintf(
                    "gtrack.create_pwm_energy(%s, description, \"%s\", %g, %g, iterator=%s)",
                    trackstr, pssmset, as.numeric(pssmid), as.numeric(prior), deparse(substitute(iterator), width.cutoff = 500, nlines = 1)
                ), TRUE
            )
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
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


#' Creates a 'Sparse' track from intervals and values
#'
#' Creates a 'Sparse' track from intervals and values.
#'
#' This function creates a new 'Sparse' track with values at given intervals.
#' 'description' is added as a track attribute.
#'
#' When multiple databases are connected via \code{\link{gsetroot}}, the track
#' is created in the current working directory (.misha$GWD), which defaults to the
#' last connected database. Use \code{\link{gdir.cd}} with an absolute path to
#' change where new tracks are created.
#'
#' \code{values} is matched to \code{intervals} row by row, in the order the
#' intervals are passed; \code{intervals} need not be sorted. Note however that
#' \code{\link{gintervals}} returns its result sorted in the canonical
#' chromosome order, so building \code{intervals} with \code{gintervals()} while
#' keeping \code{values} in the original order will bind values to the wrong
#' intervals. Keep the values in a \code{value} column of the intervals data
#' frame and omit \code{values} to make such a mismatch impossible.
#'
#' @param track track name
#' @param description a character string description
#' @param intervals a set of one-dimensional intervals
#' @param values an array of numeric values - one for each interval, in the same
#' order as the rows of \code{intervals}. If \code{NULL}, the \code{value}
#' column of \code{intervals} is used.
#' @return None.
#' @seealso \code{\link{gtrack.create}}, \code{\link{gtrack.2d.create}},
#' \code{\link{gtrack.smooth}}, \code{\link{gtrack.modify}},
#' \code{\link{gtrack.rm}}, \code{\link{gtrack.info}},
#' \code{\link{gdir.create}}
#' @keywords ~create ~sparse ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gintervals.load("annotations")
#' gtrack.create_sparse(
#'     "test_sparse", "Test track", intervs,
#'     1:dim(intervs)[1]
#' )
#' gextract("test_sparse", .misha$ALLGENOME)
#' gtrack.rm("test_sparse", force = TRUE)
#'
#' @export gtrack.create_sparse
gtrack.create_sparse <- function(track = NULL, description = NULL, intervals = NULL, values = NULL) {
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))
    if (is.null(substitute(track)) || is.null(description) || is.null(intervals)) {
        stop("Usage: gtrack.create_sparse(track, description, intervals, values)", call. = FALSE)
    }
    .gcheckroot()

    if (is.null(values)) {
        if (!is.data.frame(intervals) || !("value" %in% colnames(intervals))) {
            stop("values is missing and intervals has no \"value\" column", call. = FALSE)
        }
        values <- intervals$value
    }

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        .gcall("gtrack_create_sparse", trackstr, intervals, values, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(trackstr, "created.by", sprintf("gtrack.create_sparse(%s, description, intervals, values)", trackstr), TRUE)
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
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
# Dense track creation function

#' Creates a 'Dense' track from intervals and values
#'
#' Creates a 'Dense' track from intervals and values.
#'
#' This function creates a new 'Dense' track with values at given intervals.
#' 'description' is added as a track attribute.
#'
#' @param track track name
#' @param description a character string description
#' @param intervals a set of one-dimensional intervals
#' @param values an array of numeric values - one for each interval
#' @param binsize bin size of the newly created 'Dense' track
#' @param defval default track value for genomic regions not covered by the intervals
#' @param func per-bin aggregation function over intervals overlapping each bin.
#'   One of:
#'   \describe{
#'     \item{\code{"weighted.mean"}}{(default) \code{sum(v_i * ov_i) / sum(ov_i)} - byte-identical to the historical behavior.}
#'     \item{\code{"weighted.sum"}}{\code{sum(v_i * ov_i)} - coverage-weighted integral over the bin.}
#'     \item{\code{"max"}}{\code{max(v_i)} over intervals touching the bin (unweighted).}
#'     \item{\code{"min"}}{\code{min(v_i)} over intervals touching the bin (unweighted).}
#'     \item{\code{"median"}}{overlap-weighted (lower) median by coverage mass.}
#'     \item{\code{"count"}}{number of intervals touching the bin. Empty bin = 0.}
#'     \item{\code{"coverage"}}{\code{sum(v_i * ov_i) / binsize} - average per-base
#'       signal in the bin. With \code{values = rep(1, n)} this is a ChIP-seq-style
#'       pileup track (mean overlapping intervals per base).}
#'   }
#'   For \code{weighted.mean}, \code{weighted.sum}, \code{max}, \code{min}, \code{median},
#'   and \code{coverage}, uncovered bases in a bin act as a synthetic contribution with
#'   value \code{defval} (overlap = uncovered_bases), included iff \code{defval} is not
#'   \code{NaN}. \code{count} ignores \code{defval}.
#' @return None.
#' @seealso \code{\link{gtrack.create_sparse}}, \code{\link{gtrack.import}},
#' \code{\link{gtrack.modify}}, \code{\link{gtrack.rm}},
#' \code{\link{gtrack.info}}
#' @keywords ~create ~dense ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gintervals.load("annotations")
#' gtrack.create_dense(
#'     "test_dense", "Test dense track", intervs,
#'     1:dim(intervs)[1], 50, 0
#' )
#' gextract("test_dense", .misha$ALLGENOME)
#' gtrack.rm("test_dense", force = TRUE)
#'
#' @export gtrack.create_dense
gtrack.create_dense <- function(track = NULL, description = NULL, intervals = NULL, values = NULL,
                                binsize = NULL, defval = NaN, func = "weighted.mean") {
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))
    if (is.null(substitute(track)) || is.null(description) || is.null(intervals) || is.null(values) || is.null(binsize)) {
        stop("Usage: gtrack.create_dense(track, description, intervals, values, binsize, defval = NaN, func = \"weighted.mean\")", call. = FALSE)
    }

    valid_funcs <- c("weighted.mean", "weighted.sum", "max", "min", "median", "count", "coverage")
    if (!is.character(func) || length(func) != 1L || !(func %in% valid_funcs)) {
        stop(sprintf(
            "Invalid 'func': must be one of %s",
            paste0("\"", valid_funcs, "\"", collapse = ", ")
        ), call. = FALSE)
    }
    func_canonical <- if (func == "median") "weighted.median" else func

    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())

    # Create a data frame from intervals and values
    if (length(values) != nrow(intervals)) {
        stop("Length of values must match the number of intervals", call. = FALSE)
    }

    intervalData <- data.frame(
        chrom = as.character(intervals$chrom),
        start = as.numeric(intervals$start),
        end = as.numeric(intervals$end),
        value = as.numeric(values)
    )

    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        # Call the C++ function with the data frame
        .gcall("gtrack_create_dense", trackstr, intervalData, binsize, defval, func_canonical, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            # Add the track to the database
            .gdb.add_track(trackstr)

            # Set track attributes
            created_by <- if (func == "weighted.mean") {
                sprintf(
                    "gtrack.create_dense(%s, description, intervals, values, %d, %g)",
                    trackstr, binsize, defval
                )
            } else {
                sprintf(
                    "gtrack.create_dense(%s, description, intervals, values, %d, %g, func = \"%s\")",
                    trackstr, binsize, defval, func
                )
            }
            .gtrack.attr.set(
                trackstr, "created.by", created_by, TRUE
            )
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # Set the track type to "dense"
            .gtrack.attr.set(trackstr, "type", "dense", TRUE)

            # Set the binsize attribute which is required for the tests
            .gtrack.attr.set(trackstr, "binsize", binsize, TRUE)

            # If database is indexed, automatically convert the track to indexed format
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
