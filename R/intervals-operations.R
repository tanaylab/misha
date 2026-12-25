# Interval operations (intersect, union, diff, canonic, etc.)

#' Intersects two-dimensional intervals with a band
#'
#' Intersects two-dimensional intervals with a band.
#'
#' This function intersects each two-dimensional interval from 'intervals' with
#' 'band'. If the intersection is not empty, the interval is shrunk to the
#' minimal rectangle that contains the intersection and added to the return
#' value. A band \code{c(d1, d2)} holds the points with
#' \code{d1 <= x - y < d2}, so the rectangle stops one base before the 'd2'
#' diagonal.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. Use this parameter if the result size exceeds the limits of the
#' physical memory.
#'
#' @param intervals two-dimensional intervals
#' @param band track expression band. If 'NULL' no band is used.
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @return If 'intervals.set.out' is 'NULL' a data frame representing the
#' intervals.
#' @seealso \code{\link{gintervals.2d}}, \code{\link{gintervals.intersect}}
#' @keywords ~band ~intersect
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.2d.band_intersect(gintervals.2d(1), c(10000, 20000))
#'
#' @export gintervals.2d.band_intersect
gintervals.2d.band_intersect <- function(intervals = NULL, band = NULL, intervals.set.out = NULL) {
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))
    if (is.null(intervals)) {
        stop("Usage: gintervals.2d.band_intersect(intervals, band = NULL, intervals.set.out = NULL)", call. = FALSE)
    }

    intervals <- .gscope_expand_2d(intervals)

    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    if (!is.null(intervals.set.out)) {
        fullpath <- .gintervals.check_new_set(intervals.set.out)
    }

    # intervals can be NULL if gextract is piped with gscreen and the latter returns NULL
    success <- FALSE
    res <- NULL
    tryCatch(
        {
            if (!is.null(intervals)) {
                res <- .gcall("ginterv_intersectband", intervals, band, intervals.set.out, .misha_env())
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
    } else {
        res
    }
}


.gintervals.2d.load_df <- function(intervals, argname) {
    if (is.character(intervals)) {
        intervals <- .gintervals.load(intervals)
    }
    if (is.null(intervals) || !is.data.frame(intervals) || !.gintervals.is2d(intervals)) {
        stop(sprintf("'%s' must be a set of 2D intervals", argname), call. = FALSE)
    }
    # as the C++ interval readers say of an NA, infinite or out-of-range coordinate
    ok <- Reduce(`&`, lapply(intervals[c("start1", "end1", "start2", "end2")], function(v) is.finite(v) & abs(v) < 9.2e18))
    if (!all(ok)) {
        stop(sprintf("Invalid format of interval at index %d", which(!ok)[1]), call. = FALSE)
    }
    # the database's names for aliases (1 for chr1, or a name of chrom_aliases.tsv), so that rows that
    # name one chromosome two ways meet, and the result is not NA where the input named an alias
    .gnormalize_chrom_names(intervals)
}


#' Intersects two sets of 2D intervals
#'
#' Intersects two sets of two-dimensional intervals.
#'
#' Returns the pairwise rectangle intersections between 'intervals1' and
#' 'intervals2'. For every pair of rectangles that share the same
#' (chrom1, chrom2) chromosome pair, the overlapping rectangle is computed by
#' clipping each axis independently:
#'
#' \itemize{
#' \item start1 = max(start1 of the two rectangles), end1 = min(end1 ...)
#' \item start2 = max(start2 of the two rectangles), end2 = min(end2 ...)
#' }
#'
#' A rectangle is emitted only when it remains non-empty on both axes
#' (start1 < end1 and start2 < end2). The result is not merged or
#' canonicalized: because the union of two rectangles is not generally a
#' rectangle, overlapping outputs are left as-is (unlike the 1D
#' \code{\link{gintervals.intersect}}).
#'
#' @param intervals1,intervals2 two-dimensional intervals (a data frame or the
#' name of an intervals set)
#' @return A data frame with the six 2D interval columns, sorted as by
#' \code{\link{gintervals.2d}}, or 'NULL' if the intersection is empty.
#' @seealso \code{\link{gintervals.2d}}, \code{\link{gintervals.2d.union}},
#' \code{\link{gintervals.intersect}}
#' @keywords ~intersect ~2d
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' a <- gintervals.2d("chr1", 0, 1000, "chr2", 0, 1000)
#' b <- gintervals.2d("chr1", 500, 1500, "chr2", 500, 1500)
#' gintervals.2d.intersect(a, b)
#'
#' @export gintervals.2d.intersect
gintervals.2d.intersect <- function(intervals1 = NULL, intervals2 = NULL) {
    if (is.null(intervals1) || is.null(intervals2)) {
        stop("Usage: gintervals.2d.intersect(intervals1, intervals2)", call. = FALSE)
    }
    .gcheckroot()

    intervals1 <- .gintervals.2d.load_df(intervals1, "intervals1")
    intervals2 <- .gintervals.2d.load_df(intervals2, "intervals2")

    if (nrow(intervals1) == 0 || nrow(intervals2) == 0) {
        return(NULL)
    }

    key1 <- paste(as.character(intervals1$chrom1), as.character(intervals1$chrom2), sep = "\r")
    key2 <- paste(as.character(intervals2$chrom1), as.character(intervals2$chrom2), sep = "\r")
    common <- intersect(unique(key1), unique(key2))

    pieces <- list()
    for (ix in seq_along(common)) {
        s1 <- intervals1[key1 == common[ix], , drop = FALSE]
        s2 <- intervals2[key2 == common[ix], , drop = FALSE]
        # All pairs, a block of s2 rows at a time, so that memory stays bounded by the block and the output
        block <- max(1L, floor(1e6 / nrow(s1)))
        for (j0 in seq(1L, nrow(s2), by = block)) {
            i <- rep(seq_len(nrow(s1)), times = min(block, nrow(s2) - j0 + 1L))
            j <- rep(j0:min(nrow(s2), j0 + block - 1L), each = nrow(s1))

            new_s1 <- pmax(s1$start1[i], s2$start1[j])
            new_e1 <- pmin(s1$end1[i], s2$end1[j])
            new_s2 <- pmax(s1$start2[i], s2$start2[j])
            new_e2 <- pmin(s1$end2[i], s2$end2[j])
            valid <- new_s1 < new_e1 & new_s2 < new_e2

            if (any(valid)) {
                pieces[[length(pieces) + 1L]] <- data.frame(
                    chrom1 = as.character(s1$chrom1[i[valid]]),
                    start1 = new_s1[valid], end1 = new_e1[valid],
                    chrom2 = as.character(s1$chrom2[i[valid]]),
                    start2 = new_s2[valid], end2 = new_e2[valid],
                    stringsAsFactors = FALSE
                )
            }
        }
    }

    if (length(pieces) == 0) {
        return(NULL)
    }

    res <- do.call(rbind, pieces)
    glevels <- levels(gintervals.all()$chrom)
    res$chrom1 <- factor(res$chrom1, levels = glevels)
    res$chrom2 <- factor(res$chrom2, levels = glevels)
    res <- res[order(res$chrom1, res$start1, res$chrom2, res$start2), , drop = FALSE]
    rownames(res) <- NULL
    res
}


#' Unites two sets of 2D intervals
#'
#' Unites two sets of two-dimensional intervals.
#'
#' Concatenates 'intervals1' and 'intervals2' and returns the combined set
#' sorted as by \code{\link{gintervals.2d}}. Overlapping rectangles are not
#' merged: because the union of two rectangles is not generally a rectangle,
#' the result is simply the combined set (unlike the 1D
#' \code{\link{gintervals.union}}).
#'
#' @param intervals1,intervals2 two-dimensional intervals (a data frame or the
#' name of an intervals set)
#' @return A data frame with the six 2D interval columns, sorted as by
#' \code{\link{gintervals.2d}}.
#' @seealso \code{\link{gintervals.2d}}, \code{\link{gintervals.2d.intersect}},
#' \code{\link{gintervals.union}}
#' @keywords ~union ~2d
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' a <- gintervals.2d("chr1", 0, 1000, "chr2", 0, 1000)
#' b <- gintervals.2d("chr1", 500, 1500, "chr2", 500, 1500)
#' gintervals.2d.union(a, b)
#'
#' @export gintervals.2d.union
gintervals.2d.union <- function(intervals1 = NULL, intervals2 = NULL) {
    if (is.null(intervals1) || is.null(intervals2)) {
        stop("Usage: gintervals.2d.union(intervals1, intervals2)", call. = FALSE)
    }
    .gcheckroot()

    intervals1 <- .gintervals.2d.load_df(intervals1, "intervals1")
    intervals2 <- .gintervals.2d.load_df(intervals2, "intervals2")

    cols <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2")
    glevels <- levels(gintervals.all()$chrom)
    combined <- rbind(
        data.frame(
            chrom1 = factor(as.character(intervals1$chrom1), levels = glevels),
            start1 = intervals1$start1, end1 = intervals1$end1,
            chrom2 = factor(as.character(intervals1$chrom2), levels = glevels),
            start2 = intervals1$start2, end2 = intervals1$end2
        ),
        data.frame(
            chrom1 = factor(as.character(intervals2$chrom1), levels = glevels),
            start1 = intervals2$start1, end1 = intervals2$end1,
            chrom2 = factor(as.character(intervals2$chrom2), levels = glevels),
            start2 = intervals2$start2, end2 = intervals2$end2
        )
    )
    colnames(combined) <- cols
    combined <- combined[order(combined$chrom1, combined$start1, combined$chrom2, combined$start2), , drop = FALSE]
    rownames(combined) <- NULL
    combined
}


#' Converts intervals to canonic form
#'
#' Converts intervals to canonic form.
#'
#' This function converts 'intervals' into a "canonic" form: properly sorted
#' with no overlaps. The result can be used later in the functions that require
#' the intervals to be in canonic form. Use 'unify_touching_intervals' to
#' control whether the intervals that touch each other (i.e. the end coordinate
#' of one equals to the start coordinate of the other) are unified.
#' 'unify_touching_intervals' is ignored if two-dimensional intervals are used.
#'
#' Since 'gintervals.canonic' unifies overlapping or touching intervals, the
#' number of the returned intervals might be less than the number of the
#' original intervals. To allow the user to find the origin of the new interval
#' 'mapping' attribute is attached to the result. It maps between the original
#' intervals and the resulted intervals. Use 'attr(retv_of_gintervals.canonic,
#' "mapping")' to retrieve the map.
#'
#' @param intervals intervals to be converted
#' @param unify_touching_intervals if 'TRUE', touching one-dimensional
#' intervals are unified
#' @return A data frame representing the canonic intervals and an attribute
#' 'mapping' that maps the original intervals to the resulted ones.
#' @seealso \code{\link{gintervals}}, \code{\link{gintervals.2d}}
#' @keywords ~intervals ~canonic
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' ## Create intervals manually by using 'data.frame'.
#' ## Note that we add an additional column 'data'.
#' ## Return value:
#' ##   chrom start   end data
#' ## 1  chr1 11000 12000   10
#' ## 2  chr1   100   200   20
#' ## 3  chr1 10000 13000   30
#' ## 4  chr1 10500 10600   40
#' intervs <- data.frame(
#'     chrom = "chr1",
#'     start = c(11000, 100, 10000, 10500),
#'     end = c(12000, 200, 13000, 10600),
#'     data = c(10, 20, 30, 40)
#' )
#'
#' ## Convert the intervals into the canonic form.
#' ## The function discards any columns besides chrom, start and end.
#' ## Return value:
#' ##  chrom start   end
#' ## 1  chr1   100   200
#' ## 2  chr1 10000 13000
#' res <- gintervals.canonic(intervs)
#'
#' ## By inspecting mapping attribute we can see how the new
#' ## intervals were created: "2 1 2 2" means that the first
#' ## interval in the result was created from the second interval in
#' ## the original set (we look for the indices in mapping where "1"
#' ## appears). Likewise the second interval in the result was
#' ## created from 3 intervals in the original set. Their indices are
#' ## 1, 3 and 4 (once again we look for the indices in mapping where
#' ## "2" appears).
#' ## Return value:
#' ## 2 1 2 2
#' attr(res, "mapping")
#'
#' ## Finally (and that is the most useful part of 'mapping'
#' ## attribute): we add a new column 'data' to our result which is
#' ## the mean value of the original data column. The trick is done
#' ## using 'tapply' on par with 'mapping' attribute. For example,
#' ## 20.00000 equals is a result of 'mean(intervs[2,]$data' while
#' ## 26.66667 is a result of 'mean(intervs[c(1,3,4),]$data)'.
#' ## 'res' after the following call:
#' ##  chrom start   end     data
#' ## 1  chr1   100   200 20.00000
#' ## 2  chr1 10000 13000 26.66667
#' res$data <- tapply(intervs$data, attr(res, "mapping"), mean)
#'
#' @export gintervals.canonic
gintervals.canonic <- function(intervals = NULL, unify_touching_intervals = TRUE) {
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))
    if (is.null(intervals)) {
        stop("Usage: gintervals.canonic(intervals, unify_touching_intervals = TRUE)", call. = FALSE)
    }

    intervals <- .gscope_expand_2d(intervals)

    res <- .gcall("gintervcanonic", intervals, unify_touching_intervals, .misha_env())
    res
}

#' Mark overlapping intervals with a group ID
#'
#' @param intervals intervals set
#' @param group_col name of the column to store the overlap group IDs (default: "overlap_group")
#' @return The intervals set with an additional column containing group IDs
#' from gintervals.canonic mapping. All overlapping intervals will have the same group ID.
#'
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' # Create sample overlapping intervals
#' intervs <- data.frame(
#'     chrom = "chr1",
#'     start = c(11000, 100, 10000, 10500),
#'     end = c(12000, 200, 13000, 10600),
#'     data = c(10, 20, 30, 40)
#' )
#'
#' # Mark overlapping intervals
#' intervs_marked <- gintervals.mark_overlaps(intervs)
#'
#' # Use custom column name
#' intervs_marked <- gintervals.mark_overlaps(intervs, group_col = "my_groups")
#' @inheritParams gintervals.canonic
#' @export
gintervals.mark_overlaps <- function(intervals, group_col = "overlap_group", unify_touching_intervals = TRUE) {
    canon <- gintervals.canonic(intervals, unify_touching_intervals = unify_touching_intervals)
    mapping <- attr(canon, "mapping")
    intervals[, group_col] <- mapping

    return(intervals)
}

#' Keep one interval of each group of overlapping intervals
#'
#' Groups overlapping intervals as \code{\link{gintervals.mark_overlaps}} does
#' and keeps one interval of each group.
#'
#' @param intervals intervals set
#' @param select which interval of each group to keep: "first" or "last" in
#' row order, or "random"
#' @return The kept intervals, in their original row order.
#'
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- data.frame(
#'     chrom = "chr1",
#'     start = c(11000, 100, 10000, 10500),
#'     end = c(12000, 200, 13000, 10600),
#'     data = c(10, 20, 30, 40)
#' )
#' gintervals.remove_overlaps(intervs)
#' gintervals.remove_overlaps(intervs, select = "last")
#' @inheritParams gintervals.canonic
#' @seealso \code{\link{gintervals.mark_overlaps}}, \code{\link{gintervals.canonic}}
#' @export
gintervals.remove_overlaps <- function(intervals, select = c("first", "last", "random"), unify_touching_intervals = TRUE) {
    select <- match.arg(select)
    if (is.character(intervals)) {
        intervals <- gintervals.load(intervals)
    }
    group <- attr(gintervals.canonic(intervals, unify_touching_intervals = unify_touching_intervals), "mapping")
    if (select == "random") {
        keep <- sort(vapply(split(seq_along(group), group), function(i) i[sample.int(length(i), 1L)], integer(1)))
    } else {
        keep <- which(!duplicated(group, fromLast = select == "last"))
    }
    intervals[keep, , drop = FALSE]
}


#' Calculates difference of two intervals sets
#'
#' Returns difference of two sets of intervals.
#'
#' This function returns a genomic space that is covered by 'intervals1' but
#' not covered by 'intervals2'.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. Use this parameter if the result size exceeds the limits of the
#' physical memory.
#'
#' @param intervals1,intervals2 set of one-dimensional intervals
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @return If 'intervals.set.out' is 'NULL' a data frame representing the
#' intervals.
#' @seealso \code{\link{gintervals}}, \code{\link{gintervals.intersect}},
#' \code{\link{gintervals.union}}
#' @keywords ~diff
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' intervs1 <- gscreen("dense_track > 0.15")
#' intervs2 <- gscreen("dense_track < 0.2")
#'
#' ## 'res3' equals to 'res4'
#' res3 <- gintervals.diff(intervs1, intervs2)
#' res4 <- gscreen("dense_track >= 0.2")
#'
#' @export gintervals.diff
gintervals.diff <- function(intervals1 = NULL, intervals2 = NULL, intervals.set.out = NULL) {
    if (is.null(intervals1) || is.null(intervals2)) {
        stop("Usage: gintervals.diff(intervals1, intervals2, intervals.set.out = NULL)", call. = FALSE)
    }

    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    if (.gintervals.is_bigset(intervals1) || .gintervals.is_bigset(intervals2) || !is.null(intervals.set.out)) {
        res <- NULL
        res_nrows <- 0L

        FUN <- function(intervals, intervals.set.out, envir) {
            intervals1 <- intervals[[1]]
            intervals2 <- intervals[[2]]
            chrom_res <- .gcall("gintervdiff", intervals1, intervals2, .misha_env())
            if (!is.null(chrom_res) && nrow(chrom_res) > 0) {
                if (is.null(intervals.set.out)) {
                    envir$res[[length(envir$res) + 1L]] <- chrom_res
                    envir$res_nrows <- envir$res_nrows + nrow(chrom_res)
                    .gverify_max_data_size(envir$res_nrows, arguments = "intervals.set.out")
                }
            }
            chrom_res
        }

        .gintervals.apply(gintervals.chrom_sizes(intervals1), list(intervals1, intervals2), intervals.set.out, FUN, intervals.set.out, environment())

        if (!is.null(res)) {
            res <- do.call(.grbind, res)
        } # much faster than calling rbind incrementally in FUN

        if (is.null(intervals.set.out)) {
            if (!is.null(res) && nrow(res)) {
                res
            } else {
                NULL
            }
        } else {
            retv <- 0
        } # suppress return value
    } else {
        res <- .gcall("gintervdiff", intervals1, intervals2, .misha_env())
        res
    }
}


#' Tests for a named intervals set existence
#'
#' Tests for a named intervals set existence.
#'
#' This function returns 'TRUE' if a named intervals set exists in Genomic
#' Database.
#'
#' @param intervals.set name of an intervals set
#' @return 'TRUE' if a named intervals set exists. Otherwise 'FALSE'.
#' @seealso \code{\link{gintervals.ls}}, \code{\link{gintervals.load}},
#' \code{\link{gintervals.rm}}, \code{\link{gintervals.save}},
#' \code{\link{gintervals}}, \code{\link{gintervals.2d}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.exists("annotations")
#'
#' @export gintervals.exists
gintervals.exists <- function(intervals.set = NULL) {
    if (is.null(substitute(intervals.set))) {
        stop("Usage: gintervals.exists(intervals.set)", call. = FALSE)
    }
    .gcheckroot()

    intervals.set <- do.call(.gexpr2str, list(substitute(intervals.set)), envir = parent.frame())
    !is.na(match(intervals.set, get("GINTERVS", envir = .misha)))
}


#' Returns the path on disk of an interval set
#'
#' Returns the path on disk of an interval set.
#'
#' This function returns the actual file system path where an interval set is stored.
#' The function works with a single interval set name or a vector of names.
#'
#' @param intervals.set name of an interval set or a vector of interval set names
#' @return A character vector containing the full paths to the interval sets on disk.
#' @seealso \code{\link{gintervals.exists}}, \code{\link{gintervals.ls}},
#' \code{\link{gtrack.path}}
#' @keywords ~intervals ~path
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.path("annotations")
#' gintervals.path(c("annotations", "coding"))
#'
#' @export gintervals.path
gintervals.path <- function(intervals.set = NULL) {
    if (is.null(substitute(intervals.set))) {
        stop("Usage: gintervals.path(intervals.set)", call. = FALSE)
    }
    .gcheckroot()

    intervals.set <- do.call(.gexpr2str, list(substitute(intervals.set)), envir = parent.frame())

    # Handle vectorized input
    if (length(intervals.set) == 0) {
        return(character(0))
    }

    # Construct paths for each interval set
    paths <- vapply(intervals.set, function(interv) {
        path <- gsub("\\.", "/", interv)
        sprintf("%s.interv", paste(get("GWD", envir = .misha), path, sep = "/"))
    }, character(1), USE.NAMES = FALSE)

    paths
}


#' Limits intervals to chromosomal range
#'
#' Limits intervals to chromosomal range.
#'
#' This function enforces the intervals to be within the chromosomal range [0,
#' chrom length) by altering the intervals' boundaries. Intervals that lay
#' entirely outside of the chromosomal range are eliminated. The new intervals
#' are returned.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. Use this parameter if the result size exceeds the limits of the
#' physical memory.
#'
#' @param intervals intervals
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @return If 'intervals.set.out' is 'NULL' a data frame representing the
#' intervals.
#' @seealso \code{\link{gintervals}}, \code{\link{gintervals.2d}},
#' \code{\link{gintervals.canonic}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- data.frame(
#'     chrom = "chr1",
#'     start = c(11000, -100, 10000, 10500),
#'     end = c(12000, 200, 13000000, 10600)
#' )
#' gintervals.force_range(intervs)
#'
#' @export gintervals.force_range
gintervals.force_range <- function(intervals = NULL, intervals.set.out = NULL) {
    if (is.null(substitute(intervals))) {
        stop("Usage: gintervals.force_range(intervals, intervals.set.out = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- .gscope_expand_2d(rescue_ALLGENOME(intervals, substitute(intervals)))

    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    # Hoist the chromosome-end lookup out of the per-chromosome FUN. Computing
    # it once as a named vector turns the per-call match() over the full
    # ALLGENOME frame (O(num_chroms) each, called 2-4x per chromosome) into an
    # O(1) named lookup. On genomes with ~1M scaffolds the old per-call match()
    # was effectively O(M^2).
    all_chrom_ends <- gintervals.all()
    chrom_ends <- setNames(all_chrom_ends$end, all_chrom_ends$chrom)

    # Canonical chromosome name, or NA for a chromosome the genome lacks (such
    # intervals lie outside the genome and are dropped). Aliases (e.g. "1" for
    # "chr1") are resolved like everywhere else.
    canonical_chroms <- function(chroms) {
        chroms <- as.character(chroms)
        uniq <- unique(chroms)
        canon <- uniq
        unknown <- !(uniq %in% names(chrom_ends))
        canon[unknown] <- vapply(uniq[unknown], function(chrom) {
            tryCatch(as.character(.gchroms(chrom)), error = function(e) NA_character_)
        }, character(1))
        canon[match(chroms, uniq)]
    }

    clip_to_range <- function(intervals) {
        chrom_cols <- if (.gintervals.is1d(intervals)) "chrom" else c("chrom1", "chrom2")
        keep <- rep(TRUE, nrow(intervals))
        for (chrom_col in chrom_cols) {
            suffix <- sub("chrom", "", chrom_col)
            start_col <- paste0("start", suffix)
            end_col <- paste0("end", suffix)
            chroms <- canonical_chroms(intervals[[chrom_col]])
            if (any(!is.na(chroms) & chroms != as.character(intervals[[chrom_col]]))) {
                intervals[[chrom_col]] <- chroms
            }
            intervals[[start_col]] <- pmax(intervals[[start_col]], 0)
            intervals[[end_col]] <- pmin(intervals[[end_col]], chrom_ends[chroms])
            keep <- keep & !is.na(intervals[[end_col]]) & intervals[[start_col]] < intervals[[end_col]]
        }
        intervals[keep, ]
    }

    # Fast path: for plain data frames, process all at once (vectorized)
    # This avoids per-chromosome iteration which is O(n*m) for n rows and m chromosomes
    if (is.data.frame(intervals) && is.null(intervals.set.out)) {
        # (the coordinates are made again twice, with the names of the chromosomes)
        .gverify_memory("gintervals.force_range", nrow(intervals), 160)
        intervals <- clip_to_range(intervals)

        .gverify_max_data_size(nrow(intervals), arguments = "intervals.set.out")

        if (nrow(intervals) > 0) {
            rownames(intervals) <- seq_len(nrow(intervals))
            return(intervals)
        } else {
            return(NULL)
        }
    }

    # Original path: for bigsets or when intervals.set.out is specified
    res <- NULL
    res_nrows <- 0L
    FUN <- function(intervals, intervals.set.out, envir) {
        intervals <- clip_to_range(intervals[[1]])
        if (is.null(intervals.set.out)) {
            envir$res[[length(envir$res) + 1L]] <- intervals
            envir$res_nrows <- envir$res_nrows + nrow(intervals)
            .gverify_max_data_size(envir$res_nrows, arguments = "intervals.set.out")
        }
        intervals
    }

    .gintervals.apply(gintervals.chrom_sizes(intervals), intervals, intervals.set.out, FUN, intervals.set.out, environment())

    if (!is.null(res)) {
        res <- do.call(.grbind, res)
    } # much faster than calling rbind incrementally in FUN

    if (is.null(intervals.set.out)) {
        if (!is.null(res) && nrow(res)) {
            res
        } else {
            NULL
        }
    } else {
        retv <- 0
    } # suppress return value
}

#' Expand intervals on both sides
#'
#' Adds 'expansion' bp to each side of every 1D interval, then clips the
#' result to the chromosome boundaries (see \code{\link{gintervals.force_range}}).
#'
#' @param intervals intervals set
#' @param expansion bp added to each side: one value, or one per interval
#' @return A data frame of the expanded intervals, with the other columns kept.
#' @seealso \code{\link{gintervals.normalize}}, \code{\link{gintervals.promoters}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.expand(gintervals(1, c(1000, 5000), c(2000, 6000)), 100)
#'
#' @export gintervals.expand
gintervals.expand <- function(intervals = NULL, expansion = NULL) {
    if (is.null(substitute(intervals)) || is.null(expansion)) {
        stop("Usage: gintervals.expand(intervals, expansion)", call. = FALSE)
    }
    .gcheckroot()
    if (is.character(intervals)) {
        intervals <- gintervals.load(intervals)
    }
    .gverify_memory("gintervals.expand", nrow(intervals), 170)
    intervals$start <- intervals$start - expansion
    intervals$end <- intervals$end + expansion
    gintervals.force_range(intervals)
}

#' Promoter windows around the 5' end of stranded intervals
#'
#' Returns, for each interval, 'upstream' bp before its 5' end and
#' 'downstream' bp from the 5' base on, following the interval's strand. The
#' 5' base is 'start' for strand 1 and 'end - 1' for strand -1, so a window is
#' 'upstream + downstream' bp wide before clipping at the chromosome ends. On a
#' 1 bp TSS set, such as the 'tss' set that \code{\link{gdb.install_intervals}}
#' writes, this gives promoters; on transcripts it uses their first base.
#'
#' Strand 0 marks features on opposite strands merged into one interval, as
#' \code{\link{gintervals.import_genes}} does for a TSS that two genes share.
#' For such an interval the window covers both the strand 1 and the strand -1
#' window.
#'
#' @param intervals intervals set with a 'strand' column (1, -1 or 0)
#' @param upstream bp upstream of the 5' end
#' @param downstream bp downstream of the 5' end, the 5' base included
#' @return A data frame of the windows, with the other columns kept, clipped to
#' the chromosome boundaries.
#' @seealso \code{\link{gintervals.expand}}, \code{\link{gintervals.import_genes}}
#' @keywords ~intervals ~TSS ~strand
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' tss <- data.frame(chrom = "chr1", start = c(10000, 20000), end = c(10001, 20001), strand = c(1, -1))
#' gintervals.promoters(tss, upstream = 500, downstream = 50)
#'
#' @export gintervals.promoters
gintervals.promoters <- function(intervals = NULL, upstream = 500, downstream = 50) {
    if (is.null(substitute(intervals))) {
        stop("Usage: gintervals.promoters(intervals, upstream = 500, downstream = 50)", call. = FALSE)
    }
    .gcheckroot()
    if (is.character(intervals)) {
        intervals <- gintervals.load(intervals)
    }
    if (!"strand" %in% colnames(intervals)) {
        stop("intervals must have a strand column (1, -1 or 0)", call. = FALSE)
    }
    .gverify_memory("gintervals.promoters", nrow(intervals), 230)
    strand <- intervals$strand
    if (!all(strand %in% c(-1, 0, 1))) {
        stop("strand must be 1, -1 or 0", call. = FALSE)
    }
    plus_start <- intervals$start - upstream
    plus_end <- intervals$start + downstream
    minus_start <- intervals$end - downstream
    minus_end <- intervals$end + upstream
    intervals$start <- ifelse(strand == 1, plus_start, ifelse(strand == -1, minus_start, pmin(plus_start, minus_start)))
    intervals$end <- ifelse(strand == 1, plus_end, ifelse(strand == -1, minus_end, pmax(plus_end, minus_end)))
    gintervals.force_range(intervals)
}

#' Normalize intervals to fixed or variable sizes
#'
#' This function normalizes intervals by computing their centers and then expanding
#' them to fixed or variable sizes, while ensuring they don't cross chromosome boundaries.
#'
#' A window that would cross a chromosome end is clipped at that end, so near
#' the start or the end of a chromosome the returned interval is shorter than
#' 'size' (no warning is given). Filter on \code{end - start} if the windows must
#' all have the full size.
#'
#' @param intervals intervals set
#' @param size target size(s) for normalized intervals, before the clipping at
#'   chromosome ends. Can be either:
#'   \itemize{
#'     \item A single positive integer: all intervals normalized to this size
#'     \item A numeric vector: each interval normalized to its corresponding size.
#'           Vector length must exactly match the number of intervals, OR
#'           a single interval can be provided with multiple sizes to create
#'           multiple output intervals (one-to-many expansion).
#'   }
#' @param intervals.set.out intervals set name where the function result is saved.
#' If NULL, the result is returned to the user.
#' @return Normalized intervals set with fixed or variable sizes, or NULL if result is saved to intervals.set.out
#' @seealso \code{\link{gintervals.force_range}}
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' # Single size (all intervals normalized to 500bp)
#' intervs <- gintervals(1, c(1000, 5000), c(2000, 6000))
#' gintervals.normalize(intervs, 500)
#'
#' # Vector of sizes (each interval gets its own size)
#' intervs <- gintervals(1, c(1000, 3000, 5000), c(2000, 4000, 6000))
#' gintervals.normalize(intervs, c(500, 1000, 750))
#'
#' # One-to-many: single interval with multiple sizes
#' interv <- gintervals(1, 1000, 2000)
#' gintervals.normalize(interv, c(500, 1000, 1500))
#'
#' @export gintervals.normalize
gintervals.normalize <- function(intervals = NULL, size = NULL, intervals.set.out = NULL) {
    if (is.null(substitute(intervals)) || is.null(size)) {
        stop("Usage: gintervals.normalize(intervals, size, intervals.set.out = NULL)", call. = FALSE)
    }
    .gcheckroot()

    # Validate size parameter
    if (!is.numeric(size) || length(size) < 1 || any(size <= 0)) {
        stop("Size must be a positive number or a vector of positive numbers", call. = FALSE)
    }

    # Check vector length matches intervals or is one-to-many case
    is_size_vector <- length(size) > 1
    if (is_size_vector) {
        intervals <- .gintervals.load_ext(.gscope_expand_2d(rescue_ALLGENOME(intervals, substitute(intervals))))
        n_intervals <- nrow(intervals)
        n_sizes <- length(size)

        # Valid cases: exact match OR single interval with multiple sizes
        if (n_sizes != n_intervals && n_intervals != 1) {
            stop(sprintf(
                "Length of size vector (%d) must either match number of intervals (%d) or intervals must have exactly 1 row for one-to-many expansion",
                n_sizes, n_intervals
            ), call. = FALSE)
        }
    }

    if (!is_size_vector) {
        intervals <- .gscope_expand_2d(rescue_ALLGENOME(intervals, substitute(intervals)))
    }
    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    # Handle one-to-many case: single interval with multiple sizes
    if (is_size_vector && nrow(intervals) == 1) {
        # Replicate the interval for each size
        n_sizes <- length(size)
        intervals <- intervals[rep(1, n_sizes), , drop = FALSE]
        rownames(intervals) <- NULL
    }

    # If size is a vector, attach it to intervals as temporary column
    if (is_size_vector) {
        intervals$.normalize_size <- as.integer(size)
    }

    # Fast path: for plain data frames without intervals.set.out, process all at once
    # This avoids per-chromosome iteration which is O(n*m) for n rows and m chromosomes
    if (is.data.frame(intervals) && is.null(intervals.set.out)) {
        if (.gintervals.is2d(intervals)) {
            stop("gintervals.normalize does not support 2D intervals", call. = FALSE)
        }

        # Get original column order and additional columns
        original_cols <- names(intervals)
        basic_cols <- c("chrom", "start", "end", "strand")
        extra_cols <- setdiff(original_cols, basic_cols)

        # Determine size parameter: vector or scalar
        if (".normalize_size" %in% names(intervals)) {
            size_param <- as.integer(intervals$.normalize_size)
            extra_cols <- setdiff(extra_cols, ".normalize_size")
        } else {
            size_param <- as.integer(size)
        }

        normalized <- .gcall("gintervals_normalize", intervals, size_param, .misha_env())

        # Preserve additional columns from original intervals
        if (!is.null(normalized) && nrow(normalized) > 0 && length(extra_cols) > 0) {
            if (nrow(normalized) == nrow(intervals)) {
                for (col in extra_cols) {
                    normalized[[col]] <- intervals[[col]]
                }
            }
        }

        # Ensure strand column exists if it was in original
        if (!is.null(normalized) && nrow(normalized) > 0 && "strand" %in% names(intervals) && !"strand" %in% names(normalized)) {
            normalized$strand <- intervals$strand
        }

        # Reorder columns to match original order
        if (!is.null(normalized) && nrow(normalized) > 0) {
            available_cols <- intersect(original_cols, names(normalized))
            available_cols <- setdiff(available_cols, ".normalize_size")
            normalized <- normalized[, available_cols, drop = FALSE]
            .gverify_max_data_size(nrow(normalized), arguments = "intervals.set.out")
            return(normalized)
        } else {
            return(NULL)
        }
    }

    # Original path: for bigsets or when intervals.set.out is specified
    res <- NULL
    res_nrows <- 0L
    FUN <- function(intervals, intervals.set.out, envir) {
        intervals <- intervals[[1]]
        if (.gintervals.is2d(intervals)) {
            stop("gintervals.normalize does not support 2D intervals", call. = FALSE)
        }

        # Get original column order and additional columns
        original_cols <- names(intervals)
        basic_cols <- c("chrom", "start", "end", "strand")
        extra_cols <- setdiff(original_cols, basic_cols)

        # Determine size parameter: vector or scalar
        if (".normalize_size" %in% names(intervals)) {
            size_param <- as.integer(intervals$.normalize_size)
            extra_cols <- setdiff(extra_cols, ".normalize_size") # Remove temp column
        } else {
            size_param <- as.integer(size) # Scalar mode
        }

        normalized <- .gcall("gintervals_normalize", intervals, size_param, .misha_env())

        # Preserve additional columns from original intervals in the correct order
        if (!is.null(normalized) && nrow(normalized) > 0 && length(extra_cols) > 0) {
            # Ensure we have the right number of rows
            if (nrow(normalized) == nrow(intervals)) {
                for (col in extra_cols) {
                    normalized[[col]] <- intervals[[col]]
                }
            }
        }

        # Also ensure strand column exists if it was in original
        if (!is.null(normalized) && nrow(normalized) > 0 && "strand" %in% names(intervals) && !"strand" %in% names(normalized)) {
            normalized$strand <- intervals$strand
        }

        # Reorder columns to match original order
        if (!is.null(normalized) && nrow(normalized) > 0) {
            # Get the columns that exist in normalized result
            available_cols <- intersect(original_cols, names(normalized))
            # Remove .normalize_size from output
            available_cols <- setdiff(available_cols, ".normalize_size")
            # Reorder to match original order
            normalized <- normalized[, available_cols, drop = FALSE]
        }

        if (is.null(intervals.set.out)) {
            envir$res[[length(envir$res) + 1L]] <- normalized
            if (!is.null(normalized)) {
                envir$res_nrows <- envir$res_nrows + nrow(normalized)
            }
            .gverify_max_data_size(envir$res_nrows, arguments = "intervals.set.out")
        }
        normalized
    }

    .gintervals.apply(gintervals.chrom_sizes(intervals), intervals, intervals.set.out, FUN, intervals.set.out, environment())

    if (!is.null(res) && length(res) > 0) {
        # Filter out NULL results before rbind
        res <- res[!sapply(res, is.null)]
        if (length(res) > 0) {
            res <- do.call(.grbind, res)
        } else {
            res <- NULL
        }
    } # much faster than calling rbind incrementally in FUN

    if (is.null(intervals.set.out)) {
        if (!is.null(res) && nrow(res)) {
            res
        } else {
            NULL
        }
    } else {
        retv <- 0
    } # suppress return value
}

#' Imports genes and annotations from files
#'
#' Imports genes and annotations from files.
#'
#' This function reads a definition of genes from 'genes.file' and returns four
#' sets of intervals: TSS, exons, 3utr and 5utr. In addition to the regular
#' intervals columns 'strand' column is added. It contains '1' values for '+'
#' strands and '-1' values for '-' strands.
#'
#' The UTRs are the parts of the exons outside the coding region ('cdsStart' to
#' 'cdsEnd'), so a UTR that an intron interrupts gives one interval per exon. On
#' the '+' strand the part before 'cdsStart' is the 5' UTR and the part after
#' 'cdsEnd' is the 3' UTR, on the '-' strand the reverse. A non-coding transcript
#' ('cdsStart' equal to 'cdsEnd') has no UTR.
#'
#' If annotation file 'annots.file' is given then annotations are attached too
#' to the intervals. The names of the annotations as they would appear in the
#' return value must be specified in 'annots.names' argument.
#'
#' Both 'genes.file' and 'annots.file' can be either a file path or URL in a
#' form of 'ftp://[address]/[file]'. Files that these arguments point to can be
#' zipped or unzipped.
#'
#' Examples of 'genes.file' and 'annots.file' can be found here:
#'
#' \code{ftp://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/knownGene.txt.gz}
#' \code{ftp://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/kgXref.txt.gz}
#'
#' If a few intervals overlap (for example: two TSS regions) they are all
#' unified to an interval that covers the whole overlapping region. 'strand'
#' value is set to '0' if two or more of the overlapping intervals have
#' different strands. The annotations of the overlapping intervals are
#' concatenated to a single character string separated by semicolons. Identical
#' values of overlapping intervals' annotation are eliminated.
#'
#' @param genes.file name or URL of file that contains genes
#' @param annots.file name of URL file that contains annotations. If 'NULL' no
#' annotations are imported
#' @param annots.names annotations names
#' @return A list of four intervals sets named 'tss', 'exons', 'utr3' and
#' 'utr5'. 'strand' column and annotations are attached to the intevals. A set
#' without intervals is 'NULL'.
#' @seealso \code{\link{gintervals}}, \code{\link{gdb.create}}
#' @keywords ~intervals ~import ~genes
#' @export gintervals.import_genes
gintervals.import_genes <- function(genes.file = NULL, annots.file = NULL, annots.names = NULL) {
    if (is.null(genes.file)) {
        stop("Usage: gintervals.import_genes(genes.file, annots.file = NULL, annots.names = NULL)", call. = FALSE)
    }

    # downloads go to <groot>/downloads, or to tempdir() on a FASTA genome or a database that
    # cannot be written to: the genes are returned, nothing is saved
    downloads <- file.path(get("GROOT", envir = .misha), "downloads")
    writable_dir <- if (dir.exists(downloads)) downloads else dirname(downloads)
    if (!is.null(get0("FASTA", envir = .misha, inherits = FALSE)) || file.access(writable_dir, 2) != 0) {
        downloads <- tempdir()
    }
    tmp.dirname <- tempfile(pattern = "", tmpdir = downloads)
    if (!.gwith_umask(dir.create(tmp.dirname, recursive = TRUE, mode = "0777"))) {
        stop(sprintf("Failed to create a directory %s", tmp.dirname), call. = FALSE)
    }

    files <- list(genes.file, annots.file)
    file.types <- c("genes.file", "annots.file")

    tryCatch(
        {
            for (i in seq_along(files)) {
                if (is.null(files[[i]])) {
                    next
                }

                files[[i]] <- path.expand(files[[i]])
                protocol <- "ftp://"
                if (substr(files[[i]], 1, nchar(protocol)) == protocol) {
                    # ftp
                    f <- gwget(files[[i]], tmp.dirname)
                    if (length(f) != 1) {
                        stop(sprintf("More than one file matches %s argument", file.types[i]), call. = FALSE)
                    }
                    files[[i]] <- f
                }

                if (length(grep("^.+\\.gz$", files[[i]], perl = TRUE))) {
                    f.unzipped <- basename(gsub("^(.+)\\.gz$", "\\1", files[[i]], perl = TRUE))
                    f.unzipped <- paste(tmp.dirname, "/", f.unzipped, sep = "")
                    cmd <- paste("/bin/sh -c \"gunzip -q -c", files[[i]], ">", f.unzipped, "\"")
                    if (system(cmd)) {
                        stop(sprintf("Command failed: %s", cmd), call. = FALSE)
                    }
                    files[[i]] <- f.unzipped
                }
            }

            res <- .gcall("gintervals_import_genes", files[[1]], files[[2]], annots.names, .misha_env())
            res
        },
        finally = {
            unlink(tmp.dirname, recursive = TRUE)
        }
    )
}


#' Calculates an intersection of two sets of intervals
#'
#' Calculates an intersection of two sets of intervals.
#'
#' This function returns intervals that represent a genomic space which is
#' achieved by intersection of 'intervals1' and 'intervals2'.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. Use this parameter if the result size exceeds the limits of the
#' physical memory.
#'
#' @param intervals1,intervals2 set of intervals
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @return If 'intervals.set.out' is 'NULL' a data frame representing the
#' intersection of intervals.
#' @seealso \code{\link{gintervals.2d.band_intersect}},
#' \code{\link{gintervals.diff}}, \code{\link{gintervals.union}},
#' \code{\link{gintervals}}, \code{\link{gintervals.2d}}
#' @keywords ~intersect
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' intervs1 <- gscreen("dense_track > 0.15")
#' intervs2 <- gscreen("dense_track < 0.2")
#'
#' ## 'intervs3' and 'intervs4' are identical
#' intervs3 <- gintervals.intersect(intervs1, intervs2)
#' intervs4 <- gscreen("dense_track > 0.15 & dense_track < 0.2")
#'
#' @export gintervals.intersect
gintervals.intersect <- function(intervals1 = NULL, intervals2 = NULL, intervals.set.out = NULL) {
    if (is.null(intervals1) || is.null(intervals2)) {
        stop("Usage: gintervals.intersect(intervals1, intervals2, intervals.set.out = NULL)", call. = FALSE)
    }

    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    if (.gintervals.is_bigset(intervals1) || .gintervals.is_bigset(intervals2) || !is.null(intervals.set.out)) {
        res <- NULL
        res_nrows <- 0L

        FUN <- function(intervals, intervals.set.out, envir) {
            intervals1 <- intervals[[1]]
            intervals2 <- intervals[[2]]
            chrom_res <- .gcall("gintervintersect", intervals1, intervals2, .misha_env())
            if (!is.null(chrom_res) && nrow(chrom_res) > 0) {
                if (is.null(intervals.set.out)) {
                    envir$res[[length(envir$res) + 1L]] <- chrom_res
                    envir$res_nrows <- envir$res_nrows + nrow(chrom_res)
                    .gverify_max_data_size(envir$res_nrows, arguments = "intervals.set.out")
                }
            }
            chrom_res
        }

        chroms1 <- gintervals.chrom_sizes(intervals1)
        chroms1$size <- NULL
        chroms2 <- gintervals.chrom_sizes(intervals2)
        chroms2$size <- NULL
        .gintervals.apply(merge(chroms1, chroms2), list(intervals1, intervals2), intervals.set.out, FUN, intervals.set.out, environment())

        if (!is.null(res)) {
            res <- do.call(.grbind, res)
        } # much faster than calling rbind incrementally in FUN

        if (is.null(intervals.set.out)) {
            if (!is.null(res) && nrow(res)) {
                res
            } else {
                NULL
            }
        } else {
            retv <- 0
        } # suppress return value
    } else {
        res <- .gcall("gintervintersect", intervals1, intervals2, .misha_env())
        res
    }
}
#' Returns number of intervals per chromosome
#'
#' Returns number of intervals per chromosome (or chromosome pair).
#'
#' This function returns number of intervals per chromosome (for 1D intervals)
#' or chromosome pair (for 2D intervals).
#'
#' @param intervals intervals set
#' @return Data frame representing number of intervals per chromosome (for 1D
#' intervals) or chromosome pair (for 2D intervals).
#' @seealso \code{\link{gintervals.load}}, \code{\link{gintervals.save}},
#' \code{\link{gintervals.exists}}, \code{\link{gintervals.ls}},
#' \code{\link{gintervals}}, \code{\link{gintervals.2d}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.chrom_sizes("annotations")
#'
#' @export gintervals.chrom_sizes
gintervals.chrom_sizes <- function(intervals = NULL) {
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))
    if (is.null(intervals)) {
        stop("Usage: gintervals.chrom_sizes(intervals)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- .gscope_expand_2d(intervals)

    if (.gintervals.is_bigset(intervals)) {
        if (.gintervals.big.is1d(intervals)) {
            stats <- .gintervals.big.meta(intervals)$stats
            res <- stats[, match(c("chrom", "size"), colnames(stats))]
        } else {
            stats <- .gintervals.big.meta(intervals)$stats
            res <- stats[, match(c("chrom1", "chrom2", "size"), colnames(stats))]
        }
    } else {
        res <- .gcall("gintervals_chrom_sizes", .gintervals.load_ext(intervals), .misha_env())
    }

    if (nrow(res) > 1) {
        rownames(res) <- 1:nrow(res)
    }
    res
}


#' Tests for big intervals set
#'
#' Tests for big intervals set.
#'
#' This function tests whether 'intervals.set' is a big intervals set.
#' Intervals set is big if it is stored in big intervals set format and given
#' the current limits it cannot be fully loaded into memory.
#'
#' Memory limit is controlled by 'gmax.data.size' option (see:
#' 'getOption("gmax.data.size")').
#'
#' @param intervals.set name of an intervals set
#' @return 'TRUE' if intervals set is big, otherwise 'FALSE'.
#' @seealso \code{\link{gintervals.load}}, \code{\link{gintervals.save}},
#' \code{\link{gintervals.exists}}, \code{\link{gintervals.ls}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.is.bigset("annotations")
#'
#' @export gintervals.is.bigset
gintervals.is.bigset <- function(intervals.set = NULL) {
    if (is.null(intervals.set)) {
        stop("Usage: gintervals.is.bigset(intervals.set)", call. = FALSE)
    }
    .gcheckroot()

    .gintervals.is_bigset(intervals.set) && !.gintervals.loadable(intervals.set)
}


#' Tests whether an intervals set is in indexed format
#'
#' Tests whether an intervals set is a big intervals set stored in the indexed
#' format: one \code{intervals.idx}/\code{intervals.dat} pair (1D) or
#' \code{intervals2d.idx}/\code{intervals2d.dat} pair (2D) instead of a file
#' per chromosome.
#'
#' @param intervals.set name of an intervals set
#' @return 'TRUE' if the intervals set is stored in indexed format, otherwise
#' 'FALSE' (also for a set that is not a big intervals set, or does not exist).
#' @seealso \code{\link{gintervals.convert_to_indexed}},
#' \code{\link{gintervals.2d.convert_to_indexed}},
#' \code{\link{gintervals.is.bigset}}, \code{\link{gintervals.exists}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.is_indexed("annotations")
#'
#' @export gintervals.is_indexed
gintervals.is_indexed <- function(intervals.set = NULL) {
    if (is.null(intervals.set)) {
        stop("Usage: gintervals.is_indexed(intervals.set)", call. = FALSE)
    }
    if (!is.character(intervals.set) || length(intervals.set) != 1 || is.na(intervals.set)) {
        stop("'intervals.set' must be the name of an intervals set", call. = FALSE)
    }
    .gcheckroot()

    .gintervals.is_bigset(intervals.set, err_if_non_exist = FALSE) &&
        .gcall("gbigintervs_is_indexed", intervals.set, .misha_env())
}


#' Calculates a union of two sets of intervals
#'
#' Calculates a union of two sets of intervals.
#'
#' This function returns intervals that represent a genomic space covered by
#' either 'intervals1' or 'intervals2'.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. Use this parameter if the result size exceeds the limits of the
#' physical memory.
#'
#' @param intervals1,intervals2 set of one-dimensional intervals
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @return If 'intervals.set.out' is 'NULL' a data frame representing the union
#' of intervals.
#' @seealso \code{\link{gintervals.intersect}}, \code{\link{gintervals.diff}},
#' \code{\link{gintervals}}, \code{\link{gintervals.2d}}
#' @keywords ~union
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' intervs1 <- gscreen("dense_track > 0.15 & dense_track < 0.18")
#' intervs2 <- gscreen("dense_track >= 0.18 & dense_track < 0.2")
#'
#' ## 'intervs3' and 'intervs4' are identical
#' intervs3 <- gintervals.union(intervs1, intervs2)
#' intervs4 <- gscreen("dense_track > 0.15 & dense_track < 0.2")
#'
#' @export gintervals.union
gintervals.union <- function(intervals1 = NULL, intervals2 = NULL, intervals.set.out = NULL) {
    if (is.null(intervals1) || is.null(intervals2)) {
        stop("Usage: gintervals.union(intervals1, intervals2, intervals.set.out = NULL)", call. = FALSE)
    }

    if (.gintervals.is_bigset(intervals1) || .gintervals.is_bigset(intervals2) || !is.null(intervals.set.out)) {
        res <- NULL
        res_nrows <- 0L

        FUN <- function(intervals, intervals.set.out, envir) {
            intervals1 <- intervals[[1]]
            intervals2 <- intervals[[2]]
            chrom_res <- .gcall("gintervunion", intervals1, intervals2, .misha_env())
            if (!is.null(chrom_res) && nrow(chrom_res) > 0) {
                if (is.null(intervals.set.out)) {
                    envir$res[[length(envir$res) + 1L]] <- chrom_res
                    envir$res_nrows <- envir$res_nrows + nrow(chrom_res)
                    .gverify_max_data_size(envir$res_nrows, arguments = "intervals.set.out")
                }
            }
            chrom_res
        }

        # use for .gintervals.apply chromosomes from both intervals1 and intervals2
        chroms <- NULL
        if (.gintervals.is1d(intervals1)) {
            chroms <- rbind(gintervals.chrom_sizes(intervals1), gintervals.chrom_sizes(intervals2))
            chroms <- factor(chroms$chrom, levels(chroms$chrom))
            chroms <- unique(chroms)
            chroms <- sort(chroms)
            chroms <- data.frame(chrom = chroms)
        } else {
            chroms <- rbind(gintervals.chrom_sizes(intervals1), gintervals.chrom_sizes(intervals2))
            chroms <- data.frame(chrom1 = chroms$chrom1, chrom2 = chroms$chrom2)
            chroms <- unique(chroms)
            chroms <- chroms[with(chroms, order(chrom1, chrom2)), ]
        }
        .gintervals.apply(chroms, list(intervals1, intervals2), intervals.set.out, FUN, intervals.set.out, environment())

        if (!is.null(res)) {
            res <- do.call(.grbind, res)
        } # much faster than calling rbind incrementally in FUN

        if (is.null(intervals.set.out)) {
            if (!is.null(res) && nrow(res)) {
                res
            } else {
                NULL
            }
        } else {
            retv <- 0
        } # suppress return value
    } else {
        res <- .gcall("gintervunion", intervals1, intervals2, .misha_env())
        res
    }
}
