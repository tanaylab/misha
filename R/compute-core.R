# Explicit column names must be strings, and must not repeat each other or the names of the
# columns gextract adds (the coordinates, the joined intervals' coordinates, intervalID): the
# result would have two columns of one name, and `$` would return the first.
.gextract_check_colnames <- function(colnames) {
    if (is.null(colnames)) {
        return(invisible())
    }
    if (!is.character(colnames)) {
        stop("Column names argument must be a vector of strings", call. = FALSE)
    }
    reserved <- c("chrom", "start", "end", "chrom1", "start1", "end1", "chrom2", "start2", "end2", "intervalID")
    bad <- intersect(colnames, reserved)
    if (length(bad)) {
        stop(sprintf("gextract cannot have a value column named \"%s\": it is the name of a column gextract adds (the coordinates or intervalID)", bad[1]), call. = FALSE)
    }
    dup <- colnames[duplicated(colnames)]
    if (length(dup)) {
        stop(sprintf("colnames would give two columns named \"%s\"", dup[1]), call. = FALSE)
    }
    invisible()
}

# Whether the track expressions use a virtual track with a dimension projection
# (gvtrack.iterator(dim = 1 or 2)): such a virtual track expects 2D iterators
.gcor_has_dim_projection <- function(exprs) {
    vtracks <- gvtrack.ls()
    if (!length(vtracks)) {
        return(FALSE)
    }
    names_used <- unlist(lapply(exprs, function(expr) tryCatch(all.names(parse(text = expr)), error = function(e) character(0))))
    any(vapply(intersect(vtracks, names_used), function(vtrack) {
        itr <- .gvtrack.get(vtrack)$itr
        identical(tolower(as.character(itr$type)), "1d") && is.numeric(itr$dim) && length(itr$dim) == 1 && !is.na(itr$dim) && itr$dim != 0
    }, logical(1)))
}

#' Returns evaluated track expression
#'
#' Returns the result of track expressions evaluation for each of the iterator
#' intervals.
#'
#' This function returns the result of track expressions evaluation for each of
#' the iterator intervals. The returned value is a set of intervals with an
#' additional column for each of the track expressions. This value can be used
#' as an input for any other function that accepts intervals. If the intervals
#' inside 'intervals' argument overlap gextract returns the overlapped
#' coordinate more than once.
#'
#' Unless 'keep_order' is 'TRUE', the order inside the result might not be the
#' same as the order of intervals. An additional column 'intervalID' is added to
#' the return value. Use this column to refer to the index of the original
#' interval from the supplied 'intervals'.
#'
#' If 'file' parameter is not 'NULL' the result is outputted to a tab-delimited
#' text file (without 'intervalID' column) rather than returned to the user.
#' This can be especially useful when the result is too big to fit into the
#' physical memory.  The resulted file can be used as an input for
#' 'gtrack.import' or 'gtrack.array.import' functions.
#'
#' A 'file' name ending in '.parquet' (in any case) writes a Parquet file
#' instead: columns 'chrom', 'start' and 'end', then one double column per
#' track expression, named as in the text file. 'start' and 'end' are 32-bit
#' integers unless a chromosome of the scope is 2^31 bp or longer. NaN values
#' are written as NaN, not as missing values. Only 1D iterators are supported,
#' and the column names must be unique and other than 'chrom', 'start' and
#' 'end'. The file is written under a temporary name in its directory (a
#' symbolic link is followed, and the file it points to is replaced) and
#' renamed when complete, so an error or an interrupt leaves an existing file
#' as it was. With a numeric 'iterator' the file is a table of dense bins
#' that pyarrow reads directly. A column whose track expression is exactly the
#' name of a track carries the track's attributes as its field metadata (Arrow
#' field metadata: in pyarrow, \code{pq.read_schema(file).field(name).metadata});
#' \code{\link{gtrack.import_parquet}} restores them.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. Similarly to 'file' parameter 'intervals.set.out' can be useful to
#' overcome the limits of the physical memory.
#'
#' 'colnames' parameter controls the names of the columns that contain the
#' evaluated expressions. By default the column names match the track
#' expressions.
#'
#' @param ... track expression
#' @param intervals genomic scope for which the function is applied
#' @param colnames sets the columns names in the returned value. If 'NULL'
#' names are set to track expression. The names must differ from each other
#' and from the columns gextract adds ('chrom', 'start', 'end', 'chrom1', ...,
#' 'end2', 'intervalID').
#' @param iterator track expression iterator. If 'NULL' iterator is determined
#' implicitly based on track expressions.
#' @param band track expression band. If 'NULL' no band is used.
#' @param file file name where the function result is optionally outputted:
#' GZIP-compressed Parquet if the name ends in '.parquet' (chrom, start, end
#' and one double column per expression, all nullable as in arrow-written
#' files), tab-delimited otherwise
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @param intervals_join how the output relates to the input intervals data
#' frame. \code{"id"} (default) appends an \code{intervalID} integer column
#' carrying the 1-based row index of the originating input interval.
#' \code{"intervals"} drops \code{intervalID} and instead attaches every column
#' of the input intervals data frame (coords + metadata) to each output row,
#' suffixing names that collide with existing output columns with \code{"1"}.
#' \code{"none"} drops \code{intervalID} and attaches nothing. The
#' \code{"intervals"} mode is only supported when the result is returned in
#' memory; combining it with \code{file} or \code{intervals.set.out} raises an
#' error.
#' @param keep_order if \code{TRUE}, the rows are returned in the order of the
#' input 'intervals': the rows of each input interval together, in the order
#' they have without 'keep_order', and the input intervals in their order. Not
#' supported with \code{file} or \code{intervals.set.out}.
#' @return If 'file' and 'intervals.set.out' are 'NULL' a set of intervals with
#' an additional column for each of the track expressions and 'intervalID'
#' column.
#' @seealso \code{\link{gtrack.array.extract}}, \code{\link{gsample}},
#' \code{\link{gtrack.import}}, \code{\link{gtrack.array.import}},
#' \code{\link{glookup}}, \code{\link{gpartition}}, \code{\link{gdist}}
#' @keywords ~extract
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' ## get values of 'dense_track' for [0, 400), chrom 1
#' gextract("dense_track", gintervals(1, 0, 400))
#'
#' ## get values of 'rects_track' (a 2D track) for a 2D interval
#' gextract(
#'     "rects_track",
#'     gintervals.2d("chr1", 0, 4000, "chr2", 2000, 5000)
#' )
#'
#' ## rows in the order of the input intervals
#' intervs <- data.frame(chrom = c("chr2", "chr1"), start = 0, end = 400)
#' gextract("dense_track", intervs, iterator = 200, keep_order = TRUE)
#'
#' @inheritSection misha-NaN NaN values
#' @export gextract
gextract <- function(..., intervals = NULL, colnames = NULL, iterator = NULL, band = NULL, file = NULL, intervals.set.out = NULL,
                     intervals_join = c("id", "intervals", "none"), keep_order = FALSE) {
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))
    args <- as.list(substitute(list(...)))[-1L]
    if (is.null(intervals) && length(args) < 2 || !is.null(intervals) && length(args) < 1) {
        stop("Usage: gextract([expr]+, intervals, colnames = NULL, iterator = NULL, band = NULL, file = NULL, intervals.set.out = NULL, intervals_join = 'id', keep_order = FALSE)", call. = FALSE)
    }
    intervals_join <- match.arg(intervals_join)
    if (!is.logical(keep_order) || length(keep_order) != 1 || is.na(keep_order)) {
        stop("keep_order must be TRUE or FALSE", call. = FALSE)
    }
    .gextract_check_colnames(colnames)
    if (identical(intervals_join, "intervals")) {
        if (!is.null(file)) {
            stop("intervals_join='intervals' cannot be combined with 'file'; extract to memory and write the joined result yourself.", call. = FALSE)
        }
        if (!is.null(substitute(intervals.set.out)) && !identical(substitute(intervals.set.out), as.name("NULL"))) {
            # cheap pre-check; the C++ side also rejects this, but doing it here gives a cleaner trace
            iso_val <- tryCatch(eval.parent(substitute(intervals.set.out)), error = function(e) NULL)
            if (!is.null(iso_val)) {
                stop("intervals_join='intervals' cannot be combined with 'intervals.set.out'; intervals sets carry only numeric value columns.", call. = FALSE)
            }
        }
    }
    .gcheckroot()
    if (is.character(file)) {
        file <- path.expand(file)
    }

    if (is.null(intervals)) {
        intervals <- rescue_ALLGENOME(eval.parent(args[[length(args)]]), args[[length(args)]])
        args <- args[1:(length(args) - 1)]
    }

    # For intervals_join='intervals' we'll attach chrom1 (or chrom11/chrom21
    # for 2D) to a potentially 10s-of-millions-of-rows output. Normalizing
    # those joined chrom columns on the output is O(N) and dominates the
    # post-process cost. Normalize the input intervals' chrom columns ONCE up
    # front (cheap - same shape as the user's intervals), so the joined
    # columns are already canonical and we can skip the wide-row pass below.
    .pre_normalized <- FALSE
    if (identical(intervals_join, "intervals") &&
        is.data.frame(intervals) &&
        !isTRUE(.ggetOption("gmulticontig.indexed_format"))) {
        intervals <- .gnormalize_chrom_names(intervals)
        .pre_normalized <- TRUE
    }

    tracks <- c()
    for (track in args) {
        tracks <- c(tracks, do.call(.gexpr2str, list(track), envir = parent.frame()))
    }

    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())
    # (the deferred 2D part of the whole-genome scope: built for a 2D computation only)
    intervals <- .gscope_lazy_2d(intervals)
    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    # with keep_order the result is sorted by the row of its input interval: intervalID, or, when the
    # columns of the intervals are attached instead, a column of the row number among them
    order_col <- "intervalID"
    drop_order_col <- FALSE
    if (keep_order) {
        if (!is.null(file) || !is.null(intervals.set.out)) {
            stop("keep_order = TRUE is not supported with file or intervals.set.out, which are written in genome order", call. = FALSE)
        }
        if (identical(intervals_join, "none")) {
            intervals_join <- "id"
            drop_order_col <- TRUE
        } else if (identical(intervals_join, "intervals") && !is.null(intervals)) {
            # (an intervals set name: the same error as without keep_order, which C++ raises)
            if (!is.data.frame(intervals)) {
                stop("intervals_join='intervals' requires intervals to be a data frame", call. = FALSE)
            }
            order_col <- ".gextract_input_row"
            intervals[[order_col]] <- seq_len(nrow(intervals))
            drop_order_col <- TRUE
        }
    }

    if (!is.null(intervals.set.out)) {
        fullpath <- .gintervals.check_new_set(intervals.set.out)
    }

    # Virtual tracks whose edits address rows of the iterator: their literal edits for this query
    row_edits_end <- .gvtrack_edits_set_rows(tracks, intervals, .iterator)
    if (!is.null(row_edits_end)) {
        on.exit(row_edits_end(), add = TRUE)
    }

    # intervals can be NULL if gextract is piped with gscreen and the latter returns NULL
    success <- FALSE
    res <- NULL
    tryCatch(
        {
            if (!is.null(intervals)) {
                if (.ggetOption("gmultitasking")) {
                    strategy <- .gmultitasking_strategy(tracks, intervals, iterator, file, intervals.set.out, band)
                    # Each worker of the track strategy makes all the rows, and hands them over serialized. The tile
                    # strategy checks the rows as they are made: it takes over also when their number is not known.
                    if (identical(strategy, "tracks") && .process_memory_limit() > 0) {
                        rows <- .gextract_most_rows(intervals, .iterator)
                        workers <- min(length(tracks), .ggetOption("gmax.processes"))
                        if (rows > .gmax_rows(100 * workers + 24 * length(tracks))) {
                            strategy <- "tiles"
                        }
                    }
                    # Track-parallel cbinds per-worker results in R; it can't ask C++ to
                    # attach the input intervals data frame, so intervals_join="intervals"
                    # must force the C++ multitask path. intervals_join="none" stays
                    # compatible because it only drops the intervalID column, which we can
                    # do in R after track-parallel returns.
                    if (identical(strategy, "tracks") && !identical(intervals_join, "intervals")) {
                        res <- .gextract_track_parallel(intervals, tracks, colnames, .iterator, band, file, intervals.set.out, .misha_env())
                        if (identical(intervals_join, "none") && is.data.frame(res) && "intervalID" %in% colnames(res)) {
                            res$intervalID <- NULL
                        }
                    } else {
                        res <- .gcall("gextract_multitask", intervals, tracks, colnames, .iterator, band, file, intervals.set.out, intervals_join, .misha_env())
                    }
                } else {
                    res <- .gcall("C_gextract", intervals, tracks, colnames, .iterator, band, file, intervals.set.out, intervals_join, .misha_env())
                }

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

    normalize_output <- function(x) {
        if (is.data.frame(x)) {
            return(.gnormalize_chrom_names(x))
        }
        if (is.list(x)) {
            return(lapply(x, normalize_output))
        }
        x
    }

    if (keep_order && is.data.frame(res)) {
        input_rows <- res[[order_col]]
        if (is.null(input_rows)) {
            stop(sprintf("gextract: the result has no column %s to order its rows by", order_col), call. = FALSE)
        }
        if (drop_order_col) {
            res[[order_col]] <- NULL
        }
        if (is.unsorted(input_rows)) {
            ord <- order(input_rows) # stable
            res[] <- lapply(res, `[`, ord)
        }
    }

    # Output normalization (chrom aliases) is only needed for per-chromosome DBs.
    # Indexed multi-contig stores canonical chrom names already; skip to avoid extra O(N) passes.
    # Additionally skip when intervals_join='intervals' already pre-normalized
    # the input intervals: the iterator chrom comes from C++ (canonical by
    # construction) and the joined chrom* columns are canonical via the
    # upstream normalization.
    if (!isTRUE(.ggetOption("gmulticontig.indexed_format")) && !.pre_normalized) {
        res <- normalize_output(res)
    }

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


#' Returns track expression values over equal-width intervals as a matrix
#'
#' Evaluates track expressions in fixed bins over each interval, like
#' \code{\link{gextract}} with an iterator, and returns the values as a matrix
#' with one row per interval and one column per bin. For 2D intervals it returns
#' one matrix of cells per interval (see below).
#'
#' All intervals must have the same width \code{W}, and \code{iterator} must
#' divide it. Row \code{i} of the result holds the values of row \code{i} of
#' 'intervals', in \code{W / iterator} columns ordered by genomic coordinate,
#' left to right. A 'strand' column is ignored: columns are in genomic order on
#' both strands. Rows may be unsorted, duplicated, overlapping or on several
#' chromosomes; each one is extracted on its own.
#'
#' The bins start at each interval's start, as in
#' \code{\link{giterator.intervals}} with \code{interval_relative = TRUE}:
#' column \code{j} of row \code{i} covers \code{[start_i + (j - 1) * iterator,
#' start_i + j * iterator)}. When every start is a multiple of \code{iterator}
#' these are the bins of gextract's numeric iterator. As in gextract, an
#' interval that starts before 0 or extends past the end of its chromosome is an
#' error, unless 'pad' is 'TRUE'.
#'
#' Each value is the one gextract returns for that bin as an iterator interval,
#' NaN included. For a dense track, a bin that overlaps several of the track's
#' bins gets the plain mean of their non-NaN values, not weighted by the length
#' of each overlap. The result is allocated once and filled by calling gextract
#' on consecutive chunks of 'intervals', so memory use stays close to the size
#' of the result.
#'
#' @section 2D intervals:
#' For 2D intervals 'iterator' is the size \code{c(w, h)} of a cell, as in
#' gextract's 2D iterator. All intervals must have the same width
#' \code{W1 = end1 - start1} and the same height \code{W2 = end2 - start2} (the
#' two may differ), \code{w} must divide \code{W1} and \code{h} must divide
#' \code{W2}. Element \code{[i, j, k]} of the result (\code{[i, j, k, e]} for
#' several expressions) is the cell \code{[start1_i + (j - 1) * w, start1_i + j *
#' w)} x \code{[start2_i + (k - 1) * h, start2_i + k * h)} of row \code{i}. When
#' every 'start1' is a multiple of \code{w} and every 'start2' a multiple of
#' \code{h}, these are the cells of \code{gextract(expr, intervals, iterator =
#' c(w, h))}; otherwise they start at each interval's corner, and each value is
#' the one gextract returns with the cells themselves as a 2D intervals iterator.
#' Rows may be cis or trans, on several chromosome pairs, unsorted, duplicated or
#' overlapping.
#'
#' A cell without data holds what gextract gives it: 0 for an 'area', 'exists' or
#' 'size' virtual track, NaN for the others (a 2D track itself, 'avg', 'weighted.sum', 'min',
#' 'max', ...). A cell for which gextract returns no row, outside the band or
#' (with a band) in a trans interval, is NaN. Both triangles
#' of a cis region are read as the track stores them; contacts imported by
#' \code{\link{gtrack.2d.import_contacts}} are stored in both orientations. The
#' cells are computed in blocks of at most about a million per gextract call.
#'
#' @param ... track expressions, as in \code{\link{gextract}}
#' @param intervals 1D intervals of equal width, or 2D intervals of equal width
#' and height: a data frame or the name of an intervals set
#' @param iterator bin size: a positive integer that divides the width of the
#' intervals. For 2D intervals, the size \code{c(w, h)} of a cell, two positive
#' integers.
#' @param colnames names of the last dimension when there are several
#' expressions. If 'NULL' the names are the track expressions.
#' @param pad if \code{TRUE}, an interval may run past either end of its
#' chromosome: a bin that is not wholly inside the chromosome is NaN, and every
#' other bin has the value it has without 'pad'. If \code{FALSE} (the default),
#' such an interval is an error. 1D intervals only.
#' @param band diagonal band for 2D intervals, as in \code{\link{gextract}}. If
#' 'NULL' no band is used.
#' @return For one track expression, a numeric matrix with \code{nrow(intervals)}
#' rows and \code{W / iterator} columns. For several, a numeric array of
#' dimensions \code{nrow(intervals)}, \code{W / iterator} and the number of
#' expressions. For 2D intervals, an array of dimensions
#' \code{nrow(intervals)}, \code{W1 / w} and \code{W2 / h}, and a fourth, the
#' number of expressions, for several.
#' @seealso \code{\link{gextract}}, \code{\link{giterator.intervals}}
#' @keywords ~extract
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gintervals(c(1, 2), c(1000, 2000), c(1100, 2100))
#'
#' ## per-base values: a 2 x 100 matrix
#' m <- gextract.matrix("dense_track", intervals = intervs)
#' dim(m)
#'
#' ## a 0/1 mask of the intervals of 'annotations' inside each interval
#' gvtrack.create("annot_cov", "annotations", func = "coverage")
#' mask <- gextract.matrix("annot_cov", intervals = intervs)
#' rowSums(mask)
#'
#' ## two expressions in 10 bp bins: a 2 x 10 x 2 array
#' a <- gextract.matrix("dense_track", "sparse_track",
#'     intervals = intervs, iterator = 10,
#'     colnames = c("dense", "sparse")
#' )
#' a[, , "dense"]
#'
#' ## 32 bp bins counted from each start: a 2 x 3 matrix
#' gextract.matrix("dense_track",
#'     intervals = gintervals(c(1, 2), c(1005, 2017), c(1101, 2113)),
#'     iterator = 32
#' )
#'
#' ## a window that starts 25 bp before chr1: its first three bins are NaN
#' gextract.matrix("dense_track",
#'     intervals = data.frame(chrom = "chr1", start = -25, end = 75),
#'     iterator = 10, pad = TRUE
#' )
#'
#' ## a 200 kb x 100 kb region of a 2D track in 10 kb cells: a 20 x 10 matrix
#' gvtrack.create("rects_area", "rects_track", "area")
#' region <- gintervals.2d(1, 0, 200000, 1, 100000, 200000)
#' m <- gextract.matrix("rects_area", intervals = region, iterator = c(10000, 10000))
#' dim(m[1, , ])
#'
#' @inheritSection misha-NaN NaN values
#' @export gextract.matrix
gextract.matrix <- function(..., intervals = NULL, iterator = 1, colnames = NULL, pad = FALSE, band = NULL) {
    args <- as.list(substitute(list(...)))[-1L]
    if (is.null(intervals) && length(args) < 2 || !is.null(intervals) && length(args) < 1) {
        stop("Usage: gextract.matrix([expr]+, intervals, iterator = 1, colnames = NULL, pad = FALSE, band = NULL)", call. = FALSE)
    }
    if (!is.logical(pad) || length(pad) != 1 || is.na(pad)) {
        stop("pad must be TRUE or FALSE", call. = FALSE)
    }
    .gcheckroot()
    # gextract looks up the R variables of the expressions in the frame it is called from: it is
    # called from the caller's, not from this one, whose locals (width, iterator, ...) would
    # shadow them
    envir <- parent.frame()

    if (is.null(intervals)) {
        intervals <- eval.parent(args[[length(args)]])
        args <- args[-length(args)]
    }

    exprs <- c()
    for (track in args) {
        exprs <- c(exprs, do.call(.gexpr2str, list(track), envir = parent.frame()))
    }
    if (is.null(colnames)) {
        colnames <- exprs
    } else if (length(colnames) != length(exprs)) {
        stop("Number of column names must match the number of track expressions", call. = FALSE)
    }
    # the bins are made here, so they are not the rows that a 'row' table of edits numbers
    .gvtrack_edits_refuse_rows(exprs)

    if (is.character(intervals) && length(intervals) == 1) {
        intervals <- gintervals.load(intervals)
    }
    is_2d <- is.data.frame(intervals) && isTRUE(.gintervals.is2d(intervals))
    if (!is_2d && !(is.data.frame(intervals) && isTRUE(.gintervals.is1d(intervals)))) {
        stop("intervals must be 1D or 2D intervals", call. = FALSE)
    }
    if (!nrow(intervals)) {
        stop("intervals is empty", call. = FALSE)
    }
    if (is_2d) {
        if (pad) {
            stop("pad = TRUE supports 1D intervals only: cut 2D intervals at the chromosome ends", call. = FALSE)
        }
        return(.gextract_matrix_2d(exprs, intervals, iterator, colnames, band, envir))
    }
    if (!is.null(band)) {
        stop("band is supported with 2D intervals only", call. = FALSE)
    }
    if (!is.numeric(iterator) || length(iterator) != 1 || !is.finite(iterator) || iterator <= 0 || iterator != round(iterator)) {
        stop("iterator must be a positive integer bin size", call. = FALSE)
    }

    starts <- intervals$start
    if (any(starts != round(starts))) {
        stop("Interval coordinates must be whole numbers", call. = FALSE)
    }
    width <- intervals$end[1] - starts[1]
    if (!isTRUE(all(intervals$end - starts == width)) || width <= 0) {
        stop("All intervals must have the same positive width", call. = FALSE)
    }
    if (width %% iterator != 0) {
        stop(sprintf("iterator (%g) does not divide the width of the intervals (%g)", iterator, width), call. = FALSE)
    }
    # gextract's numeric iterator places bins at multiples of iterator on the
    # chromosome; they are the interval-relative bins only when every start is
    # on that grid
    relative <- any(starts %% iterator != 0)

    num_intervals <- nrow(intervals)
    num_bins <- width / iterator
    num_exprs <- length(exprs)
    res_size <- num_intervals * num_bins

    .gverify_memory("gextract.matrix", res_size * num_exprs, 8, "cells")
    res <- array(NaN, dim = c(num_intervals, num_bins, num_exprs))
    intervals <- intervals[, c("chrom", "start", "end")]
    # the intervals given to gextract and the row of the result of each
    result_rows <- seq_len(num_intervals)
    if (pad) {
        chroms <- .gchroms(as.character(intervals$chrom))
        genome <- get("ALLGENOME", envir = .misha)[[1]]
        lengths <- genome$end[match(chroms, as.character(genome$chrom))]
        # the bins wholly inside the chromosome: those after the first 'skip' ones, up to 'last'
        skip <- pmin(pmax(-(starts %/% iterator), 0), num_bins)
        last <- pmin(pmax((lengths - starts) %/% iterator, 0), num_bins)
        if (any(skip > 0 | last < num_bins)) {
            result_rows <- which(last > skip)
            intervals <- data.frame(
                chrom = chroms[result_rows],
                start = starts[result_rows] + skip[result_rows] * iterator,
                end = starts[result_rows] + last[result_rows] * iterator
            )
        }
    }
    # about 1e7 values per gextract call, within gmax.data.size rows. (Under a memory limit of the job the matrix
    # is filled first, so that what is left for the calls is known.)
    max_rows <- min(1e7 / num_exprs, .ggetOption("gmax.data.size", 1e7))
    if (.process_memory_limit() > 0) {
        max_rows <- min(max_rows, .gmax_rows(80 + 20 * num_exprs + if (relative) 100 else 0))
    }
    chunk_rows <- max(1, floor(max_rows / num_bins))

    for (first in seq(1, by = chunk_rows, length.out = ceiling(nrow(intervals) / chunk_rows))) {
        rows <- first:min(first + chunk_rows - 1, nrow(intervals))
        if (relative) {
            bins <- giterator.intervals(NULL, intervals[rows, ], iterator = iterator, interval_relative = TRUE)
            bin_rows <- bins$intervalID
            bins <- bins[, c("chrom", "start", "end")]
            # the bins are also the scope: as an iterator alone, overlapping bins
            # of different intervals are merged into one block, but each scope
            # interval gets its own row, with intervalID pointing into bins
            vals <- do.call(gextract, list(exprs, intervals = bins, iterator = bins), envir = envir)
            win <- result_rows[rows][bin_rows[vals$intervalID]]
            rm(bins, bin_rows)
        } else {
            vals <- do.call(gextract, list(exprs, intervals = intervals[rows, ], iterator = iterator), envir = envir)
            win <- result_rows[rows][vals$intervalID]
        }
        # rows of vals map to cells by interval and start, not by their order
        idx <- win + (vals$start - starts[win]) / iterator * num_intervals
        for (i in seq_len(num_exprs)) {
            res[idx + (i - 1) * res_size] <- vals[[3 + i]]
        }
        # free the chunk before the next call; left to R's own schedule, the
        # garbage of several chunks piles up next to the result
        rm(vals, idx, win)
        gc()
    }

    if (num_exprs == 1) {
        dim(res) <- c(num_intervals, num_bins)
    } else {
        dimnames(res) <- list(NULL, NULL, colnames)
    }
    res
}

# gextract.matrix() of 2D intervals. Each interval is cut into blocks of whole rows of cells (or of parts of a
# row when a row alone is too large), and a gextract call computes blocks of at most about chunk_cells cells that
# do not overlap: the intervals are first put into layers of disjoint ones, and a call takes the blocks of one
# layer. The iterator of a call is the cell size or, when the cells are not on gextract's grid, the cells
# themselves. A row gextract returns lies in one cell, found from its start1 and start2: a cell that the band
# cuts is returned with the coordinates of its part in the band.
.gextract_matrix_2d <- function(exprs, intervals, iterator, colnames, band, envir) {
    if (!is.numeric(iterator) || length(iterator) != 2 || !all(is.finite(iterator)) || any(iterator <= 0 | iterator != round(iterator))) {
        stop("iterator must be a pair of positive integers c(width, height) for 2D intervals", call. = FALSE)
    }
    w <- as.numeric(iterator[1])
    h <- as.numeric(iterator[2])
    starts1 <- as.numeric(intervals$start1)
    starts2 <- as.numeric(intervals$start2)
    if (any(starts1 != round(starts1)) || any(starts2 != round(starts2))) {
        stop("Interval coordinates must be whole numbers", call. = FALSE)
    }
    width <- intervals$end1[1] - starts1[1]
    height <- intervals$end2[1] - starts2[1]
    if (!isTRUE(all(intervals$end1 - starts1 == width & intervals$end2 - starts2 == height)) || width <= 0 || height <= 0) {
        stop("All intervals must have the same positive width and the same positive height", call. = FALSE)
    }
    if (width %% w != 0) {
        stop(sprintf("iterator (%g) does not divide the width of the intervals (%g)", w, width), call. = FALSE)
    }
    if (height %% h != 0) {
        stop(sprintf("iterator (%g) does not divide the height of the intervals (%g)", h, height), call. = FALSE)
    }
    # gextract's c(w, h) iterator places the cells at multiples of w and h
    relative <- any(starts1 %% w != 0 | starts2 %% h != 0)

    num_intervals <- nrow(intervals)
    n1 <- width / w
    n2 <- height / h
    num_exprs <- length(exprs)
    res_size <- num_intervals * n1 * n2
    .gverify_memory("gextract.matrix", res_size * num_exprs, 8, "cells")
    res <- array(NaN, dim = c(num_intervals, n1, n2, num_exprs))

    # a row of a 2D result, its coordinates and values, takes several hundred bytes at the peak
    chunk_cells <- max(1, floor(min(2e6 / (num_exprs + 1), .ggetOption("gmax.data.size", 1e7))))
    if (.process_memory_limit() > 0) {
        chunk_cells <- max(1, floor(min(chunk_cells, .gmax_rows(400 + 24 * num_exprs))))
    }
    # the blocks of an interval: rows of cells, or parts of one row
    block_cols <- min(n2, chunk_cells)
    block_rows <- max(1, min(n1, chunk_cells %/% block_cols))
    blocks <- expand.grid(col = seq(0, n2 - 1, by = block_cols), row = seq(0, n1 - 1, by = block_rows))
    per_call <- max(1, chunk_cells %/% (block_rows * block_cols))

    chroms1 <- .gchroms(as.character(intervals$chrom1))
    chroms2 <- .gchroms(as.character(intervals$chrom2))
    for (layer in split(seq_len(num_intervals), .gintervals_2d_layers(chroms1, starts1, chroms2, starts2, width, height))) {
        num_blocks <- length(layer) * nrow(blocks)
        for (first in seq(1, num_blocks, by = per_call)) {
            b <- first:min(first + per_call - 1, num_blocks) - 1
            win <- layer[b %/% nrow(blocks) + 1]
            b <- b %% nrow(blocks) + 1
            scope <- data.frame(
                chrom1 = chroms1[win],
                start1 = starts1[win] + blocks$row[b] * w,
                end1 = starts1[win] + pmin(blocks$row[b] + block_rows, n1) * w,
                chrom2 = chroms2[win],
                start2 = starts2[win] + blocks$col[b] * h,
                end2 = starts2[win] + pmin(blocks$col[b] + block_cols, n2) * h
            )
            vals <- do.call(gextract, list(
                exprs,
                intervals = scope, iterator = if (relative) .gintervals_2d_cells(scope, w, h) else c(w, h),
                band = band, colnames = paste0("v", seq_len(num_exprs))
            ), envir = envir)
            if (is.null(vals)) {
                next
            }
            win <- win[vals$intervalID]
            idx <- win + ((vals$start1 - starts1[win]) %/% w + (vals$start2 - starts2[win]) %/% h * n1) * num_intervals
            for (i in seq_len(num_exprs)) {
                res[idx + (i - 1) * res_size] <- vals[[6 + i]]
            }
            rm(vals, idx, win, scope)
            gc()
        }
    }

    if (num_exprs == 1) {
        dim(res) <- c(num_intervals, n1, n2)
    } else {
        dimnames(res) <- list(NULL, NULL, NULL, colnames)
    }
    res
}

# For 2D intervals that are all width x height, a number for each such that intervals of one number are
# disjoint; one number for all of them when they are disjoint. An interval falls in a tile of the grid of width
# x height tiles of its chromosome pair and can meet only intervals of the same tile, which it does meet, and of
# the 8 around it. The number is set by the parity of the tile's column and row and by the rank of the interval
# among those of its tile, so two intervals of one number are two tiles or more apart in one of the coordinates.
.gintervals_2d_layers <- function(chroms1, starts1, chroms2, starts2, width, height) {
    tile1 <- starts1 %/% width
    tile2 <- starts2 %/% height
    pair <- match(chroms1, unique(chroms1)) + match(chroms2, unique(chroms2)) * (length(unique(chroms1)) + 1)
    key <- function(d1 = 0, d2 = 0) sprintf("%.0f %.0f %.0f", pair, tile1 + d1, tile2 + d2)
    tile <- key()
    if (!anyDuplicated(tile)) {
        meets <- function(d1, d2) {
            other <- match(key(d1, d2), tile)
            any(abs(starts1[other] - starts1) < width & abs(starts2[other] - starts2) < height, na.rm = TRUE)
        }
        if (!meets(1, 0) && !meets(0, 1) && !meets(1, 1) && !meets(1, -1)) {
            return(rep(0, length(tile)))
        }
    }
    rank <- stats::ave(seq_along(tile), tile, FUN = seq_along) - 1
    rank * 4 + (tile1 %% 2) * 2 + tile2 %% 2
}

# The w x h cells of 2D intervals, each a whole number of cells from its corner, as 2D intervals
.gintervals_2d_cells <- function(intervals, w, h) {
    n1 <- (intervals$end1 - intervals$start1) / w
    n2 <- (intervals$end2 - intervals$start2) / h
    row <- rep(seq_len(nrow(intervals)), n1 * n2)
    cell <- sequence(n1 * n2) - 1
    start1 <- intervals$start1[row] + cell %/% n2[row] * w
    start2 <- intervals$start2[row] + cell %% n2[row] * h
    data.frame(
        chrom1 = intervals$chrom1[row], start1 = start1, end1 = start1 + w,
        chrom2 = intervals$chrom2[row], start2 = start2, end2 = start2 + h
    )
}


#' Calculates quantiles of a track expression
#'
#' Calculates the quantiles of a track expression for the given percentiles.
#'
#' This function calculates the quantiles for the given percentiles.
#'
#' Values are kept with float precision (about 7 significant digits), so the
#' quantiles of values with more significant digits are rounded.
#'
#' The quantiles are exact while the values that are not NaN number at most
#' 'getOption("gmax.data.size")', with multitasking or without. Beyond that they
#' are computed from a random sample of that many values, except a quantile that
#' falls among the 'getOption("gquantile.edge.data.size")' lowest or highest
#' values, which is exact. A warning is generated when a quantile is
#' approximate. Call \code{set.seed()} before this function to make the sample
#' reproducible.
#'
#' With multitasking each process holds up to 'gmax.data.size' values. Where the
#' scope may have more values than fit in half the RAM (at most
#' 'gmax.mem.usage'), a process holds at most its share of that, or of
#' 'gmax.data.size' if that is more and the machine can allocate it, and samples
#' beyond it. Under a memory limit
#' of the session (a batch job, a container) the values are held in what
#' 'gmax.mem.usage' leaves, in one process where they fit in one only, and
#' sampled beyond it, also below 'gmax.data.size'. An approximate
#' quantile depends on the number of processes, and so on the number of CPU
#' cores: switch off multitasking for identical results on any machine.
#'
#' @param expr track expression
#' @param percentiles an array of percentiles of quantiles in [0, 1] range
#' @param intervals genomic scope for which the function is applied
#' @param iterator track expression iterator. If 'NULL' iterator is determined
#' implicitly based on track expression.
#' @param band track expression band. If 'NULL' no band is used.
#' @return An array that represent quantiles.
#' @seealso \code{\link{gbins.quantiles}}, \code{\link{gintervals.quantiles}},
#' \code{\link{gdist}}
#' @keywords ~quantiles ~percentiles
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gquantiles("dense_track", c(0.1, 0.6, 0.8), gintervals(c(1, 2)))
#'
#' @export gquantiles

#' @inheritSection misha-NaN NaN values
gquantiles <- function(expr = NULL, percentiles = 0.5, intervals = get("ALLGENOME", envir = .misha), iterator = NULL, band = NULL) {
    if (is.null(substitute(expr))) {
        stop("Usage: gquantiles(expr, percentiles = 0.5, intervals = .misha$ALLGENOME, iterator = NULL, band = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))

    exprstr <- do.call(.gexpr2str, list(substitute(expr)), envir = parent.frame())
    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())
    # (the deferred 2D part of the whole-genome scope: built for a 2D computation only)
    intervals <- .gscope_lazy_2d(intervals)

    if (.ggetOption("gmultitasking")) {
        res <- .gcall("gquantiles_multitask", intervals, exprstr, percentiles, .iterator, band, .misha_env())
    } else {
        res <- .gcall("C_gquantiles", intervals, exprstr, percentiles, .iterator, band, .misha_env())
    }
    res
}


#' Calculates summary statistics of track expression
#'
#' Calculates summary statistics of track expression.
#'
#' This function returns summary statistics of a track expression: total number
#' of bins, total number of bins whose value is NaN, min, max, sum, mean and
#' standard deviation of the values.
#'
#' @param expr track expression
#' @param intervals genomic scope for which the function is applied
#' @param iterator track expression iterator. If 'NULL' iterator is determined
#' implicitly based on track expression.
#' @param band track expression band. If 'NULL' no band is used.
#' @return An array that represents summary statistics.
#' @seealso \code{\link{gintervals.summary}}, \code{\link{gbins.summary}}
#' @keywords ~summary ~statistics
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gsummary("rects_track")
#'
#' @inheritSection misha-NaN NaN values
#' @export gsummary
gsummary <- function(expr = NULL, intervals = NULL, iterator = NULL, band = NULL) {
    if (is.null(substitute(expr))) {
        stop("Usage: gsummary(expr, intervals = .misha$ALLGENOME, iterator = NULL, band = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))

    if (is.null(intervals)) {
        intervals <- get("ALLGENOME", envir = .misha)
    }

    exprstr <- do.call(.gexpr2str, list(substitute(expr)), envir = parent.frame())
    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())
    # (the deferred 2D part of the whole-genome scope: built for a 2D computation only)
    intervals <- .gscope_lazy_2d(intervals)

    if (.ggetOption("gmultitasking")) {
        res <- .gcall("gtracksummary_multitask", exprstr, intervals, .iterator, band, .misha_env())
    } else {
        res <- .gcall("gtracksummary", exprstr, intervals, .iterator, band, .misha_env())
    }
    res
}

#' Calculates correlation between track expressions
#'
#' Calculates correlation between track expressions over iterator bins
#' inside the supplied genomic scope. Expressions are processed in pairs:
#' (expr1, expr2), (expr3, expr4), etc. Only bins where both expressions are
#' not NaN are used.
#'
#' @param expr1 first track expression
#' @param expr2 second track expression
#' @param ... additional track expressions, supplied as pairs (expr3, expr4, ...)
#' @param intervals genomic scope for which the function is applied
#' @param iterator track expression iterator. If 'NULL' the iterator is
#' determined implicitly. When all the expressions of the call together imply
#' one iterator, every pair is computed over it in one scan, so a pair whose
#' two expressions imply no iterator of their own (such as two sequence virtual
#' tracks) is computed over the iterator the other expressions imply.
#' Otherwise, when the expressions are one-dimensional, each pair gets the
#' iterator its own two expressions imply, so different pairs may use tracks of
#' different bin sizes or formats; a pair whose two expressions do not imply an
#' iterator then raises an error. A call with a 2D track, a 2D scope or a band
#' uses one iterator for all the pairs, as before.
#' @param band track expression band. If 'NULL' no band is used.
#' @param method correlation method to use. One of 'pearson' (default),
#' 'spearman' (approximate, memory-efficient), or 'spearman.exact' (exact,
#' requires O(n) memory where n is number of non-NaN pairs).
#' @param details if 'TRUE' returns summary statistics for each pair, otherwise
#' returns correlations only. For Pearson, includes n, n.na, mean1, mean2, sd1,
#' sd2, cov, cor. For Spearman methods, includes n, n.na, cor.
#' @param names optional names for the pairs. If supplied, length must match the
#' number of pairs.
#' @return If 'details' is 'FALSE', a numeric vector of correlations. If
#' 'details' is 'TRUE', a data frame with summary statistics for each pair.
#' @seealso \code{\link{gextract}}, \code{\link{gscreen}}, \code{\link{gsummary}}
#' @examples
#' \dontshow{
#' old <- options(gmax.processes = 2, gmultitasking = FALSE, gmax.data.size = 1e5)
#' }
#'
#' gdb.init_examples()
#' gcor("dense_track", "sparse_track", intervals = gintervals(1, 0, 10000), iterator = 1000)
#'
#' # Spearman correlation (approximate, memory-efficient)
#' gcor("dense_track", "sparse_track",
#'     intervals = gintervals(1, 0, 10000),
#'     iterator = 1000, method = "spearman"
#' )
#'
#' # Exact Spearman correlation
#' gcor("dense_track", "sparse_track",
#'     intervals = gintervals(1, 0, 10000),
#'     iterator = 1000, method = "spearman.exact"
#' )
#'
#' \dontshow{
#' options(old)
#' }
#'
#' @export gcor
gcor <- function(expr1 = NULL, expr2 = NULL, ..., intervals = NULL, iterator = NULL, band = NULL, method = c("pearson", "spearman", "spearman.exact"), details = FALSE, names = NULL) {
    if (is.null(substitute(expr1)) || is.null(substitute(expr2))) {
        stop("Usage: gcor(expr1, expr2, ..., intervals = .misha$ALLGENOME, iterator = NULL, band = NULL, method = 'pearson', details = FALSE, names = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))

    eval_env <- parent.frame()
    args <- c(list(substitute(expr1)), list(substitute(expr2)), as.list(substitute(list(...)))[-1L])

    is_intervals_candidate <- function(x) {
        if (is.data.frame(x)) {
            return(.gintervals.is1d(x) || .gintervals.is2d(x))
        }
        # the whole-genome scope: list(1D, 2D)
        if (is.list(x) && length(x) == 2 && is.data.frame(x[[1]])) {
            return(.gintervals.is1d(x[[1]]))
        }
        if (is.character(x) && length(x) == 1) {
            gintervs <- get("GINTERVS", envir = .misha)
            if (x %in% gintervs) {
                return(TRUE)
            }
            if (.gintervals.is_bigset(x, FALSE)) {
                return(TRUE)
            }
        }
        FALSE
    }

    # Check for positional intervals (last argument) before defaulting to ALLGENOME
    if (is.null(intervals) && length(args) %% 2 != 0) {
        intervals_candidate <- rescue_ALLGENOME(eval(args[[length(args)]], eval_env), args[[length(args)]])
        if (is_intervals_candidate(intervals_candidate)) {
            intervals <- intervals_candidate
            args <- args[-length(args)]
        } else {
            stop("gcor expects an even number of track expressions (pairs).", call. = FALSE)
        }
    }

    if (length(args) %% 2 != 0) {
        stop("gcor expects an even number of track expressions (pairs).", call. = FALSE)
    }

    # Default to ALLGENOME after positional intervals check
    if (is.null(intervals)) {
        intervals <- get("ALLGENOME", envir = .misha)
    }

    exprs <- vapply(args, function(arg) {
        do.call(.gexpr2str, list(arg), envir = eval_env)
    }, character(1))
    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = eval_env)
    # (the deferred 2D part of the whole-genome scope: built for a 2D computation only)
    intervals <- .gscope_lazy_2d(intervals)
    num_pairs <- length(exprs) / 2

    if (!is.null(names) && length(names) != num_pairs) {
        stop("names length must match the number of expression pairs.", call. = FALSE)
    }

    method <- match.arg(method)

    cor_fn <- switch(method,
        pearson = "gtrackcor",
        spearman = "gtrackcor_spearman",
        spearman.exact = "gtrackcor_spearman_exact"
    )
    if (.ggetOption("gmultitasking")) {
        cor_fn <- paste0(cor_fn, "_multitask")
    }
    run_cor <- function(pair_exprs) {
        res <- .gcall(cor_fn, pair_exprs, intervals, .iterator, band, .misha_env())
        if (is.null(dim(res))) matrix(res, nrow = 1, dimnames = list(NULL, names(res))) else res
    }

    # Without an iterator each pair of 1D expressions gets the iterator its own two expressions
    # imply. Pairs that imply the same iterator are scanned together, and when all of them do that
    # is one scan over all the expressions. A call with a band, a 2D track, a virtual track with a
    # dimension projection (which expects 2D iterators) or a 2D scope is one scan over the iterator
    # all its expressions imply.
    pair_groups <- list(seq_len(num_pairs))
    if (is.null(.iterator) && is.null(band) && num_pairs > 1) {
        shared <- tryCatch(.gcall("gcor_implicit_iterator", exprs, intervals, .misha_env()), error = function(e) NULL)
        is_2d <- is.null(shared) && (isTRUE(tryCatch(.gcall("gcor_is_2d", exprs, intervals, .misha_env()), error = function(e) FALSE)) ||
            .gcor_has_dim_projection(exprs))
        if (is.null(shared) && !is_2d) {
            pair_iterators <- vapply(seq_len(num_pairs), function(i) {
                it <- .gcall("gcor_implicit_iterator", exprs[c(2 * i - 1, 2 * i)], intervals, .misha_env())
                paste(class(it), it)
            }, character(1))
            pair_groups <- unname(split(seq_len(num_pairs), factor(pair_iterators, levels = unique(pair_iterators))))
        }
    }

    if (length(pair_groups) == 1) {
        stats_matrix <- run_cor(exprs)
    } else {
        group_stats <- lapply(pair_groups, function(pairs) {
            run_cor(exprs[as.vector(rbind(2 * pairs - 1, 2 * pairs))])
        })
        stats_matrix <- do.call(rbind, group_stats)[order(unlist(pair_groups)), , drop = FALSE]
    }

    pair_names <- if (is.null(names)) {
        paste(exprs[seq(1, length(exprs), by = 2)], exprs[seq(2, length(exprs), by = 2)], sep = "~")
    } else {
        names
    }

    if (isTRUE(details)) {
        stats_df <- as.data.frame(stats_matrix, stringsAsFactors = FALSE)
        rownames(stats_df) <- pair_names
        return(stats_df)
    }

    cor_vals <- stats_matrix[, "cor"]
    names(cor_vals) <- pair_names
    cor_vals
}
