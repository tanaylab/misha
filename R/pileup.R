#' Sum cis contacts on a grid centered on each anchor
#'
#' Reads each cis chromosome pair of each POINTS track once and adds every
#' point to every anchor window that holds both of its coordinates. The result
#' equals extracting one rectangle per anchor and cell with a
#' \code{weighted.sum} virtual track, without building those rectangles.
#'
#' Each anchor's grid has \code{n = 2 * radius / binsize + 1} bins per axis,
#' the anchor's center in the middle bin: bin \code{k} (0-based) covers
#' \code{[center - radius - binsize \%/\% 2 + k * binsize, ... + binsize)} on
#' both axes. Bins stay on this grid at chromosome ends; nothing lies outside
#' the genome. A point \code{(x, y)} goes to the cell of the bins holding
#' \code{x} (first axis) and \code{y} (second axis). Empty cells, missing
#' chromosome pairs and NaN values contribute 0. Duplicated and overlapping
#' anchors each get all their points.
#'
#' @param tracks Names of physical 2D POINTS tracks, one output group each, or
#'   a named list of character vectors: the tracks of an element are summed
#'   into one group (replicates).
#' @param anchors 1D intervals (or the name of an intervals set). The center of
#'   an anchor is \code{start + (end - start) \%/\% 2}; without an \code{end}
#'   column, \code{start}. Strand is ignored.
#' @param binsize Bin width, bp.
#' @param radius Distance from the center to the outermost bin centers, bp; a
#'   multiple of \code{binsize}.
#' @param triangle \code{"upper"}: the cells \code{i <= j} only (no mirroring;
#'   a diagonal cell counts points of both orientations). \code{"full"}: all
#'   cells.
#' @param reduce \code{"none"}: one map per anchor. \code{"sum"}: the sum over
#'   the anchors.
#'
#' Chromosomes are split across up to \code{getOption("gmax.processes")}
#' worker processes when \code{gmultitasking} is on.
#'
#' @return A numeric array \code{[anchor, cell, group]} in the order of
#'   \code{anchors} and \code{tracks}, or a matrix \code{[cell, group]} with
#'   \code{reduce = "sum"}. Upper cells are ordered by \code{i}, then \code{j}
#'   (row-major upper triangle); full cells row-major. Attribute \code{"cells"}:
#'   a data frame with the 1-based bins \code{i} and \code{j} of each cell. The
#'   default upper triangle has 1891 cells.
#'
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' contacts <- tempfile()
#' write.table(data.frame(
#'     chrom1 = "chr1", start1 = c(100200, 99100, 150300), end1 = c(100201, 99101, 150301),
#'     chrom2 = "chr1", start2 = c(101500, 100700, 150400), end2 = c(101501, 100701, 150401),
#'     value = c(1, 2, 5)
#' ), contacts, sep = "\t", quote = FALSE, row.names = FALSE)
#' gtrack.2d.import("example_contacts", "", contacts)
#' anchors <- gintervals(1, c(100000, 150000), c(100001, 150001))
#' p <- gpileup("example_contacts", anchors, binsize = 1000, radius = 2000)
#' dim(p)
#' head(attr(p, "cells"))
#' gtrack.rm("example_contacts", force = TRUE)
#'
#' @seealso \code{\link{gextract}}, \code{\link{gvtrack.create}}
#' @keywords ~pileup ~contacts ~2D
#' @export
gpileup <- function(tracks, anchors, binsize = 5000, radius = 150000,
                    triangle = c("upper", "full"), reduce = c("none", "sum")) {
    .gcheckroot()
    triangle <- match.arg(triangle)
    reduce <- match.arg(reduce)
    if (is.list(tracks)) {
        if (!length(tracks) || is.null(names(tracks)) || any(names(tracks) == "")) {
            stop("tracks must be a character vector or a named list of character vectors", call. = FALSE)
        }
        groups <- tracks
    } else {
        groups <- as.list(tracks)
        names(groups) <- tracks
    }
    if (!length(groups) || any(!vapply(groups, function(x) is.character(x) && length(x) > 0 && !anyNA(x), logical(1)))) {
        stop("tracks must be a character vector or a named list of character vectors", call. = FALSE)
    }
    for (x in list(binsize = binsize, radius = radius)) {
        if (!is.numeric(x) || length(x) != 1 || is.na(x) || x != round(x) || x < 0) {
            stop("binsize and radius must be nonnegative whole numbers", call. = FALSE)
        }
    }
    if (binsize < 1 || radius %% binsize) {
        stop("binsize must be positive and radius a multiple of binsize", call. = FALSE)
    }
    if (is.character(anchors)) {
        anchors <- gintervals.load(anchors)
    }
    if (!is.data.frame(anchors) || !all(c("chrom", "start") %in% names(anchors))) {
        stop("anchors must be 1D intervals with chrom and start", call. = FALSE)
    }
    center <- as.numeric(anchors$start)
    if (!is.null(anchors$end)) {
        end <- as.numeric(anchors$end)
        if (any(is.na(end) | end <= center)) {
            stop("anchor intervals must have positive length", call. = FALSE)
        }
        center <- center + (end - center) %/% 2
    }
    side <- 2 * radius / binsize + 1
    cells <- if (triangle == "upper") {
        data.frame(i = rep(seq_len(side), side:1), j = unlist(lapply(seq_len(side), function(i) i:side)))
    } else {
        data.frame(i = rep(seq_len(side), each = side), j = rep(seq_len(side), side))
    }
    groups <- lapply(groups, as.character)
    chroms <- as.character(anchors$chrom)
    # checked here, before the chromosomes are split across workers, so that an error names the
    # row of anchors
    chroms <- as.character(.gchroms(chroms))
    sizes <- gintervals.all()
    lim <- sizes$end[match(chroms, as.character(sizes$chrom))]
    bad <- which(is.na(center) | center < 0 | center >= lim | center != floor(center))
    if (length(bad)) {
        stop(sprintf("Anchor %d is outside its chromosome", bad[1]), call. = FALSE)
    }
    pile <- function(rows) {
        .gcall(
            "C_gpileup", groups, chroms[rows], center[rows],
            as.numeric(binsize), as.numeric(radius), triangle == "upper", reduce == "sum", .misha_env()
        )
    }
    by_chrom <- split(seq_along(chroms), chroms)
    n_workers <- min(length(by_chrom), as.integer(.ggetOption("gmax.processes")))
    parallel <- .Platform$OS.type == "unix" && isTRUE(.ggetOption("gmultitasking")) && !is.na(n_workers) && n_workers >= 2
    if (.process_memory_limit() > 0) {
        # In several processes each hands over its part, serialized, and the parts are then put together. What
        # fits in one process only is computed in one.
        num_cells <- as.numeric(nrow(cells)) * length(groups) * (if (reduce == "sum") 1 else length(chroms))
        copies <- if (reduce == "sum") length(by_chrom) + 2 else 3
        parallel <- parallel && num_cells <= .gmax_rows(8 * copies)
        .gverify_memory("gpileup", num_cells, 8, "cells")
    }
    if (!parallel) {
        res <- pile(seq_along(chroms))
    } else {
        res <- .gpileup_parallel(pile, by_chrom, n_workers, length(chroms), reduce == "sum")
    }
    if (reduce == "sum") {
        dimnames(res) <- list(NULL, names(groups))
    } else {
        dimnames(res) <- list(NULL, NULL, names(groups))
    }
    attr(res, "cells") <- cells
    res
}

# One forked job per chromosome, the largest chromosomes first; the slices are
# put back in anchor order, or added up for reduce = "sum".
.gpileup_parallel <- function(pile, by_chrom, n_workers, n, pooled) {
    sizes <- gintervals.all()
    size <- sizes$end[match(names(by_chrom), sizes$chrom)]
    by_chrom <- by_chrom[order(-size)]
    out <- parallel::mclapply(by_chrom, function(rows) {
        options(gmultitasking = FALSE)
        pile(rows)
    }, mc.cores = n_workers, mc.preschedule = FALSE)
    for (k in seq_along(out)) {
        if (inherits(out[[k]], "try-error")) {
            stop(conditionMessage(attr(out[[k]], "condition")), call. = FALSE)
        }
        if (!is.numeric(out[[k]])) {
            stop(sprintf("gpileup: the worker for %s ended without a result (killed, e.g. by the out-of-memory killer, or crashed)", names(by_chrom)[k]), call. = FALSE)
        }
    }
    if (pooled) {
        return(Reduce(`+`, out))
    }
    d <- dim(out[[1]])
    res <- array(0, c(n, d[2], d[3]))
    for (k in seq_along(out)) {
        res[by_chrom[[k]], , ] <- out[[k]]
    }
    res
}
