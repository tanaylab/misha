# Builders of sequence edit tables: one edit per interval, for edits= of gvtrack.create.

# Columns of an edits table; an intervals data frame with one of these names cannot carry it.
.gseq_edit_columns <- c("row", "op", "seq", "k", "seed", "chrom_src", "start_src", "end_src", "strand_src")

# Checks the intervals and the rows of an edit builder and returns the rows (NULL without row=).
.gseq_edit_check <- function(fn, intervals, row) {
    if (!is.data.frame(intervals)) {
        stop(sprintf("%s: intervals must be a data frame", fn), call. = FALSE)
    }
    missing <- setdiff(c("chrom", "start", "end"), colnames(intervals))
    if (length(missing)) {
        stop(sprintf(
            "%s: intervals need the columns chrom, start and end (missing: %s)",
            fn, paste(missing, collapse = ", ")
        ), call. = FALSE)
    }
    clash <- intersect(colnames(intervals), .gseq_edit_columns)
    if (length(clash)) {
        stop(sprintf(
            "%s: intervals have columns named like columns of an edits table (%s); rename them",
            fn, paste(clash, collapse = ", ")
        ), call. = FALSE)
    }
    for (col in c("start", "end")) {
        x <- intervals[[col]]
        if (!is.numeric(x) || any(x != floor(x), na.rm = TRUE)) {
            stop(sprintf("%s: start and end must be whole numbers", fn), call. = FALSE)
        }
    }
    if (is.null(row)) {
        return(NULL)
    }
    n <- nrow(intervals)
    if (!is.numeric(row) || !is.null(dim(row)) || (length(row) != 1 && length(row) != n)) {
        stop(sprintf("%s: %d rows for %d intervals", fn, length(row), n), call. = FALSE)
    }
    if (anyNA(row) || any(row < 1) || any(row != floor(row))) {
        stop(sprintf("%s: rows must be whole numbers of at least 1", fn), call. = FALSE)
    }
    rep_len(as.integer(row), n)
}

# The table a builder returns: chrom (or row), start, end, then the edit columns, then the other
# columns of the intervals.
.gseq_edit_table <- function(intervals, row, start, end, cols) {
    n <- nrow(intervals)
    by <- if (is.null(row)) list(chrom = as.character(intervals$chrom)) else list(row = row)
    edit <- c(by, list(start = rep_len(as.numeric(start), n), end = rep_len(as.numeric(end), n)), cols)
    edit <- lapply(edit, function(x) rep_len(x, n))
    out <- as.data.frame(edit, stringsAsFactors = FALSE)
    carried <- setdiff(colnames(intervals), c("chrom", "start", "end"))
    if (length(carried)) {
        out <- cbind(out, intervals[, carried, drop = FALSE])
    }
    rownames(out) <- NULL
    out
}

.gseq_edit_seqs <- function(fn, seqs, n) {
    if (!is.character(seqs) || anyNA(seqs)) {
        stop(sprintf("%s: seqs must be a character vector without NA", fn), call. = FALSE)
    }
    if (length(seqs) == 1) {
        return(rep(seqs, n))
    }
    if (length(seqs) != n) {
        stop(sprintf("%s: %d sequences for %d edits", fn, length(seqs), n), call. = FALSE)
    }
    unname(seqs)
}

#' Sequence edits from intervals
#'
#' Make tables of sequence edits, one edit per interval, for the \code{edits}
#' argument of \code{\link{gvtrack.create}}: write a sequence over an interval
#' (\code{gseq.edit.implant}), insert one before it (\code{gseq.edit.insert}),
#' delete it (\code{gseq.edit.delete}), replace it by a copy of another
#' interval (\code{gseq.edit.transplant}), reverse complement it
#' (\code{gseq.edit.revcomp}) or shuffle it keeping its k-mer counts
#' (\code{gseq.edit.shuffle}). The functions only build the table; the edits
#' are applied by the virtual track.
#'
#' The result addresses each edit by chromosome (a \code{chrom} column): the edit
#' applies wherever the edited interval falls. With \code{row}, it addresses the
#' edits by output row instead (a \code{row} column in place of \code{chrom}):
#' \code{row} is the 1-based row of the iterator intervals of a query that the
#' edit applies to, and \code{start} and \code{end} stay chromosome coordinates.
#' Rows are 1-based as \code{intervalID} is; PyMisha's \code{row} is 0-based.
#'
#' \code{gseq.edit.implant} writes each sequence over its interval, whose length
#' must be the length of the sequence; the length of the window does not change.
#' \code{gseq.edit.insert} inserts each sequence before the \code{start} of its
#' interval (the \code{end} is not used and is set to \code{start}).
#' \code{gseq.edit.delete} deletes each interval. \code{gseq.edit.transplant}
#' replaces each interval by a copy of a \code{source} interval of the current
#' genome; a source on the minus strand (\code{strand} -1 or "-") is copied
#' reverse complemented, and a source of another length than the interval
#' changes the length. \code{gseq.edit.revcomp} reverse complements each
#' interval in place. \code{gseq.edit.shuffle} records a shuffle of each
#' interval that keeps its k-mer counts: \code{k = 1} permutes the bases,
#' \code{k = 2} keeps the dinucleotide counts. The shuffle itself is drawn when
#' the edit is applied, with \code{\link{gseq.shuffle}}.
#'
#' Sequences are written and inserted on the plus strand: a \code{strand} column
#' of \code{intervals} is carried to the result and not interpreted. To write a
#' motif in the orientation of each site, give \code{seqs} so, e.g.
#' \code{ifelse(sites$strand == -1, grevcomp(motif), motif)}.
#'
#' Join edits of different kinds with \code{dplyr::bind_rows} (which fills the
#' columns one kind lacks with \code{NA}).
#'
#' @param intervals intervals (\code{chrom}, \code{start}, \code{end}), one edit
#'   per interval. Their other columns are copied to the result; a column named
#'   like a column of an edits table (\code{row}, \code{op}, \code{seq}, \code{k},
#'   \code{seed}, \code{chrom_src}, \code{start_src}, \code{end_src},
#'   \code{strand_src}) is an error.
#' @param seqs the sequences, one per interval, or one for all.
#' @param source intervals to copy (\code{chrom}, \code{start}, \code{end} and
#'   an optional \code{strand}), one per interval, or one for all.
#' @param k length of the k-mers whose counts the shuffle keeps.
#' @param seed a whole number from 0 to 2^53 - 1 seeding the shuffles of this call,
#'   or \code{NULL}: the table then has \code{seed} -1 and the virtual track
#'   draws its own seed.
#' @param row \code{NULL}, or the 1-based output row of each edit (one number
#'   for all, or one per interval).
#'
#' @return A data frame with one edit per row: \code{chrom} (or \code{row}),
#'   \code{start}, \code{end}, \code{op}, the columns of the edit kind and the
#'   other columns of \code{intervals}. \code{op} is "seq" for implant, insert
#'   and delete (with a \code{seq} column, empty for a deletion), "copy" for
#'   transplant (with \code{chrom_src}, \code{start_src}, \code{end_src} and
#'   \code{strand_src}, 1 or -1), "revcomp" for revcomp (no other column), and
#'   "shuffle" for shuffle (with \code{k} and \code{seed}).
#'
#' @seealso \code{\link{gvtrack.create}}, \code{\link{gintervals.repeat}} for
#'   several edited copies of each interval, \code{\link{gseq.shuffle}},
#'   \code{\link{ggenome.implant}} and \code{\link{ggenome.transplant}}, which
#'   write the edits into a genome FASTA.
#'
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gseq.edit.implant(gintervals(1, c(100, 250), c(107, 257)), "TGACTCA")
#' gseq.edit.insert(gintervals(1, 120, 130), "ACGT")
#' gseq.edit.delete(gintervals(1, c(100, 300), c(110, 320)))
#' gseq.edit.transplant(gintervals(1, 100, 120), gintervals(2, 5000, 5020))
#' gseq.edit.revcomp(gintervals(1, 100, 120))
#' gseq.edit.shuffle(gintervals(1, c(100, 300), c(120, 320)), k = 2, seed = 60427)
#'
#' # by output row: edits of the rows of a library of repeated intervals
#' lib <- gintervals.repeat(gintervals(1, c(1000, 5000), c(1200, 5200)), 3)
#' gseq.edit.shuffle(
#'     transform(lib, start = start + 50, end = start + 70),
#'     seed = 60427, row = seq_len(nrow(lib))
#' )
#'
#' @name gseq.edit
NULL

#' @rdname gseq.edit
#' @export
gseq.edit.implant <- function(intervals, seqs, row = NULL) {
    fn <- "gseq.edit.implant"
    row <- .gseq_edit_check(fn, intervals, row)
    seqs <- .gseq_edit_seqs(fn, seqs, nrow(intervals))
    start <- as.numeric(intervals$start)
    if (any(nchar(seqs) != as.numeric(intervals$end) - start)) {
        stop(sprintf("%s: every sequence must have the length of its interval", fn), call. = FALSE)
    }
    .gseq_edit_table(intervals, row, start, start + nchar(seqs), list(op = "seq", seq = seqs))
}

#' @rdname gseq.edit
#' @export
gseq.edit.insert <- function(intervals, seqs, row = NULL) {
    fn <- "gseq.edit.insert"
    row <- .gseq_edit_check(fn, intervals, row)
    seqs <- .gseq_edit_seqs(fn, seqs, nrow(intervals))
    .gseq_edit_table(intervals, row, intervals$start, intervals$start, list(op = "seq", seq = seqs))
}

#' @rdname gseq.edit
#' @export
gseq.edit.delete <- function(intervals, row = NULL) {
    row <- .gseq_edit_check("gseq.edit.delete", intervals, row)
    .gseq_edit_table(intervals, row, intervals$start, intervals$end, list(op = "seq", seq = ""))
}

#' @rdname gseq.edit
#' @export
gseq.edit.transplant <- function(intervals, source, row = NULL) {
    fn <- "gseq.edit.transplant"
    row <- .gseq_edit_check(fn, intervals, row)
    if (!is.data.frame(source) || !all(c("chrom", "start", "end") %in% colnames(source))) {
        stop(sprintf("%s: source must be intervals (chrom, start, end) to copy", fn), call. = FALSE)
    }
    n <- nrow(intervals)
    if (!nrow(source) %in% c(1, n)) {
        stop(sprintf("%s: %d source intervals for %d edits", fn, nrow(source), n), call. = FALSE)
    }
    pick <- if (nrow(source) == 1) rep(1L, n) else seq_len(n)
    strand <- ifelse(.gonehot_minus(source[["strand"]], nrow(source)), -1L, 1L)
    .gseq_edit_table(intervals, row, intervals$start, intervals$end, list(
        op = "copy",
        chrom_src = as.character(source$chrom)[pick],
        start_src = as.numeric(source$start)[pick],
        end_src = as.numeric(source$end)[pick],
        strand_src = strand[pick]
    ))
}

#' @rdname gseq.edit
#' @export
gseq.edit.revcomp <- function(intervals, row = NULL) {
    row <- .gseq_edit_check("gseq.edit.revcomp", intervals, row)
    .gseq_edit_table(intervals, row, intervals$start, intervals$end, list(op = "revcomp"))
}

#' @rdname gseq.edit
#' @export
gseq.edit.shuffle <- function(intervals, k = 2, seed = NULL, row = NULL) {
    fn <- "gseq.edit.shuffle"
    # the limits of the edits table (.gvtrack_edits_table) and of gseq.shuffle
    if (!is.numeric(k) || length(k) != 1 || !.gvtrack_edits_shuffle_k_ok(k)) {
        stop(sprintf("%s: k must be a whole number between 1 and 32", fn), call. = FALSE)
    }
    if (is.null(seed)) {
        seed <- -1
    } else if (!is.numeric(seed) || length(seed) != 1 || !.gvtrack_edits_shuffle_seed_ok(seed) || seed < 0) {
        stop(sprintf("%s: seed must be a whole number from 0 to 2^53 - 1, or NULL", fn), call. = FALSE)
    }
    row <- .gseq_edit_check(fn, intervals, row)
    .gseq_edit_table(intervals, row, intervals$start, intervals$end, list(
        op = "shuffle", k = as.integer(k), seed = as.numeric(seed)
    ))
}

#' Repeat each interval a number of times
#'
#' Repeats each interval \code{n} times. The copies of an interval are
#' consecutive rows, in the order of \code{intervals}. This makes the rows of a
#' library: several variants of every interval, each on a row of its own, as the
#' iterator of a query and as the rows that edits name (\code{row} of the
#' \code{\link{gseq.edit}} functions).
#'
#' @param intervals intervals, 1D or 2D. All their columns are kept.
#' @param n number of copies: one number for all intervals, or one per interval.
#'   Zero drops the interval.
#'
#' @return The repeated intervals, with row names 1 to the number of rows, plus
#'   a \code{window} column: the 1-based row of \code{intervals} that the row is
#'   a copy of. (PyMisha's \code{window} is 0-based.)
#'
#' @seealso \code{\link{gseq.edit}}
#'
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' peaks <- gintervals(1, c(1000, 5000), c(1200, 5200))
#' gintervals.repeat(peaks, 2)
#' gintervals.repeat(peaks, c(1, 2))$window
#'
#' @export
gintervals.repeat <- function(intervals, n) {
    if (!is.data.frame(intervals)) {
        stop("intervals must be a data frame", call. = FALSE)
    }
    if ("window" %in% colnames(intervals)) {
        stop("intervals already have a 'window' column; rename it", call. = FALSE)
    }
    if (!is.numeric(n) || !is.null(dim(n)) || anyNA(n) || any(n != floor(n))) {
        stop("n must be a whole number, or one whole number per interval", call. = FALSE)
    }
    if (length(n) != 1 && length(n) != nrow(intervals)) {
        stop(sprintf("%d counts for %d intervals", length(n), nrow(intervals)), call. = FALSE)
    }
    if (any(n < 0)) {
        stop("n must not be negative", call. = FALSE)
    }
    window <- rep(seq_len(nrow(intervals)), times = rep_len(n, nrow(intervals)))
    out <- intervals[window, , drop = FALSE]
    rownames(out) <- NULL
    out$window <- window
    out
}
