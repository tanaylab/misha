# edits= of gvtrack.create for a function source: the function applies the edits itself and gets,
# with each call, the literal edits that meet its intervals. The table is checked and made
# literal as for a sequence virtual track (R/vtrack-edits.R): a `chrom` table once, at
# gvtrack.create; a `row` table at each gextract, against that query's iterator.

# The fields of a function virtual track's edits (list() without edits).
.gvtrack_function_edits_create <- function(vtrackstr, src, edits, anchor) {
    if (is.null(edits)) {
        if (!identical(anchor, "center")) {
            stop(sprintf("Virtual track %s: anchor applies only with edits", vtrackstr), call. = FALSE)
        }
        return(list())
    }
    if (!.gvtrack_function_takes(src, "edits", default = TRUE)) {
        stop(sprintf(
            "Virtual track %s: a function source with edits needs a parameter named edits with a default, which takes the edits",
            vtrackstr
        ), call. = FALSE)
    }
    fields <- .gvtrack_edits_prepare(edits, anchor, vtrackstr)
    .gvtrack_edits_warn_unseeded(edits, vtrackstr)
    fields
}

# The edits that can change what each row of `rows` reads: those of its chromosome whose span
# (an insertion: its position) meets or touches it, and for a row that meets a deletion also the
# edits the deletion can pull into it (bases removed inside the row are made up from beyond its
# far edge, so the edits within that many bases of either end are added, and so on for what they
# remove). Columns row (the 1-based position in `rows`), chrom, start, end, op ("seq") and seq,
# sorted by row, then as `edits`; an edit that meets several rows is there once per row.
# `edits` are literal edits: those of a chromosome together, sorted by start and not overlapping.
# With `owner`, the iterator row of each row of `rows`, the edits have a `row` column (numbered
# as `owner` is), are sorted by it, and a row takes the edits of its iterator row.
.gvtrack_function_edits_meeting <- function(edits, rows, owner = NULL) {
    es <- as.numeric(edits$start)
    ee <- as.numeric(edits$end)
    rs <- as.numeric(rows$start)
    re <- as.numeric(rows$end)
    n <- length(rs)
    lo <- hi <- numeric(n)
    if (n && length(es)) {
        if (is.null(owner)) {
            names <- unique(c(as.character(edits$chrom), as.character(rows$chrom))) # edits first: in their order
            eg <- match(as.character(edits$chrom), names)
            rg <- match(as.character(rows$chrom), names)
        } else {
            eg <- as.numeric(edits$row)
            rg <- as.numeric(owner)
        }
        # the bases each edit removes beyond what it writes, summed over the edits before it
        gone <- c(0, cumsum(pmax(ee - es - nchar(edits$seq), 0)))
        # group and position on one line: positions -1 .. m - 2 of a group at group * m + position + 1
        m <- max(ee, re) + 3
        by_end <- eg * m + ee + 1
        by_start <- eg * m + es + 1
        find <- function(reach) {
            lo <- findInterval(rg * m + pmin(pmax(rs - reach, -1), m - 2) + 1, by_end, left.open = TRUE)
            hi <- findInterval(rg * m + pmin(pmax(re + reach, -1), m - 2) + 1, by_start)
            list(lo = lo, hi = pmax(hi, lo))
        }
        r <- find(0)
        touched <- r$hi > r$lo
        if (gone[length(gone)] > 0) {
            repeat {
                r2 <- find(ifelse(touched, gone[r$hi + 1] - gone[r$lo + 1], 0))
                if (identical(r2, r)) {
                    break
                }
                r <- r2
            }
        }
        lo <- r$lo
        hi <- r$hi
    }
    count <- hi - lo
    row <- rep.int(seq_len(n), count)
    j <- lo[row] + sequence(count)
    data.frame(
        row = row, chrom = as.character(edits$chrom)[j], start = es[j], end = ee[j],
        op = rep("seq", length(j)), seq = as.character(edits$seq)[j], stringsAsFactors = FALSE
    )
}

# The arguments, besides the intervals, of the call of the function of virtual track `name`
# (`var`) on `intervals`: none without edits; with edits, edits = the literal edits by row of
# `intervals` and, if the function has a parameter named anchor, anchor = the virtual track's.
# `row` is the 1-based row of the query's intervals each interval comes from.
.gvtrack_function_edits_args <- function(name, var, intervals, row) {
    if (is.null(var$edits)) {
        return(list())
    }
    if (identical(var$edits.by, "chrom")) {
        args <- list(edits = .gvtrack_function_edits_meeting(var$edits, intervals))
    } else {
        literal <- .gvtrack_edits_row_edits()[[name]] # rows counted from 0
        if (is.null(literal)) {
            .gvtrack_edits_rows_unsupported(name)
        }
        args <- list(edits = .gvtrack_function_edits_meeting(literal, intervals, row - 1))
    }
    if (.gvtrack_function_takes(var$src, "anchor")) {
        args["anchor"] <- list(var$anchor)
    }
    args
}
