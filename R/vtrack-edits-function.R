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

# What .gvtrack_function_edits_meeting looks edits up by, for literal edits `edits` (those of a
# chromosome, or with `by_row` of an iterator row, together, sorted by start and not overlapping):
# `group` is the number of each edit's chromosome in `names` (by row: its row), `gone` the bases
# the edits before each one remove beyond what they write, and `by_end` and `by_start` each
# edit's end and start with its group on one line, where position p of group g is at g * m + p + 1.
.gvtrack_function_edits_index <- function(edits, by_row) {
    es <- as.numeric(edits$start)
    ee <- as.numeric(edits$end)
    names <- if (by_row) NULL else unique(as.character(edits$chrom))
    group <- if (by_row) as.numeric(edits$row) else match(as.character(edits$chrom), names)
    m <- max(as.numeric(gintervals.all()$end), ee) + 3
    list(
        names = names, m = m, gone = c(0, cumsum(pmax(ee - es - nchar(edits$seq), 0))),
        by_end = group * m + ee + 1, by_start = group * m + es + 1
    )
}

# The index of the literal edits of virtual track `name`, made once for a table: a function source
# is called once per evaluation buffer of a query, with the same table every time. Kept by virtual
# track name with the table it was made from; a table by row lives for one query, and its index
# is dropped when the next one is made.
.gvtrack_function_edits_cache <- new.env(parent = emptyenv())

.gvtrack_function_edits_indexed <- function(name, edits, by_row) {
    cached <- .gvtrack_function_edits_cache[[name]]
    # the same object, or an equal one; the same genome
    if (is.null(cached) || !identical(cached$edits, edits) || !identical(cached$genome, get("ALLGENOME", envir = .misha))) {
        cached <- list(edits = edits, genome = get("ALLGENOME", envir = .misha), index = .gvtrack_function_edits_index(edits, by_row))
        assign(name, cached, envir = .gvtrack_function_edits_cache)
    }
    cached$index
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
# `index` is .gvtrack_function_edits_index of the edits (made here when NULL).
.gvtrack_function_edits_meeting <- function(edits, rows, owner = NULL, index = NULL) {
    es <- as.numeric(edits$start)
    ee <- as.numeric(edits$end)
    rs <- as.numeric(rows$start)
    re <- as.numeric(rows$end)
    n <- length(rs)
    lo <- hi <- numeric(n)
    if (n && length(es)) {
        if (is.null(index)) {
            index <- .gvtrack_function_edits_index(edits, !is.null(owner))
        }
        # a row of a chromosome without edits is in a group of its own, after the others
        rg <- if (is.null(owner)) match(as.character(rows$chrom), index$names, nomatch = length(index$names) + 1) else as.numeric(owner)
        gone <- index$gone
        m <- index$m
        find <- function(reach) {
            lo <- findInterval(rg * m + pmin(pmax(rs - reach, -1), m - 2) + 1, index$by_end, left.open = TRUE)
            hi <- findInterval(rg * m + pmin(pmax(re + reach, -1), m - 2) + 1, index$by_start)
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
# `row` is the 1-based row of the query's intervals each interval comes from, and `row_edits`
# the literal edits of this query's scan for a table by row (rows counted from 0; NULL when the
# query made none).
.gvtrack_function_edits_args <- function(name, var, intervals, row, row_edits = NULL) {
    if (is.null(var$edits)) {
        return(list())
    }
    if (identical(var$edits.by, "chrom")) {
        index <- .gvtrack_function_edits_indexed(name, var$edits, FALSE)
        args <- list(edits = .gvtrack_function_edits_meeting(var$edits, intervals, index = index))
    } else {
        if (is.null(row_edits)) {
            .gvtrack_edits_rows_unsupported(name)
        }
        index <- .gvtrack_function_edits_indexed(name, row_edits, TRUE)
        args <- list(edits = .gvtrack_function_edits_meeting(row_edits, intervals, row - 1, index = index))
    }
    if (.gvtrack_function_takes(var$src, "anchor")) {
        args["anchor"] <- list(var$anchor)
    }
    args
}
