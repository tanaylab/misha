# edits= of gvtrack.create for a function source: the function applies the edits itself and gets,
# with each call, the literal edits that meet its intervals.
#
# An edits table (made by the gseq.edit.* functions) addresses the genome by chromosome (a
# `chrom` column) or a row of the query's iterator (a `row` column without `chrom`, 1-based). A
# literal edit is (chrom or row, start, end, seq): the bases `seq` in place of [start, end). A
# `chrom` table is made literal once, at gvtrack.create; a `row` table at each query, against
# that query's iterator.

.gvtrack_fedits_anchors <- c("left", "right", "center")
.gvtrack_fedits_ops <- c("seq", "copy", "revcomp", "shuffle")
# the columns an op reads besides start and end
.gvtrack_fedits_op_columns <- list(
    seq = "seq", copy = c("chrom_src", "start_src", "end_src", "strand_src"), shuffle = c("k", "seed")
)
# How far from its row's interval an edit of a row table may lie before the query warns that
# nothing reads it.
.gvtrack_fedits_far <- 1000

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
    if (!is.null(anchor) && !(is.character(anchor) && length(anchor) == 1 && anchor %in% .gvtrack_fedits_anchors)) {
        stop(sprintf(
            "Virtual track %s: anchor must be \"left\", \"right\", \"center\" or NULL, not %s",
            vtrackstr, paste(deparse(anchor), collapse = "")
        ), call. = FALSE)
    }
    ed <- .gvtrack_fedits_table(edits, vtrackstr)
    if ("chrom" %in% colnames(ed)) {
        return(list(edits = .gvtrack_fedits_literal(ed, anchor, vtrackstr), edits.by = "chrom", anchor = anchor))
    }
    list(edits = ed, edits.by = "row", anchor = anchor)
}

# Whether each value is a finite whole number (a logical is not).
.gvtrack_fedits_whole <- function(x) {
    if (!is.numeric(x)) {
        return(rep(FALSE, length(x)))
    }
    is.finite(x) & x == floor(x) & abs(x) < 2^63
}

# The edits table, checked, with fresh row names (its order decides between insertions).
.gvtrack_fedits_table <- function(edits, name) {
    if (!is.data.frame(edits)) {
        stop(sprintf("Virtual track %s: edits must be a data frame made by the gseq.edit.* functions", name), call. = FALSE)
    }
    for (col in c("start", "end", "op")) {
        if (!(col %in% colnames(edits))) {
            stop(sprintf(
                "Virtual track %s: edits need a '%s' column (make them with the gseq.edit.* functions)", name, col
            ), call. = FALSE)
        }
    }
    if (!any(c("chrom", "row") %in% colnames(edits))) {
        stop(sprintf(
            "Virtual track %s: edits need a 'chrom' column (edits of the genome) or a 'row' column (edits of the rows of the query's iterator)",
            name
        ), call. = FALSE)
    }
    by <- if ("chrom" %in% colnames(edits)) "chrom" else "row"
    if (anyNA(edits[[by]])) {
        stop(sprintf(
            "Virtual track %s: the '%s' column of edits has missing values; a table addresses every edit by 'chrom' or every edit by 'row'",
            name, by
        ), call. = FALSE)
    }
    if (by == "row" && !all(.gvtrack_fedits_whole(edits$row))) {
        stop(sprintf(
            "Virtual track %s: the 'row' column of edits must hold whole numbers, the 1-based rows of the query's iterator",
            name
        ), call. = FALSE)
    }
    for (col in c("start", "end")) {
        bad <- which(!.gvtrack_fedits_whole(edits[[col]]))
        if (length(bad)) {
            stop(sprintf(
                "Virtual track %s: the '%s' of the edit in row %d of the edits table is %s; positions must be whole numbers",
                name, col, bad[1], format(edits[[col]][bad[1]])
            ), call. = FALSE)
        }
    }
    ops <- unique(as.character(edits$op))
    unknown <- sort(setdiff(ops, .gvtrack_fedits_ops))
    if (length(unknown)) {
        stop(sprintf("Virtual track %s: unknown edit op '%s'", name, unknown[1]), call. = FALSE)
    }
    for (op in sort(ops)) {
        missing <- setdiff(.gvtrack_fedits_op_columns[[op]], colnames(edits))
        if (length(missing)) {
            stop(sprintf(
                "Virtual track %s: edits with op '%s' need a '%s' column (make them with the gseq.edit.* functions)",
                name, op, missing[1]
            ), call. = FALSE)
        }
    }
    edits$op <- as.character(edits$op)
    rownames(edits) <- NULL
    edits
}

# Chromosome names as the database's names, and their sizes.
.gvtrack_fedits_chroms <- function(chroms, name, what) {
    genome <- get("ALLGENOME", envir = .misha)[[1]]
    known <- as.character(genome$chrom)
    chroms <- as.character(chroms)
    out <- tryCatch(as.character(.gchroms(chroms)), error = function(e) chroms)
    bad <- unique(out[!(out %in% known)])
    if (length(bad)) {
        stop(sprintf("Virtual track %s: %s on chromosome %s, which is not in the genome", name, what, bad[1]), call. = FALSE)
    }
    list(chrom = out, id = match(out, known), size = as.numeric(genome$end)[match(out, known)])
}

# The genome at each interval (case kept; reverse complemented where `minus`); "" for an empty
# one. Every string has the interval's length: bases the sequence file does not hold read as "N".
.gvtrack_fedits_read <- function(chrom, start, end, minus = NULL) {
    out <- character(length(chrom))
    at <- which(end > start)
    if (length(at)) {
        rev <- if (is.null(minus)) rep(FALSE, length(at)) else as.logical(minus)[at]
        seqs <- gseq.extract(data.frame(
            chrom = chrom[at], start = start[at], end = end[at], strand = ifelse(rev, -1, 1),
            stringsAsFactors = FALSE
        ))
        short <- (end - start)[at] - nchar(seqs, type = "bytes")
        fill <- strrep("N", pmax(short, 0))
        # the missing bases are the interval's last, first when reversed
        out[at] <- ifelse(rev, paste0(fill, seqs), paste0(seqs, fill))
    }
    out
}

# The bases each edit writes, upper case, in table order.
.gvtrack_fedits_bases <- function(ed, chrom, s, e, name) {
    op <- ed$op
    out <- character(nrow(ed))

    at <- which(op == "seq")
    if (length(at)) {
        seqs <- ed$seq[at]
        if (is.factor(seqs)) {
            seqs <- as.character(seqs)
        }
        bad <- which(!is.character(seqs) | is.na(seqs))
        if (length(bad)) {
            stop(sprintf(
                "Virtual track %s: an edit that writes a sequence has no 'seq' (row %d of the edits table)",
                name, at[bad[1]]
            ), call. = FALSE)
        }
        bad <- which(!grepl("^[ACGTNacgtn]*$", seqs))
        if (length(bad)) {
            stop(sprintf(
                "Virtual track %s: the 'seq' of the edit in row %d of the edits table is \"%s\"; bases must be A, C, G, T or N",
                name, at[bad[1]], seqs[bad[1]]
            ), call. = FALSE)
        }
        out[at] <- toupper(seqs)
    }
    at <- which(op == "copy")
    if (length(at)) {
        src <- .gvtrack_fedits_chroms(ed$chrom_src[at], name, "a transplant source")
        a <- as.numeric(ed$start_src[at])
        b <- as.numeric(ed$end_src[at])
        if (anyNA(a) || anyNA(b) || any(a < 0) || any(b < a) || any(b > src$size)) {
            stop(sprintf(
                "Virtual track %s: a transplant source is not an interval inside a chromosome of the genome", name
            ), call. = FALSE)
        }
        out[at] <- toupper(.gvtrack_fedits_read(src$chrom, a, b, ed$strand_src[at] %in% -1))
    }
    at <- which(op == "revcomp")
    if (length(at)) {
        out[at] <- toupper(.gvtrack_fedits_read(chrom[at], s[at], e[at], rep(TRUE, length(at))))
    }
    if (any(op == "shuffle")) {
        # MERGE: shuffles are drawn by the literal conversion of the edits= port of sequence
        # virtual tracks; this file has no generator of its own.
        stop(sprintf("Virtual track %s: shuffle edits are not supported for a function source", name), call. = FALSE)
    }
    out
}

# `seq` with each base in the case of the reference base it replaces.
.gvtrack_fedits_ref_case <- function(seq, ref) {
    lower <- utf8ToInt(ref) >= 97L
    if (!any(lower)) {
        return(seq)
    }
    b <- strsplit(seq, "", fixed = TRUE)[[1]]
    b[lower] <- tolower(b[lower])
    paste(b, collapse = "")
}

# Literal edits of a checked table: `chrom` is the chromosome each edit is on, `size` its size
# and `group` a number per edit, equal for edits that address one sequence (edits are sorted by
# it and must not overlap inside it). `where(i)` names the sequence of edit i in an error.
# Returns the columns at (the position of the edit in the table), start, end and seq.
.gvtrack_fedits_literal_core <- function(ed, chrom, size, group, anchor, name, where) {
    s <- as.numeric(ed$start)
    e <- as.numeric(ed$end)
    bad <- which(e < s | s < 0 | e > size)
    if (length(bad)) {
        i <- bad[1]
        why <- if (e[i] < s[i]) "has end < start" else "is not inside its chromosome"
        stop(sprintf("Virtual track %s: the edit [%.0f, %.0f) of %s %s", name, s[i], e[i], where(i), why), call. = FALSE)
    }
    seqs <- .gvtrack_fedits_bases(ed, chrom, s, e, name)
    m <- nchar(seqs)
    pad <- numeric(length(seqs)) # N written for reference past the chromosome end
    if (is.null(anchor)) {
        # every edit keeps the length: (bases + reference after the edit) over the wider of the
        # replaced span and the bases. Past the chromosome end the reference reads as N, and the
        # part of a span that would lie there is not written.
        fill <- pmax(e - s - m, 0)
        after <- .gvtrack_fedits_read(chrom, e, pmin(e + fill, size))
        e <- pmin(s + pmax(e - s, m), size)
        m <- e - s
        have <- nchar(seqs) + nchar(after)
        pad <- pmax(m - have, 0)
        seqs <- substr(paste0(seqs, toupper(after), strrep("N", pad)), 1, m)
    }
    at <- which(e > s | m > 0) # an edit that replaces nothing by nothing is dropped
    at <- at[order(group[at], s[at], e[at] > s[at], at)] # insertions first at one start
    g <- group[at]
    s <- s[at]
    e <- e[at]
    m <- m[at]
    n <- length(at)
    clash <- which(g[-1] == g[-n] & s[-1] < e[-n])
    if (n > 1 && length(clash)) {
        i <- clash[1]
        j <- i + 1
        stop(sprintf(
            "Virtual track %s: edits of %s overlap: [%.0f, %.0f) and [%.0f, %.0f)%s", name, where(at[i]),
            s[i], e[i], s[j], e[j],
            if (is.null(anchor)) " (with anchor = NULL an edit covers the wider of its span and its bases)" else ""
        ), call. = FALSE)
    }
    seqs <- seqs[at]
    same <- which(e - s == m & m > 0) # length kept: the case of the reference
    if (length(same)) {
        ref <- .gvtrack_fedits_read(chrom[at][same], s[same], e[same])
        seqs[same] <- mapply(.gvtrack_fedits_ref_case, seqs[same], ref, USE.NAMES = FALSE)
    }
    for (i in which(pad[at] > 0)) { # the N of the fill stays upper case
        k <- pad[at][i]
        seqs[i] <- paste0(substr(seqs[i], 1, nchar(seqs[i]) - k), strrep("N", k))
    }
    data.frame(at = at, start = s, end = e, seq = seqs, stringsAsFactors = FALSE)
}

# The literal edits of a `chrom` table against the current genome: chrom (the database's name),
# start, end and seq, sorted by chromosome in genome order, start, insertions before the edit
# that starts at their position, then table order. Bases of an edit that keeps the length have
# the case of the reference bases they replace; others are upper case. With anchor = NULL every
# edit is converted to one that keeps the length.
.gvtrack_fedits_literal <- function(ed, anchor, name) {
    c <- .gvtrack_fedits_chroms(ed$chrom, name, "an edit")
    out <- .gvtrack_fedits_literal_core(
        ed, c$chrom, c$size, c$id, anchor, name, function(i) sprintf("chromosome %s", c$chrom[i])
    )
    data.frame(chrom = c$chrom[out$at], start = out$start, end = out$end, seq = out$seq, stringsAsFactors = FALSE)
}

# The literal edits of a `row` table against `rows`, the intervals of a query's iterator: row,
# chrom (of the row), start, end and seq as .gvtrack_fedits_literal, sorted by row first.
.gvtrack_fedits_literal_rows <- function(ed, rows, anchor, name) {
    row <- as.numeric(ed$row)
    bad <- row[row < 1 | row > nrow(rows)]
    if (length(bad)) {
        stop(sprintf(
            "Virtual track %s: edits address row %.0f, but the iterator has %d rows (rows are counted from 1)",
            name, bad[1], nrow(rows)
        ), call. = FALSE)
    }
    c <- .gvtrack_fedits_chroms(rows$chrom[row], name, "an iterator row")
    out <- .gvtrack_fedits_literal_core(ed, c$chrom, c$size, row, anchor, name, function(i) sprintf("row %.0f", row[i]))
    data.frame(
        row = row[out$at], chrom = c$chrom[out$at], start = out$start, end = out$end, seq = out$seq,
        stringsAsFactors = FALSE
    )
}

# The error of a query that cannot apply a `row` table.
.gvtrack_fedits_rows_unsupported <- function(name) {
    stop(sprintf(
        "Virtual track %s: its edits address rows of the iterator (a 'row' table), which only gextract applies, with an intervals data frame as both the intervals and the iterator: gextract(expr, lib, iterator = lib)",
        name
    ), call. = FALSE)
}

# Warns for the literal edits of a row table that lie more than `far` bp from the interval of
# the row they address: nothing reads them, which nearly always means rows numbered wrongly.
# Edits of a row with a deletion are not counted: the deletion can bring them into view.
.gvtrack_fedits_warn_far <- function(literal, rows, far, name) {
    if (!nrow(literal)) {
        return(invisible())
    }
    r <- literal$row
    a <- as.numeric(rows$start)[r]
    b <- as.numeric(rows$end)[r]
    shorter <- literal$end - literal$start > nchar(literal$seq)
    out <- which((literal$end < a - far | literal$start > b + far) & !(r %in% r[shorter]))
    if (length(out)) {
        i <- out[1]
        warning(sprintf(
            "Virtual track %s: %d of %d edits are far from the iterator row they address and change nothing (the first: [%.0f, %.0f) for row %.0f, which is [%.0f, %.0f) on %s); rows are counted from 1",
            name, length(out), nrow(literal), literal$start[i], literal$end[i], r[i], a[i], b[i], literal$chrom[i]
        ), call. = FALSE)
    }
}

# The literal edits of a function virtual track with a `row` table for a gextract over
# `intervals` with `iterator`. The scan gives each row of an intervals iterator once, numbered by
# its position, only when the intervals are the iterator: other intervals cut its rows and
# number the result by their own rows. So both must be data frames of intervals with the same
# rows, sorted, and no two of them may overlap (the scan merges overlapping scope intervals).
.gvtrack_fedits_query_rows <- function(name, var, intervals, iterator) {
    cols <- c("chrom", "start", "end")
    if (!is.data.frame(iterator) || !all(cols %in% colnames(iterator))) {
        stop(sprintf(
            "Virtual track %s: its edits address rows of the iterator (a 'row' table), so the iterator must be a data frame of intervals, the one given as the intervals too: gextract(expr, lib, iterator = lib)",
            name
        ), call. = FALSE)
    }
    same <- is.data.frame(intervals) && all(cols %in% colnames(intervals)) && nrow(intervals) == nrow(iterator)
    if (same) {
        a <- .gvtrack_fedits_chroms(intervals$chrom, name, "an interval")
        b <- .gvtrack_fedits_chroms(iterator$chrom, name, "an iterator row")
        same <- identical(a$chrom, b$chrom) &&
            isTRUE(all(as.numeric(intervals$start) == as.numeric(iterator$start))) &&
            isTRUE(all(as.numeric(intervals$end) == as.numeric(iterator$end)))
    }
    if (!same) {
        stop(sprintf(
            "Virtual track %s: its edits address rows of the iterator (a 'row' table), so the intervals of the query must be the iterator itself: gextract(expr, lib, iterator = lib). Other intervals cut and merge the iterator's rows",
            name
        ), call. = FALSE)
    }
    out <- .gvtrack_fedits_literal_rows(var$edits, iterator, var$anchor, name)
    shift <- max(abs(c(var$itr$sshift, var$itr$eshift, 0)))
    .gvtrack_fedits_warn_far(out, iterator, .gvtrack_fedits_far + shift, name)
    out
}

# For gextract: makes the literal edits of the function virtual tracks of `exprs` that have a
# `row` table and keeps them for the scan (.gvtrack_function_edits_args). Returns a function
# that drops them; call it when the query ends.
.gvtrack_function_edits_begin <- function(exprs, intervals, iterator) {
    names <- .gvtrack_function_row_tables(exprs)
    literal <- lapply(names, function(name) .gvtrack_fedits_query_rows(name, .gvtrack.get(name), intervals, iterator))
    names(literal) <- names
    prev <- .gvtrack_function_row_edits()
    assign("GVTRACK_ROW_EDITS", literal, envir = .misha)
    function() assign("GVTRACK_ROW_EDITS", prev, envir = .misha)
}

# The literal edits of the running gextract, by virtual track (NULL outside one).
.gvtrack_function_row_edits <- function() {
    if (exists("GVTRACK_ROW_EDITS", envir = .misha, inherits = FALSE)) get("GVTRACK_ROW_EDITS", envir = .misha) else NULL
}

# The function virtual tracks with a `row` table that the track expressions `exprs` name.
.gvtrack_function_row_tables <- function(exprs) {
    gvtracks <- if (exists("GVTRACKS", envir = .misha, inherits = FALSE)) get("GVTRACKS", envir = .misha) else NULL
    vtracks <- gvtracks[[get("GWD", envir = .misha)]]
    by_row <- names(vtracks)[vapply(vtracks, function(v) is.function(v$src) && identical(v$edits.by, "row"), logical(1))]
    if (!length(by_row)) {
        return(character(0))
    }
    used <- vapply(by_row, function(name) {
        pattern <- paste0("(^|[^A-Za-z0-9._])", gsub(".", "\\.", name, fixed = TRUE), "($|[^A-Za-z0-9._])")
        any(grepl(pattern, exprs))
    }, logical(1))
    by_row[used]
}

# The edits that can change what each row of `rows` reads: those of its chromosome whose span
# (an insertion: its position) meets or touches it, and for a row that meets a deletion also the
# edits the deletion can pull into it (bases removed inside the row are made up from beyond its
# far edge, so the edits within that many bases of either end are added, and so on for what they
# remove). Columns row (the 1-based position in `rows`), chrom, start, end, op ("seq") and seq,
# sorted by row, then as `edits`; an edit that meets several rows is there once per row.
# `edits` are literal edits: those of a chromosome together, sorted by start and not overlapping.
# With `owner`, the iterator row of each row of `rows`, the edits have a `row` column, are
# sorted by it, and a row takes the edits of its iterator row.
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
        literal <- .gvtrack_function_row_edits()[[name]]
        if (is.null(literal)) {
            .gvtrack_fedits_rows_unsupported(name)
        }
        args <- list(edits = .gvtrack_function_edits_meeting(literal, intervals, row))
    }
    if (.gvtrack_function_takes(var$src, "anchor")) {
        args["anchor"] <- list(var$anchor)
    }
    args
}
