# The edits of a virtual track (gvtrack.create(..., edits =, anchor =)) as literal edits.
#
# An edits table addresses the genome by chromosome (a 'chrom' column) or a row of the query's
# iterator (a 'row' column without 'chrom'). A literal edit is (chrom or row, start, end, seq):
# the bases 'seq' in place of [start, end). Transplants and reverse complements are read from the
# genome and shuffles are drawn with gseq.shuffle.
#
# A 'chrom' table is made literal once, at gvtrack.create (.gvtrack_edits_literal). A 'row' table
# is kept with its shuffle seeds fixed and made literal at each query against that query's
# iterator (.gvtrack_edits_literal_rows).

.GVTRACK_EDIT_ANCHORS <- c("left", "right", "center")
.GVTRACK_EDIT_OPS <- c("seq", "copy", "revcomp", "shuffle")
# the columns an op needs besides start and end
.GVTRACK_EDIT_OP_COLUMNS <- list(seq = "seq", copy = c("chrom_src", "start_src", "end_src"))
# How far from its row's interval an edit of a row table may lie before the query warns that
# nothing reads it: more than any sequence function reads past an interval. The warning is for
# rows numbered wrongly, whose edits are far away.
.GVTRACK_EDIT_FAR <- 1000

# Per value of a column, whether it is a finite whole number that a double holds exactly
.gvtrack_edits_whole <- function(x) {
    if (is.factor(x) || is.logical(x) || !is.numeric(x)) {
        return(rep(FALSE, length(x)))
    }
    x <- as.numeric(x)
    !is.na(x) & is.finite(x) & x == floor(x) & abs(x) < 2^53
}

# Whether each k, and each seed, is one that a shuffle edit takes: the limits of gseq.shuffle, for
# the edit builders (gseq.edit.shuffle) and for the edits table alike
.gvtrack_edits_shuffle_k_ok <- function(k) {
    .gvtrack_edits_whole(k) & k >= 1 & k <= 32
}

.gvtrack_edits_shuffle_seed_ok <- function(seed) {
    .gvtrack_edits_whole(seed)
}

# The edits table, checked, as a plain data frame (its row order decides between insertions)
.gvtrack_edits_table <- function(edits, name) {
    if (!is.data.frame(edits)) {
        stop(sprintf("Virtual track %s: edits must be a data frame with the columns start, end, op and chrom or row", name), call. = FALSE)
    }
    edits <- as.data.frame(edits, stringsAsFactors = FALSE)
    rownames(edits) <- NULL
    for (col in c("start", "end", "op")) {
        if (!(col %in% colnames(edits))) {
            stop(sprintf("Virtual track %s: edits need a '%s' column", name, col), call. = FALSE)
        }
    }
    if (!("chrom" %in% colnames(edits)) && !("row" %in% colnames(edits))) {
        stop(sprintf(
            "Virtual track %s: edits need a 'chrom' column (edits of the genome) or a 'row' column (edits of the rows of the query's iterator)", name
        ), call. = FALSE)
    }
    by <- if ("chrom" %in% colnames(edits)) "chrom" else "row"
    if (anyNA(edits[[by]])) {
        stop(sprintf(
            "Virtual track %s: the '%s' column of edits has missing values; a table addresses every edit by 'chrom' or every edit by 'row'", name, by
        ), call. = FALSE)
    }
    if (by == "row" && !all(.gvtrack_edits_whole(edits$row))) {
        stop(sprintf(
            "Virtual track %s: the 'row' column of edits must hold whole numbers, the rows of the query's iterator (counted from 1)", name
        ), call. = FALSE)
    }
    for (col in c("start", "end")) {
        bad <- which(!.gvtrack_edits_whole(edits[[col]]))
        if (length(bad)) {
            stop(sprintf(
                "Virtual track %s: the '%s' of the edit in row %d of the edits table is %s; positions must be whole numbers",
                name, col, bad[1], format(edits[[col]][bad[1]])
            ), call. = FALSE)
        }
    }
    edits$op <- as.character(edits$op)
    unknown <- sort(setdiff(unique(edits$op), .GVTRACK_EDIT_OPS))
    if (length(unknown)) {
        stop(sprintf("Virtual track %s: unknown edit op '%s'", name, unknown[1]), call. = FALSE)
    }
    for (op in sort(unique(edits$op))) {
        missing <- setdiff(.GVTRACK_EDIT_OP_COLUMNS[[op]], colnames(edits))
        if (length(missing)) {
            stop(sprintf("Virtual track %s: edits with op '%s' need a '%s' column", name, op, missing[1]), call. = FALSE)
        }
    }
    shuffles <- edits$op == "shuffle"
    if (any(shuffles)) {
        if ("k" %in% colnames(edits)) {
            k <- edits$k[shuffles]
            if (any(!is.na(k) & !.gvtrack_edits_shuffle_k_ok(k))) {
                stop(sprintf("Virtual track %s: the 'k' of a shuffle edit must be a whole number between 1 and 32", name), call. = FALSE)
            }
        }
        if ("seed" %in% colnames(edits)) {
            seed <- edits$seed[shuffles]
            if (any(!is.na(seed) & !.gvtrack_edits_shuffle_seed_ok(seed)) || (is.logical(seed) && !all(is.na(seed)))) {
                stop(sprintf("Virtual track %s: the 'seed' of a shuffle edit must be a whole number below 2^53, or NA or a negative number for none", name), call. = FALSE)
            }
        }
    }
    edits
}

# The k of each shuffle edit (2 where the table gives none) and its seed (NA where it gives none:
# a missing column, NA or a negative number)
.gvtrack_edits_shuffle_k <- function(ed, at) {
    k <- if ("k" %in% colnames(ed)) as.numeric(ed$k[at]) else rep(NA_real_, length(at))
    k[is.na(k)] <- 2
    k
}

.gvtrack_edits_shuffle_seed <- function(ed, at) {
    seed <- if ("seed" %in% colnames(ed)) as.numeric(ed$seed[at]) else rep(NA_real_, length(at))
    seed[!is.na(seed) & seed < 0] <- NA_real_ # a negative seed is none
    seed
}

# A seed as gseq.shuffle draws one: 52 random bits from R's generator
.gvtrack_edits_draw_seed <- function() {
    floor(stats::runif(1) * 2^26) * 2^26 + floor(stats::runif(1) * 2^26)
}

# The chromosome names in genome order, and their sizes by name
.gvtrack_edits_genome <- function() {
    g <- gintervals.all()
    names <- as.character(g$chrom)
    list(names = names, sizes = stats::setNames(as.numeric(g$end), names))
}

# Chromosome names as the database's names (an alias such as "1" resolved)
.gvtrack_edits_canonical <- function(chroms, sizes, name, what) {
    chroms <- as.character(chroms)
    out <- tryCatch(as.character(.gchroms(chroms)), error = function(e) NULL)
    if (is.null(out)) {
        # name the first one that is not a chromosome
        for (chrom in unique(chroms)) {
            if (is.null(tryCatch(.gchroms(chrom), error = function(e) NULL))) {
                stop(sprintf("Virtual track %s: %s on chromosome %s, which is not in the genome", name, what, chrom), call. = FALSE)
            }
        }
    }
    bad <- setdiff(unique(out), names(sizes))
    if (length(bad)) {
        stop(sprintf("Virtual track %s: %s on chromosome %s, which is not in the genome", name, what, bad[1]), call. = FALSE)
    }
    out
}

# The genome at each interval (case kept; reverse complemented where 'minus'); "" for an empty
# one. Every string has the interval's length: bases the sequence file does not hold (a file
# shorter than its chromosome) read as "N".
.gvtrack_edits_read <- function(chrom, start, end, minus = NULL) {
    out <- rep("", length(chrom))
    at <- which(end > start)
    if (length(at)) {
        df <- data.frame(chrom = chrom[at], start = start[at], end = end[at], stringsAsFactors = FALSE)
        rev <- if (is.null(minus)) rep(FALSE, length(at)) else as.logical(minus)[at]
        if (!is.null(minus)) {
            df$strand <- ifelse(rev, -1, 1)
        }
        seqs <- gseq.extract(df)
        short <- which(nchar(seqs) < end[at] - start[at])
        for (i in short) { # the missing bases are the interval's last, first when reversed
            fill <- strrep("N", end[at][i] - start[at][i] - nchar(seqs[i]))
            seqs[i] <- if (rev[i]) paste0(fill, seqs[i]) else paste0(seqs[i], fill)
        }
        out[at] <- seqs
    }
    out
}

# The bases of the shuffle edits at rows 'at', upper case: one call of gseq.shuffle per (k, seed)
# in sorted order, each over its edits in table order. The shuffles without a seed take one drawn
# from R's generator.
.gvtrack_edits_shuffled <- function(ed, at, chrom, s, e) {
    k <- .gvtrack_edits_shuffle_k(ed, at)
    seed <- .gvtrack_edits_shuffle_seed(ed, at)
    out <- rep("", length(at))
    groups <- unique(data.frame(k = k, seed = seed))
    groups <- groups[order(groups$k, groups$seed, na.last = TRUE), , drop = FALSE]
    for (g in seq_len(nrow(groups))) {
        sub <- which(k == groups$k[g] & (if (is.na(groups$seed[g])) is.na(seed) else !is.na(seed) & seed == groups$seed[g]))
        segs <- .gseq_toupper(.gvtrack_edits_read(chrom[at[sub]], s[at[sub]], e[at[sub]]))
        out[sub] <- gseq.shuffle(segs, k = groups$k[g], seed = if (is.na(groups$seed[g])) NULL else groups$seed[g])
    }
    out
}

# The bases each edit writes, upper case, in table order
.gvtrack_edits_bases <- function(ed, chrom, s, e, sizes, name) {
    op <- ed$op
    out <- rep("", nrow(ed))

    at <- which(op == "seq")
    if (length(at)) {
        seqs <- ed$seq[at]
        if (is.factor(seqs)) {
            seqs <- as.character(seqs)
        }
        bad <- if (is.character(seqs)) which(is.na(seqs)) else seq_along(at)
        if (length(bad)) {
            stop(sprintf(
                "Virtual track %s: an edit that writes a sequence has no 'seq' (row %d of the edits table)", name, at[bad[1]]
            ), call. = FALSE)
        }
        bad <- which(!grepl("^[ACGTNacgtn]*$", seqs, useBytes = TRUE))
        if (length(bad)) {
            stop(sprintf(
                "Virtual track %s: the 'seq' of the edit in row %d of the edits table is \"%s\"; bases must be A, C, G, T or N",
                name, at[bad[1]], seqs[bad[1]]
            ), call. = FALSE)
        }
        out[at] <- .gseq_toupper(seqs)
    }

    at <- which(op == "copy")
    if (length(at)) {
        if (anyNA(ed$chrom_src[at])) {
            stop(sprintf("Virtual track %s: a transplant source is not an interval inside a chromosome of the genome", name), call. = FALSE)
        }
        src <- .gvtrack_edits_canonical(ed$chrom_src[at], sizes, name, "a transplant source")
        a <- ed$start_src[at]
        b <- ed$end_src[at]
        if (!all(.gvtrack_edits_whole(a) & .gvtrack_edits_whole(b)) || any(a < 0 | b < a | b > sizes[src])) {
            stop(sprintf("Virtual track %s: a transplant source is not an interval inside a chromosome of the genome", name), call. = FALSE)
        }
        minus <- rep(FALSE, length(at))
        if ("strand_src" %in% colnames(ed)) {
            minus <- !is.na(ed$strand_src[at]) & ed$strand_src[at] == -1
        }
        out[at] <- .gseq_toupper(.gvtrack_edits_read(src, as.numeric(a), as.numeric(b), minus))
    }

    at <- which(op == "revcomp")
    if (length(at)) {
        out[at] <- .gseq_toupper(.gvtrack_edits_read(chrom[at], s[at], e[at], rep(TRUE, length(at))))
    }

    at <- which(op == "shuffle")
    if (length(at)) {
        out[at] <- .gvtrack_edits_shuffled(ed, at, chrom, s, e)
    }
    out
}

# 'seq' with each base in the case of the reference base it replaces
.gvtrack_edits_ref_case <- function(seq, ref) {
    lower <- ref == tolower(ref) & ref != toupper(ref)
    seq[lower] <- tolower(seq[lower])
    mixed <- which(!lower & ref != toupper(ref))
    for (i in mixed) {
        b <- strsplit(seq[i], "", fixed = TRUE)[[1]]
        r <- strsplit(ref[i], "", fixed = TRUE)[[1]]
        low <- r != toupper(r)
        b[low] <- tolower(b[low])
        seq[i] <- paste(b, collapse = "")
    }
    seq
}

# Literal edits of a checked table: 'chrom' is the chromosome each edit is on and 'group' a number
# per edit, equal for edits that address one sequence (edits are sorted by it and must not overlap
# inside it). where(i) names the sequence of edit i in an error.
#
# Returns the columns 'at' (position of the edit in the table), 'start', 'end', 'seq'.
.gvtrack_edits_literal_core <- function(ed, chrom, group, sizes, anchor, name, where) {
    s <- as.numeric(ed$start)
    e <- as.numeric(ed$end)
    size <- unname(sizes[chrom])
    bad <- which(e < s | s < 0 | e > size)
    if (length(bad)) {
        i <- bad[1]
        why <- if (e[i] < s[i]) "has end < start" else "is not inside its chromosome"
        stop(sprintf("Virtual track %s: the edit [%s, %s) of %s %s", name, format(s[i], scientific = FALSE), format(e[i], scientific = FALSE), where(i), why), call. = FALSE)
    }
    seqs <- .gvtrack_edits_bases(ed, chrom, s, e, sizes, name)
    wrote <- nchar(seqs) > 0
    m <- nchar(seqs)
    pad <- rep(0, length(seqs)) # N written for reference past the chromosome end
    if (is.null(anchor)) {
        # every edit keeps the length: (bases + reference after the edit) over the wider of the
        # replaced span and the bases. Past the chromosome end the reference reads as N, and the
        # part of a span that would lie there is not written.
        fill <- pmax(e - s - m, 0)
        after <- .gvtrack_edits_read(chrom, e, pmin(e + fill, size))
        e <- pmin(s + pmax(e - s, m), size)
        m <- e - s
        have <- nchar(seqs) + nchar(after)
        pad <- pmax(m - have, 0)
        seqs <- substr(paste0(seqs, .gseq_toupper(after), strrep("N", pad)), 1, m)
    }
    keep <- e > s | m > 0 # an edit that replaces nothing by nothing is dropped
    if (is.null(anchor)) {
        # an insertion at the end of its chromosome: all of it would lie past the end
        lost <- sum(!keep & wrote)
        if (lost) {
            warning(sprintf(
                "Virtual track %s: %d of %d edits write nothing: with anchor = NULL an edit keeps the length, and what an insertion at the end of its chromosome would write lies past the end",
                name, lost, length(keep)
            ), call. = FALSE)
        }
    }
    at <- which(keep)
    at <- at[order(group[at], s[at], e[at] > s[at], at)] # insertions first at one start
    g <- group[at]
    s <- s[at]
    e <- e[at]
    m <- m[at]
    n <- length(at)
    if (n > 1) {
        clash <- which(g[-1] == g[-n] & s[-1] < e[-n])
        if (length(clash)) {
            i <- clash[1]
            j <- i + 1
            stop(sprintf(
                "Virtual track %s: edits of %s overlap: [%s, %s) and [%s, %s)%s", name, where(at[i]),
                format(s[i], scientific = FALSE), format(e[i], scientific = FALSE),
                format(s[j], scientific = FALSE), format(e[j], scientific = FALSE),
                if (is.null(anchor)) " (with anchor = NULL an edit covers the wider of its span and its bases)" else ""
            ), call. = FALSE)
        }
    }
    seqs <- seqs[at]
    same <- which(e - s == m & m > 0) # length kept: the case of the reference
    if (length(same)) {
        seqs[same] <- .gvtrack_edits_ref_case(seqs[same], .gvtrack_edits_read(chrom[at][same], s[same], e[same]))
    }
    for (i in which(pad[at] > 0)) { # the N of the fill stays upper case
        k <- pad[at][i]
        seqs[i] <- paste0(substr(seqs[i], 1, nchar(seqs[i]) - k), strrep("N", k))
    }
    data.frame(at = at, start = s, end = e, seq = seqs, stringsAsFactors = FALSE)
}

# The literal edits of a 'chrom' table against the current genome.
#
# Returns 'chrom' (the database's name), 'start', 'end' and 'seq' (the bases written in place of
# [start, end)), sorted by chromosome in genome order, start, insertions before the edit that
# starts at their position, then table order. Bases of an edit that keeps the length have the
# case of the reference bases they replace; others are upper case. With anchor = NULL every edit
# is converted to one that keeps the length.
.gvtrack_edits_literal <- function(edits, anchor, name) {
    ed <- .gvtrack_edits_table(edits, name)
    if (!("chrom" %in% colnames(ed))) {
        stop(sprintf("Virtual track %s: edits have no 'chrom' column", name), call. = FALSE)
    }
    genome <- .gvtrack_edits_genome()
    chrom <- .gvtrack_edits_canonical(ed$chrom, genome$sizes, name, "an edit")
    group <- match(chrom, genome$names)
    out <- .gvtrack_edits_literal_core(ed, chrom, group, genome$sizes, anchor, name, function(i) sprintf("chromosome %s", chrom[i]))
    data.frame(chrom = chrom[out$at], start = out$start, end = out$end, seq = out$seq, stringsAsFactors = FALSE)
}

# The literal edits of a 'row' table against 'rows', the intervals of a query's iterator.
#
# 'row' is the position of a row of 'rows', counted from 1; positions are coordinates on that
# row's chromosome. Returns 'row', 'chrom' (of the row), 'start', 'end' and 'seq' as
# .gvtrack_edits_literal, sorted by row first; edits of one row must not overlap.
.gvtrack_edits_literal_rows <- function(edits, rows, anchor, name) {
    ed <- .gvtrack_edits_table(edits, name)
    if (!("row" %in% colnames(ed))) {
        stop(sprintf("Virtual track %s: edits have no 'row' column", name), call. = FALSE)
    }
    row <- as.numeric(ed$row)
    bad <- which(row < 1 | row > nrow(rows))
    if (length(bad)) {
        stop(sprintf(
            "Virtual track %s: edits address row %s, but the iterator has %d rows (rows are counted from 1)",
            name, format(row[bad[1]], scientific = FALSE), nrow(rows)
        ), call. = FALSE)
    }
    genome <- .gvtrack_edits_genome()
    chrom <- .gvtrack_edits_canonical(as.character(rows$chrom)[row], genome$sizes, name, "an iterator row")
    out <- .gvtrack_edits_literal_core(ed, chrom, row, genome$sizes, anchor, name, function(i) sprintf("row %s", format(row[i], scientific = FALSE)))
    data.frame(row = row[out$at], chrom = chrom[out$at], start = out$start, end = out$end, seq = out$seq, stringsAsFactors = FALSE)
}

# Warns for an edits table with shuffles that have no seed: each virtual track made from it
# draws its own bases.
.gvtrack_edits_warn_unseeded <- function(edits, name) {
    if (!is.data.frame(edits) || !("op" %in% colnames(edits))) {
        return(invisible())
    }
    at <- which(as.character(edits$op) == "shuffle")
    if (length(at) && anyNA(.gvtrack_edits_shuffle_seed(edits, at))) {
        warning(sprintf(
            "Virtual track %s: the edits have shuffles without a seed, so this virtual track draws its own bases; give the shuffles a 'seed' column so that virtual tracks built from this table read the same bases", name
        ), call. = FALSE)
    }
    invisible()
}

# The fields of a virtual track's edits: 'edits' (the literal edits of a 'chrom' table, or a 'row'
# table with a seed drawn for its unseeded shuffles), 'edits.by' ("chrom" or "row") and 'anchor'.
# A 'row' column next to 'chrom' is ignored.
.gvtrack_edits_prepare <- function(edits, anchor, name) {
    if (!is.null(anchor) && !(is.character(anchor) && length(anchor) == 1 && !is.na(anchor) && anchor %in% .GVTRACK_EDIT_ANCHORS)) {
        stop(sprintf("Virtual track %s: anchor must be \"left\", \"right\", \"center\" or NULL", name), call. = FALSE)
    }
    ed <- .gvtrack_edits_table(edits, name)
    if ("chrom" %in% colnames(ed)) {
        return(list(edits = .gvtrack_edits_literal(ed, anchor, name), edits.by = "chrom", anchor = anchor))
    }
    at <- which(ed$op == "shuffle")
    if (length(at)) {
        seed <- .gvtrack_edits_shuffle_seed(ed, at)
        if (anyNA(seed)) {
            seed[is.na(seed)] <- .gvtrack_edits_draw_seed()
            if (!("seed" %in% colnames(ed))) {
                ed$seed <- NA_real_
            }
            ed$seed <- as.numeric(ed$seed)
            ed$seed[at] <- seed
        }
    }
    list(edits = ed, edits.by = "row", anchor = anchor)
}

# Refuses 'edits' for a source that does not read sequence, and 'anchor' without 'edits'
.gvtrack_edits_check_source <- function(name, src, func, edits, anchor) {
    if (is.null(edits)) {
        if (!identical(anchor, "center")) {
            stop(sprintf("Virtual track %s: anchor applies only with edits", name), call. = FALSE)
        }
        return(invisible())
    }
    if (!is.null(src) || is.null(func) || !(tolower(func) %in% .VTRACK_SOURCELESS_FUNCS)) {
        stop(sprintf(
            "Virtual track %s: edits apply only to a virtual track that reads sequence (src = NULL with a pwm, kmer, masked or potts function) or to a function source", name
        ), call. = FALSE)
    }
    invisible()
}

# Whether the virtual track's edits are a 'row' table
.gvtrack_edits_by_row <- function(var) {
    !is.null(var$edits) && identical(var$edits.by, "row")
}

# The virtual tracks with edits that the expressions name, found as the scan finds the virtual
# tracks of an expression
.gvtrack_edits_in_exprs <- function(exprs) {
    if (!exists("GVTRACKS", envir = .misha) || !exists("GWD", envir = .misha)) {
        return(character(0))
    }
    vtracks <- get("GVTRACKS", envir = .misha)[[get("GWD", envir = .misha)]]
    if (!length(vtracks)) {
        return(character(0))
    }
    exprs <- unlist(exprs)
    exprs <- as.character(exprs[vapply(exprs, is.character, logical(1))])
    if (!length(exprs)) {
        return(character(0))
    }
    named <- .gcall("C_gexpr_vtracks", exprs, .misha_env())
    named[vapply(named, function(name) !is.null(vtracks[[name]]$edits), logical(1))]
}

# Refuses the expressions that name a virtual track whose edits are a 'row' table: for the
# functions that make the iterator's rows themselves
.gvtrack_edits_refuse_rows <- function(exprs) {
    names <- .gvtrack_edits_in_exprs(exprs)
    if (length(names)) {
        vtracks <- get("GVTRACKS", envir = .misha)[[get("GWD", envir = .misha)]]
        for (name in sort(names)) {
            if (.gvtrack_edits_by_row(vtracks[[name]])) {
                .gvtrack_edits_rows_unsupported(name)
            }
        }
    }
    invisible()
}

# The error of a query that cannot apply a 'row' table
.gvtrack_edits_rows_unsupported <- function(name) {
    stop(sprintf(
        "Virtual track %s: its edits address rows of the iterator (a 'row' table), which only gextract applies, with an intervals data frame as both the intervals and the iterator: gextract(expr, lib, iterator = lib)", name
    ), call. = FALSE)
}

# Warns (once) for the literal edits of .gvtrack_edits_literal_rows that lie more than 'far' bp
# from the interval of the row they address: nothing reads them, which for a 'row' table nearly
# always means rows numbered wrongly. Edits of a row with a deletion (an edit that writes fewer
# bases than it replaces) are not counted: the deletion can bring them into view.
.gvtrack_edits_warn_far <- function(literal, rows, far, name) {
    if (!nrow(literal)) {
        return(invisible())
    }
    a <- as.numeric(rows$start)[literal$row]
    b <- as.numeric(rows$end)[literal$row]
    shorter <- literal$end - literal$start > nchar(literal$seq)
    deleting <- literal$row %in% literal$row[shorter]
    out <- which((literal$end < a - far | literal$start > b + far) & !deleting)
    if (length(out)) {
        i <- out[1]
        warning(sprintf(
            "Virtual track %s: %d of %d edits are far from the iterator row they address and change nothing (the first: [%s, %s) for row %s, which is [%s, %s) on %s); rows are counted from 1",
            name, length(out), nrow(literal), format(literal$start[i], scientific = FALSE), format(literal$end[i], scientific = FALSE),
            format(literal$row[i], scientific = FALSE), format(a[i], scientific = FALSE), format(b[i], scientific = FALSE), literal$chrom[i]
        ), call. = FALSE)
    }
    invisible()
}

# The literal edits (.gvtrack_edits_literal_rows) of a virtual track with a 'row' table for a
# query over 'intervals' with 'iterator'.
#
# The scan gives each row of an intervals iterator once, under its own number as intervalID, only
# when the intervals are the iterator: other intervals cut its rows and number the result by
# their own rows. So the iterator must be a data frame of intervals and the intervals an equal
# one (chromosomes by the database's names, starts and ends).
.gvtrack_edits_query_rows <- function(name, var, intervals, iterator) {
    cols <- c("chrom", "start", "end")
    if (!is.data.frame(iterator) || !all(cols %in% colnames(iterator))) {
        stop(sprintf(
            "Virtual track %s: its edits address rows of the iterator (a 'row' table), so the iterator must be a data frame of intervals, the one given as the intervals too: gextract(expr, lib, iterator = lib)", name
        ), call. = FALSE)
    }
    same <- is.data.frame(intervals) && all(cols %in% colnames(intervals)) && nrow(intervals) == nrow(iterator)
    if (same) {
        a <- tryCatch(.gnormalize_chrom_names(intervals[, cols]), error = function(e) NULL)
        b <- tryCatch(.gnormalize_chrom_names(iterator[, cols]), error = function(e) NULL)
        same <- !is.null(a) && !is.null(b) && all(as.character(a$chrom) == as.character(b$chrom)) &&
            isTRUE(all(a$start == b$start)) && isTRUE(all(a$end == b$end))
    }
    if (!same) {
        stop(sprintf(
            "Virtual track %s: its edits address rows of the iterator (a 'row' table), so the intervals of the query must be the iterator itself: gextract(expr, lib, iterator = lib). Other intervals cut and merge the iterator's rows", name
        ), call. = FALSE)
    }
    .gvtrack_edits_literal_rows(var$edits, iterator, var$anchor, name)
}

# How far from its row an edit of the virtual track may lie before the query warns (.gvtrack_edits_warn_far)
.gvtrack_edits_far <- function(var) {
    .GVTRACK_EDIT_FAR + max(abs(c(var$itr$sshift, var$itr$eshift, 0)), na.rm = TRUE)
}

# For gextract: makes the 'row' tables of the virtual tracks that the expressions name literal
# against the query's iterator and leaves them in GVTRACK_ROW_EDITS, by virtual track name, as
# the columns row (counted from 0), chrom, start, end and seq. Virtual tracks that hold one table
# with one anchor get one literal table (the same object), made once. The scan of this gextract
# takes them from there and hides the variable (IntervUtils::row_edits), so they are the edits
# of this query's scan only: a query that R code of the scan starts does not see them. Returns
# NULL when no expression names such a virtual track, else a function that removes what is left;
# the caller calls it when the query is over.
.gvtrack_edits_set_rows <- function(exprs, intervals, iterator) {
    names <- .gvtrack_edits_in_exprs(exprs)
    if (!length(names)) {
        return(NULL)
    }
    vtracks <- get("GVTRACKS", envir = .misha)[[get("GWD", envir = .misha)]]
    names <- names[vapply(names, function(name) .gvtrack_edits_by_row(vtracks[[name]]), logical(1))]
    if (!length(names)) {
        return(NULL)
    }
    rows <- list()
    made <- list() # the tables made so far: list(var, literal, rows)
    for (name in names) {
        var <- vtracks[[name]]
        same <- Find(function(m) identical(m$var$edits, var$edits) && identical(m$var$anchor, var$anchor), made)
        if (is.null(same)) {
            literal <- .gvtrack_edits_query_rows(name, var, intervals, iterator)
            same <- list(var = var, literal = literal, rows = data.frame(
                row = as.numeric(literal$row - 1), chrom = literal$chrom, start = as.numeric(literal$start),
                end = as.numeric(literal$end), seq = literal$seq, stringsAsFactors = FALSE
            ))
            made[[length(made) + 1]] <- same
        }
        .gvtrack_edits_warn_far(same$literal, iterator, .gvtrack_edits_far(var), name)
        rows[[name]] <- same$rows
    }
    prev <- .gvtrack_edits_row_edits()
    assign("GVTRACK_ROW_EDITS", rows, envir = .misha)
    function() {
        # what function sources looked this query's edits up by
        cached <- intersect(names, ls(.gvtrack_function_edits_cache))
        rm(list = cached, envir = .gvtrack_function_edits_cache)
        if (is.null(prev)) {
            if (exists("GVTRACK_ROW_EDITS", envir = .misha, inherits = FALSE)) {
                rm("GVTRACK_ROW_EDITS", envir = .misha)
            }
        } else {
            assign("GVTRACK_ROW_EDITS", prev, envir = .misha)
        }
    }
}

# The literal edits that a gextract left and its scan has not taken yet (NULL otherwise)
.gvtrack_edits_row_edits <- function() {
    if (exists("GVTRACK_ROW_EDITS", envir = .misha, inherits = FALSE)) get("GVTRACK_ROW_EDITS", envir = .misha) else NULL
}

# The bases of windows with literal edits applied, as a sequence virtual track with edits reads a
# piece: 'windows' are intervals of one length, 'edits' a data frame of literal edits (window,
# counted from 1, start, end, seq) on each window's chromosome, 'anchor' "left", "right" or
# "center". One string per window; positions outside the chromosome are N. For the tests.
.gseq_edited <- function(windows, edits = NULL, anchor = "left") {
    if (is.null(edits)) {
        edits <- data.frame(window = numeric(0), start = numeric(0), end = numeric(0), seq = character(0))
    }
    length <- if (nrow(windows)) unique(windows$end - windows$start) else 0
    if (length(length) != 1) {
        stop("windows must have one length", call. = FALSE)
    }
    .gcall(
        "C_gseq_edited", as.character(.gchroms(as.character(windows$chrom))), as.numeric(windows$start), as.numeric(length),
        as.numeric(edits$start), as.numeric(edits$end), as.character(edits$seq), as.numeric(edits$window),
        match(anchor, .GVTRACK_EDIT_ANCHORS) - 1L, .misha_env()
    )
}
