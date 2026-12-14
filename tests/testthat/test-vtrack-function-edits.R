# Function sources of virtual tracks with edits=: the function is called with the literal edits
# of each of its rows and applies them itself.

# Re-roots into a database of its own (the examples database: chr1, chr2 and chrX); hands this
# process's overlay back to the next file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()
gdb.init_examples(tempfile("fn_vtrack_edits_"))

fe_columns <- c("row", "chrom", "start", "end", "op", "seq")
fe_rows <- data.frame(
    chrom = c("chr1", "chr1", "chr1", "chr2"), start = c(1000, 5000, 9000, 295000),
    end = c(1200, 5200, 9200, 295200), stringsAsFactors = FALSE
)

# Edits tables as the gseq.edit.* functions make them: `by` is list(chrom = ) or list(row = ).
fe_seq_edits <- function(by, start, end, seq) {
    data.frame(by, start = start, end = end, op = "seq", seq = seq, stringsAsFactors = FALSE)
}

# An implant in the second row, an insertion at the end of the third, a deletion in no row and
# an implant on chr2 that starts where the fourth row ends.
fe_edits <- function() {
    rbind(
        fe_seq_edits(list(chrom = c("chr1", "chr2")), c(5010, 295200), c(5014, 295203), c("GGGG", "CCC")),
        fe_seq_edits(list(chrom = "chr1"), 9200, 9200, "ACGT"),
        fe_seq_edits(list(chrom = "chr1"), 20000, 20010, "")
    )
}

# A function source that keeps the arguments of each call: calls() gives them.
fe_recorder <- function() {
    calls <- list()
    f <- function(intervals, edits = NULL) {
        calls[[length(calls) + 1]] <<- list(rows = intervals, edits = edits)
        numeric(nrow(intervals))
    }
    list(f = f, calls = function() calls, clear = function() calls <<- list())
}

fe_spans <- function(calls) {
    e <- do.call(rbind, lapply(calls, function(c) c$edits))
    sort(unique(sprintf("%s:%.0f-%.0f:%s", e$chrom, e$start, e$end, e$seq)))
}

# The bases of each interval with the literal edits of its row applied and the left end kept in
# place, upper case.
fe_apply_left <- function(intervals, edits) {
    vapply(seq_len(nrow(intervals)), function(i) {
        chrom <- as.character(intervals$chrom[i])
        s <- intervals$start[i]
        len <- intervals$end[i] - s
        e <- edits[edits$row == i, , drop = FALSE]
        e <- e[order(e$start, e$end > e$start), , drop = FALSE]
        size <- gintervals.all()$end[match(chrom, gintervals.all()$chrom)]
        to <- min(size, intervals$end[i] + sum(e$end - e$start))
        ref <- toupper(gseq.extract(gintervals(chrom, s, to)))
        out <- ""
        at <- s
        for (k in seq_len(nrow(e))) {
            if (e$end[k] < s || e$start[k] > to) next
            a <- max(e$start[k], s)
            out <- paste0(out, substr(ref, at - s + 1, a - s), toupper(e$seq[k]))
            at <- max(at, min(e$end[k], to))
        }
        substr(paste0(out, substr(ref, at - s + 1, nchar(ref))), 1, len)
    }, "")
}

fe_gc_fraction <- function(seqs) nchar(gsub("[^GC]", "", seqs)) / nchar(seqs)

# Three copies of two loci and a row table: row 1 as the reference, an implant and an insertion
# in rows 2 and 5, a deletion in row 3, an implant outside row 4 and nothing in row 6.
fe_library <- function() {
    lib <- fe_rows[rep(c(2, 4), each = 3), ]
    rownames(lib) <- NULL
    ed <- rbind(
        fe_seq_edits(list(row = c(2, 5)), lib$start[c(2, 5)] + 20, lib$start[c(2, 5)] + 24, c("GGGG", "CCCC")),
        fe_seq_edits(list(row = c(2, 5)), lib$start[c(2, 5)] + 90, lib$start[c(2, 5)] + 90, c("GCGCG", "GG")),
        fe_seq_edits(list(row = 3), lib$start[3] + 50, lib$start[3] + 80, ""),
        fe_seq_edits(list(row = 4), lib$end[4] + 500, lib$end[4] + 503, "GGG")
    )
    list(lib = lib, ed = ed)
}

test_that("the function is called with the edits that meet its rows", {
    withr::defer(gvtrack.clear())
    rec <- fe_recorder()
    gvtrack.create("f_ko", rec$f, edits = fe_edits())
    info <- gvtrack.info("f_ko")
    expect_null(info$edits.by) # internal
    expect_equal(.gvtrack.get("f_ko")$edits.by, "chrom")
    expect_equal(info$anchor, "center")
    gextract("f_ko", fe_rows, iterator = fe_rows)
    calls <- rec$calls()
    expect_gt(length(calls), 0)
    for (call in calls) {
        edits <- call$edits
        expect_identical(colnames(edits), fe_columns)
        expect_identical(rownames(edits), as.character(seq_len(nrow(edits))))
        expect_true(all(edits$op == "seq"))
        expect_false(is.unsorted(edits$row))
        r <- call$rows[edits$row, ] # every edit given meets its row of the call
        expect_equal(as.character(r$chrom), edits$chrom)
        expect_true(all(r$start <= edits$end & r$end >= edits$start))
    }
    # the deletion at 20000 meets no row; an edit that touches a row's end is given
    expect_equal(fe_spans(calls), sort(c("chr1:5010-5014:GGGG", "chr1:9200-9200:ACGT", "chr2:295200-295203:CCC")))
})

test_that("rows far from every edit get an empty table", {
    withr::defer(gvtrack.clear())
    rec <- fe_recorder()
    gvtrack.create("f_ko", rec$f, edits = fe_edits())
    gextract("f_ko", fe_rows[1, ], iterator = fe_rows[1, ])
    calls <- rec$calls()
    expect_gt(length(calls), 0)
    for (call in calls) {
        expect_identical(colnames(call$edits), fe_columns)
        expect_equal(nrow(call$edits), 0)
    }
})

test_that("overlapping rows and shifts", {
    withr::defer(gvtrack.clear())
    rec <- fe_recorder()
    gvtrack.create("f_ko", rec$f, edits = fe_edits(), sshift = -100, eshift = 100)
    rows <- data.frame(chrom = "chr1", start = c(4950, 5000), end = c(5100, 5005))
    gextract("f_ko", rows, iterator = rows)
    calls <- rec$calls()
    expect_equal(fe_spans(calls), "chr1:5010-5014:GGGG")
    # an edit that meets two rows of a call is there once for each
    both <- Filter(function(c) nrow(c$rows) == 2, calls)
    expect_gt(length(both), 0)
    for (call in both) expect_equal(call$edits$row, c(1, 2))
    # the shifted row [19900, 20000) only touches the deletion [20000, 20010)
    rec$clear()
    rows <- data.frame(chrom = "chr1", start = 19850, end = 19900)
    gextract("f_ko", rows, iterator = rows)
    expect_equal(fe_spans(rec$calls()), "chr1:20000-20010:")
})

test_that("a function cannot change the edits of the virtual track", {
    withr::defer(gvtrack.clear())
    f <- function(intervals, edits = NULL) {
        edits <- edits[0, ]
        numeric(nrow(intervals))
    }
    rec <- fe_recorder()
    gvtrack.create("f_ko", f, edits = fe_edits())
    gextract("f_ko", fe_rows, iterator = fe_rows)
    gvtrack.create("g_ko", rec$f, edits = fe_edits())
    gextract("f_ko", "g_ko", fe_rows, iterator = fe_rows)
    expect_equal(sum(vapply(rec$calls(), function(c) nrow(c$edits), 1L)), 3)
})

test_that("edits are refused without an edits parameter", {
    withr::defer(gvtrack.clear())
    funcs <- list(
        no_param = function(intervals) numeric(nrow(intervals)),
        no_default = function(intervals, edits) numeric(nrow(intervals)),
        only_dots = function(intervals, ...) numeric(nrow(intervals))
    )
    for (f in funcs) {
        expect_error(gvtrack.create("f_ko", f, edits = fe_edits()), "Virtual track f_ko: .*parameter named edits")
    }
    expect_false("f_ko" %in% gvtrack.ls())
})

test_that("anchor is passed only to a function that has the parameter", {
    withr::defer(gvtrack.clear())
    got <- list()
    with_anchor <- function(intervals, edits = NULL, anchor = "unset") {
        got$anchor <<- list(anchor)
        numeric(nrow(intervals))
    }
    without <- function(intervals, edits = NULL, ...) {
        got$dots <<- list(...)
        numeric(nrow(intervals))
    }
    gvtrack.create("a", with_anchor, edits = fe_edits())
    gvtrack.create("b", with_anchor, edits = fe_edits(), anchor = "right")
    gvtrack.create("c", without, edits = fe_edits(), anchor = "right")
    gvtrack.create("d", with_anchor, edits = fe_edits()[1:2, ], anchor = NULL)
    gextract("a", fe_rows, iterator = fe_rows)
    expect_identical(got$anchor, list("center"))
    gextract("b", fe_rows, iterator = fe_rows)
    expect_identical(got$anchor, list("right"))
    gextract("c", fe_rows, iterator = fe_rows)
    expect_identical(got$dots, list())
    gextract("d", fe_rows, iterator = fe_rows)
    expect_identical(got$anchor, list(NULL))
})

test_that("no edits argument without edits", {
    withr::defer(gvtrack.clear())
    got <- list()
    f <- function(intervals, edits = "unset", anchor = "unset", ...) {
        got[[length(got) + 1]] <<- list(edits, anchor, list(...))
        numeric(nrow(intervals))
    }
    gvtrack.create("f", f)
    gextract("f", fe_rows, iterator = fe_rows)
    expect_gt(length(got), 0)
    for (g in got) expect_identical(g, list("unset", "unset", list()))
})

test_that("anchor is checked, and refused without edits", {
    withr::defer(gvtrack.clear())
    rec <- fe_recorder()
    expect_error(gvtrack.create("f", rec$f, anchor = "left"), "Virtual track f: anchor applies only with edits")
    expect_error(gvtrack.create("f", rec$f, anchor = NULL), "anchor applies only with edits")
    expect_error(gvtrack.create("f", rec$f, edits = fe_edits(), anchor = "middle"), "Virtual track f: anchor must be")
    expect_error(gvtrack.create("f", "dense_track", "avg", anchor = "left"), "anchor applies only with edits")
    expect_error(gvtrack.create("f", "dense_track", "avg", edits = fe_edits()), "Virtual track f: edits apply only")
    expect_false("f" %in% gvtrack.ls())
})

test_that("a row table gives each row its edits", {
    withr::defer(gvtrack.clear())
    l <- fe_library()
    rec <- fe_recorder()
    gvtrack.create("f_lib", rec$f, edits = l$ed)
    expect_equal(.gvtrack.get("f_lib")$edits.by, "row")
    res <- gextract("f_lib", l$lib, iterator = l$lib)
    expect_equal(nrow(res), nrow(l$lib))
    got <- list()
    for (call in rec$calls()) {
        edits <- call$edits
        expect_identical(colnames(edits), fe_columns)
        r <- call$rows[edits$row, ] # row is the position in the call's intervals
        expect_equal(as.character(r$chrom), edits$chrom)
        expect_true(all(r$start <= edits$end & r$end >= edits$start))
        n <- tabulate(edits$row, nbins = nrow(call$rows))
        for (i in seq_len(nrow(call$rows))) {
            key <- paste(call$rows$chrom[i], call$rows$start[i])
            got[[key]] <- c(got[[key]], n[i])
        }
    }
    # per locus, the copies have 0, 2 and 1 or 0, 2 and 0 edits; the edit outside row 4 is not given
    expect_equal(sort(got[["chr1 5000"]]), c(0, 1, 2))
    expect_equal(sort(got[["chr2 295000"]]), c(0, 0, 2))
})

test_that("a row table equals chrom tables row by row", {
    withr::defer(gvtrack.clear())
    gc <- function(intervals, edits = NULL, anchor = "left") {
        if (is.null(edits)) edits <- data.frame(row = numeric(0), start = numeric(0), end = numeric(0), seq = character(0))
        fe_gc_fraction(fe_apply_left(intervals, edits))
    }
    l <- fe_library()
    gvtrack.create("gc_lib", gc, edits = l$ed, anchor = "left")
    res <- gextract("gc_lib", l$lib, iterator = l$lib)
    res <- res[order(res$intervalID), ]
    expect_equal(nrow(res), nrow(l$lib))
    want <- vapply(seq_len(nrow(l$lib)), function(r) {
        one <- l$lib[r, ]
        mine <- l$ed[l$ed$row == r, ]
        if (nrow(mine)) {
            mine$row <- NULL
            gvtrack.create("gc_one", gc, edits = cbind(chrom = one$chrom, mine, stringsAsFactors = FALSE), anchor = "left")
        } else {
            gvtrack.create("gc_one", gc)
        }
        gextract("gc_one", one, iterator = one)$gc_one
    }, 0)
    expect_identical(res$gc_lib, want)
    expect_equal(length(unique(want[1:3])), 3) # the copies of a locus differ
})

test_that("a row table is applied by gextract alone, with the iterator as the intervals", {
    withr::defer(gvtrack.clear())
    l <- fe_library()
    rec <- fe_recorder()
    gvtrack.create("f_lib", rec$f, edits = l$ed)
    expect_error(gextract("f_lib", gintervals(1, 0, 10000), iterator = l$lib), "Virtual track f_lib: .*'row' table")
    expect_error(gextract("f_lib", l$lib, iterator = 100), "Virtual track f_lib: .*'row' table")
    expect_error(gsummary("f_lib", l$lib, iterator = l$lib), "Virtual track f_lib: .*'row' table")
    expect_error(gscreen("f_lib > 0", l$lib, iterator = l$lib), "Virtual track f_lib: .*'row' table")
    expect_error(gquantiles("f_lib", 0.5, l$lib, iterator = l$lib), "Virtual track f_lib: .*'row' table")
    expect_error(gextract("f_lib", l$lib[1:3, ], iterator = l$lib[1:3, ]), "Virtual track f_lib: edits address row 5")
    # the query's edits are dropped when it ends
    gextract("f_lib", l$lib, iterator = l$lib)
    expect_error(gsummary("f_lib", l$lib, iterator = l$lib), "'row' table")
    # the same rows given apart from the iterator are the iterator's rows
    alias <- transform(l$lib, chrom = sub("chr", "", chrom))
    expect_equal(nrow(gextract("f_lib", alias, iterator = l$lib)), nrow(l$lib))
})

test_that("a row table is checked when the virtual track is created and at the query", {
    withr::defer(gvtrack.clear())
    l <- fe_library()
    rec <- fe_recorder()
    expect_error(gvtrack.create("f", rec$f, edits = transform(l$ed, row = row + 0.5)), "Virtual track f: the 'row' column of edits must hold whole numbers")
    expect_error(gvtrack.create("f", rec$f, edits = l$ed[, c("row", "start", "end")]), "Virtual track f: edits need a 'op' column")
    expect_error(gvtrack.create("f", rec$f, edits = l$ed[, c("start", "end", "op", "seq")]), "edits need a 'chrom' column .* or a 'row' column")
    expect_error(gvtrack.create("f", rec$f, edits = list(1)), "Virtual track f: edits must be a data frame")
    expect_error(gvtrack.create("f", rec$f, edits = transform(l$ed, op = "swap")), "Virtual track f: unknown edit op 'swap'")
    # edits far from the row they address: a warning at the query
    far <- fe_seq_edits(list(row = 1), l$lib$start[1] + 50000, l$lib$start[1] + 50003, "GGG")
    gvtrack.create("f", rec$f, edits = far)
    expect_warning(gextract("f", l$lib, iterator = l$lib), "Virtual track f: 1 of 1 edits are far from the iterator row they address")
    # overlapping edits of one row are reported at the query
    clash <- fe_seq_edits(list(row = c(1, 1)), l$lib$start[1] + c(10, 12), l$lib$start[1] + c(14, 16), c("GGGG", "CCCC"))
    gvtrack.create("f", rec$f, edits = clash)
    expect_error(gextract("f", l$lib, iterator = l$lib), "Virtual track f: edits of row 1 overlap")
})

test_that("gextract.variants refuses a function source with edits", {
    withr::defer(gvtrack.clear())
    f <- function(intervals, edits = NULL, variants = NULL) numeric(nrow(intervals))
    gvtrack.create("f_ko", f, edits = fe_edits())
    expect_error(
        gextract.variants("f_ko", fe_rows[2, ], iterator = fe_rows[2, ]),
        "virtual track f_ko has edits of its own"
    )
    # the edits are named before a missing variants parameter
    gvtrack.create("f_ko", function(intervals, edits = NULL) numeric(nrow(intervals)), edits = fe_edits())
    expect_error(
        gextract.variants("f_ko", fe_rows[2, ], iterator = fe_rows[2, ]),
        "virtual track f_ko has edits of its own"
    )
})

test_that("a function that applies the edits", {
    withr::defer(gvtrack.clear())
    gc <- function(intervals, edits = NULL, anchor = "left") {
        if (is.null(edits)) edits <- data.frame(row = numeric(0), start = numeric(0), end = numeric(0), seq = character(0))
        fe_gc_fraction(fe_apply_left(intervals, edits))
    }
    ed <- fe_edits()
    gvtrack.create("gc", gc)
    gvtrack.create("gc_ko", gc, edits = ed, anchor = "left")
    res <- gextract("gc", "gc_ko", fe_rows, iterator = fe_rows)

    # by hand: the edits table itself, each edit on the rows it meets
    by_row <- do.call(rbind, lapply(seq_len(nrow(fe_rows)), function(i) {
        e <- ed[ed$chrom == fe_rows$chrom[i] & ed$start <= fe_rows$end[i] & ed$end >= fe_rows$start[i], ]
        cbind(row = rep(i, nrow(e)), e)
    }))
    want <- fe_gc_fraction(fe_apply_left(fe_rows, by_row))
    ref <- fe_gc_fraction(toupper(gseq.extract(fe_rows)))
    float <- function(x) gextract("v", fe_rows, iterator = fe_rows)$v # one float per interval
    gvtrack.create("v", function(d) want)
    expect_identical(res$gc_ko, float())
    gvtrack.create("v", function(d) ref)
    expect_identical(res$gc, float())
    expect_true(any(res$gc_ko != res$gc))
})

test_that("a bin iterator and the other functions pass the edits", {
    withr::defer(gvtrack.clear())
    rec <- fe_recorder()
    gvtrack.create("f_ko", rec$f, edits = fe_edits())
    gextract("f_ko", gintervals(1, 4000, 6000), iterator = 500)
    expect_equal(fe_spans(rec$calls()), "chr1:5010-5014:GGGG")
    for (query in list(
        function() gsummary("f_ko", gintervals(1, 4000, 6000), iterator = 500),
        function() gscreen("f_ko == 0", gintervals(1, 4000, 6000), iterator = 500),
        function() gquantiles("f_ko", 0.5, gintervals(1, 4000, 6000), iterator = 500)
    )) {
        rec$clear()
        query()
        expect_equal(fe_spans(rec$calls()), "chr1:5010-5014:GGGG")
    }
})

test_that("the edits reach the function in the forked processes of multitasking", {
    withr::defer(gvtrack.clear())
    withr::local_options(list(gmultitasking = TRUE, gmin.scope4process = 1000, gmax.processes = 4, gmax.processes2core = 4))
    ed <- rbind(fe_edits(), fe_seq_edits(list(chrom = "chrX"), 150000, 150004, "GGGG"))
    count <- function(intervals, edits = NULL) tabulate(edits$row, nbins = nrow(intervals)) + (Sys.getpid() %% 512) * 16
    gvtrack.create("n", count, edits = ed)
    multi <- gextract("n", gintervals.all(), iterator = 5)
    expect_gt(length(unique(multi$n %/% 16)), 1)
    expect_false((Sys.getpid() %% 512) %in% (multi$n %/% 16))
    options(gmultitasking = FALSE)
    single <- gextract("n", gintervals.all(), iterator = 5)
    expect_equal(multi$n %% 16, single$n %% 16)
    # the 5 bp bins that meet or touch each edit: 2 for an implant or an insertion, 4 for the deletion
    expect_equal(sum(single$n %% 16), 2 + 2 + 4 + 2 + 2)
})

# ------------------------------------------------------------------- the edits a row is given

test_that("a row that meets a deletion also gets the edits the deletion pulls into it", {
    meeting <- misha:::.gvtrack_function_edits_meeting
    ed <- data.frame(
        chrom = "chr1", start = c(100, 150, 205, 230, 400), end = c(100, 180, 208, 232, 401),
        seq = c("AC", "", "GGG", "", "T"), stringsAsFactors = FALSE
    )
    rows <- data.frame(chrom = c("chr1", "chr1", "chr1", "chr2"), start = c(0, 120, 300, 120), end = c(90, 200, 350, 200))
    got <- meeting(ed, rows)
    expect_identical(colnames(got), fe_columns)
    # row 1 meets nothing; row 2 meets the deletion of 30 bases, which brings [200, 230) into
    # view: the implant at 205 and the deletion at 230, whose 2 bases reach no further edit;
    # the insertion at 100 lies within 30 bases of its start; row 3 and the chr2 row meet nothing
    expect_equal(got$row, rep(2, 4))
    expect_equal(got$start, c(100, 150, 205, 230))
    expect_equal(got$seq, c("AC", "", "GGG", ""))
    # an insertion touches the row that ends or starts at its position
    rows <- data.frame(chrom = "chr1", start = c(50, 100), end = c(100, 120))
    got <- meeting(ed, rows)
    expect_equal(got$row, c(1, 2))
    expect_equal(got$start, c(100, 100))
    # no edits, no rows
    expect_equal(nrow(meeting(ed[0, ], rows)), 0)
    expect_identical(colnames(meeting(ed[0, ], rows)), fe_columns)
    expect_equal(nrow(meeting(ed, rows[0, ])), 0)
})

test_that("the edits a row is given equal a search row by row", {
    meeting <- misha:::.gvtrack_function_edits_meeting
    slow <- function(ed, rows) {
        do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
            mine <- which(ed$chrom == rows$chrom[i])
            e <- ed[mine, ]
            touch <- e$end >= rows$start[i] & e$start <= rows$end[i]
            if (!any(touch)) {
                return(NULL)
            }
            repeat {
                reach <- sum(pmax(e$end - e$start - nchar(e$seq), 0)[touch])
                more <- e$end >= rows$start[i] - reach & e$start <= rows$end[i] + reach
                if (identical(more, touch)) break
                touch <- more
            }
            data.frame(row = i, chrom = e$chrom[touch], start = e$start[touch], end = e$end[touch], stringsAsFactors = FALSE)
        }))
    }
    set.seed(60427)
    for (rep in 1:20) {
        n <- 60
        chrom <- sort(sample(c("chr1", "chr2"), n, replace = TRUE))
        gap <- sample(0:40, n, replace = TRUE)
        len <- sample(0:25, n, replace = TRUE)
        start <- unlist(tapply(gap + len, chrom, cumsum)) - len
        ed <- data.frame(
            chrom = chrom, start = start, end = start + len,
            seq = strrep("A", pmax(0, len + sample(-25:3, n, replace = TRUE))), stringsAsFactors = FALSE
        )
        ed <- ed[ed$end > ed$start | nchar(ed$seq) > 0, ]
        rs <- sample(0:800, 40, replace = TRUE)
        rows <- data.frame(chrom = sample(c("chr2", "chr1", "chrX"), 40, replace = TRUE), start = rs, end = rs + sample(1:60, 40, replace = TRUE))
        got <- meeting(ed, rows)
        want <- slow(ed, rows)
        expect_equal(got[, c("row", "chrom", "start", "end")], want, ignore_attr = TRUE)
    }
})

# --------------------------------------------------------------------------- literal edits

test_that("the edits of a chrom table are made literal when the virtual track is created", {
    withr::defer(gvtrack.clear())
    rec <- fe_recorder()
    ref <- gseq.extract(gintervals(1, 5010, 5030))
    ed <- rbind(
        cbind(fe_seq_edits(list(chrom = "1"), 5010, 5014, "acgt"), chrom_src = NA, start_src = NA, end_src = NA, strand_src = NA),
        data.frame(chrom = "chr1", start = 5020, end = 5026, op = "revcomp", seq = NA, chrom_src = NA, start_src = NA, end_src = NA, strand_src = NA),
        data.frame(chrom = "chr2", start = 100, end = 100, op = "copy", seq = NA, chrom_src = "chr1", start_src = 5010, end_src = 5016, strand_src = -1),
        data.frame(chrom = "chr1", start = 300, end = 300, op = "seq", seq = "", chrom_src = NA, start_src = NA, end_src = NA, strand_src = NA)
    )
    gvtrack.create("f", rec$f, edits = ed)
    lit <- gvtrack.info("f")$edits
    expect_identical(colnames(lit), c("chrom", "start", "end", "seq"))
    # sorted by chromosome and start; the edit that replaces nothing by nothing is dropped
    expect_equal(lit$chrom, c("chr1", "chr1", "chr2"))
    expect_equal(lit$start, c(5010, 5020, 100))
    expect_equal(lit$end, c(5014, 5026, 100))
    # an edit that keeps the length has the case of the reference it replaces
    case_of <- function(seq, ref) paste(ifelse(strsplit(ref, "")[[1]] %in% letters, tolower(strsplit(seq, "")[[1]]), strsplit(seq, "")[[1]]), collapse = "")
    expect_equal(lit$seq[1], case_of("ACGT", substr(ref, 1, 4)))
    expect_equal(toupper(lit$seq[2]), toupper(grevcomp(substr(ref, 11, 16))))
    expect_equal(lit$seq[2], case_of(toupper(grevcomp(substr(ref, 11, 16))), substr(ref, 11, 16)))
    # an insertion is upper case: the reverse complement of the source
    expect_equal(lit$seq[3], toupper(grevcomp(substr(ref, 1, 6))))

    # anchor = NULL: every edit keeps the length, over the wider of its span and its bases
    ins_del <- rbind(
        fe_seq_edits(list(chrom = "chr1"), 5010, 5010, "GGG"),
        fe_seq_edits(list(chrom = "chr1"), 5020, 5024, "")
    )
    gvtrack.create("f", rec$f, edits = ins_del, anchor = NULL)
    lit <- gvtrack.info("f")$edits
    expect_equal(lit$start, c(5010, 5020))
    expect_equal(lit$end, c(5013, 5024))
    expect_equal(toupper(lit$seq), c("GGG", toupper(substr(ref, 15, 18))))
    expect_null(gvtrack.info("f")$anchor)
})

test_that("edits that cannot be made literal are refused", {
    withr::defer(gvtrack.clear())
    rec <- fe_recorder()
    size <- gintervals.all()$end[1]
    expect_error(
        gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = "chr1"), c(100, 102), c(104, 106), c("AAAA", "CCCC"))),
        "Virtual track f: edits of chromosome chr1 overlap: \\[100, 104\\) and \\[102, 106\\)"
    )
    expect_error(
        gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = "chr1"), c(100, 102), c(100, 103), c("AAAA", "C")), anchor = NULL),
        "overlap: .*with anchor = NULL an edit covers the wider of its span and its bases"
    )
    expect_error(gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = "chr1"), 104, 100, "A")), "the edit \\[104, 100\\) of chromosome chr1 has end < start")
    expect_error(gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = "chr1"), size - 2, size + 2, "ACGT")), "is not inside its chromosome")
    expect_error(gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = "chr9"), 100, 104, "ACGT")), "an edit on chromosome chr9, which is not in the genome")
    expect_error(gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = "chr1"), 100, 104, "ACXT")), "bases must be A, C, G, T or N")
    expect_error(gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = "chr1"), 100.5, 104, "ACGT")), "positions must be whole numbers")
    expect_error(gvtrack.create("f", rec$f, edits = fe_seq_edits(list(chrom = NA), 100, 104, "ACGT")), "the 'chrom' column of edits has missing values")
    expect_error(
        gvtrack.create("f", rec$f, edits = data.frame(chrom = "chr1", start = 100, end = 110, op = "copy", stringsAsFactors = FALSE)),
        "edits with op 'copy' need a 'chrom_src' column"
    )
    expect_false("f" %in% gvtrack.ls())
})
