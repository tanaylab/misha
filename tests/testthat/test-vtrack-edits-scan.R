# Edits and the scan of a query: whose edits a row table's are, what the scan shares between
# virtual tracks, and reads at the end of a short sequence file.

restore_groot_on_exit()

scan_lib <- function() {
    data.frame(chrom = c("chr2", "chr1", "chr1", "chr2", "chr1", "chr1"), start = c(5200, 3000, 1000, 9000, 7000, 12000), end = c(5400, 3200, 1260, 9100, 7150, 12080))
}

scan_row_table <- function(lib, rows = seq_len(nrow(lib)), seq = "ACACACACAC") {
    edits_table(lib$start[rows] + 10, lib$start[rows] + 10 + nchar(seq), "seq", seq, row = rows)
}

test_that("gextract.matrix and gextract.windows refuse a row table before they make their bins", {
    local_edits_genome()
    gvtrack.create("v", NULL, "kmer.count", kmer = "AC", edits = edits_table(105, 109, "seq", "ACAC", row = 1))
    named <- "Virtual track v: its edits address rows of the iterator"
    # starts off the grid of the bins, where the bins are both the intervals and the iterator
    expect_error(gextract.matrix("v", intervals = gintervals(1, 101, 121), iterator = 10), named)
    expect_error(gextract.matrix("v", intervals = gintervals(1, 100, 120), iterator = 10), named)
    expect_error(gextract.matrix("v + 1", "v", intervals = gintervals(1, 101, 121), iterator = 10), named)
    for (start in c(1000, 1001)) {
        expect_error(
            gextract.windows(data.frame(chrom = "chr1", start = start, end = start + 100), tracks = "v", width = 100, binsize = 10, sequence = FALSE),
            named
        )
    }
    # a chrom table is read by both
    gvtrack.create("c", NULL, "kmer.count", kmer = "AC", edits = edits_table(105, 109, "seq", "ACAC", chrom = "chr1"))
    gvtrack.create("p", NULL, "kmer.count", kmer = "AC")
    m <- gextract.matrix("c", "p", intervals = gintervals(1, 101, 121), iterator = 10)
    expect_equal(dim(m), c(1, 2, 2))
    expect_gt(m[1, 1, 1], m[1, 1, 2])
})

test_that("the virtual tracks with edits of an expression are found as the scan finds them", {
    local_edits_genome()
    ed <- edits_table(105, 109, "seq", "ACAC", chrom = "chr1")
    gvtrack.create("v", NULL, "kmer.count", kmer = "AC", edits = ed)
    gvtrack.create("a.v", NULL, "kmer.count", kmer = "AC", edits = ed)
    gvtrack.create("plain", NULL, "kmer.count", kmer = "AC")
    expect_equal(.gvtrack_edits_in_exprs("v + 1"), "v")
    expect_equal(.gvtrack_edits_in_exprs(c("plain", "log(v)", "v * 2")), "v")
    expect_equal(sort(.gvtrack_edits_in_exprs(c("a.v", "v"))), c("a.v", "v"))
    expect_equal(.gvtrack_edits_in_exprs("a.v"), "a.v")
    expect_equal(.gvtrack_edits_in_exprs(c("vv", "v2", "plain", "x.v.y")), character(0))
    expect_equal(.gvtrack_edits_in_exprs(character(0)), character(0))
})

test_that("a query started by the R code of a scan does not get the row edits of that scan", {
    local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    lib <- scan_lib()
    other <- lib[c(2, 1), ]
    gvtrack.create("kr", NULL, "kmer.count", kmer = "AC", edits = scan_row_table(lib))
    named <- "Virtual track kr: its edits address rows of the iterator"
    row_edits_left <- function() exists("GVTRACK_ROW_EDITS", envir = misha:::.misha, inherits = FALSE)

    # from a function source
    gvtrack.create("fv", function(iv) rep(gsummary("kr", other, iterator = other)[["Sum"]], nrow(iv)))
    expect_error(gextract("fv", "kr", intervals = lib, iterator = lib), named)
    expect_false(row_edits_left())
    expect_error(gextract("kr", "fv", intervals = lib, iterator = lib), named)

    # from an R function of a track expression
    peek <- function(x) {
        gsummary("kr", other, iterator = other)
        x
    }
    expect_error(gextract("peek(kr)", intervals = lib, iterator = lib), named)
    expect_false(row_edits_left())

    # a gextract of its own inside the scan has its own row edits, and the scan keeps its own
    one <- lib[3, ]
    gvtrack.create("k1", NULL, "kmer.count", kmer = "AC", edits = scan_row_table(one, seq = "ACACACACACACACAC"))
    inner <- gextract("k1", intervals = one, iterator = one)$k1
    gvtrack.create("nested", function(iv) rep(gextract("k1", intervals = one, iterator = one)$k1, nrow(iv)))
    gvtrack.create("fr", function(iv, edits = NULL) as.numeric(table(factor(edits$row, levels = seq_len(nrow(iv))))), edits = edits_table(lib$start[c(1, 3, 3, 6)] + c(10, 10, 30, 10), lib$start[c(1, 3, 3, 6)] + c(11, 11, 32, 12), "seq", c("A", "C", "", "GG"), row = c(1, 3, 3, 6)))
    alone <- gextract("kr", "fr", intervals = lib, iterator = lib)
    withr::local_options(list(gbuf.size = 2))
    got <- gextract("kr", "nested", "fr", intervals = lib, iterator = lib)
    expect_equal(got$kr, alone$kr)
    expect_equal(got$fr, alone$fr)
    expect_equal(edits_by_row(got, "fr", nrow(lib)), c(1, 0, 2, 0, 0, 1))
    expect_equal(got$nested, rep(inner, nrow(lib)))
    expect_false(row_edits_left())
})

test_that("a function source with a row table is refused when the scan starts, whatever its intervals", {
    local_edits_genome()
    lib <- scan_lib()
    calls <- 0
    gvtrack.create("fe", function(iv, edits = NULL) {
        calls <<- calls + 1
        iv$start
    }, edits = scan_row_table(lib))
    # shifts that leave no interval: the function is never called
    gvtrack.iterator("fe", sshift = 500, eshift = -500)
    named <- "Virtual track fe: its edits address rows of the iterator"
    expect_error(gsummary("fe", lib, iterator = lib), named)
    expect_error(gscreen("is.na(fe)", lib, iterator = lib), named)
    expect_error(gextract("fe", intervals = lib[1:3, ], iterator = lib), "the intervals of the query must be the iterator itself")
    expect_equal(calls, 0)
    expect_true(all(is.na(gextract("fe", intervals = lib, iterator = lib)$fe)))
})

test_that("virtual tracks that hold one row table read one literal table, made once", {
    local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    lib <- scan_lib()
    ed <- rbind(
        scan_row_table(lib),
        edits_table(lib$start + 40, lib$start + 60, "shuffle", row = seq_len(nrow(lib)), k = 2, seed = EDITS_SEED)
    )
    kmers <- c("AC", "CA", "GT", "TG", "AA", "CC", "ACG", "T")
    for (k in kmers) {
        gvtrack.create(paste0("k_", k), NULL, "kmer.count", kmer = k, edits = ed)
    }
    gvtrack.create("k_right", NULL, "kmer.count", kmer = "AC", edits = ed, anchor = "right")
    names <- c(paste0("k_", kmers), "k_right")
    want <- lapply(names, function(name) gextract(name, intervals = lib, iterator = lib)[[name]])

    literal_rows <- misha:::.gvtrack_edits_literal_rows
    made <- 0
    local_mocked_bindings(.gvtrack_edits_literal_rows = function(...) {
        made <<- made + 1
        literal_rows(...)
    })
    got <- do.call(gextract, c(as.list(names), list(intervals = lib, iterator = lib)))
    expect_equal(made, 2) # the table with the default anchor, and with "right"
    expect_equal(unname(as.list(got[names])), want)
    rows <- NULL
    local_mocked_bindings(.gvtrack_edits_warn_far = function(...) invisible())
    end <- .gvtrack_edits_set_rows(names, lib, lib)
    rows <- .gvtrack_edits_row_edits()
    end()
    # the same object, not copies
    expect_true(all(vapply(rows[paste0("k_", kmers)], function(r) identical(lobstr::obj_addr(r), lobstr::obj_addr(rows[[1]])), logical(1))))
    expect_false(identical(lobstr::obj_addr(rows$k_right), lobstr::obj_addr(rows[[1]])))
})

test_that("a function source looks its edits up through one index per query", {
    local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    lib <- scan_lib()
    lib <- lib[rep(seq_len(nrow(lib)), 4), ]
    rownames(lib) <- NULL
    count <- function(iv, edits = NULL) as.numeric(table(factor(edits$row, levels = seq_len(nrow(iv)))))
    gvtrack.create("fr", count, edits = scan_row_table(lib, rows = c(1, 3, 3, 6, 20, 24), seq = c("A", "C", "", "GG", "T", "TT")))
    gvtrack.create("fc", count, edits = edits_table(c(1010, 3005, 5210), c(1012, 3005, 5220), "seq", c("AC", "T", ""), chrom = c("chr1", "chr1", "chr2")))
    want <- gextract("fr", "fc", intervals = lib, iterator = lib)

    index <- misha:::.gvtrack_function_edits_index
    made <- 0
    local_mocked_bindings(.gvtrack_function_edits_index = function(...) {
        made <<- made + 1
        index(...)
    })
    withr::local_options(list(gbuf.size = 2))
    rm(list = ls(misha:::.gvtrack_function_edits_cache), envir = misha:::.gvtrack_function_edits_cache)
    expect_equal(gextract("fr", "fc", intervals = lib, iterator = lib), want)
    expect_equal(made, 2) # one per table, for 12 buffers
    # the table of the genome is the virtual track's: its index is kept; the row table's is the query's
    expect_equal(gextract("fr", "fc", intervals = lib, iterator = lib), want)
    expect_equal(made, 3)
})

test_that("with anchor = NULL an insertion at the end of its chromosome warns that it writes nothing", {
    local_edits_genome()
    at_end <- edits_table(c(5000, 100), c(5000, 100), "seq", c("ACGT", "AC"), chrom = c("chrX", "chrX"))
    expect_warning(
        gvtrack.create("v", NULL, "kmer.count", kmer = "AC", edits = at_end, anchor = NULL),
        "Virtual track v: 1 of 2 edits write nothing: with anchor = NULL"
    )
    expect_equal(nrow(gvtrack.info("v")$edits), 1)
    expect_warning(gvtrack.create("w", NULL, "kmer.count", kmer = "AC", edits = at_end, anchor = "left"), NA)
    expect_equal(nrow(gvtrack.info("w")$edits), 2)
    expect_warning(gvtrack.create("x", NULL, "kmer.count", kmer = "AC", edits = at_end[2, ], anchor = NULL), NA)
    # a row table: at the query
    lib <- data.frame(chrom = "chrX", start = 4900, end = 5000)
    gvtrack.create("r", NULL, "kmer.count", kmer = "AC", edits = edits_table(5000, 5000, "seq", "ACGT", row = 1), anchor = NULL)
    expect_warning(gextract("r", intervals = lib, iterator = lib), "Virtual track r: 1 of 1 edits write nothing")
})
