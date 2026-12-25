# Regression tests for the R/C++ boundary findings of the 2026-11 review of 5.14.4:
# argument conversion and validation, and process state left after an error.

create_isolated_test_db()

scope <- gintervals(1, 0, 20000)

# The bin glookup() puts each value in: (b1, b2], ...; force.binning puts values outside the
# breaks into the first or the last bin.
lookup_bin <- function(vals, breaks) {
    pmin(pmax(findInterval(vals, breaks, left.open = TRUE), 1), length(breaks) - 1)
}

test_that("an integer or logical NA is stored and looked up as NaN", {
    withr::defer({
        for (tr in c("temp.review_na_sparse", "temp.review_na_2d", "temp.review_na_lookup")) {
            if (gtrack.exists(tr)) gtrack.rm(tr, force = TRUE)
        }
    })

    iv <- gintervals(c(1, 1, 2), c(10, 500, 100), c(20, 600, 300))
    gtrack.create_sparse("temp.review_na_sparse", "", iv, c(1L, NA, 3L))
    expect_equal(gextract("temp.review_na_sparse", iv)$temp.review_na_sparse, c(1, NaN, 3))

    iv2 <- gintervals.2d(c(1, 2), 0, 1000, c(1, 2), 2000, 3000)
    gtrack.2d.create("temp.review_na_2d", "", iv2, c(5L, NA))
    expect_equal(gextract("temp.review_na_2d", iv2)$temp.review_na_2d, c(5, NaN))

    vals <- gextract("test.fixedbin", scope)$test.fixedbin
    breaks <- c(0, 0.1, 0.2, 1)
    bin <- lookup_bin(vals, breaks)
    expected <- c(1, NaN, 3)[bin]
    expect_equal(glookup(c(1L, NA, 3L), "test.fixedbin", breaks, intervals = scope)$value, expected)
    expect_equal(glookup(c(TRUE, NA, FALSE), "test.fixedbin", breaks, intervals = scope)$value, c(1, NaN, 0)[bin])

    gtrack.lookup("temp.review_na_lookup", "", c(1L, NA, 3L), "test.fixedbin", breaks)
    expect_equal(gextract("temp.review_na_lookup", scope)$temp.review_na_lookup, expected)
})

test_that("integer arguments are accepted wherever a number is expected", {
    vals <- gextract("test.fixedbin", scope)$test.fixedbin

    # breaks
    ivals <- round(vals * 10)
    expr <- "round(test.fixedbin * 10)"
    expect_equal(glookup(1:7, expr, 0:7, intervals = scope)$value, (1:7)[lookup_bin(ivals, 0:7)])
    # gpartition: runs of 50 bp bins that fall in the same bin of (0, 1], ..., (6, 7]
    bin <- findInterval(ivals, 0:7, left.open = TRUE)
    bin[bin < 1 | bin > 7] <- NA
    runs <- rle(bin)
    ends <- cumsum(runs$lengths) * 50
    keep <- !is.na(runs$values)
    part <- gpartition(expr, 0:7, scope)
    expect_equal(part$start, (ends - runs$lengths * 50)[keep])
    expect_equal(part$end, ends[keep])
    expect_equal(part$bin, runs$values[keep])

    # percentiles
    expect_equal(unname(gquantiles("test.fixedbin", 1L, scope)), max(vals, na.rm = TRUE), tolerance = 1e-6)
    expect_equal(unname(unlist(gintervals.quantiles("test.fixedbin", 1L, scope)[, "1"])), max(vals, na.rm = TRUE), tolerance = 1e-6)

    # distances
    a <- data.frame(chrom = "chr1", start = c(100, 5000), end = c(200, 5100))
    b <- data.frame(chrom = "chr1", start = c(1000, 5300), end = c(1100, 5400))
    expect_equal(gintervals.neighbors(a, b, 1L, -1000L, 1000L)$dist, c(800, 200))
    expect_equal(gintervals.neighbors(a, b, mindist = 0L, maxdist = 500L)$dist, 200)

    # a FUN that returns an integer, and an expression that does
    expect_equal(
        gintervals.mapply(function(x) sum(x > 0.1, na.rm = TRUE), "test.fixedbin", intervals = scope)$value,
        sum(vals > 0.1, na.rm = TRUE)
    )
    expect_equal(gextract("as.integer(test.fixedbin * 10)", scope)[[4]], as.numeric(as.integer(vals * 10)))
    expect_equal(gextract("ifelse(test.fixedbin > 0.1, 1L, NA_integer_)", scope)[[4]], ifelse(vals > 0.1, 1, NaN))

    # window sizes and thresholds: the same result as the double form
    big <- gintervals(1, 0, 1e6)
    expect_equal(gsegment("test.fixedbin", 10000L, 0.0001, intervals = big), gsegment("test.fixedbin", 10000, 0.0001, intervals = big))
    expect_equal(
        gwilcox("test.fixedbin", 100000L, 1000L, maxpval = 0.01, intervals = big),
        gwilcox("test.fixedbin", 100000, 1000, maxpval = 0.01, intervals = big)
    )
    domain <- gintervals(1, 800000 * (0:5), 800000 * (0:5) + 400000)
    src <- gextract("test.sparse", gintervals(1))
    expect_equal(gcis_decay("test.rects", (0:20) * 1000L, src, domain), gcis_decay("test.rects", (0:20) * 1000, src, domain))

    withr::defer({
        for (tr in c("temp.review_smooth_i", "temp.review_smooth_d")) {
            if (gtrack.exists(tr)) gtrack.rm(tr, force = TRUE)
        }
    })
    gtrack.smooth("temp.review_smooth_i", "", "test.fixedbin", 1000L, weight_thr = 0L, alg = "MEAN")
    gtrack.smooth("temp.review_smooth_d", "", "test.fixedbin", 1000, weight_thr = 0, alg = "MEAN")
    expect_equal(gextract("temp.review_smooth_i", scope)[[4]], gextract("temp.review_smooth_d", scope)[[4]])
})

test_that("options(gmax.data.size) of Inf means no limit, [0, 1) counts as 1, NA or negative is an error", {
    withr::local_options(gmax.data.size = Inf)
    expect_equal(unname(gquantiles("test.fixedbin", 1, scope)), max(gextract("test.fixedbin", scope)$test.fixedbin, na.rm = TRUE), tolerance = 1e-6)
    expect_equal(nrow(gextract("test.fixedbin", scope)), 400)
    withr::local_options(gmax.data.size = 2^64)
    expect_equal(nrow(gextract("test.fixedbin", scope)), 400)
    for (small in list(0, 0.5)) {
        withr::local_options(gmax.data.size = small)
        # a sampling buffer of one value, not a crash
        expect_length(gquantiles("test.fixedbin", c(0.1, 0.5), scope), 2)
        expect_error(gextract("test.fixedbin", scope), "maximum allowed \\(1 ")
    }
    for (bad in list(NA_real_, -1, -Inf)) {
        withr::local_options(gmax.data.size = bad)
        expect_error(gquantiles("test.fixedbin", c(0.1, 0.5), scope), "gmax.data.size")
    }
})

test_that("a numeric chrom column is read as chromosome names; other chrom types are rejected without leaving misha's state behind", {
    # 1 and 2 are "1" and "2", which the chromosome aliases resolve to chr1 and chr2, as in gintervals(1, ...)
    chr <- data.frame(chrom = c("chr1", "chr2"), start = 0, end = 1000)
    expected <- gextract("test.fixedbin", chr)
    for (num in list(1:2, c(1, 2))) {
        expect_equal(gextract("test.fixedbin", transform(chr, chrom = num)), expected)
        expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    }
    chr2d <- gintervals.2d(c("chr1", "chr2"), 0, 1e7, c("chr1", "chr2"), 0, 1e7)
    expected2d <- gextract("test.rects", chr2d)
    expect_gt(nrow(expected2d), 0)
    num2d <- transform(chr2d, chrom1 = c(1L, 2L), chrom2 = c(1, 2))
    expect_equal(gextract("test.rects", num2d), expected2d)

    bad <- list(
        data.frame(chrom = I(list("chr1")), start = 0, end = 100),
        data.frame(chrom = NA_integer_, start = 0, end = 100),
        data.frame(chrom = 1.5, start = 0, end = 100),
        c("chr1", "chr2")
    )
    for (intervs in bad) {
        expect_error(gextract("test.fixedbin", intervs), "Invalid format of interval")
        expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    }
    iv2 <- gintervals.2d(1, 0, 100, 1, 0, 100)
    iv2$chrom2 <- I(list("chr1"))
    expect_error(gextract("test.rects", iv2), "Invalid format of intervals")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
})

test_that("a multitasked misha call inside a multitasked gintervals.mapply FUN runs serially", {
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4, gmin.scope4process = 100)
    inner <- gintervals(c(1, 2), 0, 1e6)
    expected <- unname(quantile(gextract("test.fixedbin", inner, iterator = 50)$test.fixedbin, 0.5, na.rm = TRUE, type = 1))
    iv <- giterator.intervals(intervals = gintervals(1, 0, 360000), iterator = 10000)
    res <- gintervals.mapply(
        function(x) gquantiles("test.fixedbin", 0.5, inner, iterator = 50)[[1]],
        "test.fixedbin",
        intervals = iv, iterator = 50
    )
    expect_equal(nrow(res), 36)
    expect_equal(res$value, rep(expected, 36), tolerance = 1e-6)
})

test_that("intervals given as a data.table or a grouped tibble are accepted", {
    skip_if_not_installed("data.table")
    a <- data.frame(chrom = c("chr1", "chr1", "chr2"), start = c(100, 5000, 300), end = c(200, 5100, 400), id = c("a", "b", "c"))
    b <- data.frame(chrom = c("chr1", "chr2"), start = c(1000, 10), end = c(1100, 20), nm = c("x", "y"))
    convs <- list(
        data.table = data.table::as.data.table,
        grouped_df = function(x) dplyr::group_by(tibble::as_tibble(x), chrom)
    )
    for (conv in convs) {
        res <- gintervals.neighbors(conv(a), conv(b))
        expect_equal(res$dist, c(800, 3900, 280))
        expect_equal(res$nm, c("x", "x", "y"))
        ann <- gintervals.annotate(conv(a), conv(b))
        expect_equal(ann$nm, c("x", "x", "y"))
        rb <- gintervals.rbind(conv(a), conv(a))
        expect_identical(class(rb), "data.frame")
        expect_equal(rb$id, rep(c("a", "b", "c"), 2))
        expect_null(attr(rb, "groups"))
    }
})

test_that("invalid scalar arguments and options are rejected with a clear error", {
    a <- data.frame(chrom = "chr1", start = c(100, 5000), end = c(200, 5100))
    b <- data.frame(chrom = "chr1", start = c(1000, 5300), end = c(1100, 5400))

    # an integer NA strand is not strand 0
    expect_error(gseq.extract(data.frame(chrom = "chr1", start = 0, end = 8, strand = c(1L, NA, -1L))), "strand")

    # NA where a TRUE/FALSE is needed
    withr::with_options(list(gmultitasking = NA), expect_error(gsummary("test.fixedbin", scope), "gmultitasking"))
    expect_error(gpartition("test.fixedbin", c(0, 0.1, 1), scope, include.lowest = NA), "include.lowest")
    expect_error(glookup(1:2, "test.fixedbin", c(0, 0.1, 1), intervals = scope, include.lowest = NA), "include.lowest")
    expect_error(gdist("test.fixedbin", c(0, 0.1, 1), intervals = scope, include.lowest = NA), "include.lowest")

    # NA, NaN or a missing value where a number is needed
    expect_error(gquantiles("test.fixedbin", NA_real_, scope), "range")
    expect_error(gintervals.neighbors(a, b, maxdist = numeric(0)), "maxdist")
    expect_error(gintervals.neighbors(a, b, maxdist = NA_real_), "maxdist")
    expect_error(gextract("test.fixedbin", scope, iterator = numeric(0)), "iterator")
    gvtrack.create("review_vt_shift", "test.fixedbin", "avg")
    for (shift in list(NaN, Inf, NA_real_)) {
        expect_error(gvtrack.iterator("review_vt_shift", sshift = shift), "sshift")
    }
    gvtrack.rm("review_vt_shift")
    expect_error(
        {
            gvtrack.create("review_vt_q", "test.fixedbin", "quantile", params = NA_real_)
            gextract("review_vt_q", scope)
        },
        "percentile"
    )

    # an infinite distance limit is no limit
    expect_equal(gintervals.neighbors(a, b, maxdist = Inf)$dist, c(800, 200))
    expect_equal(gintervals.neighbors(a, b, mindist = -Inf, maxdist = Inf)$dist, c(800, 200))
})

test_that("gintervals.load_chain accepts an integer min_score", {
    local_db_state()
    setup_db(list(">chr1\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n"))
    chain_file <- new_chain_file()
    cat("chain 5000 source1 100 + 10 30 chr1 60 + 10 30 1\n20\n\n", file = chain_file)
    cat("chain 3000 source1 100 + 35 55 chr1 60 + 40 60 2\n20\n\n", file = chain_file, append = TRUE)
    chain <- gintervals.load_chain(chain_file, min_score = 4000L)
    expect_equal(chain$score, 5000)
})

test_that("logical flags are TRUE or FALSE, not NA", {
    a <- data.frame(chrom = "chr1", start = c(100, 5000), end = c(200, 5100))
    b <- data.frame(chrom = "chr1", start = c(1000, 5300), end = c(1100, 5400))
    # (gsegment and gwilcox already stop on onetailed = NA in R, before the C++ check)
    expect_error(glookup(1:2, "test.fixedbin", c(0, 0.1, 1), intervals = scope, force.binning = NA), "force.binning")
    expect_error(gintervals.neighbors(a, b, na.if.notfound = NA), "na.if.notfound")
    expect_error(gintervals.neighbors(a, b, use_intervals1_strand = NA), "use_intervals1_strand")
    withr::defer(if (gtrack.exists("temp.review_smooth_na")) gtrack.rm("temp.review_smooth_na", force = TRUE))
    expect_error(gtrack.smooth("temp.review_smooth_na", "", "test.fixedbin", 1000, smooth_nans = NA), "nans")
})

test_that("computing a track's percentiles for a global.percentile vtrack keeps options(gmultitasking)", {
    withr::defer(if (gtrack.exists("temp.review_pv")) gtrack.rm("temp.review_pv", force = TRUE))
    gtrack.create_dense("temp.review_pv", "", gintervals(1, 0, 1e5), 1, 10000, 0)
    gvtrack.create("review_pv", "temp.review_pv", "global.percentile")
    withr::defer(gvtrack.rm("review_pv"))
    withr::local_options(gmultitasking = TRUE)
    gextract("review_pv", gintervals(1, 0, 1e5))
    expect_true(getOption("gmultitasking"))
})

test_that("a chain data frame with a numeric chromsrc is read; character strands are rejected without leaving state behind", {
    chain <- data.frame(
        chrom = "chr1", start = 1000, end = 2000, strand = 0, chromsrc = "1", startsrc = 0, endsrc = 1000,
        strandsrc = 0, chain_id = 1L, score = 1
    )
    src <- data.frame(chrom = "1", start = 100, end = 200)
    expected <- gintervals.liftover(src, chain)
    expect_equal(expected$start, 1100)
    for (num in list(1L, 1)) {
        expect_equal(gintervals.liftover(src, transform(chain, chromsrc = num)), expected)
        expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    }
    expect_error(gintervals.liftover(src, transform(chain, strand = "+", strandsrc = "+")), "strand")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    expect_error(gintervals.liftover(src, transform(chain, chromsrc = NA_integer_)), "Invalid format")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
})

test_that("options(gmax.data.size = Inf) is no limit for gbins.quantiles, gtrack.2d.import and a cartesian grid iterator", {
    vals <- gextract("test.fixedbin", scope)$test.fixedbin
    breaks <- c(0, 0.1, 0.2, 1)
    expected <- tapply(vals, cut(vals, breaks), max)
    withr::local_options(gmax.data.size = Inf)
    res <- gbins.quantiles("test.fixedbin", breaks, expr = "test.fixedbin", percentiles = 1, intervals = scope)
    expect_equal(unname(res[, 1]), unname(as.numeric(expected)), tolerance = 1e-6)

    withr::defer(if (gtrack.exists("temp.review_2d_inf")) gtrack.rm("temp.review_2d_inf", force = TRUE))
    set.seed(1)
    n <- 5000
    # integer coordinates, so that write.table never writes one as 1e+05
    pts <- data.frame(chrom1 = "chr1", start1 = sample(1e6, n) - 1L, chrom2 = "chr2", start2 = sample(1e6, n) - 1L, value = seq_len(n))
    pts$end1 <- pts$start1 + 1L
    pts$end2 <- pts$start2 + 1L
    f <- tempfile(fileext = ".tsv")
    write.table(pts[, c("chrom1", "start1", "end1", "chrom2", "start2", "end2", "value")], f, sep = "\t", quote = FALSE, row.names = FALSE)
    gtrack.2d.import("temp.review_2d_inf", "", f)
    got <- gextract("temp.review_2d_inf", gintervals.2d(1, 0, 1e6, 2, 0, 1e6))
    expect_equal(sort(got$temp.review_2d_inf), as.numeric(seq_len(n)))

    # a limit above 2^31 used to be truncated to int by the 2D big set and cartesian grid iterators
    withr::local_options(gmax.data.size = 2^32)
    intervs <- gintervals(1, c(1000, 50000), c(2000, 51000))
    itr <- giterator.cartesian_grid(intervs, c(-100, 100))
    expect_equal(nrow(giterator.intervals(intervals = gintervals.2d(1), iterator = itr)), 4)
})

test_that("options(gmax.data.size = NA) is an error, logical or double", {
    withr::local_options(gmax.data.size = NA)
    expect_error(gquantiles("test.fixedbin", 0.5, scope), "gmax.data.size")
})

test_that("NA breaks are rejected and integer NA breaks are not -2^31", {
    expect_error(gdist("test.fixedbin", c(0, NA, 0.2, 1), intervals = scope), "NA")
    expect_error(gdist("test.fixedbin", c(0L, NA, 2L), intervals = scope), "NA")
    expect_error(gpartition("test.fixedbin", c(0, NaN, 1), scope), "NA")
})

test_that("with gmax.data.size = Inf or unset, multitasked calls map a RAM-sized arena and give the serial results", {
    s <- gintervals(c(1, 2), 0, 2e7)
    iv <- giterator.intervals(intervals = s, iterator = 1e6)
    run <- function() {
        list(
            gquantiles("test.fixedbin", c(0.1, 0.5, 0.9), s),
            gintervals.quantiles("test.fixedbin", c(0.1, 0.5, 0.9), iv),
            gintervals.mapply(max, "test.fixedbin", intervals = iv),
            glookup(1:2, "test.fixedbin", c(0, 0.15, 1), intervals = s)
        )
    }
    withr::local_options(gmultitasking = FALSE)
    expected <- run()
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4)
    for (limit in list(Inf, NULL)) {
        withr::local_options(gmax.data.size = limit)
        t0 <- proc.time()[["user.child"]]
        expect_equal(run(), expected)
        # the kids ran: their CPU time is the parent's child time
        expect_gt(proc.time()[["user.child"]], t0)
    }

    # a result that does not fit into the arena (here bounded by gmax.mem.usage, in KB) is an
    # error; gextract still falls back to a serial run
    withr::local_options(gmax.data.size = Inf, gmax.mem.usage = 10)
    expect_error(glookup(1:2, "test.fixedbin", c(0, 0.15, 1), intervals = s), "Result size exceeded(.|\n)*gmax.mem.usage")
    expect_equal(nrow(gextract("test.fixedbin", s)), nrow(expected[[4]]))
})

test_that("a finite gmax.data.size keeps multitasked gquantiles exact whatever gmax.mem.usage is", {
    s <- gintervals(1:4, 0, 4e7)
    vals <- gextract("test.fixedbin", s)$test.fixedbin
    expect_gt(sum(!is.na(vals)), 2e6)
    p <- c(0.1, 0.5, 0.9, 0.99)
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4, gmax.data.size = 1e7, gmax.mem.usage = 1000)
    t0 <- proc.time()[["user.child"]]
    expect_no_warning(res <- gquantiles("test.fixedbin", p, s))
    expect_gt(proc.time()[["user.child"]], t0)
    expect_equal(unname(res), unname(quantile(vals, p, na.rm = TRUE, type = 1)), tolerance = 1e-6)
})

test_that("gmax.mem.usage of 0 still leaves a working arena; NA or negative is an error", {
    s <- gintervals(c(1, 2), 0, 2e7)
    p <- c(0.1, 0.5, 0.9)
    expected <- quantile(gextract("test.fixedbin", s)$test.fixedbin, p, na.rm = TRUE, type = 1)
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4, gmax.data.size = Inf, gmax.mem.usage = 0)
    expect_equal(unname(gquantiles("test.fixedbin", p, s)), unname(expected), tolerance = 1e-6)
    for (bad in list(NA, NA_real_, -1)) {
        withr::local_options(gmax.mem.usage = bad)
        expect_error(gquantiles("test.fixedbin", p, s), "gmax.mem.usage")
    }
})

test_that("multitasked spearman gcor with gmax.data.size = Inf or unset matches cor()", {
    s <- gintervals(c(1, 2), 0, 2e7)
    x <- gextract("test.fixedbin", "test.sparse", s, iterator = "test.fixedbin")
    expected <- cor(x[[4]], x[[5]], method = "spearman", use = "complete.obs")
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4)
    for (limit in list(Inf, NULL)) {
        withr::local_options(gmax.data.size = limit)
        res <- gcor("test.fixedbin", "test.sparse", intervals = s, iterator = "test.fixedbin", method = "spearman")
        expect_equal(unname(res), expected, tolerance = 1e-6)
    }
})

test_that("a global.percentile vtrack on a track with no values gives NaN", {
    withr::defer(if (gtrack.exists("temp.review_pv_nan")) gtrack.rm("temp.review_pv_nan", force = TRUE))
    gtrack.create_dense("temp.review_pv_nan", "", gintervals(1, 0, 1e5), NaN, 10000, NaN)
    gvtrack.create("review_pv_nan", "temp.review_pv_nan", "global.percentile")
    withr::defer(gvtrack.rm("review_pv_nan"))
    expect_true(all(is.nan(gextract("review_pv_nan", gintervals(1, 0, 1e5), iterator = 10000)$review_pv_nan)))
})

test_that("with a finite gmax.data.size too large to map, multitasked calls share a RAM-sized arena", {
    s <- gintervals(c(1, 2), 0, 2e7)
    x <- gextract("test.fixedbin", "test.sparse", s, iterator = "test.fixedbin")
    p <- c(0.1, 0.5, 0.99)
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4, gmax.data.size = 1e15)
    # exact while the values fit in it, with and without an iterator
    for (iterator in list(NULL, 50)) {
        expect_no_warning(res <- gquantiles("test.fixedbin", p, s, iterator = iterator))
        withr::with_options(list(gmultitasking = FALSE), expect_equal(res, gquantiles("test.fixedbin", p, s, iterator = iterator)))
    }
    for (method in c("spearman", "spearman.exact")) {
        res <- gcor("test.fixedbin", "test.sparse", intervals = s, iterator = "test.fixedbin", method = method)
        expect_equal(unname(res), cor(x[[4]], x[[5]], method = "spearman", use = "complete.obs"), tolerance = 1e-6)
    }
    # and a sample beyond it: the smallest arena holds 2,097,152 values
    withr::local_options(gmax.mem.usage = 1, gquantile.edge.data.size = 0)
    s <- gintervals(c(1, 2))
    expect_warning(res <- gquantiles("test.fixedbin", p, s), "half the RAM")
    withr::with_options(list(gmultitasking = FALSE), expect_equal(res, gquantiles("test.fixedbin", p, s), tolerance = 0.05))
})

test_that("an estimate of the records of gcor and glookup too large to map does not stop them", {
    # 3e12 cells of 200 x 200 by the estimate, 1e4 in the band
    s <- gintervals.2d(c(1, 2), 0, -1, c(1, 2), 0, -1)
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4, gmax.data.size = 1e15)
    run <- function() {
        list(
            gcor("test.rects", "test.rects * 2", intervals = s, iterator = c(200, 200), band = c(-200, 0), method = "spearman.exact"),
            nrow(glookup(c(1, 2), "test.rects", c(-Inf, 50, Inf), intervals = s, iterator = c(200, 200), band = c(-200, 0)))
        )
    }
    res <- run()
    expect_equal(res, withr::with_options(list(gmultitasking = FALSE), run()))
})

test_that("a pv table with some NaN breaks is rejected; only the no-values table gives NaN", {
    withr::defer(if (gtrack.exists("temp.review_pv_bad")) gtrack.rm("temp.review_pv_bad", force = TRUE))
    gtrack.create_dense("temp.review_pv_bad", "", gintervals(1, 0, 1e5), 5, 10000, NaN)
    pv <- c(0.2, 0.6, 1)
    attr(pv, "breaks") <- c(0, NaN, 10)
    .gtrack.var.set("temp.review_pv_bad", "pv.percentiles", pv)
    gvtrack.create("review_pv_bad", "temp.review_pv_bad", "global.percentile")
    withr::defer(gvtrack.rm("review_pv_bad"))
    expect_error(gextract("review_pv_bad", gintervals(1, 0, 1e5), iterator = 10000), "Breaks contain NA")
})

test_that("a numeric chrom of -0 is chromosome 0, as as.character(-0) is \"0\"", {
    local_db_state()
    withr::with_tempdir({
        create_test_db("db0", chrom_sizes = data.frame(chrom = c("chr0", "chr1"), size = c(1000, 1000)))
        gdb.init("db0")
        for (ch in list(0, -0, c(0, -0), c(-0, 0))) {
            res <- gintervals.canonic(data.frame(chrom = ch, start = c(0, 100)[seq_along(ch)], end = c(10, 110)[seq_along(ch)]))
            expect_equal(as.character(res$chrom), rep("chr0", length(ch)), info = deparse(ch))
        }
    })
})

test_that("an integer NA coordinate is an invalid interval, as a double NA is", {
    # INTEGER() read NA_integer_ as -2147483648, so the error named that coordinate instead
    one_d <- function(start, end) data.frame(chrom = "chr1", start = start, end = end)
    for (iv in list(one_d(NA_integer_, 10L), one_d(0L, NA_integer_), one_d(NA_real_, 10))) {
        expect_error(gseq.extract(iv), "Invalid format of interval at index 1")
        expect_error(gextract("test.fixedbin", iv), "Invalid format of interval at index 1")
        expect_error(gintervals.canonic(iv), "Invalid format of interval at index 1")
    }
    for (col in c("start1", "end1", "start2", "end2")) {
        two_d <- data.frame(chrom1 = "chr1", start1 = 0L, end1 = 100L, chrom2 = "chr1", start2 = 0L, end2 = 100L)
        two_d[[col]] <- NA_integer_
        expect_error(gintervals.canonic(two_d), "Invalid format of interval at index 1", info = col)
        expect_error(gextract("test.rects", two_d), "Invalid format of interval at index 1", info = col)
    }
    # an integer NA strand was already refused
    expect_error(gseq.extract(data.frame(chrom = "chr1", start = 0L, end = 10L, strand = NA_integer_)), "Invalid strand value \\(NA\\)")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
})

test_that("an infinite or out-of-range coordinate is an invalid interval", {
    # the cast to int64_t made it -9223372036854775808, which the error then named
    one_d <- function(start, end) data.frame(chrom = "chr1", start = start, end = end)
    for (iv in list(one_d(-Inf, 10), one_d(0, Inf), one_d(0, 1e30))) {
        expect_error(gseq.extract(iv), "Invalid format of interval at index 1")
        expect_error(gextract("test.fixedbin", iv), "Invalid format of interval at index 1")
        expect_error(gintervals.canonic(iv), "Invalid format of interval at index 1")
    }
    for (col in c("start1", "end1", "start2", "end2")) {
        two_d <- data.frame(chrom1 = "chr1", start1 = 0, end1 = 100, chrom2 = "chr1", start2 = 0, end2 = 100)
        two_d[[col]] <- if (startsWith(col, "start")) -Inf else Inf
        expect_error(gintervals.canonic(two_d), "Invalid format of interval at index 1", info = col)
        expect_error(gextract("test.rects", two_d), "Invalid format of interval at index 1", info = col)
    }
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
})

test_that("a gextract result over gmax.data.size is reported in rows, with file = suggested", {
    withr::local_options(gmax.data.size = 100, gmultitasking = FALSE)
    # test.fixedbin has 50 bp bins: 2000 rows
    err <- tryCatch(gextract("test.fixedbin", gintervals(1, 0, 1e5)), error = conditionMessage)
    expect_match(err, "Result size (at least 101 rows) exceeded the maximum allowed (100 rows, set by gmax.data.size)", fixed = TRUE)
    expect_match(err, 'gextract(..., file = "x.tsv") or file = "x.parquet"', fixed = TRUE)
    expect_match(err, "options(gmax.data.size = <a larger number of rows>), or Inf for no limit", fixed = TRUE)
    expect_false(grepl("MB|GB|bytes", err))
})
