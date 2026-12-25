create_isolated_test_db()

# a dense track of steps: 4 levels with noise that differs between the bins, by a formula so that it can
# be computed elsewhere
setup_step_track <- function() {
    setup_db(list(paste0(">chr1\n", strrep("A", 20000), "\n"), paste0(">chr2\n", strrep("A", 10000), "\n")))
    iv <- giterator.intervals(intervals = gintervals.all(), iterator = 10)[, 1:3]
    i <- seq_len(nrow(iv)) - 1
    v <- c(0, 0.5, 0.2, 0.9)[(i %/% 150) %% 4 + 1] + ((i * 7919) %% 1000) / 2000
    gtrack.create_dense("steps", "x", iv, v, 10)
}

test_that("gsegment does not extend a segment over the gaps of the scope", {
    local_db_state()
    setup_step_track()

    # the first two intervals are divided; 6000-7000 and 9000-9500 are not, nor is chr2 0-300
    scope <- gintervals(c(rep("chr1", 4), "chr2", "chr2"), c(0, 6000, 9000, 12000, 0, 2000), c(5000, 7000, 9500, 17000, 300, 6000))
    alone <- do.call(rbind, lapply(seq_len(nrow(scope)), function(i) gsegment("steps", 400, maxpval = 1e-6, intervals = scope[i, ])))
    res <- gsegment("steps", 400, maxpval = 1e-6, intervals = scope)
    expect_equal(as.character(res$chrom), as.character(alone$chrom))
    expect_equal(res$start, alone$start)
    expect_equal(res$end, alone$end)
    expect_equal(res$start, c(0, 1500, 6000, 9000, 12000, 13500, 0, 2000, 2500))
    expect_equal(res$end, c(1500, 5000, 7000, 9500, 13500, 17000, 300, 2500, 6000))
    expect_null(gintervals.diff(res, scope))
    expect_null(gintervals.diff(scope, res))

    # none of them divided; touching and overlapping intervals are one
    scope <- gintervals("chr1", c(0, 5000, 5500, 9000), c(1000, 5600, 6000, 9500))
    res <- gsegment("steps", 400, maxpval = 1e-12, intervals = scope)
    expect_equal(res$start, c(0, 5000, 9000))
    expect_equal(res$end, c(1000, 6000, 9500))

    # the same result, saved
    gintervals.rm("segments_out", force = TRUE)
    withr::defer(gintervals.rm("segments_out", force = TRUE))
    gsegment("steps", 400, maxpval = 1e-12, intervals = scope, intervals.set.out = "segments_out")
    saved <- gintervals.load("segments_out")
    expect_equal(saved$start, res$start)
    expect_equal(saved$end, res$end)
})

test_that("statistics of a sparse track saved as a big intervals set are those of each interval", {
    local_db_state()
    setup_db(list(paste0(">chr1\n", strrep("A", 20000), "\n"), paste0(">chr2\n", strrep("A", 10000), "\n")))
    iv <- giterator.intervals(intervals = gintervals.all(), iterator = 10)[, 1:3]
    gtrack.create_sparse("sparse_steps", "x", iv, seq_len(nrow(iv)))
    scope <- gintervals(c(rep("chr1", 3), "chr2", "chr2"), c(0, 3000, 8000, 0, 700), c(1000, 4000, 9000, 500, 900))
    withr::defer(gintervals.rm("stats_out", force = TRUE))

    for (multitasking in c(FALSE, TRUE)) {
        withr::local_options(gmultitasking = multitasking, gmin.scope4process = 100, gmax.processes = 3)
        funcs <- list(
            function(...) gintervals.summary("sparse_steps", scope, ...),
            function(...) gintervals.quantiles("sparse_steps", c(0, 0.5, 1), scope, ...)
        )
        for (func in funcs) {
            expected <- func()
            gintervals.rm("stats_out", force = TRUE)
            withr::with_options(list(gbig.intervals.size = 2), {
                func(intervals.set.out = "stats_out")
                expect_true(dir.exists(gintervals.path("stats_out")))
                saved <- rbind(gintervals.load("stats_out", chrom = "chr1"), gintervals.load("stats_out", chrom = "chr2"))
            })
            expect_equal(as.matrix(saved[-1]), as.matrix(expected[-1]), ignore_attr = TRUE)
        }
    }
    expect_equal(gintervals.summary("sparse_steps", scope)[[4]], c(100, 100, 100, 50, 20))
})

test_that("breaks that define too many bins are an error", {
    local_db_state()
    setup_step_track()
    breaks <- 0:65536
    for (multitasking in c(FALSE, TRUE)) {
        withr::local_options(gmultitasking = multitasking)
        # 65536^2 bins are 0 in 32 bits
        expect_error(gdist("steps", breaks, "steps", breaks), "too many bins")
        expect_error(gbins.summary("steps", breaks, "steps", breaks, expr = "steps"), "too many bins")
        expect_error(gbins.quantiles("steps", breaks, "steps", breaks, expr = "steps"), "too many bins")
    }
})

test_that("gintervals.quantiles of a 1D and 2D scope returns the intervals of the iterator's dimension", {
    gdb.init_examples()
    withr::local_options(gmultitasking = FALSE)
    both <- list(gintervals.all(), gintervals.2d.all())
    expected <- gintervals.quantiles("rects_track", c(0.5, 1), gintervals.2d.all(), iterator = c(50000, 50000))
    expect_equal(gintervals.quantiles("rects_track", c(0.5, 1), both, iterator = c(50000, 50000)), expected)
    withr::local_options(gmultitasking = TRUE, gmin.scope4process = 1000, gmax.processes = 3)
    expect_equal(gintervals.quantiles("rects_track", c(0.5, 1), both, iterator = c(50000, 50000)), expected)
})
