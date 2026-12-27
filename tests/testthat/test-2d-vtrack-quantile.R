# The quantile of a 2D track: gextract of the track's objects in each rectangle followed by quantile()

create_isolated_test_db()

quantile2d_sizes <- c(chr1 = 500000, chr2 = 300000)

local_quantile2d_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    db <- tempfile("vtrack_quantile2d_")
    create_test_db(db, data.frame(chrom = names(quantile2d_sizes), size = quantile2d_sizes))
    withr::defer(unlink(db, recursive = TRUE), envir = env)
    suppressMessages(gsetroot(db))
    withr::local_options(gmultitasking = FALSE, .local_envir = env)
    withr::local_seed(60427, .local_envir = env)

    # Rectangles in the cells of a 10 kb grid, some of them cut by the edges of the quad tree; values with
    # ties, every tenth one NaN
    grid <- expand.grid(x = 0:29, y = 0:29)
    grid <- grid[sample(nrow(grid), 700), ]
    x <- grid$x * 10000 + sample(0:900, nrow(grid), replace = TRUE)
    y <- grid$y * 10000 + sample(0:900, nrow(grid), replace = TRUE)
    vals <- sample(round(rnorm(200), 3), nrow(grid), replace = TRUE)
    vals[seq(10, length(vals), 10)] <- NaN
    gtrack.2d.create("rects", "", gintervals.2d(
        "chr1", x, x + sample(9000, nrow(grid), replace = TRUE),
        "chr1", y, y + sample(9000, nrow(grid), replace = TRUE)
    ), vals)

    x <- sample(quantile2d_sizes[["chr1"]], 3000) - 1
    y <- pmin(pmax(x + round(rnorm(length(x), 0, 30000)), 0), quantile2d_sizes[["chr1"]] - 1)
    contacts <- withr::local_tempfile(fileext = ".tsv")
    withr::local_options(scipen = 100) # (write.table() writes 1e+05 otherwise)
    write.table(
        data.frame(
            chrom1 = "chr1", start1 = x, end1 = x + 1, chrom2 = "chr1", start2 = y, end2 = y + 1,
            value = round(rnorm(length(x)), 2)
        ),
        contacts,
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    withr::with_options(list(gmax.data.size = 500), suppressMessages(gtrack.2d.import("points", "", contacts)))
    gtrack.2d.convert_to_indexed("points", remove.old = TRUE)
}

quantile2d_probs <- c(0, 0.33, 0.5, 0.9, 1)

quantile2d_vtracks <- function(track, shift = c(0, 0, 0, 0)) {
    vtracks <- paste0("q", seq_along(quantile2d_probs))
    for (i in seq_along(vtracks)) {
        gvtrack.create(vtracks[i], track, "quantile", quantile2d_probs[i])
        gvtrack.iterator.2d(vtracks[i], shift[1], shift[2], shift[3], shift[4])
    }
    vtracks
}

test_that("the 2D quantile is the quantile of the objects gextract gives", {
    local_quantile2d_db()
    side <- function(n) {
        w <- floor(exp(runif(n, log(5000), log(quantile2d_sizes[["chr1"]]))))
        s <- floor(runif(n) * (quantile2d_sizes[["chr1"]] - w + 1))
        cbind(s, s + w)
    }
    for (track in c("rects", "points")) {
        for (shift in list(c(0, 0, 0, 0), c(-15000, 20000, 700, -300), c(100000, 100000, -80000, -80000))) {
            vtracks <- quantile2d_vtracks(track, shift)
            nonempty <- 0
            for (band in list(NULL, c(-20000, 5000), c(3000, 400000))) {
                a <- side(25)
                b <- side(25)
                for (i in 1:25) {
                    q <- gintervals.2d("chr1", a[i, 1], a[i, 2], "chr1", b[i, 1], b[i, 2])
                    res <- gextract(vtracks, q, iterator = q, band = band)
                    if (is.null(res)) next # outside the band
                    q <- res[, 1:6] # cut to the band
                    q$start1 <- max(q$start1 + shift[1], 0)
                    q$end1 <- min(q$end1 + shift[2], quantile2d_sizes[["chr1"]])
                    q$start2 <- max(q$start2 + shift[3], 0)
                    q$end2 <- min(q$end2 + shift[4], quantile2d_sizes[["chr1"]])
                    vals <- NULL
                    if (q$start1 < q$end1 && q$start2 < q$end2) {
                        vals <- gextract(track, q, iterator = track, band = band, colnames = "value")$value
                    }
                    vals <- vals[!is.nan(vals)]
                    if (length(vals)) {
                        nonempty <- nonempty + 1
                        # the track holds single precision values, and so does the result
                        expect_equal(unlist(res[, vtracks]), quantile(vals, quantile2d_probs), tolerance = 1e-6, ignore_attr = TRUE)
                    } else {
                        expect_true(all(is.nan(unlist(res[, vtracks]))))
                    }
                }
            }
            expect_gt(nonempty, 10)
        }
    }
})

test_that("the 2D quantile counts each rectangle once and skips NaN values", {
    local_quantile2d_db()
    # one large rectangle and four small ones, one of them NaN
    gtrack.2d.create(
        "weights", "",
        gintervals.2d("chr1", c(0, 20000, 30000, 40000, 50000), c(10000, 20010, 30010, 40010, 50010), "chr1", 0, 10000),
        c(100, 1, 2, NaN, 4)
    )
    gvtrack.create("med", "weights", "quantile", 0.5)
    med <- function(start1, end1, chrom2 = "chr1") {
        q <- gintervals.2d("chr1", start1, end1, chrom2, 0, 100000)
        gextract("med", q, iterator = q)$med
    }
    expect_equal(med(0, 100000), 3) # of 1, 2, 4, 100
    expect_equal(med(9999, 31000), 2) # of 1, 2 and the last base of 100
    expect_true(is.nan(med(40000, 45000))) # NaN only
    expect_true(is.nan(med(60000, 70000))) # nothing
    expect_true(is.nan(med(0, 100000, "chr2"))) # no data for the chromosome pair
})

test_that("the 2D quantile goes together with other functions, grids, multitasking and gextract.matrix", {
    local_quantile2d_db()
    vtracks <- quantile2d_vtracks("points")
    for (f in c("min", "max", "size", "avg")) gvtrack.create(paste0("v_", f), "points", f)
    scope <- gintervals.2d("chr1", 0, 500000, "chr1", 0, 500000)
    exprs <- c(vtracks, "v_min", "v_max", "v_size", "v_avg", "q3 - q1")
    res <- gextract(exprs, scope, iterator = c(20000, 20000), colnames = c(exprs[1:9], "diff"))
    expect_identical(res$q1, res$v_min)
    expect_identical(res$q5, res$v_max)
    expect_identical(is.nan(res$q3), res$v_size == 0)
    expect_equal(res$diff, res$q3 - res$q1)
    for (e in exprs[1:9]) expect_identical(gextract(e, scope, iterator = c(20000, 20000), colnames = e)[[e]], res[[e]])

    withr::with_options(list(gmultitasking = TRUE, gmin.scope4process = 0, gmax.processes = 4), {
        expect_identical(gextract(exprs, scope, iterator = c(20000, 20000), colnames = c(exprs[1:9], "diff")), res)
    })
    m <- gextract.matrix("q3", intervals = scope, iterator = c(20000, 20000))
    expect_equal(sort(m[!is.nan(m)]), sort(res$q3[!is.nan(res$q3)]))
})

test_that("the 2D quantile is estimated from a sample beyond gmax.data.size", {
    local_quantile2d_db()
    vtracks <- quantile2d_vtracks("points")
    scope <- gintervals.2d("chr1", 0, 500000, "chr1", 0, 500000)
    vals <- gextract("points", scope, iterator = "points")$points
    estimate <- function(seed) {
        withr::with_options(list(gmax.data.size = 1000, gquantile.edge.data.size = 50), {
            withr::with_seed(seed, unlist(gextract(vtracks, scope, iterator = scope)[, vtracks]))
        })
    }
    a <- estimate(60427)
    expect_equal(a[c("q1", "q5")], range(vals), tolerance = 1e-6, ignore_attr = TRUE)
    # within 5 standard errors (in ranks) of a sample of 1000
    for (i in 2:4) {
        p <- quantile2d_probs[i]
        expect_lt(abs(mean(vals <= a[[i]]) - p), 5 * sqrt(p * (1 - p) / 1000))
    }
    expect_identical(estimate(60427), a)
    expect_false(identical(estimate(60428), a))
})

test_that("the parameter of the 2D quantile is checked, and computed tracks are refused", {
    local_quantile2d_db()
    q <- gintervals.2d("chr1", 0, 1000, "chr1", 0, 1000)
    med <- function(track, ...) {
        gvtrack.create("med", track, "quantile", ...)
        gextract("med", q, iterator = q)
    }
    expect_error(med("points"), "requires an additional parameter")
    expect_error(med("points", 1.5), "is out of range")
    expect_error(med("points", c(0.1, 0.5)), "invalid parameters")
    misha:::.gtrack.create_test_computer2d("computed", 0, 50, 5000)
    expect_error(med("computed", 0.5), "function quantile is not supported by computed tracks")
})
