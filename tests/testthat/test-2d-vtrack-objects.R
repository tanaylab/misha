# exists, size, first, last and sample of a 2D track, against gextract of the track's objects in each
# rectangle, one rectangle at a time

create_isolated_test_db()

objects_funcs <- c("exists", "size", "first", "last", "sample")
objects_sizes <- c(chr1 = 500000, chr2 = 300000)

local_objects_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    db <- tempfile("vtrack_objects_")
    create_test_db(db, data.frame(chrom = names(objects_sizes), size = objects_sizes))
    withr::defer(unlink(db, recursive = TRUE), envir = env)
    suppressMessages(gsetroot(db))
    withr::local_options(gmultitasking = FALSE, .local_envir = env)
    withr::local_seed(60427, .local_envir = env)

    # Rectangles of up to 9 x 9 kb in the cells of a 10 kb grid: enough of them to split the quad tree, whose
    # edges cut some of them; every tenth value is NaN
    grid <- expand.grid(x = 0:29, y = 0:29)
    grid <- grid[sample(nrow(grid), 700), ]
    rects <- do.call(rbind, lapply(names(objects_sizes), function(chrom2) {
        x <- grid$x * 10000 + sample(0:900, nrow(grid), replace = TRUE)
        y <- grid$y * 10000 + sample(0:900, nrow(grid), replace = TRUE)
        gintervals.2d(
            "chr1", x, x + sample(9000, nrow(grid), replace = TRUE),
            chrom2, y, y + sample(9000, nrow(grid), replace = TRUE)
        )
    }))
    vals <- round(rnorm(nrow(rects)), 3)
    vals[seq(10, length(vals), 10)] <- NaN
    gtrack.2d.create("rects", "", rects, vals)

    x <- sample(objects_sizes[["chr1"]], 3000) - 1
    y <- pmin(pmax(x + round(rnorm(length(x), 0, 30000)), 0), objects_sizes[["chr1"]] - 1)
    contacts <- withr::local_tempfile(fileext = ".tsv")
    withr::local_options(scipen = 100) # (write.table() writes 1e+05 otherwise)
    write.table(
        data.frame(chrom1 = "chr1", start1 = x, end1 = x + 1, chrom2 = "chr1", start2 = y, end2 = y + 1, value = seq_along(x)),
        contacts,
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    withr::with_options(list(gmax.data.size = 500), suppressMessages(gtrack.2d.import("points", "", contacts)))
    gtrack.2d.convert_to_indexed("points", remove.old = TRUE)
}

objects_vtracks <- function(track, shift = c(0, 0, 0, 0)) {
    for (f in objects_funcs) {
        gvtrack.create(paste0("v_", f), track, f)
        gvtrack.iterator.2d(paste0("v_", f), shift[1], shift[2], shift[3], shift[4])
    }
    paste0("v_", objects_funcs)
}

random_rects <- function(n, chrom2) {
    side <- function(size) {
        w <- floor(exp(runif(n, log(3000), log(size))))
        s <- floor(runif(n) * (size - w + 1))
        cbind(s, s + w)
    }
    a <- side(objects_sizes[["chr1"]])
    b <- side(objects_sizes[[chrom2]])
    gintervals.2d("chr1", a[, 1], a[, 2], chrom2, b[, 1], b[, 2])
}

test_that("2D exists, size, first, last and sample match gextract of the objects", {
    local_objects_db()
    bands <- list(NULL, c(-20000, 5000), c(3000, 400000))
    # the third shift moves many rectangles off the chromosome
    shifts <- list(c(0, 0, 0, 0), c(-15000, 20000, 700, -300), c(100000, 100000, -80000, -80000))

    for (track in c("rects", "points")) {
        for (shift in shifts) {
            nonempty <- 0
            empty <- 0
            for (band in bands) {
                vtracks <- objects_vtracks(track, shift)
                chrom2 <- if (is.null(band)) c("chr1", "chr2") else "chr1"
                queries <- do.call(rbind, lapply(chrom2, function(chrom) random_rects(25, chrom)))
                for (i in seq_len(nrow(queries))) {
                    # one query at a time: the queries overlap, which a 2D iterator does not allow
                    res <- gextract(vtracks, queries[i, ], iterator = queries[i, ], band = band, colnames = objects_funcs)
                    if (is.null(res)) next # outside the band
                    q <- res[, 1:6] # cut to the band
                    q$start1 <- max(q$start1 + shift[1], 0)
                    q$end1 <- min(q$end1 + shift[2], objects_sizes[["chr1"]])
                    q$start2 <- max(q$start2 + shift[3], 0)
                    q$end2 <- min(q$end2 + shift[4], objects_sizes[[as.character(q$chrom2)]])
                    vals <- NULL
                    if (q$start1 < q$end1 && q$start2 < q$end2) {
                        vals <- gextract(track, q, iterator = track, band = band, colnames = "value")$value
                    }

                    expect_identical(res$size, as.numeric(length(vals)))
                    expect_identical(res$exists, as.numeric(length(vals) > 0))
                    if (length(vals)) {
                        nonempty <- nonempty + 1
                        expect_true(res$sample %in% vals)
                        # gextract may give a rectangle that sticks out of the query at another place
                        if (track == "points") {
                            expect_identical(c(res$first, res$last), c(vals[1], vals[length(vals)]))
                        } else {
                            expect_true(all(c(res$first, res$last) %in% vals))
                        }
                    } else {
                        empty <- empty + 1
                        expect_identical(c(res$first, res$last, res$sample), c(NaN, NaN, NaN))
                    }
                }
            }
            expect_gt(nonempty, 10)
            expect_gt(empty, 5)
        }
    }
})

test_that("2D first and last follow the quads of the interval", {
    local_objects_db()
    # 21 rectangles split the root: 19 in its NW quad, one in SW, and the last one in SW and SE
    x <- c(1000 * 0:18, 1000, 249000)
    y <- c(rep(300000, 19), 1000, 1000)
    gtrack.2d.create(
        "quads", "",
        gintervals.2d("chr1", x, x + c(rep(10, 19), 1000, 2000), "chr1", y, y + c(rep(10, 19), 1000, 1000)),
        c(rep(1, 19), 2, 3)
    )
    vtracks <- objects_vtracks("quads")
    values <- function(q) unlist(gextract(vtracks, q, iterator = q, colnames = objects_funcs)[, c("size", "first", "last")])
    # the values are PyMisha's; the SE quad comes before SW, but is outside the first interval
    expect_equal(values(gintervals.2d("chr1", 0, 250000, "chr1", 0, 250000)), c(size = 2, first = 2, last = 3))
    expect_equal(values(gintervals.2d("chr1", 0, 250001, "chr1", 0, 250000)), c(size = 2, first = 3, last = 2))
    expect_equal(values(gintervals.2d("chr1", 0, 500000, "chr1", 0, 500000)), c(size = 21, first = 1, last = 2))
})

test_that("a rectangle that meets the band only outside a shifted interval does not count", {
    local_objects_db()
    gtrack.2d.create("one", "", gintervals.2d("chr1", 0, 50, "chr1", 0, 100), 7)
    vtracks <- objects_vtracks("one", c(-70, 90, 0, 0))
    q <- gintervals.2d("chr1", 70, 110, "chr1", 80, 100)
    expect_equal(gextract(vtracks, q, iterator = q, band = c(-10, 10), colnames = objects_funcs)$size, 0)
    expect_equal(gextract(vtracks, q, iterator = q, band = c(-50, 10), colnames = objects_funcs)$size, 1)
})

test_that("2D sample draws each object equally often and follows set.seed", {
    local_objects_db()
    gtrack.2d.create("four", "", gintervals.2d("chr1", 100 * 0:3, 100 * 0:3 + 10, "chr1", 0, 10), 1:4)
    # 4000 cells a base apart, each shifted to hold the four rectangles
    vtracks <- objects_vtracks("four", c(-500000, 500000, -500000, 500000))
    draw <- function(seed, ...) {
        withr::local_options(...)
        withr::with_seed(seed, gextract("v_sample", gintervals.2d("chr1", 0, 400, "chr1", 0, 10), iterator = c(1, 1))$v_sample)
    }
    a <- draw(60427)
    expect_length(a, 4000)
    expect_identical(draw(60427), a)
    expect_false(identical(draw(60428), a))
    expect_gt(chisq.test(table(factor(a, 1:4)))$p.value, 1e-4)

    parallel <- list(gmultitasking = TRUE, gmin.scope4process = 0, gmax.processes = 2)
    b <- draw(60427, parallel)
    expect_identical(draw(60427, parallel), b)
    expect_true(all(b %in% 1:4))
})

test_that("2D object functions go together with the summarizers, multitasking and gextract.matrix", {
    local_objects_db()
    gvtrack.create("v_area", "points", "area")
    vtracks <- objects_vtracks("points")
    scope <- gintervals.2d("chr1", 0, 500000, "chr1", 0, 500000)
    exprs <- c("points", "v_area", setdiff(vtracks, "v_sample"))
    res <- gextract(exprs, scope, iterator = c(20000, 20000))
    expect_equal(sum(res$v_size), 3000)
    expect_equal(res$v_size, res$v_area)
    for (e in exprs) expect_identical(gextract(e, scope, iterator = c(20000, 20000), colnames = e)[[e]], res[[e]])

    withr::with_options(list(gmultitasking = TRUE, gmin.scope4process = 0, gmax.processes = 4), {
        expect_identical(gextract(exprs, scope, iterator = c(20000, 20000)), res)
    })
    expect_equal(sum(gextract.matrix("v_size", intervals = scope, iterator = c(20000, 20000))), 3000)
})

test_that("a computed 2D track gives the stored values of its objects", {
    local_objects_db()
    misha:::.gtrack.create_test_computer2d("computed", 0, 50, 5000)
    vtracks <- objects_vtracks("computed")
    q <- gintervals.2d("chr1", 0, 500000, "chr2", 0, 300000)
    vals <- gextract("computed", q, iterator = "computed")$computed
    res <- gextract(vtracks, q, iterator = q, colnames = objects_funcs)
    expect_equal(res$size, length(vals))
    expect_identical(c(res$first, res$last), c(vals[1], vals[length(vals)]))
})

test_that("functions without a 2D meaning are still refused", {
    q <- gintervals.2d(1, 0, 1000, 1, 0, 1000)
    refused <- function(func) {
        gvtrack.create("bad", "test.rects", func)
        gextract("bad", q, iterator = q)
    }
    for (f in c("sum", "stddev", "nearest", "lse")) expect_error(refused(f), "is not supported by")
    for (f in c("first.pos.abs", "sample.pos.relative", "max.pos.abs")) {
        expect_error(refused(f), "can only be used on 1D tracks")
    }
})
