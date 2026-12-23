create_isolated_test_db()

test_that("gwilcox on test.fixedbin", {
    r <- gwilcox("test.fixedbin", 100000, 1000, maxpval = 0.000001, intervals = gintervals(c(1, 2), 0, -1))
    expect_regression(r, "gwilcox.fixedbin")
})

test_that("gwilcox on test.sparse", {
    expect_error(gwilcox("test.sparse", 100000, 1000, maxpval = 0.000001, intervals = gintervals(c(1, 2), 0, -1)))
})

test_that("gwilcox on test.array", {
    expect_error(gwilcox("test.array", 100000, 1000, maxpval = 0.000001, intervals = gintervals(c(1, 2), 0, -1)))
})

test_that("gwilcox on test.rects", {
    expect_error(gwilcox("test.rects", 100000, 1000, maxpval = 0.000001, intervals = gintervals(c(1, 2), 0, -1)))
})

test_that("gwilcox on test.computed2d", {
    expect_error(gwilcox("test.computed2d", 100000, 1000, maxpval = 0.000001, intervals = gintervals(c(1, 2), 0, -1)))
})

test_that("gwilcox on test.fixedbin with screening", {
    intervs <- gscreen("test.fixedbin < 0.2", gintervals(c(1, 2), 0, -1))
    r <- gwilcox("test.fixedbin", 100000, 1000, maxpval = 0.0001, intervals = intervs)
    # Every interval lies in one scope interval, and the most significant one is that of the snapshot,
    # whose coordinates count from the start of the scope interval (misha up to 5.24.0)
    expect_equal(gintervals.covered_bp(gintervals.intersect(r, intervs)), gintervals.covered_bp(r))
    old <- load_regression_file("gwilcox.fixedbin_screening")
    best <- r[which.min(r$pval), ]
    old_best <- old[which.min(old$pval), ]
    scope <- gintervals.neighbors(best, intervs, maxneighbors = 1)
    expect_equal(best$pval, old_best$pval, tolerance = 1e-5)
    expect_equal(best$start - scope$start1, old_best$start)
})

test_that("gwilcox with interval setting and maximum data size", {
    temp_track_name <- paste0("test.tmptrack_", sample(1:1e9, 1))
    gintervals.rm(temp_track_name, force = TRUE)
    withr::defer(gintervals.rm(temp_track_name, force = TRUE))
    withr::with_options(c(gmax.data.size = 8700), {
        gwilcox("test.fixedbin", 100000, 1000, maxpval = 0.000001, intervals = gintervals(c(1, 2), 0, -1), intervals.set.out = temp_track_name)
    })
    r <- gintervals.load(temp_track_name)
    expect_regression(r, "gwilcox.fixedbin_interval_setting")
})

test_that("gwilcox of a part of a chromosome is the whole chromosome's result there", {
    large <- 100000
    chrom_end <- gintervals(1)$end
    for (what in c(-1, 0, 1)) {
        gw <- function(intervs) gwilcox("test.fixedbin", large, 1000, maxpval = 1e-5, what2find = what, intervals = intervs)
        whole <- gw(gintervals(1))
        for (scope in list(c(0, 3e7), c(1e7, 5e7), c(12345678, 40000010), c(2e8, chrom_end))) {
            r <- gw(gintervals(1, scope[1], scope[2]))
            expect_true(all(r$start >= scope[1] & r$end <= scope[2]))
            # hits whose windows are all inside the scope
            from <- if (scope[1] == 0) 0 else scope[1] + large
            to <- if (scope[2] == chrom_end) chrom_end else scope[2] - large
            inside <- function(x) {
                x <- x[x$start >= from & x$end <= to, ]
                rownames(x) <- NULL
                x
            }
            expect_gt(nrow(inside(whole)), 0)
            expect_equal(inside(r), inside(whole))
        }
    }
})

test_that("gwilcox gives each scope interval what it gives alone, also in an intervals set", {
    scopes <- gintervals(c(1, 1, 2), c(1e7, 6e7, 2e7), c(3e7, 9e7, 5e7))
    alone <- do.call(rbind, lapply(1:3, function(i) gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-5, intervals = scopes[i, ])))
    both <- gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-5, intervals = scopes)
    expect_equal(both, alone, ignore_attr = TRUE)

    set_name <- "test.gwilcox_scopes"
    withr::defer(gintervals.rm(set_name, force = TRUE))
    gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-5, intervals = scopes, intervals.set.out = set_name)
    expect_equal(gintervals.load(set_name), both, ignore_attr = TRUE)
})

test_that("gwilcox of a scope is that of its values at the start of a chromosome, moved and cut to the scope", {
    # 20000033 is inside a bin of 50 bp
    for (scope in list(c(1e7, 1.5e7), c(20000033, 24000010))) {
        vals <- gextract("test.fixedbin", gintervals(1, scope[1], scope[2]), iterator = 50, colnames = "v")
        origin <- scope[1] - scope[1] %% 50
        track <- "test.gwilcox_moved"
        moved <- gintervals(1, vals$start - vals$start %% 50 - origin, vals$start - vals$start %% 50 - origin + 50)
        gtrack.create_dense(track, "", moved, vals$v, 50, NaN)
        withr::defer(gtrack.rm(track, force = TRUE))
        for (what in c(-1, 0, 1)) {
            expected <- gwilcox(track, 100000, 1000, maxpval = 1e-4, what2find = what, intervals = gintervals(1, 0, max(moved$end)))
            expected$start <- pmax(expected$start + origin, scope[1])
            expected$end <- pmin(expected$end + origin, scope[2])
            r <- gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-4, what2find = what, intervals = gintervals(1, scope[1], scope[2]))
            expect_gt(nrow(r), 50)
            expect_equal(r, expected)
        }
        gtrack.rm(track, force = TRUE)
    }
})

test_that("gwilcox does not merge the intervals of different scope intervals", {
    # overlapping when counted from the start of each scope interval
    scopes <- gscreen("test.fixedbin < 0.2", gintervals(1, 0, 3e7))
    r <- gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-4, intervals = scopes)
    alone <- do.call(rbind, lapply(seq_len(nrow(scopes)), function(i) {
        if (scopes$end[i] - scopes$start[i] > 1000) gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-4, intervals = scopes[i, ])
    }))
    expect_gt(nrow(r), 1)
    expect_equal(r, alone, ignore_attr = TRUE)
})

test_that("gwilcox saves a valid set when the last chromosome, or the whole scope, has no hits", {
    set_name <- "test.gwilcox_no_hits"
    withr::defer(gintervals.rm(set_name, force = TRUE))
    scopes <- gintervals(c(1, 2), c(1e7, 0), c(3e7, 5000))
    gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-5, intervals = scopes, intervals.set.out = set_name)
    expect_equal(
        gintervals.load(set_name),
        gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-5, intervals = scopes),
        ignore_attr = TRUE
    )

    gintervals.rm(set_name, force = TRUE)
    gwilcox("test.fixedbin", 100000, 1000, maxpval = 1e-5, intervals = scopes[2, ], intervals.set.out = set_name)
    expect_equal(nrow(gintervals.load(set_name)), 0)
})

test_that("a gwilcox interval ends at the chromosome's end", {
    chrom_end <- gintervals("chrX")$end
    starts <- seq(chrom_end - 5e5, chrom_end - 1, by = 50)
    # distinct values, high in the last 10 kb
    vals <- (starts * 7919) %% 500009 / 500009 + 10 * (starts >= chrom_end - 10000)
    intervs <- gintervals("chrX", starts, pmin(starts + 50, chrom_end))
    track <- "test.gwilcox_tail"
    withr::defer(gtrack.rm(track, force = TRUE))
    gtrack.create_sparse(track, "", intervs, vals)
    r <- gwilcox(track, 100000, 2000, maxpval = 1e-6, intervals = gintervals("chrX"), iterator = 50)
    expect_equal(nrow(r), 1)
    expect_lt(abs(r$start - (chrom_end - 10000)), 2000)
    expect_equal(r$end, chrom_end)
})
