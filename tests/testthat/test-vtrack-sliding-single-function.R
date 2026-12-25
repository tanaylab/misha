create_isolated_test_db()

# A single avg, nearest, min or max virtual track over a dense track, scanned bin by bin with a
# window wider than the step, takes each window from the one before it. The values must be those
# of windows read on their own, to the bit: here each window is also read in a scan whose
# consecutive windows do not overlap (every `nbins`-th bin, one scan per offset).
sliding_vs_separate <- function(track, func, shift, scope) {
    binsize <- gtrack.info(track)$bin.size
    gvtrack.create("slide_v", track, func)
    withr::defer(gvtrack.rm("slide_v"))
    gvtrack.iterator("slide_v", sshift = -shift, eshift = shift)
    slid <- gextract("slide_v", scope, iterator = binsize)

    nbins <- 2 * shift / binsize + 1
    bins <- slid[, c("chrom", "start", "end")]
    separate <- rep(NA_real_, nrow(bins))
    for (offset in seq_len(nbins)) {
        idx <- which((bins$start / binsize) %% nbins == offset - 1)
        if (length(idx)) {
            r <- gextract("slide_v", bins[idx, ], iterator = bins[idx, ])
            separate[idx] <- r$slide_v
        }
    }
    list(slid = slid$slide_v, separate = separate)
}

test_that("windows of a single avg, nearest, min or max virtual track taken from the previous window equal windows read on their own", {
    scope <- gintervals(c(1, 2), 0, 400000)
    for (func in c("avg", "nearest", "min", "max")) {
        for (shift in c(100, 500, 2500)) {
            res <- sliding_vs_separate("test.fixedbin", func, shift, scope)
            expect_gt(sum(!is.na(res$slid)), 1000)
            expect_identical(res$slid, res$separate, info = paste(func, shift))
        }
    }
})

test_that("they do for values of very different magnitudes, signs, zeros, NaN and infinite values", {
    withr::local_options(gmultitasking = FALSE)
    set.seed(60427)
    scope <- gintervals(1, 0, 300000)
    binsize <- gtrack.info("test.fixedbin")$bin.size
    n <- 300000 / binsize
    vals <- function(kind) {
        switch(kind,
            wide = sample(c(-1, 1), n, TRUE) * 10^runif(n, -30, 30),
            mixed = {
                v <- round(rnorm(n, 0, 3))
                v[sample(n, n / 10)] <- 10^runif(n / 10, -20, 20)
                v[sample(n, n / 20)] <- NaN
                v[sample(n, n / 50)] <- Inf
                v[sample(n, n / 50)] <- -Inf
                v[seq(2000, 2600)] <- NaN
                v[seq(4000, 4300)] <- 0
                v[seq(4050, 4100)] <- -0
                v
            },
            ties = sample(c(-0, 0, 1, 1, 2, -2, NaN), n, TRUE)
        )
    }
    for (kind in c("wide", "mixed", "ties")) {
        track <- paste0("test.slide_", kind)
        bins <- giterator.intervals(intervals = scope, iterator = binsize)
        gtrack.create_dense(track, "", bins, vals(kind), binsize, NaN)
        withr::defer(gtrack.rm(track, force = TRUE))
        for (func in c("avg", "min", "max")) {
            for (shift in c(100, 1000)) {
                res <- sliding_vs_separate(track, func, shift, scope)
                expect_identical(res$slid, res$separate, info = paste(kind, func, shift))
                # the sign of a zero too
                expect_identical(1 / res$slid, 1 / res$separate, info = paste(kind, func, shift))
            }
        }
    }
})

test_that("an iterator coarser than the bins and windows that grow and shrink at the chromosome ends give the same values", {
    scope <- gintervals(c(1, 2))
    binsize <- gtrack.info("test.fixedbin")$bin.size
    for (func in c("avg", "max")) {
        gvtrack.create("slide_v", "test.fixedbin", func)
        gvtrack.iterator("slide_v", sshift = -1000, eshift = 1000)
        ends <- gintervals(c(1, 1, 2), c(0, 247000000, 0), c(100000, 247249719, 100000))
        slid <- gextract("slide_v", ends, iterator = 3 * binsize)
        withr::local_envvar(MISHA_DISABLE_SPATIAL_SLIDING = "1")
        rows <- slid[, c("chrom", "start", "end")]
        odd <- seq(1, nrow(rows), by = 40)
        sep <- do.call(rbind, lapply(odd, function(i) gextract("slide_v", rows[i, ], iterator = rows[i, ])))
        expect_identical(slid$slide_v[odd], sep$slide_v, info = func)
        gvtrack.rm("slide_v")
    }
})

test_that("a window of an indexed track does not continue the last one of the chromosome before", {
    local_db_state()
    gdb.init_examples()
    # only an indexed track keeps its reader from chromosome to chromosome
    suppressMessages(gdb.convert_to_indexed(force = TRUE, validate = FALSE, convert_tracks = TRUE, convert_intervals = FALSE))
    expect_true(file.exists(file.path(.track_dir("dense_track"), "track.idx")))
    withr::local_options(gmultitasking = FALSE)
    # the last window of chr1 is next to the first of chr2
    iv <- gintervals(c(1, 1, 2, 2), c(100000, 100050, 100100, 100150), c(100050, 100100, 100150, 100200))
    withr::defer(gvtrack.rm("v"))
    for (func in c("avg", "sum", "min", "max", "nearest")) {
        gvtrack.create("v", "dense_track", func)
        gvtrack.iterator("v", sshift = -2000, eshift = 2000)
        alone <- vapply(1:4, function(i) gextract("v", iv[i, ], iterator = iv[i, ])$v, numeric(1))
        expect_identical(gextract("v", iv, iterator = iv)$v, alone, info = func)
    }
})
