# Values equal to a break, or next to one, in the functions that bin values. The reference
# compares the values with the breaks themselves: bins (b0, b1], (b1, b2], ..., the first
# one [b0, b1] with include.lowest.

create_isolated_test_db()

expected_bins <- function(v, breaks, include_lowest) {
    bins <- findInterval(v, breaks, left.open = TRUE)
    bins[is.na(v) | v <= breaks[1] | v > breaks[length(breaks)]] <- NA
    if (include_lowest) {
        bins[!is.na(v) & v == breaks[1]] <- 1
    }
    bins
}

# The next double above (dir = 1) or below (dir = -1) x
next_double <- function(x, dir) {
    y <- x
    for (i in seq_along(x)) {
        step <- if (x[i] == 0) 4.9406564584124654e-324 else abs(x[i]) * .Machine$double.eps
        while (step > 0 && x[i] + dir * step / 2 != x[i]) {
            step <- step / 2
        }
        y[i] <- x[i] + dir * step
    }
    y
}

bin_edge_breaks <- function() {
    set.seed(60427)
    res <- list(
        tenths = (1:10) / 10,
        seq_tenths = seq(0.1, 1, by = 0.1),
        from_zero = (0:10) / 10,
        whole = 3:30,
        one_bin = c(0.1, 0.7),
        negative = seq(-1, -0.1, length.out = 13),
        across_zero = seq(-0.7, 1.1, length.out = 19),
        uneven = c(0.1, 0.2, 0.35, 0.7, 5),
        nearly_even = c(0, 1, 2.2, 2.9, 4.1, 5),
        far_outer = c(-1e9, 0.1, 1e9),
        infinite = c(-Inf, 0, 0.3, Inf),
        # steps equal as float (0 or infinity), but not equal
        tiny_uneven = c(0, 1e-60, 5e-60, 6e-60),
        huge_uneven = c(0, 1e39, 5e39, 6e39)
    )
    for (i in 1:4) {
        n <- sample(150, 1)
        first <- rnorm(1, sd = 3)
        res[[paste0("steps", i)]] <- first + sample(c(0.01, 0.05, 0.1, 0.3, 1 / 3), 1) * (0:n)
        res[[paste0("rounded", i)]] <- round(round(first, 1) + (0:n) / 10, 1)
        res[[paste0("random", i)]] <- sort(rnorm(n + 1))
    }
    res
}

bin_edge_values <- function(breaks) {
    set.seed(60427)
    b <- breaks[is.finite(breaks)]
    far <- max(abs(b), 1)
    v <- c(
        b, next_double(b, 1), next_double(b, -1), runif(200, b[1], b[length(b)]),
        NA, Inf, -Inf, -far - 1, far + 1, 0, 4.9406564584124654e-324
    )
    sample(v)
}

test_that("a value equal to a break is in the bin that ends at it", {
    withr::local_options(list(gmultitasking = FALSE))
    withr::defer(rm("bin_edge_v", envir = globalenv()))
    # the index of each bin of a track, to give the values as doubles
    gtrack.create_dense("test.tmp_bin_edge_index", "", gintervals(1, 0:999 * 20, 1:1000 * 20), 1:1000, 20, NaN)
    withr::defer(gtrack.rm("test.tmp_bin_edge_index", force = TRUE))
    index <- "test.tmp_bin_edge_index"
    expr <- "bin_edge_v[test.tmp_bin_edge_index]"
    all_breaks <- bin_edge_breaks()
    for (name in names(all_breaks)) {
        b <- all_breaks[[name]]
        v <- bin_edge_values(b)
        assign("bin_edge_v", v, envir = globalenv())
        n <- length(b) - 1
        iv <- gintervals(1, 0, length(v) * 20)
        expect_identical(gextract(expr, iv, iterator = 20, colnames = "x")$x, v)
        for (lowest in c(FALSE, TRUE)) {
            info <- paste(name, "include.lowest =", lowest)
            bins <- expected_bins(v, b, lowest)
            counts <- tabulate(bins[!is.na(bins)], n)
            expect_equal(as.vector(gdist(expr, b, intervals = iv, include.lowest = lowest, iterator = 20)), counts, info = info)

            got <- glookup(1:n, expr, b, include.lowest = lowest, force.binning = FALSE, intervals = iv, iterator = 20)
            expect_equal(got$value, as.numeric(bins), info = info)
            forced <- ifelse(is.na(bins) & !is.na(v), ifelse(v <= b[1], 1, n), bins)
            got <- glookup(1:n, expr, b, include.lowest = lowest, intervals = iv, iterator = 20)
            expect_equal(got$value, as.numeric(forced), info = info)

            p <- gpartition(expr, b, iv, include.lowest = lowest, iterator = 20)
            got <- rep(NA_real_, length(v))
            for (i in seq_len(NROW(p))) {
                got[(p$start[i] / 20 + 1):(p$end[i] / 20)] <- p$bin[i]
            }
            expect_equal(got, as.numeric(bins), info = info)

            got <- gbins.summary(expr, b, expr = index, intervals = iv, include.lowest = lowest, iterator = 20)
            expect_equal(as.vector(got[, 1]), counts, info = info)
            got <- gbins.quantiles(expr, b, expr = index, percentiles = c(0, 1), intervals = iv, include.lowest = lowest, iterator = 20)
            for (k in which(counts > 0)) {
                expect_equal(as.vector(matrix(got, ncol = 2)[k, ]), range(which(bins == k)), info = info)
            }
        }
    }
})

test_that("a rounded track is binned as cut() bins it, single process and multitask", {
    b <- (1:10) / 10
    expr <- "round(test.fixedbin, 1)"
    x <- gextract(expr, .misha$ALLGENOME[[1]], iterator = 50, colnames = "x")$x
    bins <- as.integer(cut(x, b))
    expect_true(any(x %in% b))
    for (mt in c(FALSE, TRUE)) {
        withr::local_options(list(gmultitasking = mt, gmin.scope4process = 1000, gmax.processes = 4))
        expect_equal(as.vector(gdist(expr, b, iterator = 50)), tabulate(bins[!is.na(bins)], 9))
        track <- paste0("test.tmp_bin_edges", mt)
        withr::defer(gtrack.rm(track, force = TRUE))
        gtrack.lookup(track, "", 1:9, expr, b, force.binning = FALSE, iterator = 50)
        expect_equal(gextract(track, .misha$ALLGENOME[[1]], iterator = 50, colnames = "x")$x, as.numeric(bins))
    }
})
