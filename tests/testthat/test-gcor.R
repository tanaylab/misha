# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

test_that("gcor supports positional intervals as last argument", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    # Named intervals argument (baseline)
    cor_named <- gcor("dense_track", "sparse_track", intervals = intervals, iterator = iterator)

    # Positional intervals as last argument
    cor_positional <- gcor("dense_track", "sparse_track", intervals, iterator = iterator)

    expect_equal(cor_positional, cor_named)

    # Multiple pairs with positional intervals
    cor_multi_named <- gcor(
        "dense_track", "sparse_track",
        "dense_track", "dense_track",
        intervals = intervals, iterator = iterator
    )
    cor_multi_positional <- gcor(
        "dense_track", "sparse_track",
        "dense_track", "dense_track",
        intervals,
        iterator = iterator
    )

    expect_equal(cor_multi_positional, cor_multi_named)
})

test_that("gcor supports named intervals set as positional argument", {
    gdb.init_examples()
    iterator <- 1000

    # Create a named interval set for testing
    intervs <- gintervals(1, 0, 10000)
    gintervals.save("test_intervs", intervs)
    withr::defer(gintervals.rm("test_intervs", force = TRUE))

    # Named intervals argument (baseline)
    cor_named <- gcor("dense_track", "sparse_track", intervals = "test_intervs", iterator = iterator)

    # Named interval set passed positionally
    cor_positional <- gcor("dense_track", "sparse_track", "test_intervs", iterator = iterator)

    expect_equal(cor_positional, cor_named)
})

test_that("gcor defaults to ALLGENOME when no intervals provided", {
    gdb.init_examples()
    iterator <- 1000

    # Explicit ALLGENOME
    cor_explicit <- gcor("dense_track", "sparse_track", intervals = .misha$ALLGENOME, iterator = iterator)

    # Implicit ALLGENOME (no intervals argument)
    cor_implicit <- gcor("dense_track", "sparse_track", iterator = iterator)

    expect_equal(cor_implicit, cor_explicit)
})

test_that("gcor errors with odd number of tracks and non-interval last argument", {
    gdb.init_examples()

    # Odd number of track expressions where last arg is not an interval
    # The error can come from the check for even number of tracks or from .gcall
    # when it tries to use the track as intervals
    expect_error(
        gcor("dense_track", "sparse_track", "dense_track", iterator = 1000)
    )
})

test_that("gcor matches cor on extracted values", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    cor_only <- gcor("dense_track", "sparse_track", intervals = intervals, iterator = iterator)
    stats <- gcor("dense_track", "sparse_track", intervals = intervals, iterator = iterator, details = TRUE)
    vals <- gextract("dense_track", "sparse_track", intervals = intervals, iterator = iterator)

    x <- vals[["dense_track"]]
    y <- vals[["sparse_track"]]
    complete <- stats::complete.cases(x, y)

    x_complete <- x[complete]
    y_complete <- y[complete]

    expect_equal(unname(cor_only), cor(x, y, use = "complete.obs"), tolerance = 1e-10)
    expect_equal(unname(stats[1, "n"]), length(x))
    expect_equal(unname(stats[1, "n.na"]), sum(!complete))
    expect_equal(unname(stats[1, "mean1"]), mean(x_complete), tolerance = 1e-10)
    expect_equal(unname(stats[1, "mean2"]), mean(y_complete), tolerance = 1e-10)
    expect_equal(unname(stats[1, "sd1"]), stats::sd(x_complete), tolerance = 1e-10)
    expect_equal(unname(stats[1, "sd2"]), stats::sd(y_complete), tolerance = 1e-10)
    expect_equal(unname(stats[1, "cov"]), stats::cov(x_complete, y_complete), tolerance = 1e-10)
    expect_equal(unname(stats[1, "cor"]), cor(x, y, use = "complete.obs"), tolerance = 1e-10)

    cor_multi <- gcor(
        "dense_track",
        "sparse_track",
        "dense_track",
        "dense_track",
        intervals = intervals,
        iterator = iterator,
        names = c("dense_sparse", "dense_dense")
    )
    expect_equal(names(cor_multi), c("dense_sparse", "dense_dense"))
    expect_equal(unname(cor_multi[["dense_sparse"]]), cor(x, y, use = "complete.obs"), tolerance = 1e-10)
    expect_equal(unname(cor_multi[["dense_dense"]]), cor(x, x, use = "complete.obs"), tolerance = 1e-10)
})

# =============================================================================
# Spearman correlation tests
# =============================================================================

test_that("gcor method='spearman.exact' matches cor() with method='spearman'", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    cor_spearman <- gcor("dense_track", "sparse_track",
        intervals = intervals, iterator = iterator, method = "spearman.exact"
    )
    vals <- gextract("dense_track", "sparse_track", intervals = intervals, iterator = iterator)

    x <- vals[["dense_track"]]
    y <- vals[["sparse_track"]]

    expected_cor <- cor(x, y, method = "spearman", use = "complete.obs")
    expect_equal(unname(cor_spearman), expected_cor, tolerance = 1e-10)
})

test_that("gcor method='spearman.exact' returns correct details", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    stats <- gcor("dense_track", "sparse_track",
        intervals = intervals, iterator = iterator, method = "spearman.exact", details = TRUE
    )
    vals <- gextract("dense_track", "sparse_track", intervals = intervals, iterator = iterator)

    x <- vals[["dense_track"]]
    y <- vals[["sparse_track"]]
    complete <- stats::complete.cases(x, y)

    # Spearman should have n, n.na, cor columns
    expect_true(all(c("n", "n.na", "cor") %in% colnames(stats)))
    expect_equal(unname(stats[1, "n"]), length(x))
    expect_equal(unname(stats[1, "n.na"]), sum(!complete))
    expect_equal(unname(stats[1, "cor"]), cor(x, y, method = "spearman", use = "complete.obs"), tolerance = 1e-10)
})

test_that("gcor method='spearman' (approximate) gives reasonable results", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    cor_approx <- gcor("dense_track", "sparse_track",
        intervals = intervals, iterator = iterator, method = "spearman"
    )
    cor_exact <- gcor("dense_track", "sparse_track",
        intervals = intervals, iterator = iterator, method = "spearman.exact"
    )

    # Approximate should be close to exact (within reasonable tolerance)
    # For small datasets, they should be identical
    expect_equal(unname(cor_approx), unname(cor_exact), tolerance = 0.05)
})

test_that("gcor method='pearson' is unchanged (default behavior)", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    # Default (no method specified)
    cor_default <- gcor("dense_track", "sparse_track", intervals = intervals, iterator = iterator)

    # Explicit Pearson
    cor_pearson <- gcor("dense_track", "sparse_track",
        intervals = intervals, iterator = iterator, method = "pearson"
    )

    expect_equal(cor_default, cor_pearson)

    # Verify it's actually Pearson (not Spearman)
    vals <- gextract("dense_track", "sparse_track", intervals = intervals, iterator = iterator)
    x <- vals[["dense_track"]]
    y <- vals[["sparse_track"]]
    expected_pearson <- cor(x, y, method = "pearson", use = "complete.obs")
    expected_spearman <- cor(x, y, method = "spearman", use = "complete.obs")

    expect_equal(unname(cor_default), expected_pearson, tolerance = 1e-10)
    # Ensure Pearson and Spearman give different results for this data
    expect_false(isTRUE(all.equal(expected_pearson, expected_spearman)))
})

test_that("gcor Spearman works with multiple pairs", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    cor_multi <- gcor(
        "dense_track", "sparse_track",
        "dense_track", "dense_track",
        intervals = intervals, iterator = iterator, method = "spearman.exact",
        names = c("dense_sparse", "dense_dense")
    )

    vals <- gextract("dense_track", "sparse_track", intervals = intervals, iterator = iterator)
    x <- vals[["dense_track"]]
    y <- vals[["sparse_track"]]

    expect_equal(names(cor_multi), c("dense_sparse", "dense_dense"))
    expect_equal(unname(cor_multi[["dense_sparse"]]), cor(x, y, method = "spearman", use = "complete.obs"), tolerance = 1e-10)
    expect_equal(unname(cor_multi[["dense_dense"]]), cor(x, x, method = "spearman", use = "complete.obs"), tolerance = 1e-10)
})

test_that("gcor handles ties correctly for Spearman", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    # The dense_track likely has ties; verify that Spearman handles them correctly
    cor_spearman <- gcor("dense_track", "sparse_track",
        intervals = intervals, iterator = iterator, method = "spearman.exact"
    )

    vals <- gextract("dense_track", "sparse_track", intervals = intervals, iterator = iterator)
    x <- vals[["dense_track"]]
    y <- vals[["sparse_track"]]

    # R's cor() uses average rank for ties by default, which should match our implementation
    expected <- cor(x, y, method = "spearman", use = "complete.obs")
    expect_equal(unname(cor_spearman), expected, tolerance = 1e-10)
})

test_that("gcor Spearman handles all NaN gracefully", {
    gdb.init_examples()
    # Use a small region where one track might be all NaN
    # Or test with a virtual track that's always NaN
    # For now, just verify the function doesn't crash with mostly valid data
    intervals <- gintervals(1, 0, 1000)
    iterator <- 100

    # This should work without error
    result <- gcor("dense_track", "sparse_track",
        intervals = intervals, iterator = iterator, method = "spearman.exact"
    )
    expect_true(is.numeric(result))
})

test_that("gcor spearman.exact enforces gmax.data.size (single-task)", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    withr::local_options(list(gmax.data.size = 1, gmultitasking = FALSE))
    expect_error(
        gcor("dense_track", "dense_track",
            intervals = intervals, iterator = iterator, method = "spearman.exact"
        ),
        "gmax.data.size"
    )
})

test_that("gcor spearman.exact enforces gmax.data.size (multitask)", {
    gdb.init_examples()
    intervals <- gintervals(1, 0, 10000)
    iterator <- 1000

    withr::local_options(list(gmax.data.size = 1, gmultitasking = TRUE))
    expect_error(
        gcor("dense_track", "dense_track",
            intervals = intervals, iterator = iterator, method = "spearman.exact"
        ),
        "gmax.data.size"
    )
})

test_that("gcor spearman.exact applies gmax.data.size to each pair, also when multitasking", {
    gdb.init_examples()
    s <- gsummary("dense_track")
    n <- s[["Total intervals"]] - s[["NaN intervals"]]
    two_pairs <- function(multitask, limit, expr4) {
        withr::with_options(
            list(gmultitasking = multitask, gmax.processes = 4, gmax.data.size = limit),
            gcor("dense_track", "dense_track * 2", "dense_track", expr4,
                intervals = gintervals.all(), method = "spearman.exact"
            )
        )
    }

    # n values in each pair: within the limit, though the two pairs together are not
    for (multitask in c(FALSE, TRUE)) {
        expect_equal(unname(two_pairs(multitask, 1.5 * n, "dense_track + 1")), c(1, 1))
    }

    # the first pair over the limit and the second empty: here the same error both ways (a pair
    # over the limit across several kids can report a different lower bound)
    err <- function(multitask) tryCatch(two_pairs(multitask, n - 1, "dense_track + NA"), error = conditionMessage)
    expect_match(err(FALSE), sprintf("Result size (at least %d records) exceeded the maximum allowed", n), fixed = TRUE)
    expect_identical(err(TRUE), err(FALSE))
})

test_that("gcor without an iterator gives each pair the iterator of its own expressions", {
    gdb.init_examples()
    gtrack.create("gcor_dense100", "", "dense_track", iterator = 100)
    scope <- gintervals(c(1, 2), 0, c(200000, 150000))
    one_pair <- function(e1, e2, method) gcor(e1, e2, intervals = scope, method = method, details = TRUE)

    for (multitask in c(FALSE, TRUE)) {
        withr::local_options(list(gmultitasking = multitask, gmax.processes = 4))
        for (method in c("pearson", "spearman", "spearman.exact")) {
            # pairs of different bin sizes and formats, interleaved
            got <- gcor("dense_track", "dense_track * 2", "gcor_dense100", "gcor_dense100 + 1",
                "sparse_track", "sparse_track + 1", "dense_track", "dense_track + 3",
                intervals = scope, method = method, details = TRUE
            )
            expected <- rbind(
                one_pair("dense_track", "dense_track * 2", method),
                one_pair("gcor_dense100", "gcor_dense100 + 1", method),
                one_pair("sparse_track", "sparse_track + 1", method),
                one_pair("dense_track", "dense_track + 3", method)
            )
            expect_identical(got, expected)
            expect_equal(got$n, c(7000, 3500, 692, 7000))
            expect_equal(unname(got$cor), rep(1, 4))

            cors <- gcor("gcor_dense100", "gcor_dense100 + 1", "dense_track", "dense_track * 2",
                intervals = scope, method = method
            )
            expect_identical(names(cors), c("gcor_dense100~gcor_dense100 + 1", "dense_track~dense_track * 2"))
            expect_identical(unname(cors), c(got$cor[2], got$cor[1]))
        }
    }
})

test_that("gcor with virtual tracks gives each pair its own iterator", {
    gdb.init_examples()
    scope <- gintervals(c(1, 2), 0, c(200000, 150000))
    gvtrack.create("gcor_v", "dense_track", func = "avg")
    withr::defer(gvtrack.rm("gcor_v"))
    expected <- gcor("dense_track", "dense_track * 2", "sparse_track", "sparse_track + 1",
        intervals = scope, details = TRUE
    )
    got <- gcor("gcor_v", "dense_track * 2", "sparse_track", "sparse_track + 1",
        intervals = scope, details = TRUE
    )
    expect_equal(unname(as.matrix(got)), unname(as.matrix(expected)), tolerance = 1e-12)
})

test_that("gcor raises the iterator error for a pair whose expressions cannot share an iterator", {
    gdb.init_examples()
    gtrack.create("gcor_dense100", "", "dense_track", iterator = 100)
    gtrack.create_sparse("gcor_sparse2", "", gintervals(1, c(0, 1000), c(100, 1100)), c(1, 2))
    sc <- gintervals(1, 0, 20000)

    expect_equal(unname(gcor("sparse_track", "sparse_track * 2", intervals = sc)), 1)
    expect_error(gcor("dense_track", "sparse_track", intervals = sc), "Cannot implicitly determine iterator policy")
    expect_error(
        gcor("dense_track", "dense_track", "dense_track", "sparse_track", intervals = sc),
        "tracks in different formats"
    )
    expect_error(
        gcor("dense_track", "dense_track", "dense_track", "gcor_dense100", intervals = sc),
        "tracks with different bin sizes"
    )
    expect_error(
        gcor("dense_track", "dense_track", "sparse_track", "gcor_sparse2", intervals = sc),
        "more than one sparse track"
    )
})

test_that("gcor with a virtual track that has a dimension projection scans all pairs together", {
    gdb.init_examples()
    gtrack.create("gcor_dense200", "", "dense_track", iterator = 200)
    gtrack.create("gcor_dense50", "", "dense_track", iterator = 50)
    gvtrack.create("gcor_vdim", "gcor_dense200", "max")
    gvtrack.iterator("gcor_vdim", dim = 1)
    withr::defer(gvtrack.rm("gcor_vdim"))
    # one scan over all the expressions, whose bin sizes differ, not the pair of gcor_vdim alone
    expect_error(
        gcor("gcor_vdim", "gcor_vdim", "dense_track", "gcor_dense50"),
        "tracks with different bin sizes"
    )
    expect_error(
        gcor("gcor_vdim", "gcor_vdim", "dense_track", "gcor_dense50", intervals = gintervals.2d(1, 0, 1e5, 1, 0, 1e5)),
        "tracks with different bin sizes"
    )
    expect_true(.gcor_has_dim_projection(c("gcor_vdim * 2", "dense_track")))
    expect_false(.gcor_has_dim_projection(c("dense_track", "gcor_dense50")))
})

test_that("gcor with an explicit iterator scans all pairs over it", {
    gdb.init_examples()
    gtrack.create("gcor_dense100", "", "dense_track", iterator = 100)
    sc <- gintervals(1, 0, 100000)
    got <- gcor("dense_track", "gcor_dense100", "sparse_track", "dense_track",
        intervals = sc, iterator = 100, details = TRUE
    )
    expected <- rbind(
        gcor("dense_track", "gcor_dense100", intervals = sc, iterator = 100, details = TRUE),
        gcor("sparse_track", "dense_track", intervals = sc, iterator = 100, details = TRUE)
    )
    expect_identical(got, expected)
    expect_equal(got$n, c(1000, 1000))
})

test_that("gcor with 2D tracks uses one iterator for all the pairs", {
    gdb.init_examples()
    r <- gextract("rects_track", gintervals.2d.all())
    gtrack.2d.create("gcor_rects2", "", r[, 1:6], seq_len(nrow(r)))
    gtrack.create("gcor_dense50", "", "dense_track * 3 + 1", iterator = 50)
    band <- c(-1e6, 1e6)

    for (b in list(NULL, band)) {
        expect_error(
            gcor("rects_track", "rects_track * 2", "gcor_rects2", "gcor_rects2 + 1", band = b),
            "more than one rectangles track"
        )
    }
    expect_error(
        gcor("rects_track", "rects_track * 2", "dense_track", "gcor_dense50"),
        "tracks in different formats"
    )
    gvtrack.create("gcor_v2d", "rects_track", func = "area")
    withr::defer(gvtrack.rm("gcor_v2d"))
    expect_error(gcor("gcor_v2d", "rects_track", "dense_track", "gcor_dense50"))

    # pairs on one 2D track share its iterator, with and without a band
    for (b in list(NULL, band)) {
        got <- gcor("rects_track", "rects_track * 2", "rects_track", "rects_track + 1", band = b, details = TRUE)
        expect_equal(unname(got$cor), c(1, 1))
        expect_identical(got$n[1], got$n[2])
    }
})
