# Quantiles of values that hold infinities: an order statistic of +-Inf is that infinity. The reference spells out the
# type 7 quantile, since v1 * (1 - w) + v2 * w is NaN whenever an infinity takes part.

quantile_ref <- function(x, p) {
    x <- sort(x[!is.na(x)])
    i <- (length(x) - 1) * p
    lo <- x[floor(i) + 1]
    hi <- x[ceiling(i) + 1]
    w <- i - floor(i)
    ifelse(lo == hi | w == 0, lo, ifelse(is.infinite(lo), lo, ifelse(is.infinite(hi), hi, lo * (1 - w) + hi * w)))
}

PERCENTILES <- c(0, 0.001, 0.01, 0.25, 0.5, 0.75, 0.99, 0.999, 1)

inf_db <- function(env = parent.frame()) {
    local_db_state(env = env)
    gdb.init_examples()
    withr::local_options(list(gmax.processes = 4, gmin.scope4process = 0), .local_envir = env)
}

# values as misha holds them
as_float <- function(x) {
    readBin(writeBin(as.numeric(x), raw(), size = 4), "numeric", length(x), size = 4)
}

INF_EXPRS <- c(
    "log(dense_track)", "-log(dense_track)", "ifelse(dense_track > 0.1, 1 / 0, log(dense_track))",
    "ifelse(dense_track > 0.1, 1 / 0, -1 / 0)"
)

test_that("gquantiles gives the infinite order statistics", {
    inf_db()
    for (expr in INF_EXPRS) {
        x <- gextract(expr, gintervals.all(), colnames = "v")$v
        expect_true(any(is.infinite(x)))
        ref <- quantile_ref(as_float(x), PERCENTILES)
        expect_false(anyNA(ref))
        for (multitask in c(FALSE, TRUE)) {
            withr::local_options(gmultitasking = multitask)
            expect_equal(unname(gquantiles(expr, PERCENTILES)), ref, tolerance = 1e-12, info = paste(expr, multitask))
            # more percentiles than are found one by one
            many <- seq(0, 1, length.out = 501)
            expect_equal(unname(gquantiles(expr, many)), quantile_ref(as_float(x), many), tolerance = 1e-12)
        }
    }
})

test_that("a sampled gquantiles gives infinities, not NaN", {
    inf_db()
    n <- sum(!is.na(gextract("dense_track", gintervals.all(), colnames = "v")$v))
    for (multitask in c(FALSE, TRUE)) {
        for (edge in c(0, 50)) {
            withr::local_options(list(gmultitasking = multitask, gmax.data.size = n %/% 5, gquantile.edge.data.size = edge))
            set.seed(60427)
            q <- suppressWarnings(gquantiles("ifelse(dense_track > 0.1, 1 / 0, -1 / 0)", PERCENTILES))
            expect_true(all(is.infinite(q)))
            expect_equal(unname(q[c(1, 9)]), c(-Inf, Inf))
        }
    }
})

test_that("gintervals.quantiles and gbins.quantiles give the infinite order statistics", {
    inf_db()
    iv <- gintervals(c("chr1", "chr1", "chr2"), c(0, 200000, 0), c(100000, 300000, 200000))
    for (expr in INF_EXPRS) {
        x <- gextract(expr, iv, colnames = "v")
        ref <- t(sapply(split(as_float(x$v), x$intervalID), quantile_ref, PERCENTILES))
        for (multitask in c(FALSE, TRUE)) {
            withr::local_options(gmultitasking = multitask)
            got <- gintervals.quantiles(expr, PERCENTILES, iv)
            expect_equal(unname(as.matrix(got[, -(1:3)])), unname(ref), tolerance = 1e-12)
        }
    }

    breaks <- c(0, 0.05, 0.1, 1)
    d <- gextract("dense_track", "log(dense_track)", gintervals.all(), colnames = c("d", "v"))
    ref <- t(sapply(split(as_float(d$v), cut(d$d, breaks, include.lowest = TRUE)), quantile_ref, PERCENTILES))
    got <- gbins.quantiles("dense_track", breaks,
        expr = "log(dense_track)", percentiles = PERCENTILES,
        intervals = gintervals.all(), include.lowest = TRUE
    )
    expect_true(any(is.infinite(ref)))
    expect_equal(matrix(got, nrow(ref)), unname(ref), tolerance = 1e-12)
})

test_that("a quantile virtual track gives the infinite order statistics", {
    inf_db()
    src <- gintervals("chr1", seq(0, 990, 10), seq(5, 995, 10))
    withr::local_seed(60427)
    windows <- gintervals("chr1", seq(0, 900, 50), seq(60, 960, 50))
    filter <- gintervals("chr1", seq(20, 980, 100), seq(47, 1007, 100))
    for (infinite in c(-Inf, Inf)) {
        src$score <- sample(c(infinite, infinite, 1:5), 100, TRUE)
        for (p in c(0, 0.1, 0.5, 0.77, 1)) {
            for (masked in c(FALSE, TRUE)) {
                gvtrack.create("q", src, "quantile", params = p)
                used <- src
                if (masked) {
                    gvtrack.filter("q", filter)
                    part <- function(iv) sapply(seq_len(nrow(iv)), function(i) !any(filter$start <= iv$start[i] & filter$end >= iv$end[i]))
                    used <- src[part(src), ]
                }
                got <- gextract("q", windows, iterator = windows)
                got <- got[order(got$intervalID), "q"]
                ref <- sapply(seq_len(nrow(windows)), function(i) {
                    x <- used$score[used$start < windows$end[i] & used$end > windows$start[i]]
                    if (length(x)) quantile_ref(x, p) else NaN
                })
                expect_equal(got, ref, tolerance = 1e-6, info = paste(p, masked))
            }
        }
    }
})
