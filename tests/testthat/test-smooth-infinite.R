# gtrack.smooth of an expression with infinite values, against the windowed mean it is defined as
restore_groot_on_exit()

test_that("an infinite value changes only the bins whose window holds it", {
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "a.fa")
    writeLines(c(">chr1", strrep("A", 10000), ">chr2", "AAAA"), fasta)
    suppressMessages(gdb.create(file.path(dir, "db"), fasta, format = "per-chromosome"))
    suppressMessages(gsetroot(file.path(dir, "db")))
    n <- 1000
    k <- 12 # bins of the window on each side
    bins <- gintervals("chr1", seq(0, by = 10, length.out = n), seq(10, by = 10, length.out = n))
    set.seed(60427)
    values <- round(rnorm(n), 3)
    values[runif(n) < 0.3] <- NaN
    infinite <- c(4, 201, 211, 401, 416, 601, n)
    values[infinite] <- c(-Inf, Inf, Inf, Inf, -Inf, -Inf, Inf)
    finite <- ifelse(is.infinite(values), 0, values)
    # infinite in the expression only: a track is read with NaN in their place
    gtrack.create_dense("t", "", bins, finite, 10, NaN)
    gtrack.create_dense("sign", "", bins, ifelse(is.infinite(values), sign(values), 0), 10, NaN)
    gtrack.create_dense("absent", "", bins, ifelse(is.infinite(values), NaN, values), 10, NaN)
    written <- function(track) {
        con <- file(file.path(dir, "db/tracks", paste0(track, ".track"), "chr1"), "rb")
        on.exit(close(con))
        readBin(con, "integer", 1)
        readBin(con, "numeric", n, size = 4)
    }

    for (alg in c("LINEAR_RAMP", "MEAN")) {
        w <- if (alg == "MEAN") rep(1, 2 * k + 1) else k + 1 - abs(-k:k)
        for (thr in c(0, 9)) {
            for (smooth_nans in c(FALSE, TRUE)) {
                expected <- vapply(seq_len(n), function(i) {
                    at <- i + -k:k
                    v <- ifelse(at >= 1 & at <= n, values[pmin(pmax(at, 1), n)], NaN)
                    ok <- !is.nan(v)
                    if ((is.nan(values[i]) && !smooth_nans) || !any(ok) || sum(w[ok]) < thr) NaN else sum(v[ok] * w[ok]) / sum(w[ok])
                }, numeric(1))
                weight_thr <- if (alg == "MEAN") thr else thr / (k + 1)
                gtrack.smooth("s", "", "ifelse(sign == 0, t, sign / 0)", 2 * k * 10, weight_thr, smooth_nans, alg, iterator = 10)
                gtrack.smooth("s_absent", "", "absent", 2 * k * 10, weight_thr, smooth_nans, alg, iterator = 10)
                got <- written("s")
                expect_equal(got, expected, tolerance = 1e-5)
                # a bin whose window holds none of them: as if they were missing, to the last bit
                far <- vapply(seq_len(n), function(i) all(abs(i - infinite) > k), logical(1))
                expect_gt(sum(far), 700)
                expect_identical(got[far], written("s_absent")[far])
                gtrack.rm("s", force = TRUE)
                gtrack.rm("s_absent", force = TRUE)
            }
        }
    }
})
