pwm_sample_pssm <- function() {
    matrix(c(
        0.7, 0.1, 0.1, 0.1,
        0.05, 0.05, 0.85, 0.05,
        1, 1, 1, 1
    ), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
}

test_that("gseq.pwm_sample draws each position from its row of the matrix", {
    p <- pwm_sample_pssm()
    s <- gseq.pwm_sample(p, 100000, seed = 60427)
    expect_type(s, "character")
    expect_length(s, 100000)
    expect_true(all(nchar(s) == 3))
    chars <- do.call(rbind, strsplit(s, ""))
    f <- t(vapply(1:3, function(j) table(factor(chars[, j], levels = c("A", "C", "G", "T"))) / length(s), numeric(4)))
    expect_lt(max(abs(f - p / rowSums(p))), 0.006)
    # a base of probability 0 is never drawn
    q <- rbind(p[1:2, ], c(A = 0, C = 0, G = 1, T = 0))
    expect_true(all(substr(gseq.pwm_sample(q, 1000, seed = 60427), 3, 3) == "G"))
})

test_that("gseq.pwm_sample is reproducible", {
    p <- pwm_sample_pssm()
    a <- gseq.pwm_sample(p, 50, seed = 60427)
    expect_identical(gseq.pwm_sample(p, 50, seed = 60427), a)
    expect_identical(gseq.pwm_sample(p, 5, seed = 60427), a[1:5])
    expect_false(identical(gseq.pwm_sample(p, 50, seed = 60428), a))
    # with set.seed
    set.seed(60427)
    b <- gseq.pwm_sample(p, 50)
    set.seed(60427)
    expect_identical(gseq.pwm_sample(p, 50), b)
    # seed leaves the generator as it was
    set.seed(1)
    x <- stats::runif(1)
    set.seed(1)
    gseq.pwm_sample(p, 10, seed = 60427)
    expect_identical(stats::runif(1), x)
})

test_that("gseq.pwm_sample takes counts, data frames and extra columns, and checks its arguments", {
    p <- pwm_sample_pssm()
    expect_identical(gseq.pwm_sample(p * 20, 30, seed = 60427), gseq.pwm_sample(p, 30, seed = 60427))
    df <- cbind(as.data.frame(p[, 4:1]), pos = 1:3)
    expect_identical(gseq.pwm_sample(df, 30, seed = 60427), gseq.pwm_sample(p, 30, seed = 60427))
    expect_identical(gseq.pwm_sample(p, 0), character(0))
    expect_length(gseq.pwm_sample(p[1, , drop = FALSE], 4), 4)
    expect_identical(gseq.pwm_sample(p, seed = 60427), gseq.pwm_sample(p, 1, seed = 60427))

    expect_error(gseq.pwm_sample(unname(p), 2), "columns named A, C, G, T")
    expect_error(gseq.pwm_sample(rbind(p, c(A = -1, C = 1, G = 1, T = 1)), 2), "negative")
    expect_error(gseq.pwm_sample(rbind(p, c(A = 0, C = 0, G = 0, T = 0)), 2), "sums to 0")
    expect_error(gseq.pwm_sample(rbind(p, c(A = NA, C = 0, G = 0, T = 1)), 2), "NA")
    for (bad in list(-1, 1.5, NA, c(1, 2), "a")) {
        expect_error(gseq.pwm_sample(p, bad), "n must be")
    }
    expect_error(gseq.pwm_sample(p, 2, seed = 1.5), "seed must be")
})

test_that("gseq.pwm_sample refuses a seed outside the R integer range and leaves the generator alone", {
    p <- pwm_sample_pssm()
    msg <- "seed must be NULL or a whole number from -2147483647 to 2147483647"
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had) {
        saved <- get(".Random.seed", envir = globalenv())
        withr::defer(assign(".Random.seed", saved, envir = globalenv()))
    }
    # with no generator state
    if (had) rm(".Random.seed", envir = globalenv())
    for (seed in list(2^31, -2^31, 1.5, "1", c(1, 2))) {
        expect_no_warning(expect_error(gseq.pwm_sample(p, 2, seed = seed), msg))
    }
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    # with a generator state
    set.seed(60427)
    state <- .Random.seed
    expect_no_warning(expect_error(gseq.pwm_sample(p, 2, seed = 2^31), msg))
    expect_identical(.Random.seed, state)
    expect_length(gseq.pwm_sample(p, 2, seed = 2^31 - 1), 2)
    expect_length(gseq.pwm_sample(p, 2, seed = -(2^31 - 1)), 2)
    expect_identical(.Random.seed, state)
})
