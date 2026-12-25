create_isolated_test_db()

test_that("gextract with fixedbin track works", {
    intervs <- gscreen("test.fixedbin > 0.2", gintervals(c(1, 2)))
    expect_regression(gextract("test.fixedbin", intervs), "gextract.fixedbin")
})

test_that("gextract with sparse works", {
    intervs <- gscreen("test.fixedbin > 0.2", gintervals(c(1, 2)))
    expect_regression(gextract("test.sparse", intervs), "gextract.sparse")
})

test_that("gextract with array works", {
    intervs <- gscreen("test.fixedbin > 0.2", gintervals(c(1, 2)))
    expect_regression(gextract("test.array", intervs), "gextract.array")
})

test_that("gextract with computed2d works", {
    intervs <- gscreen("test.rects > 9")
    expect_regression(gextract("test.computed2d", intervs), "gextract.computed2d.1")
    intervs <- gscreen("test.computed2d > 9000000")
    expect_regression(gextract("test.computed2d", intervs), "gextract.computed2d.2")
})

test_that("gextract with .misha$ALLGENOME works", {
    withr::local_options(gmax.data.size = 1e9)
    expect_regression(gextract("test.fixedbin", .misha$ALLGENOME), "gextract.allgenome.fixedbin")
    expect_regression(gextract("test.sparse", .misha$ALLGENOME), "gextract.allgenome.sparse")
    expect_regression(gextract("test.array", .misha$ALLGENOME), "gextract.allgenome.array")
    expect_regression(gextract("test.rects", .misha$ALLGENOME), "gextract.allgenome.rects")
    expect_regression(gextract("test.computed2d", .misha$ALLGENOME), "gextract.allgenome.computed2d")
})

test_that("gextract with sparse track can save to a file", {
    tmp <- tempfile()
    gextract("test.sparse", gintervals(c(1, 2)), file = tmp)
    r <- readr::read_tsv(tmp, col_types = readr::cols(
        chrom = readr::col_character(),
        start = readr::col_double(),
        end = readr::col_double(),
        test.sparse = readr::col_double()
    ))
    r1 <- gextract("test.sparse", gintervals(c(1, 2))) %>%
        mutate(chrom = as.character(chrom)) %>%
        select(-intervalID)
    expect_equal(r, r1, ignore_attr = TRUE)
})

test_that("gextract writes the values of a file as \"%.15g\" prints them", {
    exprs <- c(
        "test.fixedbin", "test.fixedbin * 1e-7", "test.fixedbin * 1e20 / 3", "1 / (test.fixedbin - 0.1)",
        "floor(test.fixedbin * 1e6)", "-test.fixedbin * 0", "test.fixedbin * 1e300 * 1e10", "-test.fixedbin * 1e300 * 1e10",
        "log(test.fixedbin - 0.2)", "test.fixedbin * 1e15", "floor(test.fixedbin * 1e16)", "test.fixedbin * 1e-310"
    )
    cols <- paste0("v", seq_along(exprs))
    intervs <- gintervals(c(1, 2), 0, 300000)
    fmt <- function(x) {
        s <- sprintf("%.15g", x)
        s[is.nan(x)] <- "nan"
        s[is.infinite(x)] <- ifelse(x[is.infinite(x)] > 0, "inf", "-inf")
        s
    }
    for (multitasking in c(FALSE, TRUE)) {
        withr::local_options(gmultitasking = multitasking)
        tmp <- withr::local_tempfile()
        gextract(exprs, intervs, colnames = cols, file = tmp)
        r <- gextract(exprs, intervs, colnames = cols)
        expect_gt(nrow(r), 1000)
        expected <- c(
            paste(c("chrom", "start", "end", cols), collapse = "\t"),
            do.call(paste, c(
                list(as.character(r$chrom), sprintf("%.0f", r$start), sprintf("%.0f", r$end)),
                lapply(r[cols], fmt),
                sep = "\t"
            ))
        )
        # the sign of a NaN is not a value
        expect_identical(gsub("-nan", "nan", readLines(tmp), fixed = TRUE), expected)
    }

    # 2D intervals: both chromosomes and four coordinates
    tmp <- withr::local_tempfile()
    intervs2d <- gscreen("test.rects > 9")
    gextract("test.rects", intervs2d, file = tmp)
    r <- gextract("test.rects", intervs2d)
    expect_gt(nrow(r), 0)
    expected <- c(
        "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\ttest.rects",
        paste(r$chrom1, sprintf("%.0f", r$start1), sprintf("%.0f", r$end1), r$chrom2, sprintf("%.0f", r$start2), sprintf("%.0f", r$end2),
            fmt(r$test.rects),
            sep = "\t"
        )
    )
    expect_identical(readLines(tmp), expected)
})


test_that("gextract with specific intervals works", {
    withr::local_options(gmax.data.size = 1e9)
    expect_regression(gextract("test.fixedbin", .misha$ALLGENOME), "gextract.allgenome.fixedbin")
    expect_regression(gextract("test.sparse", .misha$ALLGENOME), "gextract.allgenome.sparse")
    expect_regression(gextract("test.array", .misha$ALLGENOME), "gextract.allgenome.array")
    expect_regression(gextract("test.rects", .misha$ALLGENOME), "gextract.allgenome.rects")
    expect_regression(gextract("test.computed2d", .misha$ALLGENOME), "gextract.allgenome.computed2d")
})
