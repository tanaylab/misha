create_isolated_test_db()

test_that("gintervals.mapply works", {
    expect_equal(
        gintervals.mapply(function(x) {
            max(x + 2, na.rm = TRUE)
        }, "test.fixedbin", gintervals(c(1, 2), 0, 100000)) %>% mutate(chrom = as.character(chrom)),
        data.frame(
            chrom = c("chr1", "chr2"),
            start = c(0, 0),
            end = c(100000, 100000),
            value = c(2.54000002145767, 2.46000000834465)
        ),
        ignore_attr = TRUE
    )

    expect_regression(gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.fixedbin", .misha$ALLGENOME), "gintervals.mapply.fixedbin.ALLGENOME")

    expect_regression(gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.generated_1d_1", "test.bigintervs_1d_1"), "gintervals.mapply.test.generated_1d_1.test.bigintervs_1d_1")
})

test_that("gintervals.mapply fails with 1d function for 2d intervals", {
    expect_error(gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.rects", .misha$ALLGENOME, iterator = "test.rects"))
    expect_error(gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.generated_2d_5", "test.bigintervs_2d_5"))
})

test_that("gintervals.mapply works with INTERVID", {
    expect_regression(gintervals.mapply(function(x) {
        as.numeric(.misha$GAPPLY.INTERVID)
    }, "test.fixedbin", .misha$ALLGENOME), "gintervals.mapply.fixedbin.ALLGENOME.INTERVID")
})

test_that("gintervals.mapply works with intervals.set.out", {
    temp_track_name <- paste0("test.tmptrack_", sample(1:1e9, 1))
    gintervals.rm(temp_track_name, force = TRUE)
    withr::defer(gintervals.rm(temp_track_name, force = TRUE))
    intervs <- gscreen("test.fixedbin > 0.2", gintervals(c(1, 2), 0, -1))
    set.seed(60427)
    intervs <- intervs[sample(nrow(intervs)), ]
    gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.fixedbin", intervs, intervals.set.out = temp_track_name)
    expect_equal(gintervals.load(temp_track_name) %>% arrange(chrom, start, end), gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.fixedbin", intervs) %>% arrange(chrom, start, end))
})

test_that("gintervals.mapply works with custom colnames", {
    # Test default column name
    result_default <- gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.fixedbin", gintervals(c(1, 2), 0, 100000))
    expect_true("value" %in% colnames(result_default))

    # Test custom column name
    result_custom <- gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.fixedbin", gintervals(c(1, 2), 0, 100000), colnames = "max_value")
    expect_true("max_value" %in% colnames(result_custom))
    expect_false("value" %in% colnames(result_custom))

    # Test that the values are the same regardless of column name
    expect_equal(result_default$value, result_custom$max_value)
})

test_that("gintervals.mapply works with intervals.set.out 2d", {
    temp_track_name <- paste0("test.tmptrack_", sample(1:1e9, 1))
    gintervals.rm(temp_track_name, force = TRUE)
    withr::defer(gintervals.rm(temp_track_name, force = TRUE))
    intervs <- gscreen("test.rects > 80", gintervals.2d(1:4))
    set.seed(60427)
    intervs <- intervs[sample(nrow(intervs)), ]
    gintervals.mapply(function(x) {
        max(x + 2, na.rm = TRUE)
    }, "test.rects", intervs, iterator = c(10000, 10000), intervals.set.out = temp_track_name)
    expect_equal(
        gintervals.load(temp_track_name) %>%
            arrange(chrom1, start1, end1, chrom2, start1, end2), gintervals.mapply(function(x) {
            max(x + 2, na.rm = TRUE)
        }, "test.rects", intervs, iterator = c(10000, 10000)) %>% arrange(chrom1, start1, end1, chrom2, start1, end2)
    )
})

test_that("multitasked gintervals.mapply orders each interval's values by its own strand", {
    # Strands alternate, so taking the order of a neighboring interval gives
    # the wrong order; the function weighs each value by its position.
    starts <- seq(0, 9e6, by = 1e6)
    iv <- gintervals(rep(c(1, 2), each = length(starts)), rep(starts, 2), rep(starts, 2) + 5e5,
        strands = rep(c(1, -1), length(starts))
    )
    by_position <- function(x) sum(x * seq_along(x), na.rm = TRUE)
    withr::local_options(gmultitasking = FALSE)
    expected <- gintervals.mapply(by_position, "test.fixedbin", iv)
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4)
    t0 <- proc.time()[["user.child"]] + proc.time()[["sys.child"]]
    expect_equal(gintervals.mapply(by_position, "test.fixedbin", iv), expected)
    # the kids ran: their CPU time is the parent's child time
    expect_gt(proc.time()[["user.child"]] + proc.time()[["sys.child"]], t0)
})
