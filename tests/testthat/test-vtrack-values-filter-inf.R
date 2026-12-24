# Virtual tracks of an intervals data frame whose values include Inf and -Inf. The expected values are computed here
# from the values that lie on unmasked bases.

inf_functions <- c(
    "avg", "nearest", "sum", "weighted.sum", "min", "max", "stddev", "lse", "exists", "size", "first", "last",
    "first.pos.abs", "last.pos.abs", "min.pos.abs", "max.pos.abs", "min.pos.relative", "max.pos.relative"
)

# items: start, end, value of the items without NaN; free: is a base (0-based position + 1) unmasked
expected_value <- function(func, items, free, start, end) {
    bases <- lapply(seq_len(nrow(items)), function(i) {
        at <- seq(max(items$start[i], start), length.out = max(0, min(items$end[i], end) - max(items$start[i], start)))
        at[free[at + 1]]
    })
    kept <- lengths(bases) > 0
    v <- items$value[kept]
    pos <- vapply(bases[kept], min, numeric(1))
    # last.pos is the start of the last unmasked stretch of its item
    stretch <- vapply(bases[kept], function(at) max(at[!((at - 1) %in% at)]), numeric(1))
    bp <- lengths(bases)[kept]
    if (!length(v)) {
        return(if (func %in% c("exists", "size")) 0 else NaN)
    }
    switch(func,
        avg = mean(v),
        nearest = mean(v),
        sum = sum(v),
        weighted.sum = sum(v * bp),
        min = min(v),
        max = max(v),
        stddev = if (length(v) > 1) sd(v) else NaN,
        lse = log(sum(exp(v))),
        exists = 1,
        size = length(v),
        first = v[1],
        last = v[length(v)],
        first.pos.abs = pos[1],
        last.pos.abs = stretch[length(stretch)],
        min.pos.abs = pos[which.min(v)],
        max.pos.abs = pos[which.max(v)],
        min.pos.relative = pos[which.min(v)] - start,
        max.pos.relative = pos[which.max(v)] - start
    )
}

test_that("a filtered virtual track counts Inf and -Inf values in one unmasked part", {
    local_db_state()
    gdb.init_examples()
    src <- gintervals("chr1", c(10, 30, 50), c(20, 40, 60))
    src$value <- c(Inf, -Inf, 2)
    iv <- gintervals("chr1", 0, 200)
    get <- function(func, params = NULL) {
        gvtrack.create("v", src, func, params)
        gvtrack.filter("v", gintervals("chr1", 100, 110))
        gextract("v", iv, iterator = iv)$v
    }
    expect_equal(get("size"), 3)
    expect_equal(get("exists"), 1)
    expect_equal(get("min"), -Inf)
    expect_equal(get("max"), Inf)
    expect_equal(get("first"), Inf)
    expect_equal(get("last"), 2)
    expect_equal(get("min.pos.abs"), 30)
    expect_equal(get("lse"), Inf)
    expect_equal(get("quantile", 0.5), 2)
    expect_true(is.nan(get("sum")))
    expect_true(is.nan(get("avg")))
    expect_true(get("sample") %in% src$value)
    expect_true(get("sample.pos.abs") %in% src$start)
})

test_that("filtered and unfiltered virtual tracks of infinite values agree with the values on unmasked bases", {
    local_db_state()
    gdb.init_examples()
    withr::local_seed(60427)
    n <- 400
    for (values in list(c(Inf, -Inf, NaN, 1:5), c(Inf, 1:3), c(-Inf, 1:3), c(Inf, -Inf))) {
        start <- cumsum(sample(2:9, 60, replace = TRUE))
        src <- data.frame(chrom = "chr1", start = start, end = start + sample(1:5, 60, replace = TRUE))
        src$end <- pmin(src$end, c(src$start[-1], n))
        src$value <- as.numeric(sample(values, 60, replace = TRUE))
        items <- src[!is.nan(src$value), ]
        mask_start <- sort(sample(0:(n - 10), 25))
        mask <- gintervals.canonic(gintervals("chr1", mask_start, mask_start + sample(1:10, 25, replace = TRUE)))
        masked <- unlist(Map(seq, mask$start, mask$end - 1))
        iv_start <- sort(sample(0:(n - 40), 60))
        iv <- gintervals("chr1", iv_start, iv_start + sample(1:40, 60, replace = TRUE))

        for (filtered in c(TRUE, FALSE)) {
            free <- rep(TRUE, n + 100)
            if (filtered) free[masked + 1] <- FALSE
            for (func in inf_functions) {
                gvtrack.create("v", src, func)
                if (filtered) gvtrack.filter("v", mask)
                got <- gextract("v", iv, iterator = iv)
                got <- got$v[order(got$intervalID)]
                expected <- mapply(function(s, e) expected_value(func, items, free, s, e), iv$start, iv$end)
                if (func == "nearest" || (filtered && func %in% c("size", "exists"))) {
                    # not compared: "nearest" of an interval without values takes one outside it, and size and
                    # exists are NaN on an interval that is masked whole
                    compared <- mapply(function(s, e) {
                        expected_value("size", items, free, s, e) > 0
                    }, iv$start, iv$end)
                } else {
                    compared <- rep(TRUE, nrow(iv))
                }
                got[is.na(got)] <- NaN
                expected[is.na(expected)] <- NaN
                expect_equal(got[compared], expected[compared],
                    tolerance = 1e-5,
                    info = paste(func, if (filtered) "filtered", paste(values, collapse = " "))
                )
            }
        }
    }
})
