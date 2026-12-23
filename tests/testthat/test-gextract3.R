create_isolated_test_db()
test_that("gextract iterators", {
    expect_regression(gextract("test.fixedbin", gintervals(c(1, 2), 0, 1000000)), "gextract.65")
    expect_regression(gextract("test.sparse", gintervals(c(1, 2), 0, 1000000)), "gextract.64")
    expect_regression(gextract("test.array", gintervals(c(1, 2), 0, 1000000)), "gextract.63")
    expect_regression(gextract("test.rects", gintervals.2d(c(2, 3), 10000000, 50000000, c(2, 4), 30000000, 80000000)), "gextract.62")
    expect_error(gextract("test.rects", intervals = gintervals.2d(c(1), c(0, 50), c(100, 200), c(3), c(0, 50), c(400, 600))))
    expect_error(gextract("test.rects", .misha$ALLGENOME, iterator = gintervals.2d(c(1), c(0, 50), c(100, 200), c(3), c(0, 50), c(400, 600))))
    band <- c(-1874356, 234560)
    expect_equal(gextract("test.rects_big_rects", gintervals.2d(c(1:20)), band = band), cut_band_edge(load_regression_file("gextract.59"), band), tolerance = 1e-10)
    expect_regression(gextract("test.computed2d", gintervals.2d(c(6, 8), 10000000, 50000000, c(1, 3), 30000000, 80000000)), "gextract.58")
    expect_error(gextract("test.computed2d", intervals = gintervals.2d(c(1), c(0, 50), c(100, 200), c(3), c(0, 50), c(400, 600))))
    expect_error(gextract("test.computed2d", .misha$ALLGENOME, iterator = gintervals.2d(c(1), c(0, 50), c(100, 200), c(3), c(0, 50), c(400, 600))))
    # the value of this computed track is the sum of the coordinates of the cut rectangle, and of the band's if
    # the band crosses the rectangle, modulo 1e7
    old <- load_regression_file("gextract.55")
    expected <- cut_band_edge(old, band)
    crossed <- expected$start1 - expected$end2 + 1 < band[1] | expected$end1 - expected$start2 > band[2]
    total <- expected$start1 + expected$end1 + expected$start2 + expected$end2 + ifelse(crossed, sum(band), 0)
    expected$test.computed2d <- total - trunc(total / 1e7) * 1e7
    expect_gt(sum(expected$start2 != old$start2), 0)
    expect_equal(gextract("test.computed2d", gintervals.2d(c(1:20)), band = band), expected, tolerance = 1e-10)
    expect_regression(gextract("2 * test.fixedbin + 17", gintervals(c(1, 2), 0, 1000000)), "gextract.54")
    expect_regression(gextract("2 * test.sparse + 17", gintervals(c(1, 2), 0, 1000000)), "gextract.53")
    expect_regression(gextract("2 * test.array + 17", gintervals(c(1, 2), 0, 1000000)), "gextract.52")
    expect_regression(gextract("2 * test.rects + 17", gintervals.2d(c(2, 3), 10000000, 50000000, c(2, 4), 30000000, 80000000)), "gextract.51")
    expect_regression(gextract("2 * test.computed2d + 17", gintervals.2d(c(6, 8), 10000000, 50000000, c(1, 3), 30000000, 80000000)), "gextract.50")
    expect_error(gextract("2 * test.fixedbin + 17 > 10", gintervals(c(1, 2), 0, 1000000)))
    expect_error(gextract("test.fixedbin", "test.sparse", gintervals(c(1, 2), 0, 1000000)))
    expect_regression(gextract("test.fixedbin", "test.sparse", gintervals(c(1, 2), 0, 1000000), iterator = "test.fixedbin"), "gextract.47")
    expect_error(gextract("test.fixedbin", "test.array", gintervals(c(1, 2), 0, 1000000)))
    expect_regression(gextract("test.fixedbin", "test.array", gintervals(c(1, 2), 0, 1000000), iterator = "test.fixedbin"), "gextract.45")
    expect_regression(gextract("test.rects", "test.rects * 3", gintervals.2d(c(2, 3), 10000000, 50000000, c(2, 4), 30000000, 80000000), iterator = "test.rects"), "gextract.44")
    expect_regression(gextract("test.computed2d", "test.computed2d * 3", gintervals.2d(c(6, 5), 10000000, 50000000, c(8, 9), 30000000, 80000000), iterator = "test.computed2d"), "gextract.43")
    expect_regression(gextract("test.rects", "test.rects * 3", gintervals.2d(c(6, 5), 10000000, 50000000, c(8, 9), 30000000, 80000000), iterator = "test.computed2d"), "gextract.42")
    expect_regression(gextract("test.computed2d", "test.computed2d * 3", gintervals.2d(c(6, 5), 10000000, 50000000, c(8, 9), 30000000, 80000000), iterator = "test.rects"), "gextract.41")
    expect_regression(gextract("test.fixedbin", gintervals(c(2, 3))), "gextract.40")
    expect_regression(gextract("test.sparse", gintervals(c(2, 3))), "gextract.39")
    expect_regression(gextract("test.array", gintervals(c(2, 3))), "gextract.38")
    expect_regression(gextract("test.rects", gintervals.2d(chroms1 = c(2, 3), chroms2 = c(2, 4))), "gextract.37")
    expect_regression(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9))), "gextract.36")
    expect_regression(gextract("test.fixedbin", gintervals(c(2, 3)), iterator = 120), "gextract.35")
    expect_regression(gextract("test.sparse", gintervals(c(2, 3)), iterator = 120), "gextract.34")
    expect_regression(gextract("test.array", gintervals(c(2, 3)), iterator = 120), "gextract.33")
    expect_error(gextract("test.rects", gintervals.2d(chroms1 = c(2, 3), chroms2 = c(2, 4)), iterator = 120))
    expect_error(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = 120))
    expect_error(gextract("test.fixedbin", gintervals(c(2, 3)), iterator = c(100000, 100000)))
    expect_error(gextract("test.sparse", gintervals(c(2, 3)), iterator = c(100000, 100000)))
    expect_error(gextract("test.array", gintervals(c(2, 3)), iterator = c(100000, 100000)))
    expect_regression(gextract("test.rects", gintervals.2d(chroms1 = c(2, 3), chroms2 = c(2, 4)), iterator = c(100000, 100000)), "gextract.27")
    expect_regression(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = c(100000, 100000)), "gextract.26")
    expect_regression(gextract("test.fixedbin", gintervals(c(2, 3)), iterator = "test.fixedbin"), "gextract.25")
    expect_regression(gextract("test.sparse", gintervals(c(2, 3)), iterator = "test.fixedbin"), "gextract.24")
    expect_regression(gextract("test.array", gintervals(c(2, 3)), iterator = "test.fixedbin"), "gextract.23")
    expect_error(gextract("test.rects", gintervals.2d(chroms1 = c(2, 3), chroms2 = c(2, 4)), iterator = "test.fixedbin"))
    expect_error(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = "test.fixedbin"))
    expect_regression(gextract("test.fixedbin", gintervals(c(2, 3)), iterator = "test.sparse"), "gextract.20")
    expect_regression(gextract("test.sparse", gintervals(c(2, 3)), iterator = "test.sparse"), "gextract.19")
    expect_regression(gextract("test.array", gintervals(c(2, 3)), iterator = "test.sparse"), "gextract.18")
    expect_error(gextract("test.rects", gintervals.2d(chroms1 = c(2, 3), chroms2 = c(2, 4)), iterator = "test.sparse"))
    expect_error(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = "test.sparse"))
    expect_regression(gextract("test.fixedbin", gintervals(c(2, 3)), iterator = "test.array"), "gextract.15")
    expect_regression(gextract("test.sparse", gintervals(c(2, 3)), iterator = "test.array"), "gextract.14")
    expect_regression(gextract("test.array", gintervals(c(2, 3)), iterator = "test.array"), "gextract.13")
    expect_error(gextract("test.rects", gintervals.2d(chroms1 = c(2, 3), chroms2 = c(2, 4)), iterator = "test.array"))
    expect_error(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = "test.array"))
    expect_error(gextract("test.fixedbin", gintervals(c(2, 3)), iterator = "test.rects"))
    expect_error(gextract("test.sparse", gintervals(c(2, 3)), iterator = "test.rects"))
    expect_error(gextract("test.array", gintervals(c(2, 3)), iterator = "test.rects"))
    expect_regression(gextract("test.rects", gintervals.2d(chroms1 = c(2, 3), chroms2 = c(2, 4)), iterator = "test.rects"), "gextract.7")
    expect_regression(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = "test.rects"), "gextract.6")
    expect_error(gextract("test.fixedbin", gintervals(c(2, 3)), iterator = "test.computed2d"))
    expect_error(gextract("test.sparse", gintervals(c(2, 3)), iterator = "test.computed2d"))
    expect_error(gextract("test.array", gintervals(c(2, 3)), iterator = "test.computed2d"))
    expect_regression(gextract("test.rects", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = "test.computed2d"), "gextract.2")
    expect_regression(gextract("test.computed2d", gintervals.2d(chroms1 = c(6, 5), chroms2 = c(8, 9)), iterator = "test.computed2d"), "gextract.1")
})

test_that("an expression uses the tracks it names as whole identifiers, wherever they stand", {
    iv <- gintervals(1, 0, 200)
    # test.fixedbin is a prefix of test.fixedbin_1bp: only the named track sets the iterator
    expect_equal(nrow(gextract("test.fixedbin_1bp", iv)), 200L)
    expect_equal(nrow(gextract("test.fixedbin", iv)), 4L)
    expect_equal(nrow(gextract("test.fixedbin_1bp*2", iv)), 200L)
    base <- gextract("test.fixedbin", iv, colnames = "v")$v
    # in backticks, in a string, after $, as an argument name: still the track
    expect_equal(gextract("`test.fixedbin` + 1", iv, colnames = "v")$v, base + 1)
    expect_equal(gextract("test.fixedbin + nchar('test.fixedbin')", iv, colnames = "v")$v, base + 13)
    expect_equal(gextract("ifelse(is.na(test.fixedbin), -1, test.fixedbin)", iv, colnames = "v")$v, ifelse(is.na(base), -1, base))
    # a name that runs on into more identifier characters is another name
    expect_error(gextract("test.fixedbinx", iv))
    expect_error(gextract("xtest.fixedbin", iv))

    withr::defer({
        for (vt in gvtrack.ls()) {
            gvtrack.rm(vt)
        }
    })
    gvtrack.create("vt_avg", "test.fixedbin", "avg")
    gvtrack.create("vt_avg2", "test.fixedbin", "avg")
    gvtrack.iterator("vt_avg2", sshift = -100, eshift = 100)
    v1 <- gextract("vt_avg", iv, iterator = 50, colnames = "v")$v
    expect_equal(v1, base)
    both <- gextract(c("vt_avg2 - vt_avg", "vt_avg"), iv, iterator = 50, colnames = c("d", "a"))
    expect_equal(both$a, base)
    expect_equal(both$d, gextract("vt_avg2", iv, iterator = 50, colnames = "v")$v - base)
    # a virtual track whose source names no track
    expect_error({
        gvtrack.create("vt_bad", "no.such.track", "avg")
        gextract("vt_bad", iv, iterator = 50)
    })
    # an iterator naming no track or interval set
    expect_error(gextract("test.fixedbin", iv, iterator = "no.such.track"), "neither a name of a track")
})

test_that("gextract rejects colnames that repeat a column it adds or each other", {
    iv <- gintervals(1, 0, 200)
    for (multitask in c(FALSE, TRUE)) {
        withr::local_options(list(gmultitasking = multitask))
        for (join in c("id", "none", "intervals")) {
            expect_error(
                gextract("test.fixedbin", iv, colnames = "intervalID", intervals_join = join),
                "value column named \"intervalID\""
            )
        }
        for (name in c("chrom", "start", "end", "chrom1", "end2")) {
            expect_error(gextract("test.fixedbin", iv, colnames = name), sprintf("value column named \"%s\"", name))
        }
        expect_error(gextract("test.fixedbin", "test.fixedbin * 2", iv, colnames = c("v", "v")), "two columns named \"v\"")
        # names that are not strings get the type error, before the check of repeated names
        for (bad in list(c(NA, NA), NA, c(1, 1), factor(c("v", "v")))) {
            expect_error(
                gextract("test.fixedbin", "test.fixedbin * 2", iv, colnames = bad),
                "^Column names argument must be a vector of strings$"
            )
        }
        res <- gextract("test.fixedbin", iv, colnames = "value")
        expect_identical(names(res), c("chrom", "start", "end", "value", "intervalID"))
    }
    f <- tempfile()
    withr::defer(unlink(f))
    expect_error(gextract("test.fixedbin", iv, colnames = "intervalID", file = f), "value column named \"intervalID\"")
    expect_false(file.exists(f))
})
