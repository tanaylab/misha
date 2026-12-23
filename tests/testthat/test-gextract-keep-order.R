# gextract(keep_order = TRUE): the rows in the order of the input intervals

local_keep_order_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    suppressMessages(gdb.init_examples(withr::local_tempdir(.local_envir = env)))
    withr::defer(gvtrack.clear(), envir = env)
    gvtrack.create("v_sum", "dense_track", "sum")
    gvtrack.iterator("v_sum", sshift = -130, eshift = 270)
    gvtrack.create("v_max", "sparse_track", "max")
}

# Unsorted intervals on all chromosomes, with overlapping and duplicated rows and an alias of a chromosome
messy_intervals <- function() {
    withr::local_seed(60427)
    chrom <- rep(c("chr1", "chr2", "chrX"), each = 8)
    start <- floor(runif(24) * 150000)
    iv <- data.frame(chrom = chrom, start = start, end = start + sample(50:5000, 24, replace = TRUE))
    ovl <- iv[c(2, 10), ]
    ovl$start <- ovl$start + 17
    ovl$end <- ovl$end + 400
    iv <- rbind(iv, iv[c(4, 4), ], ovl)
    iv <- iv[sample(nrow(iv)), ]
    iv$chrom[iv$chrom == "chr2"] <- "2"
    rownames(iv) <- NULL
    iv
}

by_input <- function(df) {
    df <- df[order(df$intervalID), ]
    rownames(df) <- NULL
    df
}

test_that("keep_order gives the rows in input order, for every iterator", {
    local_keep_order_db()
    iv <- messy_intervals()
    touching <- data.frame(chrom = "chr2", start = 0:400 * 700, end = 1:401 * 700)
    cases <- list(
        list("dense_track", "v_sum", iterator = NULL), list("dense_track", "v_max", "dense_track * 2", iterator = 50),
        list("v_sum", iterator = 333), list("sparse_track", "v_max", iterator = "sparse_track"),
        list("array_track", iterator = "array_track"), list("v_sum", iterator = iv), list("v_sum", iterator = touching)
    )
    for (multitasking in c(TRUE, FALSE)) {
        withr::local_options(gmultitasking = multitasking, gmin.scope4process = 0)
        for (args in cases) {
            args$intervals <- iv
            default <- do.call(gextract, args)
            kept <- do.call(gextract, c(args, keep_order = TRUE))
            expect_true(is.unsorted(default$intervalID))
            expect_false(is.unsorted(kept$intervalID))
            expect_identical(kept, by_input(default))
        }
    }
})

test_that("keep_order with intervals_join", {
    local_keep_order_db()
    iv <- messy_intervals()
    iv$name <- paste0("r", seq_len(nrow(iv)))
    for (multitasking in c(TRUE, FALSE)) {
        withr::local_options(gmultitasking = multitasking)
        kept <- gextract("dense_track", iv, iterator = 50, keep_order = TRUE)
        joined <- gextract("dense_track", iv, iterator = 50, intervals_join = "intervals", keep_order = TRUE)
        expect_identical(as.character(joined$name), iv$name[kept$intervalID])
        expect_identical(joined$dense_track, kept$dense_track)
        expect_identical(colnames(joined), colnames(gextract("dense_track", iv, iterator = 50, intervals_join = "intervals")))
        none <- gextract("dense_track", iv, iterator = 50, intervals_join = "none", keep_order = TRUE)
        expect_identical(none, kept[, setdiff(colnames(kept), "intervalID")])
    }
})

test_that("intervals_join = \"intervals\" refuses an intervals set name, with keep_order and without", {
    local_keep_order_db()
    gintervals.save("keep_order_set", messy_intervals()[, c("chrom", "start", "end")])
    for (multitasking in c(TRUE, FALSE)) {
        withr::local_options(gmultitasking = multitasking)
        for (keep_order in c(TRUE, FALSE)) {
            expect_error(
                gextract("dense_track", "keep_order_set", iterator = 50, intervals_join = "intervals", keep_order = keep_order),
                "requires intervals to be a data frame"
            )
        }
        # the other joins take the name
        default <- gextract("dense_track", "keep_order_set", iterator = 50)
        kept <- gextract("dense_track", "keep_order_set", iterator = 50, keep_order = TRUE)
        expect_identical(kept, by_input(default))
        none <- gextract("dense_track", "keep_order_set", iterator = 50, intervals_join = "none", keep_order = TRUE)
        expect_identical(none, kept[, setdiff(colnames(kept), "intervalID")])
    }
    expect_null(gextract("dense_track", NULL, iterator = 50, intervals_join = "intervals", keep_order = TRUE))
})

test_that("keep_order with 2D intervals, and with a sorted input", {
    local_keep_order_db()
    iv <- rbind(
        gintervals.2d(1, 100000, 500000, 1, 100000, 500000), gintervals.2d(2, 0, 300000, 2, 0, 300000),
        gintervals.2d(1, 0, 100000, 1, 0, 100000), gintervals.2d(1, 0, 100000, 1, 100000, 500000)
    )[c(2, 1, 4, 3), ]
    for (iterator in list(NULL, c(50000, 50000))) {
        default <- gextract("rects_track", iv, iterator = iterator)
        expect_true(is.unsorted(default$intervalID))
        expect_identical(gextract("rects_track", iv, iterator = iterator, keep_order = TRUE), by_input(default))
    }
    iv <- gintervals(c(1, 1, 2), c(100, 5000, 100), c(3000, 9000, 4000))
    expect_identical(gextract("dense_track", iv, iterator = 100, keep_order = TRUE), gextract("dense_track", iv, iterator = 100))
    expect_null(gextract("dense_track", NULL, iterator = 100, keep_order = TRUE))
})

test_that("keep_order is checked", {
    local_keep_order_db()
    iv <- gintervals(1, 0, 100)
    for (bad in list(1, "yes", NA, NULL, c(TRUE, TRUE))) {
        expect_error(gextract("dense_track", iv, keep_order = bad), "keep_order must be TRUE or FALSE")
    }
    expect_error(gextract("dense_track", iv, keep_order = TRUE, file = tempfile()), "not supported with file or intervals.set.out")
    expect_error(gextract("dense_track", iv, keep_order = TRUE, intervals.set.out = "never"), "not supported with file or intervals.set.out")
    expect_false(gintervals.exists("never"))
})
