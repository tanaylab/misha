# gextract.matrix() over 2D intervals: each matrix against gextract with the same 2D iterator

coords_2d <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2")

# The example database with a rectangles track (rects_track) and a contacts track (points), and virtual tracks
# of both
local_matrix_2d_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    db <- withr::local_tempdir(.local_envir = env)
    suppressMessages(gdb.init_examples(db))
    withr::defer(gvtrack.clear(), envir = env)
    withr::local_seed(60427)
    contacts <- do.call(rbind, lapply(list(c("chr1", "chr1", 6000), c("chr2", "chr2", 3000), c("chr1", "chr2", 1500)), function(p) {
        n <- as.integer(p[3])
        x <- sample(0:289999, n, replace = TRUE)
        y <- if (p[1] == p[2]) pmin(pmax(x + sample(-60000:60000, n, replace = TRUE), 0), 289999) else sample(0:289999, n, replace = TRUE)
        data.frame(chrom1 = p[1], start1 = x, end1 = x + 1, chrom2 = p[2], start2 = y, end2 = y + 1, count = sample(1:4, n, replace = TRUE))
    }))
    contacts_file <- withr::local_tempfile(fileext = ".tsv")
    write.table(contacts, contacts_file, sep = "\t", quote = FALSE, row.names = FALSE)
    gtrack.2d.import_contacts("points", "", contacts_file)

    for (func in c("area", "weighted.sum", "max", "min")) {
        gvtrack.create(paste0("m_", func), "rects_track", func)
    }
    gvtrack.create("m_shift", "rects_track", "area")
    gvtrack.iterator.2d("m_shift", sshift1 = -5000, eshift1 = 5000, sshift2 = -3000, eshift2 = 3000)
    for (func in c("area", "weighted.sum", "avg")) gvtrack.create(paste0("p_", func), "points", func)
    gvtrack.create("m_dense1", "dense_track", "avg")
    gvtrack.iterator("m_dense1", dim = 1)
}

# intervals x n1 x n2 x expressions from one gextract call per interval, with the iterator c(w, h) or with the
# cells of the interval as the iterator
matrix_2d_reference <- function(exprs, intervals, w, h, band = NULL, cells = FALSE) {
    n1 <- (intervals$end1[1] - intervals$start1[1]) / w
    n2 <- (intervals$end2[1] - intervals$start2[1]) / h
    res <- array(NaN, dim = c(nrow(intervals), n1, n2, length(exprs)))
    for (k in seq_len(nrow(intervals))) {
        interval <- intervals[k, coords_2d]
        iterator <- c(w, h)
        if (cells) {
            grid <- expand.grid(x = interval$start1 + (seq_len(n1) - 1) * w, y = interval$start2 + (seq_len(n2) - 1) * h)
            iterator <- data.frame(
                chrom1 = interval$chrom1, start1 = grid$x, end1 = grid$x + w,
                chrom2 = interval$chrom2, start2 = grid$y, end2 = grid$y + h
            )
        }
        r <- gextract(exprs, interval, iterator = iterator, band = band, colnames = paste0("v", seq_along(exprs)))
        if (is.null(r)) next
        i <- (r$start1 - interval$start1) %/% w + 1
        j <- (r$start2 - interval$start2) %/% h + 1
        stopifnot(!anyDuplicated(cbind(i, j)))
        for (e in seq_along(exprs)) res[cbind(k, i, j, e)] <- r[[paste0("v", e)]]
    }
    res
}

# Unsorted w1 x w2 windows, cis and trans, some that meet, with duplicated and overlapping rows and a chromosome
# named by its alias
matrix_2d_windows <- function(w1, w2, num = 30, align = c(1, 1)) {
    withr::local_seed(60427)
    pairs <- list(c("chr1", "chr1"), c("chr2", "chr2"), c("chr1", "chr2"))[sample(3, num, replace = TRUE)]
    chrom1 <- vapply(pairs, `[`, "", 1)
    chrom2 <- vapply(pairs, `[`, "", 2)
    top <- 290000 - c(w1, w2) - 3 * align
    s1 <- floor(runif(num) * top[1])
    s2 <- ifelse(chrom1 == chrom2, pmin(pmax(s1 + sample(-40000:40000, num, replace = TRUE), 0), top[2]), floor(runif(num) * top[2]))
    s1 <- s1 %/% align[1] * align[1]
    s2 <- s2 %/% align[2] * align[2]
    iv <- data.frame(chrom1 = chrom1, start1 = s1, end1 = s1 + w1, chrom2 = chrom2, start2 = s2, end2 = s2 + w2)
    ovl <- iv[c(4, 7), ]
    ovl[, c("start1", "end1")] <- ovl[, c("start1", "end1")] + align[1]
    ovl[, c("start2", "end2")] <- ovl[, c("start2", "end2")] + 3 * align[2]
    alias <- iv[4, ]
    alias$chrom1 <- sub("chr", "", alias$chrom1)
    iv <- rbind(iv, iv[c(2, 2, 5), ], ovl, alias)
    iv[sample(nrow(iv)), ]
}

test_that("a 2D region is gextract of it, cell by cell", {
    local_matrix_2d_db()
    exprs <- c(
        "rects_track", "m_area", "m_weighted.sum", "m_max", "m_min", "m_shift", "points", "p_area",
        "p_weighted.sum", "p_avg", "m_area * 2 + m_weighted.sum", "m_dense1", "log2(p_area + 1)"
    )
    regions <- list(
        gintervals.2d(1, 0, 200000, 1, 0, 200000), # on the diagonal
        gintervals.2d(1, 100000, 300000, 1, 20000, 120000), # rectangular, off the diagonal
        gintervals.2d(1, 0, 120000, 2, 40000, 240000) # trans
    )
    for (region in regions) {
        r <- gextract(exprs, region, iterator = c(10000, 20000), colnames = paste0("v", seq_along(exprs)))
        n <- c((region$end1 - region$start1) / 10000, (region$end2 - region$start2) / 20000)
        expect_equal(nrow(r), prod(n))
        cell <- cbind(1, (r$start1 - region$start1) / 10000 + 1, (r$start2 - region$start2) / 20000 + 1)
        m <- gextract.matrix(exprs, intervals = region, iterator = c(10000, 20000))
        expect_equal(dim(m), c(1, n, length(exprs)))
        expect_equal(dimnames(m), list(NULL, NULL, NULL, exprs))
        for (e in seq_along(exprs)) {
            expect_identical(m[cbind(cell, e)], as.numeric(r[[paste0("v", e)]]))
        }
        expect_gt(sum(m[, , , "p_area"]), 0)
        # one expression: no last dimension
        one <- gextract.matrix("m_area", region, iterator = c(10000, 20000))
        expect_equal(dim(one), c(1, n))
        expect_identical(as.vector(one), as.vector(m[, , , "m_area"]))
    }
})

test_that("cells without data and cells outside the band", {
    local_matrix_2d_db()
    region <- gintervals.2d(2, 0, 50000, 2, 200000, 250000)
    expect_null(gextract("rects_track", region))
    m <- gextract.matrix("m_area", "p_area", "rects_track", "m_weighted.sum", "m_max", intervals = region, iterator = c(10000, 10000))
    expect_true(all(m[, , , 1:2] == 0))
    expect_true(all(is.nan(m[, , , 3:5])))

    iv <- rbind(
        gintervals.2d(1, 0, 200000, 1, 0, 200000), gintervals.2d(2, 60000, 260000, 2, 0, 200000),
        gintervals.2d(1, 0, 200000, 2, 0, 200000)
    )
    iv <- iv[c(1, 3, 2), ]
    exprs <- c("m_area", "m_weighted.sum", "p_area", "p_weighted.sum", "rects_track")
    for (band in list(c(-50000, 10000), c(-150000, -40000), c(20000, 90000))) {
        m <- gextract.matrix(exprs, intervals = iv, iterator = c(10000, 10000), band = band)
        expect_identical(unname(m), matrix_2d_reference(exprs, iv, 10000, 10000, band = band))
        cis <- which(as.character(iv$chrom1) == "chr1" & as.character(iv$chrom2) == "chr1")
        trans <- which(as.character(iv$chrom1) != as.character(iv$chrom2))
        d <- outer(0:19, 0:19, "-") * 10000
        outside <- d + 10000 <= band[1] | d - 10000 >= band[2]
        expect_true(any(outside) && all(is.nan(m[cis, , , 1][outside])) && !anyNA(m[cis, , , 1][!outside]))
        expect_true(all(is.nan(m[trans, , , ])))
    }
})

test_that("unsorted, duplicated, overlapping windows, on the grid of cells and off it", {
    local_matrix_2d_db()
    exprs <- c("m_area", "m_weighted.sum", "p_area", "p_weighted.sum", "m_shift", "rects_track")
    off <- matrix_2d_windows(30000, 50000)
    expect_true(any(off$start1 %% 10000 != 0))
    on <- matrix_2d_windows(40000, 20000, align = c(10000, 5000))
    for (band in list(NULL, c(-40000, 20000))) {
        ref_off <- matrix_2d_reference(exprs, off, 10000, 10000, band = band, cells = TRUE)
        ref_on <- matrix_2d_reference(exprs, on, 10000, 5000, band = band)
        for (multitasking in c(TRUE, FALSE)) {
            withr::local_options(gmultitasking = multitasking)
            expect_identical(unname(gextract.matrix(exprs, intervals = off, iterator = c(10000, 10000), band = band)), ref_off)
            expect_identical(unname(gextract.matrix(exprs, intervals = on, iterator = c(10000, 5000), band = band)), ref_on)
        }
        # one window off the grid: all of them go through the cells as the iterator
        mixed <- rbind(on, data.frame(chrom1 = "chr1", start1 = 3, end1 = 40003, chrom2 = "chr1", start2 = 7, end2 = 20007))
        m <- gextract.matrix(exprs, intervals = mixed, iterator = c(10000, 5000), band = band)
        expect_identical(unname(m[seq_len(nrow(on)), , , ]), ref_on)
    }
})

test_that("large regions are computed in blocks within gmax.data.size", {
    local_matrix_2d_db()
    exprs <- c("m_area", "p_weighted.sum")
    iv <- rbind(gintervals.2d(1, 0, 200000, 1, 30000, 150000), gintervals.2d(1, 100000, 300000, 2, 0, 120000))
    iv <- rbind(iv, iv[1, ])
    whole <- gextract.matrix(exprs, intervals = iv, iterator = c(10000, 10000))
    expect_identical(unname(whole), matrix_2d_reference(exprs, iv, 10000, 10000))
    # rows of 12 cells: parts of a row, one row, several rows, several intervals in a call
    for (cells in c(7, 12, 50, 500)) {
        withr::with_options(list(gmax.data.size = cells), {
            if (cells < 240) expect_error(gextract("m_area", iv[1, ], iterator = c(10000, 10000)), "gmax.data.size")
            expect_identical(gextract.matrix(exprs, intervals = iv, iterator = c(10000, 10000)), whole)
        })
    }
})

test_that("the layers of 2D windows are disjoint", {
    withr::local_seed(60427)
    n <- 400
    chroms1 <- sample(c("chr1", "chr2"), n, replace = TRUE)
    chroms2 <- sample(c("chr1", "chr2"), n, replace = TRUE)
    s1 <- sample(0:300000, n, replace = TRUE)
    s2 <- sample(0:300000, n, replace = TRUE)
    layers <- .gintervals_2d_layers(chroms1, s1, chroms2, s2, 30000, 20000)
    meet <- outer(chroms1, chroms1, "==") & outer(chroms2, chroms2, "==") &
        abs(outer(s1, s1, "-")) < 30000 & abs(outer(s2, s2, "-")) < 20000
    diag(meet) <- FALSE
    expect_true(any(meet))
    expect_false(any(meet & outer(layers, layers, "==")))

    # each way two windows of different tiles meet
    for (d in list(c(20000, 0), c(0, 15000), c(20000, 15000), c(20000, -15000))) {
        s1 <- 15000 + c(0, d[1])
        s2 <- 30000 + c(0, d[2])
        expect_length(unique(.gintervals_2d_layers(c("a", "a"), s1, c("a", "a"), s2, 30000, 20000)), 2)
        expect_length(unique(.gintervals_2d_layers(c("a", "b"), s1, c("a", "a"), s2, 30000, 20000)), 1)
    }
    # windows that only touch
    grid <- expand.grid(x = 0:9 * 30000 + 10, y = 0:9 * 20000 + 7)
    expect_length(unique(.gintervals_2d_layers(rep("a", 100), grid$x, rep("a", 100), grid$y, 30000, 20000)), 1)
})

test_that("caller variables, colnames and an intervals set name with 2D intervals", {
    local_matrix_2d_db()
    iv <- matrix_2d_windows(40000, 40000, num = 8, align = c(10000, 10000))
    f <- function() {
        scale <- 2.5
        width <- 2
        gextract.matrix("m_area * scale * width", iv, iterator = c(10000, 10000))
    }
    m <- gextract.matrix("m_area", "p_area", intervals = iv, iterator = c(10000, 10000), colnames = c("a", "b"))
    expect_identical(f(), m[, , , "a"] * 5)

    gintervals.save("matrix_windows", iv[!duplicated(iv), ][c(1, 3), ])
    saved <- gintervals.load("matrix_windows")
    expect_identical(
        gextract.matrix("m_area", intervals = "matrix_windows", iterator = c(10000, 10000)),
        gextract.matrix("m_area", intervals = saved, iterator = c(10000, 10000))
    )
})

test_that("gextract.matrix rejects invalid 2D input", {
    local_matrix_2d_db()
    iv <- gintervals.2d(1, 0, 100000, 1, 0, 100000)
    for (iterator in list(1, 10000, c(10000, 10000, 1), c(10000, 0), c(2.5, 10000), c(NA, 1), "rects_track", iv)) {
        expect_error(gextract.matrix("m_area", iv, iterator = iterator), "pair of positive integers")
    }
    expect_error(gextract.matrix("m_area", iv, iterator = c(30000, 10000)), "does not divide the width")
    expect_error(gextract.matrix("m_area", iv, iterator = c(10000, 30000)), "does not divide the height")
    expect_error(
        gextract.matrix("m_area", rbind(iv, gintervals.2d(1, 0, 100000, 1, 0, 50000)), iterator = c(10000, 10000)),
        "same positive width and the same positive height"
    )
    expect_error(gextract.matrix("m_area", iv, iterator = c(10000, 10000), colnames = c("a", "b")), "column names")
    expect_error(gextract.matrix("m_area", iv[0, ], iterator = c(10000, 10000)), "empty")
    expect_error(gextract.matrix("m_area", iv, iterator = c(10000, 10000), pad = TRUE), "1D intervals only")
    past_end <- data.frame(chrom1 = "chr2", start1 = 250000, end1 = 350000, chrom2 = "chr2", start2 = 0, end2 = 100000)
    expect_error(gextract.matrix("m_area", past_end, iterator = c(10000, 10000)), "chromosome boundaries")
    expect_error(gextract.matrix("dense_track", gintervals(1, 0, 100), band = c(-10, 10)), "2D intervals only")
})
