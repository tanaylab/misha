# A 2D band c(d1, d2) holds the points with d1 <= x - y < d2. The boxes it cuts are checked against the base pairs
# inside it, listed one by one.

band_cells <- function(x1, x2, y1, y2, band) {
    p <- expand.grid(x = seq(x1, length.out = x2 - x1), y = seq(y1, length.out = y2 - y1))
    p[p$x - p$y >= band[1] & p$x - p$y < band[2], ]
}

band_box <- function(...) {
    p <- band_cells(...)
    if (nrow(p)) c(min(p$x), max(p$x) + 1, min(p$y), max(p$y) + 1) else NULL
}

band_rects <- list(c(10, 20, 0, 5), c(0, 10, 0, 10), c(5, 25, 0, 7), c(0, 30, 10, 20), c(3, 4, 0, 12))
band_bands <- list(c(0, 1), c(0, 10), c(3, 8), c(-5, 5), c(2, 20), c(-20, -3), c(-7, 0))

test_that("the box of a band-cut interval is that of its base pairs in the band", {
    local_db_state()
    gdb.init_examples()
    for (r in band_rects) {
        for (band in band_bands) {
            res <- gintervals.2d.band_intersect(gintervals.2d("chr1", r[1], r[2], "chr1", r[3], r[4]), band)
            got <- if (is.null(res) || !nrow(res)) NULL else unlist(res[1, c("start1", "end1", "start2", "end2")], use.names = FALSE)
            expect_equal(got, band_box(r[1], r[2], r[3], r[4], band), info = paste(c(r, "band", band), collapse = " "))
        }
    }
})

test_that("cells and 2D virtual tracks are cut to the base pairs in the band", {
    local_db_state()
    gdb.init_examples()
    suppressMessages(gtrack.2d.create(
        "band_rects", "",
        gintervals.2d("chr1", c(0, 13, 30), c(13, 28, 47), "chr1", c(0, 5, 28), c(9, 26, 50)), c(2, 3, 5)
    ))
    objs <- data.frame(x1 = c(0, 13, 30), x2 = c(13, 28, 47), y1 = c(0, 5, 28), y2 = c(9, 26, 50), v = c(2, 3, 5))
    for (func in c("area", "weighted.sum", "min", "max", "avg")) {
        gvtrack.create(paste0("v_", func), "band_rects", func)
    }
    scope <- gintervals.2d("chr1", 0, 60, "chr1", 0, 60)
    exprs <- c("v_area", "v_weighted.sum", "v_min", "v_max", "v_avg")
    for (band in list(c(0, 10), c(-9, 4), c(-20, -3), c(5, 6))) {
        got <- gextract(exprs, scope, iterator = c(20, 12), band = band)
        got <- got[order(got$start1, got$start2), ]
        expected <- NULL
        for (x in seq(0, 40, 20)) {
            for (y in seq(0, 48, 12)) {
                cells <- band_cells(x, x + 20, y, y + 12, band)
                if (!nrow(cells)) next
                v <- rep(NA_real_, nrow(cells))
                for (i in seq_len(nrow(objs))) {
                    o <- objs[i, ]
                    v[cells$x >= o$x1 & cells$x < o$x2 & cells$y >= o$y1 & cells$y < o$y2] <- o$v
                }
                v <- v[!is.na(v)]
                n <- length(v)
                expected <- rbind(expected, c(
                    min(cells$x), max(cells$x) + 1, min(cells$y), max(cells$y) + 1, n,
                    if (n) c(sum(v), min(v), max(v), mean(v)) else rep(NaN, 4)
                ))
            }
        }
        expected <- expected[order(expected[, 1], expected[, 3]), , drop = FALSE]
        expect_equal(unname(as.matrix(got[, c("start1", "end1", "start2", "end2", exprs)])), expected,
            tolerance = 1e-6, info = paste(band, collapse = " ")
        )
    }
    # the objects of the track, each cut to the band
    for (band in list(c(0, 10), c(-9, 4))) {
        got <- gextract("band_rects", scope, band = band)
        got <- unname(as.matrix(got[order(got$band_rects), c("start1", "end1", "start2", "end2")]))
        boxes <- lapply(seq_len(nrow(objs)), function(i) band_box(objs$x1[i], objs$x2[i], objs$y1[i], objs$y2[i], band))
        expect_equal(got, do.call(rbind, boxes))
    }
})
