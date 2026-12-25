# A statistics query of a 2D track starts at the deepest quad of the tree that contains it, found from the
# quad where the previous query started. The statistics of points must be those computed from the points
# themselves, for queries in any order, of any size, on the edges of quads, with and without a band.

test_that("statistics of a points track over many rectangles are those of its points", {
    restore_groot_on_exit()
    db <- tempfile("stat_start_")
    withr::defer(unlink(db, recursive = TRUE))
    withr::local_options(gmultitasking = FALSE)
    withr::local_seed(60427)
    size <- 400000
    create_test_db(db, data.frame(chrom = c("chr1", "chr2"), size = c(size, 1000)))
    suppressMessages(gsetroot(db))

    n <- 6000
    x <- floor(runif(n) * size)
    y <- pmin(pmax(x + round(rnorm(n, 0, 30000)), 0), size - 1)
    points <- unique(data.frame(x = x, y = y))
    points$v <- sample(c(1:9, NaN), nrow(points), TRUE)
    # Quads of more than gtrack.chunk.size bytes are chunks of their own, and only a few are kept in memory
    withr::with_options(list(gtrack.chunk.size = 3000), {
        gtrack.2d.create("points", "", gintervals.2d("chr1", points$x, points$x + 1, "chr1", points$y, points$y + 1), points$v)
    })
    for (func in c("area", "weighted.sum", "min", "max", "avg")) gvtrack.create(paste0("v_", func), "points", func)

    edges <- c(0, size)
    for (i in 1:6) edges <- sort(unique(c(edges, floor((head(edges, -1) + tail(edges, -1)) / 2))))
    side <- function(k) {
        t(sapply(seq_len(k), function(i) {
            if (runif(1) < 0.3) {
                return(sort(sample(edges, 2)))
            }
            width <- floor(exp(runif(1, log(3), log(size / 4))))
            start <- floor(runif(1) * (size - width + 1))
            c(start, start + width)
        }))
    }
    expected <- function(rects, band) {
        t(sapply(seq_len(nrow(rects)), function(i) {
            d <- points$x - points$y
            inside <- points$x >= rects$start1[i] & points$x < rects$end1[i] & points$y >= rects$start2[i] & points$y < rects$end2[i]
            if (!is.null(band)) inside <- inside & d >= band[1] & d < band[2]
            v <- points$v[inside]
            v <- v[!is.nan(v)]
            if (!length(v)) {
                return(c(sum(inside), NaN, NaN, NaN, NaN))
            }
            c(sum(inside), sum(v), min(v), max(v), sum(v) / length(v))
        }))
    }
    with_values <- 0
    for (band in list(NULL, c(-20000, 5000), c(1000, 300000), c(-3, 4))) {
        for (chunks in c(0, 3)) {
            withr::local_options(gtrack.num.chunks = chunks)
            # iterator intervals may not overlap: the candidates that overlap none of those kept before them
            s1 <- side(1500)
            s2 <- side(1500)
            # most of them near the diagonal, where the points are
            near <- runif(1500) < 0.7
            s2[near, ] <- pmin(pmax(s1[near, ] + round(rnorm(sum(near), 0, 10000)), 0), size)
            s2[s2[, 1] >= s2[, 2], 2] <- size + 1
            s2 <- cbind(pmin(s2[, 1], size - 5), pmin(s2[, 2], size))
            keep <- integer(0)
            for (i in seq_len(nrow(s1))) {
                k <- keep
                if (!any(s1[i, 1] < s1[k, 2] & s1[k, 1] < s1[i, 2] & s2[i, 1] < s2[k, 2] & s2[k, 1] < s2[i, 2])) keep <- c(keep, i)
            }
            rects <- gintervals.2d("chr1", s1[keep, 1], s1[keep, 2], "chr1", s2[keep, 1], s2[keep, 2])
            got <- gextract("v_area", "v_weighted.sum", "v_min", "v_max", "v_avg", gintervals.2d.all(), iterator = rects, band = band)
            # the rows are the rectangles cut to the band
            want <- expected(got, band)
            expect_equal(unname(as.matrix(got[, 7:11])), unname(want), tolerance = 1e-6)
            with_values <- with_values + sum(!is.nan(want[, 2]))
        }
    }
    expect_gt(with_values, 200)
})
