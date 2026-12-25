# The intervals of a 2D track, or of a big set, as the scope of an iterator of rectangles

local_scope_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    db <- tempfile("scope_track_")
    create_test_db(db, data.frame(chrom = paste0("chr", 1:3), size = 30000))
    withr::defer(unlink(db, recursive = TRUE), envir = env)
    suppressMessages(gsetroot(db))
    pairs <- expand.grid(chrom2 = paste0("chr", 1:3), chrom1 = paste0("chr", 1:3))
    # a pair without intervals between pairs that have them
    pairs <- pairs[-2, ]
    do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
        start <- 1000 * seq_len(i + 1)
        gintervals.2d(pairs$chrom1[i], start, start + 500, pairs$chrom2[i], 10000, 11000)
    }))
}

test_that("intervalID counts the intervals of a 2D track alike in one process and in several", {
    scope <- local_scope_db()
    gtrack.2d.create("rects", "x", scope, seq_len(nrow(scope)))
    points <- transform(scope, end1 = start1 + 1, end2 = start2 + 1)
    gtrack.2d.create("points", "x", points, seq_len(nrow(points)))
    withr::local_options(gmin.scope4process = 1, gmax.processes = 4)
    by_coords <- function(r) r[order(r$chrom1, r$chrom2, r$start1, r$start2), ]
    for (track in c("rects", "points")) {
        intervs <- if (track == "rects") scope else points
        res <- lapply(c(FALSE, TRUE), function(multitasking) {
            withr::local_options(gmultitasking = multitasking)
            # the process that each row comes from
            r <- gextract(track, paste0("0 * ", track, " + Sys.getpid()"), track, iterator = c(500, 1000), colnames = c("v", "pid"))
            expect_equal(length(unique(r$pid)) > 1, multitasking)
            r$pid <- NULL
            r <- by_coords(r)
            # every row lies in the interval that its ID names
            own <- by_coords(intervs)
            key <- function(d) paste(d$chrom1, d$chrom2, d$start1, d$start2)
            expect_equal(r$v, as.numeric(match(key(r), key(intervs))))
            r
        })
        expect_equal(res[[2]]$intervalID, res[[1]]$intervalID)
        expect_setequal(res[[1]]$intervalID, seq_len(nrow(scope)))
        # as with the track itself as the iterator
        own <- by_coords(gextract(track, track, iterator = track))
        expect_equal(res[[2]]$intervalID, own$intervalID)
    }
})

test_that("a band that leaves out the last interval of the scope ends the scan", {
    scope <- local_scope_db()
    gtrack.2d.create("rects", "x", scope, seq_len(nrow(scope)))
    withr::local_options(gmultitasking = FALSE)
    withr::with_options(list(gbig.intervals.size = 10), gintervals.save("big", scope))
    expect_true(.gintervals.is_bigset("big"))
    bands <- list(c(-20000, 20000), c(-8000, -4000), c(3000, 6000))
    for (band in bands) {
        expected <- gextract("rects", scope, iterator = c(500, 1000), band = band)
        for (intervs in c("rects", "big")) {
            r <- gextract("rects", intervs, iterator = c(500, 1000), band = band)
            expect_equal(r[1:7], expected[1:7], info = paste(intervs, band[1]))
        }
    }
})

test_that("a track expression of more than one R expression is an error", {
    scope <- local_scope_db()
    gtrack.create_sparse("sparse", "x", gintervals("chr1", 0, 100), 1)
    expect_error(gextract("sparse; sparse * 2", gintervals("chr1", 0, 100)), "more than one R expression")
    expect_equal(gextract("{ x <- sparse; x * 2 }", gintervals("chr1", 0, 100), colnames = "v")$v, 2)
})
