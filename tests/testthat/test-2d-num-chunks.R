# Option gtrack.num.chunks: how many chunks of the quad tree of an open 2D track stay in memory.
# It must never change a result. A small gtrack.chunk.size when the tracks are written gives more
# chunks than the default limit.

# The chunks of a pair's file follow its 20 byte header, each one starting with its size
count_chunks <- function(path) {
    con <- file(path, "rb")
    on.exit(close(con))
    pos <- 20
    n <- 0
    while (pos < file.size(path)) {
        seek(con, pos)
        pos <- pos + readBin(con, "integer", 1)
        n <- n + 1
    }
    n
}

test_that("gtrack.num.chunks is 1000 by default", {
    expect_equal(.misha_defaults$gtrack.num.chunks, 1000)
    expect_equal(getOption("gtrack.num.chunks"), 1000)
})

test_that("a limit on the chunks in memory does not change the results of 2D scans", {
    restore_groot_on_exit()
    db <- tempfile("num_chunks_")
    create_test_db(db, data.frame(chrom = c("chr1", "chr2"), size = c(400000, 200000)))
    withr::defer(unlink(db, recursive = TRUE))
    suppressMessages(gsetroot(db))
    withr::local_seed(60427)
    withr::local_options(gmultitasking = FALSE, scipen = 100) # (write.table() writes 1e+05 otherwise)

    cells <- expand.grid(x = seq(0, 399999, 2000), y = seq(0, 399999, 2000))
    contacts <- data.frame(x = sample(400000, 40000, TRUE) - 1, y = sample(400000, 40000, TRUE) - 1)
    contacts_file <- withr::local_tempfile(fileext = ".tsv")
    write.table(
        data.frame(
            chrom1 = "chr1", start1 = contacts$x, end1 = contacts$x + 1,
            chrom2 = "chr1", start2 = contacts$y, end2 = contacts$y + 1, count = round(runif(nrow(contacts)), 4)
        ),
        contacts_file,
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    withr::with_options(list(gtrack.chunk.size = 500), {
        gtrack.2d.create(
            "rects", "", gintervals.2d("chr1", cells$x, cells$x + 1500, "chr1", cells$y, cells$y + 1500),
            round(rnorm(nrow(cells)), 4)
        )
        gtrack.2d.import_contacts("points", "", contacts_file)
    })
    for (track in c("rects", "points")) {
        expect_gt(count_chunks(file.path(db, "tracks", paste0(track, ".track"), "chr1-chr1")), 1200)
    }

    all <- gintervals.2d("chr1", 0, -1, "chr1", 0, -1)
    corner <- sample(0:39, 200, TRUE) * 10000
    squares <- unique(data.frame(x = corner, y = sample(0:39, 200, TRUE) * 10000))
    squares <- gintervals.2d("chr1", squares$x, squares$x + 10000, "chr1", squares$y, squares$y + 10000)
    scan <- function(track, limit) {
        withr::local_options(gtrack.num.chunks = limit)
        for (f in c("weighted.sum", "area", "max")) gvtrack.create(paste0("nc_", f), track, f)
        withr::defer(for (f in c("weighted.sum", "area", "max")) gvtrack.rm(paste0("nc_", f)))
        funcs <- c("nc_weighted.sum", "nc_area", "nc_max")
        list(
            gextract(track, all),
            gextract(track, squares),
            gextract(funcs, all, iterator = c(7000, 9000)),
            gextract(funcs, all, iterator = c(5000, 5000), band = c(-100000, 3000)),
            gextract.matrix("nc_weighted.sum", intervals = squares, iterator = c(1000, 1000)),
            gquantiles(track, c(0.1, 0.5, 0.9), all)
        )
    }
    for (track in c("rects", "points")) {
        unlimited <- scan(track, 0)
        expect_gt(nrow(unlimited[[1]]), 30000)
        # NULL: the default of the C++ code
        for (limit in list(1, 100, 1000, NULL)) {
            expect_identical(scan(track, limit), unlimited)
        }
    }
})
