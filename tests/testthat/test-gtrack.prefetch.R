# gtrack.prefetch: which files and parts of files it reads, for each track format

restore_groot_on_exit()

TRACKS <- c("dense_track", "sparse_track", "array_track", "rects_track")

file_size <- function(track, name) unname(file.size(file.path(.track_dir(track), name)))

# The example database, with the four tracks converted to the indexed format; the sizes of their
# per-chromosome files before the conversion
indexed_examples <- function() {
    gdb.init_examples()
    before <- lapply(stats::setNames(TRACKS, TRACKS), function(t) {
        files <- list.files(.track_dir(t))
        stats::setNames(vapply(files, function(f) file_size(t, f), numeric(1)), files)
    })
    for (t in TRACKS[1:3]) {
        suppressMessages(gtrack.convert_to_indexed(t))
    }
    suppressMessages(gtrack.2d.convert_to_indexed("rects_track", remove.old = TRUE))
    before
}

# A database whose chromosomes 1 (9 Mb) and 2 (1 Mb) hold a Dense track `d` of bin size 2: a file of
# 4 + 4 * 4,500,000 = 18,000,004 bytes for chr1, 2,000,004 for chr2
dense_db <- function(dir) {
    fa <- file.path(dir, "g.fa")
    writeLines(c(">chr1", strrep("A", 9e6), ">chr2", strrep("C", 1e6)), fa)
    db <- file.path(dir, "db")
    suppressMessages(gdb.create(groot = db, fasta = fa, format = "per-chromosome", verbose = FALSE))
    suppressMessages(gsetroot(db))
    gtrack.create("d", "", "1", iterator = 2)
    db
}

CHUNK <- 4 * 1024^2

test_that("a whole per-chromosome track is read: the files the readers open", {
    local_db_state()
    gdb.init_examples()
    for (t in TRACKS) {
        files <- .gchrom_files(.track_dir(t), t == "rects_track")
        expected <- sum(vapply(files$file[files$used], function(f) file_size(t, f), numeric(1)))
        expect_equal(gtrack.prefetch(t), expected, info = t)
        expect_equal(gtrack.prefetch(t), gtrack.info(t)$size.in.bytes, info = t)
    }
})

test_that("a whole indexed track is read: its index and its data", {
    local_db_state()
    indexed_examples()
    for (t in TRACKS) {
        expect_equal(gtrack.info(t)$format, "indexed", info = t)
        expect_equal(gtrack.prefetch(t), file_size(t, "track.idx") + file_size(t, "track.dat"), info = t)
    }
})

test_that("several tracks are read once each, by any number of threads", {
    local_db_state()
    gdb.init_examples()
    sizes <- vapply(TRACKS, function(t) gtrack.info(t)$size.in.bytes, numeric(1))
    expect_equal(gtrack.prefetch(c(TRACKS, "dense_track")), sum(sizes))
    expect_equal(gtrack.prefetch(TRACKS, threads = 1), sum(sizes))
})

test_that("intervals limit a 1D track to their chromosomes", {
    local_db_state()
    gdb.init_examples()
    for (t in TRACKS[1:3]) {
        expect_equal(gtrack.prefetch(t, gintervals("chr2", 1000, 2000)), file_size(t, "chr2"), info = t)
        # an alias names a chromosome too
        both <- data.frame(chrom = c("chr2", "X"), start = 0, end = 100)
        expect_equal(gtrack.prefetch(t, both), file_size(t, "chr2") + file_size(t, "chrX"), info = t)
    }
})

test_that("intervals limit an indexed 1D track to their chromosomes", {
    local_db_state()
    before <- indexed_examples()
    for (t in TRACKS[1:3]) {
        expect_equal(gtrack.prefetch(t, gintervals("chr2", 1000, 2000)), file_size(t, "track.idx") + before[[t]][["chr2"]], info = t)
    }
})

test_that("intervals may be the name of an intervals set", {
    local_db_state()
    gdb.init_examples()
    chroms <- unique(as.character(gintervals.load("annotations")$chrom))
    expected <- sum(vapply(chroms, function(c) file_size("sparse_track", c), numeric(1)))
    expect_true(expected > 0 && expected < gtrack.info("sparse_track")$size.in.bytes)
    expect_equal(gtrack.prefetch("sparse_track", "annotations"), expected)
})

test_that("a Dense track is read in the 4 MB blocks of the bins of the intervals", {
    local_db_state()
    dense_db(withr::local_tempdir())
    expect_equal(file_size("d", "chr1"), 18000004)
    # bins 500,000 - 500,050: bytes 2,000,004 - 2,000,204, in the first block
    expect_equal(gtrack.prefetch("d", gintervals("chr1", 1e6, 1e6 + 100)), CHUNK)
    expect_equal(gtrack.prefetch("d", gintervals(c("chr1", "chr1"), c(1e6, 2e6), c(1e6 + 100, 2e6 + 100))), CHUNK)
    # bytes 4 - 8 and 16,000,004 - 16,000,204: two blocks
    expect_equal(gtrack.prefetch("d", gintervals(c("chr1", "chr1"), c(0, 8e6), c(2, 8e6 + 100))), 2 * CHUNK)
    # the last block is shorter
    expect_equal(gtrack.prefetch("d", gintervals("chr1", 9e6 - 2, 9e6)), 18000004 - 4 * CHUNK)
    # bytes 2,000,004 - 10,000,004: three blocks
    expect_equal(gtrack.prefetch("d", gintervals("chr1", 1e6, 5e6)), 3 * CHUNK)
    # the whole chromosome
    expect_equal(gtrack.prefetch("d", gintervals("chr1")), 18000004)
})

test_that("an indexed Dense track is read within the data of the chromosome", {
    local_db_state()
    dense_db(withr::local_tempdir())
    suppressMessages(gtrack.convert_to_indexed("d"))
    idx <- file_size("d", "track.idx")
    # chr2 follows chr1 (18,000,004 bytes) in track.dat: its block is not rounded out into chr1's
    expect_equal(gtrack.prefetch("d", gintervals("chr2", 0, 100)), idx + 2000004)
    expect_equal(gtrack.prefetch("d", gintervals("chr1", 1e6, 1e6 + 100)), idx + CHUNK)
})

test_that("a 2D track is read in the chromosome pairs of the intervals", {
    local_db_state()
    gdb.init_examples()
    expect_equal(gtrack.prefetch("rects_track", gintervals.2d("chr1", 0, 100, "chr2", 0, 100)), file_size("rects_track", "chr1-chr2"))
    expect_equal(gtrack.prefetch("rects_track", gintervals("chr1")), file_size("rects_track", "chr1-chr1"))
    expect_equal(
        gtrack.prefetch("rects_track", gintervals(c("chr1", "chr2"))),
        file_size("rects_track", "chr1-chr1") + file_size("rects_track", "chr1-chr2")
    )
    expect_equal(gtrack.prefetch("rects_track", gintervals("chrX")), 0)
})

test_that("an indexed 2D track is read in the chromosome pairs of the intervals", {
    local_db_state()
    before <- indexed_examples()
    idx <- file_size("rects_track", "track.idx")
    expect_equal(gtrack.prefetch("rects_track", gintervals.2d("chr1", 0, 100, "chrX", 0, 100)), idx + before$rects_track[["chr1-chrX"]])
    expect_equal(gtrack.prefetch("rects_track", gintervals("chr2")), idx)
})

test_that("2D intervals limit a 1D track to both of their sides", {
    local_db_state()
    gdb.init_examples()
    expect_equal(
        gtrack.prefetch("sparse_track", gintervals.2d("chr1", 0, 100, "chrX", 0, 100)),
        file_size("sparse_track", "chr1") + file_size("sparse_track", "chrX")
    )
})

test_that("per-chromosome files named by an alias are read, and only the files the readers open", {
    local_db_state()
    gdb.init_examples()
    d <- .track_dir("sparse_track")
    expect_true(file.rename(file.path(d, "chr2"), file.path(d, "2")))
    expect_equal(gtrack.prefetch("sparse_track", gintervals("chr2")), file_size("sparse_track", "2"))
    expect_equal(gtrack.prefetch("sparse_track"), gtrack.info("sparse_track")$size.in.bytes)

    # a second file of chr2, by its canonical name, is the one the readers open
    expect_true(file.copy(file.path(d, "chrX"), file.path(d, "chr2")))
    used <- sum(vapply(c("chr1", "chr2", "chrX"), function(f) file_size("sparse_track", f), numeric(1)))
    expect_equal(gtrack.prefetch("sparse_track"), used)
    expect_equal(gtrack.prefetch("sparse_track", gintervals("chr2")), file_size("sparse_track", "chr2"))
})

test_that("gtrack.prefetch checks its arguments", {
    local_db_state()
    gdb.init_examples()
    expect_error(gtrack.prefetch(), "Usage")
    expect_error(gtrack.prefetch("no_such_track"), "does not exist")
    expect_error(gtrack.prefetch("dense_track", threads = 0), "threads")
    expect_error(gtrack.prefetch("dense_track", threads = 1.5), "threads")
    expect_error(gtrack.prefetch(3), "track names")
    expect_error(gtrack.prefetch("dense_track", data.frame(chrom = "chrFoo", start = 0, end = 10)), "chrFoo")
    expect_error(gtrack.prefetch("dense_track", data.frame(chrom = "chr1", start = 20, end = 10)))
})
