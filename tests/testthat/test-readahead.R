# Scans ask the kernel to read ahead the pages of a buffer before they read it (src/ReadAhead.h): the
# dense tracks of gextract and friends, and the sequence of gseq.extract, gseq.onehot and
# gextract.windows. What is read does not change, so the values are those of a buffer of one
# interval (gbuf.size = 1), of the per-interval path (MISHA_DISABLE_DENSE_BULK_READ=1) and of a
# read-ahead of one byte a part (the sequence). The pages asked for are those of the intervals the
# buffer reads; a scan along a chromosome asks only for its first two buffers, and a scan from the
# start of a dense track file asks for nothing.

restore_groot_on_exit()

gdb.init_examples(withr::local_tempdir(.local_envir = teardown_env()))
withr::defer(gvtrack.clear(), teardown_env())

# c(calls, bytes) asked for since the last call; buffer_bytes >= 0 sets the most a buffer asks for
# (0: the default)
readahead_stats <- function(buffer_bytes = -1) {
    .Call("C_test_readahead_stats", TRUE, buffer_bytes, PACKAGE = "misha")
}

local_readahead_budget <- function(bytes, env = parent.frame()) {
    readahead_stats(bytes)
    withr::defer(readahead_stats(0), envir = env)
}

# A dense track of 1 bp bins: its files (4 bytes a base) reach past their first 128 KB, which is left
# to the kernel, while the files of the example tracks do not
create_big_track <- function() {
    set.seed(60427)
    all <- gintervals.all()
    iv <- do.call(rbind, lapply(seq_len(nrow(all)), function(i) {
        s <- seq(0, all$end[i] - 1, by = 37)
        data.frame(chrom = all$chrom[i], start = s, end = pmin(s + 37, all$end[i]))
    }))
    v <- round(rnorm(nrow(iv)), 3)
    v[sample.int(length(v), 500)] <- NaN
    gtrack.create_dense("ra_big", "read-ahead test", iv, v, 1, NaN)
}
create_big_track()
TRACKS <- c("ra_big", "dense_track", "subdir.dense_track2")

# n intervals of the given width at random places of every chromosome, in random order
scattered <- function(n, width, strand = FALSE) {
    set.seed(60427)
    all <- gintervals.all()
    k <- sample(nrow(all), n, replace = TRUE)
    start <- floor(runif(n) * (all$end[k] - width))
    iv <- data.frame(chrom = as.character(all$chrom[k]), start = start, end = start + width)
    if (strand) {
        iv$strand <- ifelse(seq_len(n) %% 3 == 0, -1, 1)
    }
    iv
}

local_vtracks <- function(env = parent.frame()) {
    gvtrack.create("ra_sum", "ra_big", "sum")
    gvtrack.create("ra_avg", "subdir.dense_track2", "avg")
    gvtrack.iterator("ra_avg", sshift = -3000, eshift = 2000)
    gvtrack.create("ra_max", "ra_big", "max")
    gvtrack.iterator("ra_max", sshift = -120, eshift = 70)
    gvtrack.create("ra_mavg", "ra_big", "avg")
    gvtrack.iterator("ra_mavg", sshift = -120, eshift = 70)
    withr::defer(gvtrack.clear(), envir = env)
    c(TRACKS, "ra_sum", "ra_avg", "ra_max", "ra_big * 2 + ra_sum")
}

# f() as the scans read it, the bytes it asked for, and f() a buffer of one interval at a time
with_one_interval_buffers <- function(f) {
    readahead_stats()
    res <- f()
    asked <- readahead_stats()
    ref <- withr::with_options(list(gbuf.size = 1), f())
    list(res = res, ref = ref, asked = asked)
}

test_that("dense tracks and virtual tracks give the same values with the read-ahead", {
    withr::local_options(gmultitasking = FALSE)
    exprs <- local_vtracks()
    iv <- scattered(300, 777)
    for (cfg in list(
        list(exprs = TRACKS, iterator = iv), # bulk, intervals
        list(exprs = TRACKS, iterator = 50), # bulk, bins
        list(exprs = TRACKS, iterator = 20),
        list(exprs = c("ra_max", "ra_mavg"), iterator = 130), # bulk, min and max
        list(exprs = exprs, iterator = iv), # per interval
        list(exprs = exprs, iterator = 50)
    )) {
        r <- with_one_interval_buffers(function() gextract(cfg$exprs, intervals = iv, iterator = cfg$iterator, colnames = cfg$exprs))
        expect_identical(r$res, r$ref)
        expect_gt(r$asked[1], 0)
        expect_gt(r$asked[2], 0)
        per_interval <- withr::with_envvar(
            c(MISHA_DISABLE_DENSE_BULK_READ = "1"),
            gextract(cfg$exprs, intervals = iv, iterator = cfg$iterator, colnames = cfg$exprs)
        )
        expect_identical(r$res, per_interval)
    }
})

test_that("gextract.windows and the sequence give the same values with the read-ahead", {
    withr::local_options(gmultitasking = FALSE)
    iv <- scattered(150, 1000, strand = TRUE)
    readahead_stats()
    w <- gextract.windows(iv, TRACKS, width = 2000, signal_width = 1000, binsize = 20)
    asked <- readahead_stats()
    expect_gt(asked[1], 0)
    local({
        local_readahead_budget(1)
        ref <- withr::with_options(list(gbuf.size = 1), gextract.windows(iv, TRACKS, width = 2000, signal_width = 1000, binsize = 20))
        expect_identical(w, ref)
    })

    iv <- scattered(200, 300, strand = TRUE)
    readahead_stats()
    seqs <- gseq.extract(iv)
    asked <- readahead_stats()
    expect_gt(asked[1], 0)
    expect_gt(asked[2], 0)
    local({
        local_readahead_budget(1) # a part of one interval
        expect_identical(gseq.extract(iv), seqs)
        expect_identical(gseq.extract(iv, pad = TRUE), seqs)
    })

    edges <- data.frame(chrom = c("chr1", "chr2", "chrX"), start = c(-100, 299900, 1000), end = c(400, 300400, 1500))
    readahead_stats()
    oh <- gseq.onehot(edges, pad = TRUE)
    asked <- readahead_stats()
    expect_gt(asked[1], 0)
    local({
        local_readahead_budget(1) # a part of one window
        expect_identical(gseq.onehot(edges, pad = TRUE), oh)
    })
})

test_that("forked processes read the same sequence with the read-ahead", {
    withr::local_options(gmultitasking = TRUE, gmax.processes = 4, gseq.extract.probe.usec = 0)
    iv <- scattered(2000, 100)
    expect_identical(gseq.extract(iv), withr::with_options(list(gmultitasking = FALSE), gseq.extract(iv)))
})

# The bytes asked for the bins of [start, end) of ra_big (a 4-byte header and then 4 bytes a base):
# from the start of the page of its first bin to the end of its last bin
span <- function(start, end, page = 4096) {
    first <- 4 + 4 * start
    c(first - first %% page, 4 + 4 * end)
}

test_that("a buffer asks for the pages of its intervals", {
    withr::local_options(gmultitasking = FALSE)
    readahead_stats()
    iv <- gintervals(c("chr1", "chr1"), c(100000, 400000), c(100100, 400100))
    gextract("ra_big", iv, iterator = iv)
    a <- span(100000, 100100)
    b <- span(400000, 400100)
    expect_equal(readahead_stats(), c(2, (a[2] - a[1]) + (b[2] - b[1]))) # far apart: a call each

    near <- gintervals(c("chr1", "chr1"), c(100000, 101000), c(100100, 101100))
    gextract("ra_big", near, iterator = near)
    expect_equal(readahead_stats(), c(1, span(101000, 101100)[2] - span(100000, 100100)[1])) # on neighbouring pages: one call

    # the first 128 KB of a file are the kernel's
    start <- gintervals(c("chr1", "chr1"), c(1000, 100000), c(1100, 100100))
    gextract("ra_big", start, iterator = start)
    expect_equal(readahead_stats(), c(1, a[2] - a[1]))
})

test_that("a buffer asks for at most its budget", {
    withr::local_options(gmultitasking = FALSE)
    exprs <- local_vtracks()
    iv <- scattered(300, 777)
    extract <- function() withr::with_options(list(gbuf.size = 100), gextract(exprs, iv, iterator = iv, colnames = exprs)) # 3 buffers
    readahead_stats()
    want <- extract()
    expect_gt(readahead_stats()[2], 3 * 8192)
    gseq.onehot(iv)
    expect_gt(readahead_stats()[2], 30 * 8192)

    local_readahead_budget(8192)
    expect_identical(extract(), want)
    expect_equal(readahead_stats()[2], 3 * 8192)
    gseq.onehot(iv)
    expect_lte(readahead_stats()[2], 30 * 8192) # parts of 10 windows of 777 bp
})

test_that("a scan asks for its first two buffers, and for nothing from the start of a file", {
    withr::local_options(gmultitasking = FALSE, gbuf.size = 100)
    exprs <- local_vtracks()
    part <- gintervals(c("chr1", "chr2"), c(200000, 100000), c(400000, 250000))
    for (expr in c("ra_big", "ra_sum")) {
        # 100 bins of 50 bp a buffer, 40 buffers on chr1 and 30 on chr2: the first two of each
        readahead_stats()
        gextract(expr, part, iterator = 50)
        expect_equal(readahead_stats()[1], 4)
        # whole chromosomes, each read from the start of its file
        for (it in list(50, giterator.intervals(NULL, gintervals.all(), iterator = 1000))) {
            readahead_stats()
            gextract(expr, gintervals.all(), iterator = it)
            expect_equal(readahead_stats()[1], 0)
        }
    }
})

# gextract of ra_big beside a virtual track of it shifted by sshift and eshift: the WILLNEED calls
shifted_calls <- function(sshift, eshift, intervals) {
    gvtrack.create("ra_shift", "ra_big", "avg")
    gvtrack.iterator("ra_shift", sshift = sshift, eshift = eshift)
    withr::defer(gvtrack.rm("ra_shift"))
    f <- function() gextract(c("ra_big", "ra_shift"), intervals, iterator = 50, colnames = c("a", "b"))
    r <- with_one_interval_buffers(f)
    expect_identical(r$res, r$ref)
    r$asked[1]
}

# 100 bins of 50 bp a buffer. The first buffers of a scan ask, not each of its buffers: the shifted
# range starts before or after the unshifted one, overlaps it (500) or not (20000, 50000; the
# latter past the first 128 KB of a file)
expect_shifts_asked_together <- function(indexed) {
    part <- gintervals("chr1", 200000, 400000)
    expect_equal(shifted_calls(-500, 500, part), 2)
    expect_equal(shifted_calls(-500, 500, gintervals.all()), 0)
    expect_equal(shifted_calls(-20000, -20000, part), 4)
    # the shifted range of each chromosome starts where the chromosome does, which only for the
    # first one is the start of an indexed file
    expect_equal(shifted_calls(-20000, -20000, gintervals.all()), if (indexed) 4 else 0)
    expect_equal(shifted_calls(50000, 50000, part), 4)
    expect_equal(shifted_calls(50000, 50000, gintervals.all()), 6)
}

test_that("a scan of a track and shifted virtual tracks of it asks for its first two buffers only", {
    withr::local_options(gmultitasking = FALSE, gbuf.size = 100)
    for (shared in c(FALSE, TRUE)) {
        withr::local_options(gshared.track.backend = shared)
        expect_shifts_asked_together(indexed = FALSE)
    }
})

test_that("the shifts of a track are asked for once", {
    withr::local_options(gmultitasking = FALSE)
    iv <- gintervals("chr1", 100000, 100100)
    gvtrack.create("ra_shift", "ra_big", "avg")
    gvtrack.iterator("ra_shift", sshift = -500, eshift = 500)
    withr::defer(gvtrack.rm("ra_shift"))
    readahead_stats()
    gextract(c("ra_big", "ra_shift"), iv, iterator = iv, colnames = c("a", "b"))
    expect_equal(readahead_stats(), c(1, diff(span(99500, 100600))))
})

test_that("an interval cut between two buffers is asked for in both", {
    withr::local_options(gmultitasking = FALSE, gbuf.size = 400)
    # 600 bins of 50 bp a window, 400 bins a buffer: w1 | w1 w2 | w2 | w3 | w3
    iv <- gintervals(rep("chr1", 3), c(100000, 200000, 400000), c(130000, 230000, 430000))
    readahead_stats()
    gextract("ra_big", iv, iterator = 50)
    expect_equal(readahead_stats()[1], 6)
})

test_that("indexed tracks and sequence are read ahead too", {
    withr::local_options(gmultitasking = FALSE)
    exprs <- local_vtracks()
    iv <- scattered(300, 777)
    want <- list(
        gextract(exprs, iv, iterator = iv, colnames = exprs),
        gextract(exprs, iv, iterator = 50, colnames = exprs),
        gextract(TRACKS, iv, iterator = iv),
        gseq.onehot(iv)
    )

    local_db_state()
    root <- withr::local_tempdir()
    gdb.init_examples(root)
    create_big_track()
    gdb.convert_to_indexed(file.path(root, "trackdb", "test"), convert_tracks = TRUE, remove_old_files = TRUE, verbose = FALSE, force = TRUE)
    gsetroot(file.path(root, "trackdb", "test"))
    expect_true(file.exists(file.path(root, "trackdb", "test", "seq", "genome.seq")))
    expect_true(file.exists(file.path(root, "trackdb", "test", "tracks", "ra_big.track", "track.dat")))

    exprs <- local_vtracks()
    readahead_stats()
    expect_identical(gextract(exprs, iv, iterator = iv, colnames = exprs), want[[1]])
    expect_gt(readahead_stats()[1], 0)
    expect_identical(gextract(exprs, iv, iterator = 50, colnames = exprs), want[[2]])
    expect_gt(readahead_stats()[1], 0)
    expect_identical(gextract(TRACKS, iv, iterator = iv), want[[3]])
    expect_gt(readahead_stats()[1], 0)
    expect_identical(gseq.onehot(iv), want[[4]])
    expect_gt(readahead_stats()[1], 0)

    # track.dat holds the chromosomes one after another: a scan of all of them starts at the start
    # of the file and goes on from one chromosome to the next
    gextract("ra_big", gintervals.all(), iterator = 50)
    expect_equal(readahead_stats()[1], 0)

    # the shifts of an indexed track read through one mapping of track.dat
    withr::local_options(gbuf.size = 100)
    expect_shifts_asked_together(indexed = TRUE)
})

test_that("a FASTA genome asks for nothing", {
    withr::local_options(gmultitasking = FALSE)
    iv <- scattered(50, 200)
    want <- gseq.onehot(iv)
    chroms <- gintervals.all()
    seqs <- gseq.extract(chroms)

    local_db_state()
    dir <- withr::local_tempdir()
    fa <- file.path(dir, "g.fa")
    fai <- character(0)
    offset <- 0
    con <- file(fa, "wb")
    for (i in seq_len(nrow(chroms))) {
        head <- paste0(">", chroms$chrom[i], "\n")
        lines <- substring(seqs[i], seq(1, nchar(seqs[i]), 60), pmin(seq(1, nchar(seqs[i]), 60) + 59, nchar(seqs[i])))
        body <- paste0(paste0(lines, collapse = "\n"), "\n")
        writeChar(head, con, eos = NULL)
        writeChar(body, con, eos = NULL)
        offset <- offset + nchar(head)
        fai <- c(fai, sprintf("%s\t%d\t%.0f\t60\t61", chroms$chrom[i], nchar(seqs[i]), offset))
        offset <- offset + nchar(body)
    }
    close(con)
    writeLines(fai, paste0(fa, ".fai"))
    suppressMessages(gsetroot(fa))

    readahead_stats()
    expect_identical(gseq.onehot(iv), want)
    expect_equal(readahead_stats(), c(0, 0))
})
