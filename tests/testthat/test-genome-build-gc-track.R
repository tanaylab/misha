# gdb.install_gc_track() and gdb.build_genome(gc_track = TRUE)

restore_groot_on_exit()

gc_seqs <- c(chr1 = paste0(strrep("ACGTNNgcGGATccA", 20), "G"), chr2 = strrep("ATATNNNNAT", 5))

make_gc_db <- function(format, env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    if (format == "indexed") {
        fasta <- file.path(dir, "genome.fa")
        writeLines(paste0(">", names(gc_seqs), "\n", gc_seqs), fasta)
    } else {
        fasta <- file.path(dir, paste0(names(gc_seqs), ".fasta"))
        for (i in seq_along(gc_seqs)) writeLines(c(paste0(">", names(gc_seqs)[i]), gc_seqs[[i]]), fasta[i])
    }
    root <- file.path(dir, "db")
    gdb.create(groot = root, fasta = fasta, format = format)
    root
}

gc_positions <- function(chrom) {
    which(strsplit(gc_seqs[[chrom]], "")[[1]] %in% c("G", "C", "g", "c")) - 1
}

for (format in c("per-chromosome", "indexed")) {
    test_that(sprintf("gdb.install_gc_track writes one 1 bp interval per G or C (%s)", format), {
        root <- make_gc_db(format)
        n <- gdb.install_gc_track(root)
        expect_equal(n, length(gc_positions("chr1")))
        expect_equal(gtrack.info("seq.G_or_C")$type, "sparse")
        expect_equal(file.exists(file.path(root, "tracks", "seq", "G_or_C.track", "track.idx")), format == "indexed")
        got <- gextract("seq.G_or_C", gintervals.all())
        expect_equal(got$start, gc_positions("chr1")) # chr2 has no G or C
        expect_true(all(got$chrom == "chr1"))
        expect_true(all(got$end - got$start == 1))
        expect_true(all(got$seq.G_or_C == 1))
        expect_match(gtrack.attr.get("seq.G_or_C", "description"), "GC")

        # the sum of a window is its number of G and C bases
        gvtrack.create("gc_sum", "seq.G_or_C", "sum")
        withr::defer(gvtrack.rm("gc_sum"))
        win <- gextract("gc_sum", gintervals("chr1", 0, 30), iterator = 15)
        expect_equal(win$gc_sum, c(8, 8))
    })

    test_that(sprintf("gdb.install_gc_track refuses an existing track unless overwrite (%s)", format), {
        root <- make_gc_db(format)
        gdb.install_gc_track(root, track = "gc")
        expect_error(gdb.install_gc_track(root, track = "gc"), "exist")
        expect_equal(gdb.install_gc_track(root, track = "gc", overwrite = TRUE), length(gc_positions("chr1")))
        expect_true(gtrack.exists("gc"))
        expect_match(gtrack.attr.get("gc", "created.by"), "\"gc\"")
    })

    test_that(sprintf("a failed overwrite keeps the track it would replace (%s)", format), {
        root <- make_gc_db(format)
        gdb.install_gc_track(root, track = "gc")
        before <- gextract("gc", gintervals.all())
        local_mocked_bindings(gseq.extract = function(...) stop("read failed"), .package = "misha")
        expect_error(gdb.install_gc_track(root, track = "gc", overwrite = TRUE), "read failed")
        expect_equal(gextract("gc", gintervals.all()), before)
        expect_equal(grep("^gc", gtrack.ls(), value = TRUE), "gc")
    })

    test_that(sprintf("a failed swap of the new track keeps the old one (%s)", format), {
        root <- make_gc_db(format)
        gdb.install_gc_track(root, track = "gc")
        before <- gextract("gc", gintervals.all())
        mv <- gtrack.mv
        local_mocked_bindings(gtrack.mv = function(src, dest) {
            if (grepl("_gc_[0-9]+$", src)) stop("move failed")
            mv(src, dest)
        }, .package = "misha")
        expect_error(gdb.install_gc_track(root, track = "gc", overwrite = TRUE), "move failed")
        expect_equal(gextract("gc", gintervals.all()), before)
        expect_equal(grep("^gc", gtrack.ls(), value = TRUE), "gc")
    })
}

test_that("gdb.install_gc_track reads the sequence in chunks", {
    root <- make_gc_db("indexed")
    # a chunk size that does not divide the chromosome
    n <- with_mocked_bindings(
        gdb.install_gc_track(root, track = "gc"),
        .gc_track_step = function() 7,
        .package = "misha"
    )
    expect_equal(n, length(gc_positions("chr1")))
    expect_equal(gextract("gc", gintervals.all())$start, gc_positions("chr1"))
})

test_that("gdb.build_genome(gc_track = TRUE) creates seq.G_or_C", {
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "g.fa")
    writeLines(c(">chr1", "ACGTACGTAA"), fasta)
    root <- file.path(dir, "built")
    testthat::local_mocked_bindings(
        .resolve_genome = function(name, registry = NULL) {
            list(recipe = list(source = "manual", fasta = fasta), resolved_from = "test-fixture")
        },
        .package = "misha"
    )
    suppressMessages(gdb.build_genome("fixture", path = root, sets = character(0), gc_track = TRUE, verbose = FALSE))
    expect_equal(gextract("seq.G_or_C", gintervals.all())$start, c(1, 2, 5, 6))
})

test_that("gdb.install_gc_track writes positions of 2^31 and more as 64-bit integers", {
    small <- c(0, 5, 2^31 - 2)
    expect_identical(.gc_track_records(small), as.vector(rbind(as.integer(small), 0L, as.integer(small) + 1L, 0L, 1065353216L)))
    bytes <- function(pos) writeBin(.gc_track_records(pos), raw(), size = 4L, endian = "little")
    int64 <- function(x) {
        out <- raw(8)
        for (i in 1:8) {
            out[i] <- as.raw(x %% 256)
            x <- x %/% 256
        }
        out
    }
    one <- as.raw(c(0x00, 0x00, 0x80, 0x3f))
    for (pos in c(2^31 - 2, 2^31 - 1, 2^31, 2^32 - 1, 2^32 + 7, 3e9 + 11, 2^40 + 3)) {
        expect_identical(bytes(pos), c(int64(pos), int64(pos + 1), one))
    }
    expect_identical(bytes(c(2^31, 5)), c(bytes(2^31), bytes(5)))
})
