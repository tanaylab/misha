create_isolated_test_db()

# Local test helper: read a FASTA file into a named list of sequences
read_fasta <- function(fasta_path) {
    lines <- readLines(fasta_path)
    header_idx <- which(startsWith(lines, ">"))
    chrom_names <- sub("^>\\s*", "", sub("\\s.*", "", lines[header_idx]))
    result <- vector("list", length(chrom_names))
    names(result) <- chrom_names
    for (i in seq_along(header_idx)) {
        start <- header_idx[i] + 1L
        end <- if (i < length(header_idx)) header_idx[i + 1L] - 1L else length(lines)
        result[[i]] <- if (start > end) "" else paste0(lines[start:end], collapse = "")
    }
    result
}

test_that("ggenome.implant replaces intervals with literal sequences", {
    local_db_state()

    # Create a simple reference FASTA
    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
    })

    cat(">chrA\nACGTACGTAC\n>chrB\nTTTTAAAA\n", file = ref_fasta)

    intervals <- data.frame(
        chrom = "chrA",
        start = 2,
        end = 6
    )
    donor <- "NNNN"

    result <- ggenome.implant(
        intervals, donor, out_fasta,
        genome_fasta = ref_fasta,
        create_trackdb = FALSE,
        overwrite = TRUE
    )

    expect_equal(result, out_fasta)

    # chrA: positions 0-9 = A C G T A C G T A C
    # Replace [2,6) = positions 2,3,4,5 with NNNN: A C N N N N G T A C
    seqs <- read_fasta(out_fasta)
    expect_equal(seqs[["chrA"]], "ACNNNNGTAC")
    expect_equal(seqs[["chrB"]], "TTTTAAAA")
})

test_that("ggenome.implant takes a donor with a byte >= 128", {
    local_db_state()
    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer(unlink(c(ref_fasta, out_fasta, paste0(out_fasta, ".fai"))))
    cat(">chrA\nACGTACGTAC\n", file = ref_fasta)

    donor <- rawToChar(as.raw(c(0x61, 0xe9, 0x63, 0x67)))
    ggenome.implant(data.frame(chrom = "chrA", start = 2, end = 6), donor, out_fasta,
        genome_fasta = ref_fasta, create_trackdb = FALSE, overwrite = TRUE
    )
    out <- readBin(out_fasta, "raw", file.size(out_fasta))
    expect_equal(out, charToRaw(paste0(">chrA\nAC", rawToChar(as.raw(c(0x41, 0xe9, 0x43, 0x47))), "GTAC\n")))
})

test_that("ggenome.implant handles multiple perturbations on same chromosome", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
    })

    # 20 bases: AAAAABBBBBCCCCCDDDD
    cat(">chr1\nAAAAACCCCCGGGGGTTTTT\n", file = ref_fasta)

    intervals <- data.frame(
        chrom = c("chr1", "chr1"),
        start = c(0, 10),
        end = c(5, 15)
    )
    donors <- c("XXXXX", "YYYYY")

    ggenome.implant(
        intervals, donors, out_fasta,
        genome_fasta = ref_fasta,
        create_trackdb = FALSE,
        overwrite = TRUE
    )

    seqs <- read_fasta(out_fasta)
    # Original: AAAAACCCCCGGGGGTTTT
    # Replace [0,5) with XXXXX and [10,15) with YYYYY
    expect_equal(seqs[["chr1"]], "XXXXXCCCCCYYYYYTTTTT")
})

test_that("ggenome.implant creates .fai index", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
    })

    cat(">chrA\nACGTACGT\n>chrB\nTTTT\n", file = ref_fasta)

    intervals <- data.frame(chrom = "chrA", start = 0, end = 4)
    donor <- "NNNN"

    ggenome.implant(
        intervals, donor, out_fasta,
        genome_fasta = ref_fasta,
        create_trackdb = FALSE,
        overwrite = TRUE
    )

    fai_path <- paste0(out_fasta, ".fai")
    expect_true(file.exists(fai_path))

    fai <- read.delim(fai_path, header = FALSE, sep = "\t")
    expect_equal(nrow(fai), 2)
    expect_equal(fai$V1, c("chrA", "chrB"))
    # chrA has 8 bases, chrB has 4 bases
    expect_equal(fai$V2, c(8, 4))
})

test_that("ggenome.implant creates trackdb when requested", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    trackdb_dir <- tempfile()
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
        unlink(trackdb_dir, recursive = TRUE)
    })

    cat(">chrA\nACGTACGT\n", file = ref_fasta)

    intervals <- data.frame(chrom = "chrA", start = 0, end = 4)
    donor <- "TTTT"

    ggenome.implant(
        intervals, donor, out_fasta,
        genome_fasta = ref_fasta,
        create_trackdb = TRUE,
        trackdb_path = trackdb_dir,
        overwrite = TRUE
    )

    expect_true(dir.exists(trackdb_dir))
    expect_true(file.exists(file.path(trackdb_dir, "chrom_sizes.txt")))
})

test_that("ggenome.implant refuses a trackdb_path that holds the output file", {
    local_db_state()

    work <- withr::local_tempdir()
    ref_fasta <- file.path(work, "ref.fa")
    cat(">chrA\nACGTACGT\n", file = ref_fasta)
    writeLines("data", file.path(work, "precious"))
    dir.create(file.path(work, "sub"))
    intervals <- data.frame(chrom = "chrA", start = 0, end = 4)

    # the output's directory, or one above it, would be removed with the output and all else there
    for (out in c(file.path(work, "out.fa"), file.path(work, "sub", "out.fa"))) {
        expect_error(
            ggenome.implant(intervals, "TTTT", out,
                genome_fasta = ref_fasta, create_trackdb = TRUE, trackdb_path = work, overwrite = TRUE
            ),
            "holds the output file"
        )
        expect_false(file.exists(out))
    }
    expect_equal(readLines(file.path(work, "precious")), "data")
    expect_true(file.exists(ref_fasta))
})

test_that("ggenome.implant errors on donor/interval length mismatch", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
    })

    cat(">chrA\nACGTACGT\n", file = ref_fasta)

    intervals <- data.frame(chrom = "chrA", start = 0, end = 4)
    donor <- "NN" # 2 bases, but interval is 4 bases wide

    expect_error(
        ggenome.implant(
            intervals, donor, out_fasta,
            genome_fasta = ref_fasta,
            create_trackdb = FALSE
        ),
        "does not match interval width"
    )
})

test_that("ggenome.implant errors on wrong number of donor sequences", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
    })

    cat(">chrA\nACGTACGT\n", file = ref_fasta)

    intervals <- data.frame(
        chrom = c("chrA", "chrA"),
        start = c(0, 4),
        end = c(2, 6)
    )
    donor <- "NN" # only 1 donor for 2 intervals

    expect_error(
        ggenome.implant(
            intervals, donor, out_fasta,
            genome_fasta = ref_fasta,
            create_trackdb = FALSE
        ),
        "must equal number of rows"
    )
})

test_that("ggenome.implant errors on missing chromosome", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
    })

    cat(">chrA\nACGTACGT\n", file = ref_fasta)

    intervals <- data.frame(chrom = "chrZ", start = 0, end = 4)
    donor <- "NNNN"

    expect_error(
        ggenome.implant(
            intervals, donor, out_fasta,
            genome_fasta = ref_fasta,
            create_trackdb = FALSE
        ),
        "not found in reference"
    )
})

test_that("ggenome.implant errors on out-of-bounds intervals", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
    })

    cat(">chrA\nACGT\n", file = ref_fasta)

    intervals <- data.frame(chrom = "chrA", start = 2, end = 10)
    donor <- "NNNNNNNN"

    expect_error(
        ggenome.implant(
            intervals, donor, out_fasta,
            genome_fasta = ref_fasta,
            create_trackdb = FALSE
        ),
        "out of bounds"
    )
})

test_that("ggenome.implant preserves chromosome order", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
    })

    # Intentional order: chrB before chrA
    cat(">chrB\nTTTT\n>chrA\nAAAA\n>chrC\nGGGG\n", file = ref_fasta)

    intervals <- data.frame(chrom = "chrA", start = 0, end = 2)
    donor <- "CC"

    ggenome.implant(
        intervals, donor, out_fasta,
        genome_fasta = ref_fasta,
        create_trackdb = FALSE,
        overwrite = TRUE
    )

    seqs <- read_fasta(out_fasta)
    expect_equal(names(seqs), c("chrB", "chrA", "chrC"))
    expect_equal(seqs[["chrB"]], "TTTT")
    expect_equal(seqs[["chrA"]], "CCAA")
    expect_equal(seqs[["chrC"]], "GGGG")
})

test_that("ggenome.implant respects line_width", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
    })

    cat(">chrA\nACGTACGTACGT\n", file = ref_fasta)

    intervals <- data.frame(chrom = "chrA", start = 0, end = 4)
    donor <- "NNNN"

    ggenome.implant(
        intervals, donor, out_fasta,
        genome_fasta = ref_fasta,
        create_trackdb = FALSE,
        line_width = 5L,
        overwrite = TRUE
    )

    lines <- readLines(out_fasta)
    expect_equal(lines, c(">chrA", "NNNNA", "CGTAC", "GT"))
})

test_that("ggenome.implant with donor from misha database", {
    local_db_state()

    # Create a reference FASTA and a donor FASTA
    ref_fasta <- tempfile(fileext = ".fa")
    donor_fasta <- tempfile(fileext = ".fa")
    donor_db <- tempfile()
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(donor_fasta)
        unlink(donor_db, recursive = TRUE)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
    })

    cat(">chrA\nAAAAAAAA\n>chrB\nCCCCCCCC\n", file = ref_fasta)
    cat(">chrA\nGGGGGGGG\n>chrB\nTTTTTTTT\n", file = donor_fasta)

    # Create a misha database from the donor FASTA
    suppressMessages(gdb.create(groot = donor_db, fasta = donor_fasta, verbose = FALSE))

    intervals <- data.frame(
        chrom = c("chrA", "chrB"),
        start = c(2, 0),
        end = c(6, 4)
    )

    ggenome.implant(
        intervals,
        donor = donor_db,
        output = out_fasta,
        genome_fasta = ref_fasta,
        create_trackdb = FALSE,
        overwrite = TRUE
    )

    seqs <- read_fasta(out_fasta)
    # chrA: AA + GGGG + AA = AAGGGGAA
    expect_equal(seqs[["chrA"]], "AAGGGGAA")
    # chrB: TTTT + CCCC = TTTTCCCC
    expect_equal(seqs[["chrB"]], "TTTTCCCC")
})

test_that("ggenome.transplant works as sugar for implant", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    donor_fasta <- tempfile(fileext = ".fa")
    donor_db <- tempfile()
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(donor_fasta)
        unlink(donor_db, recursive = TRUE)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
    })

    cat(">chrA\nAAAAAAAA\n", file = ref_fasta)
    cat(">chrA\nGGGGGGGG\n", file = donor_fasta)

    suppressMessages(gdb.create(groot = donor_db, fasta = donor_fasta, verbose = FALSE))

    intervals <- data.frame(chrom = "chrA", start = 0, end = 4)

    ggenome.transplant(
        intervals,
        source_genome = donor_db,
        target_genome = ref_fasta,
        output = out_fasta,
        create_trackdb = FALSE,
        overwrite = TRUE
    )

    seqs <- read_fasta(out_fasta)
    expect_equal(seqs[["chrA"]], "GGGGAAAA")
})

test_that("the strand of the intervals applies to a donor database, not to literal sequences", {
    local_db_state()
    dir <- withr::local_tempdir()
    ref_fasta <- file.path(dir, "ref.fa")
    donor_fasta <- file.path(dir, "donor.fa")
    donor_db <- file.path(dir, "donor")
    cat(">chrA\nAAAAAAAAAAAA\n", file = ref_fasta)
    cat(">chrA\nACCTGGGTCATC\n", file = donor_fasta)
    suppressMessages(gdb.create(groot = donor_db, fasta = donor_fasta, verbose = FALSE))
    intervals <- data.frame(chrom = "chrA", start = c(0, 4, 8), end = c(4, 8, 12))
    stranded <- cbind(intervals, strand = c(1, -1, 0))

    implant <- function(intervals, donor, fun = ggenome.implant, ...) {
        out <- file.path(dir, "out.fa")
        fun(intervals, donor, output = out, create_trackdb = FALSE, overwrite = TRUE, ...)
        read_fasta(out)[["chrA"]]
    }
    expect_equal(implant(intervals, donor_db, genome_fasta = ref_fasta), "ACCTGGGTCATC")
    # GGGT of the row with strand -1 is implanted as ACCC
    expect_equal(implant(stranded, donor_db, genome_fasta = ref_fasta), "ACCTACCCCATC")
    expect_equal(implant(stranded, donor_db, ggenome.transplant, target_genome = ref_fasta), "ACCTACCCCATC")
    expect_equal(implant(stranded, c("ACCT", "GGGT", "CATC"), genome_fasta = ref_fasta), "ACCTGGGTCATC")
})

test_that("ggenome.implant overwrite guard works", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
    })

    cat(">chrA\nACGT\n", file = ref_fasta)
    writeLines("placeholder", out_fasta)

    intervals <- data.frame(chrom = "chrA", start = 0, end = 2)
    donor <- "NN"

    expect_error(
        ggenome.implant(
            intervals, donor, out_fasta,
            genome_fasta = ref_fasta,
            create_trackdb = FALSE
        ),
        "already exists"
    )

    # With overwrite = TRUE it should work
    expect_no_error(
        ggenome.implant(
            intervals, donor, out_fasta,
            genome_fasta = ref_fasta,
            create_trackdb = FALSE,
            overwrite = TRUE
        )
    )
})

test_that("ggenome.implant fails fast on pre-existing trackdb without writing output", {
    local_db_state()

    ref_fasta <- tempfile(fileext = ".fa")
    out_fasta <- tempfile(fileext = ".fa")
    trackdb_dir <- tempfile()
    dir.create(trackdb_dir)
    withr::defer({
        unlink(ref_fasta)
        unlink(out_fasta)
        unlink(paste0(out_fasta, ".fai"))
        unlink(trackdb_dir, recursive = TRUE)
    })

    cat(">chrA\nACGT\n", file = ref_fasta)
    intervals <- data.frame(chrom = "chrA", start = 0, end = 2)
    donor <- "NN"

    # trackdb_dir already exists and overwrite = FALSE -> must error, and the
    # error must come *before* the output FASTA is written (fail fast).
    expect_error(
        ggenome.implant(
            intervals, donor, out_fasta,
            genome_fasta = ref_fasta,
            create_trackdb = TRUE,
            trackdb_path = trackdb_dir
        ),
        "Trackdb directory already exists"
    )
    expect_false(file.exists(out_fasta))
})

test_that("ggenome.implant refuses an output that is a file it reads", {
    local_db_state()

    dir <- withr::local_tempdir()
    ref <- file.path(dir, "ref.fa")
    donor_db <- file.path(dir, "donor")
    cat(">chrA\nACGTACGTAC\n", file = ref)
    writeLines("chrA\t10\t6\t10\t11", paste0(ref, ".fai"))
    suppressMessages(gdb.create(donor_db, fasta = ref, verbose = FALSE))
    intervals <- data.frame(chrom = "chrA", start = 2, end = 6)
    before <- readLines(ref)

    link <- file.path(dir, "link.fa")
    file.symlink(ref, link)
    hard <- file.path(dir, "hard.fa")
    file.link(ref, hard)
    for (out in c(ref, link, hard, file.path(dir, ".", "ref.fa"), paste0(ref, ".fai"))) {
        expect_error(
            ggenome.implant(intervals, "TTTT", out, genome_fasta = ref, create_trackdb = FALSE, overwrite = TRUE),
            "which the call reads"
        )
        expect_identical(readLines(ref), before)
    }
    # the donor as a FASTA
    expect_error(
        ggenome.transplant(intervals, source_genome = ref, target_genome = ref, output = ref, create_trackdb = FALSE, overwrite = TRUE),
        "which the call reads"
    )
    # a file of the current database
    gdb.init(donor_db)
    expect_error(
        ggenome.implant(intervals, "TTTT", file.path(donor_db, "seq", "genome.seq"),
            genome_fasta = ref, create_trackdb = FALSE, overwrite = TRUE
        ),
        "a file of the current database"
    )
    expect_identical(readLines(ref), before)
})

# the files of a directory, without what a trackdb replaced before (removed in the background)
left_behind <- function(dir) {
    files <- list.files(dir, all.files = TRUE, no.. = TRUE)
    files[!startsWith(files, ".trash.")]
}

test_that("a failed ggenome.implant leaves the output and the trackdb as they were", {
    local_db_state()

    dir <- withr::local_tempdir()
    ref <- file.path(dir, "ref.fa")
    cat(">chrA\nACGTACGTAC\n", file = ref)
    out <- file.path(dir, "out.fa")
    intervals <- data.frame(chrom = "chrA", start = 2, end = 6)

    ggenome.implant(intervals, "TTTT", out, genome_fasta = ref, create_trackdb = TRUE, trackdb_path = file.path(dir, "tdb"))
    good <- readLines(out)
    good_fai <- readLines(paste0(out, ".fai"))
    sizes <- readLines(file.path(dir, "tdb", "chrom_sizes.txt"))
    Sys.chmod(out, "0640", use_umask = FALSE)

    for (bad in list(data.frame(chrom = "chrZ", start = 0, end = 4), data.frame(chrom = "chrA", start = 8, end = 12))) {
        expect_error(
            ggenome.implant(bad, "TTTT", out, genome_fasta = ref, create_trackdb = TRUE, trackdb_path = file.path(dir, "tdb"), overwrite = TRUE),
            "not found in reference|out of bounds"
        )
        expect_identical(readLines(out), good)
        expect_identical(readLines(paste0(out, ".fai")), good_fai)
        expect_identical(readLines(file.path(dir, "tdb", "chrom_sizes.txt")), sizes)
        # nothing of the failed call is left behind
        expect_setequal(left_behind(dir), c("ref.fa", "out.fa", "out.fa.fai", "tdb"))
    }

    # a second edit replaces both, and the output keeps its permission bits
    ggenome.implant(data.frame(chrom = "chrA", start = 0, end = 4), "GGGG", out,
        genome_fasta = ref, create_trackdb = TRUE, trackdb_path = file.path(dir, "tdb"), overwrite = TRUE
    )
    expect_identical(read_fasta(out)[["chrA"]], "GGGGACGTAC")
    expect_identical(file.mode(out), as.octmode("640"))
    expect_setequal(left_behind(dir), c("ref.fa", "out.fa", "out.fa.fai", "tdb"))
    gdb.init(file.path(dir, "tdb"))
    expect_identical(gseq.extract(data.frame(chrom = "chrA", start = 0, end = 4)), "GGGG")
})

test_that("ggenome.implant stops on a failed write", {
    local_db_state()
    skip_on_os("windows")
    skip_if_not(file.exists("/dev/full"), "no /dev/full")

    dir <- withr::local_tempdir()
    ref <- file.path(dir, "ref.fa")
    cat(">chrA\nACGTACGTAC\n", file = ref)
    intervals <- data.frame(chrom = "chrA", start = 2, end = 6)

    out <- file.path(dir, "out.fa")
    file.symlink("/dev/full", out)
    expect_error(
        ggenome.implant(intervals, "TTTT", out, genome_fasta = ref, create_trackdb = FALSE, overwrite = TRUE),
        "^Failed to write /dev/full: No space left on device$"
    )

    out2 <- file.path(dir, "out2.fa")
    file.symlink("/dev/full", paste0(out2, ".fai"))
    expect_error(
        ggenome.implant(intervals, "TTTT", out2, genome_fasta = ref, create_trackdb = FALSE, overwrite = TRUE),
        "^Failed to write /dev/full: No space left on device$"
    )
    expect_false(file.exists(out2))
})

test_that("ggenome.implant refuses a FASTA record without a name", {
    local_db_state()

    dir <- withr::local_tempdir()
    out <- file.path(dir, "out.fa")
    intervals <- data.frame(chrom = "chr2", start = 0, end = 2)
    for (text in list(
        ">  \nAAAACCCC\n>chr2\nGGGGTTTT\n", # a header without a name
        "AAAACCCC\n>chr2\nGGGGTTTT\n" # bases before the first record
    )) {
        ref <- file.path(dir, "ref.fa")
        cat(text, file = ref)
        unlink(out)
        expect_error(
            ggenome.implant(intervals, "TT", out, genome_fasta = ref, create_trackdb = FALSE, overwrite = TRUE),
            "has no name|bases before its first record"
        )
        expect_false(file.exists(out))
    }
    # a header with blanks before the name, and a description after it, keeps the name
    cat("> chr1 the first\nAAAACCCC\n", file = file.path(dir, "ref.fa"))
    ggenome.implant(data.frame(chrom = "chr1", start = 0, end = 2), "TT", out,
        genome_fasta = file.path(dir, "ref.fa"), create_trackdb = FALSE, overwrite = TRUE
    )
    expect_identical(read_fasta(out), list(chr1 = "TTAACCCC"))
})
