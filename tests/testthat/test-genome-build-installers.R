# Helper: build a tiny in-memory groot with two contigs.

# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

make_test_groot <- function() {
    groot <- tempfile()
    dir.create(groot)
    dir.create(file.path(groot, "tracks"))
    dir.create(file.path(groot, "seq"))
    # Minimal chrom_sizes
    writeLines(c("chr1\t1000", "chr2\t1000"), file.path(groot, "chrom_sizes.txt"))
    # Empty .seq files (tests that don't touch sequence won't notice)
    file.create(file.path(groot, "seq", "chr1.seq"))
    file.create(file.path(groot, "seq", "chr2.seq"))
    groot
}

test_that(".save_intervals filters to ALLGENOME and writes the set", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    df <- data.frame(
        chrom = c("chr1", "chr1", "chrX"),
        start = c(0L, 100L, 0L),
        end = c(50L, 150L, 50L),
        stringsAsFactors = FALSE
    )
    .save_intervals("foo", df, overwrite = FALSE, verbose = FALSE)
    expect_true(gintervals.exists("foo"))
    expect_equal(nrow(gintervals.load("foo")), 2L)
})

test_that(".save_intervals errors on existing set when overwrite=FALSE", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    df <- data.frame(chrom = "chr1", start = 0L, end = 50L, stringsAsFactors = FALSE)
    .save_intervals("foo", df, overwrite = FALSE, verbose = FALSE)
    expect_error(
        .save_intervals("foo", df, overwrite = FALSE, verbose = FALSE),
        "already exists"
    )
})

test_that(".save_intervals overwrites when overwrite=TRUE", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    df1 <- data.frame(chrom = "chr1", start = 0L, end = 50L, stringsAsFactors = FALSE)
    df2 <- data.frame(
        chrom = "chr1",
        start = c(0L, 200L),
        end = c(50L, 300L),
        stringsAsFactors = FALSE
    )
    .save_intervals("foo", df1, overwrite = FALSE, verbose = FALSE)
    .save_intervals("foo", df2, overwrite = TRUE, verbose = FALSE)
    expect_equal(nrow(gintervals.load("foo")), 2L)
})

test_that(".save_intervals skips empty frame with message", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    df <- data.frame(
        chrom = character(0),
        start = integer(0),
        end = integer(0),
        stringsAsFactors = FALSE
    )
    expect_message(
        .save_intervals("empty", df, overwrite = FALSE, verbose = TRUE),
        "0 rows"
    )
    expect_false(gintervals.exists("empty"))
})

test_that(".install_rmsk_set produces combined + per-class subsets", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    df <- data.frame(
        chrom = c("chr1", "chr1", "chr1", "chr1", "chr1"),
        start = c(0L, 100L, 200L, 300L, 400L),
        end = c(50L, 150L, 250L, 350L, 450L),
        strand = c(1L, -1L, 1L, 1L, -1L),
        name = c("MIR", "L1", "Alu", "Charlie", "Repeat?"),
        class = c("SINE", "LINE", "SINE", "DNA", "DNA?"),
        family = c("MIR", "L1", "Alu", "hAT-Charlie", NA),
        stringsAsFactors = FALSE
    )
    .install_rmsk_set(df, prefix = "", overwrite = FALSE, verbose = FALSE)
    expect_true(gintervals.exists("rmsk"))
    expect_true(gintervals.exists("rmsk_sine"))
    expect_true(gintervals.exists("rmsk_line"))
    expect_true(gintervals.exists("rmsk_dna"))
    expect_true(gintervals.exists("rmsk_dna_qmark"))
    expect_equal(nrow(gintervals.load("rmsk")), 5L)
    expect_equal(nrow(gintervals.load("rmsk_sine")), 2L)
    expect_equal(nrow(gintervals.load("rmsk_dna_qmark")), 1L)
})

test_that("overwrite = TRUE removes the rmsk_<class> sets of classes the new file does not have", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    rmsk <- function(classes) {
        n <- length(classes)
        data.frame(
            chrom = rep("chr1", n), start = 100 * seq_len(n), end = 100 * seq_len(n) + 50, strand = rep(1L, n),
            name = rep("x", n), class = classes, family = rep("f", n), stringsAsFactors = FALSE
        )
    }
    for (prefix in c("", "hg.x.")) {
        name <- function(set) paste0(prefix, set)
        installed <- function() sort(grep(paste0("^", prefix, "rmsk"), gintervals.ls(), value = TRUE))
        install <- function(classes, overwrite = TRUE) {
            .install_rmsk_set(rmsk(classes), prefix = prefix, overwrite = overwrite, verbose = FALSE)
        }
        install(c("SINE", "LINE", "DNA?"))
        # a user's sets: the class is not the one in the name, or there is none
        gintervals.save(name("rmsk_mine"), gintervals.load(name("rmsk_line")))
        gintervals.save(name("rmsk_ltr"), gintervals("chr1", 0, 10))
        own <- name(c("rmsk_ltr", "rmsk_mine"))
        before <- installed()

        expect_error(install("SINE", overwrite = FALSE), "already exists")
        expect_equal(installed(), before)

        # in a session that has just opened the database
        gdb.init(groot, rescan = TRUE)
        expect_setequal(gintervals.ls(db = groot), gintervals.ls())
        install(c("SINE", "Satellite"))
        expect_equal(installed(), sort(c(name(c("rmsk", "rmsk_sine", "rmsk_satellite")), own)))

        install(character(0))
        expect_equal(installed(), sort(own))
    }
})

test_that(".install_rmsk_set respects prefix", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    # Dotted prefix = misha namespace hierarchy; pre-create the subdirectory.
    dir.create(file.path(groot, "tracks", "intervs"), showWarnings = FALSE)
    dir.create(file.path(groot, "tracks", "intervs", "global"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)
    df <- data.frame(
        chrom = "chr1", start = 0L, end = 50L, strand = 1L,
        name = "x", class = "SINE", family = "MIR",
        stringsAsFactors = FALSE
    )
    .install_rmsk_set(df, prefix = "intervs.global.", overwrite = FALSE, verbose = FALSE)
    expect_true(gintervals.exists("intervs.global.rmsk"))
    expect_true(gintervals.exists("intervs.global.rmsk_sine"))
})

test_that(".install_cgi_set saves cgi (not cpgIsland)", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    df <- data.frame(
        chrom = "chr1", start = 100L, end = 200L,
        name = "cgi-1", length = 100L, cpgNum = 10L,
        perCpg = 0.5, perGc = 0.6, obsExp = 0.7,
        stringsAsFactors = FALSE
    )
    .install_cgi_set(df, prefix = "", overwrite = FALSE, verbose = FALSE)
    expect_true(gintervals.exists("cgi"))
    expect_false(gintervals.exists("cpgIsland"))
})

test_that(".install_cytoband_set saves cytoband", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    df <- data.frame(
        chrom = "chr1", start = 0L, end = 1000L,
        name = "p1", stain = "gneg",
        stringsAsFactors = FALSE
    )
    .install_cytoband_set(df, prefix = "", overwrite = FALSE, verbose = FALSE)
    expect_true(gintervals.exists("cytoband"))
})

test_that(".install_genes_set with default gene_sets produces tss/exons/utr3/utr5", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    # gintervals.import_genes needs <groot>/downloads.
    dir.create(file.path(groot, "downloads"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)

    # Minimal 12-col genePred: name chrom strand txStart txEnd cdsStart cdsEnd
    #                          exonCount exonStarts exonEnds score name2
    gp <- tempfile(fileext = ".genePred")
    writeLines(c(
        "tx1\tchr1\t+\t100\t500\t150\t450\t1\t100,\t500,\t0\tgene1"
    ), gp)

    .install_genes_set(
        list(file = gp, format = "genepred"),
        prefix = "",
        gene_sets = c(tss = "tss", exons = "exons", utr3 = "utr3", utr5 = "utr5"),
        overwrite = FALSE, verbose = FALSE
    )
    expect_true(gintervals.exists("tss"))
    expect_true(gintervals.exists("exons"))
    expect_true(gintervals.exists("utr3"))
    expect_true(gintervals.exists("utr5"))

    tss <- gintervals.load("tss")
    expect_true(all(c("name", "geneName") %in% colnames(tss)))
    expect_equal(tss$name, "tx1")
    expect_equal(tss$geneName, "gene1")
})

test_that(".install_genes_set tolerates empty gene names and duplicate ids", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    dir.create(file.path(groot, "downloads"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)

    gp <- tempfile(fileext = ".genePred")
    # 15-col extended genePred (as gff3ToGenePred / gtfToGenePred emit): cols
    # 13-15 are cdsStartStat/cdsEndStat/exonFrames. Row 1 has an empty name2
    # (col 12) - a real source-without-symbol case, and unlike a 12-col trailing
    # empty it survives strsplit because cols 13-15 follow. Rows 2-3 share the
    # transcript id "dup" to exercise the sidecar dedup.
    writeLines(c(
        "txEmpty\tchr1\t+\t100\t200\t150\t190\t1\t100,\t200,\t0\t\tcmpl\tcmpl\t0,",
        "dup\tchr1\t+\t300\t400\t320\t380\t1\t300,\t400,\t0\tGeneD\tcmpl\tcmpl\t0,",
        "dup\tchr1\t-\t500\t600\t520\t580\t1\t500,\t600,\t0\tGeneD\tcmpl\tcmpl\t0,"
    ), gp)

    expect_silent(
        .install_genes_set(
            list(file = gp, format = "genepred"),
            prefix = "",
            gene_sets = c(tss = "tss", exons = "exons", utr3 = "utr3", utr5 = "utr5"),
            overwrite = FALSE, verbose = FALSE
        )
    )
    tss <- gintervals.load("tss")
    expect_true("geneName" %in% colnames(tss))
    # The empty-name2 transcript installs with a blank geneName, not dropped.
    expect_true(any(tss$geneName == ""))
})

test_that(".install_genes_set concatenates symbols for overlapping TSS", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    dir.create(file.path(groot, "downloads"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)

    gp <- tempfile(fileext = ".genePred")
    # Two +-strand transcripts sharing txStart = 100 -> identical 1bp TSS, which
    # the importer unifies; their distinct symbols concatenate with ";".
    writeLines(c(
        "txA\tchr1\t+\t100\t500\t150\t450\t1\t100,\t500,\t0\tGeneA",
        "txB\tchr1\t+\t100\t600\t150\t550\t1\t100,\t600,\t0\tGeneB"
    ), gp)

    .install_genes_set(
        list(file = gp, format = "genepred"),
        prefix = "",
        gene_sets = c(tss = "tss", exons = "exons", utr3 = "utr3", utr5 = "utr5"),
        overwrite = FALSE, verbose = FALSE
    )
    tss <- gintervals.load("tss")
    # Both TSS share start 100 -> one unified interval with both symbols.
    expect_equal(nrow(tss), 1L)
    expect_true(grepl("GeneA", tss$geneName) && grepl("GeneB", tss$geneName))
    expect_match(tss$geneName, ";", fixed = TRUE)
})

test_that(".install_genes_set drops genePred rows whose chrom didn't translate to a groot contig", {
    # Real-world bison case: the genes GTF carries an MT transcript whose
    # refseq accession (NC_012346.1) lives in the chromAlias but the groot
    # has no MT contig, so canonical for that alias row resolves to "".
    # rev_idx then maps NC_012346.1 -> "" (empty string), and the writer
    # would emit a line with an empty CHROM field. The C++ importer rejects
    # that as "invalid file format". Translator should drop the row.
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    dir.create(file.path(groot, "downloads"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)

    gp <- tempfile(fileext = ".genePred")
    # All-single-exon input also covers the fread colClasses guard that
    # keeps cols 9/10 as character (otherwise the trailing comma in
    # "100," would get stripped during read).
    writeLines(c(
        "tx1\tchr1\t+\t100\t500\t150\t450\t1\t100,\t500,\t0\tgene1",
        "tx2\tNC_012346.1\t+\t10\t90\t10\t90\t1\t10,\t90,\t0\tMTgene"
    ), gp)

    translator <- function(rows, chrom_col) {
        # Mimic rev_idx-style lookup: row 1 stays, row 2 -> "" because the
        # alias row's canonical was unset by the 3-pass resolution.
        rows[[chrom_col]] <- ifelse(rows[[chrom_col]] == "chr1", "chr1", "")
        rows
    }

    .install_genes_set(
        list(file = gp, format = "genepred", translate = translator),
        prefix = "",
        gene_sets = c(tss = "tss", exons = "exons", utr3 = "utr3", utr5 = "utr5"),
        overwrite = FALSE, verbose = FALSE
    )
    # The MT row was dropped; chr1 row installed cleanly (no error).
    expect_true(gintervals.exists("tss"))
})

test_that(".install_genes_set with NA in gene_sets skips that role", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    dir.create(file.path(groot, "downloads"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)

    gp <- tempfile(fileext = ".genePred")
    writeLines(c(
        "tx1\tchr1\t+\t100\t500\t150\t450\t1\t100,\t500,\t0\tgene1"
    ), gp)

    .install_genes_set(
        list(file = gp, format = "genepred"),
        prefix = "",
        gene_sets = c(tss = "tss", exons = "exon", utr3 = NA, utr5 = NA),
        overwrite = FALSE, verbose = FALSE
    )
    expect_true(gintervals.exists("tss"))
    expect_true(gintervals.exists("exon")) # renamed
    expect_false(gintervals.exists("exons")) # not present
    expect_false(gintervals.exists("utr3"))
    expect_false(gintervals.exists("utr5"))
})

test_that(".install_genes_set tolerates GFF3 records that fail conversion (NCBI Ig case)", {
    # NCBI's RefSeq human GFF carries a handful of immunoglobulin V/D/J
    # records whose CDS coords extend beyond their parent exon. Without
    # -warnAndContinue the whole ~70k-row conversion aborts on the first
    # such record, leaving only the mitochondrial subset (which converts
    # before the loop reaches the Ig loci).
    converter <- tryCatch(.gff3_to_genepred_resolve_or_install(),
        error = function(e) NULL
    )
    skip_if(is.null(converter), "gff3ToGenePred binary not available")

    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    dir.create(file.path(groot, "downloads"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)

    gff <- tempfile(fileext = ".gff3")
    writeLines(c(
        "##gff-version 3",
        # Good gene: CDS sits inside exons.
        "chr1\tsrc\tgene\t101\t500\t.\t+\t.\tID=g1;Name=GOOD",
        "chr1\tsrc\tmRNA\t101\t500\t.\t+\t.\tID=m1;Parent=g1;Name=GOOD-tx",
        "chr1\tsrc\texon\t101\t500\t.\t+\t.\tID=e1;Parent=m1",
        "chr1\tsrc\tCDS\t151\t450\t.\t+\t0\tID=c1;Parent=m1",
        # Bad gene: CDS extends beyond exon (Ig-style annotation).
        "chr1\tsrc\tgene\t600\t900\t.\t+\t.\tID=g2;Name=BAD",
        "chr1\tsrc\tmRNA\t600\t900\t.\t+\t.\tID=m2;Parent=g2;Name=BAD-tx",
        "chr1\tsrc\texon\t600\t700\t.\t+\t.\tID=e2;Parent=m2",
        "chr1\tsrc\tCDS\t750\t850\t.\t+\t0\tID=c2;Parent=m2"
    ), gff)

    .install_genes_set(
        list(file = gff, format = "gff3"),
        prefix = "",
        gene_sets = c(tss = "tss", exons = "exons", utr3 = "utr3", utr5 = "utr5"),
        overwrite = FALSE, verbose = FALSE
    )
    # GOOD record converts; BAD is skipped with a warning.
    expect_true(gintervals.exists("tss"))
    expect_equal(nrow(gintervals.load("tss")), 1L)
})

test_that(".install_genes_set creates intermediate dirs for dotted prefix", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    dir.create(file.path(groot, "downloads"), showWarnings = FALSE)
    gdb.init(groot, rescan = TRUE)

    gp <- tempfile(fileext = ".genePred")
    writeLines(c(
        "tx1\tchr1\t+\t100\t500\t150\t450\t1\t100,\t500,\t0\tgene1"
    ), gp)

    .install_genes_set(
        list(file = gp, format = "genepred"),
        prefix = "intervs.global.",
        gene_sets = c(tss = "tss", exons = "exon", utr3 = NA, utr5 = NA),
        overwrite = FALSE, verbose = FALSE
    )
    expect_true(file.exists(file.path(.misha$GROOT, "tracks/intervs/global/tss.interv")))
    expect_true(file.exists(file.path(.misha$GROOT, "tracks/intervs/global/exon.interv")))
})

test_that(".save_intervals with overwrite = TRUE keeps the old set when saving the new one fails", {
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    gdb.init(groot, rescan = TRUE)
    old <- data.frame(chrom = "chr1", start = c(0, 100), end = c(50, 150))
    .save_intervals("foo", old, verbose = FALSE)
    gintervals.attr.set("foo", "note", "of the old set")
    local({
        local_mocked_bindings(.gintervals.save_file = function(...) stop("disk full"), .package = "misha")
        expect_error(.save_intervals("foo", old[1, ], overwrite = TRUE, verbose = FALSE), "disk full")
    })
    expect_equal(gintervals.load("foo")$start, c(0, 100))
    expect_equal(gintervals.ls(), "foo")

    # a big set (a directory) by a small one, and back
    for (big in list(c(1, 1e6), c(1e6, 1e6), c(1, 1e6))) {
        withr::with_options(
            list(gbig.intervals.size = big[1], gmax.data.size = big[1]),
            .save_intervals("foo", transform(old, start = start + 1), overwrite = TRUE, verbose = FALSE)
        )
        expect_equal(gintervals.load("foo")$start, c(1, 101))
        expect_equal(gintervals.ls(), "foo")
        expect_equal(gintervals.attr.get("foo", "note"), "")
    }
    gdb.reload()
    expect_equal(gintervals.ls(), "foo")
    expect_equal(list.files(file.path(groot, "tracks")), "foo.interv")
})

test_that("gdb.install_intervals(overwrite = TRUE) keeps the old sets when a file is cut short or is not what it should be", {
    skip_if(!nzchar(Sys.which("gzip")))
    groot <- make_test_groot()
    on.exit(unlink(groot, recursive = TRUE))
    dir <- withr::local_tempdir()
    cgi <- sprintf("585\tchr1\t%d\t%d\tCpG:_%d\t1\t1\t1\t%.4f\t1\t1", 0:499 * 2, 0:499 * 2 + 1, 1:500, runif(500))
    rmsk <- sprintf("585\t1\t1\t1\t1\tchr1\t%d\t%d\t1\t+\tL1\tLINE\tL1\t1\t1\t1\t1", 0:499 * 2, 0:499 * 2 + 1)
    good <- list(cgi = cgi, rmsk = rmsk)
    write <- function(lines, name) {
        path <- file.path(dir, name)
        con <- gzfile(path, "w")
        writeLines(lines, con)
        close(con)
        path
    }
    install <- function(set, path) {
        source <- list(source = "manual", fasta = "n/a")
        source[[set]] <- paste0("file://", path)
        suppressWarnings(gdb.install_intervals(groot, source, sets = set, overwrite = TRUE, verbose = FALSE))
    }
    for (set in names(good)) {
        full <- write(good[[set]], paste0(set, ".gz"))
        install(set, full)
        n <- nrow(gintervals.load(set))
        expect_gt(n, 0)
        bytes <- readBin(full, "raw", file.size(full))
        cut <- file.path(dir, "cut.gz")
        writeBin(bytes[seq_len(length(bytes) - 12)], cut)
        expect_error(install(set, cut), "not a complete gzip file")
        html <- write(c("<html>", "<body>", "<h1>", "Service unavailable", "</body></html>"), "html.gz")
        expect_error(install(set, html))
        gdb.init(groot, rescan = TRUE)
        expect_equal(nrow(gintervals.load(set)), n)
    }
})

test_that(".parse_rm_out() stops on a file that is not RepeatMasker output", {
    path <- withr::local_tempfile(lines = c("<html>", "<body>", "<h1>", "Service unavailable", "</body></html>"))
    expect_error(suppressWarnings(.parse_rm_out(path)), "no RepeatMasker line")
    # a file with its header only has no repeats
    writeLines(c("header", "header", "", ""), path)
    expect_equal(nrow(suppressWarnings(.parse_rm_out(path))), 0)
})
