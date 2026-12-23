# gdb.install_intervals(naming = "tgdb") and the "blacklist" set

restore_groot_on_exit()

make_tiny_groot_for_naming <- function(env = parent.frame()) {
    groot <- withr::local_tempdir(.local_envir = env)
    dir.create(file.path(groot, "tracks"))
    dir.create(file.path(groot, "seq"))
    dir.create(file.path(groot, "downloads"))
    writeLines(c("chr1\t1000", "chr2\t1000"), file.path(groot, "chrom_sizes.txt"))
    file.create(file.path(groot, "seq", "chr1.seq"))
    file.create(file.path(groot, "seq", "chr2.seq"))
    groot
}

blacklist_bed <- c(
    "chr1\t100\t200\tHigh Signal Region",
    "chr2\t10\t50\tLow Mappability",
    "chrUn_x\t0\t5\tLow Mappability"
)

# assets as .ucsc_fetch_assets() returns them, for every set but the blacklist
fake_ucsc_assets <- function(sets, workdir) {
    out <- list(chrom_alias = NULL)
    if ("genes" %in% sets) {
        gp <- file.path(workdir, "genes.genePred")
        writeLines("tx1\tchr1\t+\t100\t500\t150\t450\t1\t100,\t500,\t0\tgene1", gp)
        out$genes <- list(file = gp, format = "genepred", gtf_source = "ncbiRefSeq")
    }
    if ("rmsk" %in% sets) {
        f <- file.path(workdir, "rmsk.txt")
        writeLines(c(
            "0\t100\t1\t0\t0\tchr1\t10\t20\t-980\t+\tL1\tLINE\tL1\t1\t10\t0\t1",
            "0\t100\t1\t0\t0\tchr2\t4\t9\t-991\t-\tAT_rich\tLow_complexity\tLow_complexity\t1\t5\t0\t2",
            "0\t100\t1\t0\t0\tchr2\t30\t60\t-940\t+\tAluY\tSINE\tAlu\t1\t30\t0\t3"
        ), f)
        out$rmsk <- list(file = f, format = "rmsk-ucsc-17col")
    }
    if ("cgi" %in% sets) {
        f <- file.path(workdir, "cgi.txt")
        writeLines("0\tchr1\t300\t400\tCpG: 10\t100\t10\t60\t20\t60\t0.9", f)
        out$cgi <- list(file = f, format = "ucsc-cpg-11col")
    }
    if ("cytoband" %in% sets) {
        f <- file.path(workdir, "cytoband.txt")
        writeLines(c("chr1\t0\t1000\tp1\tgneg", "chr2\t0\t1000\tp1\tgneg"), f)
        out$cytoband <- list(file = f, format = "ucsc-cytoband-5col")
    }
    out
}

local_fake_ucsc <- function(env = parent.frame(), downloads = NULL) {
    testthat::local_mocked_bindings(
        .ucsc_fetch_assets = function(recipe, sets, workdir, verbose = TRUE) fake_ucsc_assets(sets, workdir),
        .download_to = function(url, dest, verbose = TRUE) {
            if (is.null(downloads)) stop("no download expected: ", url)
            downloads$urls <- c(downloads$urls, url)
            con <- gzfile(dest, "w")
            writeLines(blacklist_bed, con)
            close(con)
            invisible(dest)
        },
        .package = "misha",
        .env = env
    )
}

test_that("naming = \"tgdb\" stores the sets under the lab names", {
    groot <- make_tiny_groot_for_naming()
    local_fake_ucsc()
    bed <- withr::local_tempfile(fileext = ".bed")
    writeLines(blacklist_bed, bed)
    gdb.init(groot, rescan = TRUE)
    gdir.create("ENCODE", showWarnings = FALSE)
    gintervals.save("ENCODE.blacklist", gintervals("chr1", 0, 10))
    gdir.create("intervs", showWarnings = FALSE)
    gdir.create("intervs/global", showWarnings = FALSE)
    gintervals.save("intervs.global.rmsk_line", gintervals("chr2", 0, 10))

    suppressMessages(gdb.install_intervals(
        groot,
        source = list(source = "ucsc", assembly = "hg38"),
        sets = c("genes", "rmsk", "cgi", "cytoband", "blacklist"),
        naming = "tgdb", blacklist = bed, overwrite = TRUE, verbose = FALSE
    ))

    g <- "intervs.global."
    expect_setequal(gintervals.ls(), c(
        paste0(g, c(
            "tss", "exon", "utr3", "utr5", "rmsk", "rmsk_line", "rmsk_sine",
            "rmsk_low_complexity", "cgi", "cytoband"
        )),
        "ENCODE.blacklist"
    ))
    # the sets that were there are replaced
    expect_equal(gintervals.load("intervs.global.rmsk_line")$start, 10)
    bl <- gintervals.load("ENCODE.blacklist")
    expect_equal(as.character(bl$chrom), c("chr1", "chr2"))
    expect_equal(bl$start, c(100, 10))
    expect_equal(bl$end, c(200, 50))
    expect_equal(bl$type, c("High Signal Region", "Low Mappability"))
})

test_that("naming = \"tgdb\" refuses prefix, gene_sets and other namings", {
    groot <- make_tiny_groot_for_naming()
    src <- list(source = "ucsc", assembly = "hg38")
    expect_error(gdb.install_intervals(groot, src, naming = "tgdb", prefix = "x."), "naming")
    expect_error(gdb.install_intervals(groot, src, naming = "tgdb", gene_sets = c(tss = "t", exons = "e", utr3 = "u3", utr5 = "u5")), "naming")
    expect_error(gdb.install_intervals(groot, src, naming = "lab"), "naming")
    expect_length(list.files(file.path(groot, "tracks")), 0)
})

test_that("the blacklist set is read from a local gzipped BED", {
    groot <- make_tiny_groot_for_naming()
    local_fake_ucsc()
    bed <- withr::local_tempfile(fileext = ".bed.gz")
    con <- gzfile(bed, "w")
    writeLines(blacklist_bed, con)
    close(con)
    suppressMessages(gdb.install_intervals(
        groot,
        source = list(source = "ucsc", assembly = "hg38"),
        sets = "blacklist", prefix = "v2.", blacklist = bed, verbose = FALSE
    ))
    expect_equal(gintervals.ls(), "v2.blacklist")
    bl <- gintervals.load("v2.blacklist")
    # chrUn_x is not in the database
    expect_equal(as.character(bl$chrom), c("chr1", "chr2"))
    expect_equal(bl$type, c("High Signal Region", "Low Mappability"))
})

test_that("the blacklist is not installed by default", {
    groot <- make_tiny_groot_for_naming()
    local_fake_ucsc()
    suppressMessages(gdb.install_intervals(groot, list(source = "ucsc", assembly = "hg38"), verbose = FALSE))
    expect_false(any(grepl("blacklist", gintervals.ls())))
    expect_true("rmsk" %in% gintervals.ls())
})

test_that("the blacklist is downloaded for known assemblies and missing for others", {
    groot <- make_tiny_groot_for_naming()
    downloads <- new.env()
    local_fake_ucsc(downloads = downloads)
    suppressMessages(gdb.install_intervals(groot, list(source = "ucsc", assembly = "mm10"), sets = "blacklist", verbose = FALSE))
    expect_equal(nrow(gintervals.load("blacklist")), 2)
    expect_equal(downloads$urls, "https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/mm10-blacklist.v2.bed.gz")

    # mm39 has no ENCODE blacklist: an error, or skipped with force
    expect_error(
        suppressMessages(gdb.install_intervals(groot, list(source = "ucsc", assembly = "mm39"), sets = "blacklist", verbose = FALSE)),
        "blacklist"
    )
    expect_warning(
        suppressMessages(gdb.install_intervals(groot, list(source = "ucsc", assembly = "mm39"),
            sets = "blacklist", force = TRUE, verbose = FALSE
        )),
        "blacklist"
    )
    expect_equal(downloads$urls, "https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/mm10-blacklist.v2.bed.gz")
})

test_that("gdb.build_genome forwards naming and blacklist", {
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "g.fa")
    writeLines(c(">chr1", strrep("ACGT", 250), ">chr2", strrep("ACGT", 250)), fasta)
    bed <- file.path(dir, "bl.bed")
    writeLines(blacklist_bed, bed)
    root <- file.path(dir, "built")
    testthat::local_mocked_bindings(
        .resolve_genome = function(name, registry = NULL) {
            list(recipe = list(source = "ucsc", assembly = "hg38"), resolved_from = "test-fixture")
        },
        .build_seq = function(recipe, path, ...) {
            gdb.create(groot = path, fasta = fasta, format = "indexed")
            list(files_record = list(), chrom_alias_df = NULL)
        },
        .ucsc_fetch_assets = function(recipe, sets, workdir, verbose = TRUE) fake_ucsc_assets(sets, workdir),
        .package = "misha"
    )
    suppressMessages(gdb.build_genome("fixture",
        path = root, sets = c("rmsk", "blacklist"),
        naming = "tgdb", blacklist = bed, verbose = FALSE
    ))
    expect_setequal(gintervals.ls(), c(
        "intervs.global.rmsk", "intervs.global.rmsk_line", "intervs.global.rmsk_sine",
        "intervs.global.rmsk_low_complexity", "ENCODE.blacklist"
    ))
})

recorded_sets <- function(groot) {
    info_path <- file.path(groot, "genome_info.yaml")
    if (!file.exists(info_path)) {
        return(character(0))
    }
    vapply(yaml::read_yaml(info_path)$tracks, function(t) t$set, "")
}

test_that("blacklist chromosome names are resolved through the database's aliases", {
    local_fake_ucsc()
    src <- list(source = "ucsc", assembly = "hg38")
    # "1"/"2" in the file, chr1/chr2 in the database
    groot <- make_tiny_groot_for_naming()
    bed <- withr::local_tempfile(fileext = ".bed")
    writeLines(sub("^chr", "", blacklist_bed), bed)
    suppressMessages(gdb.install_intervals(groot, src, sets = "blacklist", blacklist = bed, verbose = FALSE))
    bl <- gintervals.load("blacklist")
    expect_equal(as.character(bl$chrom), c("chr1", "chr2"))
    expect_equal(bl$start, c(100, 10))
    expect_equal(recorded_sets(groot), "blacklist")

    # chr1/chr2 in the file, 1/2 in the database
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "g.fa")
    writeLines(c(">1", strrep("ACGT", 250), ">2", strrep("ACGT", 250)), fasta)
    groot2 <- file.path(dir, "db")
    suppressMessages(gdb.create(groot = groot2, fasta = fasta, format = "indexed"))
    writeLines(blacklist_bed, bed)
    suppressMessages(gdb.install_intervals(groot2, src, sets = "blacklist", blacklist = bed, verbose = FALSE))
    bl <- gintervals.load("blacklist")
    expect_equal(as.character(bl$chrom), c("1", "2"))
    expect_equal(bl$end, c(200, 50))
})

test_that("a blacklist with no row on a chromosome of the database is an error and is not recorded", {
    local_fake_ucsc()
    groot <- make_tiny_groot_for_naming()
    bed <- withr::local_tempfile(fileext = ".bed")
    writeLines(c("chrUn_x\t0\t5\tLow Mappability", "scaffold_9\t1\t9\tHigh Signal Region"), bed)
    expect_error(
        suppressMessages(gdb.install_intervals(groot, list(source = "ucsc", assembly = "hg38"),
            sets = c("cgi", "blacklist"), blacklist = bed, verbose = FALSE
        )),
        "No row of the blacklist .* is on a chromosome of the database"
    )
    expect_false(any(grepl("blacklist", gintervals.ls())))
    # nothing installed before the blacklist was read
    expect_false(gintervals.exists("cgi"))
    expect_equal(recorded_sets(groot), character(0))
})

test_that("a blacklist header, track and browser lines and comments are skipped; unparsable coordinates stop the call up front", {
    local_fake_ucsc()
    groot <- make_tiny_groot_for_naming()
    src <- list(source = "ucsc", assembly = "hg38")
    bed <- withr::local_tempfile(fileext = ".bed")
    for (head in list("chrom\tstart\tend\tname", "track\tname=bl", "track name=bl", "browser position chr1:1-100", c("# a comment", "browser\thide all"))) {
        writeLines(c(head, blacklist_bed[1:2]), bed)
        suppressMessages(gdb.install_intervals(groot, src, sets = c("cytoband", "blacklist"), blacklist = bed, overwrite = TRUE, verbose = FALSE))
        bl <- gintervals.load("blacklist")
        expect_equal(as.character(bl$chrom), c("chr1", "chr2"))
        expect_equal(bl$start, c(100, 10))
        expect_equal(bl$end, c(200, 50))
        expect_equal(bl$type, c("High Signal Region", "Low Mappability"))
    }

    groot <- make_tiny_groot_for_naming()
    bad <- list(c(blacklist_bed[1], "chr2\tten\t50"), c("chr1\t100\t200", "chr2 10 50"), c("chrom\tstart\tend", "chr1\tx\ty"), "chr1\t100\tabc")
    for (lines in bad) {
        writeLines(lines, bed)
        expect_error(
            suppressMessages(gdb.install_intervals(groot, src, sets = c("cytoband", "blacklist"), blacklist = bed, verbose = FALSE)),
            "Line [0-9]+ of the blacklist .* is not a BED line"
        )
        expect_length(gintervals.ls(), 0)
        expect_equal(recorded_sets(groot), character(0))
    }
    writeLines("# only a comment", bed)
    expect_error(
        suppressMessages(gdb.install_intervals(groot, src, sets = c("cytoband", "blacklist"), blacklist = bed, verbose = FALSE)),
        "has no intervals"
    )
    expect_length(gintervals.ls(), 0)

    # the line named: a first line is a header only when the next line is a BED line; a negative
    # start, an end before the start or a coordinate that is not finite is not a BED line
    bad <- list(
        list(c("chr1 100 200", "chr2 10 50"), 1),
        list(c("# a comment", "chrom\tstart\tend"), 2),
        list(c("chrom\tstart\tend", "chr1 100 200"), 1),
        list(c("chr1\t-5\t200", blacklist_bed[2]), 1),
        list(c("chrom\tstart\tend", blacklist_bed[1], "chr2\t-1\t50"), 3),
        # an end before the start, a negative end, a coordinate that is not finite
        list(c(blacklist_bed[1], "chr1\t20\t10"), 2),
        list(c("chr1\t5\t-10", blacklist_bed[2]), 1),
        list(c(blacklist_bed[1], "chr1\tInf\tInf"), 2),
        list(c(blacklist_bed[1], "chr1\t10\tInf"), 2),
        list(c(blacklist_bed[1], "chr1\t-Inf\t10"), 2)
    )
    for (case in bad) {
        writeLines(case[[1]], bed)
        expect_error(
            suppressMessages(gdb.install_intervals(groot, src, sets = c("cytoband", "blacklist"), blacklist = bed, verbose = FALSE)),
            sprintf("Line %d of the blacklist .* is not a BED line", case[[2]])
        )
        # nothing installed, the cytoband set neither
        expect_length(gintervals.ls(), 0)
        expect_equal(recorded_sets(groot), character(0))
    }
})

test_that("prefix and gene_sets are accepted in every form gdb.install_intervals accepted before they were checked", {
    local_fake_ucsc()
    src <- list(source = "ucsc", assembly = "hg38")
    install <- function(...) {
        groot <- make_tiny_groot_for_naming(parent.frame())
        suppressMessages(gdb.install_intervals(groot, src, overwrite = TRUE, verbose = FALSE, ...))
        sort(gintervals.ls())
    }
    expect_equal(install(sets = "cytoband", prefix = NULL), "cytoband")
    expect_equal(install(sets = "cytoband", prefix = character(0)), "cytoband")
    want <- sort(c("cytoband", "t", "e"))
    expect_equal(install(sets = c("genes", "cytoband"), gene_sets = list(tss = "t", exons = "e", utr3 = NA, utr5 = NA)), want)
    expect_equal(install(sets = c("genes", "cytoband"), gene_sets = factor(c(tss = "t", exons = "e", utr3 = NA, utr5 = NA))), want)
    # gene_sets is not used without the genes set
    for (gs in list("x", c(tss = "t"), list(tss = 1:2), 5)) {
        expect_equal(install(sets = "cytoband", gene_sets = gs), "cytoband")
    }
    groot <- make_tiny_groot_for_naming()
    for (gs in list(list(tss = c("a", "b"), exons = "e", utr3 = "u3", utr5 = "u5"), list(tss = NULL, exons = "e", utr3 = "u3", utr5 = "u5"))) {
        expect_error(gdb.install_intervals(groot, src, sets = "genes", gene_sets = gs, verbose = FALSE), "`gene_sets` must be")
    }
    expect_error(gdb.install_intervals(groot, src, sets = "cytoband", prefix = c("a", "b"), verbose = FALSE), "`prefix` must be")
    expect_error(gdb.install_intervals(groot, src, sets = "cytoband", prefix = NA, verbose = FALSE), "`prefix` must be")
    expect_error(gdb.install_intervals(groot, src, sets = "cytoband", prefix = 1, verbose = FALSE), "`prefix` must be")
    expect_length(list.files(file.path(groot, "tracks")), 0)
})

test_that("genome_info.yaml records the names the sets were installed under", {
    groot <- make_tiny_groot_for_naming()
    local_fake_ucsc()
    bed <- withr::local_tempfile(fileext = ".bed")
    writeLines(blacklist_bed, bed)
    suppressMessages(gdb.install_intervals(groot, list(source = "ucsc", assembly = "hg38"),
        sets = c("cgi", "blacklist"), naming = "tgdb", blacklist = bed, verbose = FALSE
    ))
    expect_equal(recorded_sets(groot), c("intervs.global.cgi", "ENCODE.blacklist"))
    expect_true(all(recorded_sets(groot) %in% gintervals.ls()))
})

test_that("an NA in gene_sets skips that role; gene_sets = NULL is refused before anything is fetched when genes are installed", {
    groot <- make_tiny_groot_for_naming()
    local_fake_ucsc()
    bed <- withr::local_tempfile(fileext = ".bed")
    writeLines(blacklist_bed, bed)
    suppressMessages(gdb.install_intervals(groot, list(source = "ucsc", assembly = "hg38"),
        sets = c("genes", "blacklist"), blacklist = bed, verbose = FALSE,
        gene_sets = c(tss = "tss", exons = "exon", utr3 = NA, utr5 = NA)
    ))
    expect_setequal(gintervals.ls(), c("tss", "exon", "blacklist"))

    testthat::local_mocked_bindings(
        .ucsc_fetch_assets = function(recipe, sets, workdir, verbose = TRUE) stop("no fetch expected"),
        .package = "misha"
    )
    expect_error(
        gdb.install_intervals(groot, list(source = "ucsc", assembly = "hg38"), sets = "genes", gene_sets = NULL, overwrite = TRUE, verbose = FALSE),
        "`gene_sets` must be a character vector"
    )
    expect_error(
        gdb.install_intervals(groot, list(source = "ucsc", assembly = "hg38"), sets = "genes", gene_sets = c(tss = "t", exons = "e", utr3 = "u3"), overwrite = TRUE, verbose = FALSE),
        "`gene_sets` must be a character vector"
    )
    # without the genes set, gene_sets = NULL is not used
    suppressMessages(gdb.install_intervals(groot, list(source = "manual", assembly = "hg38", fasta = "file:///x.fa"),
        sets = "blacklist", blacklist = bed, verbose = FALSE, overwrite = TRUE, gene_sets = NULL
    ))
    expect_true("blacklist" %in% gintervals.ls())
})

test_that("gdb.build_genome checks naming, prefix, gene_sets and blacklist before building", {
    dir <- withr::local_tempdir()
    calls <- new.env()
    calls$n <- 0
    testthat::local_mocked_bindings(
        .resolve_genome = function(name, registry = NULL) {
            calls$n <- calls$n + 1
            list(recipe = list(source = "ucsc", assembly = "hg38"), resolved_from = "test-fixture")
        },
        .build_seq = function(recipe, path, ...) {
            calls$n <- calls$n + 1
            stop("no build expected")
        },
        .package = "misha"
    )
    root <- file.path(dir, "built")
    build <- function(...) gdb.build_genome("fixture", path = root, verbose = FALSE, ...)
    expect_error(build(naming = "tgdb", prefix = "x."), "fixes the set names")
    expect_error(build(naming = "lab"), "`naming` must be NULL")
    expect_error(build(prefix = 1), "`prefix` must be a single character string")
    expect_error(build(prefix = NA), "`prefix` must be a single character string")
    expect_error(build(prefix = c("a", "b")), "`prefix` must be a single character string")
    expect_error(build(gene_sets = c(tss = "t")), "`gene_sets` must be a character vector")
    expect_error(build(sets = "blacklist", blacklist = file.path(dir, "missing.bed")), "Blacklist file .*missing.bed does not exist")
    expect_error(build(sets = "blacklist", blacklist = c("a", "b")), "`blacklist` must be NULL")
    expect_equal(calls$n, 0)
    expect_false(dir.exists(root))
    # an NA gene set passes the checks
    expect_error(build(gene_sets = c(tss = "tss", exons = "exon", utr3 = NA, utr5 = NA)), "no build expected")
    # without sets, prefix and gene_sets are not used
    expect_error(build(sets = character(0), prefix = c("a", "b"), gene_sets = "x"), "no build expected")
    expect_error(build(sets = "cytoband", prefix = NULL, gene_sets = "x"), "no build expected")
})

test_that("overwrite = TRUE removes the existing set of one the source has no intervals for", {
    # a coding region that fills the transcript (no UTRs), and CpG islands and cytobands on another genome's chromosomes
    testthat::local_mocked_bindings(
        .ucsc_fetch_assets = function(recipe, sets, workdir, verbose = TRUE) {
            assets <- fake_ucsc_assets(sets, workdir)
            writeLines("tx1\tchr1\t+\t100\t500\t100\t500\t1\t100,\t500,\t0\tgene1", assets$genes$file)
            writeLines("0\tchrOther\t300\t400\tCpG: 10\t100\t10\t60\t20\t60\t0.9", assets$cgi$file)
            writeLines("chrOther\t0\t1000\tp1\tgneg", assets$cytoband$file)
            assets
        },
        .package = "misha"
    )
    empty <- c("utr3", "utr5", "cgi", "cytoband")
    install <- function(groot, overwrite) {
        gdb.install_intervals(groot, list(source = "ucsc", assembly = "hg38"),
            sets = c("genes", "cgi", "cytoband"), prefix = "p.", overwrite = overwrite
        )
    }

    groot <- make_tiny_groot_for_naming()
    gdb.init(groot, rescan = TRUE)
    gdir.create("p", showWarnings = FALSE)
    for (set in c(empty, "tss", "other")) {
        gintervals.save(paste0("p.", set), gintervals("chr2", 7, 9))
    }
    messages <- testthat::capture_messages(install(groot, TRUE))
    expect_setequal(gintervals.ls(), c("p.tss", "p.exons", "p.other"))
    expect_equal(gintervals.load("p.tss")$start, 100)
    expect_true(any(grepl("p.utr3: removed the existing set", messages, fixed = TRUE)))

    # a set without any row
    suppressMessages(.save_intervals("p.other", gintervals("chr1", 0, 1)[0, ], overwrite = FALSE))
    expect_true(gintervals.exists("p.other"))
    suppressMessages(.save_intervals("p.other", gintervals("chr1", 0, 1)[0, ], overwrite = TRUE))
    expect_false(gintervals.exists("p.other"))

    # without overwrite nothing is removed
    groot <- make_tiny_groot_for_naming()
    gdb.init(groot, rescan = TRUE)
    gdir.create("p", showWarnings = FALSE)
    gintervals.save("p.utr3", gintervals("chr2", 7, 9))
    suppressMessages(install(groot, FALSE))
    expect_setequal(gintervals.ls(), c("p.tss", "p.exons", "p.utr3"))
})
