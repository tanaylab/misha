# Each test roots a small database of its own.
restore_groot_on_exit()

local_genes_db <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    create_test_db(root)
    gdb.init(root, rescan = TRUE)
}

# one line of a knownGene file
gene_line <- function(id, chrom, strand, tx, cds, exon_starts, exon_ends) {
    paste(c(
        id, chrom, strand, tx, cds, length(exon_starts),
        paste0(exon_starts, ",", collapse = ""), paste0(exon_ends, ",", collapse = ""), "", "a"
    ), collapse = "\t")
}

import_lines <- function(..., annots = NULL) {
    genes <- withr::local_tempfile(lines = c(...))
    if (is.null(annots)) {
        return(gintervals.import_genes(genes))
    }
    annots_file <- withr::local_tempfile(lines = annots)
    gintervals.import_genes(genes, annots_file, c("id", "sym"))
}

rows <- function(chrom, start, end, strand, ...) {
    data.frame(chrom = factor(chrom, levels = c("chr1", "chr2")), start = start, end = end, strand = strand, ...)
}

# three exons, the coding region from inside the second exon to inside the third
three_exons <- function(strand) {
    gene_line("g", "chr1", strand, c(1000, 5000), c(2200, 4500), c(1000, 2000, 4000), c(1500, 3000, 5000))
}

test_that("the UTRs are the exon parts outside the coding region", {
    local_genes_db()
    before <- function(strand) rows("chr1", c(1000, 2000), c(1500, 2200), strand)
    after <- function(strand) rows("chr1", 4500, 5000, strand)

    res <- import_lines(three_exons("+"))
    expect_equal(res$utr5, before(1))
    expect_equal(res$utr3, after(1))
    expect_equal(res$tss, rows("chr1", 1000, 1001, 1))
    expect_equal(res$exons, rows("chr1", c(1000, 2000, 4000), c(1500, 3000, 5000), 1))

    res <- import_lines(three_exons("-"))
    expect_equal(res$utr3, before(-1))
    expect_equal(res$utr5, after(-1))
})

test_that("a non-coding transcript has no UTR", {
    local_genes_db()
    # UCSC writes cdsStart == cdsEnd at the start or at the end of the transcript
    for (cds in c(1000, 5000)) {
        res <- import_lines(gene_line("g", "chr1", "+", c(1000, 5000), c(cds, cds), c(1000, 4000), c(2000, 5000)))
        expect_named(res, c("tss", "exons", "utr3", "utr5"))
        expect_null(res$utr5)
        expect_null(res$utr3)
        expect_equal(nrow(res$exons), 2)
    }
    res <- import_lines(gene_line("g", "chr1", "+", c(1000, 5000), c(3000, 2500), 1000, 5000))
    expect_null(res$utr5)
    expect_null(res$utr3)
})

test_that("a coding region that ends with an exon or with the transcript leaves no empty UTR interval", {
    local_genes_db()
    res <- import_lines(gene_line("g", "chr1", "+", c(1000, 5000), c(1000, 4500), c(1000, 4000), c(2000, 5000)))
    expect_named(res, c("tss", "exons", "utr3", "utr5"))
    expect_null(res$utr5)
    expect_equal(res$utr3, rows("chr1", 4500, 5000, 1))

    res <- import_lines(gene_line("g", "chr1", "+", c(1000, 5000), c(1100, 2000), c(1000, 4000), c(2000, 5000)))
    expect_equal(res$utr5, rows("chr1", 1000, 1100, 1))
    expect_equal(res$utr3, rows("chr1", 4000, 5000, 1))
})

test_that("UTRs are sorted and unified as the other sets", {
    local_genes_db()
    annots <- c("a\tA", "b\tB", "c\tC")
    res <- import_lines(
        gene_line("c", "chr2", "+", c(100, 900), c(200, 800), 100, 900),
        gene_line("b", "chr1", "-", c(1300, 2400), c(1400, 2300), 1300, 2400),
        gene_line("a", "chr1", "+", c(1000, 2350), c(1350, 2320), 1000, 2350),
        annots = annots
    )
    expect_equal(res$utr3, rows(
        c("chr1", "chr1", "chr2"), c(1300, 2320, 800), c(1400, 2350, 900), c(-1, 1, 1),
        id = c("b", "a", "c"), sym = c("B", "A", "C")
    ))
    expect_equal(res$utr5, rows(
        c("chr1", "chr1", "chr2"), c(1000, 2300, 100), c(1350, 2400, 200), c(1, -1, 1),
        id = c("a", "b", "c"), sym = c("A", "B", "C")
    ))

    # 5' UTRs 1000-1200 (+) and 1100-1300 (-) overlap
    res <- import_lines(
        gene_line("a", "chr1", "+", c(1000, 2000), c(1200, 1900), 1000, 2000),
        gene_line("b", "chr1", "-", c(500, 1300), c(600, 1100), 500, 1300),
        annots = annots
    )
    expect_equal(res$utr5, rows("chr1", 1000, 1300, 0, id = "a;b", sym = "A;B"))

    # 5' UTRs 1000-1200 and 1200-1300 touch
    res <- import_lines(
        gene_line("a", "chr1", "+", c(1000, 2000), c(1200, 2000), 1000, 2000),
        gene_line("b", "chr1", "+", c(1200, 2000), c(1300, 2000), 1200, 2000)
    )
    expect_equal(res$utr5, rows("chr1", c(1000, 1200), c(1200, 1300), 1))
})

test_that("a coding region that is not a number is an error", {
    local_genes_db()
    line <- function(...) gene_line("g", "chr1", "+", c(1000, 2000), c(...), 1000, 2000)
    for (bad in c("x", "", "1100x")) {
        expect_error(import_lines(line(bad, 1900)), "line 1: invalid cdsStart value")
        expect_error(import_lines(line(1100, bad)), "line 1: invalid cdsEnd value")
    }
})

test_that("gdb.create saves the UTRs, and no set when there are none", {
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "chr1.fa")
    writeLines(c(">chr1", strrep("ACGT", 1500)), fasta)
    create <- function(name, line) {
        genes <- withr::local_tempfile(lines = line)
        gdb.create(file.path(dir, name), fasta, genes.file = genes)
        gdb.init(file.path(dir, name), rescan = TRUE)
    }

    create("coding", three_exons("+"))
    expect_setequal(gintervals.ls(), c("tss", "exons", "utr3", "utr5"))
    expect_equal(gintervals.load("utr5")$end, c(1500, 2200))

    create("noncoding", gene_line("g", "chr1", "+", c(1000, 2000), c(2000, 2000), 1000, 2000))
    expect_setequal(gintervals.ls(), c("tss", "exons"))
})
