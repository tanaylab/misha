# The aliases of <groot>/chrom_aliases.tsv in the functions that resolve chromosome names in C++, the
# 2D set operations, and the file an NCBI build writes.

restore_groot_on_exit()

# A small indexed database (chr1, chr2) built from a FASTA, with chrom_aliases.tsv holding `aliases`
alias_db <- function(dir, aliases = NULL) {
    fa <- file.path(dir, "g.fa")
    set.seed(60427)
    seqs <- vapply(c(5000, 3000), function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = ""), "")
    writeLines(paste0(">", c("chr1", "chr2"), "\n", seqs), fa)
    db <- file.path(dir, "db")
    suppressMessages(gdb.create(groot = db, fasta = fa, format = "indexed", verbose = FALSE))
    if (!is.null(aliases)) {
        writeLines(aliases, file.path(db, "chrom_aliases.tsv"))
    }
    suppressMessages(gsetroot(db))
    normalizePath(db)
}

long_aliases <- c(
    "canonical\talias\tsource",
    "chr1\tNC_000001.11\trefseq",
    "chr2\tCM000002.2\tgenbank"
)

test_that("chrom_aliases.tsv aliases are taken by the functions that read intervals in C++", {
    local_db_state()
    db <- alias_db(withr::local_tempdir(), long_aliases)
    expect_equal(as.character(gintervals("NC_000001.11", 0, 10)$chrom), "chr1")

    gtrack.create_sparse("sp", "", data.frame(chrom = c("NC_000001.11", "CM000002.2"), start = c(100, 200), end = c(150, 250)), c(5, 7))
    expect_equal(gextract("sp", gintervals.all())$sp, c(5, 7))

    alias_iv <- data.frame(chrom = "NC_000001.11", start = 0, end = 1000)
    res <- gextract("sp", alias_iv, iterator = "sp")
    expect_equal(as.character(res$chrom), "chr1")
    expect_equal(res$sp, 5)
    expect_equal(gscreen("sp > 0", alias_iv), gscreen("sp > 0", gintervals("chr1", 0, 1000)))
    expect_equal(gsummary("sp", alias_iv), gsummary("sp", gintervals("chr1", 0, 1000)))
    expect_equal(gseq.extract(data.frame(chrom = "CM000002.2", start = 10, end = 30)), gseq.extract(gintervals("chr2", 10, 30)))

    expect_equal(
        gintervals.intersect(data.frame(chrom = "NC_000001.11", start = 0, end = 100), gintervals("chr1", 50, 200)),
        gintervals.intersect(gintervals("chr1", 0, 100), gintervals("chr1", 50, 200))
    )
    expect_equal(
        gintervals.union(data.frame(chrom = "NC_000001.11", start = 0, end = 100), gintervals("chr1", 50, 200)),
        gintervals.union(gintervals("chr1", 0, 100), gintervals("chr1", 50, 200))
    )
    expect_equal(
        gintervals.canonic(data.frame(chrom = "NC_000001.11", start = c(0, 50), end = c(100, 200))),
        gintervals.canonic(gintervals("chr1", c(0, 50), c(100, 200)))
    )

    # a name that is neither a chromosome nor an alias is still refused
    expect_error(gextract("sp", data.frame(chrom = "NC_999999.1", start = 0, end = 10)), "NC_999999.1")
})

test_that("imports take the chrom_aliases.tsv aliases, as their error message says", {
    local_db_state()
    dir <- withr::local_tempdir()
    db <- alias_db(dir, long_aliases)
    bed <- file.path(dir, "a.bed")
    writeLines(c("NC_000001.11\t100\t200\tx\t3", "CM000002.2\t0\t50\tx\t4"), bed)
    suppressMessages(gtrack.import("imp", "", bed, binsize = 0))
    res <- gextract("imp", gintervals.all())
    expect_equal(as.character(res$chrom), c("chr1", "chr2"))
    expect_equal(res$imp, c(3, 4))

    bg <- file.path(dir, "a.bedGraph")
    writeLines(c("track type=bedGraph", "NC_000001.11\t0\t100\t5"), bg)
    suppressMessages(gtrack.import("imp_bg", "", bg, binsize = 10))
    expect_equal(gextract("imp_bg", gintervals("chr1", 0, 30))$imp_bg, c(5, 5, 5))

    # in the .pairs file and in the fragment ends file
    fends <- file.path(dir, "a.fends")
    writeLines(c("fend\tchr\tcoord", "0\tNC_000001.11\t100", "1\tNC_000001.11\t299", "2\tchr2\t100", "3\tchr2\t299"), fends)
    pairs <- file.path(dir, "a.pairs")
    writeLines(c("## pairs format v1.0", "r1\tchr1\t150\tCM000002.2\t250\t+\t-"), pairs)
    suppressMessages(gtrack.2d.import_contacts("imp_fends", "", pairs, fends = fends))
    res <- gextract("imp_fends", gintervals.2d("chr1", 0, -1, "chr2", 0, -1))
    expect_equal(c(res$start1, res$start2, res$imp_fends), c(299, 100, 1))
})

test_that("the wide chrom_aliases.tsv of older NCBI builds is read in C++ as on the R side", {
    local_db_state()
    db <- alias_db(withr::local_tempdir(), c(
        "canonical\trefseqAccession\tgenbankAccession\tsequenceName\tchrName\trole\tlength",
        "chr1\tNC_000001.11\tCM000001.2\tseq1\t1\tassembled-molecule\t5000"
    ))
    gtrack.create_sparse("sp", "", data.frame(chrom = c("CM000001.2", "seq1"), start = c(100, 300), end = c(150, 350)), c(5, 6))
    expect_equal(gextract("sp", data.frame(chrom = "NC_000001.11", start = 0, end = 1000))$sp, c(5, 6))
})

test_that("gintervals.2d.union and gintervals.2d.intersect give the database's names for aliases", {
    local_db_state()
    db <- alias_db(withr::local_tempdir(), long_aliases)
    a <- data.frame(chrom1 = "1", start1 = 0, end1 = 100, chrom2 = "NC_000001.11", start2 = 0, end2 = 100)
    b <- data.frame(chrom1 = "chr1", start1 = 50, end1 = 200, chrom2 = "chr1", start2 = 50, end2 = 200)

    u <- gintervals.2d.union(a, b)
    expect_equal(as.character(u$chrom1), c("chr1", "chr1"))
    expect_equal(as.character(u$chrom2), c("chr1", "chr1"))
    expect_equal(u$start1, c(0, 50))

    i <- gintervals.2d.intersect(a, b)
    expect_equal(as.character(i$chrom1), "chr1")
    expect_equal(c(i$start1, i$end1, i$start2, i$end2), c(50, 100, 50, 100))

    expect_error(gintervals.2d.union(transform(a, chrom1 = "chrNOPE"), b), "chrNOPE")
})

# An NCBI Datasets zip with the FASTA (named by `fasta_ids`) and the sequence report `report`
ncbi_zip <- function(dir, accession, fasta_ids, report) {
    data_dir <- file.path(dir, "ncbi_dataset", "data", accession)
    dir.create(data_dir, recursive = TRUE)
    writeLines(c(rbind(paste0(">", fasta_ids, " description"), strrep("ACGT", 25))), file.path(data_dir, "genome.fna"))
    writeLines(report, file.path(data_dir, "sequence_report.jsonl"))
    zip <- file.path(dir, "datasets.zip")
    withr::with_dir(dir, utils::zip(zip, "ncbi_dataset", flags = "-rq"))
    zip
}

build_ncbi <- function(dir, accession, fasta_ids, report, chrom_naming) {
    zip <- ncbi_zip(dir, accession, fasta_ids, report)
    local_mocked_bindings(.download_to = function(url, dest, verbose = TRUE) {
        file.copy(zip, dest, overwrite = TRUE)
        dest
    })
    path <- file.path(dir, "groot")
    suppressMessages(.build_seq_ncbi(list(accession = accession, chrom_naming = chrom_naming), path, format = "indexed", verbose = FALSE))
    path
}

test_that("an NCBI build of a GenBank assembly names its contigs and writes its aliases", {
    skip_if_not(nzchar(Sys.which("zip")), "no zip program")
    local_db_state()
    # an assembly without RefSeq accessions: its FASTA and report name the contigs by GenBank accession
    report <- c(
        '{"genbankAccession":"CP000001.1","chrName":"1","sequenceName":"1","role":"assembled-molecule","length":100}',
        '{"genbankAccession":"JAAA01000001.1","chrName":"Un","sequenceName":"ctg1","role":"unplaced-scaffold","length":100}'
    )
    path <- build_ncbi(withr::local_tempdir(), "GCA_000000001.1", c("CP000001.1", "JAAA01000001.1"), report, "sequence_name")
    expect_equal(sort(.gdb.chrom_names_at(path, from_disk = TRUE)), c("1", "JAAA01000001.1"))
    tsv <- utils::read.delim(file.path(path, "chrom_aliases.tsv"), colClasses = "character")
    expect_false(any(tsv$canonical == "NA"))
    suppressMessages(gsetroot(path))
    expect_equal(as.character(gintervals(c("CP000001.1", "ctg1", "chrUn_JAAA01000001v1"), 0, 10)$chrom), c("1", "JAAA01000001.1", "JAAA01000001.1"))

    # an assembly with RefSeq twins downloaded as GCA: the FASTA names the contigs by GenBank accession
    report <- c(
        '{"refseqAccession":"NC_000001.1","genbankAccession":"CM000001.1","chrName":"1","sequenceName":"1","role":"assembled-molecule","length":100}',
        '{"refseqAccession":"NW_000002.1","genbankAccession":"GL000002.1","chrName":"Un","sequenceName":"ctg2","role":"unplaced-scaffold","length":100}'
    )
    path <- build_ncbi(withr::local_tempdir(), "GCA_000000002.1", c("CM000001.1", "GL000002.1"), report, "sequence_name")
    expect_equal(sort(.gdb.chrom_names_at(path, from_disk = TRUE)), c("1", "GL000002.1"))
    suppressMessages(gsetroot(path))
    expect_equal(as.character(gintervals(c("NC_000001.1", "CM000001.1", "NW_000002.1"), 0, 10)$chrom), c("1", "1", "GL000002.1"))

    # the same assembly as GCF: the FASTA names them by RefSeq accession, as before
    path <- build_ncbi(withr::local_tempdir(), "GCF_000000002.1", c("NC_000001.1", "NW_000002.1"), report, "ucsc")
    expect_equal(sort(.gdb.chrom_names_at(path, from_disk = TRUE)), c("chr1", "chrUn_NW000002v1"))
    suppressMessages(gsetroot(path))
    expect_equal(as.character(gintervals(c("NC_000001.1", "CM000001.1", "GL000002.1"), 0, 10)$chrom), c("chr1", "chr1", "chrUn_NW000002v1"))
})
