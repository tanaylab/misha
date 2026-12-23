# gtrack.import reads, unzips and writes a block at a time: what its memory is, that files in any order,
# unzipped as they are read, give the same track, and which of several errors is reported.

ensure_valid_groot()

import_sizes <- c(chr1 = 500000, chr2 = 300000, chrX = 200000)

local_import_db <- function(sizes = import_sizes, env = parent.frame()) {
    local_db_state(env)
    dir <- withr::local_tempdir(.local_envir = env)
    create_test_db(file.path(dir, "db"), chrom_sizes = data.frame(chrom = names(sizes), size = unname(sizes)))
    gdb.init(file.path(dir, "db"))
    dir
}

# The number of records that are sorted in memory; more go to a temporary file
local_sort_records <- function(n, env = parent.frame()) {
    old <- .Call("C_test_import_sort_records", n)
    withr::defer(.Call("C_test_import_sort_records", old), envir = env)
}

# The data files of a track, which is removed
take_track_files <- function(track) {
    path <- gtrack.path(track)
    files <- sort(list.files(path))
    res <- setNames(lapply(file.path(path, files), function(f) readBin(f, "raw", file.size(f))), files)
    gtrack.rm(track, force = TRUE)
    res
}

imported_files <- function(file, binsize, ...) {
    suppressMessages(gtrack.import("streamed", "", file, binsize = binsize, ...))
    take_track_files("streamed")
}

write_gz <- function(lines, file) {
    con <- gzfile(file, "wb")
    writeLines(lines, con)
    close(con)
    file
}

# Rows of a bedGraph file, sorted, per chromosome
bedgraph_blocks <- function() {
    withr::local_seed(60427)
    lapply(setNames(names(import_sizes), names(import_sizes)), function(chrom) {
        cuts <- sort(sample.int(import_sizes[[chrom]] + 40, 2000))
        odd <- c(TRUE, FALSE)
        sprintf("%s\t%d\t%d\t%.4f", chrom, cuts[odd], cuts[!odd], rnorm(1000))
    })
}

test_that("the order of the records and the compression do not change the track", {
    dir <- local_import_db()
    blocks <- bedgraph_blocks()
    text <- unlist(blocks)
    plain <- file.path(dir, "x.bedGraph")
    writeLines(text, plain)
    other <- file.path(dir, "chroms.bedGraph")
    writeLines(unlist(blocks[c("chrX", "chr1", "chr2")]), other)
    zipped <- write_gz(text, file.path(dir, "x.bedGraph.gz"))
    withr::local_seed(60427)
    tab <- write_gz(c("chrom\tstart\tend\tvalue", sample(text)), file.path(dir, "x.tsv.gz"))

    withr::local_options(warn = -1) # the records past the chromosome end
    for (binsize in c(0, 7, 100)) {
        want <- imported_files(plain, binsize, defval = 0.5)
        expect_identical(imported_files(other, binsize, defval = 0.5), want)
        expect_identical(imported_files(zipped, binsize, defval = 0.5), want)
        expect_identical(imported_files(tab, binsize, defval = 0.5), want)
        old <- .Call("C_test_import_sort_records", 77)
        expect_identical(imported_files(tab, binsize, defval = 0.5), want)
        .Call("C_test_import_sort_records", old)
    }
})

test_that("a text file is unzipped as it is read, with no copy on disk", {
    dir <- local_import_db()
    zipped <- write_gz(c("chr1\t0\t10\t1", "chr2\t0\t10\t2"), file.path(dir, "x.bedGraph.gz"))
    messages <- testthat::capture_messages(gtrack.import("streamed", "", zipped, binsize = 10))
    expect_false(any(grepl("Unzipping", messages)))
    expect_equal(gextract("streamed", gintervals(c(1, 2), 0, 10), iterator = 10, colnames = "v")$v, c(1, 2))
})

test_that("the tracks of BED files are those of gtrack.create_dense of their records", {
    dir <- local_import_db()
    withr::local_seed(60427)
    n <- 20000
    bed <- data.frame(
        chrom = sample(names(import_sizes), n, replace = TRUE), start = sample(0:199000, n, replace = TRUE),
        value = sample(0:1000, n, replace = TRUE)
    )
    bed$end <- bed$start + ifelse(runif(n) < 0.001, 900, sample.int(60, n, replace = TRUE))
    file <- write_gz(sprintf("%s\t%d\t%d\t.\t%d", bed$chrom, bed$start, bed$end, bed$value), file.path(dir, "x.bed.gz"))

    for (func in c("weighted.mean", "weighted.sum", "max", "min", "median", "count", "coverage")) {
        gtrack.create_dense("created", "", bed[c("chrom", "start", "end")], bed$value, 50, func = func)
        want <- take_track_files("created")
        expect_identical(imported_files(file, 50, func = func), want, label = func)
        local({
            local_sort_records(3000)
            expect_identical(imported_files(file, 50, func = func), want, label = paste(func, "sorted on disk"))
        })
    }
})

test_that("equal intervals whose order changes their sum are summed as when sorted in memory", {
    dir <- local_import_db()
    withr::local_seed(60427)
    file <- file.path(dir, "x.bed")
    values <- c("1e20", "-1e20", "1", "3", "-0", "0", "0.1")
    start <- rep(1:200 * 100, 40)
    value <- sample(values, 8000, replace = TRUE)
    for (rows in list(1:8000, order(start))) { # also when the file is sorted
        writeLines(sprintf("chr1\t%d\t%d\t.\t%s", start, start + 50, value)[rows], file)
        for (func in c("weighted.mean", "weighted.sum", "max", "median", "coverage")) {
            gtrack.create_dense("created", "", data.frame(chrom = "chr1", start = start, end = start + 50)[rows, ], as.numeric(value)[rows], 30, func = func)
            want <- take_track_files("created")
            expect_identical(imported_files(file, 30, func = func), want, label = func)
            local({
                local_sort_records(500)
                expect_identical(imported_files(file, 30, func = func), want, label = paste(func, "sorted on disk"))
            })
        }
    }
})

test_that("BED rows of more columns than the rows before them do not end the import", {
    dir <- local_import_db()
    file <- file.path(dir, "x.bed")
    lines <- sprintf("chr1\t%d\t%d\tn\t2", 0:4999 * 20, 0:4999 * 20 + 20)
    lines[3001:5000] <- paste0(lines[3001:5000], "\t+\textra")
    writeLines(lines, file)
    gtrack.import("streamed", "", file, binsize = 0)
    expect_equal(nrow(gextract("streamed", gintervals.all(), iterator = "streamed")), 5000)
})

test_that("the chromosomes of a BED file may be numbers with leading zeros", {
    dir <- local_import_db()
    file <- file.path(dir, "x.bed")
    writeLines(c("01\t0\t10\t.\t3", "02\t5\t9\t.\t4", "11\t5\t9\t.\t4"), file)
    suppressWarnings(gtrack.import("streamed", "", file, binsize = 0))
    x <- gextract("streamed", gintervals.all(), iterator = "streamed", colnames = "v")
    expect_equal(as.character(x$chrom), c("chr1", "chr2"))
    expect_equal(x$v, c(3, 4))
})

test_that("records on chromosomes the database lacks are skipped and counted over the whole file", {
    dir <- local_import_db()
    local_sort_records(4)
    file <- file.path(dir, "x.bed")
    writeLines(c(sprintf("ctg%d\t0\t10", 1:150), "chr1\t0\t10", "chr7\t0\t10", "chr8\t0\t10"), file)
    expect_warning(
        suppressMessages(gtrack.import("streamed", "", file, binsize = 10)),
        "102\\+ chromosome name\\(s\\).*primary chromosome\\(s\\): chr7, chr8\\. .*remaining 1 chromosome\\(s\\)"
    )
})

test_that("of several errors, the import reports the same one as when it held the whole file", {
    dir <- local_import_db()
    expect_import_error <- function(name, lines, msg, binsize = 10) {
        file <- file.path(dir, name)
        if (grepl("gz$", name)) write_gz(lines, file) else writeLines(lines, file)
        for (records in c(3, 2^21)) {
            local({
                local_sort_records(records)
                expect_error(suppressMessages(gtrack.import("bad", "", file, binsize = binsize)), msg)
            })
        }
        expect_false(gtrack.exists("bad"))
    }

    # the errors of the text come before those of its records, and these by the chromosomes of the database
    expect_import_error("x.wig", c("chr1 5 9 1", "chr1 0 3 1", "chr2 1 2 x"), "Unrecognized format.*line 3: invalid value")
    expect_import_error("x.wig", c("chr1 0 5 1", "chrQ 0 5 1", "chr1 5 9 1"), "file is not sorted by chromosomes")
    expect_import_error("x.wig", c("chr2 5 5 1", "chr1 5 9 1", "chr1 0 3 1", "chr1 7 7 1"), "line 4: start coordinate exceeds end")
    expect_import_error("x.wig", c("chr2 5 5 1", "chr1 5 9 1", "chr1 0 3 1"), "file contains overlapping intervals")
    expect_import_error("x.wig", c("fixedStep chrom=chr1 start=1 step=1 span=2", "1"), "line 1: span exceeds step")

    header <- "chrom\tstart\tend\tv"
    ok <- sprintf("chr2\t%d\t%d\t1", 1:9 * 10, 1:9 * 10 + 5)
    expect_import_error("x.tsv", c(header, "chr1\t5\t5\t1", ok, "chr1\t5\t9"), "line 12: expecting 4 columns, read 3")
    expect_import_error("x.tsv", c(header, ok, "chr2\t11\t12\t1", "", "chr1\t1\t2\tx", "chr1\t5\t5\t1"), "line 14: start coordinate exceeds or equals")
    expect_import_error("x.tsv", c(header, ok, "", "chr2\t11\t12\t1", "chrX\t5\t5\t1"), "lines 2 and 11: intervals overlap")
    expect_import_error("x.tsv", c(header, ok, "chrX\t9\t10\ty", "chrX\t3\t4\tx"), "line 12, column 3: invalid value")
    expect_import_error("x.tsv", c("chrom\tstart\tend\ta\tb", "chr1\t1\t2\t3\t4"), "More than one value column appears")

    ok <- sprintf("chr1\t%d\t%d", 1:9 * 10, 1:9 * 10 + 5)
    expect_import_error("x.bed", c("chr1\t0\t-5", ok, "chr1\tx\t10"), "Non-numeric coordinates")
    expect_import_error("x.bed", c("chr1\t9\t5", ok, "chr1\t-1\t10"), "Interval \\(chr1, 9, 5\\)")
    expect_import_error("x.bed.gz", c(ok, "chr1\t11\t12"), "Intervals \\(chr1, 10, 15\\) and \\(chr1, 11, 12\\) overlap", binsize = 0)
})

test_that("a compressed file that is not whole is an error and leaves no track", {
    dir <- local_import_db()
    withr::local_seed(60427)
    for (name in c("x.wig.gz", "x.bed.gz")) {
        whole <- write_gz(sprintf("chr1\t%d\t%d\t%.8f", 0:19999 * 20, 0:19999 * 20 + 20, runif(20000)), file.path(dir, "whole.gz"))
        file <- file.path(dir, name)
        writeBin(readBin(whole, "raw", 1e5), file)
        expect_error(suppressMessages(gtrack.import("bad", "", file, binsize = 10)), "Failed to unzip file")
        expect_false(gtrack.exists("bad"))
    }
})

test_that("the memory does not grow with the records", {
    skip_on_cran()
    skip_if_not(file.access("/proc/self/clear_refs", 2) == 0, "the peak memory cannot be reset")
    dir <- local_import_db(c(chr1 = 4e6))
    status_mb <- function(field) {
        line <- grep(field, readLines("/proc/self/status"), value = TRUE)
        as.numeric(gsub("[^0-9]", "", line)) / 1024
    }
    peak_mb <- function(...) {
        gc()
        writeLines("5", "/proc/self/clear_refs") # sets VmHWM to VmRSS
        before <- status_mb("^VmRSS")
        imported_files(...)
        status_mb("^VmHWM") - before
    }

    # they took 150 and 1100 MB
    wig <- write_gz(c("fixedStep chrom=chr1 start=1 step=1", rep(c("0.25", "0.5"), 2e6)), file.path(dir, "x.wig.gz"))
    imported_files(wig, 100)
    expect_lt(peak_mb(wig, 100), 30)
    bed <- write_gz(sprintf("chr1\t%d\t%d", 0:3999999, 1:4000000), file.path(dir, "x.bed.gz"))
    gc()
    expect_lt(peak_mb(bed, 100), 200)
})
