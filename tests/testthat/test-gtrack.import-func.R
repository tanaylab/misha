# Re-roots into databases of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

track_files <- function(track) {
    dir <- gtrack.path(track)
    files <- sort(setdiff(list.files(dir, all.files = TRUE, no.. = TRUE), c(".attributes", ".data.lock")))
    stats::setNames(lapply(files, function(f) readBin(file.path(dir, f), "raw", file.size(file.path(dir, f)))), files)
}

test_that("gtrack.import(func) passes the aggregation to the dense bins of a BED file", {
    local_two_chrom_db("per-chromosome")
    bed <- withr::local_tempfile(fileext = ".bed")
    # two records over the same bin, so that max differs from the mean
    writeLines(c("chr1\t0\t10\ta\t2", "chr1\t0\t10\tb\t8"), bed)

    suppressMessages(gtrack.import("imp_max", "", bed, binsize = 10, func = "max"))
    suppressMessages(gtrack.import("imp_default", "", bed, binsize = 10))
    gtrack.create_dense("direct_max", "", gintervals("chr1", c(0, 0), c(10, 10)), c(2, 8), binsize = 10, func = "max")

    q <- gintervals("chr1", 0, 10)
    expect_equal(gextract("imp_max", q, iterator = 10)$imp_max, 8)
    expect_equal(gextract("imp_default", q, iterator = 10)$imp_default, 5)
    expect_identical(track_files("imp_max"), track_files("direct_max"))
    expect_match(gtrack.attr.get("imp_max", "created.by"), "func = \"max\"", fixed = TRUE)
    expect_false(grepl("func", gtrack.attr.get("imp_default", "created.by")))
})

test_that("gtrack.import(func) needs a positive binsize and a known func", {
    local_two_chrom_db("per-chromosome")
    bed <- withr::local_tempfile(fileext = ".bed")
    writeLines("chr1\t0\t10\ta\t5", bed)
    expect_error(gtrack.import("imp_bad", "", bed, binsize = 0, func = "coverage"), "binsize")
    expect_error(gtrack.import("imp_bad", "", bed, func = "coverage"), "binsize")
    expect_error(gtrack.import("imp_bad", "", bed, binsize = 10, func = "bogus"), "Invalid 'func'")
    expect_error(gtrack.import("imp_bad", "", bed, binsize = 10, func = "bogus"), "\"weighted.mean\", \"weighted.sum\"", fixed = TRUE)
    expect_false(gtrack.exists("imp_bad"))
})

for (format in c("per-chromosome", "indexed")) {
    test_that(sprintf("gtrack.import(func) bins BED, bedGraph and tab-delimited files as gtrack.create_dense does (%s database)", format), {
        local_two_chrom_db(format)
        set.seed(60427)
        # sorted, non-overlapping records (as bedGraph needs), off the bins, some NaN
        starts <- c(0, 7, 31, 40, 95, 200, 333, 610, 990)
        ends <- c(5, 30, 38, 90, 180, 330, 600, 700, 1000)
        vals <- round(rnorm(length(starts)), 3)
        vals[4] <- NaN
        intervs <- data.frame(chrom = "chr1", start = starts, end = ends)
        # a record running to the end of chr2 (330 bp, not a multiple of the bin size)
        intervs <- rbind(intervs, data.frame(chrom = "chr2", start = 100, end = 330))
        vals <- c(vals, 2.5)

        bedgraph <- withr::local_tempfile(fileext = ".bedGraph")
        writeLines(c("track type=bedGraph", sprintf("%s\t%d\t%d\t%s", intervs$chrom, intervs$start, intervs$end, format(vals, digits = 15))), bedgraph)
        tsv <- withr::local_tempfile(fileext = ".tsv")
        writeLines(c("chrom\tstart\tend\tvalue", sprintf("%s\t%d\t%d\t%s", intervs$chrom, intervs$start, intervs$end, format(vals, digits = 15))), tsv)
        bed <- withr::local_tempfile(fileext = ".bed")
        bed_rows <- !is.nan(vals)
        writeLines(sprintf("%s\t%d\t%d\tr\t%s", intervs$chrom, intervs$start, intervs$end, format(vals, digits = 15))[bed_rows], bed)

        for (func in c("weighted.sum", "max", "min", "median", "count", "coverage")) {
            for (defval in c(NaN, 0.5)) {
                for (binsize in c(1, 25, 100)) {
                    info <- sprintf("%s defval %g binsize %d", func, defval, binsize)
                    gtrack.create_dense("ref", "", intervs, vals, binsize, defval, func = func)
                    gtrack.create_dense("ref_bed", "", intervs[bed_rows, ], vals[bed_rows], binsize, defval, func = func)
                    gtrack.import("from_bedgraph", "", bedgraph, binsize, defval, func = func)
                    gtrack.import("from_tsv", "", tsv, binsize, defval, func = func)
                    suppressMessages(gtrack.import("from_bed", "", bed, binsize, defval, func = func))
                    expect_identical(track_files("from_bedgraph"), track_files("ref"), info = info)
                    expect_identical(track_files("from_tsv"), track_files("ref"), info = info)
                    expect_identical(track_files("from_bed"), track_files("ref_bed"), info = info)
                    for (t in c("ref", "ref_bed", "from_bedgraph", "from_tsv", "from_bed")) {
                        gtrack.rm(t, force = TRUE)
                    }
                }
            }
        }
    })
}

test_that("gtrack.import(func) bins a bigWig file as gtrack.create_dense does", {
    local_two_chrom_db("per-chromosome")
    bg <- utils::read.table(test_path("fixtures", "bigwig", "bg.bedGraph"), col.names = c("chrom", "start", "end", "value"))
    # what the importer keeps: the database's chromosomes, clipped to their ends
    sizes <- c(chr1 = 1000, chr2 = 330)
    bg <- bg[bg$chrom %in% names(sizes), ]
    bg <- bg[bg$start < sizes[bg$chrom], ]
    bg$end <- pmin(bg$end, sizes[bg$chrom])
    for (func in c("weighted.sum", "max", "median", "count", "coverage")) {
        gtrack.create_dense("ref", "", bg[, 1:3], bg$value, 50, 0, func = func)
        suppressMessages(suppressWarnings(gtrack.import("from_bw", "", test_path("fixtures", "bigwig", "bg.bw"), 50, 0, func = func)))
        expect_identical(track_files("from_bw"), track_files("ref"), info = func)
        gtrack.rm("ref", force = TRUE)
        gtrack.rm("from_bw", force = TRUE)
    }
})

test_that("gtrack.import(func) is refused for a Parquet file", {
    local_two_chrom_db("per-chromosome")
    pq <- test_path("fixtures", "parquet", "single.parquet")
    expect_error(gtrack.import("pq", "", pq, binsize = 32, func = "max"), "Parquet")
    expect_false(gtrack.exists("pq"))
})
