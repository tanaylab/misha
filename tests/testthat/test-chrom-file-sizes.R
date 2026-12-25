# A dense track of a genome with many contigs: the sizes of its files are read by several threads

local_many_contigs_db <- function(env = parent.frame()) {
    local_db_state(env)
    db <- withr::local_tempdir(.local_envir = env)
    sizes <- data.frame(chrom = paste0("chr", 1:70), size = 1000 + 10 * (1:70))
    create_test_db(db, sizes)
    gdb.init(db)
    gtrack.create_dense("dense", "", gintervals(sizes$chrom, 0, 100), 1:70, 10, 0)
    file.path(db, "tracks", "dense.track")
}

test_that("a dense track with many chromosome files is read and described", {
    dir <- local_many_contigs_db()
    files <- file.path(dir, paste0("chr", 1:70))
    expect_true(all(file.exists(files)))

    expect_equal(gtrack.info("dense")$size.in.bytes, sum(file.size(files)))
    res <- gextract("dense", gintervals(c("chr1", "chr70"), 0, 20), iterator = 10)
    expect_equal(res$dense, c(1, 1, 70, 70))
    expect_equal(gsummary("dense", gintervals("chr35", 0, 100))[["Sum"]], 35 * 10)
    # a second call in the session reads the sizes again
    expect_equal(gextract("dense", gintervals("chr2", 0, 10), iterator = 10)$dense, 2)
})

test_that("a chromosome file of the wrong size is an error that names the chromosome", {
    dir <- local_many_contigs_db()
    path <- file.path(dir, "chr35")
    bytes <- readBin(path, "raw", file.size(path))
    writeBin(bytes[seq_len(length(bytes) - 4)], path)

    expect_error(
        gextract("dense", gintervals("chr1", 0, 20), iterator = 10),
        "Number of bins in track dense, chrom chr35 do not match the chromosome size"
    )

    # not a whole number of values
    writeBin(bytes[seq_len(length(bytes) - 3)], path)
    expect_error(gextract("dense", gintervals("chr1", 0, 20), iterator = 10), "Invalid format of a dense track file .*chr35")

    writeBin(bytes, path)
    expect_equal(gextract("dense", gintervals("chr1", 0, 20), iterator = 10)$dense, c(1, 1))
})

test_that("a chromosome file that is gone is an error", {
    dir <- local_many_contigs_db()
    file.remove(file.path(dir, "chr36"))
    gdb.reload()

    expect_error(gextract("dense", gintervals("chr1", 0, 20), iterator = 10), "chr36")
    expect_equal(gtrack.info("dense")$size.in.bytes, sum(file.size(file.path(dir, paste0("chr", setdiff(1:70, 36))))))
})
