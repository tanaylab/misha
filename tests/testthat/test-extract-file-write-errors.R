# A text file on a full disk: also the lines that the stream writes only when it is closed

test_that("gextract(file = ) and gtrack.array.extract(file = ) report a failed write of a small file", {
    skip_if_not(file.exists("/dev/full"), "no /dev/full")
    restore_groot_on_exit()
    db <- tempfile("full_disk_")
    create_test_db(db, data.frame(chrom = "chr1", size = 10000))
    withr::defer(unlink(db, recursive = TRUE))
    suppressMessages(gsetroot(db))
    gtrack.create_sparse("sparse", "x", gintervals("chr1", c(0, 100), c(50, 150)), c(1, 2))
    values <- withr::local_tempfile()
    writeLines(c("chrom\tstart\tend\ta\tb", "chr1\t0\t50\t1\t2", "chr1\t100\t150\t3\t4"), values)
    gtrack.array.import("array", "x", values)

    scope <- gintervals("chr1", 0, 500)
    expect_error(gextract("sparse", scope, iterator = 100, file = "/dev/full"), "Failed to write to file /dev/full")
    expect_error(gtrack.array.extract("array", NULL, scope, file = "/dev/full"), "Failed to write to file /dev/full")

    out <- withr::local_tempfile()
    gtrack.array.extract("array", NULL, scope, file = out)
    expect_equal(read.delim(out)$b, c(2, 4))
})
