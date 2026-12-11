restore_groot_on_exit()

test_that("gwith.vtracks removes created virtual tracks and restores replaced and changed ones", {
    gdb.init_examples()
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    gvtrack.create("keep", "dense_track", "avg")
    gvtrack.create("shadowed", "dense_track", "avg")
    gwith.vtracks({
        gvtrack.create("tmp", "dense_track", "max")
        gvtrack.create("shadowed", "dense_track", "min")
        gvtrack.iterator("keep", sshift = -10, eshift = 10)
        expect_setequal(gvtrack.ls(), c("keep", "shadowed", "tmp"))
    })
    expect_setequal(gvtrack.ls(), c("keep", "shadowed"))
    expect_equal(gvtrack.info("shadowed")$func, "avg")
    expect_null(gvtrack.info("keep")$itr)
})

test_that("gwith.vtracks restores removed virtual tracks when the code fails", {
    gdb.init_examples()
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    gvtrack.create("v", "dense_track", "avg")
    expect_error(gwith.vtracks({
        gvtrack.rm("v")
        gvtrack.create("tmp", "dense_track", "max")
        stop("boom")
    }), "boom")
    expect_equal(gvtrack.ls(), "v")
})

test_that("gwith.vtracks returns the value of the code", {
    gdb.init_examples()
    gvtrack.clear()
    iv <- gintervals(1, 0, 10000)
    got <- gwith.vtracks({
        gvtrack.create("v_avg", "dense_track", "avg")
        gextract("v_avg", iv, iterator = 1000)
    })
    want <- gextract("dense_track", iv, iterator = 1000)
    expect_equal(got$v_avg, want$dense_track)
    expect_null(gvtrack.ls())
})

make_other_db <- function() {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    fasta <- file.path(dir, "g.fa")
    writeLines(c(">c1", strrep("ACGT", 250)), fasta)
    root <- file.path(dir, "db")
    gdb.create(groot = root, fasta = fasta, format = "indexed")
    root
}

test_that("gwith.db switches to another database and restores the session", {
    gdb.init_examples()
    outer <- .misha$GROOT
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    gvtrack.create("outer_v", "dense_track", "avg")
    other <- make_other_db()
    res <- gwith.db(other, {
        expect_equal(as.character(gintervals.all()$chrom), "c1")
        expect_null(gvtrack.ls())
        nrow(gintervals.all())
    })
    expect_equal(res, 1)
    expect_equal(.misha$GROOT, outer)
    expect_true("chr1" %in% as.character(gintervals.all()$chrom))
    expect_equal(gvtrack.ls(), "outer_v")
})

test_that("gwith.db restores the session when the code fails", {
    gdb.init_examples()
    outer <- .misha$GROOT
    other <- make_other_db()
    expect_error(gwith.db(other, stop("boom")), "boom")
    expect_equal(.misha$GROOT, outer)
    expect_true("chr1" %in% as.character(gintervals.all()$chrom))
})

test_that("gwith.db refuses a missing directory and changes nothing", {
    gdb.init_examples()
    outer <- .misha$GROOT
    expect_error(gwith.db(file.path(tempdir(), "no_such_db"), 1), "does not exist")
    expect_equal(.misha$GROOT, outer)
})

test_that("gwith.db on the current database only evaluates the code", {
    gdb.init_examples()
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    gwith.db(.misha$GROOT, gvtrack.create("inside", "dense_track", "avg"))
    expect_equal(gvtrack.ls(), "inside")
})
