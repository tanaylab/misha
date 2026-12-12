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

make_other_db <- function(format = "indexed") {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    fasta <- file.path(dir, "g.fa")
    writeLines(c(">c1", strrep("ACGT", 250)), fasta)
    root <- file.path(dir, "db")
    gdb.create(groot = root, fasta = fasta, format = format)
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

test_that("gwith.db lists the tracks and interval sets that the code created or removed in the outer database", {
    for (format in c("indexed", "per-chromosome")) {
        a <- make_other_db(format)
        b <- make_other_db(format)
        gsetroot(a)
        gwith.db(b, gwith.db(a, {
            gtrack.create("newt", "", "1", iterator = 100)
            gintervals.save("news", gintervals.all())
        }))
        expect_true(gtrack.exists("newt"))
        expect_true(gintervals.exists("news"))
        expect_equal(unique(gextract("newt", gintervals.all())$newt), 1)
        gwith.db(b, {
            gsetroot(a)
            gtrack.rm("newt", force = TRUE)
            gintervals.rm("news", force = TRUE)
        })
        expect_false(gtrack.exists("newt"))
        expect_false(gintervals.exists("news"))
        expect_null(gtrack.ls())
    }
})

test_that("gwith.db puts back the working directory, the datasets and the virtual tracks", {
    a <- make_other_db()
    b <- make_other_db()
    ds <- make_other_db()
    gsetroot(ds)
    gtrack.create("ds_t", "", "3", iterator = 100)
    gsetroot(a)
    gdataset.load(ds)
    gdir.create("sub")
    gdir.cd("sub")
    gtrack.create("sub_t", "", "2", iterator = 100)
    gvtrack.create("v", "sub_t", "avg")
    gwd <- .misha$GWD
    tracks <- gtrack.ls()
    datasets <- gdataset.ls()
    expect_true(normalizePath(ds) %in% datasets)
    gwith.db(b, gtrack.create("b_t", "", "4", iterator = 100))
    expect_equal(.misha$GROOT, normalizePath(a))
    expect_equal(.misha$GWD, gwd)
    expect_equal(gdataset.ls(), datasets)
    expect_equal(gtrack.ls(), tracks)
    expect_equal(gvtrack.ls(), "v")
    expect_equal(gextract("v", gintervals("c1", 0, 100))$v, 2)
    expect_error(gwith.db(b, stop("boom")), "boom")
    expect_equal(.misha$GWD, gwd)
    expect_equal(gdataset.ls(), datasets)
    expect_equal(gvtrack.ls(), "v")
})

test_that("gwith.db reopens the database when only a dataset or the working directory is gone, warning for that piece", {
    a <- make_other_db()
    b <- make_other_db()
    ds1 <- make_other_db()
    ds2 <- make_other_db()
    gsetroot(a)
    gdataset.load(ds1)
    gdataset.load(ds2)
    ws <- testthat::capture_warnings(gwith.db(b, {
        unlink(ds1, recursive = TRUE)
        gwith.db(a, gtrack.create("fresh", "", "1", iterator = 100))
    }))
    expect_length(ws, 1)
    expect_match(ws, "Cannot load the dataset .* again")
    expect_equal(.misha$GROOT, normalizePath(a))
    expect_equal(gdataset.ls(), c(normalizePath(a), normalizePath(ds2)))
    # the database was opened again: the track created in it is listed
    expect_true("fresh" %in% gtrack.ls())

    gdir.create("sub")
    gdir.cd("sub")
    ws <- testthat::capture_warnings(gwith.db(b, {
        unlink(file.path(a, "tracks", "sub"), recursive = TRUE)
        gwith.db(a, gtrack.create("fresh2", "", "1", iterator = 100))
    }))
    expect_length(ws, 1)
    expect_match(ws, "Cannot go back to the directory .*sub")
    expect_equal(.misha$GWD, file.path(normalizePath(a), "tracks"))
    expect_true(all(c("fresh", "fresh2") %in% gtrack.ls()))
    expect_equal(gdataset.ls(), c(normalizePath(a), normalizePath(ds2)))
})

test_that("gwith.db opens the database again only when its lists or a dataset's may have changed", {
    skip_on_os("windows")
    a <- make_other_db()
    b <- make_other_db()
    ds <- make_other_db()
    gsetroot(ds)
    gtrack.create("ds_t", "", "3", iterator = 100)
    gsetroot(a)
    gtrack.create("a_t", "", "2", iterator = 100)
    gdataset.load(ds)
    gvtrack.create("v", "a_t", "avg")
    withr::defer(gvtrack.clear())
    reopened <- 0
    real_gsetroot <- gsetroot
    testthat::local_mocked_bindings(gsetroot = function(groot = NULL, ...) {
        if (identical(groot, normalizePath(a))) reopened <<- reopened + 1
        real_gsetroot(groot, ...)
    }, .package = "misha")
    other_session <- function(expr) {
        job <- parallel::mcparallel(withr::with_options(list(gmultitasking = FALSE), {
            expr
            TRUE
        }))
        expect_true(isTRUE(parallel::mccollect(job)[[1]]))
    }
    tracks <- gtrack.ls()

    # nothing changed: the saved session is put back
    gwith.db(b, gtrack.create("b_t", "", "4", iterator = 100))
    expect_equal(reopened, 0)
    expect_equal(gtrack.ls(), tracks)
    expect_equal(gvtrack.ls(), "v")
    expect_equal(gextract("v", gintervals("c1", 0, 100))$v, 2)

    # another session creates a track in the database, then one in the dataset
    gwith.db(b, other_session({
        gsetroot(a)
        gtrack.create("a_t2", "", "5", iterator = 100)
    }))
    expect_equal(reopened, 1)
    expect_true("a_t2" %in% gtrack.ls())
    gwith.db(b, other_session({
        gsetroot(ds)
        gtrack.create("ds_t2", "", "6", iterator = 100)
    }))
    expect_equal(reopened, 2)
    expect_true("ds_t2" %in% gtrack.ls())
    expect_equal(gvtrack.ls(), "v")

    # a track copied in by hand with the cache marked dirty is found by the rescan
    gwith.db(b, {
        dir.create(file.path(a, "tracks", "copied.track"))
        file.copy(list.files(file.path(a, "tracks", "a_t.track"), full.names = TRUE, all.files = TRUE, no.. = TRUE), file.path(a, "tracks", "copied.track"), recursive = TRUE)
        writeLines("x", file.path(a, ".db.cache.dirty"))
    })
    expect_equal(reopened, 3)
    expect_true("copied" %in% gtrack.ls())

    # in a subdirectory, the lists are read from the directory itself
    gdir.create("sub")
    gdir.cd("sub")
    gwith.db(b, 1)
    expect_equal(reopened, 4)
})
