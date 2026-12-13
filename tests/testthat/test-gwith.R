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

test_that("gwith.db raises a time limit reached while it opens the database again, not a warning", {
    gdb.init_examples()
    outer <- .misha$GROOT
    other <- make_other_db()
    limit <- gettext("reached elapsed time limit", domain = "R")
    # gsetroot fails with `msg` when gwith.db opens the outer database again
    run <- function(msg) {
        env <- environment()
        gwith.db(other, local_mocked_bindings(gsetroot = function(...) stop(msg), .env = env))
    }
    # the message as gsetroot() wraps it
    expect_error(expect_no_warning(run(paste("Failed to read chrom_sizes.txt:", limit))), limit, fixed = TRUE)
    expect_equal(.misha$GROOT, outer)
    expect_true("chr1" %in% as.character(gintervals.all()$chrom))
    # another error is a warning, as before
    expect_warning(run("boom"), "Cannot open the database .* again \\(boom\\)")
    expect_equal(.misha$GROOT, outer)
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

test_that("gwith.db leaves the session as opening the database again would, also when its lists were older than the cache on entry", {
    skip_on_os("windows")
    # what the session holds that opening the database again sets
    state <- function() {
        list(
            tracks = gtrack.ls(), intervals = gintervals.ls(), allgenome = .misha$ALLGENOME,
            alias = .misha$CHROM_ALIAS, chroms = as.character(gintervals.all()$chrom), vtracks = gvtrack.ls()
        )
    }
    reopened_state <- function() {
        groot <- .misha$GROOT
        vt <- .misha$GVTRACKS
        gsetroot(groot)
        assign("GVTRACKS", vt, envir = .misha)
        state()
    }
    other_session <- function(expr) {
        job <- parallel::mcparallel(withr::with_options(list(gmultitasking = FALSE), {
            expr
            TRUE
        }))
        expect_true(isTRUE(parallel::mccollect(job)[[1]]))
    }
    withr::defer(gvtrack.clear())

    # another session created a track after this one opened the database
    a <- make_other_db()
    b <- make_other_db()
    gsetroot(a)
    gvtrack.create("v", "DNA", "kmer.count", kmer = "A")
    other_session({
        gsetroot(a)
        gtrack.create("ext1", "", "5", iterator = 100)
    })
    expect_false("ext1" %in% gtrack.ls())
    gwith.db(b, 1)
    expect_true("ext1" %in% gtrack.ls())
    expect_identical(state(), reopened_state())

    # gmulticontig.2d.threshold changed inside the block
    withr::with_options(list(gmulticontig.2d.threshold = NULL), {
        gsetroot(a)
        expect_true(is.data.frame(.misha$ALLGENOME[[2]]))
        gwith.db(b, options(gmulticontig.2d.threshold = 0))
        expect_false(is.data.frame(.misha$ALLGENOME[[2]]))
        expect_identical(state(), reopened_state())
    })

    # chrom_sizes.txt rewritten with the same size and time: its chromosome renamed
    dir <- withr::local_tempdir()
    writeLines(c(">c1", strrep("ACGT", 250)), file.path(dir, "g.fa"))
    p <- file.path(dir, "db")
    gdb.create(groot = p, fasta = file.path(dir, "g.fa"), format = "per-chromosome")
    gsetroot(p)
    f <- file.path(p, "chrom_sizes.txt")
    chrom <- strsplit(readLines(f), "\t")[[1]][1]
    renamed <- paste0(substr(chrom, 1, nchar(chrom) - 1), "z")
    gwith.db(b, {
        mt <- file.mtime(f)
        seqf <- list.files(file.path(p, "seq"), pattern = paste0(chrom, "\\.seq$"), full.names = TRUE)
        file.rename(seqf, sub(paste0(chrom, "\\.seq$"), paste0(renamed, ".seq"), seqf))
        writeLines(sub(chrom, renamed, readLines(f), fixed = TRUE), f)
        Sys.setFileTime(f, mt)
    })
    expect_true(any(grepl("z$", as.character(gintervals.all()$chrom))))
    expect_identical(state(), reopened_state())
})
