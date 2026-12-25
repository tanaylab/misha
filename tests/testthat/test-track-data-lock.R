# Calls that change the data files of a track in place (gtrack.modify, the conversions to the indexed format)
# take turns: each works on a copy of a file and puts it in its place.
# (start_processes(), wait_for_line(): helper-processes.R)
restore_groot_on_exit()

local_track_db <- function(format, env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    fasta <- file.path(dir, "a.fa")
    writeLines(c(">chr1", strrep("A", 200000), ">chr2", strrep("A", 200000)), fasta)
    db <- file.path(normalizePath(dir), "db")
    suppressMessages(gdb.create(db, fasta, format = format))
    suppressMessages(gsetroot(db))
    gtrack.create_dense("t", "", gintervals.all(), c(1, 1), 1, NaN)
    db
}

for (format in c("indexed", "per-chromosome")) {
    test_that(paste("modifications of parts of one track by four processes at once are all kept,", format), {
        skip_on_cran()
        skip_on_os("windows")
        db <- local_track_db(format)
        outs <- start_processes(db, 4, c(
            "part <- gintervals(c('chr1', 'chr1', 'chr2', 'chr2')[me], c(0, 1e5, 0, 1e5)[me], c(1e5, 2e5, 1e5, 2e5)[me])",
            "for (i in 1:5) gtrack.modify('t', sprintf('t * 0 + %d', 10 * i + me), part)"
        ))
        expect_false(any(startsWith(wait_for_line(outs, "done"), "error")))
        means <- gintervals.summary("t", gintervals(c("chr1", "chr1", "chr2", "chr2"), c(0, 1e5, 0, 1e5), c(1e5, 2e5, 1e5, 2e5)))$Mean
        expect_equal(means, 51:54)
        expect_length(gregexpr("gtrack.modify(", gtrack.attr.get("t", "created.by"), fixed = TRUE)[[1]], 20)
    })
}

test_that("gtrack.modify and the conversion to the indexed format wait for another process that holds the lock", {
    skip_on_cran()
    skip_on_os("windows")
    db <- local_track_db("per-chromosome")
    dir <- file.path(db, "tracks/t.track")
    outs <- start_processes(db, 1, c(
        sprintf("misha:::.gdb.with_track_data_lock(%s, {", deparse(dir)), "cat('locked\\n'); Sys.sleep(3)", "})"
    ))
    wait_for_line(outs, "locked")
    expect_equal(system.time(gtrack.modify("t", "t + 1"))[["elapsed"]] > 1, TRUE)
    expect_equal(gsummary("t")[["Mean"]], 2)

    outs <- start_processes(db, 1, c(
        sprintf("misha:::.gdb.with_track_data_lock(%s, {", deparse(dir)), "cat('locked\\n'); Sys.sleep(3)", "})"
    ))
    wait_for_line(outs, "locked")
    expect_equal(system.time(suppressMessages(gtrack.convert_to_indexed("t")))[["elapsed"]] > 1, TRUE)
    expect_true(file.exists(file.path(dir, "track.idx")))
    expect_equal(gsummary("t")[["Mean"]], 2)
})

test_that("a long wait for the lock says so, and the lock file is not copied", {
    skip_on_cran()
    skip_on_os("windows")
    db <- local_track_db("indexed")
    dir <- file.path(db, "tracks/t.track")
    outs <- start_processes(db, 1, c(
        sprintf("misha:::.gdb.with_track_data_lock(%s, {", deparse(dir)), "cat('locked\\n'); Sys.sleep(2)", "})"
    ))
    wait_for_line(outs, "locked")
    local_mocked_bindings(.gdb.publish_wait = 0.2, .package = "misha")
    expect_message(gtrack.modify("t", "t + 1"), "Waiting for another process that changes the track")
    gtrack.copy("t", "t2")
    expect_true(file.exists(file.path(dir, .gdb.track_data_lock_name)))
    expect_false(file.exists(file.path(db, "tracks/t2.track", .gdb.track_data_lock_name)))
    expect_equal(gsummary("t2")[["Mean"]], 2)
})

test_that("the expression of gtrack.modify sees the functions of its caller", {
    db <- local_track_db("indexed")
    caller <- function() {
        add_two <- function(x) x + 2
        gtrack.modify("t", "add_two(t)")
    }
    caller()
    expect_equal(gsummary("t")[["Mean"]], 3)
})

test_that("gtrack.copy without overwrite keeps a track that another session creates meanwhile", {
    db <- local_track_db("indexed")
    gtrack.create_dense("other", "", gintervals.all(), c(7, 7), 1, NaN)
    pipeline <- .gtrack.copy.pipeline
    local_mocked_bindings(.gtrack.copy.pipeline = function(...) {
        pipeline(...)
        file.rename(file.path(db, "tracks/other.track"), file.path(db, "tracks/dest.track"))
    }, .package = "misha")
    expect_error(gtrack.copy("t", "dest"), "already exists")
    suppressMessages(gdb.reload(rescan = TRUE))
    expect_equal(gsummary("dest")[["Mean"]], 7)
})

test_that("gtrack.copy copies a track whose directories are read-only", {
    skip_on_os("windows")
    db <- local_track_db("indexed")
    gtrack.var.set("t", "v", 1:3)
    vars <- file.path(db, "tracks/t.track/vars")
    Sys.chmod(vars, "0555")
    withr::defer(Sys.chmod(c(vars, file.path(db, "tracks/t2.track/vars")), "0755"))
    gtrack.copy("t", "t2")
    expect_equal(gtrack.var.get("t2", "v"), 1:3)
    expect_equal(format(file.mode(file.path(db, "tracks/t2.track/vars"))), "550") # (the umask is 007)
})
