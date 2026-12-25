# Two conversions of one database, track or interval set to the indexed format at once. Without the
# locks, the second one packs the files that the first one removes, and the data is lost.
restore_groot_on_exit()

chroms <- c("chr1", "chr2", "chr3")

make_convert_db <- function(env = parent.frame()) {
    db <- withr::local_tempdir(.local_envir = env)
    dir.create(file.path(db, "tracks"))
    dir.create(file.path(db, "seq"))
    for (i in seq_along(chroms)) {
        cat(strrep(c("ACGT", "GGCA", "TTAC")[i], 250), file = file.path(db, "seq", paste0(chroms[i], ".seq")))
    }
    writeLines(paste0(chroms, "\t1000"), file.path(db, "chrom_sizes.txt"))
    gsetroot(db)
    db
}

test_that("a genome converted by another process meanwhile is left as it is", {
    db <- make_convert_db()
    before <- gseq.extract(gintervals(chroms))
    # the other conversion runs after this one looked at the database, as when the user is asked
    # (the other process has the mock too, and has to go on with its conversion)
    calls <- 0
    local_mocked_bindings(.gdb.convert_to_indexed.get_confirmation = function(...) {
        calls <<- calls + 1
        if (calls == 1) {
            job <- parallel::mcparallel(suppressMessages(gdb.convert_to_indexed(groot = db, remove_old_files = TRUE, force = TRUE)))
            parallel::mccollect(job)
        }
        TRUE
    }, .package = "misha")
    suppressMessages(gdb.convert_to_indexed(groot = db, remove_old_files = TRUE, force = TRUE))
    expect_setequal(list.files(file.path(db, "seq")), c("genome.seq", "genome.idx"))
    gsetroot(db)
    expect_equal(gseq.extract(gintervals(chroms)), before)
})

test_that("a genome that another process is converting is waited for, then refused, unchanged", {
    db <- make_convert_db()
    files <- list.files(file.path(db, "seq"))
    ready <- tempfile()
    job <- parallel::mcparallel(misha:::.gdb.with_genome_lock(db, {
        file.create(ready)
        Sys.sleep(60)
    }))
    withr::defer({
        tools::pskill(job$pid, tools::SIGKILL)
        suppressWarnings(parallel::mccollect(job))
    })
    while (!file.exists(ready)) Sys.sleep(0.05)
    local_mocked_bindings(.gdb.publish_wait = 0.3, .package = "misha")
    expect_error(
        suppressMessages(gdb.convert_to_indexed(groot = db, remove_old_files = TRUE, force = TRUE)),
        "Another process is converting the genome"
    )
    expect_equal(list.files(file.path(db, "seq")), files)
})

test_that("a failed conversion removes only its own files", {
    db <- make_convert_db()
    seq_path <- file.path(db, "seq", "genome.seq")
    gcall <- misha:::.gcall
    local_mocked_bindings(.gcall = function(...) {
        if (identical(..1, "gseq_multifasta_import")) {
            # as a version that takes no lock may write it
            writeLines("of another conversion", seq_path)
            stop("failed")
        }
        gcall(...)
    }, .package = "misha")
    expect_error(suppressMessages(gdb.convert_to_indexed(groot = db, remove_old_files = TRUE, force = TRUE)), "failed")
    expect_equal(readLines(seq_path), "of another conversion")
    expect_setequal(list.files(file.path(db, "seq")), c("genome.seq", paste0(chroms, ".seq")))
})

# Runs convert() with the same conversion run by another process between its look at the index and its
# lock, which the function `lock` takes
convert_twice <- function(convert, lock) {
    with_lock <- getFromNamespace(lock, "misha")
    first <- TRUE
    mock <- function(path, expr) {
        if (first) {
            first <<- FALSE
            parallel::mccollect(parallel::mcparallel(suppressMessages(convert())))
        }
        with_lock(path, expr)
    }
    do.call(local_mocked_bindings, c(setNames(list(mock), lock), .package = "misha"))
    suppressMessages(convert())
}

test_that("a track converted by another process meanwhile keeps its values", {
    withr::local_options(gmulticontig.indexed_format = FALSE)
    make_convert_db()
    iv <- gintervals(chroms, 100, 200)
    iv2 <- gintervals.2d(chroms, 100, 200, chroms, 100, 200)
    gtrack.create_sparse("t1", "", iv, 1:3)
    gtrack.2d.create("t2", "", iv2, 1:3)
    convert_twice(function() gtrack.convert_to_indexed("t1"), ".gdb.with_track_data_lock")
    convert_twice(function() gtrack.2d.convert_to_indexed("t2", remove.old = TRUE), ".gdb.with_track_data_lock")
    for (track in c("t1", "t2")) {
        expect_true(file.exists(file.path(misha:::.track_dir(track), "track.idx")))
    }
    expect_equal(gextract("t1", iv, iterator = iv)$t1, 1:3)
    expect_equal(gextract("t2", iv2, iterator = iv2)$t2, 1:3)
})

test_that("an interval set converted by another process meanwhile keeps its intervals", {
    make_convert_db()
    iv <- gintervals(chroms, 100, 200)
    iv2 <- gintervals.2d(chroms, 100, 200, chroms, 100, 200)
    withr::with_options(list(gmax.data.size = 2, gbig.intervals.size = 2), {
        gintervals.save("s1", iv)
        gintervals.save("s2", iv2)
        gintervals.save("s3", iv)
    })
    convert_twice(function() gintervals.convert_to_indexed("s1", remove.old = TRUE), ".gdb.with_conversion_lock")
    convert_twice(function() gintervals.2d.convert_to_indexed("s2", remove.old = TRUE), ".gdb.with_conversion_lock")
    expect_true(file.exists(file.path(misha:::.intervals_dir("s1"), "intervals.idx")))
    expect_equal(gintervals.load("s1")$start, rep(100, 3))
    expect_equal(gintervals.load("s2")$start1, rep(100, 3))

    # a set whose files are gone is not packed as an empty one
    unlink(file.path(misha:::.intervals_dir("s3"), chroms))
    expect_error(gintervals.convert_to_indexed("s3"), "no per-chromosome files")
    expect_false(file.exists(file.path(misha:::.intervals_dir("s3"), "intervals.idx")))
})

test_that("gdir.rm() of a link named with a slash removes only the link", {
    db <- make_convert_db()
    outside <- withr::local_tempdir()
    writeLines("a", file.path(outside, "keep.txt"))
    for (name in c("lnk", "lnk/", "lnk//")) {
        file.symlink(outside, file.path(db, "tracks", "lnk"))
        gdir.rm(name, recursive = TRUE, force = TRUE)
        expect_equal(list.files(outside), "keep.txt")
        expect_equal(Sys.readlink(file.path(db, "tracks", "lnk")), NA_character_)
    }
})

test_that("gtrack.mv() keeps a track created in the directory it leaves empty", {
    db <- make_convert_db()
    dir.create(file.path(db, "tracks", "a"))
    gtrack.create_sparse("a.t1", "", gintervals("chr1", 0, 100), 1)
    # the other track appears between the look at the directory and its removal
    remove <- base::file.remove
    local_mocked_bindings(file.remove = function(...) {
        if (identical(basename(..1), "a")) {
            dir.create(file.path(..1, "t2.track"))
        }
        remove(...)
    }, .package = "base")
    gtrack.mv("a.t1", "t1")
    expect_true(dir.exists(file.path(db, "tracks", "a", "t2.track")))
})

test_that("gdb.create() of another database keeps the aliases of chrom_aliases.tsv", {
    db <- make_convert_db()
    writeLines(c("canonical\talias\tsource", "chr1\tNC_1\trefseq"), file.path(db, "chrom_aliases.tsv"))
    gsetroot(db)
    expect_equal(as.character(gintervals("NC_1", 0, 10)$chrom), "chr1")
    td <- withr::local_tempdir()
    writeLines(c(">chrZ", "ACGT"), file.path(td, "x.fa"))
    gdb.create(file.path(td, "new"), file.path(td, "x.fa"))
    expect_equal(as.character(gintervals("NC_1", 0, 10)$chrom), "chr1")
})

test_that("gtrack.attr.import() of a missing value removes the attribute", {
    make_convert_db()
    gtrack.create_sparse("t1", "", gintervals("chr1", 0, 100), 1)
    gtrack.attr.set("t1", "note", "x")
    gtrack.attr.import(data.frame(note = NA_character_, row.names = "t1"))
    expect_equal(gtrack.attr.get("t1", "note"), "")
})

test_that("the conversion of a track just created takes the lock of its data", {
    db <- make_convert_db()
    withr::local_options(gmulticontig.indexed_format = TRUE)
    locked <- character(0)
    with_lock <- misha:::.gdb.with_track_data_lock
    local_mocked_bindings(.gdb.with_track_data_lock = function(track_dir, expr) {
        locked <<- c(locked, basename(track_dir))
        with_lock(track_dir, expr)
    }, .package = "misha")
    suppressMessages({
        gtrack.create_sparse("t1", "", gintervals(chroms, 100, 200), 1:3)
        gtrack.convert_to_indexed("t1")
        gtrack.2d.create("t2", "", gintervals.2d(chroms, 100, 200, chroms, 100, 200), 1:3)
        gtrack.2d.convert_to_indexed("t2")
    })
    expect_equal(locked, c("t1.track", "t2.track"))
})

# A big interval set s1 with a row in each chromosome, a file for each
make_big_set <- function() {
    withr::local_options(list(gmax.data.size = 2, gbig.intervals.size = 2), .local_envir = parent.frame())
    gintervals.save("s1", gintervals(chroms, 100, 200))
}

test_that("the conversion of a set waits for an update of a set of its directory", {
    skip_on_cran()
    skip_on_os("windows")
    db <- make_convert_db()
    make_big_set()
    outs <- start_processes(db, 1, c(
        "misha:::.gdb.with_attributes_lock(file.path(.misha$GROOT, 'tracks/s1.iattr'), {", "cat('locked\\n'); Sys.sleep(3)", "})"
    ))
    wait_for_line(outs, "locked")
    expect_gt(system.time(gintervals.convert_to_indexed("s1", remove.old = TRUE))[["elapsed"]], 1)
    expect_true(file.exists(file.path(db, "tracks/s1.interv/intervals.idx")))
})

test_that("a set is converted where its directory cannot be written, with a lock file there or without", {
    skip_on_os("windows")
    db <- make_convert_db()
    tracks <- file.path(db, "tracks")
    withr::defer(Sys.chmod(tracks, "0755"))
    lock <- file.path(tracks, ".iattr.lock")
    for (with_lock_file in c(FALSE, TRUE)) {
        make_big_set()
        unlink(lock)
        if (with_lock_file) {
            file.create(lock)
            Sys.chmod(lock, "0444")
        }
        Sys.chmod(tracks, "0555")
        skip_if(file.access(tracks, 2) == 0, "the permissions do not apply to this user")
        gintervals.convert_to_indexed("s1", remove.old = TRUE)
        expect_true(file.exists(file.path(tracks, "s1.interv/intervals.idx")))
        for (chrom in chroms) expect_equal(gintervals.load("s1", chrom = chrom)$start, 100)
        Sys.chmod(tracks, "0755")
        gintervals.rm("s1", force = TRUE)
    }
})

test_that("a track and a set that one process changes while another converts them keep every change", {
    skip_on_cran()
    skip_on_os("windows")
    db <- make_convert_db()
    withr::local_options(gmulticontig.indexed_format = FALSE)
    make_big_set()
    for (track in paste0("t", 1:5)) gtrack.create_dense(track, "", gintervals(chroms), c(0, 0, 0), 1, 0)
    outs <- start_processes(db, 2, c(
        "options(gmax.data.size = 2, gbig.intervals.size = 2)",
        "for (i in 1:5) {",
        "    track <- paste0('t', i)",
        "    if (me == 1) {",
        "        for (chrom in c('chr1', 'chr2', 'chr3')) {",
        "            gtrack.modify(track, paste(track, '+ 1'), gintervals(chrom))",
        "            gintervals.update('s1', gintervals(chrom, 100 + i, 200 + i), chrom = chrom)",
        "        }",
        "    } else {",
        "        suppressMessages(gtrack.convert_to_indexed(track))",
        "        suppressMessages(gintervals.convert_to_indexed('s1', remove.old = TRUE))",
        "    }",
        "}"
    ))
    expect_false(any(startsWith(wait_for_line(outs, "done"), "error")))
    for (track in paste0("t", 1:5)) {
        expect_true(file.exists(file.path(db, "tracks", paste0(track, ".track"), "track.idx")))
        expect_equal(gsummary(track)[["Mean"]], 1)
    }
    expect_true(file.exists(file.path(db, "tracks/s1.interv/intervals.idx")))
    gsetroot(db)
    for (chrom in chroms) expect_equal(gintervals.load("s1", chrom = chrom)$start, 105)
})
