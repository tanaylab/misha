# Tracks and interval sets published by two R processes at once into one database, and
# publications started from code that runs inside another one. Each two-process case stops this
# process at a point of its publication (a mocked internal function), starts the other process
# there and waits for it to finish, so that without the publication lock the other process
# publishes inside this one's publication on every run; with the lock it waits for this one.
# Re-roots into databases of its own; hand this process's overlay back to the next file.
restore_groot_on_exit()

# Starts lines in another R process that loads this misha and sets db as its root; returns the
# file its output goes to. The process prints "started" once misha is loaded, "waiting" when it
# asks for a publication lock that another process holds (once), and "done" at the end.
start_other_process <- function(db, lines) {
    pkg <- find.package("misha")
    load <- if (file.exists(file.path(pkg, "Meta", "package.rds"))) {
        sprintf("suppressPackageStartupMessages(library(misha, lib.loc = %s))", deparse(dirname(pkg)))
    } else {
        sprintf("suppressMessages(pkgload::load_all(%s, quiet = TRUE, compile = FALSE, export_all = FALSE))", deparse(pkg))
    }
    report_waiting <- c(
        "local({",
        "    ns <- asNamespace('misha')",
        "    trylock <- get('.gdb.publish_trylock', ns)",
        "    waiting <- FALSE",
        "    unlockBinding('.gdb.publish_trylock', ns)",
        "    assign('.gdb.publish_trylock', function(lock, token) {",
        "        status <- trylock(lock, token)",
        "        if (status == 0 && !waiting) {",
        "            waiting <<- TRUE",
        "            cat('waiting\\n')",
        "        }",
        "        status",
        "    }, ns)",
        "})"
    )
    script <- tempfile(fileext = ".R")
    out <- tempfile(fileext = ".out")
    writeLines(c(
        load, report_waiting, sprintf("suppressMessages(gsetroot(%s))", deparse(db)), "cat('started\\n')",
        "tryCatch({", lines, "cat('published\\n')",
        "}, error = function(e) cat('error:', conditionMessage(e), '\\n'))", "cat('done\\n')"
    ), script)
    system2(file.path(R.home("bin"), "R"), c("--no-echo", "--no-save", "-f", shQuote(script)),
        stdout = out, stderr = out, wait = FALSE
    )
    out
}

# Waits until the output of the other process has a line starting with one of `what`; returns the output.
wait_for_output <- function(out, what, timeout = 120) {
    deadline <- Sys.time() + timeout
    repeat {
        lines <- if (file.exists(out)) readLines(out, warn = FALSE) else character(0)
        if (any(vapply(what, function(w) any(startsWith(lines, w)), logical(1)))) {
            return(lines)
        }
        if (Sys.time() > deadline) {
            stop(sprintf("The other process did not print '%s':\n%s", paste(what, collapse = "' or '"), paste(lines, collapse = "\n")))
        }
        Sys.sleep(0.1)
    }
}

# Starts the other process and waits until it asks for the lock this process holds (or, without
# the lock, until it is done)
run_other_process_now <- function(db, lines) {
    out <- start_other_process(db, lines)
    wait_for_output(out, c("waiting", "done"))
    out
}

# The line of the other process's error, "" if it had none
other_error <- function(lines) {
    paste(grep("^error:", lines, value = TRUE), collapse = "\n")
}

write_same <- function(value, overwrite = FALSE) {
    c(
        sprintf("w <- gtrack.writer('same', binsize = 10, overwrite = %s)", overwrite),
        sprintf("w$write('chr1', seq(0, 990, by = 10), seq(10, 1000, by = 10), rep(%d, 100))", value),
        "w$close()"
    )
}

# The hidden files of the tracks directory, the lock file and what is on its way out apart
leftovers <- function(db) {
    files <- basename(list.files(file.path(db, "tracks"), all.files = TRUE, recursive = TRUE, include.dirs = TRUE, no.. = TRUE))
    files[startsWith(files, ".") & !files %in% c(".attributes", ".attributes.lock", ".iattr.lock", ".pymisha-publish.lock") & !startsWith(files, ".trash.")]
}

save_same <- "gintervals.save('same', gintervals('chr1', 0, 100))"

same_value <- function() {
    gdb.reload()
    if (!gtrack.exists("same")) {
        return(NA)
    }
    unique(gextract("same", gintervals("chr1"), iterator = 10, colnames = "v")$v)
}

test_that("two processes writing a track of one name: the second waits for the first and finds the name taken", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer(c("first", "same"), binsize = 10)
    w$write("chr1", starts, starts + 10, matrix(1, 100, 2))
    final <- file.path(db, "tracks", "same.track")
    exists <- misha:::.gtrack.writer.exists
    out <- NULL
    # the other process writes 'same' after this writer found that it is absent
    local_mocked_bindings(.gtrack.writer.exists = function(path) {
        found <- exists(path)
        if (identical(path, final) && is.null(out)) {
            out <<- run_other_process_now(db, write_same(2))
        }
        found
    })
    w$close()
    there <- wait_for_output(out, "done")
    expect_true("waiting" %in% there, label = paste(there, collapse = "\n"))
    expect_match(other_error(there), "same already exists")
    expect_equal(same_value(), 1)
    expect_true(gtrack.exists("first"))
})

test_that("the rollback of a failed overwrite and a writer of another process: the other one waits, then publishes", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("same", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    w$close()
    w <- gtrack.writer("same", binsize = 10, overwrite = TRUE)
    w$write("chr1", starts, starts + 10, rep(2, 100))
    final <- file.path(db, "tracks", "same.track")
    trash <- misha:::.gdb.trash
    out <- NULL
    # this writer fails after publishing; the other process overwrites 'same' during the rollback
    local_mocked_bindings(
        .gdb.add_track = function(...) stop("listing failed"),
        .gdb.trash = function(path, ...) {
            if (identical(path, final) && is.null(out)) {
                out <<- run_other_process_now(db, write_same(3, overwrite = TRUE))
            }
            trash(path, ...)
        }
    )
    expect_error(w$close(), "listing failed")
    there <- wait_for_output(out, "done")
    expect_true("waiting" %in% there, label = paste(there, collapse = "\n"))
    expect_true("published" %in% there, label = paste(there, collapse = "\n"))
    expect_equal(same_value(), 3)
})

test_that("two processes saving an interval set of one name: the second waits for the first and finds the name taken", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    track <- file.path(db, "tracks", "same.track")
    exists <- misha:::.gtrack.writer.exists
    out <- NULL
    # the other process saves 'same' while this one checks the name, under the lock
    local_mocked_bindings(.gtrack.writer.exists = function(path) {
        if (identical(path, track) && is.null(out)) {
            out <<- run_other_process_now(db, save_same)
        }
        exists(path)
    })
    gintervals.save("same", gintervals("chr2", 0, 50))
    there <- wait_for_output(out, "done")
    expect_true("waiting" %in% there, label = paste(there, collapse = "\n"))
    expect_match(other_error(there), "Intervals set same already exists")
    gdb.reload()
    expect_equal(as.character(gintervals.load("same")$chrom), "chr2")
})

test_that("a track and an interval set of one name from two processes: the set waits and finds the name taken", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("same", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    final <- file.path(db, "tracks", "same.track")
    exists <- misha:::.gtrack.writer.exists
    out <- NULL
    local_mocked_bindings(.gtrack.writer.exists = function(path) {
        found <- exists(path)
        if (identical(path, final) && is.null(out)) {
            out <<- run_other_process_now(db, save_same)
        }
        found
    })
    w$close()
    there <- wait_for_output(out, "done")
    expect_true("waiting" %in% there, label = paste(there, collapse = "\n"))
    expect_match(other_error(there), "Track same already exists")
    expect_true(file.exists(final))
    expect_false(file.exists(file.path(db, "tracks", "same.interv")))
})

test_that("a close() that waits too long for another process's publication leaves the writer open", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("lost", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    release <- tempfile()
    # the other process holds the lock of the tracks directory until the file `release` is there
    out <- start_other_process(db, c(
        sprintf("misha:::.gdb.with_publish_lock(%s, {", deparse(file.path(db, "tracks", "lost.track"))),
        "    cat('locked\\n')",
        sprintf("    while (!file.exists(%s)) Sys.sleep(0.05)", deparse(release)),
        "})"
    ))
    wait_for_output(out, "locked")
    local_mocked_bindings(.gdb.publish_wait = 1)
    expect_error(w$close(), "waited 1 seconds for another process")
    expect_false(gtrack.exists("lost"))
    # the writer is open: it is closed again once the other process is done
    file.create(release)
    wait_for_output(out, "done")
    w$close()
    expect_true(all(gextract("lost", gintervals("chr1"), iterator = 10, colnames = "v")$v == 1))
    expect_equal(leftovers(db), character(0))
})

# In one process: a publication started while another one is in progress is refused.

test_that("a writer started while another one publishes is refused", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer(c("first", "same"), binsize = 10)
    w$write("chr1", starts, starts + 10, matrix(1, 100, 2))
    final <- file.path(db, "tracks", "same.track")
    exists <- misha:::.gtrack.writer.exists
    tried <- FALSE
    local_mocked_bindings(.gtrack.writer.exists = function(path) {
        if (identical(path, final) && !tried) {
            tried <<- TRUE
            expect_error(gtrack.writer("same", binsize = 10), "publication is already in progress .* in this process")
            expect_error(gintervals.save("same", gintervals("chr1", 10, 20)), "publication is already in progress .* in this process")
        }
        exists(path)
    })
    w$close()
    expect_true(tried)
    expect_equal(same_value(), 1)
    expect_true(gtrack.exists("first"))
    expect_false(gintervals.exists("same"))
    # the lock is released: the next publications go on
    expect_error(gintervals.save("same", gintervals("chr1", 10, 20)), "Track same already exists")
    gintervals.save("other", gintervals("chr1", 10, 20))
    expect_true(gintervals.exists("other"))
    expect_equal(leftovers(db), character(0))
})

test_that("a writer started during the rollback of another one is refused", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("same", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(2, 100))
    w$close()
    w <- gtrack.writer("same", binsize = 10, overwrite = TRUE)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    final <- file.path(db, "tracks", "same.track")
    trash <- misha:::.gdb.trash
    tried <- FALSE
    local_mocked_bindings(
        .gdb.add_track = function(...) stop("listing failed"),
        .gdb.trash = function(path, ...) {
            if (identical(path, final) && !tried) {
                tried <<- TRUE
                expect_error(gtrack.writer("same", binsize = 10, overwrite = TRUE), "publication is already in progress")
            }
            trash(path, ...)
        }
    )
    expect_error(w$close(), "listing failed")
    expect_true(tried)
    expect_equal(same_value(), 2)
})

test_that("an interval set saved while a writer is open stops the writer from publishing", {
    local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("same", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    gintervals.save("same", gintervals("chr1", 10, 20))
    expect_error(w$close(), "Interval same already exists")
    expect_true(gintervals.exists("same"))
    expect_false(gtrack.exists("same"))
})

# What the lock is held for, and what a failure to get it leaves.

test_that("close() holds the lock for the checks and the renames, not while it fills, syncs and writes attributes", {
    db <- local_two_chrom_db("indexed")
    starts <- seq(0, 990, by = 10)
    final <- file.path(db, "tracks", "t.track")
    free <- function() tryCatch(misha:::.gdb.with_publish_lock(final, TRUE), error = function(e) FALSE)
    fsync <- misha:::.gdb.fsync
    pack <- misha:::.gtrack.pack_per_chrom_to_indexed
    stage_attrs <- misha:::.gtrack.writer.stage_attrs
    rename <- misha:::.gtrack.writer.rename
    seen <- list()
    local_mocked_bindings(
        .gdb.fsync = function(path, recursive = FALSE) {
            if (recursive) seen$fsync <<- c(seen$fsync, free())
            fsync(path, recursive)
        },
        .gtrack.pack_per_chrom_to_indexed = function(...) {
            seen$pack <<- c(seen$pack, free())
            pack(...)
        },
        .gtrack.writer.stage_attrs = function(...) {
            seen$attrs <<- c(seen$attrs, free())
            stage_attrs(...)
        },
        .gtrack.writer.rename = function(from, to) {
            seen$rename <<- c(seen$rename, free())
            rename(from, to)
        }
    )
    w <- gtrack.writer("t", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    w$close(attrs = list(owner = "me"))
    expect_equal(seen, list(pack = TRUE, attrs = TRUE, fsync = TRUE, rename = FALSE))
    expect_true(file.exists(file.path(final, "track.idx")))
    expect_equal(gtrack.attr.get("t", "owner"), "me")
})

test_that("gintervals.save writes the set before it takes the lock", {
    db <- local_two_chrom_db()
    final <- file.path(db, "tracks", "s.interv")
    free <- function() tryCatch(misha:::.gdb.with_publish_lock(final, TRUE), error = function(e) FALSE)
    save_file <- misha:::.gintervals.save_file
    rename <- misha:::.gtrack.writer.rename
    seen <- list()
    local_mocked_bindings(
        .gintervals.save_file = function(filename, intervs) {
            seen$write <<- free()
            expect_false(identical(filename, final))
            save_file(filename, intervs)
        },
        .gtrack.writer.rename = function(from, to) {
            seen$rename <<- free()
            rename(from, to)
        }
    )
    gintervals.save("s", gintervals("chr1", 10, 20))
    expect_equal(seen, list(write = TRUE, rename = FALSE))
    expect_equal(gintervals.load("s")$start, 10)
    expect_equal(leftovers(db), character(0))
})

test_that("a big interval set is built under another name and renamed into place", {
    db <- local_two_chrom_db()
    withr::local_options(gmax.data.size = 20)
    intervs <- gintervals(rep(c("chr1", "chr2"), each = 30), rep(seq(0, 290, by = 10), 2), rep(seq(5, 295, by = 10), 2))
    gintervals.save("big", intervs)
    expect_true(dir.exists(file.path(db, "tracks", "big.interv")))
    expect_equal(gintervals.ls(), "big")
    gdb.reload()
    expect_equal(gintervals.ls(), "big")
    withr::local_options(gmax.data.size = 1e7)
    expect_equal(nrow(gintervals.load("big")), 60)
    expect_equal(setdiff(list.files(file.path(db, "tracks"), all.files = TRUE, no.. = TRUE), ".pymisha-publish.lock"), "big.interv")
    expect_error(gintervals.save("big", intervs), "already exists")
})

test_that("a close() from inside another publication leaves the writer open", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("t", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    misha:::.gdb.with_publish_lock(file.path(db, "tracks", "t.track"), {
        expect_error(w$close(), "already in progress .* in this process")
    })
    expect_false(gtrack.exists("t"))
    w$close()
    expect_true(gtrack.exists("t"))
    expect_error(w$close(), "closed")

    w <- gtrack.writer("u", binsize = 10)
    misha:::.gdb.with_publish_lock(file.path(db, "tracks", "u.track"), {
        expect_error(w$close(), "already in progress")
    })
    expect_true(w$abort())
    expect_equal(leftovers(db), character(0))
})

test_that("a lock that was taken is released when the code that asked for it fails before it knows", {
    db <- local_two_chrom_db()
    final <- file.path(db, "tracks", "t.track")
    trylock <- misha:::.gdb.publish_trylock
    testthat::with_mocked_bindings(
        expect_error(misha:::.gdb.with_publish_lock(final, TRUE), "interrupted"),
        .gdb.publish_trylock = function(lock, token) {
            trylock(lock, token)
            stop("interrupted")
        }
    )
    local_mocked_bindings(.gdb.publish_wait = 1)
    expect_true(misha:::.gdb.with_publish_lock(final, TRUE))
})

test_that("a tracks directory whose lock cannot be opened fails with a clear error", {
    skip_on_os("windows")
    skip_if(Sys.info()[["user"]] == "root")
    db <- local_two_chrom_db()
    dir <- file.path(db, "tracks", "ro")
    dir.create(dir)
    Sys.chmod(file.path(db, "tracks"), "0555")
    Sys.chmod(dir, "0555")
    withr::defer({
        Sys.chmod(file.path(db, "tracks"), "0755")
        Sys.chmod(dir, "0755")
    })
    expect_equal(misha:::.gdb.publish_lock_path(file.path(dir, "t.track")), file.path(normalizePath(dir), ".pymisha-publish.lock"))
    expect_error(
        misha:::.gdb.with_publish_lock(file.path(dir, "t.track"), TRUE),
        "Cannot publish into .*ro: Failed to open the lock file"
    )
})

# Old copies that a killed writer left, and names of the other kind.

test_that("gintervals.save puts back the old copy a killed writer left before it accepts the name", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("same", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    w$close()
    final <- file.path(db, "tracks", "same.track")
    # as a writer killed between moving the old track aside and renaming the new one in
    file.rename(final, file.path(db, "tracks", ".same.track.replaced.12345"))
    gdb.reload()
    expect_false(gtrack.exists("same"))
    expect_error(gintervals.save("same", gintervals("chr1", 10, 20)), "Track same already exists")
    expect_true(gtrack.exists("same"))
    expect_false(gintervals.exists("same"))
    expect_equal(same_value(), 1)
    expect_equal(leftovers(db), character(0))
})

test_that("an old copy is not put back over the name of an interval set", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("same", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    w$close()
    final <- file.path(db, "tracks", "same.track")
    aside <- file.path(db, "tracks", ".same.track.replaced.12345.0a1b2c3d") # PyMisha's name of an old copy
    file.rename(final, aside)
    # a set saved under the name by a version that did not look for old copies
    saveRDS(gintervals("chr1", 10, 20), file.path(db, "tracks", "same.interv"))
    gdb.reload()
    expect_error(gtrack.writer("same", binsize = 10, overwrite = TRUE), "Interval same already exists")
    expect_false(file.exists(final))
    expect_true(dir.exists(aside))
    # once the set is gone the track is put back
    gintervals.rm("same", force = TRUE)
    w <- gtrack.writer("same", binsize = 10, overwrite = TRUE)
    w$abort()
    expect_equal(same_value(), 1)
})

test_that("a rollback that cannot put the old track back keeps it and names where", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("same", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    w$close()
    w <- gtrack.writer("same", binsize = 10, overwrite = TRUE)
    w$write("chr1", starts, starts + 10, rep(2, 100))
    final <- file.path(db, "tracks", "same.track")
    aside <- file.path(db, "tracks", sprintf(".same.track.replaced.%d", Sys.getpid()))
    rename <- misha:::.gtrack.writer.rename
    failed <- FALSE
    testthat::with_mocked_bindings(
        err <- tryCatch(w$close(), error = function(e) conditionMessage(e)),
        .gdb.add_track = function(...) stop("listing failed"),
        # the rename that puts the old copy back fails once
        .gtrack.writer.rename = function(from, to) {
            if (identical(from, aside) && !failed) {
                failed <<- TRUE
                return(FALSE)
            }
            rename(from, to)
        }
    )
    expect_true(failed)
    expect_match(err, "listing failed")
    expect_match(err, sprintf("The previous copy of track same could not be put back: it is kept at %s", aside), fixed = TRUE)
    # the old data is still there, under the hidden name, and the next writer puts it back
    expect_true(dir.exists(aside))
    expect_false(file.exists(final))
    w <- gtrack.writer("same", binsize = 10, overwrite = TRUE)
    w$abort()
    expect_equal(same_value(), 1)
    expect_false(dir.exists(aside))
})
