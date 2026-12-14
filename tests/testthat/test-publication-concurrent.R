# Tracks and interval sets published by two R processes at once into one database, and
# publications started from code that runs inside another one. Each two-process case stops this
# process at a point of its publication (a mocked internal function), starts the other process
# there and waits for it to finish, so that without the publication lock the other process
# publishes inside this one's publication on every run; with the lock it waits for this one.
# Re-roots into databases of its own; hand this process's overlay back to the next file.
restore_groot_on_exit()

# Starts lines in another R process that loads this misha and sets db as its root; returns the
# file its output goes to. The process prints "started" once misha is loaded and "done" at the end.
start_other_process <- function(db, lines) {
    pkg <- find.package("misha")
    load <- if (file.exists(file.path(pkg, "Meta", "package.rds"))) {
        sprintf("suppressPackageStartupMessages(library(misha, lib.loc = %s))", deparse(dirname(pkg)))
    } else {
        sprintf("suppressMessages(pkgload::load_all(%s, quiet = TRUE, compile = FALSE, export_all = FALSE))", deparse(pkg))
    }
    script <- tempfile(fileext = ".R")
    out <- tempfile(fileext = ".out")
    writeLines(c(
        load, sprintf("suppressMessages(gsetroot(%s))", deparse(db)), "cat('started\\n')",
        "tryCatch({", lines, "cat('published\\n')",
        "}, error = function(e) cat('error:', conditionMessage(e), '\\n'))", "cat('done\\n')"
    ), script)
    system2(file.path(R.home("bin"), "R"), c("--no-echo", "--no-save", "-f", shQuote(script)),
        stdout = out, stderr = out, wait = FALSE
    )
    out
}

# Waits until the output of the other process has a line starting with `what`; returns the output.
wait_for_output <- function(out, what, timeout = 120) {
    deadline <- Sys.time() + timeout
    repeat {
        lines <- if (file.exists(out)) readLines(out, warn = FALSE) else character(0)
        if (any(startsWith(lines, what))) {
            return(lines)
        }
        if (Sys.time() > deadline) {
            stop(sprintf("The other process did not print '%s':\n%s", what, paste(lines, collapse = "\n")))
        }
        Sys.sleep(0.1)
    }
}

# Starts the other process and waits until it is done, or for 5 s once it has loaded misha: time
# enough to publish, unless it waits for this process to end its publication
run_other_process_now <- function(db, lines) {
    out <- start_other_process(db, lines)
    wait_for_output(out, "started")
    try(wait_for_output(out, "done", timeout = 5), silent = TRUE)
    out
}

write_same <- function(value, overwrite = FALSE) {
    c(
        sprintf("w <- gtrack.writer('same', binsize = 10, overwrite = %s)", overwrite),
        sprintf("w$write('chr1', seq(0, 990, by = 10), seq(10, 1000, by = 10), rep(%d, 100))", value),
        "w$close()"
    )
}

save_same <- "gintervals.save('same', gintervals('chr1', 0, 100))"

same_value <- function() {
    gdb.reload()
    if (!gtrack.exists("same")) {
        return(NA)
    }
    unique(gextract("same", gintervals("chr1"), iterator = 10, colnames = "v")$v)
}

test_that("two processes writing a track of one name: one publishes it, the other fails, nothing is lost", {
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
    here <- tryCatch(w$close(), error = function(e) e)
    there <- wait_for_output(out, "done")
    published_here <- !inherits(here, "error")
    published_there <- "published" %in% there
    expect_true(xor(published_here, published_there), label = paste(c(format(here), there), collapse = "\n"))
    expect_equal(same_value(), if (published_here) 1 else 2)
    expect_equal(gtrack.exists("first"), published_here)
})

test_that("the rollback of a failed overwrite and a writer of another process: the last one published stays", {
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
        .gtrack_set_created_attrs = function(...) stop("attributes failed"),
        .gdb.trash = function(path, ...) {
            if (identical(path, final) && is.null(out)) {
                out <<- run_other_process_now(db, write_same(3, overwrite = TRUE))
            }
            trash(path, ...)
        }
    )
    expect_error(w$close(), "attributes failed")
    there <- wait_for_output(out, "done")
    expect_true("published" %in% there, label = paste(there, collapse = "\n"))
    expect_equal(same_value(), 3)
})

test_that("two processes saving an interval set of one name: one saves it, the other fails", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    save_file <- misha:::.gintervals.save_file
    out <- NULL
    local_mocked_bindings(.gintervals.save_file = function(filename, intervs) {
        if (is.null(out)) {
            out <<- run_other_process_now(db, save_same)
        }
        save_file(filename, intervs)
    })
    here <- tryCatch(gintervals.save("same", gintervals("chr2", 0, 50)), error = function(e) e)
    there <- wait_for_output(out, "done")
    saved_here <- !inherits(here, "error")
    saved_there <- "published" %in% there
    expect_true(xor(saved_here, saved_there), label = paste(c(format(here), there), collapse = "\n"))
    gdb.reload()
    expect_equal(as.character(gintervals.load("same")$chrom), if (saved_here) "chr2" else "chr1")
})

test_that("a track and an interval set of one name from two processes: only one is published", {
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
    here <- tryCatch(w$close(), error = function(e) e)
    there <- wait_for_output(out, "done")
    expect_true(xor(!inherits(here, "error"), "published" %in% there), label = paste(c(format(here), there), collapse = "\n"))
    expect_false(file.exists(final) && file.exists(file.path(db, "tracks", "same.interv")))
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
            expect_error(gtrack.writer("same", binsize = 10), "publication is already in progress")
            expect_error(gintervals.save("same", gintervals("chr1", 10, 20)), "publication is already in progress")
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
        .gtrack_set_created_attrs = function(...) stop("attributes failed"),
        .gdb.trash = function(path, ...) {
            if (identical(path, final) && !tried) {
                tried <<- TRUE
                expect_error(gtrack.writer("same", binsize = 10, overwrite = TRUE), "publication is already in progress")
            }
            trash(path, ...)
        }
    )
    expect_error(w$close(), "attributes failed")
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
