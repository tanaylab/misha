# Updates of the attributes of a track or an interval set, and of a small interval set, by several
# processes: each reads the file under a lock, changes it and writes it, so that none is lost.
restore_groot_on_exit()

local_locks_db <- function(env = parent.frame()) {
    withr::local_options(gmultitasking = FALSE, .local_envir = env)
    dir <- withr::local_tempdir(.local_envir = env)
    db <- file.path(normalizePath(dir), "db")
    create_test_db(db, chrom_sizes = data.frame(chrom = c("chr1", "chr2"), size = c(10000, 10000)))
    gdb.init(db)
    gtrack.create_sparse("sp", "", gintervals("chr1", 0, 10), 1)
    gtrack.create_sparse("sp2", "", gintervals("chr1", 0, 10), 1)
    gintervals.save("small", gintervals(c("chr1", "chr2"), 0, 10))
    db
}

# Starts n R processes that load this misha, open db and wait for one another; process number `me` then
# evaluates `lines`. Returns the files their output goes to: "done" at the end.
start_processes <- function(db, n, lines) {
    pkg <- find.package("misha")
    load <- if (file.exists(file.path(pkg, "Meta", "package.rds"))) {
        sprintf("suppressPackageStartupMessages(library(misha, lib.loc = %s))", deparse(dirname(pkg)))
    } else {
        sprintf("suppressMessages(pkgload::load_all(%s, quiet = TRUE, compile = FALSE, export_all = FALSE))", deparse(pkg))
    }
    ready <- withr::local_tempfile(.local_envir = parent.frame())
    dir.create(ready)
    vapply(seq_len(n), function(me) {
        script <- tempfile(fileext = ".R")
        out <- tempfile(fileext = ".out")
        writeLines(c(
            load, sprintf("suppressMessages(gsetroot(%s))", deparse(db)), sprintf("me <- %d", me),
            sprintf("invisible(file.create(file.path(%s, me)))", deparse(ready)),
            sprintf("while (length(list.files(%s)) < %d) Sys.sleep(0.01)", deparse(ready), n),
            "tryCatch({", lines, "}, error = function(e) cat('error:', conditionMessage(e), '\\n'))", "cat('done\\n')"
        ), script)
        system2(file.path(R.home("bin"), "R"), c("--no-echo", "--no-save", "-f", shQuote(script)),
            stdout = out, stderr = out, wait = FALSE
        )
        out
    }, character(1))
}

wait_for_line <- function(outs, line, timeout = 120) {
    deadline <- Sys.time() + timeout
    for (out in outs) {
        repeat {
            lines <- if (file.exists(out)) readLines(out, warn = FALSE) else character(0)
            if (line %in% lines) break
            if (Sys.time() > deadline) stop(paste(c("a process did not end:", lines), collapse = "\n"))
            Sys.sleep(0.05)
        }
    }
    unlist(lapply(outs, readLines, warn = FALSE))
}

test_that("the attributes set by eight processes at once are all kept", {
    skip_on_cran()
    skip_on_os("windows")
    db <- local_locks_db()
    outs <- start_processes(db, 8, c(
        "for (i in 1:20) {",
        "    gtrack.attr.set('sp', sprintf('w%d.%d', me, i), '1')",
        "    if (i <= 5) {",
        "        gintervals.attr.set('small', sprintf('w%d.%d', me, i), '1')",
        "        t <- data.frame(a = c('1', '1'), row.names = c('sp', 'sp2'))",
        "        names(t) <- sprintf('i%d.%d', me, i)",
        "        gtrack.attr.import(t)",
        "    }",
        "}"
    ))
    expect_false(any(startsWith(wait_for_line(outs, "done"), "error")))
    found <- names(gtrack.attr.export("sp"))
    expect_equal(sum(startsWith(found, "w")), 160)
    expect_equal(sum(startsWith(found, "i")), 40)
    expect_equal(sum(startsWith(names(gtrack.attr.export("sp2")), "i")), 40)
    expect_equal(ncol(gintervals.attr.export("small")), 40)
})

test_that("updates of two chromosomes of a small set by two processes are both kept", {
    skip_on_cran()
    skip_on_os("windows")
    db <- local_locks_db()
    outs <- start_processes(db, 2, "for (i in 1:20) gintervals.update('small', gintervals(me, 0, 100 + i), chrom = me)")
    expect_false(any(startsWith(wait_for_line(outs, "done"), "error")))
    expect_equal(gintervals.load("small")$end, c(120, 120))
})

test_that("a lock that another process holds is waited for, and then an error; readers do not wait", {
    skip_on_cran()
    skip_on_os("windows")
    db <- local_locks_db()
    release <- withr::local_tempfile()
    outs <- start_processes(db, 1, c(
        "misha:::.gdb.with_attributes_lock(file.path(.misha$GWD, 'sp.track/.attributes'),",
        "    misha:::.gdb.with_attributes_lock(file.path(.misha$GWD, 'small.iattr'), {",
        "        cat('locked\\n')",
        sprintf("        while (!file.exists(%s)) Sys.sleep(0.01)", deparse(release)),
        "    }))"
    ))
    wait_for_line(outs, "locked")
    local({
        local_mocked_bindings(.gdb.publish_wait = 0.2, .package = "misha")
        busy <- "Another process keeps the lock of the attributes at .*/tracks.*: waited 0.2 seconds"
        expect_error(gtrack.attr.set("sp", "note", "a"), busy)
        expect_error(gintervals.attr.set("small", "note", "a"), busy)
        expect_error(gintervals.update("small", gintervals("chr1", 5, 6), chrom = "chr1"), busy)
    })
    expect_equal(gtrack.attr.get("sp", "note"), "")
    expect_equal(gintervals.attr.get("small", "note"), "")
    system2("sh", c("-c", shQuote(sprintf("sleep 0.5; touch %s", shQuote(release)))), wait = FALSE)
    gtrack.attr.set("sp", "note", "a")
    expect_equal(gtrack.attr.get("sp", "note"), "a")
    wait_for_line(outs, "done")
})

test_that("the lock files are those PyMisha locks, in the directory of the attributes file", {
    skip_on_os("windows")
    db <- local_locks_db()
    withr::local_options(gpermissions.umask = "0007")
    unlink(file.path(db, "tracks/sp.track/.attributes.lock"))
    gtrack.attr.set("sp", "note", "a")
    gintervals.attr.set("small", "note", "a")
    withr::with_options(list(gbig.intervals.size = 10), gintervals.save("big", gintervals("chr1", 0:19, 1:20)))
    gintervals.attr.set("big", "note", "a")
    locks <- file.path(db, "tracks", c("sp.track/.attributes.lock", ".iattr.lock", "big.interv/.iattr.lock"))
    expect_equal(file.size(locks), c(0, 0, 0))
    expect_equal(format(file.mode(locks[1:2])), c("660", "660"))
    expect_equal(nrow(gintervals.load("big")), 20)
    gdb.reload()
    expect_equal(gtrack.ls(), c("sp", "sp2"))
    expect_equal(gintervals.ls(), c("big", "small"))

    # a linked file: where the link leads
    lock_path <- function(path) .Call("C_gattributes_lock_path", path, PACKAGE = "misha")
    link <- file.path(db, "tracks/linked.iattr")
    file.symlink("sp.track/x.y.iattr", link)
    expect_equal(lock_path(link), file.path(db, "tracks/sp.track/.iattr.lock"))
    expect_equal(lock_path(file.path(db, "tracks/s.iattr")), locks[2])
})

test_that("a lock file is not followed through a link", {
    skip_on_os("windows")
    db <- local_locks_db()
    lock <- file.path(db, "tracks/sp.track/.attributes.lock")
    unlink(lock)
    file.symlink(file.path(db, "elsewhere"), lock)
    expect_error(gtrack.attr.set("sp", "note", "a"), "Failed to open the lock file")
    expect_false(file.exists(file.path(db, "elsewhere")))
})

test_that("gtrack.attr.import checks every row before it writes one", {
    skip_on_os("windows")
    db <- local_locks_db()
    gdb.set_readonly_attrs("created.by")
    expect_unchanged <- function(table, error, ...) {
        before <- gtrack.attr.export()
        expect_error(gtrack.attr.import(table, ...), error)
        expect_equal(gtrack.attr.export(), before)
    }
    table <- data.frame(note = c("x", "x"), created.by = c(gtrack.attr.get("sp", "created.by"), "me"), row.names = c("sp", "sp2"))
    expect_unchanged(table, "read-only attribute created.by for track sp2")
    expect_unchanged(table, "read-only attribute created.by for track sp2", remove.others = TRUE)

    # what was exported can be imported
    exported <- gtrack.attr.export()
    exported$note <- c("1", "")
    gtrack.attr.import(exported)
    expect_equal(gtrack.attr.get("sp", "note"), "1")

    skip_if(Sys.info()[["effective_user"]] == "root", "root writes any file")
    file <- file.path(db, "tracks/sp2.track/.attributes")
    for (path in c(file, dirname(file))) {
        mode <- file.mode(path)
        Sys.chmod(path, if (path == file) "0440" else "0550", use_umask = FALSE)
        expect_unchanged(data.frame(note = c("new", "new"), row.names = c("sp", "sp2")), "Failed to write attributes file .*sp2.*Permission denied")
        # a track that the table does not change need not be writable
        exported$note <- c("2", "")
        gtrack.attr.import(exported)
        expect_equal(gtrack.attr.get("sp", "note"), "2")
        gtrack.attr.set("sp", "note", "1")
        Sys.chmod(path, mode, use_umask = FALSE)
    }

    bytes <- c(charToRaw("a"), as.raw(0), charToRaw("cut o"))
    writeBin(bytes, file)
    expect_error(gtrack.attr.import(data.frame(note = c("new", "new"), row.names = c("sp", "sp2"))), "Invalid format of attributes file")
    expect_equal(gtrack.attr.get("sp", "note"), "1")
    expect_equal(readBin(file, "raw", 100), bytes)
})

test_that("attributes that do not change are not written, and the last one removed removes the file", {
    db <- local_locks_db()
    files <- file.path(db, "tracks", c("sp.track/.attributes", "small.iattr"))
    gtrack.attr.set("sp", "note", "a")
    gintervals.attr.set("small", "note", "a")
    Sys.setFileTime(files, as.POSIXct("2020-01-01"))
    gtrack.attr.set("sp", "note", "a")
    gtrack.attr.set("sp", "other", "")
    gintervals.attr.set("small", "note", "a")
    expect_equal(as.numeric(file.mtime(files)), rep(as.numeric(as.POSIXct("2020-01-01")), 2))
    table <- data.frame(note = "", row.names = "sp")
    gtrack.attr.import(table, remove.others = TRUE)
    gintervals.attr.set("small", "note", "")
    expect_false(any(file.exists(files)))
    expect_equal(gtrack.attr.get("sp", "note"), "")
})

test_that("copies leave out the lock files and temporary files", {
    db <- local_locks_db()
    withr::with_options(list(gbig.intervals.size = 10), gintervals.save("big", gintervals("chr1", 0:19, 1:20)))
    gintervals.attr.set("big", "note", "a")
    gtrack.attr.set("sp", "note", "a")
    gtrack.var.set("sp", "v", 1)
    track <- file.path(db, "tracks/sp.track")
    file.create(file.path(track, misha:::.gdb.staging_name(".attributes")), file.path(track, "vars", misha:::.gdb.staging_name("v")))
    writers_files <- function(dir) {
        grep("[.]lock$|[.]tmp[.]", list.files(dir, all.files = TRUE, recursive = TRUE), value = TRUE)
    }
    expect_length(writers_files(track), 3)
    track2 <- file.path(db, "tracks/sp2.track")
    gtrack.attr.set("sp2", "note", "a")
    file.create(file.path(track2, misha:::.gdb.staging_name(".attributes")))
    expect_length(writers_files(track2), 2)

    gtrack.copy("sp", "copied")
    sub <- file.path(dirname(db), "sub")
    gdb.subset(sub, tracks = "sp", intervals = "big", verbose = FALSE)
    saved <- file.path(dirname(db), "saved")
    gdataset.save(saved, "", tracks = "sp2", intervals = "big")
    copies <- c(
        file.path(sub, "tracks", c("sp.track", "big.interv")),
        file.path(saved, "tracks", c("sp2.track", "big.interv"))
    )
    # (the attributes of the copy are written after it, under its own lock)
    expect_equal(setdiff(writers_files(file.path(db, "tracks/copied.track")), ".attributes.lock"), character(0))
    for (copy in copies) {
        expect_true(dir.exists(copy))
        expect_equal(writers_files(copy), character(0), info = copy)
    }
    expect_equal(gtrack.var.get("copied", "v"), 1)
    expect_equal(gtrack.attr.get("copied", "note"), "a")
})

test_that("gtrack.modify adds to created.by what is there when it writes it", {
    db <- local_locks_db()
    gtrack.create("dense", "", "1", iterator = 100)
    gtrack.modify("dense", "dense + 1", gintervals("chr1", 0, 1000))
    lines <- strsplit(gtrack.attr.get("dense", "created.by"), "\n")[[1]]
    expect_length(lines, 2)
    expect_match(lines[2], "^gtrack.modify\\(dense")
})
