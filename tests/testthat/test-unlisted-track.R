# A session lists the names of its tracks when it opens a database and at gdb.reload(). The errors that name a
# track another session created since, or one copied into tracks/ by hand, end with its directory and the
# advice to call gdb.reload(). They list nothing: the session still does not know the track.

HINT <- "is on disk but not in the track list this session read: call gdb.reload() to list it."

local_unlisted_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    db <- withr::local_tempdir(.local_envir = env)
    suppressMessages(gdb.init_examples(db))
    withr::defer(gvtrack.clear(), envir = env)
    get("GROOT", envir = .misha)
}

# A copy of track src put into a database by hand, after the session listed its tracks; returns its directory
copy_in <- function(root, name, src = "dense_track", src_root = root) {
    dst <- file.path(root, "tracks", paste0(gsub(".", "/", name, fixed = TRUE), ".track"))
    dir.create(dst, recursive = TRUE)
    src <- file.path(src_root, "tracks", paste0(src, ".track"))
    file.copy(list.files(src, full.names = TRUE, all.files = TRUE, no.. = TRUE), dst, recursive = TRUE)
    dst
}

error_message <- function(expr) {
    trimws(conditionMessage(expect_error(expr)), "right")
}

expect_ends_with <- function(message, end) {
    expect_true(endsWith(message, end), label = sprintf("\"%s\" ends with \"%s\"", message, end))
}

test_that("the errors that name a track copied in say to reload", {
    db <- local_unlisted_db()
    hint <- paste(copy_in(db, "copied"), HINT)
    hint2d <- paste(copy_in(db, "copied2d", "rects_track"), HINT)
    scope <- gintervals(1, 0, 10000)

    for (multitasking in c(FALSE, TRUE)) {
        withr::local_options(gmultitasking = multitasking)
        expect_equal(
            error_message(gextract("copied", scope)),
            paste0("Cannot implicitly determine iterator policy:\ntrack expression \"copied\" does not contain any tracks. ", hint)
        )
        expect_ends_with(error_message(gextract("copied", "copied + 1", scope)), hint)
        expect_ends_with(error_message(gscreen("copied > 0.1", scope)), hint)
        expect_ends_with(error_message(gsummary("copied", scope)), hint)
        expect_ends_with(error_message(gextract("dense_track + copied", scope)), hint)
        expect_ends_with(error_message(gextract("dense_track", scope, iterator = "copied")), hint)
        expect_ends_with(error_message(gextract("copied2d", gintervals.2d(1, 0, 1000, 1, 0, 1000))), hint2d)
    }
    expect_ends_with(error_message(gextract("dense_track", "copied")), hint)
    expect_ends_with(error_message(gtrack.create("new", "", "dense_track + copied", iterator = 100)), hint)

    expect_equal(error_message(gtrack.var.ls("copied")), paste0("Track copied does not exist. ", hint))
    expect_ends_with(error_message(gtrack.attr.get("copied", "description")), hint)
    expect_ends_with(error_message(gtrack.attr.export("copied")), hint)
    expect_ends_with(error_message(gtrack.var.get("copied", "x")), hint)
    expect_ends_with(error_message(gtrack.copy("copied", "copied_again")), hint)
    expect_ends_with(error_message(gtrack.mv("copied", "copied_again")), hint)
    expect_ends_with(error_message(gtrack.rm("copied")), hint)
    expect_ends_with(error_message(gtrack.prefetch("copied")), hint)
    expect_ends_with(error_message(gintervals.load("copied")), hint)
    expect_match(error_message(gintervals.neighbors(scope, "copied")), hint, fixed = TRUE)

    expect_match(error_message(gvtrack.create("v_copied", "copied", "avg")), hint, fixed = TRUE)
    gvtrack.create("v_dense", "dense_track", "avg")
    expect_ends_with(error_message(gvtrack.filter("v_dense", "copied")), hint)
})

test_that("the errors list nothing and gdb.reload() does", {
    db <- local_unlisted_db()
    copy_in(db, "copied")
    expect_error(gtrack.var.ls("copied"), "gdb.reload", fixed = TRUE)
    expect_false(gtrack.exists("copied"))
    expect_false("copied" %in% gtrack.ls())
    gdb.reload()
    scope <- gintervals(1, 0, 10000)
    expect_equal(gextract("copied", scope, colnames = "v"), gextract("dense_track", scope, colnames = "v"))
})

test_that("the error of a name that is not on disk is as before", {
    db <- local_unlisted_db()
    scope <- gintervals(1, 0, 10000)
    # a track directory beside tracks/, which no name reaches
    file.rename(copy_in(db, "outside"), file.path(db, "outside.track"))

    expect_equal(error_message(gtrack.var.ls("no_such")), "Track no_such does not exist")
    expect_equal(
        error_message(gextract("no_such", scope)),
        "Cannot implicitly determine iterator policy:\ntrack expression \"no_such\" does not contain any tracks."
    )
    expect_equal(
        error_message(gextract("dense_track", scope, iterator = "no_such")),
        "Invalid iterator: no_such is neither a name of a track nor a name of an intervals set"
    )
    expect_no_match(error_message(gextract("dense_track + no_such", scope)), "reload")
    for (name in c("../outside", "/outside", "..outside", "a..b", "outside.")) {
        expect_no_match(error_message(gtrack.var.ls(name)), "reload")
    }
    expect_equal(.with_unlisted_hint("msg", c("..outside", ".outside", "outside.", "1e5", "dense_track")), "msg")
})

test_that("several tracks, and those of an expression that are listed", {
    db <- local_unlisted_db()
    d1 <- copy_in(db, "copied_a")
    d2 <- copy_in(db, "ns.deep.copied_b")
    msg <- error_message(gtrack.create("new", "", "log2(copied_a + 1e5) + ns.deep.copied_b + dense_track", iterator = 100))
    expect_ends_with(msg, paste(
        d1, "and", d2, "are on disk but not in the track list this session read: call gdb.reload() to list them."
    ))
    expect_no_match(msg, "dense_track.track", fixed = TRUE)
})

test_that("a track of a dataset, and names under gdir.cd()", {
    db <- local_unlisted_db()
    dataset <- withr::local_tempdir()
    dir.create(file.path(dataset, "tracks"))
    file.copy(file.path(db, "chrom_sizes.txt"), dataset)
    file.copy(file.path(db, "seq"), dataset, recursive = TRUE)
    gdataset.load(dataset)
    dir <- copy_in(dataset, "in_dataset", src_root = db)
    expect_ends_with(error_message(gtrack.var.ls("in_dataset")), paste(dir, HINT))

    dir <- copy_in(db, "subdir.copied")
    expect_ends_with(error_message(gtrack.var.ls("subdir.copied")), paste(dir, HINT))
    gdir.cd("subdir")
    withr::defer(gdir.cd(".."))
    dir <- copy_in(db, "subdir.copied2")
    expect_ends_with(error_message(gtrack.var.ls("copied2")), paste(dir, HINT))
})

test_that("the reload advice survives a long message", {
    local_mocked_bindings(.gdb.unlisted_track_dirs = function(x) file.path(strrep("d", 100), paste0("t", 1:6, ".track")))
    msg <- .with_unlisted_hint(strrep("x", 2000), "t1")
    expect_lte(nchar(msg), 1000)
    expect_match(msg, "call gdb.reload() to list them.", fixed = TRUE)
    expect_match(msg, "and 3 more are on disk", fixed = TRUE)
})
