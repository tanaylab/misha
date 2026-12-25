# gtrack.writer: Dense tracks written one chromosome at a time, all of them or none.
# Re-roots into databases of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

writer_sizes <- c(chr1 = 1000, chr2 = 330)

track_values <- function(track, chrom, binsize) {
    gextract(track, gintervals(chrom), iterator = binsize, colnames = "v")$v
}

# Hidden files and directories left in the tracks directory (staging, asides), apart from those being
# removed in the background (.gdb.trash) and the lock files
hidden_files <- function(db) {
    files <- list.files(file.path(db, "tracks"), all.files = TRUE, recursive = TRUE, include.dirs = TRUE, no.. = TRUE)
    files <- basename(files)
    files[startsWith(files, ".") & !files %in% c(".attributes", ".attributes.lock", ".data.lock", ".pymisha-publish.lock") & !startsWith(files, ".trash.")]
}

# x rounded to 32-bit floats, as a track stores it
to_float <- function(x) {
    readBin(writeBin(x, raw(), size = 4), "double", length(x), size = 4)
}

track_files <- function(track) {
    dir <- gtrack.path(track)
    files <- sort(setdiff(list.files(dir, all.files = TRUE, no.. = TRUE), c(".attributes", ".attributes.lock", ".data.lock")))
    stats::setNames(lapply(files, function(f) readBin(file.path(dir, f), "raw", file.size(file.path(dir, f)))), files)
}


for (format in c("per-chromosome", "indexed")) {
    test_that(sprintf("gtrack.writer writes the tracks bin for bin (%s)", format), {
        db <- local_two_chrom_db(format)
        set.seed(60427)
        starts <- lapply(writer_sizes, function(s) seq(0, s - 1, by = 10))
        vals <- lapply(starts, function(st) matrix(rnorm(2 * length(st)), ncol = 2))
        gdir.create("a")
        w <- gtrack.writer(c("a.t1", "a.t2"), binsize = 10, description = "two heads")
        for (chrom in names(writer_sizes)) {
            w$write(chrom, starts[[chrom]], starts[[chrom]] + 10, vals[[chrom]])
        }
        w$close()
        for (i in 1:2) {
            track <- c("a.t1", "a.t2")[i]
            expect_equal(gtrack.info(track)$type, "dense")
            expect_equal(gtrack.info(track)$bin.size, 10)
            expect_equal(gtrack.attr.get(track, "description"), "two heads")
            for (chrom in names(writer_sizes)) {
                expect_equal(track_values(track, chrom, 10), to_float(vals[[chrom]][, i]), tolerance = 0)
            }
        }
        if (format == "indexed") {
            expect_true(file.exists(file.path(gtrack.path("a.t1"), "track.idx")))
        }
        expect_equal(hidden_files(db), character(0))
    })

    test_that(sprintf("gtrack.writer writes the files gtrack.create_dense writes (%s)", format), {
        local_two_chrom_db(format)
        set.seed(60427)
        random_intervals <- function(kind, size, binsize) {
            nb <- ceiling(size / binsize)
            if (kind == "aligned") {
                s <- sort(sample(nb, sample(nb, 1)) - 1) * binsize
                e <- pmin(s + binsize, size)
            } else if (kind == "aligned_run_to_end") {
                s <- (seq_len(sample(nb, 1)) - 1) * binsize
                e <- pmin(s + binsize, size)
                e[length(e)] <- size
            } else if (kind == "aligned_unsorted") {
                s <- (sample(nb) - 1) * binsize
                e <- pmin(s + binsize, size)
            } else if (kind == "aligned_twice") {
                s <- rep((seq_len(nb) - 1) * binsize, each = 2)
                e <- pmin(s + binsize, size)
            } else if (kind == "unaligned") {
                s <- sort(sample(0:(size - 1), sample(40, 1), replace = TRUE))
                e <- pmin(s + sample(3 * binsize, length(s), replace = TRUE), size)
            } else if (kind == "overlapping") {
                s <- sample(0:(size - 1), sample(40, 1), replace = TRUE)
                e <- pmin(s + sample(4 * binsize, length(s), replace = TRUE), size)
            } else { # all touching the chromosome end
                s <- sample(max(0, size - 3 * binsize):(size - 1), sample(5, 1), replace = TRUE)
                e <- rep(size, length(s))
            }
            v <- rnorm(length(s))
            v[runif(length(s)) < 0.1] <- NaN
            list(s = s, e = e, v = v)
        }
        kinds <- c("aligned", "aligned_run_to_end", "aligned_unsorted", "aligned_twice", "unaligned", "overlapping", "chrom_end")
        # 25 divides 1000 and not 330; 32 neither
        for (binsize in c(1, 25, 32, 330)) {
            for (kind in kinds) {
                for (chrom in names(writer_sizes)) {
                    r <- random_intervals(kind, writer_sizes[[chrom]], binsize)
                    w <- gtrack.writer("w", binsize = binsize, overwrite = TRUE)
                    w$write(chrom, r$s, r$e, r$v)
                    w$close()
                    gtrack.create_dense("r", "", data.frame(chrom = chrom, start = r$s, end = r$e), r$v, binsize)
                    expect_identical(track_files("w"), track_files("r"), info = sprintf("%s %s %d", kind, chrom, binsize))
                    gtrack.rm("r", force = TRUE)
                }
            }
        }
    })
}

test_that("gtrack.writer takes a vector for one track; a chromosome not written is NaN", {
    local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("solo", binsize = 10)
    w$write("chr1", starts, starts + 10, 0:99)
    w$close()
    expect_equal(track_values("solo", "chr1", 10), 0:99)
    expect_true(all(is.nan(track_values("solo", "chr2", 10))))
})

test_that("gtrack.writer refuses fractional coordinates", {
    local_two_chrom_db()
    w <- gtrack.writer("frac", binsize = 10)
    expect_error(w$write("chr1", 0, 1.5, 1), "whole numbers")
    expect_error(w$write("chr1", 0.5, 10, 1), "whole numbers")
    w$abort()
    expect_false(gtrack.exists("frac"))
})

test_that("gtrack.writer rebins as gtrack.create_dense", {
    local_two_chrom_db()
    set.seed(60427)
    starts <- seq(5, 964, by = 32) # 32 bp model bins, off the 10 bp grid
    vals <- rnorm(length(starts))
    vals[4] <- NaN
    w <- gtrack.writer("rebinned", binsize = 10)
    w$write("chr1", starts, starts + 32, vals)
    w$close()
    gtrack.create_dense("ref", "", data.frame(chrom = "chr1", start = starts, end = starts + 32), vals, 10, NaN)
    expect_identical(track_values("rebinned", "chr1", 10), track_values("ref", "chr1", 10))
})

test_that("an interval on a bin that runs to the chromosome end fills every bin it covers", {
    local_two_chrom_db()
    w <- gtrack.writer("to_end", binsize = 10)
    w$write("chr1", c(0, 10), c(10, 1000), c(1, 2))
    w$write("chr2", c(0, 320), c(320, 330), c(3, 4)) # the last bin is whole: 330 = 33 * 10
    w$close()
    expect_equal(track_values("to_end", "chr1", 10), c(1, rep(2, 99)))
    expect_equal(track_values("to_end", "chr2", 10), c(rep(3, 32), 4))
})

test_that("gtrack.writer clips past the chromosome end and writes Inf as NaN", {
    local_two_chrom_db()
    starts <- seq(0, 351, by = 32) # chr2 is 330 long: one bin over, one outside
    vals <- seq_along(starts) - 1
    vals[3] <- Inf
    w <- gtrack.writer("clip", binsize = 32)
    w$write("chr2", starts, starts + 32, vals)
    w$close()
    got <- track_values("clip", "chr2", 32)
    expect_length(got, 11)
    expect_true(is.nan(got[3]))
    expect_equal(got[-3], vals[-3])
})

test_that("gtrack.writer resolves chromosome aliases and skips unknown chromosomes", {
    local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("alias", binsize = 10)
    w$write("1", starts, starts + 10, rep(1, 100))
    expect_warning(w$write("chrZ", starts, starts + 10, rep(1, 100)), "chrZ")
    w$close()
    expect_true(all(track_values("alias", "chr1", 10) == 1))
})

test_that("an aborted writer leaves nothing", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    f <- function() {
        w <- gtrack.writer(c("x1", "x2"), binsize = 10)
        on.exit(w$abort())
        w$write("chr1", starts, starts + 10, matrix(1, 100, 2))
        stop("boom")
    }
    expect_error(f(), "boom")
    expect_false(gtrack.exists("x1"))
    expect_false(gtrack.exists("x2"))
    expect_equal(hidden_files(db), character(0))
    # abort does nothing on a closed writer, and a closed writer does not write
    w <- gtrack.writer("x3", binsize = 10)
    w$close()
    expect_false(w$abort())
    expect_true(gtrack.exists("x3"))
    expect_error(w$write("chr1", 0, 10, 1), "closed")
    expect_error(w$close(), "closed")
})

test_that("an existing track needs overwrite, and a failed overwrite keeps the old track", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("t", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    w$close()
    expect_error(gtrack.writer(c("new", "t"), binsize = 10), "already exists")
    expect_false(gtrack.exists("new"))
    expect_equal(hidden_files(db), character(0))

    f <- function() {
        w <- gtrack.writer("t", binsize = 10, overwrite = TRUE)
        on.exit(w$abort())
        w$write("chr1", starts, starts + 10, rep(2, 100))
        stop("boom")
    }
    expect_error(f(), "boom")
    expect_true(all(track_values("t", "chr1", 10) == 1))

    w <- gtrack.writer("t", binsize = 20, overwrite = TRUE, description = "second")
    w$write("chr1", starts, starts + 10, rep(3, 100))
    w$close()
    expect_equal(gtrack.info("t")$bin.size, 20)
    expect_true(all(track_values("t", "chr1", 20) == 3))
    expect_equal(gtrack.attr.get("t", "description"), "second")
    expect_equal(hidden_files(db), character(0))
})

test_that("the old copy of a killed overwrite is put back", {
    local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer(c("k1", "k2"), binsize = 10)
    w$write("chr1", starts, starts + 10, matrix(1, 100, 2))
    w$close()
    path <- gtrack.path("k1")
    # as a writer killed between moving the old track aside and renaming the new one in
    file.rename(path, file.path(dirname(path), ".k1.track.replaced.12345"))
    gdb.reload()
    expect_false(gtrack.exists("k1"))
    w <- gtrack.writer("k1", binsize = 10, overwrite = TRUE)
    w$abort()
    expect_true(all(track_values("k1", "chr1", 10) == 1))
})

test_that("gtrack.writer sets attributes for all tracks or per track", {
    local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    attrs <- list(value.scale = "log2(x+1)", head = c(h1 = "atac"))
    w <- gtrack.writer(c("h1", "h2"), binsize = 10, attrs = attrs)
    w$write("chr1", starts, starts + 10, matrix(1, 100, 2))
    w$close(attrs = list(norm = c(h1 = 1.5, h2 = 2)))
    expect_equal(gtrack.attr.get("h1", "value.scale"), "log2(x+1)")
    expect_equal(gtrack.attr.get("h2", "value.scale"), "log2(x+1)")
    expect_equal(gtrack.attr.get("h1", "head"), "atac")
    expect_equal(gtrack.attr.get("h2", "head"), "")
    expect_equal(gtrack.attr.get("h1", "norm"), "1.5")
    expect_equal(gtrack.attr.get("h2", "norm"), "2")
    expect_match(gtrack.attr.get("h1", "created.by"), "gtrack.writer", fixed = TRUE)
})

test_that("gtrack.writer refuses bad input", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    expect_error(gtrack.writer(c("d", "d"), binsize = 10), "more than once")
    expect_error(gtrack.writer("d", binsize = 0), "binsize")
    expect_error(gtrack.writer("1d", binsize = 10), "Invalid track name")
    expect_error(gtrack.writer(character(0), binsize = 10), "No tracks")

    w <- gtrack.writer(c("d1", "d2"), binsize = 10)
    expect_error(w$write("chr1", starts, starts + 10, matrix(1, 100, 3)), "2 tracks")
    expect_error(w$write("chr1", -1, 10, matrix(1, 1, 2)), "negative")
    w$abort()

    w <- gtrack.writer("d", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    expect_error(w$write("chr1", starts, starts + 10, rep(1, 100)), "already written")
    w$abort()
    expect_null(gtrack.ls())
    expect_equal(hidden_files(db), character(0))
})

test_that("gtrack.writer refuses an interval whose start is past its end and drops empty ones", {
    db <- local_two_chrom_db()
    w <- gtrack.writer("rev", binsize = 100)
    expect_error(w$write("chr2", 100, 50, 1), "start")
    expect_error(w$write("chr2", c(0, 300), c(100, 200), c(1, 2)), "chr2, 300, 200")
    # the chromosome is still unwritten; an empty interval is dropped
    w$write("chr2", c(0, 100), c(100, 100), c(1, 2))
    w$close()
    expect_equal(track_values("rev", "chr2", 100), c(1, NaN, NaN, NaN))
})

test_that("a writer is written to and closed only in the database it was created in", {
    db_a <- local_two_chrom_db()
    db_b <- local_two_chrom_db()
    gsetroot(db_a)
    starts <- seq(0, 990, by = 10)
    w <- gtrack.writer("moved", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    gsetroot(db_b)
    expect_error(w$write("chr2", 0, 10, 1), db_a, fixed = TRUE)
    expect_error(w$close(), db_a, fixed = TRUE)
    expect_false(gtrack.exists("moved"))
    gsetroot(db_a)
    w$write("chr2", 0, 10, 2)
    w$close()
    expect_true(all(track_values("moved", "chr1", 10) == 1))
    expect_equal(track_values("moved", "chr2", 10)[1], 2)
    expect_equal(hidden_files(db_a), character(0))
    expect_equal(hidden_files(db_b), character(0))
})

test_that("a writer closed from another directory creates the tracks it named", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    gdir.create("subdir")
    gdir.cd("subdir")
    w <- gtrack.writer("w3", binsize = 100, description = "in subdir")
    gdir.cd("..")
    w$write("chr1", starts, starts + 10, rep(3, 100))
    w$close(attrs = list(owner = "writer"))
    expect_equal(gdir.cwd(), file.path(db, "tracks"))
    expect_true(gtrack.exists("subdir.w3"))
    expect_false(gtrack.exists("w3"))
    expect_true(all(track_values("subdir.w3", "chr1", 100) == 3))
    expect_equal(gtrack.attr.get("subdir.w3", "description"), "in subdir")
    expect_equal(gtrack.attr.get("subdir.w3", "owner"), "writer")
    expect_true(file.exists(file.path(gtrack.path("subdir.w3"), "track.idx")))
    expect_equal(hidden_files(db), character(0))

    # and the other way round: created at the top, closed in a subdirectory
    w <- gtrack.writer("top", binsize = 100)
    w$write("chr1", starts, starts + 10, rep(4, 100))
    gdir.cd("subdir")
    w$close()
    expect_equal(gdir.cwd(), file.path(db, "tracks", "subdir"))
    expect_false(gtrack.exists("top"))
    gdir.cd("..")
    expect_true(all(track_values("top", "chr1", 100) == 4))
    expect_equal(hidden_files(db), character(0))
})

for (format in c("per-chromosome", "indexed")) {
    test_that(sprintf("a writer closed from another directory leaves a track of the same name there alone (%s)", format), {
        db <- local_two_chrom_db(format)
        starts <- seq(0, 990, by = 10)
        gdir.create("subdir")
        gtrack.create_dense("x", "top-level x", gintervals(c(1, 2)), c(1, 1), 100, NaN)
        gtrack.attr.set("x", "owner", "top")
        top_files <- track_files("x")
        gdir.cd("subdir")
        gtrack.create_dense("x", "subdir x", gintervals(c(1, 2)), c(2, 2), 100, NaN)
        w <- gtrack.writer("x", binsize = 100, description = "from writer", overwrite = TRUE)
        w$write("chr1", starts, starts + 10, rep(42, 100))
        gdir.cd("..")
        w$close()
        expect_equal(gtrack.attr.get("x", "description"), "top-level x")
        expect_equal(gtrack.attr.get("x", "owner"), "top")
        expect_identical(track_files("x"), top_files)
        expect_equal(gtrack.attr.get("subdir.x", "description"), "from writer")
        expect_equal(gtrack.attr.get("subdir.x", "owner"), "")
        expect_true(all(track_values("subdir.x", "chr1", 100) == 42))
        expect_equal(file.exists(file.path(gtrack.path("subdir.x"), "track.idx")), format == "indexed")
        expect_equal(hidden_files(db), character(0))
    })
}

test_that("a failed overwrite closed from another directory puts the old tracks back", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    gdir.create("subdir")
    gdir.cd("subdir")
    w <- gtrack.writer(c("o1", "o2"), binsize = 10, description = "old")
    w$write("chr1", starts, starts + 10, matrix(1, 100, 2))
    w$close()
    w <- gtrack.writer(c("o1", "o2"), binsize = 10, description = "new", overwrite = TRUE)
    w$write("chr1", starts, starts + 10, matrix(2, 100, 2))
    gdir.cd("..")
    add_track <- misha:::.gdb.add_track
    failed <- FALSE
    # fails after both tracks were renamed into place
    local_mocked_bindings(.gdb.add_track = function(track, ...) {
        if (track == "o2" && !failed) {
            failed <<- TRUE
            stop("listing failed")
        }
        add_track(track, ...)
    })
    expect_error(w$close(), "listing failed")
    expect_equal(gdir.cwd(), file.path(db, "tracks"))
    for (track in c("subdir.o1", "subdir.o2")) {
        expect_true(gtrack.exists(track))
        expect_true(all(track_values(track, "chr1", 10) == 1))
        expect_equal(gtrack.attr.get(track, "description"), "old")
    }
    expect_false(gtrack.exists("o1"))
    expect_false(gtrack.exists("o2"))
    expect_equal(hidden_files(db), character(0))
})

test_that("a writer aborted from another directory leaves nothing", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    gdir.create("subdir")
    gdir.cd("subdir")
    w <- gtrack.writer("ab", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    gdir.cd("..")
    expect_true(w$abort())
    expect_equal(gdir.cwd(), file.path(db, "tracks"))
    expect_false(gtrack.exists("subdir.ab"))
    expect_equal(hidden_files(db), character(0))
})

test_that("a writer whose directory was removed fails to close and can be aborted", {
    db <- local_two_chrom_db()
    starts <- seq(0, 990, by = 10)
    gdir.create("gone")
    gdir.cd("gone")
    w <- gtrack.writer("lost", binsize = 10)
    w$write("chr1", starts, starts + 10, rep(1, 100))
    gdir.cd("..")
    gdir.rm("gone", recursive = TRUE, force = TRUE)
    expect_error(w$write("chr2", 0, 10, 1), "no longer exists")
    expect_error(w$close(), "no longer exists")
    expect_equal(gdir.cwd(), file.path(db, "tracks"))
    expect_false(gtrack.exists("gone.lost"))
    expect_warning(expect_true(w$abort()), "Could not remove the staging directory .*gone/\\.lost\\.track\\.tmp\\..*no longer exists")
    expect_equal(hidden_files(db), character(0))
})

test_that("a writer whose directory was renamed warns that abort could not remove its staging", {
    db <- local_two_chrom_db()
    gdir.create("old")
    gdir.cd("old")
    w <- gtrack.writer("moved", binsize = 10)
    w$write("chr1", 0, 10, 1)
    gdir.cd("..")
    expect_true(file.rename(file.path(db, "tracks", "old"), file.path(db, "tracks", "new")))
    expect_error(w$close(), "no longer exists")
    staging <- list.files(file.path(db, "tracks", "new"), all.files = TRUE, no.. = TRUE)
    expect_length(staging, 1)
    expect_warning(
        expect_true(w$abort()),
        sprintf("Could not remove the staging directory %s", file.path(db, "tracks", "old", staging)),
        fixed = TRUE
    )
    # the staging left under the new name is not a track
    gdb.reload()
    expect_false(any(grepl("moved", gtrack.ls())))
    expect_false(any(grepl("^new", gtrack.ls())))
})

test_that("a writer works only in the process that created it", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    w <- gtrack.writer("forked", binsize = 10)
    msg <- sprintf("^This writer was created in another process \\(pid %d\\): write from the process that created it$", Sys.getpid())
    res <- parallel::mclapply(1:2, function(i) {
        c(
            write = tryCatch(w$write(c("chr1", "chr2")[i], 0, 10, 3), error = conditionMessage),
            close = tryCatch(w$close(), error = conditionMessage),
            abort = tryCatch(w$abort(), error = conditionMessage)
        )
    }, mc.cores = 2)
    for (r in res) {
        expect_match(r, msg)
    }
    # nothing the children did reached the staging; the writer is still usable here
    w$write("chr1", 0, 10, 3)
    w$close()
    expect_equal(track_values("forked", "chr1", 10)[1:2], c(3, NaN))
    expect_true(all(is.nan(track_values("forked", "chr2", 10))))
})

test_that("a forked process that drops its copy of a writer leaves the staging alone", {
    skip_on_os("windows")
    db <- local_two_chrom_db()
    w <- gtrack.writer("kept", binsize = 10)
    w$write("chr1", 0, 10, 5)
    staging <- hidden_files(db)
    expect_length(staging, 1)
    env <- environment()
    # the child loses its last reference to the writer and garbage collects it: the finalizer runs there
    job <- parallel::mcparallel({
        rm("w", envir = env)
        gc()
        gc()
        TRUE
    })
    expect_identical(parallel::mccollect(job)[[1]], TRUE)
    # a child that ends with the writer
    job <- parallel::mcparallel(TRUE)
    expect_identical(parallel::mccollect(job)[[1]], TRUE)
    expect_identical(hidden_files(db), staging)
    w$close()
    expect_equal(track_values("kept", "chr1", 10)[1], 5)
})
