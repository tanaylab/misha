# Regression tests for the interval-set and 2D findings of the 2026-12 review of 5.24.0.

SIZES <- c(chr1 = 100000, chr2 = 80000, chr3 = 60000)

# A database of its own for the calling test
local_small_db <- function(env = parent.frame(), sizes = SIZES, name = "small_db_") {
    restore_groot_on_exit(env)
    db <- tempfile(name)
    create_test_db(db, data.frame(chrom = names(sizes), size = unname(sizes)))
    withr::defer(unlink(db, recursive = TRUE), envir = env)
    suppressMessages(gsetroot(db))
    invisible(db)
}

rows_of <- function(chroms = names(SIZES), n = 20) {
    data.frame(chrom = rep(chroms, each = n), start = rep(1:n * 100, length(chroms)), end = rep(1:n * 100 + 10, length(chroms)))
}

test_that("updates of a big intervals set by several processes at once are all kept", {
    skip_on_os("windows")
    withr::local_options(gbig.intervals.size = 10)
    local_small_db()
    d <- rows_of()
    gintervals.save("bs", d[d$chrom == "chr3", ])
    for (round in 1:5) {
        jobs <- lapply(c("chr1", "chr2"), function(ch) {
            parallel::mcparallel(try(gintervals.update("bs", d[d$chrom == ch, ], chrom = ch), silent = TRUE))
        })
        parallel::mccollect(jobs)
        expect_equal(as.vector(table(gintervals.load("bs")$chrom)), c(20, 20, 20))
        for (ch in c("chr1", "chr2")) gintervals.update("bs", NULL, chrom = ch)
    }
})

test_that("an update waits for the lock of a big set", {
    withr::local_options(gbig.intervals.size = 10)
    local_small_db()
    gintervals.save("bs", rows_of())
    local_mocked_bindings(.gdb.publish_wait = 0.2, .gdb.publish_trylock = function(lock, token) 0)
    before <- gintervals.load("bs")
    expect_error(gintervals.update("bs", NULL, chrom = "chr1"), "Another process keeps the lock")
    expect_equal(gintervals.load("bs"), before)
})

test_that("an updated indexed big set of a loaded dataset gives the updated rows", {
    withr::local_options(gbig.intervals.size = 10, gmulticontig.indexed_format = TRUE)
    A <- local_small_db()
    gintervals.save("bs", rows_of())
    d2 <- transform(rows_of("chr1"), chrom1 = chrom, start1 = start, end1 = end, chrom2 = chrom, start2 = start, end2 = end)[, 4:9]
    gintervals.save("bs2d", rbind(d2, transform(d2, chrom2 = "chr2")))
    expect_true(file.exists(file.path(A, "tracks", "bs.interv", "intervals.idx")))
    gintervals.update("bs", data.frame(chrom = "chr1", start = c(1, 21), end = c(11, 31)), chrom = "chr1")
    gintervals.update("bs2d", d2[1:3, ], chrom1 = "chr1", chrom2 = "chr1")
    home <- gintervals.load("bs")
    home2d <- gintervals.load("bs2d")
    expect_equal(sum(home$chrom == "chr1"), 2)
    expect_equal(nrow(home2d), 23)

    local_small_db(name = "small_db_b_")
    suppressMessages(gdataset.load(A))
    expect_equal(gintervals.load("bs"), home)
    expect_equal(gintervals.load("bs2d"), home2d)
})

test_that("the rows of a data frame with chromosome aliases are kept where a function goes by chromosome", {
    withr::local_options(gbig.intervals.size = 10)
    local_small_db()
    d <- rows_of()
    gintervals.save("bs", d)
    al <- data.frame(chrom = c("1", "2"), start = 0, end = 1500)
    ca <- transform(al, chrom = paste0("chr", chrom))
    for (f in list(gintervals.intersect, gintervals.diff, gintervals.union, gintervals.neighbors)) {
        expect_gt(nrow(f(ca, "bs")), 0)
        expect_equal(f(al, "bs"), f(ca, "bs"), ignore_attr = TRUE)
        expect_equal(f("bs", al), f("bs", ca), ignore_attr = TRUE)
    }
    expect_equal(nrow(gintervals.rbind(al, "bs")), 62)
    big <- transform(d, chrom = sub("chr", "", chrom))
    gintervals.intersect(big, big, intervals.set.out = "o1")
    expect_equal(nrow(gintervals.load("o1")), 60)
    gintervals.force_range(big, intervals.set.out = "o2")
    expect_equal(nrow(gintervals.load("o2")), 60)
    b2 <- data.frame(chrom1 = "1", start1 = 1:20 * 100, end1 = 1:20 * 100 + 10, chrom2 = "2", start2 = 0, end2 = 50)
    gintervals.force_range(b2, intervals.set.out = "o3")
    expect_equal(nrow(gintervals.load("o3")), 20)
})

test_that("an update in a directory the user cannot write to keeps the big set", {
    skip_on_os("windows")
    skip_if(Sys.info()[["effective_user"]] == "root")
    withr::local_options(gbig.intervals.size = 30)
    local_small_db()
    gdir.create("sub")
    gintervals.save("sub.bs", rows_of())
    dir <- dirname(gintervals.path("sub.bs"))
    Sys.chmod(dir, "0555")
    withr::defer(Sys.chmod(dir, "0755"))
    gintervals.update("sub.bs", NULL, chrom = "chr1")
    expect_equal(nrow(gintervals.load("sub.bs")), 40)
    gintervals.update("sub.bs", NULL, chrom = "chr2") # below the limit: it cannot be made small there
    expect_equal(gintervals.load("sub.bs")$start, 1:20 * 100)
    expect_true(dir.exists(gintervals.path("sub.bs")))
    Sys.chmod(dir, "0755")
    gintervals.update("sub.bs", rows_of("chr2", 5), chrom = "chr2")
    expect_equal(nrow(gintervals.load("sub.bs")), 25)
    expect_false(dir.exists(gintervals.path("sub.bs")))
})

test_that("a failed change between big and small keeps the set and its attributes", {
    withr::local_options(gbig.intervals.size = 30)
    db <- local_small_db()
    gintervals.save("bs", rows_of())
    gintervals.attr.set("bs", "note", "kept")
    rename <- .gtrack.writer.rename
    hidden <- function() setdiff(list.files(file.path(db, "tracks"), all.files = TRUE, no.. = TRUE), c("bs.interv", "bs.iattr", ".iattr.lock", ".pymisha-publish.lock"))
    for (fail_at in 1:2) {
        calls <- 0
        local({
            local_mocked_bindings(.gtrack.writer.rename = function(from, to) {
                calls <<- calls + 1
                if (calls == fail_at) FALSE else rename(from, to)
            })
            expect_error(.gintervals.big2small("bs"), "Failed to replace")
        })
        expect_true(dir.exists(gintervals.path("bs")))
        expect_equal(nrow(gintervals.load("bs")), 60)
        expect_equal(gintervals.attr.get("bs", "note"), "kept")
        expect_equal(hidden(), character(0))
    }

    gintervals.save("small", rows_of("chr1"))
    gintervals.attr.set("small", "note", "small")
    for (what in c("rename", "save")) {
        local({
            if (what == "rename") {
                local_mocked_bindings(.gtrack.writer.rename = function(from, to) FALSE)
            } else {
                local_mocked_bindings(gintervals.save = function(...) stop("no space"))
            }
            expect_error(gintervals.update("small", rows_of("chr2"), chrom = "chr2"))
        })
        expect_true(gintervals.exists("small"))
        expect_equal(nrow(gintervals.load("small")), 20)
        expect_equal(gintervals.attr.get("small", "note"), "small")
    }
    gintervals.update("small", rows_of("chr2"), chrom = "chr2")
    expect_true(dir.exists(gintervals.path("small")))
    expect_equal(nrow(gintervals.load("small")), 40)
    expect_equal(gintervals.attr.get("small", "note"), "small")
})

test_that("gintervals.import_bed keeps names that look like numbers", {
    local_small_db()
    names <- c("0012", "012", "1.10", "1.1", "1e3")
    f <- withr::local_tempfile(fileext = ".bed", lines = sprintf("chr1\t%d\t%d\t%s\t%d\t+", 1:5 * 10, 1:5 * 10 + 5, names, 1:5))
    res <- gintervals.import_bed(f)
    expect_equal(res$name, names)
    expect_equal(res$score, 1:5)
    expect_equal(res$start, 1:5 * 10)
})

test_that("gintervals.normalize takes the name of a set with a vector of sizes", {
    local_small_db()
    gintervals.save("two", rows_of(c("chr1", "chr2"), 1))
    expect_equal(gintervals.normalize("two", c(50, 60)), gintervals.normalize(gintervals.load("two"), c(50, 60)))
})

# ---------------------------------------------------------------------------- 2D

contacts <- function(n, size, seed = 60427) {
    withr::with_seed(seed, unique(data.frame(x = sample(size - 2, n, TRUE), y = sample(size - 2, n, TRUE))))
}

test_that("a 2D track file cut short is an error", {
    db <- local_small_db(sizes = c(chr1 = 1e6, chr2 = 100))
    k <- contacts(30000, 1e6)
    gtrack.2d.create("t", "", gintervals.2d("chr1", k$x, k$x + 1, "chr1", k$y, k$y + 1), rep(1, nrow(k)))
    gvtrack.create("ws", "t", "weighted.sum")
    withr::defer(gvtrack.rm("ws"))
    all <- gintervals.2d("chr1", 0, 1e6, "chr1", 0, 1e6)
    path <- file.path(db, "tracks/t.track/chr1-chr1")
    whole <- readBin(path, "raw", file.size(path))
    expect_equal(nrow(gextract("t", all)), nrow(k))
    for (part in c(.99, .9, .5, .2, .01)) {
        writeBin(whole[seq_len(floor(length(whole) * part))], path)
        expect_error(gextract("t", all), "[Tt]runcated or corrupt")
        expect_error(gextract("ws", all, iterator = all), "[Tt]runcated or corrupt")
        # mclapply() warns of the failed process
        expect_error(suppressWarnings(gtrack.2d.gen_insu_track("t", 20000, 1000, new_track = "ins")), "[Tt]runcated or corrupt")
        expect_false(gtrack.exists("ins"))
    }
})

test_that("a damaged 2D track file is an error", {
    db <- local_small_db(sizes = c(chr1 = 100000, chr2 = 100))
    x <- seq(0, by = 30, length.out = 3000)
    all <- gintervals.2d("chr1", 0, 100000, "chr1", 0, 100000)
    gtrack.2d.create("t", "", gintervals.2d("chr1", x, x + 10, "chr1", x, x + 10), x)
    path <- file.path(db, "tracks/t.track/chr1-chr1")
    whole <- readBin(path, "raw", file.size(path))
    int <- function(off) sum(as.numeric(whole[off + 1:8]) * 256^(0:7))
    root <- int(12)
    top <- root + int(root + 8)
    # the size of the root chunk, the offset of its top node, the first kid of the top node: 2^40, then -2^62
    for (bytes in list(as.raw(c(0, 0, 0, 0, 0, 1, 0, 0)), as.raw(c(0, 0, 0, 0, 0, 0, 0, 0xc0)))) {
        for (off in c(root, root + 8, top + 72)) {
            bad <- whole
            bad[off + 1:8] <- bytes
            writeBin(bad, path)
            expect_error(gextract("t", all), "[Tt]runcated or corrupt")
        }
    }
})

test_that("a read error in an input file is not taken for its end", {
    # a directory opens and cannot be read
    db <- local_small_db()
    expect_error(suppressMessages(gtrack.2d.import("t", "", db)), "Reading file|Is a directory")
    expect_false(gtrack.exists("t"))
    expect_error(suppressMessages(gtrack.2d.import_contacts("t", "", db)), "Reading file|Is a directory")
    expect_false(gtrack.exists("t"))
})

test_that("2D scopes work in a genome of more contigs than an int can index pairs of", {
    skip_on_cran()
    restore_groot_on_exit()
    n <- 70000
    dir <- withr::local_tempdir()
    fa <- file.path(dir, "g.fa")
    writeLines(c(rbind(sprintf(">c%d", seq_len(n)), "ACGTACGTACGTACGTACGT")), fa)
    db <- file.path(dir, "db")
    suppressMessages(gdb.create(db, fa, format = "indexed"))
    suppressMessages(gsetroot(db))
    chroms <- c("c2", sprintf("c%d", n))
    i <- gintervals.2d(chroms, 0, 10, rev(chroms), 0, 10)
    gtrack.2d.create("t", "", i, c(3, 4))
    for (mt in c(TRUE, FALSE)) {
        withr::local_options(gmultitasking = mt)
        res <- gextract("t", i)
        expect_equal(res$t[order(res$intervalID)], c(3, 4))
    }
    sizes <- gintervals.chrom_sizes(i)
    expect_equal(sizes$size, c(1, 1))
    expect_setequal(as.character(sizes$chrom1), chroms)
    expect_equal(nrow(gintervals.2d.intersect(i, i)), 2)
})

test_that("a potential computer counts the pairs of fragment ends inside the band", {
    db <- local_small_db(sizes = c(chr1 = 1000, chr2 = 100))
    withr::local_options(gmultitasking = FALSE)
    f <- c(105, 125, 145, 800, 900)
    gtrack.create_sparse("fe", "", gintervals("chr1", f, f + 1), rep(1, 5))
    i4 <- function(x) writeBin(as.integer(x), raw())
    f8 <- function(x) writeBin(as.numeric(x), raw(), size = 8)
    i8 <- function(x) as.raw(unlist(lapply(x, function(v) (v %/% 256^(0:7)) %% 256)))
    str <- function(x) c(i8(nchar(x)), charToRaw(x))
    # the file of a computed track with one object, the whole chromosome pair; no function of misha writes one
    head <- c(i4(-11), i4(1), str("tracks/fe.track/chr1"), str("tracks/fe.track/chr1"))
    val <- 25 / 1e6
    arena <- i8(c(0, 0, 1000, 1000))
    leaf <- c(as.raw(c(1, rep(0, 7))), i8(1e6), f8(25), f8(val), f8(val), arena, i4(1), i4(0))
    obj <- c(i8(0), arena, writeBin(val, raw(), size = 4), raw(4))
    dir.create(file.path(db, "tracks/pot.track"))
    writeBin(
        c(head, i8(1), i8(length(head) + 16), i8(16 + length(leaf) + length(obj)), i8(16), leaf, obj),
        file.path(db, "tracks/pot.track/chr1-chr1")
    )
    gdb.reload()
    gvtrack.create("ws", "pot", "weighted.sum")
    withr::defer(gvtrack.rm("ws"))
    all <- gintervals.2d("chr1", 0, 1000, "chr1", 0, 1000)
    expect_equal(gextract("ws", all, iterator = all)$ws, 25, tolerance = 1e-6)
    pairs <- function(band) {
        d <- outer(0:999, 0:999, "-")
        inside <- d >= band[1] & d < band[2]
        box <- diff(range(which(rowSums(inside) > 0))) + 1
        box <- box * (diff(range(which(colSums(inside) > 0))) + 1)
        # the value is pairs / box, summed over the cells in the band
        gextract("ws", all, iterator = all, band = band)$ws * box / sum(inside)
    }
    d <- outer(f, f, "-")
    for (band in list(c(-10, 10), c(-600, 600), c(300, 900))) {
        expect_equal(pairs(band), sum(d >= band[1] & d < band[2]), tolerance = 1e-6)
    }
})

test_that("an infinite contact changes the insulation of the bins whose windows hold it only", {
    local_small_db(sizes = c(chr1 = 10000, chr2 = 100))
    withr::local_seed(60427)
    x <- sample(9900, 3000)
    y <- x + sample(5:90, 3000, TRUE)
    insu <- function(v, points) {
        w <- if (points) 1 else 2
        k <- if (points) seq_along(x) else !duplicated(x %/% 2)
        gtrack.2d.create("t", "", gintervals.2d("chr1", x[k] %/% w * w, x[k] %/% w * w + w, "chr1", y[k] %/% w * w, y[k] %/% w * w + w), v[k])
        gtrack.2d.gen_insu_track("t", 100, 50, 5, "ins")
        res <- gextract("ins", gintervals("chr1", 0, 10000), iterator = 50)$ins
        gtrack.rm("ins", force = TRUE)
        gtrack.rm("t", force = TRUE)
        res
    }
    for (points in c(TRUE, FALSE)) {
        v <- rep(1, 3000)
        finite <- insu(v, points)
        i <- which(x > 3000 & x < 6000)[1]
        for (inf in c(Inf, -Inf)) {
            v[i] <- inf
            res <- insu(v, points)
            near <- abs((seq_along(res) - 0.5) * 50 - x[i]) < 300
            expect_equal(res[!near], finite[!near])
            expect_true(any(!is.finite(res[near])))
        }
    }
})
