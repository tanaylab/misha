# A 2D track used as the iterator reads only the leaves of the quad tree that its scope reaches, and takes the
# values of the track from the objects it reads. The rows, their order and their values must be those of
# reading the whole pair and querying the tree for each row, which C_test_2d_whole_pair(TRUE) restores for the
# comparison.

scope_query_sizes <- c(chr1 = 500000, chr2 = 300000, chrX = 200000)

whole_pair <- function(code) {
    old <- .Call("C_test_2d_whole_pair", TRUE)
    on.exit(.Call("C_test_2d_whole_pair", old))
    force(code)
}

# Disjoint rectangles of varied sizes: a random split of [0, cs1) x [0, cs2), each cell kept with
# probability 3/4 and shrunk by up to a third of its sides
disjoint_rects <- function(chrom1, chrom2, depth) {
    out <- list()
    split <- function(x1, y1, x2, y2, d) {
        w <- x2 - x1
        h <- y2 - y1
        if (w < 8 || h < 8 || d >= depth || (d > 3 && runif(1) < 0.05)) {
            if (runif(1) < 0.75) {
                a <- x1 + floor(runif(1) * w / 3)
                b <- x2 - floor(runif(1) * w / 3)
                c <- y1 + floor(runif(1) * h / 3)
                e <- y2 - floor(runif(1) * h / 3)
                if (a < b && c < e) out[[length(out) + 1]] <<- c(a, b, c, e)
            }
        } else if (xor(w >= h, runif(1) < 0.2)) {
            s <- x1 + 1 + floor(runif(1) * (w - 1))
            split(x1, y1, s, y2, d + 1)
            split(s, y1, x2, y2, d + 1)
        } else {
            s <- y1 + 1 + floor(runif(1) * (h - 1))
            split(x1, y1, x2, s, d + 1)
            split(x1, s, x2, y2, d + 1)
        }
    }
    split(0, 0, scope_query_sizes[[chrom1]], scope_query_sizes[[chrom2]], 0)
    m <- do.call(rbind, out)
    data.frame(chrom1 = chrom1, start1 = m[, 1], end1 = m[, 2], chrom2 = chrom2, start2 = m[, 3], end2 = m[, 4])
}

random_contacts <- function(chrom1, chrom2, n) {
    x <- floor(runif(n) * scope_query_sizes[[chrom1]])
    y <- if (chrom1 == chrom2) {
        pmin(pmax(x + round(rnorm(n, 0, 20000)), 0), scope_query_sizes[[chrom2]] - 1)
    } else {
        floor(runif(n) * scope_query_sizes[[chrom2]])
    }
    data.frame(chrom1 = chrom1, start1 = x, end1 = x + 1, chrom2 = chrom2, start2 = y, end2 = y + 1, count = round(runif(n), 4))
}

# A database with the tracks: rectangles and points, in one quad tree per pair or in subtrees (a small
# gmax.data.size), in per-pair files and indexed
local_scope_query_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    db <- tempfile("scope_query_")
    create_test_db(db, data.frame(chrom = names(scope_query_sizes), size = scope_query_sizes))
    withr::defer(unlink(db, recursive = TRUE), envir = env)
    suppressMessages(gsetroot(db))
    withr::local_seed(60427)
    withr::local_options(scipen = 100) # (write.table() writes 1e+05 otherwise)

    rects <- rbind(disjoint_rects("chr1", "chr1", 10), disjoint_rects("chr1", "chr2", 9), disjoint_rects("chrX", "chr1", 8))
    rects$value <- round(rnorm(nrow(rects)), 4)
    gtrack.2d.create("rects", "", rects[, 1:6], rects$value)
    rects_file <- withr::local_tempfile(fileext = ".tsv")
    write.table(rects, rects_file, sep = "\t", quote = FALSE, row.names = FALSE)
    withr::with_options(list(gmax.data.size = 20), gtrack.2d.import("rects_sub", "", rects_file))
    gtrack.2d.convert_to_indexed("rects_sub", remove.old = TRUE)

    contacts <- rbind(random_contacts("chr1", "chr1", 600), random_contacts("chr1", "chr2", 250), random_contacts("chr2", "chr2", 150))
    contacts_file <- withr::local_tempfile(fileext = ".tsv")
    write.table(contacts, contacts_file, sep = "\t", quote = FALSE, row.names = FALSE)
    withr::with_options(list(gmax.data.size = 30), gtrack.2d.import_contacts("points_sub", "", contacts_file))
    gtrack.2d.import_contacts("points", "", contacts_file)
    gtrack.2d.convert_to_indexed("points", remove.old = TRUE)
    invisible(db)
}

# The coordinates where quad trees over [0, size) split, down to the given depth
quad_edges <- function(size, depth = 4) {
    edges <- c(0, size)
    for (i in seq_len(depth)) edges <- sort(unique(c(edges, floor((head(edges, -1) + tail(edges, -1)) / 2))))
    edges
}

# 1 to 3 chromosome pairs, each with 1 to 5 disjoint intervals of any size, some of them on the edges of
# quads, in any order
random_scope <- function() {
    side <- function(size) {
        if (runif(1) < 0.3) {
            return(sort(sample(quad_edges(size), 2)))
        }
        width <- floor(exp(runif(1, log(if (runif(1) < 0.3) 5 else 2000), log(size))))
        start <- floor(runif(1) * (size - width + 1))
        c(start, start + width)
    }
    pairs <- expand.grid(chrom1 = names(scope_query_sizes), chrom2 = names(scope_query_sizes), stringsAsFactors = FALSE)
    have <- paste(pairs$chrom1, pairs$chrom2) %in% c("chr1 chr1", "chr1 chr2", "chr2 chr1", "chr2 chr2", "chrX chr1")
    pairs <- pairs[sample(nrow(pairs), sample(3, 1), prob = ifelse(have, 5, 1)), ]
    scope <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
        mine <- NULL
        for (k in seq_len(sample(5, 1))) {
            s1 <- side(scope_query_sizes[[pairs$chrom1[i]]])
            s2 <- side(scope_query_sizes[[pairs$chrom2[i]]])
            if (is.null(mine) || !any(s1[1] < mine$end1 & mine$start1 < s1[2] & s2[1] < mine$end2 & mine$start2 < s2[2])) {
                mine <- rbind(mine, data.frame(
                    chrom1 = pairs$chrom1[i], start1 = s1[1], end1 = s1[2],
                    chrom2 = pairs$chrom2[i], start2 = s2[1], end2 = s2[2]
                ))
            }
        }
        mine
    }))
    scope[sample(nrow(scope)), ]
}

test_that("a 2D track read around the scope gives the rows of the whole pair, in their order", {
    local_scope_query_db()
    withr::local_options(gmultitasking = FALSE)
    withr::local_seed(60427)
    bands <- list(NULL, NULL, NULL, c(-50000, 50000), c(-200000, -1000), c(1000, 400000), c(-3, 7))
    tracks <- c("rects", "rects_sub", "points_sub", "points")

    for (track in tracks) {
        nonempty <- 0
        rows <- 0
        for (k in 1:75) {
            scope <- random_scope()
            band <- bands[[sample(length(bands), 1)]]
            exprs <- if (k %% 2) track else c(track, sample(tracks, 1))
            scoped <- gextract(exprs, scope, iterator = track, band = band, colnames = letters[seq_along(exprs)])
            whole <- whole_pair(gextract(exprs, scope, iterator = track, band = band, colnames = letters[seq_along(exprs)]))
            if (!identical(scoped, whole)) {
                fail(sprintf("%s, scope %d: the rows differ from those of the whole pair", track, k))
            }
            nonempty <- nonempty + !is.null(scoped)
            rows <- rows + NROW(scoped)
        }
        expect_gte(nonempty, 25)
        expect_gte(rows, 300)
    }
})

test_that("a scope over several pairs gives the rows of the whole pairs with multitasking", {
    local_scope_query_db()
    scope <- rbind(
        gintervals.2d("chr1", 240000, 260000, "chr1", 230000, 280000),
        gintervals.2d("chr2", 0, 300000, "chr2", 100000, 120000),
        gintervals.2d("chr1", 100000, 120000, "chr2", 0, 300000),
        gintervals.2d("chrX", 0, 200000, "chr1", 0, 500000),
        gintervals.2d("chr1", 0, 30000, "chr1", 470000, 500000)
    )
    for (track in c("rects_sub", "points_sub")) {
        expected <- withr::with_options(list(gmultitasking = FALSE), whole_pair(gextract(track, scope)))
        expect_gt(nrow(expected), 40)
        withr::with_options(list(gmultitasking = TRUE, gmin.scope4process = 0, gmax.processes = 4), {
            expect_identical(gextract(track, scope), expected)
        })
    }
})

test_that("a part of a 2D track away from the scope is not read", {
    db <- local_scope_query_db()
    withr::local_options(gmultitasking = FALSE)
    # Quads of more than gtrack.chunk.size bytes are chunks of their own
    grid <- expand.grid(x = seq(500, 499999, 1000), y = seq(500, 499999, 1000))
    withr::with_options(list(gtrack.chunk.size = 10000), {
        gtrack.2d.create("corrupt", "", gintervals.2d("chr1", grid$x, grid$x + 100, "chr1", grid$y, grid$y + 100), grid$x %% 7)
    })
    scope <- rbind(
        gintervals.2d("chr1", 20000, 90000, "chr1", 30000, 110000),
        gintervals.2d("chr1", 150000, 160000, "chr1", 5000, 15000)
    )
    intact <- gextract("corrupt", scope)
    expect_gt(nrow(intact), 1000)

    # The file starts with chunks of the first quad (NW), away from the scope: damage their sizes
    path <- file.path(db, "tracks", "corrupt.track", "chr1-chr1")
    con <- file(path, "r+b")
    seek(con, 20, rw = "write")
    writeBin(raw(8), con)
    close(con)

    expect_identical(gextract("corrupt", scope), intact)
    expect_error(whole_pair(gextract("corrupt", scope)), "Invalid chunk size")
})

test_that("a track written for other chromosome sizes gives the rows of the whole pair", {
    restore_groot_on_exit()
    dbs <- c(tempfile("sizes_"), tempfile("sizes_"))
    withr::defer(unlink(dbs, recursive = TRUE))
    withr::local_options(gmultitasking = FALSE)
    for (i in 1:2) create_test_db(dbs[i], data.frame(chrom = "chr1", size = c(1000000, 500000)[i]))
    for (size in c(1000000, 250000)) {
        # 21 rectangles split the root: 19 in its NW quad, one in SW, and the last one in SW and SE
        x <- c(1000 * 0:18, size / 2 - 40, size / 2 - 10)
        y <- c(rep(size * 0.6, 19), 100, 100)
        intervals <- data.frame(
            chrom1 = "chr1", start1 = x, end1 = x + c(rep(10, 19), 20, 20),
            chrom2 = "chr1", start2 = y, end2 = y + c(rep(10, 19), 100, 100)
        )
        unlink(dbs[1], recursive = TRUE)
        create_test_db(dbs[1], data.frame(chrom = "chr1", size = size))
        suppressMessages(gsetroot(dbs[1]))
        gtrack.2d.create("other", "", intervals, c(rep(1, 19), 2, 3))
        dir.create(file.path(dbs[2], "tracks"), showWarnings = FALSE)
        file.copy(file.path(dbs[1], "tracks", "other.track"), file.path(dbs[2], "tracks"), recursive = TRUE)
        suppressMessages(gsetroot(dbs[2]))
        gdb.reload()

        for (scope in list(
            gintervals.2d("chr1", size / 2 - 50, size / 2, "chr1", 50, 250),
            gintervals.2d("chr1", 0, 500000, "chr1", 0, 400000)
        )) {
            rows <- gextract("other", scope)
            expect_true(all(2:3 %in% rows$other))
            expect_identical(rows, whole_pair(gextract("other", scope)))
        }
        unlink(file.path(dbs[2], "tracks", "other.track"), recursive = TRUE)
    }
})

test_that("a rectangle across the edge of a scope that is a quad keeps its place", {
    restore_groot_on_exit()
    db <- tempfile("quad_edge_")
    withr::defer(unlink(db, recursive = TRUE))
    withr::local_options(gmultitasking = FALSE)
    create_test_db(db, data.frame(chrom = "chr1", size = 500000))
    suppressMessages(gsetroot(db))
    # 21 rectangles split the root: 19 in its NW quad, one in SW, then one in SW and SE. The SE quad is
    # visited before SW, so the last rectangle comes first.
    x <- c(1000 * 0:18, 1000, 249000)
    y <- c(rep(300000, 19), 1000, 1000)
    intervals <- gintervals.2d("chr1", x, x + c(rep(10, 19), 1000, 2000), "chr1", y, y + c(rep(10, 19), 1000, 1000))
    gtrack.2d.create("quad_edge", "", intervals, c(rep(1, 19), 2, 3))
    rows <- gextract("quad_edge", gintervals.2d("chr1", 0, 250000, "chr1", 0, 250000))
    expect_equal(rows$quad_edge, c(3, 2))
    expect_identical(rows, whole_pair(gextract("quad_edge", gintervals.2d("chr1", 0, 250000, "chr1", 0, 250000))))
})

test_that("the values of the iterated 2D track taken from its objects are those of queries of the tree", {
    local_scope_query_db()
    withr::local_options(gmultitasking = FALSE)
    withr::local_seed(60427)
    # Values that are NaN, and a rectangle that fills the NW quad of the root: 20 small rectangles in the
    # other quads split the root, so this one is alone in a leaf whose arena it covers
    x <- 260000 + 1000 * 0:19
    nan_rects <- rbind(
        gintervals.2d("chr1", 0, 250000, "chr1", 250000, 500000),
        gintervals.2d("chr1", x, x + c(10, 500), "chr1", x - 255000, x - 255000 + c(700, 20))
    )
    gtrack.2d.create("rects_nan", "", nan_rects, c(1.5, rep(c(2, NaN, -3.25, 7), 5)))
    expect_equal(sum(is.nan(gextract("rects_nan", gintervals.2d("chr1"))$rects_nan)), 5)

    bands <- list(NULL, NULL, NULL, c(-50000, 50000), c(-200000, -1000), c(1000, 400000), c(-3, 7))
    tracks <- c("rects", "rects_sub", "points_sub", "points", "rects_nan")
    for (track in tracks) {
        for (func in c("area", "weighted.sum", "min", "max", "avg")) gvtrack.create(paste0("v_", func), track, func)
        gvtrack.create("v_shift", track, "weighted.sum")
        gvtrack.iterator.2d("v_shift", sshift1 = -3000, eshift1 = 2000, sshift2 = -500, eshift2 = 4000)
        gvtrack.create("v_exists", track, "exists")
        gvtrack.create("v_other", sample(setdiff(tracks, track), 1), "max")
        rows <- 0
        for (k in 1:40) {
            scope <- if (track == "rects_nan" && k %% 2) gintervals.2d("chr1") else random_scope()
            band <- bands[[sample(length(bands), 1)]]
            calls <- list(
                function() gextract(track, "v_area", "v_weighted.sum", "v_min", "v_max", "v_avg", scope, iterator = track, band = band),
                function() gextract(paste0(track, " + v_shift"), "v_other", scope, iterator = track, band = band, colnames = c("a", "b")),
                function() gextract("v_avg", "v_exists", scope, iterator = track, band = band),
                function() gsummary("v_weighted.sum", scope, iterator = track, band = band),
                function() gquantiles(track, c(0.2, 0.5, 0.9), scope, band = band)
            )
            for (i in seq_along(calls)) {
                from_objects <- calls[[i]]()
                if (!identical(from_objects, whole_pair(calls[[i]]()))) {
                    fail(sprintf("%s, scope %d, call %d: the values differ from those of the queries", track, k, i))
                }
                if (i == 1) rows <- rows + NROW(from_objects)
            }
        }
        expect_gte(rows, if (track == "rects_nan") 100 else 300)
    }
})

# Many disjoint intervals: cells of a grid over a chromosome pair, whole (so that they share edges) or shrunk
grid_scope <- function(chrom1, chrom2, n) {
    cell <- sample(c(700, 4000, 2^14, 31250), 1)
    n1 <- floor(scope_query_sizes[[chrom1]] / cell)
    n2 <- floor(scope_query_sizes[[chrom2]] / cell)
    i <- sample(n1, 3 * n, TRUE) - 1
    j <- if (chrom1 == chrom2 && runif(1) < 0.5) pmin(n2 - 1, pmax(0, i + sample(-3:3, 3 * n, TRUE))) else sample(n2, 3 * n, TRUE) - 1
    cells <- unique(data.frame(i = i, j = j))
    cells <- cells[seq_len(min(n, nrow(cells))), ]
    cut <- function() if (runif(1) < 0.5) 0 else floor(runif(nrow(cells)) * cell / 3)
    data.frame(
        chrom1 = chrom1, start1 = cells$i * cell + cut(), end1 = (cells$i + 1) * cell - cut(),
        chrom2 = chrom2, start2 = cells$j * cell + cut(), end2 = (cells$j + 1) * cell - cut()
    )
}

test_that("many scattered scope intervals give the rows of the whole pair, in their order", {
    local_scope_query_db()
    withr::local_options(gmultitasking = FALSE)
    withr::local_seed(60427)
    bands <- list(NULL, NULL, c(-50000, 50000), c(-200000, -1000), c(1000, 400000), c(-3, 7))
    pairs <- list(
        rects = list(c("chr1", "chr1"), c("chr1", "chr2"), c("chrX", "chr1")),
        rects_sub = list(c("chr1", "chr1"), c("chr1", "chr2"), c("chrX", "chr1")),
        points_sub = list(c("chr1", "chr1"), c("chr1", "chr2"), c("chr2", "chr2")),
        points = list(c("chr1", "chr1"), c("chr1", "chr2"), c("chr2", "chr2"))
    )
    for (track in names(pairs)) {
        gvtrack.create("v_ws", track, "weighted.sum")
        rows <- 0
        for (k in 1:40) {
            scope <- do.call(rbind, lapply(sample(pairs[[track]], sample(2, 1)), function(pair) {
                grid_scope(pair[1], pair[2], sample(c(2, 10, 60, 250), 1))
            }))
            scope <- scope[sample(nrow(scope)), ]
            band <- bands[[sample(length(bands), 1)]]
            scoped <- gextract(track, "v_ws", scope, iterator = track, band = band)
            whole <- whole_pair(gextract(track, "v_ws", scope, iterator = track, band = band))
            if (!identical(scoped, whole)) {
                fail(sprintf("%s, scope %d: the rows differ from those of the whole pair", track, k))
            }
            rows <- rows + NROW(scoped)
        }
        expect_gte(rows, 300)
    }
})

test_that("the part of a 2D track between scope intervals far apart is not read", {
    db <- local_scope_query_db()
    withr::local_options(gmultitasking = FALSE)
    # Quads of more than gtrack.chunk.size bytes are chunks of their own
    grid <- expand.grid(x = seq(500, 499999, 1000), y = seq(500, 499999, 1000))
    withr::with_options(list(gtrack.chunk.size = 10000), {
        gtrack.2d.create("corrupt", "", gintervals.2d("chr1", grid$x, grid$x + 100, "chr1", grid$y, grid$y + 100), grid$x %% 7)
    })
    # Two corners of the pair: the box around them is the whole pair
    scope <- rbind(
        gintervals.2d("chr1", 0, 60000, "chr1", 0, 60000),
        gintervals.2d("chr1", 440000, 500000, "chr1", 440000, 500000)
    )
    intact <- gextract("corrupt", scope)
    expect_equal(nrow(intact), 7200)

    # The file starts with chunks of the first quad (NW), which the scope does not reach: damage their sizes
    path <- file.path(db, "tracks", "corrupt.track", "chr1-chr1")
    con <- file(path, "r+b")
    seek(con, 20, rw = "write")
    writeBin(raw(8), con)
    close(con)

    expect_identical(gextract("corrupt", scope), intact)
    expect_error(whole_pair(gextract("corrupt", scope)), "Invalid chunk size")
})
