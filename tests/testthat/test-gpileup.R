# gpileup against weighted.sum on one rectangle per anchor and cell, on per-chromosome and
# indexed databases.

BIN <- 1000
RADIUS <- 4000

pileup_db <- function(format) {
    d <- tempfile("pileup_")
    dir.create(d)
    chroms <- c("chr1", "chr2")
    sizes <- c(500000, 300000)
    seqs <- sprintf(">%s\n%s\n", chroms, vapply(sizes, function(n) strrep("A", n), ""))
    if (format == "indexed") {
        fas <- file.path(d, "genome.fasta")
        cat(seqs, sep = "", file = fas)
    } else {
        fas <- file.path(d, paste0(chroms, ".fasta"))
        for (i in seq_along(chroms)) cat(seqs[i], file = fas[i])
    }
    db <- tempfile("pileup_db_")
    suppressMessages(gdb.create(groot = db, fasta = fas, format = format))
    withr::defer(unlink(c(db, d), recursive = TRUE), envir = testthat::teardown_env())
    gdb.init(db)
    db
}

# Two POINTS tracks of cis contacts on chr1, mostly short range, some at the start of the
# chromosome and on the diagonal, NaN values among them.
import_contacts <- function() {
    set.seed(60427)
    for (k in 1:2) {
        n <- 4000
        x <- sample(0:499999, n, replace = TRUE)
        y <- pmin(pmax(x + sample(-9000:9000, n, replace = TRUE), 0L), 499999L)
        x[1:20] <- sample(0:2999, 20)
        y[1:20] <- sample(0:2999, 20)
        y[21:40] <- x[21:40]
        v <- round(runif(n), 3) + k
        v[41:50] <- NaN
        f <- tempfile(fileext = ".tsv")
        write.table(data.frame(
            chrom1 = "chr1", start1 = x, end1 = x + 1L, chrom2 = "chr1", start2 = y, end2 = y + 1L, value = v
        ), f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NaN")
        gtrack.2d.import(paste0("pile", k), "", f)
        unlink(f)
    }
    c("pile1", "pile2")
}

# [anchor, cell] sums of one track from gextract with a weighted.sum vtrack
reference <- function(track, anchors, upper) {
    side <- 2 * RADIUS / BIN + 1
    cells <- if (upper) {
        data.frame(i = rep(seq_len(side), side:1), j = unlist(lapply(seq_len(side), function(i) i:side)))
    } else {
        data.frame(i = rep(seq_len(side), each = side), j = rep(seq_len(side), side))
    }
    sizes <- gintervals.all()
    gvtrack.create("pv", track, "weighted.sum")
    withr::defer(gvtrack.rm("pv"))
    out <- matrix(0, nrow(anchors), nrow(cells))
    for (a in seq_len(nrow(anchors))) {
        size <- sizes$end[as.character(sizes$chrom) == as.character(anchors$chrom[a])]
        left <- anchors$start[a] + (anchors$end[a] - anchors$start[a]) %/% 2 - RADIUS - BIN %/% 2
        clip <- function(v) pmin(pmax(v, 0), size)
        r <- data.frame(
            chrom1 = anchors$chrom[a], start1 = clip(left + (cells$i - 1) * BIN), end1 = clip(left + cells$i * BIN),
            chrom2 = anchors$chrom[a], start2 = clip(left + (cells$j - 1) * BIN), end2 = clip(left + cells$j * BIN),
            cell = seq_len(nrow(cells))
        )
        r <- r[r$start1 < r$end1 & r$start2 < r$end2, ]
        if (!nrow(r)) next
        e <- gextract("pv", intervals = r[, 1:6], iterator = r[, 1:6])
        m <- match(paste(e$start1, e$start2), paste(r$start1, r$start2))
        out[a, r$cell[m]] <- ifelse(is.na(e$pv), 0, e$pv)
    }
    out
}

# chromosome ends, overlapping and duplicate anchors in no order, a chromosome without
# contacts, an even-length anchor
ANCHORS <- data.frame(
    chrom = c("chr1", "chr1", "chr1", "chr1", "chr2", "chr1", "chr1"),
    start = c(250000, 100, 251500, 250000, 1000, 499990, 77000),
    end = c(250001, 101, 251501, 250001, 1001, 499991, 77010)
)

for (format in c("per-chromosome", "indexed")) {
    test_that(paste("gpileup equals weighted.sum on every cell,", format), {
        pileup_db(format)
        tracks <- import_contacts()
        for (triangle in c("upper", "full")) {
            ref <- simplify2array(lapply(tracks, reference, anchors = ANCHORS, upper = triangle == "upper"))
            got <- gpileup(tracks, ANCHORS, BIN, RADIUS, triangle = triangle)
            expect_equal(dim(got), dim(ref))
            expect_equal(array(got, dim(got)), ref, tolerance = 1e-6)
            expect_equal(dimnames(got)[[3]], tracks)
            expect_equal(nrow(attr(got, "cells")), dim(got)[2])
            pooled <- gpileup(list(both = tracks), ANCHORS, BIN, RADIUS, triangle = triangle, reduce = "sum")
            expect_equal(dim(pooled), c(dim(ref)[2], 1L))
            expect_equal(unname(pooled[, 1]), colSums(apply(ref, c(1, 2), sum)), tolerance = 1e-6)
        }
        expect_true(any(ref[1:5, , ] != 0))
        expect_true(all(ref[5, , ] == 0)) # chr2 has no contacts
    })
}

for (format in c("per-chromosome", "indexed")) {
    test_that(paste("anchors covering most of the chromosome give the same sums,", format), {
        pileup_db(format)
        tracks <- import_contacts()
        starts <- seq(2000, 497999, by = 9000) # the windows cover chr1: the pair is read up front
        anchors <- data.frame(chrom = "chr1", start = starts, end = starts + 1)
        got <- gpileup(tracks[1], anchors, BIN, RADIUS)
        expect_equal(array(got, dim(got))[, , 1], reference(tracks[1], anchors, TRUE), tolerance = 1e-6)
    })
}

test_that("chromosome workers give the serial result in anchor order", {
    pileup_db("indexed")
    tracks <- import_contacts()
    withr::local_options(gmultitasking = FALSE)
    serial <- gpileup(tracks, ANCHORS, BIN, RADIUS)
    serial_sum <- gpileup(list(both = tracks), ANCHORS, BIN, RADIUS, reduce = "sum")
    withr::local_options(gmultitasking = TRUE, gmax.processes = 2)
    expect_identical(gpileup(tracks, ANCHORS, BIN, RADIUS), serial)
    expect_equal(gpileup(list(both = tracks), ANCHORS, BIN, RADIUS, reduce = "sum"), serial_sum, tolerance = 1e-12)
    # an anchor outside its chromosome is reported by its row of anchors, as without workers
    bad <- rbind(ANCHORS, data.frame(chrom = "chr2", start = 299999, end = 300001))
    expect_error(gpileup(tracks, bad, BIN, RADIUS), "Anchor 8 is outside")
    na <- rbind(ANCHORS, data.frame(chrom = "chr2", start = NA, end = NA))
    expect_error(gpileup(tracks, na[, c("chrom", "start")], BIN, RADIUS), "Anchor 8 is outside")
    expect_error(gpileup(tracks, rbind(bad, data.frame(chrom = "chrZ", start = 1, end = 2)), BIN, RADIUS), "chrZ")
})

test_that("gpileup validates its arguments", {
    pileup_db("per-chromosome")
    tracks <- import_contacts()
    expect_error(gpileup(tracks, ANCHORS, 1000, 4500), "multiple of binsize")
    expect_error(gpileup(tracks, ANCHORS, 0, 0), "positive")
    expect_error(gpileup(list(tracks), ANCHORS), "named list")
    expect_error(gpileup(tracks, data.frame(chrom = "chr1", start = 600000, end = 600001)), "outside")
    gtrack.2d.create("rects", "", gintervals.2d("chr1", 0, 100, "chr1", 0, 100), 1)
    expect_error(gpileup("rects", ANCHORS), "POINTS")
})
