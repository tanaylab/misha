# Virtual tracks of one 1D track projected on the two axes of a 2D scan (gvtrack.iterator(dim = 1) and
# dim = 2). In an indexed track the chromosomes share one file, and a reader moves from one to the next:
# each axis needs its own.

test_that("the two projections of an indexed 1D track keep to their own chromosomes", {
    restore_groot_on_exit()
    db <- tempfile("projections_")
    sizes <- c(chr1 = 5000, chr2 = 4000, chr3 = 3000, chr4 = 3000)
    create_test_db(db, data.frame(chrom = names(sizes), size = sizes))
    withr::defer(unlink(db, recursive = TRUE))
    suppressMessages(gsetroot(db))
    withr::defer(gvtrack.clear())
    withr::local_seed(60427)

    items <- do.call(rbind, lapply(names(sizes), function(chrom) {
        start <- seq(0, sizes[[chrom]] - 50, 50)
        data.frame(chrom = chrom, start = start, end = start + 50)
    }))
    items$value <- match(items$chrom, names(sizes)) * 1000 + items$start / 50
    gtrack.create_dense("dense", "x", items[1:3], items$value, 50, NaN)
    gtrack.create_sparse("sparse", "x", items[1:3], items$value)
    # the average of the bins that the interval, shifted and without the masked part, meets
    mask <- gintervals(names(sizes), 1000, 1100)
    expected <- function(chrom, start, end, shift = 0, filter = FALSE) {
        mapply(function(chrom, start, end) {
            hit <- items$chrom == chrom & items$start < end + shift & items$end > start + shift
            if (filter) hit <- hit & !items$start %in% c(1000, 1050)
            mean(items$value[hit])
        }, as.character(chrom), start, end, USE.NAMES = FALSE)
    }

    vtracks <- function(src) {
        gvtrack.clear()
        gvtrack.create("d1", src, "avg")
        gvtrack.iterator("d1", dim = 1)
        gvtrack.create("d1_shift", src, "avg")
        gvtrack.iterator("d1_shift", dim = 1, sshift = 500, eshift = 500)
        gvtrack.create("d2", src, "avg", filter = mask)
        gvtrack.iterator("d2", dim = 2)
        gvtrack.create("d2_shift", src, "avg")
        gvtrack.iterator("d2_shift", dim = 2, sshift = 300, eshift = 300)
    }
    pairs <- expand.grid(chrom1 = names(sizes), chrom2 = names(sizes), stringsAsFactors = FALSE)
    scopes <- list(
        all = pairs,
        # one axis stays on its chromosome, which the other one meets and leaves
        fixed2 = pairs[pairs$chrom2 == "chr2", ],
        fixed1 = pairs[pairs$chrom1 == "chr2", ],
        # the first pair is of one chromosome
        cis_first = data.frame(chrom1 = c("chr1", "chr3"), chrom2 = c("chr1", "chr4"))
    )
    check <- function(label) {
        for (src in c("dense", "sparse")) {
            vtracks(src)
            for (scope in names(scopes)) {
                scope2d <- gintervals.2d(scopes[[scope]]$chrom1, 500, 1500, scopes[[scope]]$chrom2, 600, 1600)
                for (exprs in list(c("d1", "d1_shift", "d2", "d2_shift"), c("d2_shift", "d2", "d1_shift", "d1"))) {
                    for (shared in c(FALSE, TRUE)) {
                        withr::local_options(gshared.track.backend = shared, gmultitasking = FALSE)
                        r <- gextract(exprs, scope2d, iterator = c(200, 200))
                        info <- paste(label, src, scope, exprs[1], "first, shared backend", shared)
                        expect_equal(nrow(r), nrow(scope2d) * 30, info = info)
                        expect_equal(r$d1, expected(r$chrom1, r$start1, r$end1), info = info, tolerance = 1e-6)
                        expect_equal(r$d1_shift, expected(r$chrom1, r$start1, r$end1, 500), info = info, tolerance = 1e-6)
                        expect_equal(r$d2, expected(r$chrom2, r$start2, r$end2, filter = TRUE), info = info, tolerance = 1e-6)
                        expect_equal(r$d2_shift, expected(r$chrom2, r$start2, r$end2, 300), info = info, tolerance = 1e-6)
                    }
                }
            }
        }
    }
    check("per-chromosome")
    for (track in c("dense", "sparse")) suppressMessages(gtrack.convert_to_indexed(track))
    expect_true(file.exists(file.path(db, "tracks", "dense.track", "track.idx")))
    check("indexed")
})
