# gseq.onehot and gextract.windows, on the example database (it ships with the package: its
# sequence has lowercase runs and N runs, and pymisha ships the same one, see
# tests/test_data/windows in pymisha).

# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

gdb.init_examples(withr::local_tempdir(.local_envir = teardown_env()))

# the one-hot encoding of strings, in R: x[n, c, p] = 1 if toupper(base p of string n) is
# channel c
onehot_ref <- function(seqs) {
    n <- length(seqs)
    w <- nchar(seqs[1])
    res <- array(0L, dim = c(n, 4, w))
    for (i in seq_len(n)) {
        ch <- match(strsplit(toupper(seqs[i]), "")[[1]], c("A", "C", "G", "T"))
        for (p in which(!is.na(ch))) {
            res[i, ch[p], p] <- 1L
        }
    }
    res
}

revcomp_str <- function(x) {
    vapply(x, function(s) {
        paste(rev(strsplit(chartr("ACGTacgt", "TGCAtgca", s), "")[[1]]), collapse = "")
    }, character(1), USE.NAMES = FALSE)
}

windows_iv <- function(num = 60, width = 300, seed = 3) {
    set.seed(seed)
    sizes <- gintervals.all()
    chroms <- sample(as.character(sizes$chrom), num, replace = TRUE)
    lens <- sizes$end[match(chroms, sizes$chrom)]
    starts <- floor(runif(num) * (lens - width))
    data.frame(chrom = chroms, start = starts, end = starts + width, stringsAsFactors = FALSE)
}

test_that("gseq.onehot of intervals equals the encoding of gseq.extract, lowercase and N included", {
    iv <- windows_iv()
    seqs <- gseq.extract(iv)
    # the windows do hold lowercase bases and N
    expect_true(any(grepl("[acgt]", seqs)))
    expect_true(any(grepl("N", seqs)))

    x <- gseq.onehot(iv)
    expect_identical(typeof(x), "raw")
    expect_identical(dim(x), c(nrow(iv), 4L, 300L))
    expect_identical(dimnames(x)[[2]], c("A", "C", "G", "T"))
    ref <- onehot_ref(seqs)
    expect_identical(array(as.integer(x), dim(x)), ref)
    # N is all zero, every other position has exactly one 1
    sums <- apply(array(as.integer(x), dim(x)), c(1, 3), sum)
    expect_identical(sums == 0, matrix(strsplit(paste(seqs, collapse = ""), "")[[1]] == "N", nrow = nrow(iv), byrow = TRUE))

    expect_identical(gseq.onehot(iv, dtype = "integer"), {
        r <- ref
        dimnames(r) <- list(NULL, c("A", "C", "G", "T"), NULL)
        r
    })
    xd <- gseq.onehot(iv, dtype = "double")
    expect_identical(typeof(xd), "double")
    expect_equal(array(as.numeric(xd), dim(xd)), array(as.numeric(ref), dim(ref)))
})

test_that("gseq.onehot reverse complements strand -1 rows", {
    iv <- windows_iv(40, 101)
    iv$strand <- rep(c(1, -1), 20)
    seqs <- gseq.extract(iv[, 1:3])
    x <- gseq.onehot(iv)
    seqs[iv$strand == -1] <- revcomp_str(seqs[iv$strand == -1])
    expect_identical(array(as.integer(x), dim(x)), onehot_ref(seqs))
    # = gseq.extract, which reverse complements as well
    expect_identical(gseq.onehot(gseq.extract(iv)), x)
    # character strand
    iv$strand <- ifelse(iv$strand == 1, "+", "-")
    expect_identical(gseq.onehot(iv), x)
})

test_that("gseq.onehot of strings: lowercase, N, IUPAC codes and gaps", {
    seqs <- c("ACGTNRYacgtn-.", "tttTTTgggGGa*a")
    x <- gseq.onehot(seqs, dtype = "integer")
    expect_identical(unname(x), onehot_ref(seqs))
    expect_error(gseq.onehot(c("ACGT", "ACG")), "same length")
    expect_error(gseq.onehot(NA_character_), "NA")
})

test_that("gseq.onehot pad = TRUE gives zeros outside the chromosome, as gseq.extract(pad = TRUE) gives N", {
    len1 <- gintervals.all()$end[1]
    iv <- data.frame(
        chrom = "chr1", start = c(-50, len1 - 70, -10, len1 + 5),
        end = c(50, len1 + 30, 90, len1 + 105), strand = c(1, -1, -1, 1)
    )
    expect_error(gseq.onehot(iv), "runs past")
    x <- gseq.onehot(iv, pad = TRUE)
    expect_identical(array(as.integer(x), dim(x)), onehot_ref(gseq.extract(iv, pad = TRUE)))
})

test_that("gseq.onehot checks its input", {
    expect_error(gseq.onehot(gintervals(1, c(0, 100), c(10, 120))), "same positive width")
    expect_error(gseq.onehot(gintervals(1, 0, 10), dtype = "float"))
    expect_error(gseq.onehot(data.frame(chrom = "chrZ", start = 0, end = 10)))
})

# the base codes of gseq.onehot(codes = TRUE), from its one-hot array
codes_ref <- function(x, dtype = "integer") {
    x <- array(as.integer(x), dim(x))
    res <- 4L - 4L * x[, 1, ] - 3L * x[, 2, ] - 2L * x[, 3, ] - x[, 4, ]
    res <- matrix(res, nrow = dim(x)[1])
    storage.mode(res) <- dtype
    res
}

test_that("gseq.onehot(codes = TRUE) of strings: lowercase, N, IUPAC codes and gaps", {
    expect_identical(gseq.onehot("AcGTN", codes = TRUE), matrix(as.raw(0:4), nrow = 1))
    seqs <- c("ACGTNRYacgtn-.", "tttTTTgggGGa*a")
    for (dtype in c("raw", "integer", "double")) {
        expect_identical(gseq.onehot(seqs, dtype = dtype, codes = TRUE), codes_ref(gseq.onehot(seqs), dtype))
    }
    expect_identical(gseq.onehot(character(0), codes = TRUE), matrix(raw(0), 0, 0))
    expect_identical(dim(gseq.onehot(c("", ""), codes = TRUE)), c(2L, 0L))
    expect_error(gseq.onehot(c("ACGT", "ACG"), codes = TRUE), "same length")
    expect_error(gseq.onehot(NA_character_, codes = TRUE), "NA")
})

test_that("gseq.onehot(codes = TRUE) of intervals: strand, pad and mask", {
    len1 <- gintervals.all()$end[1]
    iv <- rbind(windows_iv(60, 101, seed = 60427), data.frame(
        chrom = "chr1", start = c(-50, len1 - 70, len1 + 5, 10000), end = c(51, len1 + 31, len1 + 106, 10101)
    ))
    iv$strand <- rep(c(1, -1), 32)
    mask <- data.frame(chrom = "chr1", start = c(0, 10010, len1 - 20), end = c(20, 10030, len1))
    for (dtype in c("raw", "integer", "double")) {
        expect_identical(gseq.onehot(iv, pad = TRUE, dtype = dtype, codes = TRUE), codes_ref(gseq.onehot(iv, pad = TRUE), dtype))
        x <- gseq.onehot(iv, pad = TRUE, dtype = dtype, mask = mask, codes = TRUE)
        expect_identical(x, codes_ref(gseq.onehot(iv, pad = TRUE, mask = mask), dtype))
    }
    expect_false(identical(x, gseq.onehot(iv, pad = TRUE, dtype = "double", codes = TRUE)))
    # intervals and their strings
    expect_identical(gseq.onehot(iv, pad = TRUE, codes = TRUE), gseq.onehot(gseq.extract(iv, pad = TRUE), codes = TRUE))
    expect_error(gseq.onehot(iv, codes = TRUE), "runs past")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    expect_identical(dim(gseq.onehot(iv[1, ], codes = TRUE)), c(1L, 101L))
    expect_error(gseq.onehot(iv, codes = NA), "codes must be TRUE or FALSE")
    expect_error(gseq.onehot(iv, codes = c(TRUE, TRUE)), "codes must be TRUE or FALSE")
})

test_that("gextract.windows centres the windows and matches gseq.onehot and gextract.matrix", {
    iv <- windows_iv(50, 1, seed = 11)
    iv$end <- iv$start + sample(1:400, nrow(iv), replace = TRUE)
    iv$name <- paste0("r", seq_len(nrow(iv)))
    w <- gextract.windows(iv, tracks = c("dense_track", sp = "sparse_track"), width = 301, signal_width = 200, binsize = 20)

    kept <- w$intervals$index
    expect_true(length(kept) > 30)
    mids <- iv$start[kept] + (iv$end[kept] - iv$start[kept]) %/% 2
    expect_identical(w$intervals$start, mids - 150)
    expect_identical(w$intervals$end, mids + 151)
    expect_identical(w$intervals$signal_start, mids - 100)
    expect_identical(w$intervals$signal_end, mids + 100)
    expect_identical(w$intervals$name, iv$name[kept])
    expect_identical(sort(c(kept, w$dropped$index)), seq_len(nrow(iv)))

    expect_identical(w$x, gseq.onehot(w$intervals[, c("chrom", "start", "end")]))
    m <- gextract.matrix("dense_track", "sparse_track",
        intervals = data.frame(chrom = w$intervals$chrom, start = w$intervals$signal_start, end = w$intervals$signal_end),
        iterator = 20
    )
    expect_identical(dim(w$y), c(length(kept), 2L, 10L))
    expect_identical(dimnames(w$y)[[2]], c("dense_track", "sp"))
    expect_identical(unname(w$y[, 1, ]), unname(m[, , 1]))
    expect_identical(unname(w$y[, 2, ]), unname(m[, , 2]))

    # sequence only
    w2 <- gextract.windows(iv, width = 301)
    expect_null(w2$y)
    expect_identical(w2$x, gseq.onehot(w2$intervals[, 1:3]))
    expect_null(gextract.windows(iv, tracks = "dense_track", width = 301, sequence = FALSE)$x)
})

test_that("gextract.windows drops windows off the chromosome, and jitter widens both windows", {
    len1 <- gintervals.all()$end[1]
    iv <- data.frame(chrom = "chr1", start = c(100, 1000, len1 - 1000, len1 - 140, 5000), end = c(101, 1001, len1 - 999, len1 - 139, 5001))
    w <- gextract.windows(iv, tracks = "dense_track", width = 200, signal_width = 100, jitter = 50)
    expect_identical(w$intervals$index, c(2L, 3L, 5L))
    expect_identical(w$dropped, data.frame(index = c(1L, 4L), reason = "off_chrom", stringsAsFactors = FALSE))
    expect_identical(dim(w$x), c(3L, 4L, 300L))
    expect_identical(dim(w$y), c(3L, 1L, 200L))
    expect_identical(w$intervals$start, iv$start[c(2, 3, 5)] - 150)
    expect_identical(w$intervals$signal_start, iv$start[c(2, 3, 5)] - 100)

    # a signal window wider than the sequence window decides by itself
    w <- gextract.windows(iv, tracks = "dense_track", width = 10, signal_width = 300)
    expect_identical(w$dropped$index, c(1L, 4L))
    expect_identical(gextract.windows(iv, width = 10)$dropped$index, integer(0))
})

test_that("gextract.windows reverse complements strand -1 rows and reverses their signals", {
    iv <- windows_iv(30, 1, seed = 5)
    iv$strand <- rep(c(-1, 1, 0), 10)
    w <- gextract.windows(iv, tracks = "dense_track", width = 100, binsize = 10)
    wf <- gextract.windows(iv, tracks = "dense_track", width = 100, binsize = 10, use_strand = FALSE)
    neg <- w$intervals$strand == -1
    expect_true(any(neg))
    expect_identical(w$x[!neg, , , drop = FALSE], wf$x[!neg, , , drop = FALSE])
    expect_identical(unname(w$x[neg, , , drop = FALSE]), unname(wf$x[neg, 4:1, 100:1, drop = FALSE]))
    expect_identical(w$y[neg, , , drop = FALSE], wf$y[neg, , 10:1, drop = FALSE])
    expect_identical(w$y[!neg, , , drop = FALSE], wf$y[!neg, , , drop = FALSE])
    seqs <- gseq.extract(w$intervals[, c("chrom", "start", "end", "strand")])
    expect_identical(array(as.integer(w$x), dim(w$x)), onehot_ref(seqs))
})

test_that("gextract.windows drops windows that overlap the exclusion intervals", {
    iv <- data.frame(chrom = "chr1", start = c(1000, 2000, 3000, 4000), end = c(1001, 2001, 3001, 4001))
    # windows [950, 1050), [1950, 2050), [2950, 3050), [3950, 4050)
    excl <- data.frame(
        chrom = c("chr1", "chr1", "chr1", "chrNotThere", "chr1"),
        start = c(1050, 2049, 2900, 3960, 3990),
        end = c(1100, 2060, 2950, 3970, 3990)
    )
    w <- gextract.windows(iv, width = 100, exclude = excl)
    # [1050, 1100) touches but does not overlap; [2049, 2060) overlaps by one base; [2900, 2950)
    # ends where the window starts; the empty [3990, 3990) and the unknown chromosome count for
    # nothing
    expect_identical(w$dropped, data.frame(index = 2L, reason = "excluded", stringsAsFactors = FALSE))
    # a long exclusion interval that starts well before the window
    excl2 <- data.frame(chrom = "chr1", start = c(10, 500), end = c(3500, 600))
    expect_identical(gextract.windows(iv, width = 100, exclude = excl2)$dropped$index, 1:3)
    # off_chrom wins over excluded
    w <- gextract.windows(rbind(data.frame(chrom = "chr1", start = 10, end = 11), iv), width = 100, exclude = data.frame(chrom = "chr1", start = 0, end = 100))
    expect_identical(w$dropped$reason, "off_chrom")
})

test_that("gextract.windows count filters", {
    iv <- windows_iv(40, 1, seed = 8)
    w <- gextract.windows(iv, tracks = c(d = "dense_track", s = "sparse_track"), width = 200, binsize = 10)
    counts <- rowSums(w$y[, "s", ], na.rm = TRUE)
    lo <- quantile(counts, 0.25)
    hi <- quantile(counts, 0.75)
    wf <- gextract.windows(iv, tracks = c(d = "dense_track", s = "sparse_track"), width = 200, binsize = 10, min_counts = lo, max_counts = hi, count_track = "s")
    keep <- counts >= lo & counts <= hi
    expect_identical(wf$intervals$index, w$intervals$index[keep])
    expect_identical(wf$x, w$x[keep, , , drop = FALSE])
    expect_identical(wf$y, w$y[keep, , , drop = FALSE])
    dropped <- wf$dropped[wf$dropped$reason != "off_chrom", ]
    expect_identical(dropped$index, w$intervals$index[!keep])
    expect_identical(dropped$reason, ifelse(counts[!keep] < lo, "min_counts", "max_counts"))
    # by index
    expect_identical(gextract.windows(iv, tracks = c(d = "dense_track", s = "sparse_track"), width = 200, binsize = 10, min_counts = lo, count_track = 2)$intervals$index, w$intervals$index[counts >= lo])
    expect_error(gextract.windows(iv, width = 200, min_counts = 1), "tracks")
    expect_error(gextract.windows(iv, tracks = "dense_track", width = 200, min_counts = 1, count_track = 2), "count_track")
})

test_that("gextract.windows labels the sets of a list and keeps their order", {
    pos <- data.frame(chrom = "chr1", start = c(1000, 2000), end = c(1001, 2001), score = c(1, 2))
    neg <- data.frame(chrom = "chr2", start = c(5000, 10, 7000), end = c(5001, 11, 7001), score = c(0, 0, 0))
    w <- gextract.windows(list(pos = pos, neg = neg), width = 100)
    expect_identical(w$intervals$set, c("pos", "pos", "neg", "neg"))
    expect_identical(w$intervals$index, c(1L, 2L, 3L, 5L))
    expect_identical(w$intervals$score, c(1, 2, 0, 0))
    expect_identical(w$dropped$index, 4L)
    expect_identical(gextract.windows(list(pos, neg), width = 100)$intervals$set, c(1L, 1L, 2L, 2L))
})

test_that("gextract.windows keeps the strand of a set when other sets have none, or in another form", {
    pos <- data.frame(chrom = "chr1", start = c(1000, 2000, 3000), end = c(1001, 2001, 3001))
    neg <- data.frame(chrom = "chr2", start = c(5000, 7000), end = c(5001, 7001))
    read <- function(iv, ...) gextract.windows(iv, tracks = "dense_track", width = 100, binsize = 10, ...)
    strand <- c(-1, 1, -1)
    label <- c("-", "+", "-")
    p <- read(cbind(pos, strand = strand))
    n <- read(neg)
    plus <- read(pos)
    expect_false(identical(p$x, plus$x))
    expect_false(identical(p$y, plus$y))
    for (s in list(strand, label, factor(label))) {
        for (first in c(TRUE, FALSE)) {
            sets <- list(pos = cbind(pos, strand = s), neg = neg)
            w <- read(if (first) sets else rev(sets))
            i <- w$intervals$set == "pos"
            expect_identical(w$x[i, , ], p$x[, , ])
            expect_identical(w$y[i, , ], p$y[, , ])
            expect_identical(w$x[!i, , ], n$x[, , ])
            expect_identical(w$y[!i, , ], n$y[, , ])
            expect_identical(as.character(w$intervals$strand[!i]), rep(if (is.numeric(s)) "0" else ".", 2))
        }
        w <- read(list(pos = cbind(pos, strand = s), neg = neg), use_strand = FALSE)
        expect_identical(w$x[1:3, , ], plus$x[, , ])
        expect_identical(w$y[1:3, , ], plus$y[, , ])
    }
    # numbers in one set and labels in another
    both <- read(list(cbind(pos, strand = strand), cbind(pos, strand = label), cbind(pos, strand = factor(label))))
    for (k in 0:2) {
        expect_identical(both$x[3 * k + 1:3, , ], p$x[, , ])
        expect_identical(both$y[3 * k + 1:3, , ], p$y[, , ])
    }
    expect_identical(both$intervals$strand, rep(strand, 3))
    # sets without a strand give no strand column, and other columns are kept only when every set has them
    expect_null(read(list(pos, neg))$intervals$strand)
    expect_null(read(list(cbind(pos, score = 1), neg))$intervals$score)
})

test_that("a strand that is not a strand is an error, as in gseq.extract", {
    iv <- gintervals(1, c(10000, 20000), c(10012, 20012))
    good <- cbind(iv, strand = c(1, -1))
    for (bad in list("-1", "minus", NA_character_, factor("rev"), 5, 0.5, NA_real_, TRUE)) {
        x <- cbind(iv, strand = bad)
        expect_error(gseq.extract(x))
        expect_error(gseq.onehot(x), "strand")
        expect_error(gextract.windows(x, width = 100), "strand")
        expect_error(gextract.windows(x, tracks = "dense_track", width = 100, sequence = FALSE), "strand")
        expect_error(gextract.windows(list(good, x), width = 100), "strand")
        expect_error(gseq.edit.transplant(iv, x), "strand")
        # not read
        expect_identical(gextract.windows(x, width = 100, use_strand = FALSE)$x, gextract.windows(iv, width = 100)$x)
    }
    # nor in a list of sets, whose strands are put in one form; with use_strand the error names the set
    plain <- gextract.windows(list(a = iv, b = iv), width = 100)$x
    for (bad in list(NA, "bad", NA_character_, factor("rev"), 5, NA_real_, TRUE)) {
        for (first in list(c(1, -1), c("+", "-"))) {
            sets <- list(a = cbind(iv, strand = first), b = cbind(iv, strand = bad))
            expect_identical(gextract.windows(sets, width = 100, use_strand = FALSE)$x, plain)
            expect_error(gextract.windows(sets, width = 100), "Set b: .*strand")
        }
    }
    # a set without rows has no strand to refuse
    none <- data.frame(chrom = character(0), start = numeric(0), end = numeric(0), strand = logical(0))
    for (use in c(TRUE, FALSE)) {
        w <- gextract.windows(list(a = good, b = none), width = 100, use_strand = use)
        expect_identical(w$x, gextract.windows(good, width = 100, use_strand = use)$x)
    }
    for (plus in list(1, 0, 1L, "+", ".", "*", "", factor("+"))) {
        expect_identical(gseq.onehot(cbind(iv, strand = plus)), gseq.onehot(iv))
    }
    for (minus in list(-1, -1L, "-", factor("-"))) {
        expect_identical(gseq.onehot(cbind(iv, strand = minus)), gseq.onehot(cbind(iv, strand = -1)))
    }
})

test_that("a column whose name only starts with 'strand' is not the strand", {
    iv <- gintervals(1, c(10000, 20000), c(10012, 20012))
    other <- cbind(iv, strand_bias = c(-1, 0.3))
    mask <- gintervals(1, 10000, 10004)
    expect_identical(gseq.onehot(other), gseq.onehot(iv))
    expect_identical(gseq.onehot(other, mask = mask), gseq.onehot(iv, mask = mask))
    expect_identical(gseq.extract(other, mask = mask), gseq.extract(iv, mask = mask))
    expect_identical(gseq.edit.transplant(iv, other), gseq.edit.transplant(iv, iv))
    w <- gextract.windows(other, tracks = "dense_track", width = 100, binsize = 10)
    ref <- gextract.windows(iv, tracks = "dense_track", width = 100, binsize = 10)
    expect_identical(w$x, ref$x)
    expect_identical(w$y, ref$y)
    expect_null(w$intervals[["strand"]])
    expect_identical(w$intervals$strand_bias, c(-1, 0.3))
})

test_that("gextract.windows warns of the caller's columns that it drops", {
    iv <- gintervals(1, c(10000, 20000), c(10001, 20001))
    windows <- function(x, ...) gextract.windows(x, width = 100, ...)
    # the columns that the message names, all in one warning
    dropped <- function(expr) {
        messages <- character(0)
        withCallingHandlers(expr, warning = function(w) {
            messages <<- c(messages, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
        if (!length(messages)) {
            return(NULL)
        }
        expect_length(messages, 1)
        regmatches(messages, gregexpr("'[^']+'", messages))[[1]]
    }
    own <- cbind(iv, index = 5:6, set = "s", signal_start = 1, signal_end = 2, score = 3)
    expect_identical(dropped(windows(own)), c("'index'", "'set'"))
    expect_identical(dropped(windows(own, tracks = "dense_track")), c("'index'", "'set'", "'signal_start'", "'signal_end'"))
    expect_identical(suppressWarnings(windows(own))$intervals$signal_start, c(1, 1))
    expect_identical(dropped(windows(list(own, iv))), c("'index'", "'set'"))

    twice <- cbind(iv, a = 1:2, b = 3:4)
    names(twice)[5] <- "a"
    expect_identical(dropped(windows(twice)), "'a'")
    expect_null(dropped(windows(list(iv, twice)))) # 'a' is not in every set
    expect_identical(dropped(windows(list(twice, cbind(iv, a = 1)))), "'a'")
    expect_identical(suppressWarnings(windows(twice))$intervals$a, 1:2)

    # nothing of the caller's is lost
    plain <- cbind(iv, strand = c(1, -1), score = 1)
    expect_null(dropped(windows(plain, tracks = "dense_track")))
    expect_null(dropped(windows(list(pos = plain, neg = iv), tracks = "dense_track")))
})

test_that("gextract.windows checks its arguments and handles no windows", {
    iv <- gintervals(1, 1000, 1001)
    expect_error(gextract.windows(iv), "Usage")
    expect_error(gextract.windows(iv, width = 0), "width")
    expect_error(gextract.windows(iv, tracks = "dense_track", width = 100, binsize = 30), "binsize")
    w <- gextract.windows(gintervals(1, 10, 11), tracks = "dense_track", width = 100)
    expect_identical(dim(w$x), c(0L, 4L, 100L))
    expect_identical(dim(w$y), c(0L, 1L, 100L))
    expect_identical(nrow(w$intervals), 0L)
})

test_that("gextract.windows works with virtual tracks and track expressions", {
    gvtrack.create("dsum", "dense_track", func = "sum")
    withr::defer(gvtrack.rm("dsum"))
    iv <- windows_iv(20, 1, seed = 2)
    w <- gextract.windows(iv, tracks = c("dsum", "dense_track * 2"), width = 100, binsize = 25)
    m <- gextract.matrix("dsum", "dense_track * 2", intervals = w$intervals[, 1:3], iterator = 25)
    expect_identical(unname(w$y[, 1, ]), unname(m[, , 1]))
    expect_identical(unname(w$y[, 2, ]), unname(m[, , 2]))
})

test_that("gseq.onehot leaves the lifetime counters balanced, on errors too", {
    x <- gseq.onehot(gintervals(1, 0, 10))
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    expect_error(gseq.onehot(data.frame(chrom = "chr1", start = -5, end = 5)), "runs past")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    expect_error(gseq.onehot(c("ACGT", "AC")), "same length")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    expect_error(.gcall("C_gseq_onehot", "chrNope", 0, 10, FALSE, FALSE, 0L, FALSE, NULL, NULL, NULL, .misha_env()), "does not exist")
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
})

# The sequences with N at every genome position inside an interval of mask (a loop)
masked_ref <- function(iv, seqs, mask) {
    all <- as.character(gintervals.all()$chrom)
    canon <- all[match(sub("^chr", "", as.character(mask$chrom)), sub("^chr", "", all))]
    minus <- if (is.null(iv$strand)) rep(FALSE, nrow(iv)) else iv$strand %in% c(-1, "-")
    vapply(seq_len(nrow(iv)), function(i) {
        chars <- strsplit(seqs[i], "")[[1]]
        for (k in seq_along(chars)) {
            p <- if (minus[i]) iv$end[i] - k else iv$start[i] + k - 1
            if (any(canon == as.character(iv$chrom[i]) & mask$start <= p & p < mask$end)) {
                chars[k] <- "N"
            }
        }
        paste(chars, collapse = "")
    }, character(1))
}

mask_test_data <- function() {
    iv <- windows_iv(num = 24, width = 120, seed = 60427)
    iv$strand <- ifelse(seq_len(24) %% 2 == 0, -1, 1)
    set.seed(60427)
    # around the windows: nested, overlapping, unsorted, named by alias ("1" for "chr1")
    pick <- sample(24, 30, replace = TRUE)
    a <- iv$start[pick] + sample(-20:119, 30, replace = TRUE)
    mask <- data.frame(chrom = iv$chrom[pick], start = a, end = a + sample(1:39, 30, replace = TRUE))
    third <- seq(1, 30, by = 3)
    mask$chrom[third] <- sub("^chr", "", mask$chrom[third])
    list(iv = iv, mask = mask)
}

test_that("gseq.onehot and gseq.extract mask bases as N", {
    d <- mask_test_data()
    iv <- d$iv
    mask <- d$mask
    want <- masked_ref(iv, gseq.extract(iv), mask)
    expect_false(identical(want, gseq.extract(iv)))
    expect_gt(sum(nchar(gsub("[^N]", "", want))), 100)
    expect_identical(gseq.extract(iv, mask = mask), want)
    expect_identical(gseq.onehot(iv, mask = mask, dtype = "double"), .gonehot_dimnames(onehot_ref(want) + 0))
    expect_identical(gseq.onehot(iv, mask = mask, dtype = "integer"), .gonehot_dimnames(onehot_ref(want)))
    expect_identical(gseq.onehot(iv, mask = mask), .gonehot_dimnames(array(as.raw(onehot_ref(want)), dim = c(24L, 4L, 120L))))

    # past the chromosome ends with pad
    shift <- min(iv$start) + 30
    ivp <- transform(iv, start = start - shift, end = end - shift)
    maskp <- transform(mask, start = start - shift, end = end - shift)
    want <- masked_ref(ivp, gseq.extract(ivp, pad = TRUE), maskp)
    expect_identical(gseq.extract(ivp, pad = TRUE, mask = maskp), want)
    expect_identical(gseq.onehot(ivp, pad = TRUE, mask = maskp, dtype = "integer"), .gonehot_dimnames(onehot_ref(want)))

    # an empty mask changes nothing
    expect_identical(gseq.extract(iv, mask = mask[0, ]), gseq.extract(iv))
    expect_error(gseq.extract(iv, mask = transform(mask, chrom = "chr9")), "not in the genome")
    expect_error(gseq.onehot("ACGT", mask = mask), "intervals of the genome")
    expect_error(gseq.onehot(iv, mask = c(1, 2)), "data frame of intervals")
    expect_error(gseq.extract(iv, mask = c(1, 2)), "data frame of intervals")
})

test_that("mask: many windows and mask rows, an NA refused, end = Inf to the chromosome end", {
    set.seed(60427)
    all <- gintervals.all()
    n <- 400
    k <- sample(nrow(all), n, TRUE)
    st <- floor(stats::runif(n) * (all$end[k] - 200))
    iv <- data.frame(chrom = all$chrom[k], start = st, end = st + 200, strand = sample(c(1, -1), n, TRUE))
    m <- 3000
    mk <- sample(nrow(all), m, TRUE)
    ms <- floor(stats::runif(m) * all$end[mk])
    mask <- data.frame(chrom = all$chrom[mk], start = ms, end = ms + sample(1:40, m, TRUE))
    seqs <- gseq.extract(iv)
    want <- masked_ref(iv, seqs, mask)
    expect_identical(gseq.extract(iv, mask = mask), want)
    # the rows without a masked base are the strings read
    unmasked <- seqs == want
    expect_true(any(unmasked))
    expect_identical(.gseq_mask_seqs(iv, seqs, mask)[unmasked], seqs[unmasked])
    ref <- .gonehot_dimnames(onehot_ref(want))
    expect_identical(gseq.onehot(iv, mask = mask, dtype = "integer"), ref)
    expect_identical(gseq.onehot(iv, mask = mask, dtype = "double"), ref * 1)
    expect_identical(gseq.onehot(iv, mask = mask), .gonehot_dimnames(array(as.raw(ref), dim(ref))))

    for (col in c("start", "end")) {
        bad <- mask
        bad[[col]][7] <- NA
        expect_error(gseq.extract(iv, mask = bad), "mask row 7 has no start or end")
        expect_error(gseq.onehot(iv, mask = bad), "mask row 7 has no start or end")
    }
    size <- all$end[1]
    tail_iv <- data.frame(chrom = all$chrom[1], start = size - 50, end = size)
    s <- gseq.extract(tail_iv, mask = data.frame(chrom = all$chrom[1], start = size - 20, end = Inf))
    expect_identical(substr(s, 31, 50), strrep("N", 20))
    expect_identical(substr(s, 1, 30), substr(gseq.extract(tail_iv), 1, 30))
})

test_that("mask on a strand -1 row masks the same genome positions before the reverse complement", {
    iv <- data.frame(chrom = c("chr1", "chr1"), start = 10000, end = 10020, strand = c(1, -1))
    mask <- data.frame(chrom = "chr1", start = 10002, end = 10005)
    s <- gseq.extract(iv, mask = mask)
    expect_identical(substr(s[1], 3, 5), "NNN")
    expect_identical(substr(s[2], 16, 18), "NNN")
    expect_identical(s[2], revcomp_str(s[1]))
    # strand labels as gseq.extract reads them
    expect_identical(gseq.extract(transform(iv, strand = c("+", "-")), mask = mask), s)
    x <- gseq.onehot(iv, mask = mask, dtype = "integer")
    expect_true(all(x[1, , 3:5] == 0) && all(x[2, , 16:18] == 0))
    expect_identical(unname(x[2, , ]), unname(x[1, 4:1, 20:1]))
})

test_that("mask: fractional coordinates are rounded down, a negative start is 0, on both strands", {
    iv <- data.frame(chrom = "chr1", start = 10000, end = 10020, strand = c(1, -1))
    ref <- gseq.extract(iv)
    # the genome positions [from, to) masked on each strand
    check <- function(mask, from, to) {
        s <- gseq.extract(iv, mask = mask)
        expect_identical(s, masked_ref(iv, ref, data.frame(chrom = "chr1", start = from, end = to)))
        x <- gseq.onehot(iv, mask = mask, dtype = "integer")
        expect_identical(x, .gonehot_dimnames(onehot_ref(s)))
    }
    check(data.frame(chrom = "chr1", start = 10005.5, end = 10006), 10005, 10006)
    check(data.frame(chrom = "chr1", start = 10005, end = 10010.5), 10005, 10010)
    check(data.frame(chrom = "chr1", start = 10005.9, end = 10006.2), 10005, 10006)
    check(data.frame(chrom = "chr1", start = 10019.5, end = Inf), 10019, 10020)
    check(data.frame(chrom = "chr1", start = 10003.2, end = 10003.7), 10003, 10003)
    s <- gseq.extract(iv, mask = data.frame(chrom = "chr1", start = 10005, end = 10010.5))
    expect_identical(s[2], revcomp_str(s[1]))
    expect_identical(sum(strsplit(s[1], "")[[1]] == "N"), 5L)
    # a negative start is 0
    head_iv <- gintervals(1, 0, 10)
    expect_identical(
        gseq.extract(head_iv, mask = data.frame(chrom = "chr1", start = -2.5, end = 3.5)),
        gseq.extract(head_iv, mask = gintervals(1, 0, 3))
    )
    expect_identical(
        gseq.extract(head_iv, mask = data.frame(chrom = "chr1", start = -Inf, end = 3)),
        gseq.extract(head_iv, mask = gintervals(1, 0, 3))
    )
    expect_error(gseq.extract(iv, mask = data.frame(chrom = "chr1", start = NaN, end = 10010)), "mask row 1 has no start or end")
})

test_that("gseq.onehot(mask = ) masks the array it makes without a copy", {
    set.seed(60427)
    size <- gintervals.all()$end[1]
    st <- sample(0:(size - 1000), 2000, TRUE)
    x <- data.frame(chrom = "chr1", start = st, end = st + 1000)
    ms <- sample(0:(size - 50), 2000, TRUE)
    mask <- data.frame(chrom = "chr1", start = ms, end = ms + 20)
    # the most memory R used for the vectors while the array was made, in MB
    peak <- function(m) {
        gc(reset = TRUE)
        r <- gseq.onehot(x, dtype = "double", mask = m)
        g <- gc()
        g["Vcells", ncol(g)]
    }
    array_mb <- 2000 * 4 * 1000 * 8 / 2^20
    expect_lt(peak(mask) - peak(NULL), array_mb / 4)
    expect_identical(
        gseq.onehot(x, dtype = "double", mask = mask),
        .gonehot_dimnames(onehot_ref(gseq.extract(x, mask = mask)) * 1)
    )
})

test_that("mask chromosome names are resolved as elsewhere", {
    iv <- gintervals(c(1, 2), 5000, 5050)
    for (name in c("chr1", "1")) {
        s <- gseq.extract(iv, mask = data.frame(chrom = name, start = 5010, end = 5020))
        expect_identical(substr(s[1], 11, 20), strrep("N", 10))
        expect_identical(s[2], gseq.extract(iv)[2])
    }
    # a mask outside the windows
    expect_identical(gseq.extract(iv, mask = gintervals(1, 0, 10)), gseq.extract(iv))
    # intervals given as the name of an interval set
    gintervals.save("mask_test_set", iv)
    withr::defer(gintervals.rm("mask_test_set", force = TRUE))
    m <- gintervals(1, 5010, 5020)
    expect_identical(gseq.extract("mask_test_set", mask = m), gseq.extract(iv, mask = m))
    expect_identical(gseq.onehot("mask_test_set", mask = m), gseq.onehot(iv, mask = m))
})

test_that("mask: an interval with fractional coordinates is masked where its sequence was read", {
    for (strand in c(1, -1)) {
        x <- data.frame(chrom = "chr1", start = c(10000.5, 10000.7), end = c(10010.5, 10010.2), strand = strand)
        read <- data.frame(chrom = "chr1", start = 10000, end = 10010, strand = strand)
        expect_identical(gseq.extract(x), rep(gseq.extract(read), 2))
        for (m in list(c(10003, 10005), c(10000, 10001), c(9990, 10001), c(10009, 10020))) {
            mask <- data.frame(chrom = "chr1", start = m[1], end = m[2])
            expect_identical(gseq.extract(x, mask = mask), rep(gseq.extract(read, mask = mask), 2), info = paste(strand, m))
        }
    }
    # with pad, a negative start is rounded up: the sequence starts with one N at -1
    x <- data.frame(chrom = "chr1", start = c(-1.5, -1.001), end = 3, strand = c(1, -1))
    read <- data.frame(chrom = "chr1", start = -1, end = 3, strand = c(1, -1))
    mask <- data.frame(chrom = "chr1", start = 1, end = 2)
    expect_identical(gseq.extract(x, pad = TRUE), gseq.extract(read, pad = TRUE))
    expect_identical(gseq.extract(x, pad = TRUE, mask = mask), gseq.extract(read, pad = TRUE, mask = mask))
    expect_identical(substr(gseq.extract(x, pad = TRUE, mask = mask)[1], 3, 3), "N")
})
