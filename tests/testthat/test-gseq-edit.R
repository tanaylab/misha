# gseq.edit.* builders and gintervals.repeat (port of pymisha tests/test_gpu_edit_intervals.py,
# v0.31.0). pymisha compares the intervals form with its row form (row, start, ...), which R
# does not have; here the expected tables are written out. R rows and windows are 1-based.

SEED <- 60427
MOTIF <- "TGACTCA"

edit_peaks <- function() {
    data.frame(
        chrom = c("chr1", "chr1", "chr2", "chrX"), start = c(1000, 5000, 2000, 3000),
        end = c(1400, 5400, 2400, 3400), stringsAsFactors = FALSE
    )
}

# motif sites as gintervals.pwm_hits returns them
edit_sites <- function() {
    data.frame(
        chrom = c("chr1", "chr1", "chr2", "chrX"), start = c(1100, 5210, 2040, 3300),
        end = c(1107, 5217, 2047, 3307), strand = c(1, -1, 1, -1),
        score = c(-3.5, -4.25, -2.0, -6.5), intervalID = 1:4, stringsAsFactors = FALSE
    )
}

# the expected table: by (chrom or row), start, end, the edit columns, then carried columns
expected_edits <- function(by, start, end, cols, carried = NULL) {
    n <- length(by[[1]])
    out <- as.data.frame(
        lapply(c(by, list(start = as.numeric(start), end = as.numeric(end)), cols), rep_len, n),
        stringsAsFactors = FALSE
    )
    if (!is.null(carried)) {
        out <- cbind(out, carried)
    }
    rownames(out) <- NULL
    out
}

all_builders <- function(iv, src, seqs, row = NULL) {
    full <- vapply(iv$end - iv$start, function(k) substr(strrep("ACGT", 200), 1, k), "")
    list(
        implant = gseq.edit.implant(iv, full, row = row),
        insert = gseq.edit.insert(iv, seqs, row = row),
        delete = gseq.edit.delete(iv, row = row),
        transplant = gseq.edit.transplant(iv, src, row = row),
        revcomp = gseq.edit.revcomp(iv, row = row),
        shuffle = gseq.edit.shuffle(iv, k = 1, seed = SEED, row = row)
    )
}

all_expected <- function(iv, src, seqs, by) {
    s <- iv$start
    e <- iv$end
    full <- vapply(e - s, function(k) substr(strrep("ACGT", 200), 1, k), "")
    list(
        implant = expected_edits(by, s, e, list(op = "seq", seq = full)),
        insert = expected_edits(by, s, s, list(op = "seq", seq = seqs)),
        delete = expected_edits(by, s, e, list(op = "seq", seq = "")),
        transplant = expected_edits(by, s, e, list(
            op = "copy", chrom_src = src$chrom, start_src = as.numeric(src$start),
            end_src = as.numeric(src$end), strand_src = as.integer(src$strand)
        )),
        revcomp = expected_edits(by, s, e, list(op = "revcomp")),
        shuffle = expected_edits(by, s, e, list(op = "shuffle", k = 1L, seed = SEED))
    )
}

test_that("each builder makes a chrom table, or a row table with row", {
    peaks <- edit_peaks()
    src <- data.frame(
        chrom = rep("chr2", 4), start = c(100, 200, 300, 400), end = c(130, 260, 330, 410),
        strand = c(1, -1, 1, -1)
    )
    seqs <- c("A", "CC", "GGG", "TTTT")
    by_chrom <- all_builders(peaks, src, seqs)
    expect_identical(by_chrom, all_expected(peaks, src, seqs, list(chrom = peaks$chrom)))
    for (t in by_chrom) {
        expect_identical(colnames(t)[1:4], c("chrom", "start", "end", "op"))
    }
    rows <- 4:1
    by_row <- all_builders(peaks, src, seqs, row = rows)
    expect_identical(by_row, all_expected(peaks, src, seqs, list(row = rows)))
    for (t in by_row) {
        expect_false("chrom" %in% colnames(t))
    }
})

test_that("builder details: one sequence or source for all, a scalar row, factors, row names", {
    peaks <- edit_peaks()
    iv <- peaks
    iv$chrom <- factor(iv$chrom)
    rownames(iv) <- c(7, 3, 9, 1)
    by <- list(chrom = peaks$chrom)
    expect_identical(
        gseq.edit.insert(iv, "ACGT"),
        expected_edits(by, peaks$start, peaks$start, list(op = "seq", seq = "ACGT"))
    )
    one <- data.frame(chrom = "chr2", start = 100, end = 130)
    expect_identical(
        gseq.edit.transplant(iv, one),
        expected_edits(by, peaks$start, peaks$end, list(
            op = "copy", chrom_src = "chr2", start_src = 100, end_src = 130, strand_src = 1L
        ))
    )
    expect_identical(
        gseq.edit.delete(iv, row = 1),
        expected_edits(list(row = rep(1L, 4)), peaks$start, peaks$end, list(op = "seq", seq = ""))
    )
    sh <- gseq.edit.shuffle(iv)
    expect_identical(sh$seed, rep(-1, 4))
    expect_identical(sh$k, rep(2L, 4))
    # by name
    expect_identical(
        gseq.edit.implant(intervals = transform(iv, end = start + 7), seqs = MOTIF),
        expected_edits(by, peaks$start, peaks$start + 7, list(op = "seq", seq = MOTIF))
    )
    expect_identical(
        gseq.edit.transplant(source = one, intervals = iv, row = 4:1),
        expected_edits(list(row = 4:1), peaks$start, peaks$end, list(
            op = "copy", chrom_src = "chr2", start_src = 100, end_src = 130, strand_src = 1L
        ))
    )
    # no intervals
    empty <- gseq.edit.delete(peaks[0, ])
    expect_equal(nrow(empty), 0)
    expect_identical(colnames(empty), c("chrom", "start", "end", "op", "seq"))
})

test_that("the examples give the documented tables", {
    expect_identical(
        gseq.edit.implant(data.frame(chrom = "chr1", start = c(100, 250), end = c(107, 257)), MOTIF),
        data.frame(chrom = "chr1", start = c(100, 250), end = c(107, 257), op = "seq", seq = MOTIF)
    )
    expect_identical(
        gseq.edit.insert(data.frame(chrom = "chr1", start = 120, end = 130), "ACGT", row = 1),
        data.frame(row = 1L, start = 120, end = 120, op = "seq", seq = "ACGT")
    )
    expect_identical(
        gseq.edit.transplant(
            data.frame(chrom = "chr1", start = 100, end = 120),
            data.frame(chrom = "chr2", start = 5000, end = 5020, strand = "-")
        ),
        data.frame(
            chrom = "chr1", start = 100, end = 120, op = "copy", chrom_src = "chr2",
            start_src = 5000, end_src = 5020, strand_src = -1L
        )
    )
    expect_identical(
        gseq.edit.revcomp(data.frame(chrom = "chr1", start = 100, end = 120)),
        data.frame(chrom = "chr1", start = 100, end = 120, op = "revcomp")
    )
    expect_identical(
        gseq.edit.shuffle(data.frame(chrom = "chr1", start = c(100, 300), end = c(120, 320)), 1, SEED, row = 1:2),
        data.frame(row = 1:2, start = c(100, 300), end = c(120, 320), op = "shuffle", k = 1L, seed = SEED)
    )
})

test_that("the other columns of the intervals are carried", {
    sites <- edit_sites()
    carried <- sites[c("strand", "score", "intervalID")]
    ko <- gseq.edit.shuffle(sites, k = 2, seed = SEED)
    expect_identical(ko, expected_edits(
        list(chrom = sites$chrom), sites$start, sites$end,
        list(op = "shuffle", k = 2L, seed = SEED), carried
    ))
    expect_identical(colnames(ko), c("chrom", "start", "end", "op", "k", "seed", "strand", "score", "intervalID"))
    expect_identical(
        gseq.edit.revcomp(sites, row = 1:4),
        expected_edits(list(row = 1:4), sites$start, sites$end, list(op = "revcomp"), carried)
    )
    named <- transform(sites, name = factor(c("a", "b", "a", "c")))
    expect_identical(gseq.edit.delete(named)$name, named$name)
    # strand is carried and not interpreted: the motif is written as given on every strand
    im <- gseq.edit.implant(sites, MOTIF)
    expect_identical(im$seq, rep(MOTIF, 4))
    expect_identical(im$strand, c(1, -1, 1, -1))
    # transplant: the strand of the source is read, the strand of the edited intervals is carried
    tr <- gseq.edit.transplant(sites, transform(sites, strand = c(1, 1, -1, -1)))
    expect_identical(tr$strand_src, c(1L, 1L, -1L, -1L))
    expect_identical(tr$strand, c(1, -1, 1, -1))
})

test_that("the builders refuse fractional coordinates", {
    expect_error(gseq.edit.delete(data.frame(chrom = "chr1", start = 0.5, end = 101)), "whole numbers")
    expect_error(gseq.edit.insert(data.frame(chrom = "chr1", start = 100.5, end = 100.5), "A"), "whole numbers")
    expect_error(gseq.edit.implant(data.frame(chrom = "chr1", start = 100, end = 102.5), "AC", row = 1), "whole numbers")
})

test_that("a carried column named like an edits column is an error", {
    peaks <- edit_peaks()
    src <- data.frame(chrom = "chr2", start = 100, end = 130)
    for (col in c("row", "op", "seq", "k", "seed", "chrom_src", "start_src", "end_src", "strand_src")) {
        iv <- peaks
        iv[[col]] <- 1
        expect_error(gseq.edit.implant(transform(iv, end = start + 7), MOTIF), col)
        expect_error(gseq.edit.insert(iv, "A"), col)
        expect_error(gseq.edit.delete(iv), col)
        expect_error(gseq.edit.transplant(iv, src), col)
        expect_error(gseq.edit.revcomp(iv), col)
        expect_error(gseq.edit.shuffle(iv), col)
        expect_error(gseq.edit.shuffle(iv, row = 1:4), col)
    }
})

test_that("builder errors", {
    peaks <- edit_peaks()
    expect_error(gseq.edit.implant(peaks, MOTIF), "length of its interval")
    expect_error(gseq.edit.insert(peaks, c("A", "C")), "sequences for")
    expect_error(gseq.edit.transplant(peaks, peaks[1:2, ]), "source intervals")
    expect_error(gseq.edit.delete(peaks[c("start", "end")]), "chrom, start and end")
    expect_error(gseq.edit.delete(peaks, row = 1:2), "gseq.edit.delete: 2 rows for 4 intervals")
    expect_error(gseq.edit.revcomp(peaks[1, ], row = 1:5), "5 rows for 1 intervals")
    expect_error(gseq.edit.revcomp(peaks, row = 0), "at least 1")
    expect_error(gseq.edit.revcomp(peaks, row = 1.5), "whole")
    expect_error(gseq.edit.delete("annotations"), "data frame")
    expect_error(gseq.edit.delete(), "intervals")
    expect_error(gseq.edit.implant(peaks), "seqs")
    expect_error(gseq.edit.transplant(peaks), "source")
    expect_error(gseq.edit.shuffle(peaks, k = 0), "k must")
    expect_error(gseq.edit.shuffle(peaks, seed = -1), "seed must")
    expect_error(gseq.edit.shuffle(peaks, seed = 1.5), "seed must")
})

test_that("gintervals.repeat repeats each interval", {
    sites <- edit_sites()
    lib <- gintervals.repeat(sites, 3)
    expect_identical(colnames(lib), c(colnames(sites), "window"))
    expect_identical(rownames(lib), as.character(1:12))
    expect_identical(lib$window, rep(1:4, each = 3))
    expected <- sites[lib$window, ]
    rownames(expected) <- NULL
    expect_identical(lib[colnames(sites)], expected)

    n <- c(2, 0, 1, 3)
    shifted <- sites
    rownames(shifted) <- 5:8
    lib <- gintervals.repeat(shifted, n)
    expect_identical(lib$window, c(1L, 1L, 3L, 4L, 4L, 4L))
    expect_identical(rownames(lib), as.character(1:6))
    expected <- sites[lib$window, ]
    rownames(expected) <- NULL
    expect_identical(lib[colnames(sites)], expected)
    expect_identical(gintervals.repeat(shifted, as.integer(n)), lib)
    expect_identical(gintervals.repeat(sites, 3L), gintervals.repeat(sites, 3))
    expect_equal(nrow(gintervals.repeat(sites, 0)), 0)
    expect_identical(colnames(gintervals.repeat(sites[0, ], 2)), c(colnames(sites), "window"))
    none <- gintervals.repeat(sites[0, ], integer(0))
    expect_equal(nrow(none), 0)
    expect_identical(colnames(none), c(colnames(sites), "window"))
    expect_equal(ncol(sites), 6) # the input is not changed

    for (bad in list(-1, 1.5, c(1, 2), c(1, 2, -1, 0), matrix(1:4, 1), "2", NA)) {
        expect_error(gintervals.repeat(sites, bad))
    }
    expect_error(gintervals.repeat(gintervals.repeat(sites, 2), 2), "window")
    expect_error(gintervals.repeat("annotations", 2), "data frame")
})

test_that("gintervals.repeat keeps 2D intervals", {
    iv <- data.frame(
        chrom1 = c("chr1", "chr2"), start1 = c(0, 10), end1 = c(100, 200),
        chrom2 = c("chr1", "chr2"), start2 = c(0, 10), end2 = c(100, 200)
    )
    lib <- gintervals.repeat(iv, c(1, 2))
    expect_identical(lib$window, c(1L, 2L, 2L))
    expect_identical(lib$start1, c(0, 10, 10))
})

# The uses of the builders, each against the table written out by hand.

test_that("use: shuffle motif sites", {
    sites <- edit_sites()
    after <- gseq.edit.shuffle(sites, k = 2, seed = SEED)
    expect_identical(after$start, sites$start)
    expect_identical(after$end, sites$end)
    expect_identical(after$chrom, sites$chrom)
    expect_identical(after$score, sites$score)
})

test_that("use: implant at peak centres", {
    peaks <- edit_peaks()
    at <- (peaks$start + peaks$end) %/% 2 - nchar(MOTIF) %/% 2
    after <- gseq.edit.implant(gintervals.normalize(peaks, nchar(MOTIF)), MOTIF)
    expect_equal(after$start, at)
    expect_equal(after$end, at + nchar(MOTIF))
    expect_identical(after$seq, rep(MOTIF, 4))
})

test_that("use: an insertion scan over a library", {
    win <- edit_peaks()[1:2, ]
    spacer <- "ACGTACGTAC"
    offs <- seq(0, 350, by = 50)
    lib <- gintervals.repeat(win, length(offs))
    lib$offset <- rep(offs, nrow(win))
    after <- gseq.edit.insert(transform(lib, start = start + offset), spacer, row = seq_len(nrow(lib)))
    expect_identical(colnames(after), c("row", "start", "end", "op", "seq", "window", "offset"))
    expect_identical(after$row, seq_len(16))
    expect_equal(after$start, rep(win$start, each = length(offs)) + rep(offs, 2))
    expect_identical(after$window, rep(1:2, each = length(offs)))
})

test_that("use: a library of shuffles", {
    peaks <- edit_peaks()
    lib <- gintervals.repeat(peaks, 20)
    spans <- transform(lib, start = start + 100, end = start + 120)
    after <- gseq.edit.shuffle(spans, seed = SEED, row = seq_len(nrow(lib)))
    expect_identical(colnames(after), c("row", "start", "end", "op", "k", "seed", "window"))
    expect_identical(after$row, 1:80)
    expect_equal(after$start, rep(peaks$start, each = 20) + 100)
    expect_identical(after$window, rep(1:4, each = 20))
})

test_that("use: several kinds of edits in one table", {
    peaks <- edit_peaks()
    sites <- edit_sites()
    enh <- peaks[1:2, ]
    prom <- transform(peaks[3:4, ], end = start + 60)
    both <- dplyr::bind_rows(
        gseq.edit.shuffle(sites, k = 2, seed = SEED),
        gseq.edit.implant(gintervals.normalize(enh, nchar(MOTIF)), MOTIF),
        gseq.edit.revcomp(prom)
    )
    expect_false("row" %in% colnames(both))
    expect_identical(both$op, c(rep("shuffle", 4), rep("seq", 2), rep("revcomp", 2)))
    expect_identical(both$chrom, c(sites$chrom, enh$chrom, prom$chrom))
    expect_equal(both$start, c(sites$start, (enh$start + enh$end) %/% 2 - 3, prom$start))
})

test_that("use: delete a canonic interval set", {
    sites <- edit_sites()
    shifted <- transform(sites, start = start + 3, end = end + 3)
    iv <- gintervals.canonic(rbind(sites, shifted)[c("chrom", "start", "end")])
    after <- gseq.edit.delete(iv)
    expect_equal(nrow(after), 4)
    expect_equal(after$end - after$start, rep(10, 4))
    expect_identical(after$seq, rep("", 4))
})

test_that("gseq.edit.shuffle takes the k and the seed that the edits table takes", {
    peaks <- gintervals(1, c(1000, 5000), c(1200, 5200))
    withr::defer(gvtrack.clear())
    expect_error(gseq.edit.shuffle(peaks, seed = 2^53), "seed must be a whole number from 0 to 2\\^53 - 1")
    expect_error(gseq.edit.shuffle(peaks, k = 33), "k must be a whole number between 1 and 32")
    expect_error(gseq.edit.shuffle(peaks, k = 0), "k must be a whole number between 1 and 32")
    ed <- gseq.edit.shuffle(peaks, k = 32, seed = 2^53 - 1)
    expect_identical(ed$seed, rep(2^53 - 1, 2))
    expect_error(gvtrack.create("v", NULL, "kmer.count", kmer = "AC", edits = ed), NA)
    # what the builder refuses, the table refuses too
    ed$seed <- 2^53
    expect_error(gvtrack.create("v", NULL, "kmer.count", kmer = "AC", edits = ed), "must be a whole number below 2\\^53")
    ed$seed <- 1
    ed$k <- 33
    expect_error(gvtrack.create("v", NULL, "kmer.count", kmer = "AC", edits = ed), "between 1 and 32")
})
