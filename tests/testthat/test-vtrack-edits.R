# gvtrack.create(edits =, anchor =): the edits table made literal, its checks and the refusals.

restore_groot_on_exit()

# One edit of every kind, in a soft-masked and upper-case part of chr1 of the test genome
edits_mixed <- function() {
    rbind(
        edits_table(1250, 1256, "seq", "ACGTAC"),
        edits_table(1300, 1300, "seq", "GGG"),
        edits_table(1320, 1330, "seq", ""),
        edits_table(1350, 1370, "copy", chrom_src = "chr2", start_src = 5000, end_src = 5030, strand_src = -1),
        edits_table(1400, 1420, "revcomp"),
        edits_table(1450, 1480, "shuffle", k = 2, seed = EDITS_SEED),
        edits_table(1500, 1520, "shuffle", k = 1, seed = EDITS_SEED),
        edits_table(1550, 1570, "shuffle", k = 2),
        edits_table(1600, 1640, "shuffle", k = 2, seed = EDITS_SEED)
    )
}

edits_kmer <- function(name, edits, ...) {
    gvtrack.create(name, NULL, "kmer.count", kmer = "A", edits = edits, ...)
}

test_that("a chrom table is made literal: every kind of edit", {
    seqs <- local_edits_genome()
    ed <- cbind(chrom = "chr1", edits_mixed())
    lit <- .gvtrack_edits_literal(ed, "left", "v")
    expect_equal(colnames(lit), c("chrom", "start", "end", "seq"))
    expect_false(is.unsorted(lit$start))
    expect_equal(nrow(lit), nrow(ed))
    expect_equal(lit$start, ed$start)
    expect_equal(lit$end, ed$end)
    expect_equal(toupper(lit$seq[1]), "ACGTAC")
    expect_equal(lit$seq[2], "GGG")
    expect_equal(lit$seq[3], "")
    # a transplant from the minus strand, of another length: upper case
    expect_equal(lit$seq[4], toupper(edits_revcomp(edits_ref("chr2", 5000, 5030))))
    ref <- edits_ref("chr1", 1400, 1420)
    expect_equal(toupper(lit$seq[5]), toupper(edits_revcomp(ref)))
    # the shuffles keep the counts of k-mers, and with a seed are those of gseq.shuffle: one call
    # per k and seed, over its edits in table order
    for (i in 6:9) {
        ref <- edits_ref("chr1", lit$start[i], lit$end[i])
        k <- ed$k[i]
        expect_equal(nchar(lit$seq[i]), nchar(ref))
        expect_equal(edits_kmer_counts(lit$seq[i], k), edits_kmer_counts(ref, k), info = i)
        expect_false(toupper(lit$seq[i]) == toupper(ref))
    }
    two <- gseq.shuffle(toupper(edits_ref("chr1", c(1450, 1600), c(1480, 1640))), k = 2, seed = EDITS_SEED)
    expect_equal(toupper(lit$seq[c(6, 9)]), two)
    expect_equal(toupper(lit$seq[7]), gseq.shuffle(toupper(edits_ref("chr1", 1500, 1520)), k = 1, seed = EDITS_SEED))
    again <- .gvtrack_edits_literal(ed, "left", "v")
    expect_equal(again[-8, ], lit[-8, ])

    # the edited window is the reference with the literal edits written in
    got <- .gseq_edited(data.frame(chrom = "chr1", start = 1200, end = 1700), cbind(window = 1, lit), "left")
    expect_equal(got, edits_window_by_hand(seqs$chr1, 1200, 500, lit, "left"))
    expect_false(toupper(got) == toupper(edits_ref("chr1", 1200, 1700)))
})

test_that("a row table is made literal against the rows of the iterator", {
    seqs <- local_edits_genome()
    rows <- data.frame(chrom = c("chr2", "chr1"), start = c(0, 1200), end = c(500, 1700))
    ed <- edits_mixed()
    ed <- ed[ed$op != "shuffle" | !is.na(ed$seed), ]
    by_chrom <- .gvtrack_edits_literal(cbind(chrom = "chr1", ed), "left", "v")
    lit <- .gvtrack_edits_literal_rows(cbind(row = 2, ed), rows, "left", "v")
    expect_equal(colnames(lit), c("row", "chrom", "start", "end", "seq"))
    expect_true(all(lit$row == 2) && all(lit$chrom == "chr1"))
    expect_equal(lit[, c("start", "end", "seq")], by_chrom[, c("start", "end", "seq")])
    expect_error(
        .gvtrack_edits_literal_rows(edits_table(100, 101, "seq", "A", row = 3), rows, "left", "v"),
        "Virtual track v: .*row 3.*counted from 1"
    )
    expect_error(
        .gvtrack_edits_literal_rows(edits_table(100, 101, "seq", "A", row = 0), rows, "left", "v"),
        "Virtual track v: .*row 0"
    )
})

test_that("an edit that keeps the length takes the case of the reference", {
    seqs <- local_edits_genome()
    ref <- edits_ref("chr1", 1300, 1360) # lower case up to 1310, upper case from there to 1347
    expect_true(substr(ref, 1, 10) == tolower(substr(ref, 1, 10)))
    expect_true(substr(ref, 11, 47) == toupper(substr(ref, 11, 47)))
    expect_true(substr(ref, 48, 60) == tolower(substr(ref, 48, 60)))
    ed <- rbind(
        edits_table(1304, 1316, "seq", "ACGTACGTACGT", chrom = "chr1"), # across the case change
        edits_table(1350, 1350, "seq", "acgt", chrom = "chr1"),
        edits_table(1352, 1356, "revcomp", chrom = "chr1")
    )
    lit <- .gvtrack_edits_literal(ed, "center", "v")
    expect_equal(lit$seq[1], "acgtacGTACGT")
    expect_equal(lit$seq[2], "ACGT")
    expect_equal(lit$seq[3], tolower(lit$seq[3]))
})

test_that("anchor = NULL makes every edit keep the length", {
    seqs <- local_edits_genome()
    p <- 1320
    ed <- rbind(
        edits_table(p, p, "seq", "AAA", chrom = "chr1"),
        edits_table(1400, 1410, "seq", "", chrom = "chr1"),
        edits_table(1500, 1504, "seq", "ACGT", chrom = "chr1")
    )
    lit <- .gvtrack_edits_literal(ed, NULL, "v")
    expect_equal(lit$start, c(p, 1400, 1500))
    expect_equal(lit$end, c(p + 3, 1410, 1504))
    # an insertion overwrites the bases after it
    expect_equal(lit$seq[1], "AAA")
    expect_equal(edits_ref("chr1", p, p + 3), toupper(edits_ref("chr1", p, p + 3)))
    # a deletion is filled from the bases that follow it, in the case of the bases replaced
    expect_equal(lit$seq[2], tolower(edits_ref("chr1", 1410, 1420)))
    expect_equal(edits_ref("chr1", 1400, 1410), tolower(edits_ref("chr1", 1400, 1410)))
    expect_equal(toupper(lit$seq[3]), "ACGT")
    # a deletion with replacement bases: the bases, then the reference after the span
    tr <- edits_table(1400, 1410, "copy", chrom = "chr1", chrom_src = "chr2", start_src = 5000, end_src = 5004)
    lit <- .gvtrack_edits_literal(tr, NULL, "v")
    expect_equal(c(lit$start, lit$end), c(1400, 1410))
    expect_equal(toupper(lit$seq), toupper(paste0(edits_ref("chr2", 5000, 5004), edits_ref("chr1", 1410, 1416))))
    # the widened spans overlap: an insertion of 3 bases and an implant 2 bases after it
    ed <- rbind(edits_table(p, p, "seq", "AAA", chrom = "chr1"), edits_table(p + 2, p + 3, "seq", "C", chrom = "chr1"))
    expect_equal(nrow(.gvtrack_edits_literal(ed, "left", "v")), 2)
    expect_error(.gvtrack_edits_literal(ed, NULL, "v"), "Virtual track v: .*overlap.*anchor = NULL")

    # the virtual track reads the same bases as with the literal edits given
    edits_kmer("a", rbind(edits_table(p, p, "seq", "AAA", chrom = "chr1"), edits_table(1400, 1410, "seq", "", chrom = "chr1")), anchor = NULL)
    gvtrack.create("b", NULL, "kmer.count", kmer = "A")
    expect_null(gvtrack.info("a")$anchor)
    res <- gextract("a", "b", intervals = gintervals("chr1", 1300, 1440), iterator = 20)
    written <- seqs$chr1
    substr(written, p + 1, p + 3) <- "AAA"
    substr(written, 1401, 1410) <- substr(seqs$chr1, 1411, 1420)
    expect_equal(res$a, vapply(res$start, function(s) gseq.kmer(substr(written, s + 1, s + 20), "A", strand = 0), numeric(1)))
    expect_false(identical(res$a, res$b))
})

test_that("anchor = NULL at the end of a chromosome", {
    seqs <- local_edits_genome()
    size <- nchar(seqs$chr2) # chr2, lower case at its end
    tail <- edits_ref("chr2", size - 10, size)
    expect_equal(tail, tolower(tail))
    # a deletion whose fill runs past the end: the reference that is there, then N
    lit <- .gvtrack_edits_literal(edits_table(size - 10, size - 4, "seq", "", chrom = "chr2"), NULL, "v")
    expect_equal(c(lit$start, lit$end), c(size - 10, size - 4))
    expect_equal(lit$seq, paste0(substr(tail, 7, 10), "NN"))
    # an insertion whose bases run past the end: only the part inside the chromosome is written
    lit <- .gvtrack_edits_literal(edits_table(size - 1, size - 1, "seq", "CGT", chrom = "chr2"), NULL, "v")
    expect_equal(c(lit$start, lit$end), c(size - 1, size))
    expect_equal(lit$seq, "c")
    # an insertion at the very end writes nothing
    expect_equal(nrow(.gvtrack_edits_literal(edits_table(size, size, "seq", "CGT", chrom = "chr2"), NULL, "v")), 0)
})

test_that("edits of one chromosome must not overlap; insertions come first", {
    seqs <- local_edits_genome()
    p <- 1320
    ed <- cbind(chrom = c("chr1", "chr1", "chr1", "chr2"), rbind(
        edits_table(p, p + 2, "seq", "CC"), edits_table(p, p, "seq", "TT"), edits_table(p, p, "seq", "GG"),
        edits_table(p, p + 1, "seq", "A")
    ))
    lit <- .gvtrack_edits_literal(ed, "center", "v")
    # chromosomes in genome order; insertions first, in table order
    expect_equal(lit$chrom, c("chr1", "chr1", "chr1", "chr2"))
    expect_equal(toupper(lit$seq), c("TT", "GG", "CC", "A"))
    expect_equal(lit$end - lit$start, c(0, 0, 2, 1))
    two <- rbind(edits_table(p, p + 4, "seq", "ACGT"), edits_table(p + 3, p + 7, "seq", "ACGT"))
    expect_error(.gvtrack_edits_literal(cbind(chrom = "chr1", two), "center", "v"), "Virtual track v: .*overlap")
    expect_error(edits_kmer("vt", cbind(chrom = "chr1", two)), "Virtual track vt: .*overlap")
    expect_false("vt" %in% gvtrack.ls())
    inside <- rbind(edits_table(p, p + 4, "seq", "ACGT"), edits_table(p + 2, p + 2, "seq", "A"))
    expect_error(.gvtrack_edits_literal(cbind(chrom = "chr1", inside), "center", "v"), "overlap")
    # the same spans on two chromosomes do not overlap
    expect_equal(nrow(.gvtrack_edits_literal(cbind(chrom = c("chr1", "chr2"), two), "center", "v")), 2)
    expect_error(
        .gvtrack_edits_literal(edits_table(59998, 60002, "seq", "ACGT", chrom = "chr1"), "center", "v"),
        "Virtual track v: .*not inside its chromosome"
    )
})

test_that("edits and anchor are refused where they do not apply", {
    skip_if_no_test_db()
    ed <- edits_table(1320, 1324, "seq", "ACGT", chrom = "chr1")
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    expect_error(gvtrack.create("v", "test.fixedbin", "avg", edits = ed), "Virtual track v: edits apply only")
    expect_error(gvtrack.create("v", gintervals(1, 0, 1000), "distance", edits = ed), "Virtual track v: edits apply only")
    expect_error(gvtrack.create("v", "test.fixedbin", edits = ed), "Virtual track v: edits apply only")
    expect_error(gvtrack.create("v", NULL, "kmer.count", kmer = "A", anchor = "left"), "Virtual track v: anchor applies only with edits")
    expect_error(gvtrack.create("v", NULL, "kmer.count", kmer = "A", anchor = NULL), "Virtual track v: anchor applies only with edits")
    expect_error(edits_kmer("v", ed[, colnames(ed) != "chrom"]), "Virtual track v: edits need a 'chrom' column")
    expect_error(edits_kmer("v", ed, anchor = "middle"), "Virtual track v: anchor must be")
    expect_error(edits_kmer("v", list(1, 2)), "Virtual track v: edits must be a data frame")
    expect_error(edits_kmer("v", transform(ed, chrom = "chrNope")), "Virtual track v: .*chrNope")
    expect_length(gvtrack.ls(), 0)
    # anchor = "center" without edits is the default
    gvtrack.create("v", NULL, "kmer.count", kmer = "A", anchor = "center")
    expect_null(gvtrack.info("v")$edits)
})

test_that("bad tables are refused", {
    seqs <- local_edits_genome()
    ed <- edits_table(1320, 1324, "seq", "ACGT", chrom = "chr1")
    expect_error(edits_kmer("v", transform(ed, op = "swap")), "Virtual track v: unknown edit op 'swap'")
    expect_error(edits_kmer("v", edits_table(1330, 1320, "seq", "", chrom = "chr1")), "Virtual track v: .*has end < start")
    tr <- edits_table(1320, 1330, "copy", chrom = "chr1", chrom_src = "chr2", start_src = 5000, end_src = 5010)
    for (bad in list(transform(tr, start_src = 19995, end_src = 20005), transform(tr, start_src = 5010, end_src = 5000))) {
        expect_error(edits_kmer("v", bad), "Virtual track v: a transplant source is not an interval")
    }
    expect_error(edits_kmer("v", transform(tr, chrom_src = "chrNope")), "Virtual track v: a transplant source on chromosome chrNope")
    mixed <- rbind(ed, edits_table(1400, 1410, "revcomp", chrom = "chr1"))
    expect_error(edits_kmer("v", transform(mixed, op = "seq")), "Virtual track v: an edit that writes a sequence has no 'seq'.*row 2")
    expect_error(
        edits_kmer("v", edits_table(1320, 1324, "seq", "ACGT", row = 1.5)),
        "Virtual track v: the 'row' column of edits must hold whole numbers"
    )
    expect_error(edits_kmer("v", edits_table(1320, 1330, "shuffle", chrom = "chr1", k = 40)), "Virtual track v: the 'k' of a shuffle")
    expect_error(edits_kmer("v", edits_table(1320, 1330, "shuffle", chrom = "chr1", seed = 1.5)), "Virtual track v: the 'seed' of a shuffle")
    expect_length(gvtrack.ls(), 0)
})

test_that("a table addresses every edit by chrom or every edit by row", {
    seqs <- local_edits_genome()
    by_chrom <- edits_table(1320, 1324, "seq", "ACGT", chrom = "chr1")
    by_row <- edits_table(1400, 1404, "seq", "ACGT", row = 1)
    both <- rbind(cbind(row = NA, by_chrom), cbind(chrom = NA, by_row)[, c("row", "chrom", colnames(by_row)[-1])])
    expect_error(edits_kmer("v", both), "Virtual track v: the 'chrom' column of edits has missing values")
    expect_error(edits_kmer("v", transform(by_row, chrom = NA)), "Virtual track v: the 'chrom' column of edits has missing values")
    expect_error(edits_kmer("v", transform(by_row, row = NA_real_)), "Virtual track v: the 'row' column of edits has missing values")
    expect_length(gvtrack.ls(), 0)
})

test_that("gvtrack.info gives the edits and the anchor", {
    seqs <- local_edits_genome()
    ed <- edits_table(1320, 1324, "seq", "ACGT", row = 1)
    # a row column next to chrom is ignored
    edits_kmer("v", cbind(chrom = "chr1", ed), anchor = NULL)
    info <- gvtrack.info("v")
    expect_null(info$anchor)
    expect_null(info$edits.by)
    expect_equal(colnames(info$edits), c("chrom", "start", "end", "seq"))
    expect_equal(.gvtrack.get("v")$edits.by, "chrom")
    edits_kmer("r", ed)
    info <- gvtrack.info("r")
    expect_equal(info$anchor, "center")
    expect_null(info$edits.by)
    expect_equal(info$edits$row, 1)
    expect_equal(info$edits$seq, "ACGT")
    expect_equal(.gvtrack.get("r")$edits.by, "row")
    # the shifts and a filter leave the edits in place
    gvtrack.iterator("v", sshift = -5, eshift = 5)
    gvtrack.filter("v", data.frame(chrom = "chr1", start = 0, end = 10))
    expect_equal(gvtrack.info("v")$edits$seq, "ACGT")
    # creating the virtual track again without edits drops them
    gvtrack.create("v", NULL, "kmer.count", kmer = "A")
    expect_false(any(c("edits", "edits.by", "anchor") %in% names(.gvtrack.get("v"))))
})

test_that("chromosome names of the edits resolve as chromosome names do", {
    skip_if_no_test_db()
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    ed <- edits_table(1320, 1324, "seq", "ACGT", chrom = "1")
    expect_equal(.gvtrack_edits_literal(ed, "center", "v")$chrom, "chr1")
    ed$chrom <- 2
    expect_equal(.gvtrack_edits_literal(ed, "center", "v")$chrom, "chr2")
    # on the test database: a virtual track reads the bases written
    ref <- toupper(gseq.extract(gintervals(1, 1320, 1324)))
    new <- if (ref == "AAAA") "CCCC" else "AAAA"
    gvtrack.create("p", NULL, "kmer.count", kmer = "A", strand = 1, extend = FALSE)
    gvtrack.create("e", NULL, "kmer.count", kmer = "A", strand = 1, extend = FALSE, edits = edits_table(1320, 1324, "seq", new, chrom = "1"))
    res <- gextract("p", "e", intervals = gintervals(1, 1300, 1340), iterator = gintervals(1, 1300, 1340))
    count <- function(s) sum(strsplit(s, "")[[1]] == "A")
    expect_equal(res$e - res$p, count(new) - count(ref))
})

test_that("a shuffle without a seed is drawn once, at gvtrack.create", {
    seqs <- local_edits_genome()
    rows <- data.frame(chrom = "chr1", start = c(1200, 1200), end = c(1700, 1700))
    ed <- rbind(
        edits_table(1450, 1490, "shuffle", row = 1:2, k = 2),
        edits_table(1600, 1640, "shuffle", row = 2, k = 1, seed = EDITS_SEED),
        edits_table(1300, 1304, "seq", "ACGT", row = 1)
    )
    expect_warning(edits_kmer("v", ed), "Virtual track v: .*seed")
    stored <- gvtrack.info("v")$edits
    seeds <- stored$seed[stored$op == "shuffle"]
    expect_true(!anyNA(seeds) && seeds[1] == seeds[2] && seeds[3] == EDITS_SEED)
    expect_true(all(is.na(ed$seed[1:2]))) # the caller's table is not changed
    a <- .gvtrack_edits_literal_rows(stored, rows, "center", "v")
    b <- .gvtrack_edits_literal_rows(stored, rows, "center", "v")
    expect_equal(a, b)
    expect_false(any(toupper(a$seq[a$start == 1450]) == toupper(edits_ref("chr1", 1450, 1490))))
    # repeated queries read the same bases
    lib <- rows
    expect_equal(gextract("v", intervals = lib, iterator = lib), gextract("v", intervals = lib, iterator = lib))

    # a chrom table: the bases are drawn at creation, and two virtual tracks draw their own
    sh <- edits_table(8000, 8400, "shuffle", chrom = "chr1", k = 1)
    expect_warning(gvtrack.create("a", NULL, "kmer.count", kmer = "AC", edits = sh), "Virtual track a: .*seed")
    expect_warning(gvtrack.create("b", NULL, "kmer.count", kmer = "AC", edits = sh), "Virtual track b: .*seed")
    expect_false(gvtrack.info("a")$edits$seq == gvtrack.info("b")$edits$seq)
    # a negative seed is no seed
    neg <- transform(sh, seed = -1)
    expect_warning(gvtrack.create("n1", NULL, "kmer.count", kmer = "AC", edits = neg), "Virtual track n1: .*seed")
    expect_warning(gvtrack.create("n2", NULL, "kmer.count", kmer = "AC", edits = neg), "Virtual track n2: .*seed")
    expect_false(gvtrack.info("n1")$edits$seq == gvtrack.info("n2")$edits$seq)
    expect_warning(edits_kmer("n3", edits_table(1450, 1490, "shuffle", row = 1, k = 2, seed = -1)), "seed")
    expect_gte(gvtrack.info("n3")$edits$seed, 0)
    expect_no_warning(edits_kmer("c", edits_table(8000, 8400, "shuffle", chrom = "chr1", k = 1, seed = EDITS_SEED)))
    expect_no_warning(edits_kmer("d", edits_table(1320, 1323, "seq", "ACG", chrom = "chr1")))
})

test_that("shuffles keep the counts of k-mers and are the same for the same seed", {
    seqs <- local_edits_genome()
    for (k in 1:3) {
        sh <- edits_table(c(8000, 9000), c(8400, 9300), "shuffle", chrom = "chr1", k = k, seed = EDITS_SEED)
        a <- .gvtrack_edits_literal(sh, "center", "v")
        b <- .gvtrack_edits_literal(sh, "center", "v")
        expect_equal(a, b)
        other <- .gvtrack_edits_literal(transform(sh, seed = EDITS_SEED + 1), "center", "v")
        expect_false(identical(a$seq, other$seq))
        for (i in 1:2) {
            ref <- edits_ref("chr1", sh$start[i], sh$end[i])
            expect_equal(edits_kmer_counts(a$seq[i], k), edits_kmer_counts(ref, k), info = paste(k, i))
            expect_equal(edits_kmer_counts(a$seq[i], 1), edits_kmer_counts(ref, 1), info = paste(k, i))
            expect_false(toupper(a$seq[i]) == toupper(ref))
            # every position keeps its case
            low <- function(s) strsplit(s, "")[[1]] == strsplit(tolower(s), "")[[1]]
            expect_equal(low(a$seq[i]), low(ref))
        }
    }
    # a table without the k and seed columns: k is 2
    plain <- data.frame(chrom = "chr1", start = 8000, end = 8400, op = "shuffle")
    expect_warning(edits_kmer("v", plain), "seed")
    lit <- gvtrack.info("v")$edits
    expect_equal(edits_kmer_counts(lit$seq, 2), edits_kmer_counts(edits_ref("chr1", 8000, 8400), 2))
})

# --------------------------------------------------------------------------- checks of the table

for (seq in c("AéG", "ZZ!", "AC-", "A G")) {
    test_that(sprintf("bases other than A, C, G, T and N are refused (%s)", seq), {
        seqs <- local_edits_genome()
        expect_error(edits_kmer("v", edits_table(1320, 1323, "seq", seq, chrom = "chr1")), "Virtual track v: .*row 1.*A, C, G, T or N")
        expect_length(gvtrack.ls(), 0)
        edits_kmer("v", edits_table(1320, 1323, "seq", seq, row = 1)) # a row table is made into bases at the query
        lib <- data.frame(chrom = "chr1", start = 1300, end = 1400)
        expect_error(gextract("v", intervals = lib, iterator = lib), "Virtual track v: .*row 1.*A, C, G, T or N")
    })
}

test_that("bases in any case and N are accepted", {
    seqs <- local_edits_genome()
    edits_kmer("v", edits_table(1320, 1323, "seq", "aNg", chrom = "chr1"))
    expect_equal(toupper(gvtrack.info("v")$edits$seq), "ANG")
})

test_that("an op needs its columns", {
    seqs <- local_edits_genome()
    implant <- data.frame(chrom = "chr1", start = 1320, end = 1323, op = "seq", seq = "ACG")
    expect_error(edits_kmer("v", implant[, colnames(implant) != "seq"]), "Virtual track v: edits with op 'seq' need a 'seq' column")
    copy <- data.frame(chrom = "chr1", start = 1320, end = 1323, op = "copy", chrom_src = "chr1", start_src = 5000, end_src = 5003)
    for (drop in c("chrom_src", "start_src", "end_src")) {
        expect_error(
            edits_kmer("v", copy[, colnames(copy) != drop]),
            sprintf("Virtual track v: edits with op 'copy' need a '%s' column", drop)
        )
    }
    for (drop in c("start", "end", "op")) {
        expect_error(edits_kmer("v", implant[, colnames(implant) != drop]), sprintf("Virtual track v: edits need a '%s' column", drop))
    }
    # a transplant without strand_src reads the plus strand
    edits_kmer("v", copy)
    expect_equal(toupper(gvtrack.info("v")$edits$seq), toupper(edits_ref("chr1", 5000, 5003)))
})

test_that("positions and rows must be whole numbers", {
    seqs <- local_edits_genome()
    ed <- edits_table(1320, 1323, "seq", "", chrom = "chr1")
    for (case in list(list("start", 1320.5), list("end", 1323.7), list("start", Inf), list("end", NaN), list("start", NA_real_))) {
        bad <- ed
        bad[[case[[1]]]] <- case[[2]]
        expect_error(edits_kmer("v", bad), sprintf("Virtual track v: the '%s' of the edit in row 1", case[[1]]))
    }
    expect_error(edits_kmer("v", transform(ed, start = "1320")), "Virtual track v: the 'start' of the edit in row 1")
    expect_error(edits_kmer("v", transform(ed, start = 1e19, end = 1e19 + 3)), "Virtual track v: the 'start' of the edit in row 1 .*whole numbers")
    for (row in c(Inf, -Inf, 0.5)) {
        expect_error(edits_kmer("v", edits_table(1320, 1323, "seq", "ACG", row = row)), "'row' column of edits must hold whole numbers")
    }
    # integers are whole numbers
    edits_kmer("v", data.frame(chrom = "chr1", start = 1320L, end = 1323L, op = "seq", seq = "ACG"))
    expect_equal(gvtrack.info("v")$edits$start, 1320)
    # a tibble and a factor column are taken as a data frame is
    edits_kmer("w", dplyr::tibble(chrom = factor("chr1"), start = 1320, end = 1323, op = factor("seq"), seq = factor("ACG")))
    expect_equal(gvtrack.info("w")$edits, gvtrack.info("v")$edits)
})

test_that("edits far from their row warn", {
    seqs <- local_edits_genome()
    lib <- data.frame(chrom = "chr1", start = c(5000, 5000, 20000), end = c(5100, 5100, 20100))
    far <- edits_table(c(50000, 5010, 20010), c(50004, 5014, 20014), "seq", "ACGT", row = 1:3) # row 1: nothing reads it
    near <- edits_table(c(5010, 5010, 20010), c(5014, 5014, 20014), "seq", "ACGT", row = 1:3)
    edits_kmer("k_far", far)
    edits_kmer("k_near", near)
    expect_warning(got <- gextract("k_far", intervals = lib, iterator = lib), "Virtual track k_far: 1 of 3 edits are far .*row 1")
    expect_equal(nrow(got), 3)
    expect_no_warning(gextract("k_near", intervals = lib, iterator = lib))
})

test_that("edits that a deletion brings in do not warn", {
    # a far edit of a row with a deletion can be read: no warning that it is far
    seqs <- local_edits_genome()
    lib <- data.frame(chrom = "chr1", start = 5000, end = 5100)
    dels <- edits_table(c(5010, 5100), c(5090, 6300), "seq", "", row = 1)
    ed <- rbind(dels, edits_table(6310, 6370, "seq", strrep("C", 60), row = 1))
    gvtrack.create("k_in", NULL, "kmer.count", kmer = "C", edits = ed, anchor = "left")
    gvtrack.create("k_out", NULL, "kmer.count", kmer = "C", edits = dels, anchor = "left")
    expect_no_warning(got <- gextract("k_in", "k_out", intervals = lib, iterator = lib))
    expect_gt(got$k_in, got$k_out)
})

test_that("an edit across the end of a short sequence file", {
    # a per-chromosome database whose chr1.seq ends on a lower-case base, well before the
    # chromosome does
    dir <- withr::local_tempdir()
    withr::defer({
        gvtrack.clear()
        reset_test_db_root()
    })
    seqs <- edits_test_seqs()
    db <- file.path(dir, "db")
    dir.create(file.path(db, "tracks"), recursive = TRUE)
    dir.create(file.path(db, "seq"))
    chars <- strsplit(substr(seqs$chr1, 1, 20000), "", fixed = TRUE)[[1]]
    low <- chars == tolower(chars)
    last <- max(which(low & !c(TRUE, low[-length(low)]))) - 1 # 0-based: a lower-case base after an upper-case one
    writeBin(charToRaw(substr(seqs$chr1, 1, last + 1)), file.path(db, "seq", "chr1.seq"))
    writeLines("chr1\t60000", file.path(db, "chrom_sizes.txt"))
    suppressMessages(gsetroot(db))
    gvtrack.clear()
    for (anchor in list("center", NULL)) {
        # over the last two bases of the file (upper, lower) and two the file does not hold
        ed <- edits_table(last - 1, last + 3, "seq", "ACGT", chrom = "chr1")
        expect_equal(.gvtrack_edits_literal(ed, anchor, "v")$seq, "AcGT")
        # all of the replaced bases the file holds are lower case: the others are not
        ed <- edits_table(last, last + 3, "seq", "ACG", chrom = "chr1")
        expect_equal(.gvtrack_edits_literal(ed, anchor, "v")$seq, "aCG")
        rc <- edits_table(last - 1, last + 2, "revcomp", chrom = "chr1")
        got <- .gvtrack_edits_literal(rc, anchor, "v")$seq # the base the file lacks comes first
        expect_true(nchar(got) == 3 && substr(got, 1, 1) == "N" && !grepl("N", toupper(substr(got, 2, 3))))
        do.call(edits_kmer, list("v", ed, anchor = anchor))
        row <- data.frame(chrom = "chr1", start = last - 10, end = last + 1)
        expect_equal(nrow(gextract("v", intervals = row, iterator = row)), 1)
    }
})

test_that("an implant over the end of a short sequence file writes all its bases", {
    dir <- withr::local_tempdir()
    withr::defer({
        gvtrack.clear()
        reset_test_db_root()
    })
    db <- file.path(dir, "db")
    dir.create(file.path(db, "tracks"), recursive = TRUE)
    dir.create(file.path(db, "seq"))
    writeBin(charToRaw(strrep("C", 100)), file.path(db, "seq", "chr1.seq"))
    writeLines("chr1\t1000", file.path(db, "chrom_sizes.txt"))
    suppressMessages(gsetroot(db))
    gvtrack.clear()
    # two bases the file holds and two it does not
    row <- data.frame(chrom = "chr1", start = 98, end = 102)
    for (by_row in c(FALSE, TRUE)) {
        ed <- if (by_row) gseq.edit.implant(row, "AAAA", row = 1) else gseq.edit.implant(row, "AAAA")
        gvtrack.create("v", NULL, "kmer.count", kmer = "A", edits = ed)
        expect_equal(gextract("v", intervals = row, iterator = row)$v, 4, info = as.character(by_row))
    }
})

test_that("an edit elsewhere on the chromosome leaves a read past a short file's end as it is", {
    dir <- withr::local_tempdir()
    withr::defer({
        gvtrack.clear()
        reset_test_db_root()
    })
    db <- file.path(dir, "db")
    dir.create(file.path(db, "tracks"), recursive = TRUE)
    dir.create(file.path(db, "seq"))
    writeBin(charToRaw(strrep("c", 100)), file.path(db, "seq", "chr1.seq"))
    writeLines("chr1\t1000", file.path(db, "chrom_sizes.txt"))
    suppressMessages(gsetroot(db))
    gvtrack.clear()
    row <- data.frame(chrom = "chr1", start = 90, end = 110)
    far <- gseq.edit.implant(data.frame(chrom = "chr1", start = 10, end = 12), "AA")
    gvtrack.create("plain", NULL, "masked.frac")
    gvtrack.create("edited", NULL, "masked.frac", edits = far)
    got <- gextract("plain", "edited", intervals = row, iterator = row)
    expect_equal(got$edited, got$plain)
})

test_that("a read that starts at the end of a sequence file shorter than its chromosome is N", {
    db <- local_two_chrom_db("per-chromosome")
    withr::defer(gvtrack.clear())
    seq_file <- file.path(db, "seq", "chr1.seq")
    expect_equal(file.size(seq_file), 1000)
    # the chromosome has 1000 bases, its file the first 100
    writeBin(readBin(seq_file, "raw", 100), seq_file)
    gdb.reload()
    windows <- data.frame(chrom = "chr1", start = 90, end = 110)
    deletion <- data.frame(window = 1, start = 90, end = 100, seq = "")
    # the deletion pulls in the reference from 100 on, where the file ends
    expect_equal(.gseq_edited(windows, deletion, "left"), strrep("N", 20))
    expect_equal(.gseq_edited(windows, NULL, "left"), paste0(strrep("A", 10), strrep("N", 10)))
    expect_equal(.gseq_edited(data.frame(chrom = "chr1", start = 100, end = 120), NULL, "left"), strrep("N", 20))
    ed <- data.frame(chrom = "chr1", start = 90, end = 100, op = "seq", seq = "")
    gvtrack.create("e", NULL, "kmer.count", kmer = "A", edits = ed, anchor = "left")
    gvtrack.create("p", NULL, "kmer.count", kmer = "A")
    got <- gextract("e", "p", intervals = windows, iterator = windows)
    expect_equal(got$e, 0)
    expect_equal(got$p, 10)
})
