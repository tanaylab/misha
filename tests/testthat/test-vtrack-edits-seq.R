# Sequence virtual tracks on edited sequence: the edited read against PyMisha's
# gseq_extract_edited and against the anchor rule applied by hand, edits that keep the length
# against a genome written with them, and edits that change the length against the anchor rule
# applied to the piece each interval reads.

restore_groot_on_exit()

edits_fixture <- function(file) testthat::test_path("fixtures", "vtrack-edits", file)

# gseq.pwm / gseq.kmer / gseq.potts on the edited piece of one of the virtual tracks of
# edits_define_vtracks()
edits_expected_on_piece <- function(name, piece) {
    pssm <- edits_test_pssm()
    switch(name,
        e_pwm = gseq.pwm(piece, pssm, mode = "lse", bidirect = TRUE, prior = 0.01),
        e_pwm_max = gseq.pwm(piece, pssm, mode = "max", bidirect = TRUE, prior = 0.01),
        e_kmer = gseq.kmer(piece, "AC", mode = "count", strand = 0),
        e_potts = gseq.potts(piece, edits_test_potts(), mode = "lse", bidirect = TRUE),
        e_potts_max = gseq.potts(piece, edits_test_potts(), mode = "max", bidirect = FALSE, strand = -1)
    )
}

# Edits of every kind between lo and hi of one chromosome, not overlapping: bases written over
# the reference, insertions (also right before another edit), deletions, replacements by another
# length
edits_random_literal <- function(lo, hi, size) {
    out <- list()
    pos <- max(lo + sample(0:5, 1), 0)
    hi <- min(hi, size)
    while (pos < hi) {
        kind <- sample(c("implant", "insert", "delete", "replace"), 1)
        end <- min(pos + sample(1:6, 1), size)
        new <- paste(sample(c("A", "C", "G", "T"), sample(1:8, 1), replace = TRUE), collapse = "")
        if (kind == "insert") {
            out[[length(out) + 1]] <- data.frame(start = pos, end = pos, seq = new)
            end <- pos
        } else if (kind == "delete") {
            out[[length(out) + 1]] <- data.frame(start = pos, end = end, seq = "")
        } else if (kind == "replace") {
            out[[length(out) + 1]] <- data.frame(start = pos, end = end, seq = new)
        } else {
            out[[length(out) + 1]] <- data.frame(start = pos, end = end, seq = strrep(substr(new, 1, 1), end - pos))
        }
        pos <- end + sample(0:8, 1)
    }
    do.call(rbind, out)
}

test_that("the edited read equals PyMisha's gseq_extract_edited", {
    # windows, literal edits and the edited windows that PyMisha 0.31.0 gives for them on the
    # genome of the fixture (tests/testthat/fixtures/vtrack-edits)
    withr::defer({
        gvtrack.clear()
        reset_test_db_root()
    })
    suppressMessages(gsetroot(edits_fixture("genome.fasta")))
    windows <- read.delim(edits_fixture("windows.tsv"), stringsAsFactors = FALSE)
    edits <- read.delim(edits_fixture("edits.tsv"), colClasses = c("numeric", "numeric", "numeric", "character"))
    expected <- read.delim(edits_fixture("expected.tsv"), stringsAsFactors = FALSE)
    expect_true(any(edits$start == edits$end) && any(edits$seq == ""))
    for (anchor in EDITS_ANCHORS) {
        got <- .gseq_edited(windows, edits, anchor)
        expect_equal(toupper(got), expected[[anchor]], info = anchor)
    }
    expect_true(any(grepl("N", expected$center[1:7])) && any(grepl("N", expected$center[8:11])))
    # no edits: the reference
    sizes <- gintervals.all()
    inside <- windows$start >= 0 & windows$end <= sizes$end[match(windows$chrom, sizes$chrom)]
    expect_equal(.gseq_edited(windows[inside, ], NULL, "center"), gseq.extract(windows[inside, ]))
})

test_that("the edited read equals the anchor rule applied by hand", {
    seqs <- local_edits_genome()
    withr::local_seed(EDITS_SEED)
    sizes <- nchar(unlist(seqs))
    width <- 60
    fixed <- data.frame(
        chrom = c("chr1", "chr1", "chr2", "chr2", "chr2", "chr2", "chrX", "chr1", "chr1", "chr1", "chr1"),
        start = c(
            -7, 0, 0, sizes[["chr2"]] - width, sizes[["chr2"]] - width + 11, sizes[["chr2"]] - width - 3, -20,
            30000 - 40, 30000 - 8, 30500 - 30, 30500 - 55
        )
    )
    chroms <- sample(names(seqs), 60, replace = TRUE)
    windows <- rbind(fixed, data.frame(chrom = chroms, start = floor(runif(60) * (sizes[chroms] - width))))
    windows$end <- windows$start + width
    edits <- do.call(rbind, lapply(seq_len(nrow(windows)), function(i) {
        if (i %% 7 == 5) {
            return(NULL) # a window without edits
        }
        ed <- edits_random_literal(windows$start[i] - 12, windows$end[i] + 12, sizes[[windows$chrom[i]]])
        cbind(window = i, ed)
    }))
    for (anchor in EDITS_ANCHORS) {
        got <- .gseq_edited(windows, edits, anchor)
        want <- vapply(seq_len(nrow(windows)), function(i) {
            lit <- edits[edits$window == i, ]
            lit <- lit[order(lit$start, lit$end), ]
            edits_window_by_hand(seqs[[windows$chrom[i]]], windows$start[i], width, lit, anchor)
        }, character(1))
        expect_equal(got, want, info = anchor)
    }
    expect_true(any(grepl("[acgt]", got)))
})

# --------------------------------------------------------------------------- edits that keep the length

edits_length_keeping <- function() {
    withr::local_seed(EDITS_SEED)
    spans <- data.frame(
        chrom = c("chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr1", "chr2", "chr2", "chr2"),
        start = c(1003, 1049, 1120, 1151, 1163, 2390, 8000, 41010, 59960, 0, 5210, 5600),
        n = c(1, 6, 31, 12, 9, 25, 400, 20, 30, 8, 3, 90),
        kind = c(
            "sub", "implant", "revcomp", "shuffle", "implant", "implant", "shuffle", "implant", "shuffle", "implant", "sub",
            "revcomp"
        ),
        stringsAsFactors = FALSE
    )
    do.call(rbind, lapply(seq_len(nrow(spans)), function(i) {
        r <- spans[i, ]
        if (r$kind == "revcomp") {
            edits_table(r$start, r$start + r$n, "revcomp", chrom = r$chrom)
        } else if (r$kind == "shuffle") {
            edits_table(r$start, r$start + r$n, "shuffle", chrom = r$chrom, k = 2, seed = EDITS_SEED)
        } else {
            edits_table(r$start, r$start + r$n, "seq", paste(sample(c("A", "C", "G", "T"), r$n, replace = TRUE), collapse = ""),
                chrom = r$chrom
            )
        }
    }))
}

edits_queries <- function() {
    withr::local_seed(EDITS_SEED)
    starts <- sort(sample(900:8900, 150))
    iv <- rbind(
        data.frame(chrom = "chr1", start = starts, end = starts + sample(1:119, 150, replace = TRUE)),
        data.frame(chrom = "chr1", start = c(40990, 59000), end = c(41040, 60000)),
        # short ones on the edits
        data.frame(chrom = "chr1", start = c(1049, 1125, 1163, 2395, 8100, 41012), end = c(1056, 1140, 1170, 2410, 8112, 41024)),
        data.frame(chrom = "chr2", start = c(0, 3, 5200, 5590, 5650), end = c(8, 40, 5230, 5650, 5700))
    )
    list(scope = data.frame(chrom = c("chr1", "chr2"), start = c(900, 0), end = c(60000, 20000)), iv = iv)
}

edits_extract_all <- function(names) {
    q <- edits_queries()
    out <- list()
    for (mt in c(TRUE, FALSE)) {
        withr::with_options(list(gmultitasking = mt, gmax.processes = 4, gmin.scope4process = 0), {
            out[[paste("bins", mt)]] <- gextract(names, intervals = q$scope, iterator = 50)
            out[[paste("intervals", mt)]] <- gextract(names, intervals = q$iv, iterator = q$iv)
        })
    }
    withr::with_options(list(gmultitasking = TRUE, gmultitasking.strategy = "tracks", gmax.processes = 4), {
        out[["intervals tracks"]] <- gextract(names, intervals = q$iv, iterator = q$iv)
    })
    out
}

edits_set_filters <- function(names) {
    mask <- data.frame(chrom = c("chr1", "chr1", "chr1", "chr2"), start = c(1000, 1130, 8100, 5620), end = c(1051, 1140, 8350, 5640))
    for (n in names) {
        gvtrack.filter(n, mask)
    }
}

for (filtered in c(FALSE, TRUE)) {
    test_that(sprintf("edits that keep the length equal a genome written with them (filter: %s)", filtered), {
        seqs <- local_edits_genome()
        ed <- edits_length_keeping()
        q <- edits_queries()

        names <- edits_define_vtracks()
        if (filtered) edits_set_filters(names)
        plain <- gextract(names, intervals = q$iv, iterator = q$iv)
        gvtrack.clear()

        names <- edits_define_vtracks(edits = ed)
        if (filtered) edits_set_filters(names)
        literal <- gvtrack.info(names[1])$edits
        expect_equal(nrow(literal), nrow(ed))
        got <- edits_extract_all(names)

        # the genome with the literal edits written in: each has the case of the base it replaces
        written <- seqs
        for (i in seq_len(nrow(literal))) {
            expect_equal(nchar(literal$seq[i]), literal$end[i] - literal$start[i])
            substr(written[[literal$chrom[i]]], literal$start[i] + 1, literal$end[i]) <- literal$seq[i]
        }
        for (chrom in names(seqs)) {
            ref <- strsplit(seqs[[chrom]], "", fixed = TRUE)[[1]]
            new <- strsplit(written[[chrom]], "", fixed = TRUE)[[1]]
            expect_equal(new == tolower(new), ref == tolower(ref))
        }
        dir <- withr::local_tempdir()
        edits_write_fasta(file.path(dir, "implanted.fa"), written)
        gvtrack.clear()
        suppressMessages(gsetroot(file.path(dir, "implanted.fa")))
        gvtrack.clear()
        names <- edits_define_vtracks()
        if (filtered) edits_set_filters(names)
        want <- edits_extract_all(names)

        expect_equal(names(got), names(want))
        for (key in names(want)) {
            expect_identical(got[[key]], want[[key]], info = key)
        }
        # the edits change every function somewhere, but not the mask: a written base keeps the case
        for (n in names) {
            same <- identical(plain[[n]], got[["intervals FALSE"]][[n]])
            expect_equal(same, startsWith(n, "e_m"), info = n)
        }
    })
}

# --------------------------------------------------------------------------- edits that change the length

edits_length_changing <- function() {
    rbind(
        edits_table(3000, 3000, "seq", "ACGTACCAGT", chrom = "chr1"),
        edits_table(3080, 3084, "seq", "TTAC", chrom = "chr1"),
        edits_table(3200, 3217, "seq", "", chrom = "chr1")
    )
}

# Intervals around the insertion at 3000 and the deletion of [3200, 3217), and away from both
edits_piece_intervals <- function() {
    start <- c(2900, 2950, 2960, 2996, 3000, 3001, 3050, 3120, 3150, 3190, 3200, 3205, 3217, 3230, 2700, 6000)
    end <- c(2950, 3000, 3040, 2998, 3030, 3030, 3120, 3200, 3260, 3200, 3217, 3210, 3250, 3300, 3400, 6100)
    o <- order(start, end)
    data.frame(chrom = "chr1", start = start[o], end = end[o])
}

for (anchor in EDITS_ANCHORS) {
    for (filtered in c(FALSE, TRUE)) {
        test_that(sprintf("edits that change the length: each piece by the anchor rule (%s, filter: %s)", anchor, filtered), {
            seqs <- local_edits_genome()
            withr::local_options(list(gmultitasking = FALSE))
            iv <- edits_piece_intervals()
            reach <- c(e_pwm_max = nrow(edits_test_pssm()) - 1, e_kmer = 1, e_potts_max = 5)
            res <- list()
            for (with_edits in c(FALSE, TRUE)) {
                gvtrack.clear()
                names <- edits_define_vtracks(names(reach), if (with_edits) edits_length_changing(), anchor)
                if (filtered) {
                    # a mask outside every piece leaves the values as they are, on the path that scores parts
                    for (n in names) gvtrack.filter(n, data.frame(chrom = "chr1", start = 20000, end = 20010))
                }
                res[[with_edits + 1]] <- gextract(names, intervals = iv, iterator = iv)
            }
            plain <- res[[1]]
            got <- res[[2]]
            expect_equal(as.character(got$chrom), iv$chrom)
            expect_equal(got$start, iv$start)
            expect_equal(got$end, iv$end)
            literal <- gvtrack.info(names[1])$edits
            touched_any <- FALSE
            for (n in names) {
                info <- gvtrack.info(n)
                sshift <- if (is.null(info$itr)) 0 else info$itr$sshift
                eshift <- if (is.null(info$itr)) 0 else info$itr$eshift
                for (i in seq_len(nrow(iv))) {
                    a <- iv$start[i] + sshift
                    b <- iv$end[i] + eshift + reach[[n]]
                    # the insertion touches a piece that holds its position or ends at it
                    touched <- (a <= 3000 && 3000 <= b) || (a < 3217 && b > 3200)
                    if (!touched && !(a < 3084 && b > 3080)) {
                        expect_identical(got[[n]][i], plain[[n]][i], info = paste(n, i)) # no edit: the reference
                        next
                    }
                    touched_any <- touched_any || touched
                    piece <- edits_window_by_hand(seqs$chr1, a, b - a, literal, anchor)
                    if (!touched) {
                        expect_equal(piece, edits_window_by_hand(seqs$chr1, a, b - a, literal[literal$start == 3080, ], anchor))
                    }
                    expect_equal(got[[n]][i], edits_expected_on_piece(n, piece), tolerance = 1e-6, info = paste(n, i, anchor))
                }
                expect_false(identical(got[[n]], plain[[n]]), info = n)
            }
            expect_true(touched_any)
        })
    }
}

test_that("edits that change the length: a bin-size iterator, in one process and forked", {
    # every bin is its own piece, whichever process scores it
    seqs <- local_edits_genome()
    scope <- data.frame(chrom = "chr1", start = 2000, end = 42000)
    reach <- c(e_pwm = nrow(edits_test_pssm()) - 1, e_kmer = 1, e_potts = 5, e_masked = 0)
    plain <- gextract(edits_define_vtracks(names(reach)), intervals = scope, iterator = 20)
    gvtrack.clear()
    names <- edits_define_vtracks(names(reach), edits_length_changing(), "right")
    literal <- gvtrack.info(names[1])$edits
    got <- withr::with_options(list(gmultitasking = FALSE), gextract(names, intervals = scope, iterator = 20))
    forked <- withr::with_options(
        list(gmultitasking = TRUE, gmax.processes = 4, gmin.scope4process = 0),
        gextract(names, intervals = scope, iterator = 20)
    )
    expect_identical(forked, got)
    for (n in names) {
        info <- gvtrack.info(n)
        a <- got$start + if (is.null(info$itr)) 0 else info$itr$sshift
        b <- got$end + (if (is.null(info$itr)) 0 else info$itr$eshift) + reach[[n]]
        near <- a <= 3217 & b >= 3000
        expect_identical(got[[n]][!near], plain[[n]][!near], info = n)
    }
    # the bin whose piece holds the insertion
    i <- which(got$start == 2980)
    info <- gvtrack.info("e_kmer")
    a <- 2980 + info$itr$sshift
    b <- 3000 + info$itr$eshift + 1
    piece <- edits_window_by_hand(seqs$chr1, a, b - a, literal, "right")
    expect_false(toupper(piece) == toupper(edits_ref("chr1", a, b)))
    expect_equal(got$e_kmer[i], gseq.kmer(piece, "AC", mode = "count", strand = 0))
})

test_that("edits that change the length: one-base bins with wide shifts", {
    # the pwm and potts scorers slide over scores kept from the bin before: next to an edit that
    # changes the length every bin is scored on its own piece
    seqs <- local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    scope <- data.frame(chrom = "chr1", start = 2700, end = 3300)
    names <- edits_define_vtracks(c("e_pwm", "e_potts", "e_potts_max"), edits_length_changing())
    literal <- gvtrack.info(names[1])$edits
    for (n in names) gvtrack.iterator(n, sshift = -20, eshift = 20)
    got <- gextract(names, intervals = scope, iterator = 1)
    reach <- c(e_pwm = nrow(edits_test_pssm()) - 1, e_potts = 5, e_potts_max = 5)
    for (n in names) {
        want <- vapply(got$start, function(start) {
            piece <- edits_window_by_hand(seqs$chr1, start - 20, 41 + reach[[n]], literal, "center")
            edits_expected_on_piece(n, piece)
        }, numeric(1))
        expect_equal(got[[n]], want, tolerance = 1e-5, info = n)
    }
})

test_that("a deletion near the end of a chromosome pulls in N with the left end anchored", {
    seqs <- local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    size <- nchar(seqs$chr2)
    ed <- edits_table(size - 40, size - 25, "seq", "", chrom = "chr2")
    iv <- data.frame(chrom = "chr2", start = c(size - 60, size - 20), end = c(size, size))
    res <- list()
    for (with_edits in c(FALSE, TRUE)) {
        gvtrack.clear()
        args <- if (with_edits) list(edits = ed, anchor = "left") else list()
        do.call(gvtrack.create, c(list("k", NULL, "kmer.count", kmer = "AC", extend = TRUE, strand = 0), args))
        do.call(gvtrack.create, c(list("m", NULL, "masked.count"), args))
        res[[with_edits + 1]] <- gextract("k", "m", intervals = iv, iterator = iv)
    }
    plain <- res[[1]]
    got <- res[[2]]
    literal <- gvtrack.info("k")$edits
    piece <- edits_window_by_hand(seqs$chr2, size - 60, 60, literal, "left")
    expect_true(endsWith(piece, strrep("N", 15)) && !grepl("N", substr(piece, 1, 45)))
    expect_equal(got$k[1], gseq.kmer(piece, "AC", mode = "count", strand = 0))
    expect_equal(got$k[2], plain$k[2])
    expect_equal(got$m[2], plain$m[2])
    whole <- strsplit(substr(seqs$chr2, size - 59, size), "", fixed = TRUE)[[1]]
    kept <- whole[c(1:20, 36:60)]
    expect_equal(got$m[1], sum(kept == tolower(kept)))
    expect_false(got$m[1] == plain$m[1])
})

# Row edits of the window [start, start + 64): deletions inside it and one-base implants just
# outside it, which only the deletions bring into the window. The second deletion is itself
# reached only through the first.
edits_pulled_in <- function(start, anchor) {
    end <- start + 64
    if (anchor == "right") {
        gone <- list(c(start + 20, start + 30), c(start - 8, start - 4))
        at <- c(start - 3, start - 12)
    } else {
        gone <- list(c(end - 30, end - 20), c(end + 4, end + 8))
        at <- c(end + 2, end + 11)
    }
    ref <- toupper(edits_ref("chr1", at, at + 1))
    rbind(
        edits_table(vapply(gone, `[`, 1, 1), vapply(gone, `[`, 1, 2), "seq", "", chrom = "chr1"),
        edits_table(at, at + 1, "seq", ifelse(ref != "C", "C", "G"), chrom = "chr1")
    )
}

for (anchor in c("left", "right")) {
    test_that(sprintf("a virtual track reads the edits that a deletion pulls into its piece (%s)", anchor), {
        seqs <- local_edits_genome()
        withr::local_options(list(gmultitasking = FALSE))
        start <- 5000
        row <- data.frame(chrom = "chr1", start = start, end = start + 64)
        edits <- edits_pulled_in(start, anchor)
        for (base in c("C", "G")) {
            gvtrack.create(paste0("k_", base), NULL, "kmer.count", kmer = base, strand = 1, extend = FALSE, edits = edits, anchor = anchor)
            gvtrack.create(paste0("r_", base), NULL, "kmer.count",
                kmer = base, strand = 1, extend = FALSE,
                edits = cbind(row = 1, edits[, colnames(edits) != "chrom"]), anchor = anchor
            )
            gvtrack.create(paste0("p_", base), NULL, "kmer.count", kmer = base, strand = 1, extend = FALSE)
        }
        res <- gextract(c("k_C", "k_G", "r_C", "r_G", "p_C", "p_G"), intervals = row, iterator = row)
        want <- strsplit(toupper(edits_window_by_hand(seqs$chr1, start, 64, gvtrack.info("k_C")$edits, anchor)), "")[[1]]
        expect_equal(res$k_C, sum(want == "C"))
        expect_equal(res$k_G, sum(want == "G"))
        expect_equal(res$r_C, sum(want == "C"))
        expect_equal(res$r_G, sum(want == "G"))
        # without the implants that the deletions pull in, the counts differ
        gvtrack.create("d_C", NULL, "kmer.count", kmer = "C", strand = 1, extend = FALSE, edits = edits[1:2, ], anchor = anchor)
        gvtrack.create("d_G", NULL, "kmer.count", kmer = "G", strand = 1, extend = FALSE, edits = edits[1:2, ], anchor = anchor)
        deleted <- gextract("d_C", "d_G", intervals = row, iterator = row)
        expect_false(identical(c(deleted$d_C, deleted$d_G), c(res$k_C, res$k_G)))
    })
}

test_that("gextract.variants refuses a virtual track that has edits", {
    seqs <- local_edits_genome()
    gvtrack.create("k", NULL, "kmer.count", kmer = "AC", extend = TRUE, strand = 0, edits = edits_table(1049, 1053, "seq", "ACGT", chrom = "chr1"))
    expect_error(
        gextract.variants("k", data.frame(chrom = "chr1", start = 1000, end = 1200), iterator = 50),
        "virtual track k has edits"
    )
    gvtrack.create("r", NULL, "kmer.count", kmer = "AC", extend = TRUE, strand = 0, edits = edits_table(1049, 1053, "seq", "ACGT", row = 1))
    row <- data.frame(chrom = "chr1", start = 1000, end = 1200)
    expect_error(
        gextract.variants("r", row, variants = data.frame(chrom = "chr1", pos = 1045, ref = "A", alt = "C"), iterator = row),
        "virtual track r has edits"
    )
})

test_that("edits made on one genome are checked against the genome of the query", {
    # a chromosome the new genome lacks, or an edit past the end of its chromosome there
    seqs <- local_edits_genome()
    gvtrack.create("x", NULL, "kmer.count", kmer = "AC", extend = TRUE, strand = 0, edits = edits_table(100, 104, "seq", "ACGT", chrom = "chrX"))
    gvtrack.create("far", NULL, "kmer.count", kmer = "AC", extend = TRUE, strand = 0, edits = edits_table(290, 310, "seq", strrep("ACGT", 5), chrom = "chr1"))
    made <- list(x = misha:::.gvtrack.get("x"), far = misha:::.gvtrack.get("far"))
    dir <- withr::local_tempdir()
    edits_write_fasta(file.path(dir, "one.fa"), list(chr1 = strrep("ACGTTGCAAC", 30)))
    suppressMessages(gsetroot(file.path(dir, "one.fa")))
    gvtrack.clear()
    # the virtual tracks of the other genome
    gvtracks <- get("GVTRACKS", envir = .misha)
    gvtracks[[get("GWD", envir = .misha)]] <- made
    assign("GVTRACKS", gvtracks, envir = .misha)
    iv <- data.frame(chrom = "chr1", start = 0, end = 200)
    expect_error(gextract("x", intervals = iv, iterator = 50), "not in the genome")
    expect_error(gextract("far", intervals = iv, iterator = 50), "not inside its chromosome")
})

test_that("one virtual track with edits leaves the other k-mer virtual tracks their values", {
    local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    kmers <- as.vector(outer(c("A", "C", "G", "T"), c("A", "C", "G", "T"), paste0))
    kmers <- c(kmers, paste0(kmers, "A"), paste0(kmers, "C"))
    names <- paste0("k", seq_along(kmers))
    for (i in seq_along(kmers)) {
        gvtrack.create(names[i], NULL, "kmer.count", kmer = kmers[i], extend = TRUE, strand = 1)
    }
    scope <- gintervals(c(1, 2), 0, 12000)
    want <- do.call(gextract, c(as.list(names), list(intervals = scope, iterator = 400)))
    ed <- edits_table(c(1010, 3000), c(1030, 3000), "seq", c("", "ACACACAC"), chrom = "chr1")
    gvtrack.create("ke", NULL, "kmer.count", kmer = "AC", extend = TRUE, strand = 0, edits = ed)
    gvtrack.create("me", NULL, "masked.count", edits = ed)
    alone <- gextract("ke", "me", intervals = scope, iterator = 400)
    got <- do.call(gextract, c(as.list(c(names, "ke", "me")), list(intervals = scope, iterator = 400)))
    expect_equal(got[names], want[names])
    expect_equal(got[c("ke", "me")], alone[c("ke", "me")])
})
