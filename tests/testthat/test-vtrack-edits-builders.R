# The tables of the gseq.edit.* functions (and the rows of gintervals.repeat) as edits = of
# gvtrack.create, for a sequence virtual track and for a function source.
#
# The expected values are built here from the builders' tables with string operations: every op
# is turned into the bases it writes, the bases are spliced into the reference with the left end
# of the interval kept in place, and the 3-mers of the result are counted.

restore_groot_on_exit()
gdb.init_examples(tempfile("vtrack_edits_builders_"))

EB_SEED <- 60427
EB_KMERS <- apply(expand.grid(c("A", "C", "G", "T"), c("A", "C", "G", "T"), c("A", "C", "G", "T")), 1, paste, collapse = "")

eb_upper <- function(x) toupper(x)

# The bases each edit of a builders' table writes, upper case. 'chrom' is the chromosome of each
# edit. Shuffles are drawn as the virtual track draws them (one gseq.shuffle call over the spans
# in table order, with 'seed'), or taken from 'literal' (chrom, start, end, seq) when given.
eb_bases <- function(ed, chrom, seed = NULL, literal = NULL) {
    out <- rep(NA_character_, nrow(ed))
    span <- data.frame(chrom = chrom, start = ed$start, end = ed$end, stringsAsFactors = FALSE)
    at <- which(ed$op == "seq")
    out[at] <- ed$seq[at]
    at <- which(ed$op == "copy")
    if (length(at)) {
        out[at] <- gseq.extract(data.frame(
            chrom = ed$chrom_src[at], start = ed$start_src[at], end = ed$end_src[at], strand = ed$strand_src[at]
        ))
    }
    at <- which(ed$op == "revcomp")
    if (length(at)) {
        out[at] <- grevcomp(gseq.extract(span[at, ]))
    }
    at <- which(ed$op == "shuffle")
    if (length(at)) {
        if (is.null(literal)) {
            expect_length(unique(ed$k[at]), 1)
            out[at] <- gseq.shuffle(eb_upper(gseq.extract(span[at, ])), k = ed$k[at][1], seed = seed)
        } else {
            key <- function(d) paste(d$chrom, d$start, d$end)
            out[at] <- literal$seq[match(key(span[at, ]), key(literal))]
        }
    }
    expect_false(anyNA(out))
    eb_upper(out)
}

# [start, end) of 'chrom' with the edits (start, end, seq; all inside the interval) applied and
# the left end kept in place, upper case
eb_piece <- function(chrom, start, end, edits) {
    edits <- edits[order(edits$start, edits$end > edits$start), , drop = FALSE]
    ref <- eb_upper(gseq.extract(data.frame(chrom = chrom, start = start, end = end + sum(edits$end - edits$start))))
    out <- ""
    at <- start
    for (k in seq_len(nrow(edits))) {
        out <- paste0(out, substr(ref, at - start + 1, edits$start[k] - start), eb_upper(edits$seq[k]))
        at <- edits$end[k]
    }
    substr(paste0(out, substr(ref, at - start + 1, nchar(ref))), 1, end - start)
}

# The number of (overlapping) occurrences of each of EB_KMERS in each piece: a matrix, one row
# per piece
eb_kmer_counts <- function(pieces) {
    t(vapply(pieces, function(p) {
        mers <- substring(p, seq_len(nchar(p) - 2), seq_len(nchar(p) - 2) + 2)
        as.numeric(table(factor(mers, levels = EB_KMERS)))
    }, numeric(length(EB_KMERS)), USE.NAMES = FALSE))
}

# One number per piece that depends on every base and its position
eb_value <- function(pieces) {
    vapply(pieces, function(p) {
        code <- match(strsplit(p, "", fixed = TRUE)[[1]], c("A", "C", "G", "T"), nomatch = 5) - 1
        sum(code * seq_along(code))
    }, numeric(1), USE.NAMES = FALSE)
}

# A function source that applies the edits it is given with the left end kept in place; calls()
# gives the edits of each call
eb_function <- function() {
    calls <- list()
    f <- function(intervals, edits = NULL) {
        calls[[length(calls) + 1]] <<- edits
        eb_value(vapply(seq_len(nrow(intervals)), function(i) {
            eb_piece(as.character(intervals$chrom[i]), intervals$start[i], intervals$end[i], edits[edits$row == i, ])
        }, ""))
    }
    list(f = f, calls = function() do.call(rbind, calls))
}

# The 3-mer virtual tracks and the function virtual track over 'edits', left anchored
eb_create <- function(edits, f) {
    for (kmer in EB_KMERS) {
        gvtrack.create(paste0("eb_", kmer), NULL, "kmer.count", kmer = kmer, strand = 1, extend = FALSE, edits = edits, anchor = "left")
    }
    gvtrack.create("eb_f", f, edits = edits, anchor = "left")
}

eb_exprs <- function() c(paste0("eb_", EB_KMERS), "eb_f")

# gextract of the virtual tracks over 'rows' as the intervals and the iterator, in the order of
# 'rows'
eb_extract <- function(rows) {
    res <- gextract(eb_exprs(), rows, iterator = rows)
    expect_setequal(res$intervalID, seq_len(nrow(rows)))
    res <- res[match(seq_len(nrow(rows)), res$intervalID), ]
    list(kmers = unname(as.matrix(res[, paste0("eb_", EB_KMERS)])), f = res$eb_f)
}

eb_same_2mers <- function(a, b) {
    mers <- function(s) sort(substring(s, seq_len(nchar(s) - 1), seq_len(nchar(s) - 1) + 1))
    identical(mers(eb_upper(a)), mers(eb_upper(b)))
}

# Edits of every kind on chr1 and chr2, each made by its builder
eb_chrom_edits <- function(seed) {
    dplyr::bind_rows(
        gseq.edit.implant(gintervals(1, c(1020, 5150), c(1027, 5157)), c("TGACTCA", "ggcgcgc")),
        gseq.edit.insert(gintervals(1, 1100, 1130), "ACGTTGCA"),
        gseq.edit.delete(gintervals(1, 1150, 1160)),
        gseq.edit.transplant(gintervals(1, 5020, 5040), data.frame(chrom = "chr2", start = 3000, end = 3030, strand = -1)),
        gseq.edit.revcomp(gintervals(1, 5100, 5130)),
        gseq.edit.shuffle(gintervals(2, c(7010, 7300), c(7060, 7340)), k = 2, seed = seed)
    )
}

eb_rows <- function() {
    data.frame(
        chrom = c("chr1", "chr1", "chr2", "chr2"), start = c(1000, 5000, 7000, 9000), end = c(1200, 5200, 7400, 9200),
        stringsAsFactors = FALSE
    )
}

eb_chrom_pieces <- function(rows, ed, bases) {
    vapply(seq_len(nrow(rows)), function(i) {
        mine <- ed$chrom == rows$chrom[i] & ed$start >= rows$start[i] & ed$end <= rows$end[i]
        eb_piece(rows$chrom[i], rows$start[i], rows$end[i], data.frame(start = ed$start[mine], end = ed$end[mine], seq = bases[mine]))
    }, "")
}

# A library of four copies of three loci and a row table made by the builders with row =: per
# locus a reference copy, a copy with an implant and an insertion, one with a deletion and a
# reverse complement, and one with a shuffle and a transplant
eb_library <- function(seed) {
    loci <- data.frame(chrom = c("chr1", "chr1", "chr2"), start = c(1000, 5000, 7000), end = c(1200, 5200, 7200), stringsAsFactors = FALSE)
    lib <- gintervals.repeat(loci, 4)
    copy <- stats::ave(seq_len(nrow(lib)), lib$window, FUN = seq_along)
    at <- function(rows, lo, hi) transform(lib[rows, ], end = start + hi, start = start + lo)
    r2 <- which(copy == 2)
    r3 <- which(copy == 3)
    r4 <- which(copy == 4)
    ed <- dplyr::bind_rows(
        gseq.edit.implant(at(r2, 20, 27), "TGACTCA", row = r2),
        gseq.edit.insert(at(r2, 100, 100), c("ACGT", "GG", "TTTTTT"), row = r2),
        gseq.edit.delete(at(r3, 50, 60), row = r3),
        gseq.edit.revcomp(at(r3, 120, 150), row = r3),
        gseq.edit.shuffle(at(r4, 10, 60), k = 2, seed = seed, row = r4),
        gseq.edit.transplant(at(r4, 100, 120), data.frame(chrom = "chr2", start = 3000, end = 3030), row = r4)
    )
    list(lib = lib, ed = ed)
}

eb_row_pieces <- function(lib, ed, bases) {
    vapply(seq_len(nrow(lib)), function(i) {
        mine <- ed$row == i
        eb_piece(lib$chrom[i], lib$start[i], lib$end[i], data.frame(start = ed$start[mine], end = ed$end[mine], seq = bases[mine]))
    }, "")
}

test_that("a chrom table of the builders, with a seeded shuffle", {
    skip_if_not_installed("dplyr")
    withr::defer(gvtrack.clear())
    ed <- eb_chrom_edits(EB_SEED)
    expect_setequal(ed$op, c("seq", "copy", "revcomp", "shuffle"))
    rows <- eb_rows()
    fn <- eb_function()
    expect_no_warning(eb_create(ed, fn$f))

    pieces <- eb_chrom_pieces(rows, ed, eb_bases(ed, ed$chrom, seed = EB_SEED))
    reference <- eb_upper(gseq.extract(rows))
    expect_true(all(pieces[1:3] != reference[1:3]))
    expect_equal(pieces[4], reference[4])

    got <- eb_extract(rows)
    expect_equal(got$kmers, eb_kmer_counts(pieces))
    expect_equal(got$f, eb_value(pieces))
    # the function got every edit that lies in a row, as bases
    seen <- fn$calls()
    expect_equal(unique(seen$op), "seq")
    expect_equal(nrow(unique(seen[, c("chrom", "start", "end")])), nrow(ed))

    # the same table again: the same bases
    gvtrack.create("eb_again", NULL, "kmer.count", kmer = "TG", strand = 1, extend = FALSE, edits = ed, anchor = "left")
    expect_equal(gvtrack.info("eb_again")$edits, gvtrack.info("eb_TGA")$edits)
    expect_equal(gvtrack.info("eb_f")$edits, gvtrack.info("eb_TGA")$edits)
})

test_that("a chrom table of the builders, with an unseeded shuffle", {
    skip_if_not_installed("dplyr")
    withr::defer(gvtrack.clear())
    ed <- eb_chrom_edits(NULL)
    expect_true(all(ed$seed[ed$op == "shuffle"] == -1))
    rows <- eb_rows()
    fn <- eb_function()
    expect_warning(
        gvtrack.create("eb_TGA", NULL, "kmer.count", kmer = "TGA", strand = 1, extend = FALSE, edits = ed, anchor = "left"),
        "shuffles without a seed"
    )
    expect_warning(gvtrack.create("eb_f", fn$f, edits = ed, anchor = "left"), "shuffles without a seed")
    suppressWarnings(eb_create(ed, fn$f))

    # each virtual track drew its own bases: they are in gvtrack.info
    shuffled <- ed[ed$op == "shuffle", ]
    reference <- gseq.extract(shuffled)
    for (name in c("eb_TGA", "eb_ACG", "eb_f")) {
        literal <- gvtrack.info(name)$edits
        bases <- eb_bases(ed, ed$chrom, literal = literal)
        drawn <- bases[ed$op == "shuffle"]
        expect_true(all(mapply(eb_same_2mers, drawn, reference)))
        expect_true(any(drawn != eb_upper(reference)))
        pieces <- eb_chrom_pieces(rows, ed, bases)
        res <- gextract(name, rows, iterator = rows)
        res <- res[match(seq_len(nrow(rows)), res$intervalID), ]
        if (name == "eb_f") {
            expect_equal(res[[name]], eb_value(pieces))
        } else {
            expect_equal(res[[name]], eb_kmer_counts(pieces)[, match(sub("eb_", "", name), EB_KMERS)])
        }
    }
})

test_that("a row table of the builders over gintervals.repeat, with a seeded shuffle", {
    skip_if_not_installed("dplyr")
    withr::defer(gvtrack.clear())
    l <- eb_library(EB_SEED)
    expect_true("row" %in% colnames(l$ed) && !("chrom" %in% colnames(l$ed)))
    fn <- eb_function()
    expect_no_warning(eb_create(l$ed, fn$f))

    pieces <- eb_row_pieces(l$lib, l$ed, eb_bases(l$ed, l$lib$chrom[l$ed$row], seed = EB_SEED))
    reference <- eb_upper(gseq.extract(l$lib))
    copy <- stats::ave(seq_len(nrow(l$lib)), l$lib$window, FUN = seq_along)
    expect_equal(pieces[copy == 1], reference[copy == 1])
    expect_true(all(pieces[copy != 1] != reference[copy != 1]))

    got <- eb_extract(l$lib)
    expect_equal(got$kmers, eb_kmer_counts(pieces))
    expect_equal(got$f, eb_value(pieces))
    expect_equal(unique(fn$calls()$op), "seq")

    # only gextract over the library applies a row table
    expect_error(gsummary("eb_TGA", l$lib, iterator = l$lib), "'row' table")
    expect_error(gsummary("eb_f", l$lib, iterator = l$lib), "'row' table")
    expect_error(gextract("eb_f", l$lib[1:3, ], iterator = l$lib), "must be the iterator itself")
})

test_that("a row table of the builders over gintervals.repeat, with an unseeded shuffle", {
    skip_if_not_installed("dplyr")
    withr::defer(gvtrack.clear())
    l <- eb_library(NULL)
    fn <- eb_function()
    expect_warning(
        gvtrack.create("eb_TGA", NULL, "kmer.count", kmer = "TGA", strand = 1, extend = FALSE, edits = l$ed, anchor = "left"),
        "shuffles without a seed"
    )
    expect_warning(gvtrack.create("eb_f", fn$f, edits = l$ed, anchor = "left"), "shuffles without a seed")
    suppressWarnings(eb_create(l$ed, fn$f))

    # the seed is drawn when the virtual track is created, one per virtual track, and the bases
    # at each query
    shuffles <- l$ed$op == "shuffle"
    seed_of <- function(name) unique(.gvtrack.get(name)$edits$seed[shuffles])
    seeds <- vapply(c("eb_TGA", "eb_ACG", "eb_f"), seed_of, numeric(1))
    expect_true(all(seeds >= 0))
    expect_equal(length(unique(seeds)), 3)

    chrom <- l$lib$chrom[l$ed$row]
    got <- eb_extract(l$lib)
    for (name in c("eb_TGA", "eb_ACG")) {
        pieces <- eb_row_pieces(l$lib, l$ed, eb_bases(l$ed, chrom, seed = seeds[[name]]))
        expect_equal(got$kmers[, match(sub("eb_", "", name), EB_KMERS)], eb_kmer_counts(pieces)[, match(sub("eb_", "", name), EB_KMERS)])
    }
    bases <- eb_bases(l$ed, chrom, seed = seeds[["eb_f"]])
    reference <- gseq.extract(data.frame(chrom = chrom, start = l$ed$start, end = l$ed$end)[shuffles, ])
    expect_true(all(mapply(eb_same_2mers, bases[shuffles], reference)))
    expect_true(any(bases[shuffles] != eb_upper(reference)))
    expect_equal(got$f, eb_value(eb_row_pieces(l$lib, l$ed, bases)))

    # a second query reads the same bases
    again <- eb_extract(l$lib)
    expect_equal(again, got)
})
