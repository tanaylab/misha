# edits = with a row table: a library of edited versions, one per iterator row.
#
# 'row' is the number of a row of the query's iterator, counted from 1 as gextract's intervalID
# is: the values of row r are those with intervalID == r.

restore_groot_on_exit()

EDITS_REPEATS <- 5

# Peaks out of genome order and on two chromosomes, so that the scan sorts the rows and a forked
# scan gives the chromosomes to different processes
edits_peaks <- function() {
    data.frame(chrom = c("chr2", "chr1", "chr1", "chr2"), start = c(5200, 3000, 1000, 9000), end = c(5400, 3200, 1260, 9100))
}

# A library of EDITS_REPEATS rows per peak and a row table: per peak, a shuffle, a shuffle and an
# implant, an implant with (unless anchor_free) an insertion and a deletion, an implant alone, and
# a row without edits
edits_library <- function(anchor_free = FALSE) {
    withr::local_seed(EDITS_SEED)
    peaks <- edits_peaks()
    lib <- peaks[rep(seq_len(nrow(peaks)), each = EDITS_REPEATS), ]
    rownames(lib) <- NULL
    kind <- (seq_len(nrow(lib)) - 1) %% EDITS_REPEATS
    bases <- function(n, width) vapply(seq_len(n), function(i) paste(sample(c("A", "C", "G", "T"), width, replace = TRUE), collapse = ""), "")
    implant <- function(rows, lo, width) {
        edits_table(lib$start[rows] + lo, lib$start[rows] + lo + width, "seq", bases(length(rows), width), row = rows)
    }
    shuffled <- which(kind <= 1)
    two <- which(kind == 1)
    three <- which(kind == 2)
    one <- which(kind == 3)
    parts <- list(
        edits_table(lib$start[shuffled] + 10, lib$start[shuffled] + 50, "shuffle", row = shuffled, k = 2, seed = EDITS_SEED),
        implant(two, 60, 8),
        implant(three, 20 + (three - 1) %% 7, 12),
        implant(one, 5, 30)
    )
    if (!anchor_free) {
        parts <- c(parts, list(
            edits_table(lib$start[three] + 50, lib$start[three] + 50, "seq", bases(length(three), 7), row = three),
            edits_table(lib$start[three] + 70, lib$start[three] + 79, "seq", "", row = three)
        ))
    }
    list(lib = lib, edits = do.call(rbind, parts))
}

edits_create_family <- function(name, family, ...) {
    if (family == "pwm") {
        gvtrack.create(name, NULL, "pwm", pssm = edits_test_pssm(), bidirect = TRUE, extend = TRUE, prior = 0.01, ...)
        gvtrack.iterator(name, sshift = -7, eshift = 4)
    } else if (family == "kmer.count") {
        gvtrack.create(name, NULL, "kmer.count", kmer = "AC", extend = TRUE, strand = 0, ...)
    } else if (family == "masked.count") {
        gvtrack.create(name, NULL, "masked.count", ...)
    } else if (family == "potts") {
        gvtrack.create(name, NULL, "potts", params = c(edits_test_potts(), list(bidirect = FALSE, strand = -1)), ...)
    } else if (family == "pwm.edit_distance") {
        gvtrack.create(name, NULL, "pwm.edit_distance", pssm = edits_test_pssm(), score.thresh = -3, max_indels = 1, ...)
    } else {
        stop(family)
    }
}

EDITS_FAMILIES <- c("pwm", "kmer.count", "masked.count", "potts", "pwm.edit_distance")

# The literal edits of row r as a chrom table, NULL when it has none
edits_chrom_table <- function(literal, r) {
    sub <- literal[literal$row == r, ]
    if (!nrow(sub)) {
        return(NULL)
    }
    data.frame(chrom = sub$chrom, start = sub$start, end = sub$end, op = "seq", seq = sub$seq, stringsAsFactors = FALSE)
}

# Per row of the library, the value of a virtual track that has the row's edits as a chrom table
edits_per_row_expected <- function(lib, literal, family, anchor, filter = NULL) {
    vapply(seq_len(nrow(lib)), function(r) {
        one <- lib[r, ]
        table <- edits_chrom_table(literal, r)
        if (is.null(table)) {
            edits_create_family("c", family)
        } else {
            edits_create_family("c", family, edits = table, anchor = anchor)
        }
        if (!is.null(filter)) {
            gvtrack.filter("c", filter)
        }
        value <- gextract("c", intervals = one, iterator = one)$c
        gvtrack.rm("c")
        value
    }, numeric(1))
}

for (anchor in list("center", "left", NULL)) {
    for (family in EDITS_FAMILIES) {
        test_that(sprintf("a library equals, row by row, a chrom table with the row's edits (%s, anchor %s)", family, format(anchor)), {
            seqs <- local_edits_genome()
            l <- edits_library(anchor_free = is.null(anchor))
            lib <- l$lib
            n <- nrow(lib)
            # the bases the row table writes, with the shuffles as it draws them
            literal <- .gvtrack_edits_literal_rows(l$edits, lib, anchor, "v")
            expect_setequal(literal$row, which((seq_len(n) - 1) %% EDITS_REPEATS != EDITS_REPEATS - 1))
            withr::local_options(list(gmultitasking = FALSE))
            want <- edits_per_row_expected(lib, literal, family, anchor)

            edits_create_family("v", family, edits = l$edits, anchor = anchor)
            edits_create_family("p", family)
            got <- list()
            got[["one process"]] <- gextract("v", intervals = lib, iterator = lib)
            forked <- list(gmultitasking = TRUE, gmax.processes = 4, gmin.scope4process = 0)
            got[["forked"]] <- withr::with_options(forked, gextract("v", intervals = lib, iterator = lib))
            got[["forked by tracks"]] <- withr::with_options(
                c(forked, list(gmultitasking.strategy = "tracks")),
                gextract("v", "p", intervals = lib, iterator = lib)
            )
            # an equal frame that is not the iterator object, with other names for the chromosomes
            other <- transform(lib, chrom = sub("^chr", "", chrom), note = "x")
            got[["equal frame"]] <- gextract("v", intervals = other, iterator = lib)
            got[["expression"]] <- gextract("v * 1", intervals = lib, iterator = lib, colnames = "v")
            for (key in names(got)) {
                df <- got[[key]]
                expect_identical(edits_by_row(df, "v", n), want, info = key)
                expect_equal(as.character(df$chrom), lib$chrom[df$intervalID], info = key)
                expect_equal(df$start, lib$start[df$intervalID], info = key)
                expect_equal(df$end, lib$end[df$intervalID], info = key)
            }

            # the library differs from the reference on edited rows
            plain <- edits_by_row(gextract("p", intervals = lib, iterator = lib), "p", n)
            edited <- seq_len(n) %in% literal$row
            expect_identical(want[!edited], plain[!edited])
            if (family != "masked.count") { # an edit that keeps the length keeps the mask
                expect_true(any(want[edited] != plain[edited]))
            }
        })
    }
}

for (family in EDITS_FAMILIES) {
    test_that(sprintf("rows without edits read the reference (%s)", family), {
        seqs <- local_edits_genome()
        l <- edits_library()
        lib <- l$lib
        n <- nrow(lib)
        ed <- l$edits[(l$edits$row - 1) %% EDITS_REPEATS == 2, ] # one row of each peak
        edits_create_family("v", family, edits = ed)
        edits_create_family("p", family)
        for (mt in c(FALSE, TRUE)) {
            res <- withr::with_options(
                list(gmultitasking = mt, gmax.processes = 4, gmin.scope4process = 0),
                gextract("v", "p", intervals = lib, iterator = lib)
            )
            v <- edits_by_row(res, "v", n)
            p <- edits_by_row(res, "p", n)
            plain <- (seq_len(n) - 1) %% EDITS_REPEATS != 2
            expect_identical(v[plain], p[plain])
            if (family != "pwm.edit_distance") { # the best site of a peak is rarely in the edit
                expect_true(any(v[!plain] != p[!plain]))
            }
        }
    })
}

test_that("under a filter each unmasked part of a row reads that row's edits", {
    seqs <- local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    l <- edits_library()
    lib <- l$lib
    literal <- .gvtrack_edits_literal_rows(l$edits, lib, "center", "v")
    mask <- data.frame(chrom = c("chr1", "chr1", "chr2"), start = c(1030, 3100, 5290), end = c(1050, 3110, 5300))
    for (family in c("pwm", "kmer.count", "potts")) {
        want <- edits_per_row_expected(lib, literal, family, "center", filter = mask)
        edits_create_family("v", family, edits = l$edits)
        gvtrack.filter("v", mask)
        for (expr in c("v", "v * 1")) {
            res <- gextract(expr, intervals = lib, iterator = lib, colnames = "v")
            expect_identical(edits_by_row(res, "v", nrow(lib)), want, info = paste(family, expr))
        }
        gvtrack.rm("v")
    }
})

test_that("a library is written to a file as it is returned", {
    seqs <- local_edits_genome()
    l <- edits_library()
    edits_create_family("v", "kmer.count", edits = l$edits)
    want <- gextract("v", intervals = l$lib, iterator = l$lib)
    path <- withr::local_tempfile(fileext = ".tsv")
    gextract("v", intervals = l$lib, iterator = l$lib, file = path)
    got <- read.delim(path)
    expect_equal(got$v, want$v)
    expect_false(exists("GVTRACK_ROW_EDITS", envir = .misha, inherits = FALSE))
})

test_that("a row table is refused when the intervals are not the iterator", {
    seqs <- local_edits_genome()
    l <- edits_library()
    lib <- l$lib
    edits_create_family("v", "kmer.count", edits = l$edits)
    named <- "Virtual track v"
    expect_error(gextract("v", intervals = lib, iterator = 32), named) # a bin-size iterator
    expect_error(gextract("v", intervals = lib), named) # no iterator
    expect_error(gextract("v", intervals = lib[1:7, ], iterator = lib[1:7, ]), "Virtual track v: .*row \\d+, but the iterator has 7 rows") # a row past the iterator
    # intervals that are not the iterator: they cut and merge its rows
    expect_error(gextract("v", intervals = gintervals.all(), iterator = lib), named)
    expect_error(gextract("v", intervals = lib[rev(seq_len(nrow(lib))), ], iterator = lib), named)
    expect_error(gextract("v", intervals = transform(lib, end = end - 1), iterator = lib), named)
    expect_error(gextract("v * 1", intervals = gintervals.all(), iterator = lib), named)
    expect_false(exists("GVTRACK_ROW_EDITS", envir = .misha, inherits = FALSE))
    # the name of an intervals set is not the rows themselves
    expect_error(gextract("v", intervals = lib, iterator = "no_such_set"), named)
})

test_that("a row table is refused by the functions that merge their scope or store the result", {
    seqs <- local_edits_genome()
    l <- edits_library()
    lib <- l$lib
    edits_create_family("v", "kmer.count", edits = l$edits)
    named <- "Virtual track v: its edits address rows of the iterator"
    breaks <- c(-1e9, 0, 1e9)
    calls <- list(
        gsummary = function() gsummary("v", intervals = lib, iterator = lib),
        gquantiles = function() gquantiles("v", 0.5, intervals = lib, iterator = lib),
        gdist = function() gdist("v", breaks, intervals = lib, iterator = lib),
        gscreen = function() gscreen("v > 0", intervals = lib, iterator = lib),
        gintervals.summary = function() gintervals.summary("v", lib, iterator = lib),
        gintervals.quantiles = function() gintervals.quantiles("v", 0.5, intervals = lib, iterator = lib),
        gbins.summary = function() gbins.summary("v", breaks, expr = "v", intervals = lib, iterator = lib),
        gbins.quantiles = function() gbins.quantiles("v", breaks, expr = "v", percentiles = 0.5, intervals = lib, iterator = lib),
        gcor = function() gcor("v", "v", intervals = lib, iterator = lib),
        gsample = function() gsample("v", 3, intervals = lib, iterator = lib),
        glookup = function() glookup(c(1, 2), "v", breaks, intervals = lib, iterator = lib),
        gpartition = function() gpartition("v", breaks, intervals = lib, iterator = lib),
        gextract.windows = function() gextract.windows(data.frame(chrom = "chr1", start = 1000, end = 1100), tracks = "v", width = 100, binsize = 50, sequence = FALSE),
        giterator.intervals = function() giterator.intervals("v", intervals = lib, iterator = lib)
    )
    for (what in names(calls)) {
        expect_error(calls[[what]](), named, info = what)
    }
})

test_that("gtrack.create refuses a row table and leaves no track", {
    skip_if_no_test_db()
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    lib <- data.frame(chrom = "chr1", start = c(1000, 1000, 3000), end = c(1200, 1200, 3200))
    ed <- edits_table(c(1010, 1020), c(1014, 1024), "seq", "ACGT", row = 1:2)
    gvtrack.create("v", NULL, "kmer.count", kmer = "AC", edits = ed)
    named <- "Virtual track v: its edits address rows of the iterator"
    track <- "test.vt_edits_rows_refused"
    expect_error(gtrack.create(track, "", "v", iterator = lib), named)
    expect_false(gtrack.exists(track))
    expect_error(gtrack.create(track, "", "v", iterator = 50), named)
    expect_false(gtrack.exists(track))
    expect_error(gtrack.create_sparse(track, "", lib[c(1, 3), ], c(1, 2)), NA)
    gtrack.rm(track, force = TRUE)
    # the same virtual track in gextract
    res <- gextract("v", intervals = lib, iterator = lib)
    expect_equal(nrow(res), 3)
})

test_that("overlapping edits of a row are refused at the query", {
    seqs <- local_edits_genome()
    l <- edits_library()
    ed <- rbind(edits_table(5210, 5218, "seq", "ACGTACGT", row = 1), edits_table(5214, 5216, "seq", "TT", row = 1))
    edits_create_family("v", "kmer.count", edits = ed)
    expect_error(gextract("v", intervals = l$lib, iterator = l$lib), "Virtual track v: edits of row 1 overlap")
    # the same spans in two rows do not overlap
    ed$row <- 1:2
    edits_create_family("w", "kmer.count", edits = ed)
    expect_equal(nrow(gextract("w", intervals = l$lib, iterator = l$lib)), nrow(l$lib))
})

test_that("several tables in one query", {
    # virtual tracks with different row tables, a chrom table and none, in one scan, each equal
    # to itself alone
    seqs <- local_edits_genome()
    l <- edits_library()
    lib <- l$lib
    kind <- (l$edits$row - 1) %% EDITS_REPEATS
    tables <- list(
        p = NULL, a = l$edits[kind <= 1, ], b = l$edits[kind >= 2, ],
        c = edits_table(c(1040, 3040, 5250, 9040), c(1052, 3052, 5262, 9052), "seq", "ACACACACACAC", chrom = c("chr1", "chr1", "chr2", "chr2"))
    )
    names <- character(0)
    for (prefix in c("k", "m")) {
        for (suffix in names(tables)) {
            name <- paste0(prefix, suffix)
            family <- if (prefix == "k") "kmer.count" else "potts"
            if (is.null(tables[[suffix]])) {
                edits_create_family(name, family)
            } else {
                edits_create_family(name, family, edits = tables[[suffix]])
            }
            names <- c(names, name)
        }
    }
    for (mt in c(FALSE, TRUE)) {
        withr::with_options(list(gmultitasking = mt, gmax.processes = 4, gmin.scope4process = 0), {
            together <- gextract(names, intervals = lib, iterator = lib)
            for (name in names) {
                alone <- gextract(name, intervals = lib, iterator = lib)
                expect_identical(together[[name]], alone[[name]], info = name)
            }
        })
    }
    for (prefix in c("k", "m")) {
        values <- lapply(names(tables), function(s) together[[paste0(prefix, s)]])
        expect_equal(length(unique(values)), 4)
    }
})

test_that("a library without repeated rows", {
    seqs <- local_edits_genome()
    withr::local_options(list(gmultitasking = FALSE))
    lib <- edits_peaks()
    ed <- edits_table(lib$start[c(1, 3)] + 40, lib$start[c(1, 3)] + 52, "seq", c("ACGTACGTACGT", "GGGGGGCCCCCC"), row = c(1, 3))
    literal <- .gvtrack_edits_literal_rows(ed, lib, "center", "v")
    want <- edits_per_row_expected(lib, literal, "kmer.count", "center")
    edits_create_family("v", "kmer.count", edits = ed)
    got <- edits_by_row(gextract("v", intervals = lib, iterator = lib), "v", nrow(lib))
    expect_identical(got, want)
})

test_that("a library on the test database, with many rows", {
    skip_if_no_test_db()
    # rows on several chromosomes of a per-chromosome database, forked
    gvtrack.clear()
    withr::defer(gvtrack.clear())
    withr::local_seed(EDITS_SEED)
    chroms <- c("chr1", "chr2", "chrX", "chr7")
    peaks <- data.frame(chrom = sample(chroms, 40, replace = TRUE), start = 1e6 + sample(0:20000, 40) * 10)
    peaks$end <- peaks$start + 200
    lib <- peaks[rep(seq_len(40), each = 10), ]
    rownames(lib) <- NULL
    n <- nrow(lib)
    rows <- which(seq_len(n) %% 10 != 0)
    ed <- rbind(
        edits_table(lib$start[rows] + 50, lib$start[rows] + 90, "shuffle", row = rows, k = 2, seed = EDITS_SEED),
        edits_table(lib$start[rows] + 120, lib$start[rows] + 120, "seq", "ACACAC", row = rows)
    )
    gvtrack.create("v", NULL, "kmer.count", kmer = "AC", strand = 1, extend = FALSE, edits = ed, anchor = "left")
    gvtrack.create("p", NULL, "kmer.count", kmer = "AC", strand = 1, extend = FALSE)
    one <- withr::with_options(list(gmultitasking = FALSE), gextract("v", "p", intervals = lib, iterator = lib))
    forked <- withr::with_options(
        list(gmultitasking = TRUE, gmax.processes = 4, gmin.scope4process = 0),
        gextract("v", "p", intervals = lib, iterator = lib)
    )
    expect_identical(forked, one)
    v <- edits_by_row(one, "v", n)
    p <- edits_by_row(one, "p", n)
    expect_identical(v[-rows], p[-rows])
    # each row against its piece written by hand: the shuffle, the insertion, and the window's
    # start kept in place
    literal <- .gvtrack_edits_literal_rows(gvtrack.info("v")$edits, lib, "left", "v")
    check <- c(1, 2, 11, 57, 133, 399)
    for (r in check) {
        ref <- gseq.extract(lib[r, ])
        lit <- transform(literal[literal$row == r, ], start = start - lib$start[r], end = end - lib$start[r])
        piece <- edits_window_by_hand(ref, 0, 200, lit, "left")
        expect_equal(v[r], gseq.kmer(piece, "AC", strand = 1), info = r)
    }
    expect_true(any(v[rows] != p[rows]))
})
