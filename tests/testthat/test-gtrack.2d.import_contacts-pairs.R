# gtrack.2d.import_contacts reading .pairs files (4DN pairs format), plain, gzipped or bgzipped.
#
# A .pairs line is a contact of value 1 at (pos1 - 1, pos2 - 1), so every import here is compared, file for
# file, with the import of the same lines written as 1 bp intervals [pos - 1, pos) of value 1 in
# "intervals-value" format: the track files must be byte-identical. A plain or bgzipped file is read in parts
# (.GPAIRS_PART_SIZE); small parts put part boundaries inside lines and BGZF blocks. With fends the reads are
# assigned to fragment ends, and the import is compared with that of the fend1, fend2, count lines of a
# brute-force assignment.

ensure_valid_groot()

pairs_chroms <- c(chr1 = 1e6, chr2 = 8e5, chr3 = 5e5)

pairtools_columns <- "readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type mapq1 mapq2"

bgzf_eof <- as.raw(c(
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
    0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00
))

# A database of its own for the calling test, with gmax.processes = 4. Returns a directory for the input files.
local_pairs_db <- function(env = parent.frame()) {
    local_db_state(env)
    dir <- withr::local_tempdir(.local_envir = env)
    db <- file.path(dir, "pairs_db")
    create_test_db(db, chrom_sizes = data.frame(chrom = names(pairs_chroms), size = pairs_chroms))
    suppressMessages(gdb.init(db))
    withr::local_options(list(gmax.processes = 4), .local_envir = env)
    dir
}

# The bytes of data as bgzip writes them: deflate blocks of at most `block` bytes, each a gzip member with a BC
# subfield giving its size, then the BGZF end-of-file block. The deflate data, CRC32 and length of a block are
# those of the gzip member that gzfile() writes, whose header has no optional field.
bgzf_bytes <- function(data, block = 4096) {
    tmp <- tempfile()
    on.exit(unlink(tmp))
    blocks <- lapply(seq(1, length(data), by = block), function(start) {
        con <- gzfile(tmp, "wb")
        writeBin(data[start:min(start + block - 1, length(data))], con)
        close(con)
        gz <- readBin(tmp, "raw", file.size(tmp))
        n <- length(gz)
        stopifnot(gz[4] == as.raw(0))
        bsize <- n - 18 + 25 # the block size - 1: a header of 18 bytes, the deflate data and a trailer of 8
        c(
            as.raw(c(0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00)),
            as.raw(c(bsize %% 256, bsize %/% 256)), gz[11:n]
        )
    })
    c(unlist(blocks), bgzf_eof)
}

# Random read pairs on pairs_chroms, with repeated position pairs, a few on a chromosome the database does not
# have, and a few with an unmapped side (chromosome "!", position 0, as pairtools writes them)
pairs_random <- function(n, unmapped_every = 97, unknown_frac = 0.01) {
    d <- withr::with_seed(60427, {
        chroms <- c(names(pairs_chroms), "chrUn_1")
        sizes <- c(pairs_chroms, chrUn_1 = 1000)
        p <- c((1 - unknown_frac) * c(0.4, 0.3, 0.3), unknown_frac)
        chrom1 <- sample(chroms, n, replace = TRUE, prob = p)
        chrom2 <- sample(chroms, n, replace = TRUE, prob = p)
        pos1 <- as.integer(floor(runif(n) * sizes[chrom1])) + 1L
        pos2 <- as.integer(floor(runif(n) * sizes[chrom2])) + 1L
        dup <- sample.int(n, n %/% 5, replace = TRUE)
        h <- length(dup) %/% 2
        to <- dup[seq_len(h)]
        from <- dup[h + seq_len(h)]
        chrom1[to] <- chrom1[from]
        pos1[to] <- pos1[from]
        chrom2[to] <- chrom2[from]
        pos2[to] <- pos2[from]
        data.frame(
            readID = paste0("r", seq_len(n) - 1L), chrom1 = chrom1, pos1 = pos1, chrom2 = chrom2, pos2 = pos2,
            strand1 = sample(c("+", "-"), n, replace = TRUE), strand2 = sample(c("+", "-"), n, replace = TRUE),
            pair_type = "UU", mapq1 = sample.int(61, n, replace = TRUE) - 1L, mapq2 = sample.int(61, n, replace = TRUE) - 1L
        )
    })
    if (unmapped_every) {
        u <- seq(1, n, by = unmapped_every)
        d$chrom2[u] <- "!"
        d$pos2[u] <- 0L
        d$strand2[u] <- "-"
        d$pair_type[u] <- "NU"
        d$mapq2[u] <- 0L
    }
    d
}

# Eight lines with the default arguments
pairs_header <- function(columns = pairtools_columns, chromsizes = pairs_chroms, extra_header = "") {
    paste0(
        "## pairs format v1.0.0\n#sorted: none\n#shape: upper triangle\n#genome_assembly: test\n",
        paste0("#chromsize: ", names(chromsizes), " ", as.integer(chromsizes), "\n", collapse = ""),
        extra_header,
        if (is.null(columns)) "" else paste0("#columns: ", columns, "\n")
    )
}

pairs_text <- function(d, columns = pairtools_columns, chromsizes = pairs_chroms, extra_header = "") {
    lines <- if (nrow(d)) paste0(do.call(paste, c(unname(as.list(d)), sep = "\t")), "\n", collapse = "") else ""
    paste0(pairs_header(columns, chromsizes, extra_header), lines)
}

pairs_write <- function(path, text, how = "plain", block = 1500) {
    data <- charToRaw(text)
    if (how == "plain") {
        writeBin(data, path)
    } else if (how == "gzip") {
        con <- gzfile(path, "wb")
        writeBin(data, con)
        close(con)
    } else {
        writeBin(bgzf_bytes(data, block), path)
    }
    path
}

# The "intervals-value" file of the same contacts: a 1 bp interval [pos - 1, pos) of value 1 per side
pairs_write_intervals <- function(path, d, min_mapq = 0) {
    e <- d[d$chrom1 != "!" & d$chrom2 != "!", ]
    if (min_mapq) {
        e <- e[e$mapq1 >= min_mapq & e$mapq2 >= min_mapq, ]
    }
    write.table(
        data.frame(
            chrom1 = e$chrom1, start1 = e$pos1 - 1L, end1 = e$pos1,
            chrom2 = e$chrom2, start2 = e$pos2 - 1L, end2 = e$pos2, count = rep(1L, nrow(e))
        ),
        path,
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    path
}

pairs_track_md5 <- function(track) {
    files <- list.files(.track_dir(track), full.names = TRUE)
    setNames(unname(tools::md5sum(files)), basename(files))
}

# Imports files into a track and returns the md5 of its files, and the warnings and messages
pairs_import <- function(files, ...) {
    track <- "pairs_tmp"
    if (gtrack.exists(track)) {
        gtrack.rm(track, force = TRUE)
    }
    warnings <- character(0)
    messages <- character(0)
    withCallingHandlers(
        gtrack.2d.import_contacts(track, "test", files, ...),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        message = function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    md5 <- pairs_track_md5(track)
    gtrack.rm(track, force = TRUE)
    list(md5 = md5, warnings = warnings, messages = messages)
}

pairs_md5 <- function(files, ...) pairs_import(files, ...)$md5

with_part_size <- function(part_size, code) {
    with_mocked_bindings(code, .GPAIRS_PART_SIZE = part_size, .package = "misha")
}

# An import that fails leaves no track and misha's lifetime counters (src/rdbutils.h, C6) at zero
expect_pairs_error <- function(files, regexp, ...) {
    expect_error(gtrack.2d.import_contacts("pairs_bad", "test", files, ...), regexp)
    expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    expect_false(gtrack.exists("pairs_bad"))
}

for (how in c("plain", "gzip", "bgzf")) {
    for (min_mapq in c(0, 30)) {
        test_that(sprintf("a %s .pairs file gives the track of the same lines as intervals (min.mapq = %d)", how, min_mapq), {
            dir <- local_pairs_db()
            d <- pairs_random(4000)
            ref <- pairs_md5(pairs_write_intervals(file.path(dir, "c.tsv"), d, min_mapq))
            expect_gt(length(ref), 0)
            pairs <- pairs_write(file.path(dir, sprintf("c.%s.pairs", how)), pairs_text(d), how)
            for (mt in c(FALSE, TRUE)) {
                for (part in c(2^25, 5000, 333)) {
                    got <- withr::with_options(
                        list(gmultitasking = mt),
                        with_part_size(part, pairs_md5(pairs, min.mapq = min_mapq))
                    )
                    expect_identical(got, ref, info = sprintf("gmultitasking = %s, part size %d", mt, part))
                }
            }
        })
    }
}

# The track is the same either way, so only the kids' CPU time shows that the parts of one file were read in
# parallel. The contacts are all on one chromosome pair, which stage 3 writes in this process, and stage 2 does
# not split: only stage 1 can fork, and with one part it does not.
for (how in c("plain", "bgzf")) {
    test_that(sprintf("the parts of one %s .pairs file are read by several processes", how), {
        dir <- local_pairs_db()
        d <- pairs_random(60000, unmapped_every = 0, unknown_frac = 0)
        d$chrom1 <- "chr1"
        d$chrom2 <- "chr1"
        pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d), how, block = 60000)
        ref <- withr::with_options(list(gmultitasking = FALSE), pairs_md5(pairs))
        for (part in c(2^25, 100000)) {
            # the import alone: gtrack.rm forks
            t0 <- proc.time()
            withr::with_options(
                list(gmultitasking = TRUE),
                with_part_size(part, gtrack.2d.import_contacts("pairs_kids", "test", pairs))
            )
            dt <- proc.time() - t0
            expect_identical(pairs_track_md5("pairs_kids"), ref)
            gtrack.rm("pairs_kids", force = TRUE)
            kids_cpu <- dt[["user.child"]] + dt[["sys.child"]]
            if (part == 2^25) {
                expect_equal(kids_cpu, 0)
            } else {
                expect_gt(kids_cpu, 0)
            }
        }
    })
}

# Parts of a few bytes: most hold no newline, or no block start, and lines cross them
for (how in c("plain", "bgzf")) {
    test_that(sprintf("every line of a %s .pairs file is read once whatever the parts", how), {
        dir <- local_pairs_db()
        d <- pairs_random(300)
        ref <- pairs_md5(pairs_write_intervals(file.path(dir, "c.tsv"), d))
        pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d), how, block = 200)
        withr::local_options(list(gmultitasking = FALSE))
        for (part in c(1, 2, 7, 64, 199, 1001)) {
            expect_identical(with_part_size(part, pairs_md5(pairs)), ref, info = sprintf("part size %d", part))
        }
    })
}

test_that("a .pairs file with CRLF line ends and no final newline is read", {
    dir <- local_pairs_db()
    d <- pairs_random(500)
    ref <- pairs_md5(pairs_write_intervals(file.path(dir, "c.tsv"), d))
    text <- gsub("\n", "\r\n", sub("\n$", "", pairs_text(d)), fixed = TRUE)
    pairs <- pairs_write(file.path(dir, "c.pairs"), text)
    for (part in c(2^25, 100)) {
        expect_identical(with_part_size(part, pairs_md5(pairs)), ref, info = sprintf("part size %d", part))
    }
})

test_that("several .pairs files and an intervals-value file are read in order", {
    dir <- local_pairs_db()
    d <- pairs_random(3000)
    ref <- pairs_md5(pairs_write_intervals(file.path(dir, "c.tsv"), d))
    files <- c(
        pairs_write(file.path(dir, "a.pairs.gz"), pairs_text(d[1:1000, ]), "bgzf"),
        pairs_write_intervals(file.path(dir, "b.tsv"), d[1001:2000, ]),
        pairs_write(file.path(dir, "c.pairs.gz"), pairs_text(d[2001:3000, ]), "gzip")
    )
    for (mt in c(FALSE, TRUE)) {
        got <- withr::with_options(list(gmultitasking = mt), with_part_size(2000, pairs_md5(files)))
        expect_identical(got, ref, info = sprintf("gmultitasking = %s", mt))
    }
})

test_that("the columns of a .pairs file are found by the names of its #columns line", {
    dir <- local_pairs_db()
    d <- pairs_random(1000)
    ref <- pairs_md5(pairs_write_intervals(file.path(dir, "c.tsv"), d))

    # the specification's chr1 and chr2
    spec <- pairs_write(file.path(dir, "spec.pairs"), pairs_text(d, columns = gsub("chrom", "chr", pairtools_columns)))
    expect_identical(pairs_md5(spec), ref)

    # no #columns line: columns 2 - 5
    no_columns <- pairs_write(file.path(dir, "none.pairs"), pairs_text(d, columns = NULL))
    expect_identical(pairs_md5(no_columns), ref)

    order <- c("mapq2", "pos2", "readID", "chrom2", "mapq1", "chrom1", "pos1", "strand1", "strand2", "pair_type")
    shuffled <- pairs_write(file.path(dir, "shuffled.pairs"), pairs_text(d[, order], columns = paste(order, collapse = " ")))
    expect_identical(pairs_md5(shuffled), ref)
    ref30 <- pairs_md5(pairs_write_intervals(file.path(dir, "c30.tsv"), d, 30))
    expect_identical(pairs_md5(shuffled, min.mapq = 30), ref30)
})

test_that("min.mapq needs .pairs files with mapq1 and mapq2 columns", {
    dir <- local_pairs_db()
    d <- pairs_random(100)
    tsv <- pairs_write_intervals(file.path(dir, "c.tsv"), d)
    seven <- "readID chrom1 pos1 chrom2 pos2 strand1 strand2"
    no_mapq <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d[, 1:7], columns = seven))
    expect_pairs_error(no_mapq, "no mapq1 and mapq2 columns", min.mapq = 30)
    expect_pairs_error(tsv, "not a .pairs file", min.mapq = 1)
    fends <- file.path(dir, "fends.tsv")
    writeLines(c("fend\tchr\tcoord", "1\tchr1\t100"), fends)
    expect_pairs_error(tsv, "not a .pairs file", fends = fends, min.mapq = 30)
    for (bad in list(-1, 1.5, "30", TRUE, Inf, NaN, NA, NA_integer_, c(1, 2), NULL)) {
        expect_pairs_error(no_mapq, "min.mapq", min.mapq = bad)
    }
    # 0 needs no mapq columns
    expect_identical(pairs_md5(no_mapq), pairs_md5(tsv))
    expect_identical(pairs_md5(no_mapq, min.mapq = 0L), pairs_md5(tsv))
})

test_that("a .pairs import that leaves no contact fails", {
    dir <- local_pairs_db()
    d <- pairs_random(100, unmapped_every = 0)
    d$mapq1 <- 10L
    pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d))
    expect_pairs_error(pairs, "MAPQ of at least 30", min.mapq = 30)
    header_only <- pairs_write(file.path(dir, "h.pairs"), pairs_text(d[0, ]))
    expect_pairs_error(header_only, "No contacts were read")
})

# A database with restriction sites GATC and the fragment ends file that gdb.install_redb writes for it: fragments of
# 4 bp to 13 kb, a chromosome without a site, and 7 kb after the last site of chr1. With `gap`, fragment 20 is not in
# the file, as a fragment of 10 Mb or more is not.
local_fends_db <- function(gap = TRUE, env = parent.frame()) {
    local_db_state(env)
    dir <- withr::local_tempdir(.local_envir = env)
    seqs <- withr::with_seed(60427, {
        spacers <- function(lens) {
            paste0(vapply(lens, function(n) paste(sample(c("A", "C", "T"), n, TRUE), collapse = ""), ""), collapse = "GATC")
        }
        list(
            chr1 = spacers(c(30, 0, 13000, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 0, 0, 0, sample(300, 60, TRUE), 9000, 7000)),
            chr2 = spacers(c(5000, sample(40, 100, TRUE), 6000, 3)),
            chr3 = spacers(8000)
        )
    })
    fasta <- file.path(dir, "genome.fa")
    writeLines(paste0(">", names(seqs), "\n", seqs), fasta)
    root <- file.path(dir, "db")
    suppressMessages(gdb.create(root, fasta, format = "indexed"))
    suppressMessages(gdb.init(root))
    withr::local_options(list(gmax.processes = 4), .local_envir = env)
    suppressMessages(gdb.install_redb(root, "GATC"))
    fends <- file.path(root, "seq", "redb", "GATC.fends")
    if (gap) {
        lines <- readLines(fends)
        writeLines(lines[!grepl("^4[01]\t", lines)], fends)
    }
    list(dir = dir, fends = fends, sizes = nchar(unlist(seqs)))
}

# Random read pairs, most reads near a fragment end
fends_random_pairs <- function(db, n) {
    ends <- read.delim(db$fends)
    side <- function() {
        chrom <- sample(names(db$sizes), n, TRUE)
        pos <- floor(runif(n) * db$sizes[chrom]) + 1
        near <- which(runif(n) < 0.7)
        e <- sample.int(nrow(ends), length(near), TRUE)
        chrom[near] <- paste0("chr", ends$chr[e])
        pos[near] <- ends$coord[e] + sample(-45:45, length(near), TRUE)
        list(chrom = chrom, pos = as.integer(pmin(pmax(pos, 1), db$sizes[chrom])), strand = sample(c("+", "-"), n, TRUE))
    }
    withr::with_seed(60427, {
        s1 <- side()
        s2 <- side()
        data.frame(
            readID = paste0("r", seq_len(n)), chrom1 = s1$chrom, pos1 = s1$pos, chrom2 = s2$chrom, pos2 = s2$pos,
            strand1 = s1$strand, strand2 = s2$strand, pair_type = "UU",
            mapq1 = sample.int(61, n, TRUE) - 1L, mapq2 = sample.int(61, n, TRUE) - 1L
        )
    })
}

# The fend of each read by the rule of the help page, over all the fragments of its chromosome; NA if it has none
assign_fends <- function(fends, chrom, pos, strand) {
    ends <- read.delim(fends)
    frags <- merge(
        with(ends[ends$fend %% 2 == 0, ], data.frame(id = fend / 2, chrom = paste0("chr", chr), start = coord)),
        with(ends[ends$fend %% 2 == 1, ], data.frame(id = (fend - 1) / 2, end = coord + 1))
    )
    frags <- frags[frags$end - frags$start >= 15, ]
    points <- rbind(
        data.frame(id = frags$id, chrom = frags$chrom, bin = (frags$start + 10) %/% 10),
        data.frame(id = frags$id, chrom = frags$chrom, bin = (frags$end - 10) %/% 10)
    )
    points <- points[order(-points$bin), ] # of two equally near, which.min takes the higher
    points <- split(points, points$chrom)
    vapply(seq_along(pos), function(i) {
        p <- points[[chrom[i]]]
        if (is.null(p)) {
            return(NA_real_)
        }
        dist <- abs(p$bin - trunc((pos[i] + if (strand[i] == "+") 20 else -19) / 10))
        j <- which.min(dist)
        if (dist[j] < 500) 2 * p$id[j] + (strand[i] == "+") else NA_real_
    }, 0)
}

# Writes the contacts between the fends of the pairs as a fend1, fend2, count file
fends_write_adj <- function(path, fends, d) {
    fend1 <- assign_fends(fends, d$chrom1, d$pos1, d$strand1)
    fend2 <- assign_fends(fends, d$chrom2, d$pos2, d$strand2)
    unassigned <- is.na(fend1) | is.na(fend2)
    same <- !unassigned & fend1 %/% 2 == fend2 %/% 2
    keep <- !unassigned & !same
    writeLines(c("fend1\tfend2\tcount", sprintf("%d\t%d\t1", as.integer(fend1[keep]), as.integer(fend2[keep]))), path)
    list(path = path, unassigned = sum(unassigned), same = sum(same), imported = sum(keep))
}

test_that("fends with a .pairs file give the track of the contacts that sampair2adj.pl writes", {
    db <- local_fends_db()
    unzip <- function(...) {
        out <- file.path(db$dir, sub(".gz$", "", basename(file.path(...))))
        writeLines(readLines(test_path("fixtures", "redb", ...)), out)
        out
    }
    root <- file.path(db$dir, "fixture_db")
    suppressMessages(gdb.create(root, unzip("genome.fa.gz"), format = "indexed"))
    suppressMessages(gdb.init(root))
    fends <- unzip("GATC", "GATC.fends.gz")
    adj <- unzip("sampair2adj.adj.gz")
    expect_identical(
        pairs_md5(test_path("fixtures", "redb", "sampair2adj.pairs.gz"), fends = fends, min.mapq = 30),
        pairs_md5(adj, fends = fends)
    )

    # and assign_fends, the reference of the next tests, is the script too
    d <- read.delim(test_path("fixtures", "redb", "sampair2adj.pairs.gz"),
        header = FALSE, skip = 2,
        col.names = c("readID", "chrom1", "pos1", "chrom2", "pos2", "strand1", "strand2", "mapq1", "mapq2")
    )
    brute <- read.delim(fends_write_adj(file.path(db$dir, "brute"), fends, d[pmin(d$mapq1, d$mapq2) >= 30, ])$path)
    count <- function(x) {
        x <- data.frame(a = pmin(x$fend1, x$fend2), b = pmax(x$fend1, x$fend2), count = x$count)
        x <- aggregate(count ~ a + b, x, sum)
        x[order(x$a, x$b), ]
    }
    expect_equal(count(brute), count(read.delim(adj)), ignore_attr = TRUE)
})

test_that("with fends the reads of a .pairs file are assigned to fragment ends", {
    db <- local_fends_db()
    d <- fends_random_pairs(db, 6000)
    dup <- withr::with_seed(60427, runif(nrow(d)) < 0.1)
    d$pair_type[dup] <- "DD"

    for (min_mapq in c(0, 20)) {
        high <- d$mapq1 >= min_mapq & d$mapq2 >= min_mapq
        adj <- fends_write_adj(file.path(db$dir, "adj"), db$fends, d[high & !dup, ])
        expect_gt(min(adj$unassigned, adj$same), 10)
        expect_gt(adj$imported, 1500)
        ref <- pairs_md5(adj$path, fends = db$fends)
        for (how in c("plain", "gzip", "bgzf")) {
            pairs <- pairs_write(file.path(db$dir, paste0(how, ".pairs")), pairs_text(d, chromsizes = db$sizes), how)
            for (mt in c(FALSE, TRUE)) {
                for (part in c(2^25, 5000)) {
                    res <- withr::with_options(
                        list(gmultitasking = mt),
                        with_part_size(part, pairs_import(pairs, fends = db$fends, min.mapq = min_mapq))
                    )
                    expect_identical(res$md5, ref, info = sprintf("%s, gmultitasking = %s, part size %d", how, mt, part))
                    expect_length(res$warnings, 0)
                    expect_identical(res$messages, sprintf(
                        paste(
                            "%d read pair(s) of %s were assigned to the fragment ends of %s.",
                            "Skipped: %d marked as duplicates (pair_type DD), %s%d with a read",
                            "that has no fragment end within 5,000 bp, %d with both reads in one fragment.\n"
                        ),
                        adj$imported, pairs, db$fends, sum(dup), if (min_mapq) sprintf("%d with a MAPQ below 20, ", sum(!high & !dup)) else "",
                        adj$unassigned, adj$same
                    ))
                }
            }
        }
    }
})

test_that("fends with .pairs files: chromosome names, columns and fends files in another form give the same track", {
    db <- local_fends_db()
    d <- fends_random_pairs(db, 2000)
    ref <- pairs_md5(fends_write_adj(file.path(db$dir, "adj"), db$fends, d)$path, fends = db$fends)
    pairs <- pairs_write(file.path(db$dir, "c.pairs"), pairs_text(d, chromsizes = db$sizes))
    expect_identical(pairs_md5(pairs, fends = db$fends), ref)

    # names without chr, unmapped sides and chromosomes the database does not have
    d2 <- d
    d2$chrom1 <- sub("chr", "", d2$chrom1)
    extra <- d[1:3, ]
    extra$chrom1 <- c("!", "chrUn_7", "chr1")
    extra$chrom2 <- c("chr1", "chr1", "!")
    extra$strand1 <- "."
    pairs2 <- pairs_write(file.path(db$dir, "d.pairs"), pairs_text(rbind(extra, d2), chromsizes = db$sizes))
    res <- pairs_import(pairs2, fends = db$fends)
    expect_identical(res$md5, ref)
    expect_true(any(grepl("chrUn_7", res$messages)))

    # no #columns line: the strands are columns 6 and 7
    no_columns <- pairs_write(file.path(db$dir, "none.pairs"), pairs_text(d, columns = NULL, chromsizes = db$sizes))
    expect_identical(pairs_md5(no_columns, fends = db$fends), ref)
    order <- c("strand2", "pos2", "readID", "chrom2", "chrom1", "pos1", "strand1")
    shuffled <- pairs_write(file.path(db$dir, "s.pairs"), pairs_text(d[, order], paste(order, collapse = " "), db$sizes))
    expect_identical(pairs_md5(shuffled, fends = db$fends), ref)

    # two files
    parts <- c(
        pairs_write(file.path(db$dir, "1.pairs"), pairs_text(d[1:700, ], chromsizes = db$sizes)),
        pairs_write(file.path(db$dir, "2.pairs"), pairs_text(d[701:2000, ], chromsizes = db$sizes), "gzip")
    )
    expect_identical(pairs_md5(parts, fends = db$fends), ref)

    # the lines of the fends file in any order, full chromosome names, a chromosome the database does not have, and
    # large ids
    ends <- read.delim(db$fends)
    ends$chr <- paste0("chr", ends$chr)
    ends <- withr::with_seed(60427, ends[sample(nrow(ends)), ])
    ends <- rbind(ends, data.frame(fend = 5000:5001, chr = "chrUn_7", coord = c(10, 500)))
    other <- file.path(db$dir, "other.fends")
    for (first_id in c(0, 1.5e9)) {
        writeLines(c("chr\tfend\tcoord", sprintf("%s\t%.0f\t%.0f", ends$chr, first_id + ends$fend, ends$coord)), other)
        res <- pairs_import(pairs, fends = other)
        expect_identical(res$md5, ref)
        expect_true(any(grepl("other.fends do not exist in the genome database and were skipped: chrUn_7", res$messages)))
        expect_length(res$warnings, 0)
    }

    # a main chromosome that the database does not have
    ends$chr[ends$chr == "chr2"] <- "chr9"
    writeLines(c("chr\tfend\tcoord", sprintf("%s\t%.0f\t%.0f", ends$chr, ends$fend, ends$coord)), other)
    res <- pairs_import(pairs, fends = other)
    expect_length(res$warnings, 1)
    expect_match(res$warnings, "other.fends do not exist .* primary chromosome\\(s\\): chr9")
})

test_that("with fends a read of a .pairs file goes to the end it points to, of the nearest fragment", {
    db <- local_fends_db()
    fends <- file.path(db$dir, "hand.fends")
    # fragments [100, 200), [200, 210), [210, 400) and, on chr2, [1000, 1500)
    writeLines(c(
        "fend\tchr\tcoord", "0\tchr1\t100", "1\tchr1\t199", "2\tchr1\t200", "3\tchr1\t209", "4\tchr1\t210", "5\tchr1\t399",
        "6\tchr2\t1000", "7\tchr2\t1499"
    ), fends)
    # where the contact of a read with the + read at chr2:1100 (at 1499) is; NA if there is none
    contact <- function(pos, strand) {
        anchor <- "a\tchr2\t1100\tchr2\t9000\t+\t-\n" # a pair without a fragment
        keep <- "b\tchr2\t1100\tchr1\t120\t+\t-\n" # 100
        pairs <- pairs_write(file.path(db$dir, "h.pairs"), paste0(
            pairs_header("readID chrom1 pos1 chrom2 pos2 strand1 strand2", db$sizes),
            anchor, keep, sprintf("c\tchr1\t%d\tchr2\t1100\t%s\t+\n", pos, strand)
        ))
        suppressMessages(gtrack.2d.import_contacts("hand", "", pairs, fends = fends))
        on.exit(gtrack.rm("hand", force = TRUE))
        x <- gextract("hand", gintervals.2d("chr1", 0, -1, "chr2", 0, -1))
        expect_true(all(x$start2 == 1499))
        if (nrow(x) == 1 && x$hand == 1) NA else if (nrow(x) == 1) 100 else setdiff(x$start1, 100)
    }
    # the bins of the points are 11 and 19 for the first fragment, 22 and 39 for the third
    expect_equal(contact(150, "+"), 199)
    expect_equal(contact(150, "-"), 100)
    expect_equal(contact(300, "+"), 399)
    expect_equal(contact(300, "-"), 210)
    expect_equal(contact(189, "+"), 199) # bin 20
    expect_equal(contact(190, "+"), 399) # bin 21
    expect_equal(contact(228, "-"), 100) # bin 20
    expect_equal(contact(229, "-"), 210) # bin 21
    expect_equal(contact(5369, "+"), 399) # bin 538, 499 away
    expect_identical(contact(5370, "+"), NA) # bin 539
    expect_equal(contact(1, "-"), 100) # the coordinate tested is -18

    # two points at the same distance: the higher coordinate
    writeLines(c("fend\tchr\tcoord", "0\tchr1\t100", "1\tchr1\t199", "2\tchr1\t220", "3\tchr1\t399", "6\tchr2\t1000", "7\tchr2\t1499"), fends)
    expect_equal(contact(190, "+"), 399) # bin 21, points 19 and 23
    expect_equal(contact(189, "+"), 199)
})

test_that("neighbouring fragments make a contact and equal contacts are summed or refused", {
    db <- local_fends_db()
    fends <- file.path(db$dir, "hand.fends")
    writeLines(c("fend\tchr\tcoord", "0\tchr1\t100", "1\tchr1\t199", "2\tchr1\t200", "3\tchr1\t399"), fends)
    lines <- c("a\tchr1\t150\tchr1\t300\t+\t-", "b\tchr1\t290\tchr1\t140\t-\t+", "c\tchr1\t120\tchr1\t180\t+\t-")
    pairs <- pairs_write(file.path(db$dir, "h.pairs"), paste0(pairs_header(NULL, db$sizes), paste0(lines, "\n", collapse = "")))
    suppressMessages(gtrack.2d.import_contacts("hand", "", pairs, fends = fends))
    x <- gextract("hand", gintervals.2d.all())
    expect_equal(x[order(x$start1), c("start1", "start2", "hand")], data.frame(start1 = c(199, 200), start2 = c(200, 199), hand = 2), ignore_attr = TRUE)
    expect_match(gtrack.attr.get("hand", "created.by"), fends, fixed = TRUE)
    gtrack.rm("hand", force = TRUE)
    expect_pairs_error(pairs, "Duplicated contact", fends = fends, allow.duplicates = FALSE)
})

test_that("fends with .pairs files: bad input is an error", {
    db <- local_fends_db()
    d <- fends_random_pairs(db, 50)
    pairs <- pairs_write(file.path(db$dir, "c.pairs"), pairs_text(d, chromsizes = db$sizes))
    fends <- file.path(db$dir, "bad.fends")
    ok <- c("0\tchr1\t100", "1\tchr1\t199")
    bad <- list(
        c("4\tchr1\t300", "has fend 4 but not fend 5"),
        c("5\tchr1\t300", "has fend 5 but not fend 4"),
        c("4\tchr1\t300\n5\tchr2\t400", "fends 4 and 5, the two ends of a fragment, are on different chromosomes"),
        c("4\tchr1\t300\n5\tchrUn\t400", "fends 4 and 5, the two ends of a fragment, are on different chromosomes"),
        c("4\tchr1\t300\n5\tchr1\t299", "fend 5, the end of a fragment, lies before fend 4"),
        c("4\tchr1\t199\n5\tchr1\t299", "fragments of fends 0, 1 and 4, 5 overlap"),
        c("4\tchr1\t120\n5\tchr1\t125", "fragments of fends 0, 1 and 4, 5 overlap")
    )
    for (b in bad) {
        writeLines(c("fend\tchr\tcoord", ok, b[1]), fends)
        expect_pairs_error(pairs, b[2], fends = fends)
    }
    writeLines(c("fend\tchr\tcoord", "0\tchrA\t100", "1\tchrA\t199"), fends)
    expect_pairs_error(pairs, "None of the chromosome names in .*bad.fends", fends = fends)

    # the other kind of contacts files reads a fends file with any ids, and does not go together with .pairs files
    writeLines(c("fend\tchr\tcoord", "1\tchr1\t100", "2\tchr1\t150"), fends)
    adj <- file.path(db$dir, "adj")
    writeLines(c("fend1\tfend2\tcount", "1\t2\t3"), adj)
    expect_gt(length(pairs_md5(adj, fends = fends)), 0)
    expect_pairs_error(c(pairs, adj), "adj is not a .pairs file and other contacts files are", fends = fends)
    expect_pairs_error(adj, "adj is not a .pairs file: min.mapq", fends = fends, min.mapq = 1)

    # the strands
    cols <- c("readID", "chrom1", "pos1", "chrom2", "pos2", "strand1")
    no_strand <- pairs_write(file.path(db$dir, "n.pairs"), pairs_text(d[, cols], paste(cols, collapse = " "), db$sizes))
    expect_pairs_error(no_strand, "no strand1 and strand2 columns", fends = db$fends)
    d$strand2[7] <- "."
    pairs <- pairs_write(file.path(db$dir, "s.pairs"), pairs_text(d, chromsizes = db$sizes))
    expect_pairs_error(pairs, "line 15: invalid strand2", fends = db$fends)
    expect_gt(length(pairs_md5(pairs)), 0) # not read without fends

    # nothing left
    d$strand2[7] <- "+"
    d[, c("chrom1", "chrom2")] <- "chr3" # no fragment
    d[, c("pos1", "pos2")] <- 1:100
    pairs <- pairs_write(file.path(db$dir, "0.pairs"), pairs_text(d, chromsizes = db$sizes))
    expect_pairs_error(pairs, "0 read pair.*Skipped: 0 marked as duplicates .*, 50 with a read that has no fragment end", fends = db$fends)
})

test_that("an unmapped side is skipped silently, a chromosome the database lacks is reported", {
    dir <- local_pairs_db()
    d <- pairs_random(200, unknown_frac = 0)
    expect_true(any(d$chrom2 == "!"))
    pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d))
    res <- pairs_import(pairs)
    expect_length(res$warnings, 0)
    expect_length(res$messages, 0)

    d$chrom1[1:3] <- "chr7"
    pairs <- pairs_write(file.path(dir, "c7.pairs"), pairs_text(d))
    ref <- pairs_md5(pairs_write_intervals(file.path(dir, "c.tsv"), d))
    res <- pairs_import(pairs)
    expect_identical(res$md5, ref)
    expect_length(res$warnings, 1)
    expect_match(res$warnings, "chr7", fixed = TRUE)
    expect_false(grepl("!", strsplit(res$warnings, "chr7", fixed = TRUE)[[1]][1], fixed = TRUE))
})

test_that("#chromsize lines that disagree with the database give a warning", {
    dir <- local_pairs_db()
    d <- pairs_random(200)
    sizes <- c(pairs_chroms, chrM = 16569)
    sizes[["chr2"]] <- 9e5
    pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d, chromsizes = sizes))
    ref <- pairs_md5(pairs_write_intervals(file.path(dir, "c.tsv"), d))
    res <- pairs_import(pairs)
    expect_identical(res$md5, ref)
    expect_length(res$warnings, 1)
    expect_match(res$warnings, "chr2 (900000 bp in the file, 800000 in the database)", fixed = TRUE)
    expect_false(grepl("chr1", res$warnings, fixed = TRUE))
})

for (how in c("plain", "bgzf")) {
    test_that(sprintf("malformed lines of a %s .pairs file are errors", how), {
        dir <- local_pairs_db()
        good <- "r1\tchr1\t100\tchr2\t200\t+\t-\tUU\t60\t60\n"
        cases <- list(
            c("r2\tchr1\t0\tchr2\t200\t+\t-\tUU\t60\t60\n", "line 10: pos1 0 is outside chr1 \\(1 - 1000000"),
            c("r2\tchr1\t100\tchr2\t800001\t+\t-\tUU\t60\t60\n", "line 10: pos2 800001 is outside chr2"),
            c("r2\tchr1\tx\tchr2\t200\t+\t-\tUU\t60\t60\n", "line 10: invalid pos1"),
            c("r2\tchr1\t.\tchr2\t200\t+\t-\tUU\t60\t60\n", "line 10: invalid pos1"),
            c("r2\tchr1\t100\tchr2\n", "line 10: 4 columns, fewer than the 5"),
            c("#late header\n", "line 10: a header line after the data lines")
        )
        for (i in seq_along(cases)) {
            text <- paste0(pairs_header(), good, cases[[i]][1], good)
            pairs <- pairs_write(file.path(dir, sprintf("bad%d.pairs", i)), text, how)
            expect_pairs_error(pairs, cases[[i]][2])
        }

        bad_mapq <- paste0(pairs_header(), good, "r2\tchr1\t100\tchr2\t200\t+\t-\tUU\t.\t60\n")
        pairs <- pairs_write(file.path(dir, "badq.pairs"), bad_mapq, how)
        expect_pairs_error(pairs, "line 10: invalid mapq1", min.mapq = 1)

        # in a part that does not start the file the line is quoted (the header of a bgzipped file is read by
        # inflating 1 MB, and the first part ends after what was inflated)
        d <- pairs_random(40000, unmapped_every = 0)
        text <- paste0(pairs_text(d), "r2\tchr1\tx\tchr2\t200\t+\t-\tUU\t60\t60\n")
        pairs <- pairs_write(file.path(dir, "badlate.pairs"), text, how)
        with_part_size(4000, expect_pairs_error(pairs, "line \"r2\tchr1\tx\tchr2.*\": invalid pos1"))
    })
}

test_that("a .pairs file with a bad header is an error", {
    dir <- local_pairs_db()
    d <- pairs_random(10)
    bad <- list(
        c("readID chrom1 pos1 chrom2 strand1 strand2", "has no pos2 column"),
        c("readID chrom1 pos1 chrom2 pos2 chr1", "column chr1 appears more than once")
    )
    for (b in bad) {
        pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d, columns = b[1]))
        expect_pairs_error(pairs, b[2])
    }
    pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(d, extra_header = paste0("#columns: ", pairtools_columns, "\n")))
    expect_pairs_error(pairs, "a second #columns line")
})

test_that("a truncated or corrupt bgzipped or gzipped .pairs file is an error", {
    dir <- local_pairs_db()
    data <- charToRaw(pairs_text(pairs_random(3000)))
    path <- file.path(dir, "c.pairs.gz")
    whole <- bgzf_bytes(data, 1500)
    n <- length(whole)
    withr::local_options(list(gmultitasking = FALSE))
    for (part in c(2^25, 3000)) {
        with_part_size(part, {
            # cut at a block boundary: only the end-of-file block tells
            writeBin(whole[1:(n - length(bgzf_eof))], path)
            expect_pairs_error(path, "does not end with the BGZF end-of-file block")

            # a block cut short
            writeBin(c(whole[1:(n %/% 2)], bgzf_eof), path)
            expect_pairs_error(path, "corrupt")

            # a byte of deflate data
            flipped <- whole
            i <- (n * 3) %/% 4 + 1
            flipped[i] <- xor(flipped[i], as.raw(0x55))
            writeBin(flipped, path)
            expect_pairs_error(path, "corrupt")

            # the CRC32 of the last block, whose data inflates
            flipped <- whole
            i <- n - length(bgzf_eof) - 7
            flipped[i] <- xor(flipped[i], as.raw(0xff))
            writeBin(flipped, path)
            expect_pairs_error(path, "CRC32")
        })
    }

    pairs_write(path, rawToChar(data), "gzip")
    gz <- readBin(path, "raw", file.size(path))
    writeBin(gz[1:(length(gz) %/% 2)], path)
    expect_pairs_error(path, "truncated or corrupt")
})

test_that("created.by of a .pairs import has min.mapq when it is not 0", {
    dir <- local_pairs_db()
    pairs <- pairs_write(file.path(dir, "c.pairs"), pairs_text(pairs_random(100)))
    suppressMessages(gtrack.2d.import_contacts("pairs_attr", "test", pairs, min.mapq = 20))
    expect_true(endsWith(gtrack.attr.get("pairs_attr", "created.by"), ", NULL, TRUE, min.mapq=20)"))
    gtrack.rm("pairs_attr", force = TRUE)
    suppressMessages(gtrack.2d.import_contacts("pairs_attr", "test", pairs))
    expect_true(endsWith(gtrack.attr.get("pairs_attr", "created.by"), ", NULL, TRUE)"))
    gtrack.rm("pairs_attr", force = TRUE)
})

test_that("lines marked as duplicates (pair_type DD) are skipped and counted", {
    dir <- local_pairs_db()
    d <- pairs_random(3000)
    # pairtools marks duplicates of every kind of pair as DD, and codes of other pairs share its letters
    d$pair_type <- withr::with_seed(60427, sample(c("UU", "DD", "UR", "RU", "dd", "D", "DDx", "XX", ""), nrow(d), TRUE))
    dup <- d$pair_type == "DD"
    skipped <- function(n, name) sprintf("%d line(s) in %s are marked as duplicates (pair_type DD) and were skipped.", n, name)

    for (min_mapq in c(0, 30)) {
        ref <- pairs_md5(pairs_write_intervals(file.path(dir, "ref.tsv"), d[!dup, ], min_mapq))
        for (how in c("plain", "gzip", "bgzip")) {
            pairs <- pairs_write(file.path(dir, paste0(how, ".pairs")), pairs_text(d), how)
            for (part_size in c(1e4, 1e9)) {
                res <- with_part_size(part_size, pairs_import(pairs, min.mapq = min_mapq))
                expect_identical(res$md5, ref)
                expect_true(any(grepl(skipped(sum(dup), pairs), res$messages, fixed = TRUE)))
            }
        }
    }

    # pair_type as the last column, with CRLF line ends, and two files
    last <- d[, c("readID", "chrom1", "pos1", "chrom2", "pos2", "strand1", "strand2", "pair_type")]
    columns <- paste(names(last), collapse = " ")
    pairs <- pairs_write(file.path(dir, "last.pairs"), gsub("\n", "\r\n", pairs_text(last, columns), fixed = TRUE))
    ref <- pairs_md5(pairs_write_intervals(file.path(dir, "ref.tsv"), rbind(d[!dup, ], d[!dup, ])))
    res <- pairs_import(c(pairs, pairs))
    expect_identical(res$md5, ref)
    expect_true(any(grepl(skipped(2 * sum(dup), paste(pairs, "and 1 other file(s)")), res$messages, fixed = TRUE)))

    # a line that ends before its pair_type is not a duplicate
    lines <- c("a\tchr1\t10\tchr1\t20\t+\t-\tDD", "b\tchr1\t10\tchr1\t30\t+\t-", "")
    pairs <- pairs_write(file.path(dir, "short.pairs"), paste0(pairs_header(columns), paste(lines, collapse = "\n")))
    gtrack.2d.import_contacts("short", "", pairs)
    expect_equal(gextract("short", gintervals.2d("chr1", 0, 15, "chr1", 0, 100))$start2, 29)
})

test_that("without a pair_type column every line of a .pairs file is a contact", {
    dir <- local_pairs_db()
    d <- pairs_random(500, unknown_frac = 0)
    d$pair_type <- "DD"
    ref <- pairs_md5(pairs_write_intervals(file.path(dir, "ref.tsv"), d))
    for (columns in list(NULL, sub("pair_type", "other", pairtools_columns))) {
        res <- pairs_import(pairs_write(file.path(dir, "c.pairs"), pairs_text(d, columns)))
        expect_identical(res$md5, ref)
        expect_length(res$messages, 0)
    }

    # nothing but duplicates
    pairs <- pairs_write(file.path(dir, "dd.pairs"), pairs_text(d))
    expect_pairs_error(pairs, "No contacts were read.*500 line\\(s\\) marked as duplicates")
})
