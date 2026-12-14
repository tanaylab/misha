# Helpers for the tests of gvtrack.create(edits =, anchor =).

EDITS_SEED <- 60427
EDITS_ANCHORS <- c("left", "right", "center")

edits_test_pssm <- function() {
    matrix(c(
        0.7, 0.1, 0.1, 0.1,
        0.1, 0.7, 0.1, 0.1,
        0.1, 0.1, 0.1, 0.7,
        0.4, 0.1, 0.4, 0.1,
        0.1, 0.1, 0.7, 0.1
    ), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
}

edits_test_potts <- function() potts_ref_model(W = 6L, npair_mode = "full", seed = 3L)

# A random sequence of n bases with soft-masked stretches
edits_random_seq <- function(n, masked = 12) {
    b <- sample(c("A", "C", "G", "T"), n, replace = TRUE)
    for (s in sample(n - 60, masked)) {
        at <- s + seq_len(sample(5:50, 1))
        b[at] <- tolower(b[at])
    }
    b
}

# The sequences of the test genome: chr1 with a stretch of N at [30000, 30500) and soft-masked
# around 1300, chr2 with a soft-masked end, chrX
edits_test_seqs <- function() {
    withr::local_seed(EDITS_SEED)
    chr1 <- edits_random_seq(60000, 200)
    chr1[30001:30500] <- "N"
    chr1[1301:1310] <- tolower(chr1[1301:1310])
    chr1[1311:1347] <- toupper(chr1[1311:1347])
    chr1[1348:1360] <- tolower(chr1[1348:1360])
    chr1[1401:1410] <- tolower(chr1[1401:1410])
    chr1[1411:1420] <- toupper(chr1[1411:1420])
    chr2 <- edits_random_seq(20000, 60)
    chr2[19951:20000] <- tolower(chr2[19951:20000])
    chrX <- edits_random_seq(5000, 10)
    list(chr1 = paste(chr1, collapse = ""), chr2 = paste(chr2, collapse = ""), chrX = paste(chrX, collapse = ""))
}

# Writes 'records' (a named list of sequences) as a FASTA with its .fai
edits_write_fasta <- function(path, records, width = 60) {
    con <- file(path, "wb")
    off <- 0
    fai <- character()
    for (nm in names(records)) {
        s <- records[[nm]]
        len <- nchar(s)
        head <- paste0(">", nm, "\n")
        st <- seq(1, max(len, 1), by = width)
        body <- paste0(substring(s, st, pmin(st + width - 1, len)), "\n", collapse = "")
        writeChar(head, con, eos = NULL)
        writeChar(body, con, eos = NULL)
        fai <- c(fai, sprintf("%s\t%d\t%.0f\t%d\t%d", nm, len, off + nchar(head), width, width + 1))
        off <- off + nchar(head) + nchar(body)
    }
    close(con)
    writeLines(fai, paste0(path, ".fai"))
    invisible(path)
}

# Opens the test genome (a FASTA genome) for the rest of the calling test; returns its sequences.
# The session goes back to the test database when the test is over.
local_edits_genome <- function(env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    seqs <- edits_test_seqs()
    edits_write_fasta(file.path(dir, "g.fa"), seqs)
    withr::defer(
        {
            gvtrack.clear()
            reset_test_db_root()
        },
        envir = env
    )
    gvtrack.clear()
    suppressMessages(gsetroot(file.path(dir, "g.fa")))
    gvtrack.clear()
    seqs
}

edits_ref <- function(chrom, start, end) {
    gseq.extract(data.frame(chrom = chrom, start = start, end = end))
}

edits_revcomp <- function(s) {
    paste(rev(strsplit(chartr("ACGTacgt", "TGCAtgca", s), "", fixed = TRUE)[[1]]), collapse = "")
}

# An edits table of one op: the columns every table of the tests has, so that tables bind
edits_table <- function(start, end, op = "seq", seq = NA_character_, chrom = NULL, row = NULL, k = NA_real_, seed = NA_real_,
                        chrom_src = NA_character_, start_src = NA_real_, end_src = NA_real_, strand_src = NA_real_) {
    out <- data.frame(
        start = start, end = end, op = op, seq = seq, k = k, seed = seed, chrom_src = chrom_src,
        start_src = start_src, end_src = end_src, strand_src = strand_src, stringsAsFactors = FALSE
    )
    if (!is.null(chrom)) {
        out <- cbind(data.frame(chrom = chrom, stringsAsFactors = FALSE), out)
    }
    if (!is.null(row)) {
        out <- cbind(data.frame(row = row), out)
    }
    out
}

# The len bases that a window starting at wstart reads of a chromosome whose sequence is 'ref',
# with the literal edits 'lit' of that chromosome (sorted, as gvtrack.info gives them) and
# 'anchor': the rule applied to the whole edited chromosome. In the case the sequence and the
# edits have; N outside the chromosome.
edits_window_by_hand <- function(ref, wstart, len, lit, anchor) {
    a <- wstart + switch(anchor,
        left = 0,
        right = len,
        center = len %/% 2
    )
    m <- nchar(lit$seq)
    change <- m - (lit$end - lit$start)
    before <- which(lit$start < a)
    shift <- sum(change[before])
    if (length(before)) {
        j <- max(before)
        if (lit$end[j] > a) { # an edit across the anchor counts for its part before it
            shift <- shift - change[j] - max(a - lit$start[j] - m[j], 0)
        }
    }
    parts <- character(0)
    pos <- 0
    for (i in seq_len(nrow(lit))) {
        parts <- c(parts, substr(ref, pos + 1, lit$start[i]), lit$seq[i])
        pos <- lit$end[i]
    }
    edited <- strsplit(paste(c(parts, substr(ref, pos + 1, nchar(ref))), collapse = ""), "", fixed = TRUE)[[1]]
    idx <- wstart + shift + seq_len(len) - 1
    out <- rep("N", len)
    ok <- idx >= 0 & idx < length(edited)
    out[ok] <- edited[idx[ok] + 1]
    paste(out, collapse = "")
}

# One virtual track per sequence function, some with shifts, all with the edits
edits_define_vtracks <- function(names = NULL, edits = NULL, anchor = "center") {
    pssm <- edits_test_pssm()
    potts <- edits_test_potts()
    made <- list(
        e_pwm = list("pwm", list(pssm = pssm, bidirect = TRUE, extend = TRUE, prior = 0.01)),
        e_pwm_max = list("pwm.max", list(pssm = pssm, bidirect = TRUE, extend = TRUE, prior = 0.01)),
        e_pwm_pos = list("pwm.max.pos", list(pssm = pssm, bidirect = TRUE, extend = TRUE, prior = 0.01)),
        e_pwm_count = list("pwm.count", list(pssm = pssm, bidirect = FALSE, strand = 1, extend = TRUE, prior = 0.01, score.thresh = -6)),
        e_ed = list("pwm.edit_distance", list(pssm = pssm, score.thresh = -3, max_indels = 1)),
        e_ed_lse = list("pwm.edit_distance.lse", list(pssm = pssm, score.thresh = -3)),
        e_nmut = list("pwm.n_mutations", list(pssm = pssm, score.thresh = -3)),
        e_kmer = list("kmer.count", list(kmer = "AC", extend = TRUE, strand = 0)),
        e_kfrac = list("kmer.frac", list(kmer = "CA", extend = TRUE, strand = 1)),
        e_masked = list("masked.count", NULL),
        e_mfrac = list("masked.frac", NULL),
        e_potts = list("potts", c(potts, list(bidirect = TRUE))),
        e_potts_max = list("potts.max", c(potts, list(bidirect = FALSE, strand = -1)))
    )
    if (is.null(names)) {
        names <- names(made)
    }
    for (n in names) {
        args <- list(n, NULL, made[[n]][[1]], params = made[[n]][[2]])
        if (!is.null(edits)) {
            args <- c(args, list(edits = edits, anchor = anchor))
        }
        do.call(gvtrack.create, args)
    }
    if ("e_pwm_max" %in% names) {
        gvtrack.iterator("e_pwm_max", sshift = -7, eshift = 4)
    }
    if ("e_kmer" %in% names) {
        gvtrack.iterator("e_kmer", sshift = 3, eshift = 9)
    }
    names
}

# The k-mer counts of a sequence, as a sorted table
edits_kmer_counts <- function(s, k) {
    s <- toupper(s)
    n <- nchar(s)
    if (n < k) {
        return(table(character(0)))
    }
    table(substring(s, 1:(n - k + 1), k:n))
}

# The values of a gextract result by iterator row: row r is intervalID r
edits_by_row <- function(df, name, n) {
    expect_equal(sort(df$intervalID), seq_len(n))
    out <- rep(NA_real_, n)
    out[df$intervalID] <- df[[name]]
    out
}
