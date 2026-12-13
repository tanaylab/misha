# gsetroot() on a FASTA file: the genome is read from the FASTA through its .fai, with no tracks.

# Writes `records` (a named list of sequences) as a FASTA of `width` bases a line, with line
# ends `eol` and `desc` after each name, and its .fai
write_fasta_with_index <- function(path, records, width = 60, eol = "\n", desc = "") {
    con <- file(path, "wb")
    off <- 0
    fai <- character()
    for (nm in names(records)) {
        s <- records[[nm]]
        len <- nchar(s)
        head <- paste0(">", nm, desc, eol)
        st <- seq(1, max(len, 1), by = width)
        body <- paste0(substring(s, st, pmin(st + width - 1, len)), eol, collapse = "")
        writeChar(head, con, eos = NULL)
        writeChar(body, con, eos = NULL)
        fai <- c(fai, sprintf("%s\t%d\t%.0f\t%d\t%d", nm, len, off + nchar(head), width, width + nchar(eol)))
        off <- off + nchar(head) + nchar(body)
    }
    close(con)
    writeLines(fai, paste0(path, ".fai"))
    invisible(path)
}

# The example genome written as a FASTA (60 bases a line, as the case is stored) and its .fai
example_genome_fasta <- function(dir) {
    gdb.init_examples()
    chroms <- gintervals.all()
    seqs <- gseq.extract(chroms)
    write_fasta_with_index(file.path(dir, "g.fa"), stats::setNames(as.list(seqs), as.character(chroms$chrom)), desc = " a description")
}

random_test_intervals <- function(chroms, n, width) {
    set.seed(60427)
    k <- sample(nrow(chroms), n, replace = TRUE)
    size <- chroms$end[k]
    w <- pmin(sample(width, n, replace = TRUE), size)
    s <- floor(stats::runif(n) * (size - w + 1))
    data.frame(chrom = as.character(chroms$chrom[k]), start = s, end = s + w, strand = sample(c(1, -1), n, replace = TRUE))
}

test_pssm <- function() {
    m <- matrix(c(
        0.7, 0.1, 0.1, 0.1,
        0.1, 0.1, 0.7, 0.1,
        0.1, 0.7, 0.1, 0.1
    ), ncol = 4, byrow = TRUE)
    colnames(m) <- c("A", "C", "G", "T")
    m
}

# Values of the sequence virtual tracks over `windows` in the current genome
sequence_vtrack_values <- function(windows) {
    gvtrack.create("fa_k", NULL, "kmer.count", kmer = "ACG", extend = TRUE, strand = 0)
    gvtrack.create("fa_p", NULL, "pwm", pssm = test_pssm(), bidirect = TRUE, extend = TRUE, prior = 0.01)
    gvtrack.create("fa_pm", NULL, "pwm.max", pssm = test_pssm(), bidirect = TRUE, extend = TRUE, prior = 0.01)
    gvtrack.create("fa_m", NULL, "masked.count")
    on.exit(for (v in c("fa_k", "fa_p", "fa_pm", "fa_m")) gvtrack.rm(v), add = TRUE)
    gextract(c("fa_k", "fa_p", "fa_pm", "fa_m"), windows, iterator = 50)
}

test_that("sequence functions read the FASTA as the database it was written from", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- example_genome_fasta(dir)
    chroms <- gintervals.all()
    iv <- random_test_intervals(chroms, 300, 500)
    iv[1, 1:3] <- list("chr1", 0, 61) # line edges
    iv[2, 1:3] <- list("chr1", chroms$end[1] - 7, chroms$end[1]) # chromosome end
    want <- gseq.extract(iv)
    windows <- gintervals(c("chr1", "chr2"), c(100, 2000), c(300, 2200))
    want_hot <- gseq.onehot(windows)
    want_v <- sequence_vtrack_values(windows)

    gsetroot(fa)
    expect_equal(gintervals.all()[, 1:3], chroms[, 1:3])
    expect_equal(gtrack.ls(), NULL)
    expect_identical(gseq.extract(iv), want)
    expect_identical(gseq.onehot(windows), want_hot)
    expect_equal(sequence_vtrack_values(windows), want_v)
    # read by several processes, each opening the FASTA after the fork
    many <- random_test_intervals(chroms, 2000, 300)
    want_many <- withr::with_options(list(gmultitasking = FALSE), gseq.extract(many))
    withr::with_options(
        list(gseq.extract.probe.usec = 0, gmax.processes = 4, gmultitasking = TRUE),
        expect_identical(gseq.extract(many), want_many)
    )
})

test_that("a FASTA genome equals the database gdb.create makes from it", {
    local_db_state()
    dir <- withr::local_tempdir()
    set.seed(60427)
    alphabet <- c("A", "C", "G", "T", "a", "c", "g", "t", "N", "n", "R", "Y", "K", "M")
    rs <- function(n) paste(sample(alphabet, n, TRUE, prob = c(rep(0.2, 4), rep(0.03, 4), 0.04, 0.02, rep(0.01, 4))), collapse = "")
    configs <- list(
        list(width = 60, eol = "\n", prefix = "chr", desc = ""),
        list(width = 7, eol = "\r\n", prefix = "", desc = " with a description"),
        list(width = 1, eol = "\n", prefix = "", desc = ""),
        list(width = 80, eol = "\r\n", prefix = "chr", desc = "\tdescribed")
    )
    for (i in seq_along(configs)) {
        cfg <- configs[[i]]
        recs <- list(rs(5000), rs(3001), rs(17))
        names(recs) <- paste0(cfg$prefix, c("1", "2", "M"))
        fa <- write_fasta_with_index(file.path(dir, sprintf("g%d.fa", i)), recs, cfg$width, cfg$eol, cfg$desc)
        db <- file.path(dir, sprintf("db%d", i))
        suppressMessages(gdb.create(groot = db, fasta = fa))
        gdb.init(db)
        all <- gintervals.all()
        iv <- rbind(random_test_intervals(all, 200, 300), data.frame(chrom = as.character(all$chrom), start = 0, end = all$end, strand = 1))
        windows <- gintervals(c("1", "2"), c(100, 2000), c(300, 2200))
        want <- gseq.extract(iv)
        want_hot <- gseq.onehot(windows)
        want_v <- sequence_vtrack_values(windows)

        gsetroot(fa)
        expect_equal(gintervals.all()[, 1:3], all[, 1:3])
        expect_identical(gseq.extract(iv), want)
        expect_identical(gseq.extract(iv[nrow(iv) - 2:0, ]), unname(unlist(recs)))
        expect_identical(gseq.onehot(windows), want_hot)
        expect_equal(sequence_vtrack_values(windows), want_v)
        # with and without the chr prefix
        other <- ifelse(startsWith(names(recs)[1], "chr"), "1", "chr1")
        expect_identical(gseq.extract(gintervals(other, 10, 30)), substr(recs[[1]], 11, 30))
    }
})

test_that("nothing can be written to a FASTA genome", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- example_genome_fasta(dir)
    iv <- gintervals("chr1", 0, 5000)
    md5 <- tools::md5sum(c(fa, paste0(fa, ".fai")))
    gsetroot(fa)
    expect_equal(.misha$FASTA, normalizePath(fa))
    expect_length(gtrack.ls(), 0)
    expect_length(gintervals.ls(), 0)
    expect_error(gtrack.create("t", "", "1", iterator = 100), "no tracks directory")
    expect_error(gtrack.create_sparse("t", "", iv, 1), "no tracks directory")
    expect_error(gintervals.save("s", iv), "no tracks directory")
    expect_error(gscreen("1 > 0", iv, iterator = 100, intervals.set.out = "s"), "no tracks directory")
    expect_error(gdir.create("d"), "no tracks directory")
    expect_error(gdb.convert_to_indexed(force = TRUE), "no tracks directory")
    expect_error(gdb.set_readonly_attrs("a"), "no tracks directory")
    expect_error(gdb.export_fasta(file.path(dir, "out.fa")), "a FASTA file already")
    expect_error(gdb.create_linked(file.path(dir, "linked"), .misha$GROOT), "FASTA genome")
    expect_false(dir.exists(file.path(dir, "linked")))
    expect_equal(tools::md5sum(c(fa, paste0(fa, ".fai"))), md5)
    expect_equal(list.files(file.path(.misha$GROOT, "tracks"), all.files = TRUE, no.. = TRUE), character(0))

    gdb.init_examples()
    expect_null(.misha$FASTA)
})

test_that("gsetroot refuses a FASTA without an index, a compressed one and a dir", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- example_genome_fasta(dir)
    groot <- .misha$GROOT
    writeLines(c(">a", "ACGT"), file.path(dir, "x.fa"))
    expect_error(gsetroot(file.path(dir, "x.fa")), "samtools faidx")
    file.create(file.path(dir, "x.fa.gz"))
    expect_error(gsetroot(file.path(dir, "x.fa.gz")), "compressed")
    expect_error(gsetroot(fa, dir = "a"), "no dir")
    writeLines("a\t4", file.path(dir, "y.fa.fai"))
    file.create(file.path(dir, "y.fa"))
    expect_error(gsetroot(file.path(dir, "y.fa")), "not a FASTA index")
    # a failed call leaves the database loaded
    expect_equal(.misha$GROOT, groot)
})

test_that("a FASTA of one base a line is read", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "w1.fa"), list(chr1 = "ACGTTGCA", chr2 = "GGCA"), width = 1)
    gsetroot(fa)
    expect_equal(gseq.extract(gintervals(c("chr1", "chr2"), 0, 4)), c("ACGT", "GGCA"))
    expect_equal(gseq.extract(gintervals("chr1", 2, 8, -1)), "TGCAAC")
})

test_that("chromosome names are accepted as in a database", {
    local_db_state()
    dir <- withr::local_tempdir()
    set.seed(60427)
    s <- paste(sample(c("A", "C", "G", "T"), 100, TRUE), collapse = "")
    fa <- write_fasta_with_index(file.path(dir, "m.fa"), list(chr1 = s, chrM = paste(rev(strsplit(s, "")[[1]]), collapse = "")))
    gsetroot(fa)
    want <- gseq.extract(gintervals("chrM", 0, 20))
    for (name in c("M", "chrM")) {
        expect_equal(gseq.extract(data.frame(chrom = name, start = 0, end = 20)), want)
    }
    expect_equal(gseq.extract(data.frame(chrom = "1", start = 0, end = 20)), substr(s, 1, 20))
    expect_error(gseq.extract(gintervals("chr1", 90, 101)))
})

test_that("the index is found next to a link and next to its target", {
    local_db_state()
    dir <- withr::local_tempdir()
    dir.create(file.path(dir, "d"))
    real <- write_fasta_with_index(file.path(dir, "d", "real.fa"), list(chr1 = "ACGTACGT"))
    link <- file.path(dir, "link.fa")
    file.symlink(real, link)
    gsetroot(link) # the index next to the target
    expect_equal(gseq.extract(gintervals("chr1", 0, 4)), "ACGT")
    file.copy(paste0(real, ".fai"), paste0(link, ".fai"))
    unlink(paste0(real, ".fai"))
    gsetroot(link) # the index next to the link
    expect_equal(gseq.extract(gintervals("chr1", 2, 6)), "GTAC")
    unlink(paste0(link, ".fai"))
    expect_error(gsetroot(link), "samtools faidx")
})

test_that("the private root of a FASTA genome is read-only and removed by its finalizer", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chr1 = "ACGTACGT"))
    gsetroot(fa)
    root <- .misha$GROOT
    expect_true(startsWith(root, normalizePath(tempdir())))
    expect_equal(unname(file.access(c(root, file.path(root, "tracks")), 2)), c(-1L, -1L))
    gdb.init_examples()
    # the finalizer runs when the session ends (reg.finalizer(onexit = TRUE)) or, as here, when
    # its holder is collected
    rm(list = root, envir = misha:::.gfasta_roots)
    invisible(gc())
    expect_false(dir.exists(root))
    expect_true(file.exists(fa))
})

test_that("a database with a genome.fa in seq/ reads its own sequence files", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chrA = "TGTTGGGTAGTGTCTCGGGGACGTACGT", chrB = "ACGTTTGCA"))
    for (fmt in c("indexed", "per-chromosome")) {
        db <- file.path(dir, fmt)
        suppressMessages(gdb.create(db, fasta = fa, format = fmt, verbose = FALSE))
        # an all-T genome.fa with its index next to the database's own sequence files
        write_fasta_with_index(file.path(db, "seq", "genome.fa"), list(chrA = strrep("T", 28), chrB = strrep("T", 9)))
        gsetroot(db)
        expect_null(.misha$FASTA)
        expect_equal(gseq.extract(gintervals("chrA", 0, 20)), "TGTTGGGTAGTGTCTCGGGG")
        out <- file.path(dir, paste0(fmt, ".fa"))
        gdb.export_fasta(out)
        expect_equal(readLines(out)[2], "TGTTGGGTAGTGTCTCGGGGACGTACGT")
        expect_true(suppressMessages(gdb.create_linked(file.path(dir, paste0(fmt, "_linked")), db)))
    }
    db <- file.path(dir, "per-chromosome")
    gdb.convert_to_indexed(groot = db, force = TRUE)
    expect_true(file.exists(file.path(db, "seq", "genome.idx")))
    gsetroot(db)
    expect_equal(gseq.extract(gintervals("chrB", 0, 9)), "ACGTTTGCA")
})

test_that("gsetroot refuses a FASTA path with a newline or carriage return and keeps the loaded database", {
    local_db_state()
    dir <- withr::local_tempdir()
    groot <- .misha$GROOT
    n_roots <- length(ls(.gfasta_roots))
    for (name in c("a\nb.fa", "a\rb.fa")) {
        fa <- write_fasta_with_index(file.path(dir, name), list(chr1 = "ACGTACGT"))
        expect_error(gsetroot(fa), "contains a newline or carriage return")
        # a link without one to such a file
        link <- file.path(dir, "link.fa")
        unlink(c(link, paste0(link, ".fai")))
        file.symlink(fa, link)
        expect_error(gsetroot(link), "contains a newline or carriage return")
        # the message names the file, not the link
        expect_error(gsetroot(link), encodeString(normalizePath(fa)), fixed = TRUE)
    }
    expect_equal(.misha$GROOT, groot)
    expect_null(.misha$FASTA)
    expect_length(ls(.gfasta_roots), n_roots)

    # a link with one in its name to a file without one is read, with the index of the file or of the link
    fa <- write_fasta_with_index(file.path(dir, "plain.fa"), list(chr1 = "ACGTACGT"))
    for (name in c("l\nk.fa", "l\rk.fa")) {
        link <- file.path(dir, name)
        file.symlink(fa, link)
        gsetroot(link)
        expect_equal(.misha$FASTA, normalizePath(fa))
        expect_equal(gseq.extract(gintervals("chr1", 0, 8)), "ACGTACGT")
        file.copy(paste0(fa, ".fai"), paste0(link, ".fai"))
        gsetroot(link)
        expect_equal(gseq.extract(gintervals("chr1", 2, 6)), "GTAC")
    }
})

test_that("mask counts the bytes of a FASTA with non-ASCII bytes, one byte a position", {
    local_db_state()
    dir <- withr::local_tempdir()
    seq <- "ACGT\u00e9ACGTACGTACGT\u00fc"
    fa <- file.path(dir, "u.fa")
    writeBin(charToRaw(paste0(">c1\n", enc2utf8(seq), "\n")), fa)
    writeLines("c1\t20\t4\t20\t21", paste0(fa, ".fai"))
    gsetroot(fa)
    bytes <- function(s) charToRaw(s)
    want <- bytes(enc2utf8(seq))
    for (m in list(c(14, 20), c(4, 6), c(0, 3))) {
        got <- gseq.extract(gintervals("c1", 0, 20), mask = data.frame(chrom = "c1", start = m[1], end = m[2]))
        exp <- want
        exp[(m[1] + 1):m[2]] <- charToRaw("N")
        expect_identical(bytes(got), exp)
    }
    oh <- gseq.onehot(gintervals("c1", 0, 20), mask = data.frame(chrom = "c1", start = 14, end = 20), dtype = "integer")
    expect_equal(colSums(oh[1, , ]), c(rep(1, 4), 0, 0, rep(1, 8), rep(0, 6)))
})

test_that("gsetroot checks the FASTA index and keeps the loaded database when it is wrong", {
    local_db_state()
    dir <- withr::local_tempdir()
    groot <- .misha$GROOT
    fa <- file.path(dir, "x.fa")
    writeLines(c(">chrA", "ACGTACGTAC", ">chrB", "GGCC"), fa)
    try_fai <- function(...) {
        writeLines(c(...), paste0(fa, ".fai"))
        gsetroot(fa)
    }
    expect_error(try_fai("chrA\t10\t6\t10\t11\textra"), "not a FASTA index")
    expect_error(try_fai("chrA\t10\t6\t10\t11", "chrA\t4\t23\t4\t5"), "chromosome chrA appears more than once")
    expect_error(try_fai("chrA\tten\t6\t10\t11"), "the length of chromosome chrA is not a non-negative integer")
    expect_error(try_fai("chrA\t10\t-6\t10\t11"), "the offset of chromosome chrA is not a non-negative integer")
    expect_error(try_fai("chrA\t10\t6\t0\t0"), "x.fa.fai: chromosome chrA has 0 line bases")
    expect_error(try_fai("chrA\t10\t6\t10\t9"), "chromosome chrA has 10 line bases and 9 line bytes")
    expect_error(try_fai("chrA\t10\t6\t10\t14"), "chromosome chrA has 10 line bases and 14 line bytes")
    expect_error(try_fai("chrA\t10\t6\t10\t11", "chrB\t6\t23\t4\t5"), "does not match .*chromosome chrB ends at byte 30")
    expect_equal(.misha$GROOT, groot)
    expect_null(.misha$FASTA)

    # a record of length 0 is a chromosome of size 0
    try_fai("chrA\t10\t6\t10\t11", "chrE\t0\t23\t0\t0")
    expect_equal(gintervals.all()$end, c(10, 0))
    expect_equal(gseq.extract(gintervals("chrA", 0, 5)), "ACGTA")
})

test_that("a FASTA index with 0 line bases reaching the sequence reader is an error", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "x.fa"), list(chrA = "ACGTACGTAC"), width = 10)
    gsetroot(fa)
    # the index that the private root links to is changed after gsetroot() checked it
    writeLines("chrA\t10\t6\t0\t0", paste0(fa, ".fai"))
    gsetroot(.misha$GROOT)
    expect_error(gseq.extract(gintervals("chrA", 0, 5)), "refuses chromosome 'chrA': a line needs at least one base")
})

test_that("a FASTA index whose line width is not the file's is an error, not a read of line ends", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- file.path(dir, "x.fa")
    writeLines(c(">chrA", "ACGTACGTAC", "ACGTACGTAC", "ACG"), fa)
    writeLines("chrA\t23\t6\t12\t13", paste0(fa, ".fai"))
    gsetroot(fa)
    expect_error(gseq.extract(gintervals("chrA", 0, 23)), "index does not match .*x\\.fa: chromosome chrA has a line end among its bases")
    expect_error(gseq.extract(gintervals("chrA", 8, 12)), "index does not match")
    expect_equal(gseq.extract(gintervals("chrA", 0, 10)), "ACGTACGTAC")
})

test_that("gsetroot refuses a gzip FASTA whatever its suffix", {
    local_db_state()
    dir <- withr::local_tempdir()
    groot <- .misha$GROOT
    for (name in c("z.fa", "z.FA.GZ", "z.Fa.Bgz")) {
        f <- file.path(dir, name)
        con <- gzfile(f, "w")
        writeLines(c(">chrA", "ACGTACGTAC"), con)
        close(con)
        writeLines("chrA\t10\t6\t10\t11", paste0(f, ".fai"))
        expect_error(gsetroot(f), "is compressed: gsetroot reads an uncompressed FASTA")
    }
    expect_equal(.misha$GROOT, groot)
})

test_that("gintervals.import_genes works on a FASTA genome", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chr1 = strrep("ACGT", 250)))
    genes <- file.path(dir, "knownGene.txt")
    writeLines("tx1\tchr1\t+\t100\t500\t150\t450\t2\t100,300,\t200,500,\tP1\tA1", genes)
    gsetroot(fa)
    res <- gintervals.import_genes(genes)
    expect_equal(res$tss$start, 100)
    expect_equal(res$exons$start, c(100, 300))
})

test_that("functions that write a database refuse a FASTA genome up front", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chr1 = strrep("ACGT", 250), chr2 = strrep("GC", 100)))
    gsetroot(fa)
    root <- .misha$GROOT
    expect_error(gdb.subset(file.path(dir, "sub"), chroms = "chr1", verbose = FALSE), "no tracks directory, so misha cannot write a subset")
    expect_false(file.exists(file.path(dir, "sub")))
    expect_silent(gtrack.rm("nope", force = TRUE))
    expect_silent(gintervals.rm("nope", force = TRUE))
    expect_silent(expect_false(gdb.mark_cache_dirty()))

    gdb.init_examples()
    groot <- .misha$GROOT
    expect_silent(expect_error(gdb.install_gc_track(fa), "no tracks directory, so misha cannot create tracks"))
    expect_silent(expect_error(gdb.install_gc_track(root), "no tracks directory, so misha cannot create tracks"))
    expect_equal(.misha$GROOT, groot)
    expect_error(gdataset.load(fa), "FASTA genome, which cannot be a dataset")
    expect_error(gdataset.load(root), "FASTA genome, which cannot be a dataset")
    expect_equal(gdataset.ls(), groot)
})

test_that("gwith.db accepts a FASTA genome and comes back to it", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chr1 = "ACGTACGTAC"))
    groot <- .misha$GROOT
    expect_equal(gwith.db(fa, gseq.extract(gintervals("chr1", 0, 4))), "ACGT")
    expect_equal(.misha$GROOT, groot)
    expect_null(.misha$FASTA)

    gsetroot(fa)
    root <- .misha$GROOT
    expect_equal(gwith.db(fa, .misha$GROOT), root)
    gwith.db(groot, expect_null(.misha$FASTA))
    expect_equal(.misha$GROOT, root)
    expect_equal(.misha$FASTA, normalizePath(fa))
    expect_error(gtrack.create("t", "", "1", iterator = 100), "no tracks directory")
})

test_that("every sequence virtual track raises the error of gseq.extract when the FASTA cannot be read", {
    local_db_state()
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())
    dir <- withr::local_tempdir()
    set.seed(60427)
    rs <- function(n) paste(sample(c("A", "C", "G", "T", "a", "c", "g", "t"), n, TRUE), collapse = "")
    fa <- write_fasta_with_index(file.path(dir, "x.fa"), list(chrA = rs(2000), chrB = rs(2000)))
    gsetroot(fa)
    pssm <- test_pssm()
    potts <- potts_ref_model(W = 4L, npair_mode = "full", seed = 103L)
    vts <- list(
        k_count = list("kmer.count", kmer = "ACG"),
        k_frac = list("kmer.frac", kmer = "AC", strand = 0),
        p_lse = list("pwm", pssm = pssm, bidirect = TRUE, prior = 0.01),
        p_max = list("pwm.max", pssm = pssm, bidirect = TRUE, prior = 0.01),
        p_pos = list("pwm.max.pos", pssm = pssm, bidirect = TRUE, prior = 0.01),
        p_count = list("pwm.count", pssm = pssm, score.thresh = -3, prior = 0.01),
        p_ed = list("pwm.edit_distance", pssm = pssm, score.thresh = -2, prior = 0.01),
        p_ed_indel = list("pwm.edit_distance", pssm = pssm, score.thresh = -2, max_indels = 1, prior = 0.01),
        p_lse_ed = list("pwm.edit_distance.lse", pssm = pssm, score.thresh = -1, prior = 0.01),
        p_mut = list("pwm.n_mutations", pssm = pssm, score.thresh = -2, prior = 0.01),
        m_count = list("masked.count"),
        m_frac = list("masked.frac"),
        po_lse = list("potts", params = c(potts, list(bidirect = TRUE))),
        po_max = list("potts.max", params = c(potts, list(bidirect = TRUE))),
        po_pos = list("potts.max.pos", params = c(potts, list(bidirect = TRUE)))
    )
    for (v in names(vts)) {
        do.call(gvtrack.create, c(list(vtrack = v, src = NULL, func = vts[[v]][[1]]), vts[[v]][-1]))
    }
    a <- gintervals("chrA", 0, 2000)
    b <- gintervals("chrB", 0, 2000)
    before_a <- gextract(names(vts), a, iterator = 100)
    expect_false(anyNA(before_a))
    expect_false(anyNA(gextract(names(vts), b, iterator = 100)))

    # chrB is cut short after gsetroot()
    x <- readBin(fa, "raw", file.size(fa))
    writeBin(x[seq_len(length(x) - 1000)], fa)
    # the index is checked against the FASTA as gsetroot() checks it, so no chromosome is read
    msg <- tryCatch(gseq.extract(b), error = conditionMessage)
    expect_match(msg, "refuses chromosome 'chrB': the record runs past the end of the FASTA; if the FASTA or its index changed since gsetroot")
    for (v in names(vts)) {
        expect_error(gextract(v, b, iterator = 100), msg, fixed = TRUE, info = v)
        expect_error(gextract(v, b, iterator = b), msg, fixed = TRUE, info = v)
        expect_error(gextract(v, a, iterator = 100), msg, fixed = TRUE, info = v)
    }
    expect_error(gseq.extract(a), msg, fixed = TRUE)
})

test_that("gsetroot and the sequence reader read the lines of a FASTA index alike", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa1 <- ">chrA\nACGTACGTAC\n"
    fa2 <- ">chrA\nACGTACGTAC\n>chrB\nGGGG\n"
    row <- "chrA\t10\t6\t10\t11"
    # FASTA, .fai and the bases of each contig, or NULL when gsetroot refuses the index (the cases
    # of pymisha's test_fai_lines_read_alike_by_gsetroot_cpu_and_device)
    cases <- list(
        space_line = list(fa1, paste0(row, "\n \n"), "ACGTACGTAC"),
        tab_line = list(fa1, paste0(row, "\n\t\t\n"), "ACGTACGTAC"),
        crlf = list(fa1, paste0(row, "\r\n"), "ACGTACGTAC"),
        blank_crlf = list(fa1, paste0(row, "\n\r\n"), "ACGTACGTAC"),
        space_cr_line = list(fa1, paste0(row, "\n \r\n"), "ACGTACGTAC"),
        lone_cr_end = list(fa1, paste0(row, "\r"), "ACGTACGTAC"),
        cr_first = list(fa1, paste0("\r\n", row, "\n"), "ACGTACGTAC"),
        empty_lines = list(fa1, paste0(row, "\n\n\n"), "ACGTACGTAC"),
        no_final_newline = list(fa1, row, "ACGTACGTAC"),
        two_by_lone_cr = list(fa2, paste0(row, "\rchrB\t4\t23\t4\t5\n"), c("ACGTACGTAC", "GGGG")),
        trailing_space = list(fa1, paste0(row, " \n"), NULL),
        six_columns = list(fa1, paste0(row, "\t\n"), NULL),
        vtab_line = list(fa1, paste0(row, "\n\v\n"), NULL),
        formfeed_line = list(fa1, paste0(row, "\n\f\n"), NULL),
        spaces_not_tabs = list(fa1, "chrA 10 6 10 11\n", NULL),
        only_blank = list(fa1, " \n\n", NULL),
        # names that misha could not read back
        lead_space = list(">c1\nACGTACGTAC\n", " c1\t10\t4\t10\t11\n", NULL),
        trail_space = list(">c1\nACGTACGTAC\n", "c1 \t10\t4\t10\t11\n", NULL),
        inner_space = list(">c1\nACGTACGTAC\n", "c 1\t10\t4\t10\t11\n", NULL),
        vtab_name = list(">c1\nACGTACGTAC\n", "c\v1\t10\t4\t10\t11\n", NULL),
        empty_name = list(">c1\nACGTACGTAC\n", "\t10\t4\t10\t11\n", NULL),
        quote_name = list(">c1\nACGTACGTAC\n", "a\"b\t10\t4\t10\t11\n", NULL),
        na_name = list(">NA\nACGTACGTAC\n", "NA\t10\t4\t10\t11\n", NULL),
        signed = list(fa1, "chrA\t+10\t6\t10\t11\n", NULL)
    )
    gdb.init_examples()
    for (case in names(cases)) {
        d <- file.path(dir, case)
        dir.create(d)
        fa <- file.path(d, "a.fa")
        writeBin(charToRaw(cases[[case]][[1]]), fa)
        writeBin(charToRaw(cases[[case]][[2]]), paste0(fa, ".fai"))
        want <- cases[[case]][[3]]
        if (is.null(want)) {
            groot <- .misha$GROOT
            expect_error(gsetroot(fa), "FASTA index", info = case)
            expect_identical(.misha$GROOT, groot, info = case)
            next
        }
        gsetroot(fa)
        chroms <- c("chrA", "chrB")[seq_along(want)]
        expect_identical(as.character(gintervals.all()$chrom), chroms, info = case)
        iv <- gintervals(chroms, 0, nchar(want))
        expect_identical(gseq.extract(iv), want, info = case)
        gvtrack.create("fai_g", NULL, "kmer.count", kmer = "G", strand = 1)
        expect_identical(gextract("fai_g", iv, iterator = iv)$fai_g, as.numeric(lengths(regmatches(want, gregexpr("G", want)))), info = case)
        gvtrack.rm("fai_g")
        gdb.init_examples()
    }
})

test_that("gsetroot and gwith.db open the private root of an unchanged FASTA again instead of making one", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chr1 = "ACGTACGTAC"))
    roots_of <- function() {
        Filter(function(r) identical(get(r, envir = .gfasta_roots)$files[1], normalizePath(fa)), ls(.gfasta_roots))
    }
    dirs <- function() list.files(tempdir(), "^misha-fasta-")
    gdb.init_examples()
    before <- dirs()
    for (i in 1:10) {
        gsetroot(fa)
        expect_equal(gwith.db(.misha$GROOT, 1), 1)
        gdb.init_examples()
        expect_equal(gwith.db(fa, gseq.extract(gintervals("chr1", 0, 4))), "ACGT")
    }
    expect_length(roots_of(), 1)
    expect_length(setdiff(dirs(), before), 1)
    r1 <- roots_of()

    # the .fai changed: a new root, the old one removed
    gsetroot(fa)
    Sys.setFileTime(paste0(fa, ".fai"), Sys.time() + 10)
    gsetroot(fa)
    expect_false(dir.exists(r1))
    expect_length(roots_of(), 1)
    expect_equal(gseq.extract(gintervals("chr1", 0, 4)), "ACGT")
    r2 <- .misha$GROOT

    # a root that an outer gwith.db opens again is kept while it runs
    gdb.init_examples()
    gsetroot(fa)
    expect_equal(.misha$GROOT, r2)
    other <- file.path(dir, "o.fa")
    write_fasta_with_index(other, list(chrO = "GGGG"))
    write_fasta_with_index(fa, list(chr1 = "TTTTACGTAC"))
    Sys.setFileTime(c(fa, paste0(fa, ".fai")), Sys.time() + 20)
    gwith.db(other, {
        gsetroot(fa)
        expect_equal(gseq.extract(gintervals("chr1", 0, 4)), "TTTT")
        expect_true(dir.exists(r2))
    })
    expect_equal(.misha$GROOT, r2)
    expect_true(dir.exists(r2))
    expect_length(roots_of(), 2)
    # once nothing opens it again, the next new root of the FASTA removes it
    gdb.init_examples()
    Sys.setFileTime(paste0(fa, ".fai"), Sys.time() + 30)
    gsetroot(fa)
    expect_length(roots_of(), 1)
    expect_false(dir.exists(r2))
})

# The roots of `fa` that this session knows
fasta_roots_of <- function(fa) {
    Filter(function(r) identical(get(r, envir = .gfasta_roots)$files[1], normalizePath(fa)), ls(.gfasta_roots))
}

test_that("a forked child that makes a new root of a FASTA leaves its parent's root", {
    skip_on_os("windows")
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chrA = "ACGTACGTAC"))
    gsetroot(fa)
    root <- .misha$GROOT
    Sys.setFileTime(paste0(fa, ".fai"), Sys.time() + 20)
    kids <- parallel::mclapply(1:2, function(i) {
        gsetroot(fa)
        made <- .misha$GROOT
        # the parent's root, collected in the child, is not removed either
        rm(list = root, envir = .gfasta_roots)
        invisible(gc())
        res <- c(made != root, dir.exists(root))
        # the root the child made (a child exits without running finalizers)
        .gfasta_remove_root(made)
        res
    }, mc.cores = 2)
    expect_equal(kids, list(c(TRUE, TRUE), c(TRUE, TRUE)))
    expect_true(dir.exists(root))
    expect_equal(gseq.extract(gintervals("chrA", 0, 5)), "ACGTA")
    # a child neither pins nor unpins a root its parent made
    pins <- parallel::mclapply(1:2, function(i) {
        .gfasta_pin(root, 1)
        get(root, envir = .gfasta_roots)$pins
    }, mc.cores = 2)
    expect_equal(pins, list(0, 0))
})

test_that("gsetroot makes a new root of a FASTA when the one it would open again is not whole", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chrA = "ACGTACGTAC"))
    for (gone in c("chrom_sizes.txt", "seq/genome.fa", "seq/genome.fa.fai", "seq/fasta_genome", "")) {
        gsetroot(fa)
        root <- .misha$GROOT
        Sys.chmod(c(root, file.path(root, "seq")), "0700", use_umask = FALSE)
        if (nzchar(gone)) {
            unlink(file.path(root, gone))
        } else {
            Sys.chmod(file.path(root, "tracks"), "0700", use_umask = FALSE)
            unlink(root, recursive = TRUE)
        }
        gdb.init_examples()
        gsetroot(fa)
        expect_false(identical(.misha$GROOT, root), info = gone)
        expect_equal(gseq.extract(gintervals("chrA", 0, 5)), "ACGTA", info = gone)
        expect_false(dir.exists(root), info = gone)
        expect_length(fasta_roots_of(fa), 1)
    }
})

test_that("gsetroot makes a new root of a FASTA whose index was rewritten with the same size and time", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chrA = "ACGTACGTAC", chrB = "GGCC"))
    fai <- paste0(fa, ".fai")
    gsetroot(fa)
    root <- .misha$GROOT
    mtime <- file.mtime(fai)
    writeLines(sub("^chrA", "chrZ", readLines(fai)), fai)
    Sys.setFileTime(fai, mtime)
    expect_equal(file.mtime(fai), mtime)
    gdb.init_examples()
    gsetroot(fa)
    expect_false(identical(.misha$GROOT, root))
    expect_equal(as.character(gintervals.all()$chrom), c("chrZ", "chrB"))
    expect_equal(gseq.extract(gintervals("chrZ", 0, 5)), "ACGTA")
})

test_that("no root of a FASTA stays pinned or superseded after a dataset reload or a gwith.db", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chrA = "ACGTACGTAC"))
    Sys.chmod(c(fa, paste0(fa, ".fai")), "0440", use_umask = FALSE)
    gsetroot(fa)
    ds <- file.path(dir, "ds")
    dir.create(file.path(ds, "tracks"), recursive = TRUE)
    file.copy(file.path(.misha$GROOT, "chrom_sizes.txt"), ds)
    gdataset.load(ds)
    gdataset.load(ds, force = TRUE)
    expect_equal(get(.misha$GROOT, envir = .gfasta_roots)$pins, 0)
    gdataset.unload(ds)

    # a newer root made inside gwith.db: the next gsetroot opens it and removes the older one
    old <- .misha$GROOT
    other <- write_fasta_with_index(file.path(dir, "o.fa"), list(chrO = "GGGG"))
    gwith.db(other, {
        Sys.setFileTime(paste0(fa, ".fai"), Sys.time() + 10)
        gsetroot(fa)
    })
    expect_equal(.misha$GROOT, old)
    expect_length(fasta_roots_of(fa), 2)
    gsetroot(fa)
    expect_false(identical(.misha$GROOT, old))
    expect_false(dir.exists(old))
    expect_length(fasta_roots_of(fa), 1)
    # removing a root leaves the mode of the FASTA and its index
    expect_equal(file.mode(c(fa, paste0(fa, ".fai"))), as.octmode(c("440", "440")))
})

test_that("gsetroot and the sequence reader refuse the same FASTA indexes", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "x.fa"), list(chrA = "ACGTACGTAC", chrB = "GGCC"), width = 10)
    fai <- paste0(fa, ".fai")
    good <- readBin(fai, "raw", 1000)
    line <- function(name, rest = "\t10\t6\t10\t11\n") c(name, charToRaw(rest), charToRaw("chrB\t4\t23\t4\t5\n"))
    bad <- list(
        huge_lb = line(charToRaw("chrA"), "\t10\t6\t99999999999999999999\t11\n"),
        int64_plus1 = line(charToRaw("chrA"), "\t10\t9223372036854775808\t10\t11\n"),
        del = line(as.raw(c(0x63, 0x7f))),
        ctrl = line(as.raw(c(0x63, 0x01, 0x61))),
        space = line(charToRaw("c a")),
        empty = line(raw(0)),
        latin1 = line(as.raw(c(0x63, 0xe9))),
        past_end = line(charToRaw("chrA"), "\t10\t60\t10\t11\n"),
        dup = c(charToRaw("chrB\t10\t6\t10\t11\n"), charToRaw("chrB\t4\t23\t4\t5\n")),
        # NUL bytes, as a crash or a full disk can leave them
        nul_padding = c(good, as.raw(c(0, 0, 0, 0))),
        nul_line = c(charToRaw("chrA\t10\t6\t10\t11\n"), as.raw(c(0, 0)), charToRaw("\nchrB\t4\t23\t4\t5\n")),
        nul_in_field = c(charToRaw("chrA\t10\t6\t10\t11"), as.raw(0), charToRaw("x\nchrB\t4\t23\t4\t5\n")),
        nul_in_name = line(as.raw(c(0x63, 0x00, 0x61)))
    )
    for (case in names(bad)) {
        # at gsetroot
        writeBin(bad[[case]], fai)
        expect_error(gsetroot(fa), "FASTA index", info = case)
        # an index that gsetroot accepted, changed after
        writeBin(good, fai)
        Sys.setFileTime(fai, Sys.time() + runif(1, 1, 1e5))
        gsetroot(fa)
        writeBin(bad[[case]], fai)
        err <- tryCatch(gseq.extract(gintervals("chrB", 0, 4)), error = conditionMessage)
        expect_true(validUTF8(err), info = case)
        expect_match(err, "The FASTA index of .*x\\.fa refuses chromosome", info = case)
        expect_match(err, "if the FASTA or its index changed since gsetroot\\(\\), call gsetroot\\(\\) again", info = case)
        writeBin(good, fai)
        gdb.init_examples()
    }
    # 2^63-1 is a number the index may hold
    writeBin(line(charToRaw("chrA"), "\t10\t6\t9223372036854775807\t9223372036854775807\n"), fai)
    gsetroot(fa)
    expect_equal(gseq.extract(gintervals("chrB", 0, 4)), "GGCC")
    # a name with a non-ASCII space is UTF-8 text
    writeBin(c(charToRaw("c a\t10\t6\t10\t11\n"), charToRaw("chrB\t4\t23\t4\t5\n")), fai)
    Sys.setFileTime(fai, Sys.time() + 7)
    gsetroot(fa)
    expect_equal(gseq.extract(gintervals("chrB", 0, 4)), "GGCC")
})

test_that("a time limit or an interrupt while gsetroot opens the root of a FASTA again is raised and keeps the root", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chrA = "ACGTACGTAC"))
    gsetroot(fa)
    root <- .misha$GROOT
    open_root <- gsetroot
    conditions <- list(
        time_limit = simpleError(gettext("reached elapsed time limit", domain = "R")),
        cpu_limit = simpleError(paste("Failed to read chrom_sizes.txt:", gettext("reached CPU time limit", domain = "R"))),
        # as an interrupt is signalled: a condition of class "interrupt", not an error
        interrupt = structure(class = c("interrupt", "condition"), list(message = "", call = NULL))
    )
    for (case in names(conditions)) {
        local({
            local_mocked_bindings(gsetroot = function(groot, ...) {
                if (identical(groot, root)) stop(conditions[[case]])
                open_root(groot, ...)
            })
            raised <- tryCatch(
                {
                    gsetroot(fa)
                    "none"
                },
                error = function(e) "error",
                interrupt = function(e) "interrupt"
            )
            expect_equal(raised, if (case == "interrupt") "interrupt" else "error", info = case)
        })
        expect_true(dir.exists(root), info = case)
        expect_equal(fasta_roots_of(fa), root, info = case)
        gsetroot(fa)
        expect_equal(.misha$GROOT, root, info = case)
        expect_equal(gseq.extract(gintervals("chrA", 0, 5)), "ACGTA", info = case)
    }
    # any other error opening the root makes a new one
    local({
        local_mocked_bindings(gsetroot = function(groot, ...) {
            if (identical(groot, root)) stop("broken")
            open_root(groot, ...)
        })
        gsetroot(fa)
    })
    expect_false(identical(.misha$GROOT, root))
    expect_false(dir.exists(root))
    expect_equal(gseq.extract(gintervals("chrA", 0, 5)), "ACGTA")
})

test_that("a FASTA index that starts with a UTF-8 byte-order mark keeps it in the first name", {
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "b.fa"), list(chrA = "ACGTACGTAC", chrB = "GGCC"), width = 10)
    fai <- paste0(fa, ".fai")
    writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), readBin(fai, "raw", 1000)), fai)
    gsetroot(fa)
    chroms <- as.character(gintervals.all()$chrom)
    expect_equal(lapply(chroms, charToRaw), list(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw("chrA")), charToRaw("chrB")))
    iv <- gintervals(chroms, 0, c(10, 4))
    expect_equal(gseq.extract(iv), c("ACGTACGTAC", "GGCC"))
    gvtrack.create("bom_g", NULL, "kmer.count", kmer = "G", strand = 1)
    withr::defer(gvtrack.rm("bom_g"))
    expect_equal(gextract("bom_g", iv, iterator = iv)$bom_g, c(2, 2))
    # opened again
    root <- .misha$GROOT
    gdb.init_examples()
    gsetroot(fa)
    expect_equal(.misha$GROOT, root)
    expect_equal(as.character(gintervals.all()$chrom), chroms)
})

test_that("a FASTA index whose first name starts with several byte-order marks keeps them all", {
    local_db_state()
    dir <- withr::local_tempdir()
    mark <- as.raw(c(0xef, 0xbb, 0xbf))
    for (n in 2:3) {
        fa <- write_fasta_with_index(file.path(dir, paste0("b", n, ".fa")), list(chrA = "ACGTACGTAC", chrB = "GGCC"), width = 10)
        fai <- paste0(fa, ".fai")
        writeBin(c(rep(mark, n), readBin(fai, "raw", 1000)), fai)
        gsetroot(fa)
        chroms <- as.character(gintervals.all()$chrom)
        expect_equal(lapply(chroms, charToRaw), list(c(rep(mark, n), charToRaw("chrA")), charToRaw("chrB")))
        expect_equal(gseq.extract(gintervals(chroms, 0, c(10, 4))), c("ACGTACGTAC", "GGCC"))
        # opened again
        root <- .misha$GROOT
        gdb.init_examples()
        gsetroot(fa)
        expect_equal(.misha$GROOT, root)
        expect_equal(as.character(gintervals.all()$chrom), chroms)
    }
})

test_that("a superseded root of a FASTA whose seq/ is read-only is removed and the FASTA is left as it was", {
    skip_on_os("windows")
    local_db_state()
    dir <- withr::local_tempdir()
    fa <- write_fasta_with_index(file.path(dir, "g.fa"), list(chrA = "ACGTACGTAC"))
    fai <- paste0(fa, ".fai")
    Sys.chmod(c(fa, fai), "0640", use_umask = FALSE)
    before <- file.info(fa, extra_cols = FALSE)[, c("mode", "mtime", "ctime")]
    gsetroot(fa)
    old <- .misha$GROOT
    Sys.chmod(file.path(old, "seq"), "0500", use_umask = FALSE)
    Sys.setFileTime(fai, Sys.time() + 10)
    gsetroot(fa)
    expect_false(identical(.misha$GROOT, old))
    expect_false(dir.exists(old))
    expect_equal(fasta_roots_of(fa), .misha$GROOT)
    expect_equal(file.info(fa, extra_cols = FALSE)[, c("mode", "mtime", "ctime")], before)
    expect_equal(file.mode(fai), as.octmode("640"))
    expect_equal(gseq.extract(gintervals("chrA", 0, 5)), "ACGTA")
})
