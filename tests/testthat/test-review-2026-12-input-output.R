# Failed writes, damaged input files and unusual arguments of the import, export and sequence functions

file_size_limit <- function(bytes, code) {
    .Call("C_test_file_size_limit", as.numeric(bytes))
    on.exit(.Call("C_test_file_size_limit", -1))
    code
}

# A database of random sequence, the current one until the calling test ends
local_seq_db <- function(env = parent.frame(), sizes = c(chr1 = 20000, chr2 = 5000), format = "indexed") {
    withr::with_seed(60427, seqs <- lapply(sizes, function(n) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")))
    restore_groot_on_exit(env)
    dir <- withr::local_tempdir(.local_envir = env)
    fasta <- file.path(dir, "g.fa")
    writeLines(paste0(">", names(seqs), "\n", unlist(seqs)), fasta)
    suppressMessages(gdb.create(file.path(dir, "db"), fasta = fasta, format = format))
    suppressMessages(gsetroot(file.path(dir, "db")))
    dir
}

io_pssm <- matrix(c(.7, .1, .1, .1, .1, .7, .1, .1, .1, .1, .7, .1), 3, 4,
    byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T"))
)

test_that("a failed gtrack.export_bedgraph is an error and keeps the file that was there", {
    dir <- local_seq_db()
    withr::with_seed(60427, values <- runif(20000))
    gtrack.create_dense("noise", "", gintervals(1, seq(0, 19999), seq(1, 20000)), values, 1, 0)
    for (ext in c("bedgraph", "bedgraph.gz")) {
        path <- file.path(dir, paste0("x.", ext))
        writeLines("old", path)
        expect_error(
            file_size_limit(20000, gtrack.export_bedgraph("noise", path)),
            paste0("Failed to write .*x.", ext)
        )
        expect_identical(readLines(path), "old")
        expect_identical(list.files(dir, "x\\.", all.files = TRUE), basename(path))

        gtrack.export_bedgraph("noise", path)
        expect_length(readLines(path), 25001)
        unlink(path)
    }
    skip_if_not(file.exists("/dev/full"), "no /dev/full")
    file.symlink("/dev/full", file.path(dir, "full.bedgraph"))
    expect_error(gtrack.export_bedgraph("noise", file.path(dir, "full.bedgraph"), gintervals(1, 0, 10)), "No space left")
})

test_that("gtrack.export_bedgraph writes through a link, keeps the mode, and writes a FIFO itself", {
    dir <- local_seq_db()
    gtrack.create_sparse("sp", "", gintervals(1, c(0, 50), c(10, 70)), c(1, 2.5))
    lines <- c("chr1\t0\t10\t1", "chr1\t50\t70\t2.5")

    target <- file.path(dir, "target.bedgraph")
    writeLines("old", target)
    Sys.chmod(target, "0600", use_umask = FALSE)
    link <- file.path(dir, "link.bedgraph")
    file.symlink(target, link)
    gtrack.export_bedgraph("sp", link, header = FALSE)
    expect_true(nzchar(Sys.readlink(link)))
    expect_identical(readLines(target), lines)
    expect_identical(format(file.mode(target)), "600")

    if (Sys.info()[["effective_user"]] != "root") { # a file that can be written, in a directory that cannot
        closed <- file.path(dir, "closed")
        dir.create(closed)
        writeLines("old", file.path(closed, "x.bedgraph"))
        Sys.chmod(closed, "0500", use_umask = FALSE)
        withr::defer(Sys.chmod(closed, "0700", use_umask = FALSE))
        gtrack.export_bedgraph("sp", file.path(closed, "x.bedgraph"), header = FALSE)
        expect_identical(readLines(file.path(closed, "x.bedgraph")), lines)
    }

    skip_on_os("windows")
    fifo <- file.path(dir, "fifo")
    skip_if(system2("mkfifo", fifo) != 0)
    out <- file.path(dir, "out")
    system(sprintf("(cat %s > %s; echo done > %s.done)", shQuote(fifo), shQuote(out), shQuote(out)), wait = FALSE)
    gtrack.export_bedgraph("sp", fifo, header = FALSE)
    for (i in 1:100) if (file.exists(paste0(out, ".done"))) break else Sys.sleep(0.1)
    expect_identical(readLines(out), lines)
    expect_false(utils::file_test("-f", fifo) && file.size(fifo) > 0) # not replaced by a file
})

test_that("gsynth.save reports a failed write, leaves no partial model and uses the name it is given", {
    skip_if(!nzchar(Sys.which("zip")), "no zip")
    dir <- local_seq_db()
    model <- suppressMessages(gsynth.train(k = 5, iterator = 1000))

    path <- file.path(dir, "model")
    expect_error(file_size_limit(10000, gsynth.save(model, path)), "Failed to write .*model")
    expect_false(file.exists(path))
    gsynth.save(model, path)
    before <- tools::md5sum(list.files(path, full.names = TRUE))
    expect_identical(sort(list.files(path, all.files = TRUE, no.. = TRUE)), c("cdf.bin", "counts.bin", "metadata.yaml"))
    expect_error(file_size_limit(10000, gsynth.save(model, path)), "Failed to write .*model")
    expect_identical(tools::md5sum(list.files(path, full.names = TRUE, all.files = TRUE, no.. = TRUE)), before)
    expect_equal(gsynth.load(path)$model_data, model$model_data, ignore_attr = TRUE)

    zip <- file.path(dir, "zipped")
    gsynth.save(model, zip, compress = TRUE)
    expect_true(file.exists(zip))
    expect_equal(gsynth.load(zip)$model_data, model$model_data, ignore_attr = TRUE)
    missing_dir <- file.path(dir, "none", "m.gsm")
    capture.output(expect_error(gsynth.save(model, missing_dir, compress = TRUE), "Failed to write"), type = "output")
})

test_that("gdb.create reads CR line ends and refuses what would give a wrong or unreadable database", {
    restore_groot_on_exit()
    dir <- withr::local_tempdir()
    create <- function(text, format) {
        fasta <- file.path(dir, "x.fa")
        writeBin(charToRaw(text), fasta)
        unlink(file.path(dir, "db"), recursive = TRUE)
        suppressMessages(gdb.create(file.path(dir, "db"), fasta = fasta, format = format))
        suppressMessages(gsetroot(file.path(dir, "db")))
        gseq.extract(gintervals.all())
    }
    for (format in c("indexed", "per-chromosome")) {
        for (eol in c("\r", "\r\n", "\n")) {
            expect_identical(create(paste(c("", ">a", "ACGT", ">b x", "GG", "T", ""), collapse = eol), format), c("ACGT", "GGT"))
        }
        expect_error(create("ACGT\n>a\nGG\n>b\nTT\n", format), "x.fa has sequence before its first header")
    }
    expect_error(create("ACGT", "indexed"), "before its first header")
    expect_error(create(paste0(">", strrep("n", 1500), "\nAC\n>b\nC\n"), "indexed"), "1500 characters long, over the maximum of 1024")
    expect_identical(create(paste0(">", strrep("n", 1024), "\nAC\n>b\nC\n"), "indexed"), c("C", "AC"))
})

test_that("the .data file of a PSSM set may be in any order, and a damaged one is an error", {
    dir <- local_seq_db(sizes = c(chr1 = 1000))
    pssms <- file.path(dir, "db", "pssms")
    rows <- c("0\t0\t0.7\t0.1\t0.1\t0.1", "0\t1\t0.1\t0.7\t0.1\t0.1", "0\t2\t0.1\t0.1\t0.7\t0.1")
    energy <- function(data, key = "0\ta\t1") {
        writeLines(key, file.path(pssms, "x.key"))
        writeLines(data, file.path(pssms, "x.data"))
        gtrack.create_pwm_energy("energy", "", "x", 0, 0.01, iterator = 250)
        withr::defer(gtrack.rm("energy", force = TRUE))
        gextract("energy", gintervals.all())$energy
    }
    gvtrack.create("v", NULL, "pwm", pssm = io_pssm, prior = 0.01)
    withr::defer(gvtrack.rm("v"))
    expected <- gextract("v", gintervals.all(), iterator = 250)$v
    expect_equal(energy(rows), expected, tolerance = 1e-5)
    expect_identical(energy(rev(rows)), energy(rows))
    expect_identical(energy(c(rows[c(1, 3, 2)], "", "  ")), energy(rows))
    # a position without a line is one of equal probabilities, as in PyMisha
    expect_identical(energy(rows[c(1, 3)]), energy(c(rows[c(1, 3)], "0 1 1 1 1 1")))

    expect_error(energy(sub("0.7\t0.1\t0.1$", "x\t0.1\t0.1", rows)), "x.data, line 2: expecting")
    expect_error(energy(c(rows[1:2], "0\t2\t0.1\t0.1")), "x.data, line 3: expecting")
    expect_error(energy(sub("0\t0\t0.7", "0\t0\t-0.7", rows)), "x.data, line 1: negative value")
    expect_error(energy(sub("0\t1\t", "0\t-5\t", rows)), "x.data, line 2: negative position")
    expect_error(energy(c(rows, "-1\t0\t1\t0\t0\t0")), "x.data, line 4: PSSM id -1 is not in the key file")
    expect_error(energy(""), "x.data has no data for PSSM id 0")
    expect_error(energy(rows, c("0\ta\t1", "-3\tb\t1")), "x.key: negative PSSM id")
    expect_error(energy(rows, "a\t0\t1"), "x.key: a PSSM id is not a number")
})

test_that("gtrack.info of a track with a damaged index is an error", {
    dir <- local_seq_db()
    gtrack.create_sparse("sp", "", gintervals(1, 0, 10), 1)
    idx <- file.path(dir, "db/tracks/sp.track/track.idx")
    expect_identical(gtrack.info("sp")$type, "sparse")
    bytes <- readBin(idx, "raw", file.size(idx))
    bytes[20:40] <- as.raw(255)
    writeBin(bytes, idx)
    expect_error(gtrack.info("sp"), "track.idx")
    gtrack.rm("sp", force = TRUE)
    expect_false(gtrack.exists("sp"))
})

test_that("a bgzipped text file cut at the end of a block is imported with a warning", {
    dir <- local_seq_db()
    text <- charToRaw(paste0(sprintf("chr1\t%d\t%d\t%d\n", 0:999 * 10, 0:999 * 10 + 5, 1:1000), collapse = ""))
    whole <- bgzf_bytes(text)
    cut_file <- utils::head(whole, -length(bgzf_eof))
    path <- file.path(dir, "a.bedgraph.gz")
    writeBin(whole, path)
    expect_no_warning(gtrack.import("whole", "", path, 0))
    writeBin(cut_file, path)
    expect_warning(gtrack.import("cut", "", path, 0), "a.bedgraph.gz does not end with the BGZF end-of-file block: it may be cut short")
    expect_identical(gextract("cut", gintervals.all())$cut, gextract("whole", gintervals.all())$whole)
    # cut inside a block
    writeBin(utils::head(cut_file, -5), path)
    expect_error(suppressWarnings(gtrack.import("bad", "", path, 0)))
    # gzipped, not bgzipped
    con <- gzfile(path, "wb")
    writeBin(text, con)
    close(con)
    expect_no_warning(gtrack.import("gz", "", path, 0))

    bed <- file.path(dir, "a.bed.gz")
    writeBin(utils::head(bgzf_bytes(charToRaw("chr1\t0\t10\nchr1\t20\t30\n")), -length(bgzf_eof)), bed)
    expect_warning(res <- gintervals.import_bed(bed), "a.bed.gz does not end with the BGZF")
    expect_equal(nrow(res), 2)
    expect_warning(
        gtrack.import_mappedseq("frags", "", bed, paired = TRUE, binsize = 10), "a.bed.gz does not end with the BGZF"
    )
})

test_that("an empty coordinate of a tab-delimited file is an error", {
    dir <- local_seq_db()
    path <- file.path(dir, "e.txt")
    writeLines(c("chrom\tstart\tend\tv", "chr1\t\t2000\t1"), path)
    expect_error(gtrack.import("e", "", path, 0), "line 2: invalid format of start coordinate")
    writeLines(c("chrom\tstart\tend\tv", "chr1\t5\t\t1"), path)
    expect_error(gtrack.import("e", "", path, 0), "line 2: invalid format of end coordinate")
})

test_that("gtrack.import_set reports a failed file that has the name of an imported one", {
    dir <- local_seq_db()
    for (d in c("d1", "d2")) dir.create(file.path(dir, d))
    writeLines("chr1\t1\t5\t1", file.path(dir, "d1/s.bedgraph"))
    writeLines("chr1\tbad", file.path(dir, "d2/s.bedgraph"))
    res <- suppressMessages(gtrack.import_set("", file.path(dir, "d*/s.bedgraph"), 0, "p_"))
    expect_identical(res$files.imported, "s.bedgraph")
    expect_identical(res$files.failed, "s.bedgraph")
    res <- suppressMessages(gtrack.import_set("", file.path(dir, "d2/s.bedgraph"), 0, "q_"))
    expect_identical(res, list(files.failed = "s.bedgraph"))
})

test_that("paths that start with ~ are read and written", {
    dir <- local_seq_db()
    home <- file.path(dir, "home dir")
    dir.create(home)
    withr::local_envvar(HOME = home)
    skip_if(!identical(normalizePath(path.expand("~")), normalizePath(home)), "HOME is read once")
    writeLines("chr1\t1\t5\t1", "~/x.bedgraph")
    con <- gzfile("~/y.bedgraph.gz", "wt")
    writeLines("chr1\t1\t5\t1", con)
    close(con)
    gtrack.import("a1", "", "~/x.bedgraph", 0)
    gtrack.import("a2", "", "~/y.bedgraph.gz", 0)
    expect_identical(gtrack.attr.get("a2", "created.by"), "gtrack.import(a2, description, \"~/y.bedgraph.gz\", 0, NaN, attrs)")
    writeLines("chr1\t1\t5", "~/x.bed")
    gtrack.import_mappedseq("a3", "", "~/x.bed", paired = TRUE, binsize = 10)
    scope <- gintervals(1, 0, 100)
    gextract("a1", scope, iterator = 10, file = "~/x.parquet")
    gextract("a1", scope, iterator = 10, file = "~/x.txt")
    expect_true(all(file.exists(file.path(home, c("x.parquet", "x.txt")))))
    gtrack.import("a4", "", "~/x.parquet", 10)
    expect_equal(gextract("a4", scope)$a4, gextract("a1", scope, iterator = 10)$a1)
    gtrack.export_bedgraph("a1", "~/out.bedgraph", header = FALSE)
    expect_identical(readLines("~/out.bedgraph"), "chr1\t1\t5\t1")
    writeLines(c("chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tv", "chr1\t0\t10\tchr1\t20\t30\t1"), "~/2d.txt")
    gtrack.2d.import("a5", "", "~/2d.txt")
    writeLines(c("chrom\tstart\tend\ta\tb", "chr1\t0\t50\t1\t2"), "~/array.txt")
    gtrack.array.import("a6", "", "~/array.txt")
    gtrack.array.extract("a6", NULL, scope, file = "~/array.out")
    expect_true(all(gtrack.exists("a3"), gtrack.exists("a5"), file.exists(file.path(home, "array.out"))))
})

test_that("gseq.pwm takes integer spatial factors and refuses missing and negative ones", {
    s <- "TTTTTTTTACGTTTTACGAC"
    for (multitask in c(TRUE, FALSE)) {
        withr::local_options(gmultitasking = multitask)
        expect_identical(gseq.pwm(s, io_pssm, "max", spat.factor = 1:2), gseq.pwm(s, io_pssm, "max", spat.factor = c(1, 2)))
        expect_no_error(gseq.pwm(s, io_pssm, "max", spat.factor = c(1, 0)))
        for (bad in list(c(1, NA), c(1, -1), c(1, Inf), "1")) {
            expect_error(gseq.pwm(s, io_pssm, "max", spat.factor = bad), "spat.factor must be")
        }
    }
})

test_that("positions and extends near the largest integer do not overflow", {
    s <- "TTTTTTTTACGTTTTACGAC"
    big <- .Machine$integer.max
    for (mode in c("max", "lse", "pos")) {
        expect_identical(
            gseq.pwm(s, io_pssm, mode, start_pos = 6, spat.max = big), gseq.pwm(s, io_pssm, mode, start_pos = 6, spat.max = 100)
        )
        expect_true(is.na(gseq.pwm(s, io_pssm, mode, start_pos = 6, spat.min = big)))
        expect_true(is.na(gseq.pwm(s, io_pssm, mode, start_pos = 6, spat.min = 100)))
    }
    expect_identical(gseq.pwm_edits(s, io_pssm, -1.2, extend = big), gseq.pwm_edits(s, io_pssm, -1.2, extend = TRUE))
    expect_equal(nrow(gseq.pwm_edits(s, io_pssm, -1.2, extend = big)), 1)
})

test_that("neutral_chars and gap_chars may be given in lower case", {
    for (s in c("AnG", "ANG")) {
        expect_identical(
            gseq.pwm(s, io_pssm, "max", neutral_chars = "n"), gseq.pwm(s, io_pssm, "max", neutral_chars = "N")
        )
        expect_true(is.finite(gseq.pwm(s, io_pssm, "max", neutral_chars = "n")))
    }
    for (s in c("AxCG", "AXCG")) {
        expect_equal(gseq.kmer(s, "ACG", gap_chars = "x", strand = 1), 1)
        expect_identical(gseq.pwm(s, io_pssm, "max", gap_chars = "x"), gseq.pwm("ACG", io_pssm, "max"))
        expect_error(gseq.pwm(s, io_pssm, "scores", gap_chars = "x"), "does not skip gap characters")
    }
})

test_that("a neutral character anywhere in a scanned window gives NA under the policy \"na\"", {
    seqs <- do.call(paste0, expand.grid(rep(list(c("A", "g", "N", "R")), 4), stringsAsFactors = FALSE)) # two windows each
    with_n <- grepl("N", seqs)
    na_policy <- function(seqs, ...) gseq.pwm(seqs, io_pssm, ..., neutral_chars = "N", neutral_chars_policy = "na")
    for (multitask in c(TRUE, FALSE)) {
        withr::local_options(gmultitasking = multitask)
        for (mode in c("lse", "max", "count", "pos")) {
            for (strand in c(0, 1, -1)) {
                for (skip_gaps in c(TRUE, FALSE)) {
                    args <- list(mode = mode, bidirect = strand == 0, strand = strand, skip_gaps = skip_gaps, score.thresh = -5)
                    res <- do.call(na_policy, c(list(seqs), args))
                    expect_true(all(is.na(res[with_n])), info = paste(mode, strand, skip_gaps))
                    expect_identical(res[!with_n], do.call(gseq.pwm, c(list(seqs[!with_n], io_pssm), args)))
                }
            }
        }
    }
    expect_true(is.na(na_policy("RA-N", mode = "max")))
    expect_identical(na_policy("ACGRAN", mode = "count", score.thresh = -5), NA_real_) # one such window is enough
    # no scanned window holds it
    expect_identical(na_policy("NACG", mode = "max", start_pos = 2), gseq.pwm("ACG", io_pssm, "max"))
    for (policy in c("average", "log_quarter")) {
        expect_identical(gseq.pwm(c("RAN", "NAR"), io_pssm, "max", neutral_chars = "N", neutral_chars_policy = policy), c(-Inf, -Inf))
    }
})

test_that("empty results have the shape of the others", {
    for (multitask in c(TRUE, FALSE)) {
        withr::local_options(gmultitasking = multitask)
        expect_identical(gseq.pwm(character(0), io_pssm, "pos", return_strand = TRUE), data.frame(pos = integer(0), strand = integer(0)))
        expect_identical(gseq.pwm(character(0), io_pssm, "pos"), integer(0))
        expect_identical(gseq.pwm(character(0), io_pssm, "max"), numeric(0))
    }
    local_seq_db()
    some <- gseq.pwm_edits(gintervals(1, 0, 100), io_pssm, -1.2)
    none <- gseq.pwm_edits(gintervals(1, 0, 20), io_pssm, 5)
    expect_equal(nrow(none), 0)
    expect_identical(names(none), names(some))
})

test_that("gseq.pwm_edits clips an interval named by an alias at the end of the chromosome", {
    local_seq_db(sizes = c(chr1 = 1000, chr2 = 100))
    by_name <- function(chrom) {
        res <- gseq.pwm_edits(data.frame(chrom = chrom, start = 900, end = 1000), io_pssm, -1.2)
        res$chrom <- NULL
        res
    }
    expect_identical(by_name("1"), by_name("chr1"))
    expect_gt(nrow(by_name("1")), 0)
})

test_that("a potts virtual track takes e, J and pairs as arguments", {
    local_seq_db()
    model <- list(e = io_pssm, J = list(matrix(1:16 / 10, 4, 4)), pairs = matrix(1:2, 1), intercept = 0)
    withr::defer(for (v in c("by_args", "by_params", "shifted")) gvtrack.rm(v))
    gvtrack.create("by_args", NULL, "potts", e = model$e, J = model$J, pairs = model$pairs, intercept = 0)
    gvtrack.create("by_params", NULL, "potts", params = model)
    expect_identical(gvtrack.info("by_args"), gvtrack.info("by_params"))
    gvtrack.create("shifted", NULL, "potts", e = model$e, J = model$J, pairs = model$pairs, intercept = 0, eshift = 50)
    expect_identical(gvtrack.info("shifted")$itr$eshift, 50)
    expect_identical(gvtrack.info("shifted")$params, gvtrack.info("by_params")$params)
})

test_that("gintervals.to_mat labels coordinates over 2^31", {
    df <- data.frame(chrom = "chr1", start = c(10, 2^31), end = c(20, 2^31 + 100000), v = 1:2)
    expect_identical(rownames(gintervals.to_mat(df)), c("chr1:10-20", "chr1:2147483648-2147583648"))
    long <- strrep("c", 300)
    df$chrom <- long
    expect_identical(rownames(gintervals.to_mat(df))[1], paste0(long, ":10-20"))
})
