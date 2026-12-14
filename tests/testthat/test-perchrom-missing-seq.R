# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

load_test_db()

test_that("sequence virtual tracks on a per-chromosome database without the .seq file of a chromosome", {
    local_db_state()
    make_root <- function(with_chr2) {
        root <- withr::local_tempdir(.local_envir = parent.frame(2))
        dir.create(file.path(root, "tracks"))
        dir.create(file.path(root, "seq"))
        writeLines(c("chr1\t40", "chr2\t40", "chr3\t40"), file.path(root, "chrom_sizes.txt"))
        seqs <- c(chr1 = "ACGTacgtCGGCATTAcgcgACGTTTGGCCAAacgtNNCG", chr2 = "CGCGCGCGcgcgcgcgAAAAAAAAccccGGGGTTTTACGT", chr3 = "ttttGGGGCGATCGATcgatACGTACGTNNNNCGCGaaaa")
        for (chrom in names(seqs)) {
            if (with_chr2 || chrom != "chr2") writeChar(seqs[[chrom]], file.path(root, "seq", paste0(chrom, ".seq")), eos = NULL)
        }
        root
    }
    full <- make_root(TRUE)
    miss <- make_root(FALSE)
    pssm <- matrix(c(.7, .1, .1, .1, .1, .1, .7, .1, .1, .7, .1, .1), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
    specs <- list(
        kc = list("kmer.count", list(kmer = "CA", strand = 0), 0),
        kc1 = list("kmer.count", list(kmer = "CA", strand = 1), 0),
        kf = list("kmer.frac", list(kmer = "CA"), 0),
        mc = list("masked.count", list(), NaN),
        mf = list("masked.frac", list(), NaN),
        pw = list("pwm", list(pssm = pssm, bidirect = TRUE, extend = TRUE, prior = 0.01), NaN),
        pmx = list("pwm.max", list(pssm = pssm, bidirect = TRUE, extend = TRUE, prior = 0.01), NaN),
        pc = list("pwm.count", list(pssm = pssm, bidirect = TRUE, extend = TRUE, prior = 0.01, score.thresh = -4), NaN)
    )
    # chr2 first and again after other chromosomes, from position 0 and further on, twice in a row
    iv <- data.frame(
        chrom = c("chr2", "chr2", "chr2", "chr1", "chr2", "chr3", "chr1", "chr2", "chr2"),
        start = c(0, 0, 10, 0, 0, 5, 20, 20, 0),
        end = c(10, 10, 20, 10, 10, 15, 30, 30, 10)
    )
    for (mt in c(FALSE, TRUE)) {
        withr::local_options(gmultitasking = mt, gmax.processes = 4, gmin.scope4process = 1)
        for (name in names(specs)) {
            s <- specs[[name]]
            gsetroot(full)
            do.call(gvtrack.create, c(list(name, NULL, s[[1]]), s[[2]]))
            want <- gextract(name, iv, iterator = iv)[[name]]
            gsetroot(miss)
            do.call(gvtrack.create, c(list(name, NULL, s[[1]]), s[[2]]))
            res <- gextract(name, iv, iterator = iv)
            got <- res[[name]]
            on2 <- res$chrom == "chr2"
            expect_equal(got[!on2], want[!on2], info = paste(name, mt))
            expect_equal(got[on2], rep(s[[3]], sum(on2)), info = paste(name, mt))
            expect_equal(gextract(name, gintervals.all(), iterator = 5)[[name]][rep(c(FALSE, TRUE, FALSE), each = 8)], rep(s[[3]], 8), info = paste(name, mt))
        }
    }
})
