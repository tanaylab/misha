create_isolated_test_db()

# gseq.pwm(mode = "scores") scores every window of a sequence; it has to give, bit for bit,
# what the pwm virtual track gives at iterator = 1 with extend = TRUE.

# Re-roots into a database of its own in one test; hand this process's overlay back to the
# next file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

scores_pssm5 <- function() {
    m <- matrix(c(
        0.70, 0.10, 0.15, 0.05,
        0.05, 0.60, 0.25, 0.10,
        0.10, 0.15, 0.65, 0.10,
        0.20, 0.10, 0.10, 0.60,
        0.55, 0.20, 0.15, 0.10
    ), ncol = 4, byrow = TRUE)
    colnames(m) <- c("A", "C", "G", "T")
    m
}

scores_pssm12 <- function() {
    set.seed(7)
    m <- matrix(runif(48, 0.05, 1), ncol = 4)
    m <- m / rowSums(m)
    colnames(m) <- c("A", "C", "G", "T")
    m
}

# The vtrack values and the gseq.pwm() scores over the same interval; extra sequence past the
# end gives the windows anchored near it their full context, as the track has it.
scores_vs_track <- function(pssm, iv, prior, bidirect, strand, csize) {
    gvtrack.create("v", NULL, "pwm",
        pssm = pssm, prior = prior, bidirect = bidirect, strand = strand, extend = TRUE
    )
    on.exit(gvtrack.rm("v"))
    x <- gextract("v", iv, iterator = 1)$v
    n <- iv$end - iv$start
    s <- gseq.extract(gintervals(iv$chrom, iv$start, min(iv$end + nrow(pssm) - 1, csize)))
    y <- gseq.pwm(s, pssm,
        mode = "scores", bidirect = bidirect, strand = strand, prior = prior,
        end_pos = n, extend = TRUE
    )[[1]][seq_len(n)]
    list(x = x, y = y)
}

test_that("scores equal the pwm vtrack at iterator 1", {
    sizes <- gintervals.all()
    csize <- sizes$end[1]
    ivs <- list(
        gintervals(1, 1000, 1400),
        gintervals(2, 50000, 50300),
        gintervals(1, csize - 300, csize)
    )
    for (prior in c(0, 0.01)) {
        for (cfg in list(c(TRUE, 1), c(FALSE, 1), c(FALSE, -1))) {
            for (pssm in list(scores_pssm5(), scores_pssm12())) {
                for (iv in ivs) {
                    cs <- sizes$end[sizes$chrom == iv$chrom]
                    r <- scores_vs_track(pssm, iv, prior, as.logical(cfg[1]), cfg[2], cs)
                    expect_identical(r$y, r$x)
                }
            }
        }
    }
})

test_that("scores give -Inf on windows holding N, as the track does", {
    root <- tempfile("scores_n_")
    dir.create(root)
    dir.create(file.path(root, "tracks"))
    dir.create(file.path(root, "seq"))
    sq <- paste0(strrep("ACGTTGCA", 5), "NNN", strrep("TTGACCAG", 5))
    writeLines(sprintf("chr1\t%d", nchar(sq)), file.path(root, "chrom_sizes.txt"))
    writeBin(charToRaw(sq), file.path(root, "seq", "chr1.seq"))
    gsetroot(root)
    tryCatch(remove_all_vtracks(), error = function(e) NULL)

    pssm <- scores_pssm5()
    for (prior in c(0, 0.01)) {
        for (cfg in list(c(TRUE, 1), c(FALSE, 1), c(FALSE, -1))) {
            bd <- as.logical(cfg[1])
            r <- scores_vs_track(pssm, gintervals(1, 0, nchar(sq)), prior, bd, cfg[2], nchar(sq))
            expect_identical(r$y, r$x)
            expect_true(all(r$y[37:43] == -Inf))
        }
    }
})

test_that("scores respect start_pos, end_pos and extend", {
    s <- "acgtACGTac"
    pssm <- matrix(c(
        0.7, 0.1, 0.1, 0.1,
        0.1, 0.7, 0.1, 0.1,
        0.1, 0.1, 0.7, 0.1,
        0.1, 0.1, 0.1, 0.7
    ), ncol = 4, byrow = TRUE)
    colnames(pssm) <- c("A", "C", "G", "T")
    cases <- list(
        list(args = list(), idx = 1:7),
        list(args = list(start_pos = 3, end_pos = 8), idx = 3:5),
        list(args = list(start_pos = 3, end_pos = 8, extend = TRUE), idx = 3:7),
        list(args = list(start_pos = 3, end_pos = 8, extend = 1L), idx = 3:6)
    )
    for (cfg in list(c(TRUE, 1), c(FALSE, 1), c(FALSE, -1))) {
        bd <- as.logical(cfg[1])
        for (cs in cases) {
            v <- do.call(gseq.pwm, c(
                list(s, pssm, mode = "scores", bidirect = bd, strand = cfg[2]), cs$args
            ))[[1]]
            expect_identical(which(!is.nan(v)), cs$idx)
            for (i in cs$idx) {
                expect_equal(
                    v[i],
                    gseq.pwm(substr(s, i, i + 3), pssm, mode = "lse", bidirect = bd, strand = cfg[2]),
                    tolerance = 1e-5
                )
            }
        }
    }
})

test_that("scores return one NaN-padded vector per sequence", {
    pssm <- scores_pssm5()
    f <- function() gseq.pwm(c(a = "ACGTACGT", b = "AC", c = NA), pssm, mode = "scores")
    withr::local_options(gmultitasking = FALSE)
    r <- f()
    expect_type(r, "list")
    expect_named(r, c("a", "b", "c"))
    expect_equal(lengths(r, use.names = FALSE), c(8L, 2L, 1L))
    expect_true(all(is.nan(r$b)))
    expect_identical(r$c, NA_real_)
    # Force forking, so a route through the multitask entry would show
    withr::with_options(
        list(gmultitasking = TRUE, gmax.processes = 2, gmin.seqs.work4process = 0),
        expect_identical(f(), r)
    )
    expect_identical(gseq.pwm(character(0), pssm, mode = "scores"), list())
})

test_that("scores refuse spatial weights, neutral_chars and gap characters", {
    pssm <- scores_pssm5()
    expect_error(gseq.pwm("ACGTACGT", pssm, mode = "scores", spat.factor = c(1, 2)), "mode = \"scores\"", fixed = TRUE)
    expect_error(gseq.pwm("ACGTACGT", pssm, mode = "scores", neutral_chars = "N"), "mode = \"scores\"", fixed = TRUE)
    expect_error(gseq.pwm("AC-GTACGT", pssm, mode = "scores"), "mode = \"scores\"", fixed = TRUE)
    v <- gseq.pwm("AC-GTACGT", pssm, mode = "scores", skip_gaps = FALSE)[[1]]
    expect_true(all(v[1:3] == -Inf))
    expect_true(all(is.finite(v[4:5])))
})
