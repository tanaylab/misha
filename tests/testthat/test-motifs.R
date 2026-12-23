create_isolated_test_db()

test_that("gtrack.create_pwm_energy works", {
    tmptrack <- paste0("test.tmptrack_", sample(1:1e9, 1))
    allgenome <- .misha$ALLGENOME
    .misha$ALLGENOME[[1]]$end <- 1000000
    .misha$ALLGENOME[[2]]$end1 <- 1000000
    .misha$ALLGENOME[[2]]$end2 <- 1000000
    gtrack.rm(tmptrack, force = TRUE)
    withr::defer(gtrack.rm(tmptrack, force = TRUE))
    gtrack.create_pwm_energy(tmptrack, "", "misha_motifs", 0, 0.02, iterator = 50)
    r <- gextract(tmptrack, .misha$ALLGENOME, colnames = "test.tmptrack")
    dir <- file.path(.misha$GROOT, "pssms")
    pssm <- utils::read.table(file.path(dir, "misha_motifs.data"), col.names = c("id", "pos", "A", "C", "G", "T"))
    pssm <- as.matrix(pssm[pssm$id == 0, c("A", "C", "G", "T")])
    bidirect <- utils::read.table(file.path(dir, "misha_motifs.key"))[1, 3] == 1
    gvtrack.create("motif_vt", NULL, "pwm", pssm = pssm, prior = 0.02, bidirect = bidirect)
    withr::defer(gvtrack.rm("motif_vt"))
    vt <- gextract("motif_vt", .misha$ALLGENOME, iterator = 50)
    .misha$ALLGENOME <- allgenome
    # _v2: since 5.15.0 a window holding N (or another non-ACGT base) is not scored. The snapshot is from before
    # the rows (some sum to 0.998) were divided by their sums, hence the tolerance.
    expect_regression(r, "gtrack.create_pwm_energy_v2", tolerance = 1e-4)
    vt$motif_vt[is.infinite(vt$motif_vt)] <- NaN
    expect_equal(r$test.tmptrack, vt$motif_vt, tolerance = 1e-6)
})

test_that("gtrack.create_pwm_energy multitasking matches sequential on an indexed database", {
    # gtrack.create_pwm_energy used to open the genome sequence before forking, and forked
    # processes share the file offset of an inherited descriptor -- on an indexed database, where
    # set_seqdir() opens genome.seq immediately, the workers then handed each other's bytes back.
    # Reproducing the race needs slow (networked) reads, so this test is a structural guard on the
    # multitasking path rather than a reliable detector; see the warning in GenomeSeqFetch.h.
    test_fasta <- tempfile(fileext = ".fasta")
    set.seed(17)
    seqs <- vapply(1:8, function(i) paste(sample(c("A", "C", "G", "T"), 2e5, replace = TRUE), collapse = ""), character(1))
    cat(paste0(">chr", seq_along(seqs), "\n", seqs, "\n", collapse = ""), file = test_fasta)

    test_db <- tempfile()
    original_groot <- .misha$GROOT
    withr::defer({
        # don't leave GROOT pointing at the temporary DB we are about to delete
        if (!is.null(original_groot) && dir.exists(original_groot)) {
            suppressMessages(gdb.init(original_groot))
        }
        unlink(test_db, recursive = TRUE)
        unlink(test_fasta)
    })

    withr::with_options(list(gmulticontig.indexed_format = TRUE), {
        gdb.create(groot = test_db, fasta = test_fasta, verbose = FALSE)
        gdb.init(test_db)

        dir.create(file.path(test_db, "pssms"), showWarnings = FALSE)
        file.copy(
            list.files(file.path(shared_test_db_path(), "pssms"), full.names = TRUE),
            file.path(test_db, "pssms")
        )

        energies <- function(multitasking) {
            track <- paste0("pwmE", if (multitasking) "par" else "ser")
            withr::with_options(list(gmultitasking = multitasking), {
                gtrack.create_pwm_energy(track, "", "misha_motifs", 0, 0.02, iterator = 50)
            })
            on.exit(gtrack.rm(track, force = TRUE))
            gextract(track, gintervals.all(), colnames = "v")$v
        }

        expect_equal(energies(TRUE), energies(FALSE))
    })
})

test_that("gtrack.create_pwm_energy gives the pwm virtual track for PSSM rows that do not sum to 1", {
    local_db_state()
    gdb.init_examples()
    withr::local_seed(60427)
    bases <- c("A", "C", "G", "T")
    pssm <- round(matrix(rgamma(24, 0.4) * 3, 6, dimnames = list(NULL, bases)), 6)
    write_pssm <- function(m, bidirect) {
        dir <- file.path(.misha$GROOT, "pssms")
        writeLines(paste("7", "motif", bidirect, sep = "\t"), file.path(dir, "raw.key"))
        writeLines(sprintf("7\t%d\t%.6f\t%.6f\t%.6f\t%.6f", seq_len(nrow(m)) - 1, m[, 1], m[, 2], m[, 3], m[, 4]), file.path(dir, "raw.data"))
    }
    scope <- gintervals("chr1", 0, 5000)
    size <- 100
    s <- toupper(gseq.extract(gintervals("chr1", 0, 5000 + nrow(pssm) - 1)))
    codes <- match(strsplit(s, "")[[1]], bases)
    for (prior in c(0.01, 0.3)) {
        # rows to probabilities, then the prior
        p <- pssm / rowSums(pssm) + prior
        logp <- log(p / rowSums(p))
        L <- nrow(pssm)
        fwd <- rowSums(sapply(1:L, function(j) logp[j, ][codes[seq_len(5000) + j - 1]]))
        rev <- rowSums(sapply(1:L, function(j) logp[L + 1 - j, ][5 - codes[seq_len(5000) + j - 1]]))
        for (bidirect in 0:1) {
            write_pssm(pssm, bidirect)
            scores <- if (bidirect) log(exp(fwd) + exp(rev)) else fwd
            expected <- as.numeric(tapply(scores, (seq_along(scores) - 1) %/% size, function(x) log(sum(exp(x)))))
            gvtrack.create("vt", NULL, "pwm", pssm = pssm, prior = prior, bidirect = bidirect == 1)
            for (multitask in c(FALSE, TRUE)) {
                withr::local_options(gmultitasking = multitask)
                gtrack.create_pwm_energy("energy", "", "raw", 7, prior, iterator = size)
                r <- gextract("energy", "vt", scope, iterator = size)
                gtrack.rm("energy", force = TRUE)
                expect_equal(r$energy, expected, tolerance = 1e-5)
                expect_equal(r$energy, r$vt, tolerance = 1e-5)
            }
        }
    }

    # a row of zeros is refused, as by the virtual track
    pssm[3, ] <- 0
    write_pssm(pssm, 1)
    for (multitask in c(FALSE, TRUE)) {
        withr::local_options(gmultitasking = multitask)
        expect_error(gtrack.create_pwm_energy("energy", "", "raw", 7, 0.01, iterator = size), "row 3 sums to 0")
    }
    expect_false(gtrack.exists("energy"))
})
