# Edit counts with a PSSM that holds zeros and prior = 0: a zero scores -Inf. The fewest substitutions are found here
# by scoring every word of the sequence's length.

BASES <- c("A", "C", "G", "T")

zeros_pssm <- function(width) {
    pssm <- matrix(rgamma(4 * width, 0.7), width, dimnames = list(NULL, BASES))
    pssm[runif(4 * width) < 0.3] <- 0
    pssm[rowSums(pssm) == 0, "A"] <- 1
    pssm / rowSums(pssm)
}

# all words of a length as base codes 1-4, one row per word, the last base changing fastest
all_words <- function(len) {
    as.matrix(rev(expand.grid(rep(list(1:4), len))))
}

# the score of one reading of the windows that start at column "at" of the words
word_scores <- function(words, pssm, at = 1, reverse = FALSE) {
    logp <- log(pssm)
    width <- nrow(pssm)
    scores <- 0
    for (i in seq_len(width)) {
        base <- words[, at + i - 1]
        scores <- scores + if (reverse) logp[cbind(width + 1 - i, 5 - base)] else logp[cbind(i, base)]
    }
    unname(scores)
}

# the fewest substitutions from each word to one of those with ok
fewest_subs <- function(words, ok) {
    if (!any(ok)) {
        return(rep(NA_real_, nrow(words)))
    }
    to <- t(words[ok, , drop = FALSE])
    unname(apply(words, 1, function(word) min(colSums(to != word))))
}

# a threshold between two finite scores, or below all of them
zeros_thresh <- function(scores, below_all) {
    scores <- sort(unique(round(scores[is.finite(scores)], 4)))
    if (below_all || length(scores) < 2) {
        return(scores[1] - 1)
    }
    i <- length(scores) %/% 2
    mean(scores[i + 0:1])
}

na <- function(x) ifelse(is.nan(x), NA_real_, x)

test_that("gseq.pwm_edits with direction = 'below' substitutes to the bases of probability 0", {
    pssm <- rbind(c(0.5, 0.5, 0, 0), c(0.3, 0.7, 0, 0))
    colnames(pssm) <- BASES
    res <- gseq.pwm_edits(c("AC", "AA", "AG"), pssm,
        score.thresh = -5, prior = 0, direction = "below", bidirect = FALSE, extend = FALSE
    )
    expect_equal(res$n_edits, c(1, 1, 0))
    expect_equal(res$score_after, rep(-Inf, 3))
    expect_equal(res$gain[1:2], c(-Inf, -Inf))
})

test_that("gseq.pwm_edits, pwm.edit_distance and pwm.n_mutations agree with a search over every word", {
    local_db_state()
    gdb.init_examples()
    withr::local_seed(60427)
    n <- 200
    iv <- gintervals("chr2", 2000 + 0:(n - 1), 2000 + 1:n)
    genome <- match(strsplit(toupper(gseq.extract(gintervals("chr2", 2000, 2000 + n + 10))), "")[[1]], BASES)

    for (case in 1:8) {
        width <- 2 + case %% 3
        pssm <- zeros_pssm(width)
        words <- all_words(width)
        seqs <- apply(words, 1, function(word) paste(BASES[word], collapse = ""))
        fwd <- word_scores(words, pssm)
        rev <- word_scores(words, pssm, reverse = TRUE)
        thresh <- zeros_thresh(fwd, below_all = case %% 4 == 0)
        window <- match(
            apply(embed(genome[seq_len(n + width - 1)], width)[, width:1], 1, function(word) {
                paste(BASES[word], collapse = "")
            }),
            seqs
        )
        for (direction in c("below", "above")) {
            passes <- function(x) if (direction == "below") x <= thresh else x >= thresh
            for (strand in c(0, 1, -1)) {
                info <- paste("case", case, direction, "strand", strand)
                ok <- if (strand == 1) {
                    passes(fwd)
                } else if (strand == -1) {
                    passes(rev)
                } else if (direction == "below") {
                    passes(fwd) & passes(rev)
                } else {
                    passes(fwd) | passes(rev)
                }
                edits <- fewest_subs(words, ok)
                args <- list(
                    pssm = pssm, score.thresh = thresh, prior = 0, direction = direction,
                    bidirect = strand == 0, strand = if (strand == 0) 1 else strand
                )

                res <- do.call(gseq.pwm_edits, c(list(seqs, extend = FALSE), args))
                expect_false(anyNA(res$n_edits))
                expect_false(any(is.nan(res$gain)), info = info)
                first <- res[!duplicated(res$seq_idx), ]
                got <- rep(NA_real_, length(seqs))
                got[first$seq_idx] <- first$n_edits
                expect_equal(got, edits, info = info)
                if (direction == "below") {
                    # mutated_seq is the window as the motif reads it
                    seen <- match(first$mutated_seq, seqs)
                    expect_equal(first$score_after, fwd[seen], tolerance = 1e-5, info = info)
                    expect_true(all(first$score_after <= thresh), info = info)
                }

                for (max_edits in 1:2) {
                    gvtrack.create("v", NULL, "pwm.edit_distance",
                        params = c(args, list(max_edits = max_edits, extend = TRUE))
                    )
                    got <- na(gextract("v", iv, iterator = iv)$v)
                    capped <- ifelse(edits <= max_edits, edits, NA_real_)
                    expect_equal(got, capped[window], info = info)
                }

                # with both strands "above", either strand may get there and the larger count is taken
                if (direction == "below" || strand != 0) {
                    single <- vapply(seq_along(seqs), function(i) {
                        sum(ok & colSums(t(words) != words[i, ]) == 1)
                    }, numeric(1))
                    single <- ifelse(ok, 0, ifelse(single > 0, single, NA_real_))
                    gvtrack.create("v", NULL, "pwm.n_mutations", params = c(args, list(extend = TRUE)))
                    expect_equal(na(gextract("v", iv, iterator = iv)$v), single[window], info = info)
                }
            }
        }
    }
})

test_that("with indels a base of probability 0 is a substitution and an insertion of its own", {
    pssm <- rbind(c(1, 0, 0, 0), c(0.6, 0.4, 0, 0), c(0.5, 0.5, 0, 0))
    colnames(pssm) <- BASES
    run <- function(seqs, ...) {
        gseq.pwm_edits(seqs, pssm,
            score.thresh = -10, prior = 0, direction = "below", bidirect = FALSE, extend = FALSE,
            max_indels = 1L, ...
        )
    }
    res <- run(c("AAC", "ACA", "ATA"))
    expect_equal(res$n_edits, c(1, 1, 0))
    expect_equal(res$score_after, rep(-Inf, 3))
})

test_that("pwm.edit_distance.lse with zeros agrees with a search over every sequence", {
    local_db_state()
    gdb.init_examples()
    withr::local_seed(60427)
    n <- 200
    width <- 3
    genome <- match(strsplit(toupper(gseq.extract(gintervals("chr2", 2000, 2000 + n + 10))), "")[[1]], BASES)
    for (case in 1:6) {
        size <- 1 + case %% 3
        pssm <- zeros_pssm(width)
        words <- all_words(width + size - 1)
        code <- function(x) drop((x - 1) %*% 4^((ncol(x) - 1):0)) + 1
        iv <- gintervals("chr2", 2000 + 0:(n - 1), 2000 + 0:(n - 1) + size)
        len <- ncol(words)
        window <- code(embed(genome[seq_len(n + len - 1)], len)[, len:1])
        thresh <- zeros_thresh(word_scores(all_words(width), pssm), below_all = case == 6)
        for (strand in c(0, 1, -1)) {
            total <- 0
            for (at in seq_len(size)) {
                if (strand >= 0) total <- total + exp(word_scores(words, pssm, at))
                if (strand <= 0) total <- total + exp(word_scores(words, pssm, at, reverse = TRUE))
            }
            for (direction in c("below", "above")) {
                ok <- if (direction == "below") log(total) <= thresh else log(total) >= thresh
                edits <- fewest_subs(words, ok)
                edits <- ifelse(edits <= 2, edits, NA_real_)
                gvtrack.create("v", NULL, "pwm.edit_distance.lse", params = list(
                    pssm = pssm, score.thresh = thresh, prior = 0, direction = direction, max_edits = 2,
                    bidirect = strand == 0, strand = if (strand == 0) 1 else strand, extend = TRUE
                ))
                expect_equal(na(gextract("v", iv, iterator = iv)$v), edits[window],
                    info = paste("case", case, direction, "strand", strand)
                )
            }
        }
    }
})

test_that("pwm.edit_distance.lse is exact at thresholds close to the best score of one substitution", {
    local_db_state()
    gdb.init_examples()
    withr::local_seed(60427)
    pssm <- matrix(0.1, 4, 4, dimnames = list(NULL, BASES)) + diag(0.6, 4)
    lse <- function(seqs) gseq.pwm(seqs, pssm, mode = "lse", bidirect = FALSE, extend = FALSE, prior = 0)
    n <- 0
    for (start in sample(400000, 60)) {
        iv <- gintervals(1, start, start + 30)
        ref <- toupper(gseq.extract(iv))
        if (grepl("[^ACGT]", ref)) next
        alts <- unlist(lapply(1:30, function(i) paste0(substr(ref, 1, i - 1), BASES, substring(ref, i + 1))))
        best <- max(lse(alts))
        if (best - lse(ref) < 0.05) next
        for (off in c(-3e-4, 3e-4)) {
            gvtrack.create("v", NULL, "pwm.edit_distance.lse",
                pssm = pssm, score.thresh = best + off, score.min = -Inf, bidirect = FALSE, extend = FALSE, prior = 0
            )
            expect_identical(gextract("v", iv, iterator = iv)$v == 1, off < 0, info = paste(start, off))
        }
        n <- n + 1
    }
    expect_gt(n, 20)
})
