create_isolated_test_db()

# The pwm edit-distance functions far from the threshold (the lse ones, below), and at the motif's best score.

extremes_start <- 10000

extremes_codes <- function(size) {
    seq <- toupper(gseq.extract(gintervals(1, extremes_start, extremes_start + size)))
    code <- match(strsplit(seq, "")[[1]], c("A", "C", "G", "T"))
    stopifnot(!anyNA(code))
    code
}

# windows x columns
extremes_windows <- function(code, width) {
    t(sapply(seq_len(length(code) - width + 1), function(i) code[i:(i + width - 1)]))
}

extremes_extract <- function(func, size, iterator, ...) {
    gvtrack.create("e", NULL, func = func, ...)
    withr::defer(gvtrack.rm("e"))
    x <- as.numeric(gextract("e", gintervals(1, extremes_start, extremes_start + size), iterator = iterator)$e)
    replace(x, is.na(x), NA_real_)
}

sharp_pssm <- function(width, low) {
    pssm <- matrix(low * runif(4 * width, 1, 3), width, dimnames = list(NULL, c("A", "C", "G", "T")))
    pssm[cbind(seq_len(width), sample(4, width, TRUE))] <- 1
    pssm / rowSums(pssm)
}

test_that("pwm.edit_distance.lse below of one window is its edit distance, however far the threshold is", {
    withr::local_seed(60427)
    width <- 20
    size <- 300
    windows <- extremes_windows(extremes_codes(size + width - 1), width)
    for (low in c(1e-3, 1e-6, 1e-12, 1e-20)) {
        pssm <- sharp_pssm(width, low)
        logp <- log(pssm)
        score <- mean(apply(windows, 1, function(w) sum(logp[cbind(seq_len(width), w)])))
        lowest <- sum(apply(logp, 1, min))
        for (share in c(0.5, 0.9, 0.99)) {
            run <- function(func) {
                extremes_extract(func, size, 1,
                    pssm = pssm, prior = 0, bidirect = FALSE, strand = 1, direction = "below",
                    score.thresh = score + share * (lowest - score)
                )
            }
            expected <- run("pwm.edit_distance")
            expect_false(anyNA(expected))
            expect_identical(run("pwm.edit_distance.lse"), expected)
        }
    }
})

test_that("pwm.edit_distance.lse below of several windows is right against all the words", {
    withr::local_seed(60427)
    width <- 3
    n_windows <- 4
    size <- 300
    span <- width + n_windows - 1
    words <- as.matrix(do.call(expand.grid, rep(list(1:4), span)))
    code <- extremes_codes(size + span)
    for (low in c(1e-6, 1e-9)) {
        pssm <- sharp_pssm(width, low)
        logp <- log(pssm)
        score <- function(w) rowSums(sapply(seq_len(width), function(j) logp[j, w[, j]]))
        fwd <- sapply(seq_len(n_windows), function(i) score(words[, i:(i + width - 1)]))
        rev <- sapply(seq_len(n_windows), function(i) score(5 - words[, (i + width - 1):i]))
        for (bidirect in c(FALSE, TRUE)) {
            scores <- if (bidirect) cbind(fwd, rev) else fwd
            top <- apply(scores, 1, max)
            lse <- top + log(rowSums(exp(scores - top)))
            levels <- sort(unique(lse))
            i <- floor(0.05 * length(levels))
            i <- i + which.max(diff(levels[i:(i + 50)])) - 1
            thresh <- mean(levels[i + 0:1])
            good <- t(words[lse <= thresh, , drop = FALSE])
            fewest <- sapply(seq(1, size, n_windows), function(s) min(colSums(good != code[s:(s + span - 1)])))
            got <- extremes_extract("pwm.edit_distance.lse", size, n_windows,
                pssm = pssm, prior = 0, bidirect = bidirect, strand = 1, direction = "below", score.thresh = thresh
            )
            # exhaustive up to 2 edits; beyond, the search is a heuristic that may need more, never fewer
            few <- fewest <= 2
            expect_gt(sum(few), 20)
            expect_equal(got[few], as.numeric(fewest[few]))
            expect_true(all(got[!few] >= fewest[!few]))
        }
    }
})

test_that("a threshold at the motif's best score needs the best base in every column", {
    withr::local_seed(60427)
    size <- 200
    for (width in c(6, 12, 20, 40, 100)) {
        windows <- extremes_windows(extremes_codes(size + width - 1), width)
        seqs <- apply(windows, 1, function(w) paste(c("A", "C", "G", "T")[w], collapse = ""))
        for (rep in 1:2) {
            pssm <- matrix(rgamma(4 * width, 0.5), width, dimnames = list(NULL, c("A", "C", "G", "T")))
            pssm <- pssm / rowSums(pssm)
            logp <- log((pssm + 0.01) / rowSums(pssm + 0.01))
            for (direction in c("above", "below")) {
                best <- if (direction == "above") max.col(logp, "first") else max.col(-logp, "first")
                missing <- as.numeric(rowSums(t(t(windows) != best)))
                consensus <- paste(c("A", "C", "G", "T")[best], collapse = "")
                # the same score, summed in double and in single precision
                for (thresh in c(
                    sum(logp[cbind(seq_len(width), best)]),
                    gseq.pwm(consensus, pssm, prior = 0.01, mode = "max", bidirect = FALSE, strand = 1)
                )) {
                    run <- function(func, ...) {
                        extremes_extract(func, size, 1,
                            pssm = pssm, prior = 0.01, bidirect = FALSE, strand = 1,
                            direction = direction, score.thresh = thresh, ...
                        )
                    }
                    for (cap in list(NULL, 4, 9, width)) {
                        expected <- missing
                        if (!is.null(cap)) expected[expected > cap] <- NA
                        expect_identical(run("pwm.edit_distance", max_edits = cap), expected)
                        edits <- gseq.pwm_edits(seqs, pssm,
                            score.thresh = thresh, prior = 0.01, max_edits = cap,
                            bidirect = FALSE, strand = 1, direction = direction
                        )
                        edits <- edits[!duplicated(edits$seq_idx), ]
                        got <- rep(NA_real_, size)
                        got[edits$seq_idx] <- edits$n_edits
                        expect_identical(got, expected)
                    }
                    if (width <= 12) {
                        expect_identical(run("pwm.edit_distance.lse"), missing)
                        for (max_indels in 1:3) {
                            free <- run("pwm.edit_distance", max_indels = max_indels)
                            expect_true(all(free <= missing))
                            capped <- run("pwm.edit_distance", max_indels = max_indels, max_edits = 3)
                            expect_identical(capped, replace(free, free > 3, NA))
                        }
                    }
                }
            }
        }
    }
})
