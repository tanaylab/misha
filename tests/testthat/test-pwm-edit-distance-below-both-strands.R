# direction = "below" with bidirect = TRUE: a substitution changes both readings of a window and both must end up at
# or below the threshold. The fewest substitutions are found here by scoring every word of the motif's length.

both_strands_case <- function(width, quantile, alpha = 0.3, prior = 0.01) {
    pssm <- matrix(rgamma(4 * width, alpha), width, dimnames = list(NULL, c("A", "C", "G", "T")))
    pssm <- pssm / rowSums(pssm)
    letters <- do.call(expand.grid, rep(list(c("A", "C", "G", "T")), width))
    words <- do.call(paste0, letters)
    letters <- as.matrix(letters)
    fwd <- gseq.pwm(words, pssm, mode = "max", bidirect = FALSE, strand = 1, prior = prior)
    rev <- gseq.pwm(words, pssm, mode = "max", bidirect = FALSE, strand = -1, prior = prior)
    # between two scores, so that no word is at the threshold
    scores <- sort(unique(fwd))
    i <- floor(quantile * length(scores))
    thresh <- mean(scores[i + 0:1])
    fewest <- function(ok) {
        sapply(seq_along(words), function(i) {
            if (!any(ok)) NA_real_ else min(colSums(t(letters[ok, , drop = FALSE]) != letters[i, ]))
        })
    }
    list(
        pssm = pssm, prior = prior, thresh = thresh, words = words, fwd = fwd, rev = rev,
        edits = fewest(fwd <= thresh & rev <= thresh),
        # each strand on its own, and the larger of the two counts
        apart = pmax(fewest(fwd <= thresh), fewest(rev <= thresh))
    )
}

test_that("gseq.pwm_edits gives the fewest substitutions for both strands together", {
    withr::local_seed(60427)
    undercounted <- 0
    for (args in list(c(3, 0.5), c(4, 0.3), c(5, 0.7), c(4, 0.5), c(5, 0.2))) {
        case <- both_strands_case(args[1], args[2])
        run <- function(...) {
            gseq.pwm_edits(case$words, case$pssm,
                score.thresh = case$thresh, prior = case$prior,
                direction = "below", bidirect = TRUE, extend = FALSE, ...
            )
        }
        res <- run()
        first <- res[!duplicated(res$seq_idx), ]
        got <- rep(NA_real_, length(case$words))
        got[first$seq_idx] <- first$n_edits
        expect_equal(got, case$edits)
        undercounted <- undercounted + sum(case$apart < case$edits, na.rm = TRUE)

        # the reported edits: those of the forward reading, and both strands end up below
        expect_true(all(first$strand == 1))
        expect_equal(first$window_seq, case$words[first$seq_idx])
        mutated <- match(first$mutated_seq, case$words)
        expect_true(all(case$fwd[mutated] <= case$thresh & case$rev[mutated] <= case$thresh))
        expect_equal(first$score_before, case$fwd[first$seq_idx], tolerance = 1e-6)
        expect_equal(first$score_after, case$fwd[mutated], tolerance = 1e-6)
        changed <- mapply(function(a, b) sum(a != b), strsplit(first$window_seq, ""), strsplit(first$mutated_seq, ""))
        expect_equal(changed, first$n_edits)
        with_edits <- res[res$n_edits > 0, ]
        gains <- tapply(with_edits$gain, with_edits$seq_idx, sum)
        i <- match(names(gains), first$seq_idx)
        expect_equal(as.numeric(gains), first$score_after[i] - first$score_before[i], tolerance = 1e-5)

        # a window that needs more than max_edits is left out
        capped <- run(max_edits = 1L)
        expect_setequal(unique(capped$seq_idx), which(case$edits <= 1))
    }
    expect_gt(undercounted, 0)
})

test_that("the edit distance virtual tracks give the fewest substitutions for both strands together", {
    local_db_state()
    gdb.init_examples()
    withr::local_seed(60427)
    n <- 300
    start <- 2000
    for (args in list(c(5, 0.3), c(4, 0.5))) {
        width <- args[1]
        case <- both_strands_case(width, args[2], alpha = 0.25)
        seq <- toupper(gseq.extract(gintervals("chr2", start, start + n + width + 10)))
        window <- match(substring(seq, 1:(n + 11), width:(n + width + 10)), case$words)
        edits <- case$edits[window]
        for (func in c("pwm.edit_distance", "pwm.edit_distance.pos", "pwm.max.edit_distance")) {
            gvtrack.create(func, NULL, func,
                pssm = case$pssm, score.thresh = case$thresh, prior = case$prior,
                direction = "below", bidirect = TRUE, extend = TRUE
            )
        }
        gvtrack.create("best", NULL, "pwm.max.pos", pssm = case$pssm, prior = case$prior, bidirect = TRUE, extend = TRUE)
        for (size in c(1, 6)) {
            iv <- gintervals("chr2", seq(start, start + n - size, size), seq(start, start + n - size, size) + size)
            got <- gextract("pwm.edit_distance", "pwm.edit_distance.pos", "pwm.max.edit_distance", "best",
                intervals = iv, iterator = iv, colnames = c("n", "pos", "at_best", "best")
            )
            got <- got[order(got$intervalID), ]
            first <- iv$start - start
            per_bin <- lapply(first, function(i) edits[i + seq_len(size)])
            fewest <- sapply(per_bin, function(e) if (all(is.na(e))) NaN else min(e, na.rm = TRUE))
            expect_equal(got$n, fewest)
            expect_equal(got$pos, sapply(per_bin, function(e) if (all(is.na(e))) NaN else which.min(e)))
            expect_equal(got$at_best, edits[first + abs(got$best)])
        }
        expect_gt(sum(case$apart[window] < edits, na.rm = TRUE), 0)
    }
})

test_that("a strand that score.min leaves out does not have to end below the threshold", {
    local_db_state()
    gdb.init_examples()
    withr::local_seed(60427)
    iv <- gintervals("chr2", 2000:2299, 2001:2300)
    case <- both_strands_case(5, 0.3, alpha = 0.25)
    seq <- toupper(gseq.extract(gintervals("chr2", 2000, 2304)))
    window <- match(substring(seq, 1:300, 5:304), case$words)
    fwd <- case$fwd[window]
    rev <- case$rev[window]
    score_min <- unname(quantile(case$fwd, 0.6))
    expect_gt(score_min, case$thresh)
    expect_true(any(xor(fwd >= score_min, rev >= score_min)))

    create <- function(name, func, ...) {
        gvtrack.create(name, NULL, func,
            pssm = case$pssm, score.thresh = case$thresh, prior = case$prior, direction = "below", extend = TRUE, ...
        )
    }
    for (func in c("pwm.edit_distance", "pwm.max.edit_distance")) {
        create("both", func, bidirect = TRUE)
        create("fwd", func, bidirect = FALSE, strand = 1)
        create("rev", func, bidirect = FALSE, strand = -1)
        create("kept", func, bidirect = TRUE, score.min = score_min)
        got <- gextract("both", "fwd", "rev", "kept", iv, iterator = iv)
        got <- got[order(got$intervalID), ]
        expected <- ifelse(fwd >= score_min & rev >= score_min, got$both,
            ifelse(fwd >= score_min, got$fwd, ifelse(rev >= score_min, got$rev, NaN))
        )
        expect_equal(got$kept, expected, info = func)
    }
})
