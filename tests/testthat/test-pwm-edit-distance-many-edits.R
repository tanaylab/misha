create_isolated_test_db()

# The pwm edit-distance virtual tracks where a window needs 5 or more edits, or the motif is long. The counts are
# compared with the fewest substitutions found by sorting each window's gains.

many_edits_start <- 10000
many_edits_n <- 600

many_edits_case <- function(width, direction, edits) {
    pssm <- matrix(rgamma(4 * width, 0.5), width, dimnames = list(NULL, c("A", "C", "G", "T")))
    pssm <- pssm / rowSums(pssm)
    logp <- log((pssm + 0.01) / rowSums(pssm + 0.01))
    sign <- if (direction == "above") 1 else -1
    logp <- sign * logp
    seq <- toupper(gseq.extract(gintervals(1, many_edits_start, many_edits_start + many_edits_n + width - 1)))
    code <- match(strsplit(seq, "")[[1]], c("A", "C", "G", "T"))
    stopifnot(!anyNA(code))
    col_max <- apply(logp, 1, max)
    # the strand's score, and what its 1, 2, ... largest gains add up to
    readings <- lapply(c(1, -1), function(strand) {
        lapply(seq_len(many_edits_n), function(i) {
            w <- code[i:(i + width - 1)]
            if (strand == -1) w <- rev(5 - w)
            cur <- logp[cbind(seq_len(width), w)]
            list(score = sum(cur), gains = cumsum(sort(col_max - cur, decreasing = TRUE)))
        })
    })
    reach <- sapply(unlist(readings, recursive = FALSE), function(r) r$score + mean(r$gains[edits - 0:1]))
    need_for <- median(reach)
    counts <- sapply(readings, sapply, function(r) {
        need <- need_for - r$score
        k <- if (need <= 0) 0 else sum(r$gains < need) + 1
        if (k > width) NA_real_ else k
    })
    list(pssm = pssm, thresh = sign * need_for, counts = counts)
}

many_edits_extract <- function(func, iterator, ...) {
    gvtrack.create("e", NULL, func = func, prior = 0.01, ...)
    withr::defer(gvtrack.rm("e"))
    as.numeric(gextract("e", gintervals(1, many_edits_start, many_edits_start + many_edits_n), iterator = iterator)$e)
}

na_for_nan <- function(x) replace(x, is.na(x), NA_real_)

test_that("pwm.edit_distance is right for any max_edits and motif length", {
    withr::local_seed(60427)
    for (args in list(c(12, 5), c(20, 7), c(40, 9), c(64, 15), c(85, 25), c(100, 30), c(150, 40))) {
        for (direction in c("above", "below")) {
            case <- many_edits_case(args[1], direction, args[2])
            expect_gte(max(case$counts, na.rm = TRUE), 5) # the comparison covers counts of 5 and more
            for (cap in list(NULL, 1, 4, 5, 6, 10, 20, args[2])) {
                for (strand in c(1, -1)) {
                    expected <- case$counts[, if (strand == 1) 1 else 2]
                    if (!is.null(cap)) expected[expected > cap] <- NA
                    got <- many_edits_extract("pwm.edit_distance", 1,
                        pssm = case$pssm, score.thresh = case$thresh, max_edits = cap,
                        bidirect = FALSE, strand = strand, direction = direction
                    )
                    expect_identical(na_for_nan(got), as.numeric(expected),
                        info = paste("motif", args[1], direction, "max_edits", cap, "strand", strand)
                    )
                }
            }
        }
    }
})

test_that("pwm.edit_distance, its position and pwm.max.edit_distance agree with the counts of the windows", {
    withr::local_seed(60427)
    size <- 40
    for (args in list(c(12, 5), c(40, 9), c(100, 30))) {
        case <- many_edits_case(args[1], "above", args[2])
        for (cap in list(NULL, 5, 9, 35)) {
            counts <- case$counts
            if (!is.null(cap)) counts[counts > cap] <- NA
            blocks <- split(seq_len(many_edits_n), (seq_len(many_edits_n) - 1) %/% size)
            # window by window, forward strand first
            values <- lapply(blocks, function(i) as.vector(t(counts[i, ])))
            run <- function(func, ...) {
                many_edits_extract(func, size, pssm = case$pssm, bidirect = TRUE, ...)
            }
            edits <- function(func) run(func, score.thresh = case$thresh, max_edits = cap)

            best <- sapply(values, function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE))
            expect_equal(na_for_nan(edits("pwm.edit_distance")), unname(best))
            pos <- sapply(values, function(v) {
                if (all(is.na(v))) {
                    return(NA_real_)
                }
                j <- which.min(v) - 1
                (j %/% 2 + 1) * (if (j %% 2) -1 else 1)
            })
            expect_equal(na_for_nan(edits("pwm.edit_distance.pos")), unname(pos))
            top <- run("pwm.max.pos")
            at_top <- mapply(function(v, p) v[2 * (abs(p) - 1) + (p < 0) + 1], values, top)
            expect_equal(na_for_nan(edits("pwm.max.edit_distance")), as.numeric(unname(at_top)))
        }
    }
})

test_that("max_edits far above the motif length is no limit", {
    withr::local_seed(60427)
    case <- many_edits_case(12, "above", 5)
    for (max_indels in 0:3) {
        run <- function(cap) {
            many_edits_extract("pwm.edit_distance", 20,
                pssm = case$pssm, score.thresh = case$thresh, max_edits = cap,
                max_indels = max_indels, bidirect = FALSE, strand = 1
            )
        }
        for (cap in c(15, 1e6, .Machine$integer.max)) {
            expect_identical(run(cap), run(NULL))
        }
    }
})
