create_isolated_test_db()

# chain entry `id`: blocks of `sizes`, separated by gaps of ds (source) and dt (target) bases
write_blocks_chain <- function(file, id, src, src_size, src_start, tgt, tgt_size, tgt_start, strand, sizes, ds, dt) {
    cat(sprintf(
        "chain %d %s %d + %d %d %s %d %s %d %d %d\n", 1000 + id, src, src_size, src_start, src_start + sum(sizes, ds),
        tgt, tgt_size, strand, tgt_start, tgt_start + sum(sizes, dt), id
    ), file = file, append = TRUE)
    n <- length(sizes)
    cat(c(sprintf("%d\t%d\t%d\n", sizes[-n], ds, dt), sprintf("%d\n\n", sizes[n])), sep = "", file = file, append = TRUE)
}

# The lifted pieces of `intervs` in plain R: every block of every chain cut by every interval
lift_pieces <- function(intervs, chains) {
    res <- list()
    for (ch in chains) {
        s <- ch$src_start + cumsum(c(0, head(ch$sizes, -1) + ch$ds))
        t <- ch$tgt_start + cumsum(c(0, head(ch$sizes, -1) + ch$dt))
        for (b in seq_along(s)) {
            for (i in which(intervs$chrom == ch$src)) {
                from <- max(s[b], intervs$start[i])
                to <- min(s[b] + ch$sizes[b], intervs$end[i])
                if (from >= to) next
                start <- t[b] + from - s[b]
                end <- t[b] + to - s[b]
                if (ch$strand == "-") {
                    fwd <- c(ch$tgt_size - end, ch$tgt_size - start)
                    start <- fwd[1]
                    end <- fwd[2]
                }
                res[[length(res) + 1]] <- data.frame(chrom = ch$tgt, start = start, end = end, intervalID = i, chain_id = ch$id, value = intervs$value[i])
            }
        }
    }
    do.call(rbind, res)
}

agg_plain <- function(p, agg, na.rm, min_n) {
    if (!na.rm && anyNA(p$value)) {
        return(NA_real_)
    }
    p <- p[!is.na(p$value), ]
    if (!is.null(min_n) && nrow(p) < min_n) {
        return(NA_real_)
    }
    if (agg == "count") {
        return(nrow(p))
    }
    if (!nrow(p)) {
        return(NA_real_)
    }
    v <- p$value[order(p$start, p$end, p$chain_id, p$intervalID)]
    switch(agg,
        first = v[1],
        last = v[length(v)],
        nth = v[2],
        mean = ,
        median = ,
        sum = ,
        min = ,
        max = match.fun(agg)(v),
        max(v) # the coverage aggregations: every piece covers the whole segment, ties go to the larger value
    )
}

# value, intervalID and chain_id of every base covered on `chrom`
bases_plain <- function(pieces, chrom, size, agg, na.rm, min_n) {
    p <- pieces[pieces$chrom == chrom, ]
    known <- function(x) if (length(unique(x)) == 1) x[1] else NA_real_
    res <- matrix(NaN, size, 4)
    breaks <- sort(unique(c(p$start, p$end)))
    for (k in seq_len(max(0, length(breaks) - 1))) {
        q <- p[p$start <= breaks[k] & p$end >= breaks[k + 1], ]
        if (nrow(q)) {
            row <- c(1, agg_plain(q, agg, na.rm, min_n), known(q$intervalID), known(q$chain_id))
            res[(breaks[k] + 1):breaks[k + 1], ] <- rep(row, each = breaks[k + 1] - breaks[k])
        }
    }
    res[is.na(res)] <- NA
    res
}

bases_of <- function(res, chrom, size) {
    res <- res[res$chrom == chrom, ]
    m <- matrix(NA_real_, size, 4)
    col <- function(name) if (is.null(res[[name]])) rep(NA_real_, nrow(res)) else as.numeric(res[[name]])
    for (i in seq_len(nrow(res))) {
        idx <- (res$start[i] + 1):res$end[i]
        stopifnot(all(is.na(m[idx, 1]))) # the pieces do not overlap
        m[idx, ] <- rep(c(1, col("value")[i], col("intervalID")[i], col("chain_id")[i]), each = length(idx))
    }
    m[is.na(m)] <- NA
    m
}

sorted_rows <- function(x) {
    x$chrom <- as.character(x$chrom)
    x <- x[do.call(order, unname(x)), ]
    rownames(x) <- NULL
    x
}

# touching pieces of the same interval and chain joined
merge_plain <- function(p) {
    p <- p[order(p$intervalID, p$chain_id, p$chrom, p$start), ]
    n <- nrow(p)
    joined <- c(FALSE, p$intervalID[-1] == p$intervalID[-n] & p$chain_id[-1] == p$chain_id[-n] & p$chrom[-1] == p$chrom[-n] & p$start[-1] == p$end[-n])
    p$end[!joined] <- p$end[c(which(!joined)[-1] - 1, n)]
    p[!joined, ]
}

random_lift <- function() {
    sizes <- c(chr1 = 600, chr2 = 300)
    chains <- lapply(seq_len(sample(1:6, 1)), function(id) {
        n <- sample(1:4, 1)
        blocks <- sample(5:40, n, replace = TRUE)
        # a gap in the source only leaves the target blocks adjacent
        ds <- sample(c(0, 5, 20), n - 1, replace = TRUE)
        dt <- ifelse(ds == 0, 7, sample(c(0, 0, 4), n - 1, replace = TRUE))
        tgt <- sample(names(sizes), 1)
        list(
            id = id, src = sample(c("sA", "sB"), 1), src_start = sample(0:100, 1), tgt = tgt, tgt_size = sizes[[tgt]],
            tgt_start = sample(seq(0, 60, 5), 1), strand = if (tgt == "chr2") sample(c("+", "-"), 1) else "+",
            sizes = blocks, ds = ds, dt = dt
        )
    })
    n <- sample(1:8, 1)
    start <- sample(seq(0, 150, 5), n, replace = TRUE)
    intervs <- data.frame(
        chrom = sample(c("sA", "sB"), n, replace = TRUE), start = start, end = start + sample(5:120, n, replace = TRUE),
        value = sample(c(1:5, NA), n, replace = TRUE)
    )
    file <- new_chain_file()
    for (ch in chains) {
        write_blocks_chain(file, ch$id, ch$src, 1000, ch$src_start, ch$tgt, ch$tgt_size, ch$tgt_start, ch$strand, ch$sizes, ch$ds, ch$dt)
    }
    list(sizes = sizes, intervs = intervs, file = file, pieces = lift_pieces(intervs, chains))
}

setup_two_chroms <- function() {
    setup_db(list(paste0(">chr1\n", strrep("A", 600), "\n"), paste0(">chr2\n", strrep("A", 300), "\n")))
}

test_that("gintervals.liftover(canonic = TRUE) keeps adjacent pieces of different values apart", {
    local_db_state()
    setup_two_chroms()

    # two source intervals land on 0-100 and two others on 100-200
    file <- new_chain_file()
    write_blocks_chain(file, 1, "sA", 1000, 0, "chr1", 600, 0, "+", 200, numeric(0), numeric(0))
    write_blocks_chain(file, 2, "sB", 1000, 0, "chr1", 600, 0, "+", 200, numeric(0), numeric(0))
    write_blocks_chain(file, 3, "sC", 1000, 0, "chr1", 600, 300, "+", 100, numeric(0), numeric(0))
    src <- data.frame(chrom = c("sA", "sA", "sB", "sB", "sC"), start = c(0, 100, 0, 100, 0), end = c(100, 200, 100, 200, 100), v = c(1, 10, 3, 30, 7))
    for (agg in c("sum", "mean", "max", "min")) {
        res <- gintervals.liftover(src, file, src_overlap_policy = "keep", tgt_overlap_policy = "keep", value_col = "v", multi_target_agg = agg, canonic = TRUE)
        expect_equal(res$start, c(0, 100, 300))
        expect_equal(res$end, c(100, 200, 400))
        expect_equal(res$v, c(match.fun(agg)(c(1, 3)), match.fun(agg)(c(10, 30)), 7))
        expect_identical(res$intervalID, c(NA, NA, 5L))
        expect_identical(res$chain_id, c(NA, NA, 3))
    }

    # one source interval through two chains on 0-100 and through three on 100-200
    file <- new_chain_file()
    write_blocks_chain(file, 1, "sA", 1000, 0, "chr1", 600, 0, "+", 200, numeric(0), numeric(0))
    write_blocks_chain(file, 2, "sA", 1000, 0, "chr1", 600, 0, "+", 200, numeric(0), numeric(0))
    write_blocks_chain(file, 3, "sA", 1000, 0, "chr1", 600, 100, "+", 100, numeric(0), numeric(0))
    res <- gintervals.liftover(data.frame(chrom = "sA", start = 0, end = 200, v = 1), file,
        src_overlap_policy = "keep", tgt_overlap_policy = "keep", value_col = "v", multi_target_agg = "sum", canonic = TRUE
    )
    expect_equal(res$end, c(100, 200))
    expect_equal(res$intervalID, c(1, 1))
    expect_equal(res$v, c(2, 3))
})

test_that("gintervals.liftover gives the values, IDs and merges of a plain R computation", {
    local_db_state()
    setup_two_chroms()
    withr::local_seed(60427)
    aggs <- c(
        "mean", "median", "sum", "min", "max", "count", "first", "last", "nth",
        "max.coverage_len", "min.coverage_len", "max.coverage_frac", "min.coverage_frac"
    )
    n_lifted <- n_merged <- n_missing <- 0
    for (iter in 1:20) {
        x <- random_lift()
        chain <- lapply(c(keep = "keep", agg = "agg"), function(policy) gintervals.load_chain(x$file, "keep", policy))
        # an interval on a chromosome the chain lacks: a warning, and no rows
        lift <- function(policy, ...) suppressWarnings(gintervals.liftover(x$intervs, chain[[policy]], ...))
        info <- paste("random lift", iter)

        # without values
        raw <- lift("keep")
        canonic <- lift("keep", canonic = TRUE)
        if (is.null(x$pieces)) {
            expect_null(raw, info = info)
            expect_null(canonic, info = info)
            expect_null(lift("keep", canonic = TRUE, value_col = "value"), info = info)
            next
        }
        n_lifted <- n_lifted + 1
        cols <- c("chrom", "start", "end", "intervalID", "chain_id")
        merged <- merge_plain(x$pieces)
        n_merged <- n_merged + (nrow(merged) < nrow(x$pieces))
        expect_equal(sorted_rows(raw[cols]), sorted_rows(x$pieces[cols]), info = info)
        expect_equal(sorted_rows(canonic[cols]), sorted_rows(merged[cols]), info = info)

        # with values
        for (agg in aggs) {
            na.rm <- sample(c(TRUE, FALSE), 1)
            min_n <- if (sample(3, 1) == 1) 2
            truth <- lapply(names(x$sizes), function(chr) bases_plain(x$pieces, chr, x$sizes[[chr]], agg, na.rm, min_n))
            for (policy in if (agg %in% c("first", "last", "nth")) "keep" else c("keep", "agg")) {
                res <- lapply(c(FALSE, TRUE), function(canonic) {
                    lift(policy, value_col = "value", multi_target_agg = agg, params = if (agg == "nth") 2, na.rm = na.rm, min_n = min_n, canonic = canonic)
                })
                case <- paste(info, agg, policy, "na.rm", na.rm, "min_n", min_n)
                keep <- if (policy == "keep") 1:4 else 1:2 # "agg" returns no IDs
                for (r in res) {
                    got <- lapply(names(x$sizes), function(chr) bases_of(r, chr, x$sizes[[chr]]))
                    for (k in seq_along(got)) expect_equal(got[[k]][, keep], truth[[k]][, keep], tolerance = 1e-6, info = case)
                }
                # touching pieces of one interval, chain and value are one row already
                expect_equal(sorted_rows(res[[2]]), sorted_rows(res[[1]]), info = case)
                n_missing <- n_missing + any(is.na(res[[2]]$chain_id))
            }
        }
    }
    # the random lifts cover what is tested
    expect_gt(n_lifted, 12)
    expect_gt(n_merged, 3)
    expect_gt(n_missing, 30)
})
