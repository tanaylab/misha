# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

test_that(".gsynth_build_log_p recovers log probabilities from cdf", {
    gdb.init_examples()

    if ("g_frac" %in% gvtrack.ls()) gvtrack.rm("g_frac")
    if ("c_frac" %in% gvtrack.ls()) gvtrack.rm("c_frac")
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    # Tiny k=2 unstratified model on a small chr1 region.
    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200,
        k = 2L,
        pseudocount = 1
    )

    log_p <- .gsynth_build_log_p(model)

    # One bin (unstratified)
    expect_equal(length(log_p), 1L)
    # 16 contexts (4^2) x 4 bases
    expect_equal(dim(log_p[[1]]), c(16L, 4L))

    # Recover p from cdf, take log, compare against helper.
    cdf <- model$model_data$cdf[[1]]
    p_from_cdf <- cbind(
        cdf[, 1],
        cdf[, 2] - cdf[, 1],
        cdf[, 3] - cdf[, 2],
        cdf[, 4] - cdf[, 3]
    )
    expect_equal(log_p[[1]], log(p_from_cdf), tolerance = 1e-10)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth.score validates required arguments", {
    gdb.init_examples()

    # Build a tiny model to use as input.
    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200,
        k = 2L
    )

    expect_error(
        gsynth.score(model = "not a model", track = "x"),
        "model must be a gsynth.model"
    )
    expect_error(
        gsynth.score(model = model),
        "track is required"
    )
    expect_error(
        gsynth.score(model = model, track = "x", resolution = -1),
        "resolution must be"
    )
    expect_error(
        gsynth.score(model = model, track = "x", resolution = 1.5),
        "resolution must be"
    )
})

test_that("gsynth.score writes a queryable track end-to-end", {
    gdb.init_examples()
    on.exit(
        {
            if (gtrack.exists("test_score_e2e")) {
                gtrack.rm("test_score_e2e", force = TRUE)
            }
        },
        add = TRUE
    )

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200,
        k = 2L
    )

    gsynth.score(
        model = model,
        track = "test_score_e2e",
        intervals = gintervals(1, 0, 50000),
        resolution = 200,
        overwrite = TRUE
    )

    expect_true(gtrack.exists("test_score_e2e"))

    vals <- gextract("test_score_e2e",
        intervals = gintervals(1, 0, 50000),
        iterator = 200
    )
    # First 200bp bin overlaps the chromosome boundary (positions
    # 0..199 contain the first k=2 bp which are NA), so it must be NA.
    expect_true(is.na(vals$test_score_e2e[1]))
    # All other bins must have a finite negative value (negative log-p
    # over 200 bp).
    rest <- vals$test_score_e2e[-1]
    expect_true(all(is.finite(rest)))
    expect_true(all(rest < 0))
    # Value should be roughly bounded: -log(4) * 200 = -277 is the
    # near-uniform ceiling; the model is much better than uniform but
    # also much worse than perfect, so allow a wide range.
    expect_true(all(rest > -1000 & rest < -50))
})

test_that("gsynth.score: resolution invariance (sum of bp track == windowed track)", {
    gdb.init_examples()
    on.exit(
        {
            for (t in c("ts_bp", "ts_w200")) {
                if (gtrack.exists(t)) gtrack.rm(t, force = TRUE)
            }
        },
        add = TRUE
    )

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200,
        k = 2L
    )

    test_iv <- gintervals(1, 1000, 5000) # avoid chrom-start NA region

    gsynth.score(
        model = model, track = "ts_bp",
        intervals = test_iv, resolution = 1,
        overwrite = TRUE
    )
    gsynth.score(
        model = model, track = "ts_w200",
        intervals = test_iv, resolution = 200,
        overwrite = TRUE
    )

    bp <- gextract("ts_bp", intervals = test_iv, iterator = 1)
    w200 <- gextract("ts_w200", intervals = test_iv, iterator = 200)

    # Sum the bp track in non-overlapping width-200 windows aligned to
    # multiples of 200 from chrom start. The interval starts at 1000
    # (multiple of 200) so windows align perfectly.
    expect_equal(nrow(bp), test_iv$end - test_iv$start)

    expected <- tapply(
        bp$ts_bp,
        (bp$start %/% 200) * 200,
        function(v) {
            if (any(is.na(v))) NA_real_ else sum(v)
        }
    )

    cmp <- merge(
        data.frame(
            start = as.integer(names(expected)),
            expected = as.numeric(expected)
        ),
        data.frame(start = w200$start, w200 = w200$ts_w200),
        by = "start"
    )
    # Sums of 200 floats can accumulate ~1e-5 relative error.
    expect_equal(cmp$w200, cmp$expected, tolerance = 1e-5)
})

test_that("gsynth.score: first k bp of chromosome are NA", {
    gdb.init_examples()
    on.exit(
        {
            if (gtrack.exists("ts_chrom_start")) {
                gtrack.rm("ts_chrom_start", force = TRUE)
            }
        },
        add = TRUE
    )

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200,
        k = 5L # bigger k makes the boundary effect easier to see
    )

    gsynth.score(
        model = model, track = "ts_chrom_start",
        intervals = gintervals(1, 0, 1000),
        resolution = 1,
        overwrite = TRUE
    )

    vals <- gextract("ts_chrom_start",
        intervals = gintervals(1, 0, 1000),
        iterator = 1
    )

    # First k=5 bp must be NA; the rest must be finite.
    expect_true(all(is.na(vals$ts_chrom_start[1:5])))
    expect_true(all(is.finite(vals$ts_chrom_start[6:nrow(vals)])))
})

test_that("gsynth.score: sparse_policy='uniform' replaces sparse-bin NaN with log(1/4)", {
    gdb.init_examples()
    on.exit(
        {
            for (t in c("ts_sparse_na", "ts_sparse_uniform")) {
                if (gtrack.exists(t)) gtrack.rm(t, force = TRUE)
            }
            for (vt in c("g_frac_sp", "c_frac_sp")) {
                if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
            }
        },
        add = TRUE
    )

    gvtrack.create("g_frac_sp", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac_sp", NULL, "kmer.frac", kmer = "C")

    # Train with high min_obs and a tiny region so most strata fall
    # below the threshold and are marked NA.
    model <- suppressWarnings(gsynth.train(
        list(expr = "g_frac_sp + c_frac_sp", breaks = seq(0, 1, 0.05)),
        intervals = gintervals(1, 0, 30000),
        iterator = 200,
        k = 2L,
        min_obs = 1e6 # forces nearly all bins to be sparse
    ))
    expect_true(length(model$sparse_bins) > 0L)

    iv <- gintervals(1, 1000, 5000) # avoid chrom-start NA

    gsynth.score(
        model = model, track = "ts_sparse_na",
        intervals = iv, resolution = 1,
        sparse_policy = "NA", overwrite = TRUE
    )
    gsynth.score(
        model = model, track = "ts_sparse_uniform",
        intervals = iv, resolution = 1,
        sparse_policy = "uniform", overwrite = TRUE
    )

    na_vals <- gextract("ts_sparse_na", intervals = iv, iterator = 1)
    unif_vals <- gextract("ts_sparse_uniform", intervals = iv, iterator = 1)

    # In NA mode, every position whose stratum bin is sparse is NA.
    # Most positions should be NA given the aggressive min_obs.
    expect_true(mean(is.na(na_vals$ts_sparse_na)) > 0.5)

    # In uniform mode, those same positions must be log(1/4).
    sparse_pos <- which(is.na(na_vals$ts_sparse_na) &
        is.finite(unif_vals$ts_sparse_uniform))
    expect_true(length(sparse_pos) > 0L)
    take <- head(sparse_pos, 10)
    expect_equal(unif_vals$ts_sparse_uniform[take],
        rep(log(0.25), length(take)),
        tolerance = 1e-6
    )
})

test_that("gsynth.score: LLR sanity between two models", {
    gdb.init_examples()
    on.exit(
        {
            for (t in c("ts_m1", "ts_m2")) {
                if (gtrack.exists(t)) gtrack.rm(t, force = TRUE)
            }
            for (vt in c("g_frac_lt", "c_frac_lt")) {
                if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
            }
        },
        add = TRUE
    )

    gvtrack.create("g_frac_lt", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac_lt", NULL, "kmer.frac", kmer = "C")

    train_iv <- gintervals(1, 0, 100000)

    model_unstrat <- gsynth.train(
        intervals = train_iv, iterator = 200, k = 2L
    )
    model_gc <- gsynth.train(
        list(expr = "g_frac_lt + c_frac_lt", breaks = seq(0, 1, 0.1)),
        intervals = train_iv, iterator = 200, k = 2L
    )

    gsynth.score(
        model = model_unstrat, track = "ts_m1",
        intervals = train_iv, resolution = 200,
        overwrite = TRUE
    )
    gsynth.score(
        model = model_gc, track = "ts_m2",
        intervals = train_iv, resolution = 200,
        overwrite = TRUE
    )

    diff_vals <- gextract("ts_m2 - ts_m1",
        intervals = gintervals(1, 1000, 100000),
        iterator = 200
    )
    diff_col <- diff_vals[[ncol(diff_vals)]] # last col is the expression
    expect_true(any(is.finite(diff_col)))

    # The stratified model fit on the same data should fit the genome
    # at LEAST as well as the unstratified model on average:
    # mean LLR (model_gc - model_unstrat) >= 0 (allowing slack for
    # the per-stratum count splitting noise).
    finite <- diff_col[is.finite(diff_col)]
    expect_gte(mean(finite), -1)
})

test_that("gsynth.score uses bin_at(pos - k) (matches train, not predicted-base)", {
    # Training keys the stratum bin to the leftmost base of the (k+1)-mer
    # context (genome_pos = start + pos in GenomeSynthTrain.cpp). To honor
    # cached models scoring must look up the bin at pos - k, not at pos.
    # Choose a window boundary where bin_at(pos) != bin_at(pos - k) and
    # assert the score matches the training-convention bin's log_p.
    gdb.init_examples()
    on.exit(
        {
            if (gtrack.exists("zz_offby_k")) gtrack.rm("zz_offby_k", force = TRUE)
            if ("g_frac_off" %in% gvtrack.ls()) gvtrack.rm("g_frac_off")
        },
        add = TRUE
    )

    gvtrack.create("g_frac_off", NULL, "kmer.frac", kmer = "G")
    iv <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac_off", breaks = c(0, 0.2, 0.5, 1.0)),
        intervals = iv, iterator = 200, k = 5L, pseudocount = 1
    )

    gsynth.score(model, "zz_offby_k",
        intervals = iv, resolution = 1, overwrite = TRUE
    )
    sv <- gextract("zz_offby_k",
        intervals = iv, iterator = 1, colnames = "logp"
    )

    g_per_win <- gextract("g_frac_off",
        intervals = iv, iterator = 200, colnames = "g"
    )
    g_per_win$bin <- findInterval(g_per_win$g,
        c(0, 0.2, 0.5, 1.0),
        rightmost.closed = TRUE
    )

    # Pick the first iter boundary where the bin actually changes.
    transitions <- which(diff(g_per_win$bin) != 0)
    skip_if(length(transitions) == 0L, "no bin transition in this region")
    boundary_idx <- transitions[1]
    boundary_pos <- g_per_win$start[boundary_idx + 1L]
    prev_bin <- g_per_win$bin[boundary_idx]
    next_bin <- g_per_win$bin[boundary_idx + 1L]
    expect_false(prev_bin == next_bin)

    seq_chunk <- toupper(gseq.extract(
        gintervals(1, boundary_pos - 5L, boundary_pos + 1L)
    ))
    ctx <- substr(seq_chunk, 1L, 5L)
    base <- substr(seq_chunk, 6L, 6L)
    base_map <- c(A = 0L, C = 1L, G = 2L, T = 3L)
    ctx_idx <- 0L
    for (ch in strsplit(ctx, "")[[1]]) {
        ctx_idx <- bitwShiftL(ctx_idx, 2L) + base_map[[ch]]
    }
    base_idx <- base_map[[base]] + 1L

    cdf_to_logp <- function(cdf) {
        log(cbind(
            cdf[, 1], cdf[, 2] - cdf[, 1],
            cdf[, 3] - cdf[, 2], cdf[, 4] - cdf[, 3]
        ))
    }
    expected <- cdf_to_logp(model$model_data$cdf[[prev_bin]])[
        ctx_idx + 1L, base_idx
    ]

    score_val <- sv$logp[sv$start == boundary_pos]
    # Compare at float precision (track is float-stored).
    expect_equal(score_val, expected, tolerance = 1e-5)
})

test_that("gsynth.score honors mask parameter (masked bp -> NA)", {
    gdb.init_examples()
    on.exit(
        {
            if (gtrack.exists("zz_mask")) gtrack.rm("zz_mask", force = TRUE)
        },
        add = TRUE
    )

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200, k = 2L
    )

    test_iv <- gintervals(1, 1000, 5000)
    mask_iv <- gintervals(1, 2000, 3000)

    gsynth.score(
        model = model, track = "zz_mask",
        intervals = test_iv,
        mask = mask_iv,
        resolution = 1,
        overwrite = TRUE
    )

    vals <- gextract("zz_mask",
        intervals = test_iv, iterator = 1, colnames = "v"
    )
    masked_idx <- vals$start >= 2000L & vals$start < 3000L
    expect_true(all(is.na(vals$v[masked_idx])))
    expect_true(all(is.finite(vals$v[!masked_idx])))
})

test_that("gsynth.score: gap between sub-chrom intervals -> NA bins in gap", {
    # When intervals contain gaps, no positions in the gap should be scored
    # and no bin info from inside the gap should leak across the boundary.
    gdb.init_examples()
    on.exit(
        {
            if (gtrack.exists("zz_gap")) gtrack.rm("zz_gap", force = TRUE)
        },
        add = TRUE
    )

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200, k = 2L
    )

    iv1 <- gintervals(1, 1000, 2000)
    iv2 <- gintervals(1, 4000, 5000)
    test_iv <- rbind(iv1, iv2)

    gsynth.score(
        model = model, track = "zz_gap",
        intervals = test_iv, resolution = 1,
        overwrite = TRUE
    )

    # Reading over [2000, 4000) (the gap) must yield NA.
    gap_vals <- gextract("zz_gap",
        intervals = gintervals(1, 2000, 4000),
        iterator = 1, colnames = "v"
    )
    expect_true(all(is.na(gap_vals$v)))
})

test_that("gsynth.score: sub-chrom interval gets bin info upstream (no NA at start)", {
    # With the off-by-k fix bin lookup is at pos - k, which lands in the iter
    # window before the user interval. The R wrapper extends gextract upstream
    # by iter_size so positions at the very start of a sub-chrom interval are
    # not silently NA-poisoned.
    gdb.init_examples()
    on.exit(
        {
            if (gtrack.exists("zz_subchrom")) gtrack.rm("zz_subchrom", force = TRUE)
        },
        add = TRUE
    )

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 200, k = 2L
    )

    test_iv <- gintervals(1, 1000, 1100) # multiple of 200, away from chrom 0
    gsynth.score(
        model = model, track = "zz_subchrom",
        intervals = test_iv, resolution = 1, overwrite = TRUE
    )
    vals <- gextract("zz_subchrom",
        intervals = test_iv, iterator = 1, colnames = "v"
    )
    expect_true(all(is.finite(vals$v)))
})

test_that("gsynth.score scores a position covered by overlapping intervals once", {
    gdb.init_examples()
    withr::defer(for (tr in c("zz_ovl_a", "zz_ovl_b")) if (gtrack.exists(tr)) gtrack.rm(tr, force = TRUE))
    model <- gsynth.train(intervals = gintervals(1, 0, 50000), iterator = 200, k = 2L)
    iv <- gintervals(1, 1000, 1300)
    gsynth.score(model, "zz_ovl_a", intervals = iv, resolution = 1)
    gsynth.score(model, "zz_ovl_b", intervals = rbind(iv, gintervals(1, 1200, 1300)), resolution = 1)
    a <- gextract("zz_ovl_a", intervals = iv, iterator = 1)$zz_ovl_a
    expect_true(all(is.finite(a)))
    expect_identical(gextract("zz_ovl_b", intervals = iv, iterator = 1)$zz_ovl_b, a)
})

test_that("gsynth.score of an interval does not depend on the other intervals scored with it", {
    gdb.init_examples()
    if ("g_frac_nb" %in% gvtrack.ls()) gvtrack.rm("g_frac_nb")
    gvtrack.create("g_frac_nb", NULL, "kmer.frac", kmer = "G")
    withr::defer({
        gvtrack.rm("g_frac_nb")
        for (tr in c("zz_nb_a", "zz_nb_b")) if (gtrack.exists(tr)) gtrack.rm(tr, force = TRUE)
    })
    iv <- gintervals(1, 1000, 1300)
    v1 <- gextract("g_frac_nb", iv, iterator = 500)$g_frac_nb
    # A neighbor at 1400-1500 has, extended upstream by an iterator, a stratum window at
    # 1000-1500. Stratify so that this window falls in a higher bin than the window of iv at
    # 1000-1300: the two windows start at the same position.
    neighbor <- gintervals(1, 1400, 1500)
    v2 <- gextract("g_frac_nb", gintervals(1, 1000, 1500), iterator = 500)$g_frac_nb
    skip_if(v1 == v2, "the two windows have the same G fraction")
    sgn <- if (v2 > v1) 1 else -1
    model <- gsynth.train(
        list(expr = if (sgn > 0) "g_frac_nb" else "-g_frac_nb", breaks = sort(sgn * c(0, (v1 + v2) / 2, 1))),
        intervals = gintervals(1, 0, 50000), iterator = 500, k = 2L
    )
    gsynth.score(model, "zz_nb_a", intervals = iv, resolution = 1)
    gsynth.score(model, "zz_nb_b", intervals = rbind(iv, neighbor), resolution = 1)
    a <- gextract("zz_nb_a", intervals = iv, iterator = 1)$zz_nb_a
    expect_true(all(is.finite(a)))
    expect_identical(gextract("zz_nb_b", intervals = iv, iterator = 1)$zz_nb_b, a)
})

test_that("gsynth.score: a bin with one context it never saw is not sparse", {
    gdb.init_examples()
    dir <- withr::local_tempdir()
    # a sequence without AA or TT: with pseudocount = 0 the row of the context AA is NA
    set.seed(60427)
    s <- paste(sample(c("ACG", "CCG", "CGG"), 3000, replace = TRUE), collapse = "")
    s <- gsub("TT", "GT", gsub("AA", "AC", s))
    fa <- file.path(dir, "g.fa")
    cat(">chr1\n", s, "\n", sep = "", file = fa)
    db <- file.path(dir, "db")
    suppressMessages(gdb.create(db, fasta = fa, verbose = FALSE))
    gdb.init(db)

    model <- suppressWarnings(suppressMessages(gsynth.train(k = 2L, pseudocount = 0, iterator = 100)))
    expect_gt(sum(is.na(model$model_data$cdf[[1]][, 1])), 0)
    suppressMessages(gsynth.score(model, "sc", resolution = 100, sparse_policy = "uniform"))
    v <- gextract("sc", gintervals("chr1", 100, 8000), iterator = 100)$sc
    # a sparse bin would score every bin at 100 * log(1/4)
    expect_false(any(abs(v - 100 * log(0.25)) < 1e-6, na.rm = TRUE))
})

test_that("gsynth.score(overwrite = TRUE) keeps the track it replaces when scoring fails", {
    gdb.init_examples()
    model <- suppressWarnings(suppressMessages(gsynth.train(intervals = gintervals(1, 0, 50000), k = 2L, iterator = 200)))
    iv <- gintervals(1, 0, 50000)
    suppressMessages(gsynth.score(model, "sc_keep", intervals = iv, resolution = 200, description = "first"))
    withr::defer(if (gtrack.exists("sc_keep")) gtrack.rm("sc_keep", force = TRUE))
    before <- gextract("sc_keep", iv, iterator = 200)$sc_keep

    expect_error(
        suppressMessages(gsynth.score(model, "sc_keep", intervals = iv, resolution = 0, overwrite = TRUE)),
        "resolution"
    )
    expect_error(
        suppressMessages(gsynth.score(model, "sc_keep",
            intervals = iv, mask = data.frame(chrom = "chrZ", start = 0, end = 100),
            resolution = 200, overwrite = TRUE
        )),
        "chrZ"
    )
    expect_true(gtrack.exists("sc_keep"))
    expect_identical(gextract("sc_keep", iv, iterator = 200)$sc_keep, before)
    expect_false(any(grepl("_gsynth_", gtrack.ls())))

    suppressMessages(gsynth.score(model, "sc_keep", intervals = iv, resolution = 500, description = "second", overwrite = TRUE))
    expect_equal(gtrack.info("sc_keep")$bin.size, 500)
    expect_false(any(grepl("_gsynth_", gtrack.ls())))
})
