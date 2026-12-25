# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

test_that("gsynth.train produces valid model with 1D stratification", {
    gdb.init_examples()

    # Create a virtual track using an existing track
    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    # Get small intervals for testing
    test_intervals <- gintervals(1, 0, 100000)

    # Get the range of values for appropriate breaks
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Train model with single dimension
    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Check model structure
    expect_s3_class(model, "gsynth.model")
    expect_equal(model$n_dims, 1)
    expect_equal(model$total_bins, 10)
    expect_equal(model$dim_sizes, 10)
    expect_equal(length(model$dim_specs), 1)
    expect_true(model$total_kmers > 0)
    expect_equal(length(model$per_bin_kmers), 10)

    # Check that CDFs are valid (sum to 1 for each context)
    cdf_list <- model$model_data$cdf
    expect_equal(length(cdf_list), 10)

    # Check first bin's CDF structure
    cdf_mat <- cdf_list[[1]]
    expect_equal(dim(cdf_mat), c(1024, 4))

    # CDF should be monotonically increasing and end at 1
    for (ctx in 1:10) { # Check first 10 contexts
        expect_true(all(diff(cdf_mat[ctx, ]) >= 0))
        expect_equal(cdf_mat[ctx, 4], 1.0, tolerance = 1e-5)
    }

    # Clean up
    gvtrack.rm("test_vt")
})

test_that("gsynth.train works with 2D stratification", {
    gdb.init_examples()

    # Create virtual tracks
    for (vt in c("g_frac", "c_frac", "gc_vt")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("gc_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 100000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Train with 2D stratification
    model <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)), # 10 bins
        list(expr = "gc_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 5)), # 4 bins
        intervals = test_intervals,
        iterator = 200
    )

    expect_s3_class(model, "gsynth.model")
    expect_equal(model$n_dims, 2)
    expect_equal(model$dim_sizes, c(10, 4))
    expect_equal(model$total_bins, 40)
    expect_equal(length(model$model_data$cdf), 40)

    # Check dimension specs
    expect_equal(model$dim_specs[[1]]$expr, "g_frac + c_frac")
    expect_equal(model$dim_specs[[2]]$expr, "gc_vt")
    expect_equal(model$dim_specs[[1]]$num_bins, 10)
    expect_equal(model$dim_specs[[2]]$num_bins, 4)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("gc_vt")
})

test_that("gsynth.train respects mask", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 100000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create a mask covering half the region
    mask <- gintervals(1, 0, 50000)

    # Train without mask
    model_no_mask <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Train with mask
    model_with_mask <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        mask = mask,
        intervals = test_intervals,
        iterator = 200
    )

    # Model with mask should have fewer k-mers
    expect_lt(model_with_mask$total_kmers, model_no_mask$total_kmers)
    expect_gt(model_with_mask$total_masked, 0)

    gvtrack.rm("test_vt")
})

test_that("gsynth.train leaves out (k+1)-mers that reach into the mask, as gseq.kmer.dist does", {
    gdb.init_examples()
    k <- 2
    iv <- gintervals(1, 1000, 61000)
    mask <- gintervals(1, c(5000, 20000), c(5100, 20007))
    model <- gsynth.train(intervals = iv, mask = mask, iterator = 1000, k = k)

    # the forward and reverse-complement (k+1)-mer counts gseq.kmer.dist gives
    kd <- gseq.kmer.dist(iv, k = k + 1, mask = mask)
    expected <- matrix(0, 4^k, 4)
    code <- function(s) match(strsplit(s, "")[[1]], c("A", "C", "G", "T")) - 1
    for (i in seq_len(nrow(kd))) {
        w <- kd$kmer[i]
        for (x in list(code(w), 3 - rev(code(w)))) {
            ctx <- sum(x[1:k] * 4^((k - 1):0)) + 1
            expected[ctx, x[k + 1] + 1] <- expected[ctx, x[k + 1] + 1] + kd$count[i]
        }
    }
    expect_equal(unname(as.matrix(model$model_data$counts[[1]])), expected)
    expect_equal(model$total_kmers, 2 * sum(kd$count))
})

test_that("gsynth.train counts a position covered by overlapping intervals once", {
    gdb.init_examples()
    one <- gsynth.train(intervals = gintervals(1, 0, 4000), iterator = 100, k = 2)
    overlapping <- gsynth.train(intervals = gintervals(c(1, 1), c(0, 1000), c(3000, 4000)), iterator = 100, k = 2)
    expect_equal(overlapping$total_kmers, one$total_kmers)
    expect_equal(overlapping$model_data$counts, one$model_data$counts)

    if ("g_frac_ov" %in% gvtrack.ls()) gvtrack.rm("g_frac_ov")
    gvtrack.create("g_frac_ov", NULL, "kmer.frac", kmer = "G")
    withr::defer(gvtrack.rm("g_frac_ov"))
    one <- gsynth.train(list(expr = "g_frac_ov", breaks = c(0, 0.25, 1)), intervals = gintervals(1, 0, 4000), iterator = 100, k = 2)
    overlapping <- gsynth.train(list(expr = "g_frac_ov", breaks = c(0, 0.25, 1)), intervals = gintervals(c(1, 1), c(0, 1000), c(3000, 4000)), iterator = 100, k = 2)
    expect_equal(overlapping$per_bin_kmers, one$per_bin_kmers)
    expect_equal(overlapping$model_data$counts, one$model_data$counts)
})

test_that("gsynth.save and gsynth.load work correctly", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Save and load
    temp_file <- tempfile(fileext = ".rds")
    gsynth.save(model, temp_file)
    expect_true(file.exists(temp_file))

    loaded_model <- gsynth.load(temp_file)
    expect_s3_class(loaded_model, "gsynth.model")
    expect_equal(loaded_model$n_dims, model$n_dims)
    expect_equal(loaded_model$total_bins, model$total_bins)
    expect_equal(loaded_model$total_kmers, model$total_kmers)

    # Clean up
    unlink(temp_file)
    gvtrack.rm("test_vt")
})

test_that("gsynth.train with bin_merge works per dimension", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac", "gc_vt")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("gc_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 100000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create breaks for dimension 2
    breaks2 <- seq(track_range["Min"], track_range["Max"], length.out = 11)

    # Train with bin merging on both dimensions
    model <- gsynth.train(
        list(
            expr = "g_frac + c_frac",
            breaks = seq(0, 1, 0.1), # 10 bins
            bin_merge = list(list(from = 0.8, to = c(0.7, 0.8))) # Merge bins 9-10 to bin 8
        ),
        list(
            expr = "gc_vt",
            breaks = breaks2,
            bin_merge = list(list(from = c(breaks2[9], Inf), to = c(breaks2[8], breaks2[9])))
        ),
        intervals = test_intervals,
        iterator = 200
    )

    expect_s3_class(model, "gsynth.model")
    expect_equal(model$n_dims, 2)

    # Check that bin_map is stored correctly
    expect_true(all(model$dim_specs[[1]]$bin_map[9:10] == 8))

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("gc_vt")
})

test_that("gsynth.bin_map helper function works", {
    breaks <- seq(0, 1, 0.025) # 40 bins

    # Test mapping all values above 0.7 to bin containing (0.675, 0.7]
    bin_map <- gsynth.bin_map(
        breaks = breaks,
        merge_ranges = list(
            list(from = 0.7, to = c(0.675, 0.7))
        )
    )

    expect_type(bin_map, "integer")
    expect_equal(length(bin_map), 40)
    expect_true(all(bin_map >= 1 & bin_map <= 40))

    # The bin containing 0.675-0.7 should map to itself
    target_bin <- findInterval(0.6875, breaks, rightmost.closed = TRUE)
    expect_equal(as.integer(bin_map[target_bin]), target_bin)
})

test_that("gsynth.bin_map with multiple merge ranges", {
    breaks <- seq(0, 1, 0.1) # 10 bins

    # Merge both low and high value bins into middle bins
    bin_map <- gsynth.bin_map(
        breaks = breaks,
        merge_ranges = list(
            list(from = c(-Inf, 0.2), to = c(0.2, 0.3)), # Low values -> bin 3
            list(from = c(0.8, Inf), to = c(0.7, 0.8)) # High values -> bin 8
        )
    )

    expect_type(bin_map, "integer")
    expect_equal(length(bin_map), 10)

    # Bins 1 and 2 should map to bin 3
    expect_equal(as.integer(bin_map[1]), 3)
    expect_equal(as.integer(bin_map[2]), 3)

    # Bins 9 and 10 should map to bin 8
    expect_equal(as.integer(bin_map[9]), 8)
    expect_equal(as.integer(bin_map[10]), 8)

    # Middle bins should map to themselves
    expect_equal(as.integer(bin_map[5]), 5)
})

test_that("print.gsynth.model works for multi-dimensional model", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac", breaks = seq(0, 1, 0.2)), # 5 bins
        list(expr = "c_frac", breaks = seq(0, 1, 0.25)), # 4 bins
        intervals = test_intervals,
        iterator = 200
    )

    # Print should show dimensional info
    expect_output(print(model), "Synthetic Genome Markov-5 Model")
    expect_output(print(model), "Dimensions: 2")
    expect_output(print(model), "Total bins: 20")

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth.sample produces output file", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Sample to FASTA
    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = test_intervals,
        seed = 60427
    )

    expect_true(file.exists(output_fasta))
    expect_gt(file.size(output_fasta), 0)

    # Check FASTA format
    lines <- readLines(output_fasta, n = 2)
    expect_true(grepl("^>", lines[1]))
    expect_true(grepl("^[ACGTN]+$", lines[2]))

    # Clean up
    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample from 2D model", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)), # 10 bins
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)), # 5 bins
        intervals = test_intervals,
        iterator = 200
    )

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = gintervals(1, 0, 10000),
        seed = 60427
    )

    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_equal(nchar(seq_content), 10000)

    unlink(output_fasta)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth.sample with seed is reproducible", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 10000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Sample twice with same seed
    out1 <- tempfile(fileext = ".fa")
    out2 <- tempfile(fileext = ".fa")

    gsynth.sample(model, out1,
        output_format = "fasta",
        intervals = test_intervals, seed = 60427
    )
    gsynth.sample(model, out2,
        output_format = "fasta",
        intervals = test_intervals, seed = 60427
    )

    # Should produce identical output
    expect_identical(readLines(out1), readLines(out2))

    # Clean up
    unlink(c(out1, out2))
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample different seeds produce different sequences", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    sample_intervals <- gintervals(1, 0, 1000)

    out1 <- tempfile(fileext = ".fa")
    out2 <- tempfile(fileext = ".fa")

    gsynth.sample(model, out1,
        output_format = "fasta",
        intervals = sample_intervals, seed = 12345
    )
    gsynth.sample(model, out2,
        output_format = "fasta",
        intervals = sample_intervals, seed = 67890
    )

    # Different seeds should produce different output
    expect_false(identical(readLines(out1), readLines(out2)))

    unlink(c(out1, out2))
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample produces valid DNA sequences", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    sample_intervals <- gintervals(1, 0, 10000)

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = sample_intervals,
        seed = 60427
    )

    lines <- readLines(output_fasta)
    seq_lines <- lines[!grepl("^>", lines)]
    full_seq <- paste(seq_lines, collapse = "")

    # Should only contain A, C, G, T
    expect_true(grepl("^[ACGTN]+$", full_seq))

    # Should have correct length
    expect_equal(nchar(full_seq), 10000)

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.train with 3D stratification", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac", "gc_vt")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("gc_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)), # 5 bins
        list(expr = "c_frac", breaks = seq(0, 0.5, 0.125)), # 4 bins
        list(expr = "gc_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 3)), # 2 bins
        intervals = test_intervals,
        iterator = 200
    )

    expect_equal(model$n_dims, 3)
    expect_equal(model$dim_sizes, c(5, 4, 2))
    expect_equal(model$total_bins, 5 * 4 * 2) # 40

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("gc_vt")
})

test_that("gsynth.train error handling", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)

    # No dimension specs should now work (0D model)
    expect_no_error(
        gsynth.train(intervals = test_intervals, iterator = 200)
    )

    # Missing expr
    expect_error(
        gsynth.train(
            list(breaks = seq(0, 1, 0.1)),
            intervals = test_intervals,
            iterator = 200
        ),
        "must have an 'expr' element"
    )

    # Missing breaks
    expect_error(
        gsynth.train(
            list(expr = "test_vt"),
            intervals = test_intervals,
            iterator = 200
        ),
        "must have a 'breaks' element"
    )

    # Invalid breaks
    expect_error(
        gsynth.train(
            list(expr = "test_vt", breaks = c(0.5)),
            intervals = test_intervals,
            iterator = 200
        ),
        "at least 2 elements"
    )

    gvtrack.rm("test_vt")
})

test_that("gsynth.bin_map error handling", {
    breaks <- seq(0, 1, 0.1)

    # Invalid breaks
    expect_error(gsynth.bin_map(breaks = c(0.5)))

    # Invalid target range (doesn't match any bin)
    expect_error(
        gsynth.bin_map(
            breaks = breaks,
            merge_ranges = list(
                list(from = 0.5, to = c(0.123, 0.456)) # Not a valid bin
            )
        )
    )
})

test_that("gsynth model CDF structure is correct", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Check all CDFs
    for (bin in seq_len(model$total_bins)) {
        cdf_mat <- model$model_data$cdf[[bin]]

        # Should be 1024 x 4
        expect_equal(dim(cdf_mat), c(1024, 4))

        # All values should be between 0 and 1
        expect_true(all(cdf_mat >= 0))
        expect_true(all(cdf_mat <= 1))

        # Last column should all be 1 (cumulative)
        expect_true(all(abs(cdf_mat[, 4] - 1) < 1e-5))

        # Each row should be monotonically non-decreasing
        for (ctx in 1:1024) {
            expect_true(all(diff(cdf_mat[ctx, ]) >= -1e-10))
        }
    }

    gvtrack.rm("test_vt")
})

test_that("gsynth.save and gsynth.load preserve all model fields", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(
            expr = "g_frac + c_frac",
            breaks = seq(0, 1, 0.1),
            bin_merge = list(list(from = 0.8, to = c(0.7, 0.8)))
        ),
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)),
        intervals = test_intervals,
        iterator = 200
    )

    temp_file <- tempfile(fileext = ".rds")
    gsynth.save(model, temp_file)
    loaded_model <- gsynth.load(temp_file)

    # Check all fields are preserved
    expect_equal(loaded_model$n_dims, model$n_dims)
    expect_equal(loaded_model$dim_sizes, model$dim_sizes)
    expect_equal(loaded_model$total_bins, model$total_bins)
    expect_equal(loaded_model$total_kmers, model$total_kmers)
    expect_equal(loaded_model$per_bin_kmers, model$per_bin_kmers)
    expect_equal(loaded_model$total_masked, model$total_masked)
    expect_equal(loaded_model$total_n, model$total_n)

    # Check dim_specs
    for (d in seq_len(model$n_dims)) {
        expect_equal(loaded_model$dim_specs[[d]]$expr, model$dim_specs[[d]]$expr)
        expect_equal(loaded_model$dim_specs[[d]]$breaks, model$dim_specs[[d]]$breaks)
        expect_equal(loaded_model$dim_specs[[d]]$num_bins, model$dim_specs[[d]]$num_bins)
        expect_equal(loaded_model$dim_specs[[d]]$bin_map, model$dim_specs[[d]]$bin_map)
    }

    # Check model_data
    expect_equal(length(loaded_model$model_data$counts), length(model$model_data$counts))
    expect_equal(length(loaded_model$model_data$cdf), length(model$model_data$cdf))

    # Check class
    expect_s3_class(loaded_model, "gsynth.model")

    unlink(temp_file)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth handles empty bins gracefully", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create breaks that will definitely have empty bins
    # by extending well beyond the actual data range
    min_val <- track_range["Min"]
    max_val <- track_range["Max"]
    range_val <- max_val - min_val

    # Extend breaks beyond data range
    breaks <- seq(min_val - range_val, max_val + range_val, length.out = 21)

    model <- gsynth.train(
        list(expr = "test_vt", breaks = breaks),
        intervals = test_intervals,
        iterator = 200
    )

    expect_s3_class(model, "gsynth.model")

    # Some bins should have 0 k-mers
    expect_true(any(model$per_bin_kmers == 0))

    # Model should still be usable for sampling
    output_fasta <- tempfile(fileext = ".fa")
    expect_no_error(
        gsynth.sample(
            model,
            output_fasta,
            output_format = "fasta",
            intervals = gintervals(1, 0, 1000),
            seed = 60427
        )
    )

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample with mask_copy preserves original sequence in masked regions", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Define a mask_copy region (to preserve from original)
    mask_copy <- gintervals(1, 1000, 2000)
    sample_intervals <- gintervals(1, 0, 3000)

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = sample_intervals,
        mask_copy = mask_copy,
        seed = 60427
    )

    # Read the sampled sequence
    lines <- readLines(output_fasta)
    sampled_seq <- paste(lines[!grepl("^>", lines)], collapse = "")

    # Get original sequence for the mask region (gseq.extract returns character vector)
    original_seq <- gseq.extract(mask_copy)[1]

    # The mask region (positions 1000-2000 within the 0-3000 interval)
    # should match the original (case-insensitive due to different output formats)
    mask_start_in_sample <- 1001 # 1-based
    mask_end_in_sample <- 2000
    sampled_mask_region <- substr(sampled_seq, mask_start_in_sample, mask_end_in_sample)

    # Compare case-insensitively (sampler may output different case than gseq.extract)
    expect_equal(toupper(sampled_mask_region), toupper(original_seq))

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample on multiple chromosomes", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals.all()
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Sample from both chromosomes
    sample_intervals <- gintervals(
        c(1, 2),
        c(0, 0),
        c(1000, 1000)
    )

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = sample_intervals,
        seed = 60427
    )

    lines <- readLines(output_fasta)
    headers <- lines[grepl("^>", lines)]

    # Should have 2 sequence headers
    expect_equal(length(headers), 2)

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.train with different pseudocount values", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)
    breaks <- seq(track_range["Min"], track_range["Max"], length.out = 11)

    # Train with different pseudocounts
    model_pc1 <- gsynth.train(
        list(expr = "test_vt", breaks = breaks),
        intervals = test_intervals,
        iterator = 200,
        pseudocount = 1
    )

    model_pc10 <- gsynth.train(
        list(expr = "test_vt", breaks = breaks),
        intervals = test_intervals,
        iterator = 200,
        pseudocount = 10
    )

    # Both should produce valid models
    expect_s3_class(model_pc1, "gsynth.model")
    expect_s3_class(model_pc10, "gsynth.model")

    # Total k-mers should be the same (pseudocount only affects probabilities)
    expect_equal(model_pc1$total_kmers, model_pc10$total_kmers)

    # CDFs should both be valid but different
    cdf1 <- model_pc1$model_data$cdf[[1]]
    cdf10 <- model_pc10$model_data$cdf[[1]]

    # Higher pseudocount should make distributions more uniform
    expect_false(identical(cdf1, cdf10))

    gvtrack.rm("test_vt")
})

test_that("gsynth.sample misha output size matches interval lengths", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    train_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = train_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = train_intervals,
        iterator = 200
    )

    sample_intervals <- gintervals(
        c(1, 2),
        c(1000, 2000),
        c(1075, 2150)
    )

    output_seq <- tempfile(fileext = ".seq")
    gsynth.sample(
        model,
        output_seq,
        output_format = "misha",
        intervals = sample_intervals,
        seed = 60427
    )

    expected_size <- sum(sample_intervals$end - sample_intervals$start)
    expect_equal(file.size(output_seq), expected_size)

    unlink(output_seq)
    gvtrack.rm("test_vt")
})

test_that("gsynth.train with GC and CG stratification (user use case)", {
    # This test implements the specific use case from the user:
    # stratify on both GC content (capped at 0.7) and CG dinucleotide content
    # (breaks at 0.01, 0.02, 0.03, 0.04, 0.2, capped at 0.04)
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac", "cg_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("cg_frac", NULL, "kmer.frac", kmer = "CG", strand = 1)

    test_intervals <- gintervals(1, 0, 100000)

    # GC content with fine breaks, capped at 0.7
    gc_breaks <- seq(0, 1, 0.025) # 40 bins

    # CG dinucleotide with specific breaks, capped at 0.04
    cg_breaks <- c(0, 0.01, 0.02, 0.03, 0.04, 0.2) # 5 bins

    model <- gsynth.train(
        list(
            expr = "g_frac + c_frac",
            breaks = gc_breaks,
            bin_merge = list(list(from = 0.7, to = c(0.675, 0.7)))
        ),
        list(
            expr = "cg_frac",
            breaks = cg_breaks,
            bin_merge = list(list(from = 0.04, to = c(0.03, 0.04)))
        ),
        intervals = test_intervals,
        iterator = 200
    )

    expect_s3_class(model, "gsynth.model")
    expect_equal(model$n_dims, 2)
    expect_equal(model$dim_specs[[1]]$num_bins, 40)
    expect_equal(model$dim_specs[[2]]$num_bins, 5)
    expect_equal(model$total_bins, 40 * 5) # 200 total bins

    # Verify bin_map for GC dimension (bins 29-40 should map to bin 28)
    gc_bin_map <- model$dim_specs[[1]]$bin_map
    expect_true(all(gc_bin_map[29:40] == 28))

    # Verify bin_map for CG dimension (bin 5 should map to bin 4)
    cg_bin_map <- model$dim_specs[[2]]$bin_map
    expect_equal(as.integer(cg_bin_map[5]), 4)

    # Sample from the trained model
    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = gintervals(1, 0, 10000),
        seed = 60427
    )

    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_equal(nchar(seq_content), 10000)
    expect_true(grepl("^[ACGTN]+$", seq_content))

    unlink(output_fasta)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.sample from model with bin_merge produces valid sequences", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 100000)

    # Train model with aggressive bin merging
    model <- gsynth.train(
        list(
            expr = "g_frac + c_frac",
            breaks = seq(0, 1, 0.1), # 10 bins
            bin_merge = list(
                list(from = c(-Inf, 0.2), to = c(0.2, 0.3)), # Low -> bin 3
                list(from = c(0.7, Inf), to = c(0.6, 0.7)) # High -> bin 7
            )
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Verify bin merging worked
    bin_map <- model$dim_specs[[1]]$bin_map
    expect_true(all(bin_map[1:2] == 3))
    expect_true(all(bin_map[8:10] == 7))

    # Sample and verify valid output
    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = gintervals(1, 0, 5000),
        seed = 12345
    )

    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_equal(nchar(seq_content), 5000)
    expect_true(grepl("^[ACGTN]+$", seq_content))

    unlink(output_fasta)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth flat index computation is correct for 2D", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)), # 5 bins
        list(expr = "c_frac", breaks = seq(0, 0.5, 0.125)), # 4 bins
        intervals = test_intervals,
        iterator = 200
    )

    # Check flat indexing: flat_idx = idx_1 + (idx_2-1) * size_1
    # With 5 bins in dim1 and 4 bins in dim2:
    # - (dim1=1, dim2=1) -> 1
    # - (dim1=5, dim2=1) -> 5
    # - (dim1=1, dim2=2) -> 1 + 1*5 = 6
    # - (dim1=5, dim2=4) -> 5 + 3*5 = 20
    expect_equal(model$dim_sizes, c(5, 4))
    expect_equal(model$total_bins, 20)
    expect_equal(length(model$model_data$cdf), 20)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth flat index computation is correct for 3D", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac", "a_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("a_frac", NULL, "kmer.frac", kmer = "A")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac", breaks = c(0, 0.2, 0.4)), # 2 bins
        list(expr = "c_frac", breaks = c(0, 0.15, 0.3, 0.45)), # 3 bins
        list(expr = "a_frac", breaks = c(0, 0.25, 0.5)), # 2 bins
        intervals = test_intervals,
        iterator = 200
    )

    # Total bins = 2 * 3 * 2 = 12
    expect_equal(model$dim_sizes, c(2, 3, 2))
    expect_equal(model$total_bins, 12)
    expect_equal(length(model$model_data$cdf), 12)
    expect_equal(length(model$per_bin_kmers), 12)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("a_frac")
})

test_that("gsynth.train validates dimension specs correctly", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Test that passing non-list spec fails
    expect_error(
        gsynth.train(
            "test_vt", # Not a list
            intervals = test_intervals,
            iterator = 200
        ),
        "must be a list"
    )

    # Test that passing empty list fails
    expect_error(
        gsynth.train(
            list(), # Empty list
            intervals = test_intervals,
            iterator = 200
        ),
        "must have an 'expr' element"
    )

    gvtrack.rm("test_vt")
})

test_that("gsynth.sample from 3D model works correctly", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac", "a_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("a_frac", NULL, "kmer.frac", kmer = "A")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac", breaks = c(0, 0.2, 0.4, 0.6)), # 3 bins
        list(expr = "c_frac", breaks = c(0, 0.2, 0.4, 0.6)), # 3 bins
        list(expr = "a_frac", breaks = c(0, 0.2, 0.4, 0.6)), # 3 bins
        intervals = test_intervals,
        iterator = 200
    )

    expect_equal(model$total_bins, 27) # 3 * 3 * 3

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = gintervals(1, 0, 5000),
        seed = 60427
    )

    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_equal(nchar(seq_content), 5000)
    expect_true(grepl("^[ACGTN]+$", seq_content))

    unlink(output_fasta)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("a_frac")
})

test_that("gsynth multi-dimensional sampling is reproducible", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)),
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)),
        intervals = test_intervals,
        iterator = 200
    )

    sample_intervals <- gintervals(1, 0, 5000)

    out1 <- tempfile(fileext = ".fa")
    out2 <- tempfile(fileext = ".fa")

    gsynth.sample(model, out1,
        output_format = "fasta",
        intervals = sample_intervals, seed = 42
    )
    gsynth.sample(model, out2,
        output_format = "fasta",
        intervals = sample_intervals, seed = 42
    )

    expect_identical(readLines(out1), readLines(out2))

    unlink(c(out1, out2))
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth bin_merge chains correctly in multi-dimensional model", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 100000)

    # Test that bin_merge affects the right dimensions independently
    model <- gsynth.train(
        list(
            expr = "g_frac + c_frac",
            breaks = seq(0, 1, 0.2), # 5 bins
            bin_merge = list(list(from = 0.8, to = c(0.6, 0.8))) # bin 5 -> bin 4
        ),
        list(
            expr = "g_frac",
            breaks = seq(0, 0.5, 0.1), # 5 bins
            bin_merge = list(list(from = 0.4, to = c(0.3, 0.4))) # bin 5 -> bin 4
        ),
        intervals = test_intervals,
        iterator = 200
    )

    # Check first dimension
    expect_equal(as.integer(model$dim_specs[[1]]$bin_map[5]), 4)
    expect_equal(as.integer(model$dim_specs[[1]]$bin_map[4]), 4)

    # Check second dimension
    expect_equal(as.integer(model$dim_specs[[2]]$bin_map[5]), 4)
    expect_equal(as.integer(model$dim_specs[[2]]$bin_map[4]), 4)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth per_bin_kmers sum equals total_kmers", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    # 1D model
    model_1d <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)),
        intervals = test_intervals,
        iterator = 200
    )
    expect_equal(sum(model_1d$per_bin_kmers), model_1d$total_kmers)

    # 2D model
    model_2d <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.2)),
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)),
        intervals = test_intervals,
        iterator = 200
    )
    expect_equal(sum(model_2d$per_bin_kmers), model_2d$total_kmers)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth.save and gsynth.load preserve multi-dimensional structure", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac", "a_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("a_frac", NULL, "kmer.frac", kmer = "A")

    test_intervals <- gintervals(1, 0, 50000)

    # 3D model with bin_merge
    model <- gsynth.train(
        list(
            expr = "g_frac",
            breaks = seq(0, 0.5, 0.1),
            bin_merge = list(list(from = 0.4, to = c(0.3, 0.4)))
        ),
        list(expr = "c_frac", breaks = seq(0, 0.5, 0.125)),
        list(expr = "a_frac", breaks = seq(0, 0.5, 0.25)),
        intervals = test_intervals,
        iterator = 200
    )

    temp_file <- tempfile(fileext = ".rds")
    gsynth.save(model, temp_file)
    loaded_model <- gsynth.load(temp_file)

    # Verify all dimensional structure is preserved
    expect_equal(loaded_model$n_dims, 3)
    expect_equal(loaded_model$dim_sizes, model$dim_sizes)
    expect_equal(loaded_model$total_bins, model$total_bins)

    # Check dim_specs for all dimensions
    for (d in 1:3) {
        expect_equal(loaded_model$dim_specs[[d]]$expr, model$dim_specs[[d]]$expr)
        expect_equal(loaded_model$dim_specs[[d]]$breaks, model$dim_specs[[d]]$breaks)
        expect_equal(loaded_model$dim_specs[[d]]$num_bins, model$dim_specs[[d]]$num_bins)
        expect_equal(loaded_model$dim_specs[[d]]$bin_map, model$dim_specs[[d]]$bin_map)
    }

    unlink(temp_file)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("a_frac")
})

test_that("gsynth.train with min_obs identifies sparse bins", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create breaks that will have some empty/sparse bins
    # by extending beyond the data range
    min_val <- track_range["Min"]
    max_val <- track_range["Max"]
    range_val <- max_val - min_val
    breaks <- seq(min_val - range_val, max_val + range_val, length.out = 21)

    # Train with a high min_obs threshold to trigger sparse bin detection
    expect_warning(
        model <- gsynth.train(
            list(expr = "test_vt", breaks = breaks),
            intervals = test_intervals,
            iterator = 200,
            min_obs = 1000
        ),
        "bins have fewer than"
    )

    # Should have some sparse bins
    expect_true(length(model$sparse_bins) > 0)
    expect_equal(model$min_obs, 1000)

    # Sparse bins should have NA CDFs
    for (bin_idx in model$sparse_bins) {
        expect_true(all(is.na(model$model_data$cdf[[bin_idx]])))
    }

    # Non-sparse bins should have valid CDFs
    non_sparse <- setdiff(seq_len(model$total_bins), model$sparse_bins)
    if (length(non_sparse) > 0) {
        for (bin_idx in non_sparse[1:min(3, length(non_sparse))]) {
            expect_false(any(is.na(model$model_data$cdf[[bin_idx]])))
        }
    }

    gvtrack.rm("test_vt")
})

test_that("gsynth.train with min_obs=0 has no sparse bins", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(
            expr = "test_vt",
            breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
        ),
        intervals = test_intervals,
        iterator = 200,
        min_obs = 0
    )

    # With min_obs=0, no bins should be sparse
    expect_equal(length(model$sparse_bins), 0)
    expect_equal(model$min_obs, 0)

    gvtrack.rm("test_vt")
})

test_that("gsynth.sample warns when using sparse bins", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create model with sparse bins
    min_val <- track_range["Min"]
    max_val <- track_range["Max"]
    range_val <- max_val - min_val
    breaks <- seq(min_val - range_val, max_val + range_val, length.out = 21)

    suppressWarnings({
        model <- gsynth.train(
            list(expr = "test_vt", breaks = breaks),
            intervals = test_intervals,
            iterator = 200,
            min_obs = 1000
        )
    })

    # Sampling should warn about sparse bins
    output_fasta <- tempfile(fileext = ".fa")
    expect_warning(
        gsynth.sample(
            model,
            output_fasta,
            output_format = "fasta",
            intervals = test_intervals,
            seed = 60427
        ),
        "sparse bins"
    )

    # Output should still be valid
    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_true(grepl("^[ACGTN]+$", seq_content))

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample with sparse bins uses uniform distribution", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create model with very high min_obs so all bins are sparse
    suppressWarnings({
        model <- gsynth.train(
            list(
                expr = "test_vt",
                breaks = seq(track_range["Min"], track_range["Max"], length.out = 11)
            ),
            intervals = test_intervals,
            iterator = 200,
            min_obs = 10000000 # Very high, all bins will be sparse
        )
    })

    # All bins should be sparse
    expect_equal(length(model$sparse_bins), model$total_bins)

    # Sample should still work (with uniform distribution)
    output_fasta <- tempfile(fileext = ".fa")
    suppressWarnings({
        gsynth.sample(
            model,
            output_fasta,
            output_format = "fasta",
            intervals = gintervals(1, 0, 10000),
            seed = 60427
        )
    })

    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")

    # Should have uniform-ish base distribution
    a_count <- sum(strsplit(seq_content, "")[[1]] == "A")
    c_count <- sum(strsplit(seq_content, "")[[1]] == "C")
    g_count <- sum(strsplit(seq_content, "")[[1]] == "G")
    t_count <- sum(strsplit(seq_content, "")[[1]] == "T")

    # Each base should be roughly 25% (with some tolerance)
    total <- nchar(seq_content)
    expect_gt(a_count / total, 0.15)
    expect_lt(a_count / total, 0.35)
    expect_gt(c_count / total, 0.15)
    expect_lt(c_count / total, 0.35)
    expect_gt(g_count / total, 0.15)
    expect_lt(g_count / total, 0.35)
    expect_gt(t_count / total, 0.15)
    expect_lt(t_count / total, 0.35)

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth print shows sparse bins info", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create model with some sparse bins
    min_val <- track_range["Min"]
    max_val <- track_range["Max"]
    range_val <- max_val - min_val
    breaks <- seq(min_val - range_val, max_val + range_val, length.out = 11)

    suppressWarnings({
        model <- gsynth.train(
            list(expr = "test_vt", breaks = breaks),
            intervals = test_intervals,
            iterator = 200,
            min_obs = 5000
        )
    })

    # Print should show sparse bins info
    if (length(model$sparse_bins) > 0) {
        expect_output(print(model), "Sparse bins")
    }

    gvtrack.rm("test_vt")
})

test_that("gsynth.save and gsynth.load preserve sparse_bins", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Create model with sparse bins
    min_val <- track_range["Min"]
    max_val <- track_range["Max"]
    range_val <- max_val - min_val
    breaks <- seq(min_val - range_val, max_val + range_val, length.out = 21)

    suppressWarnings({
        model <- gsynth.train(
            list(expr = "test_vt", breaks = breaks),
            intervals = test_intervals,
            iterator = 200,
            min_obs = 1000
        )
    })

    temp_file <- tempfile(fileext = ".rds")
    gsynth.save(model, temp_file)
    loaded_model <- gsynth.load(temp_file)

    # Sparse bins should be preserved
    expect_equal(loaded_model$sparse_bins, model$sparse_bins)
    expect_equal(loaded_model$min_obs, model$min_obs)

    unlink(temp_file)
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample with bin_merge at sampling time", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    # Train WITHOUT bin_merge
    model <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)), # 10 bins
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)), # 5 bins
        intervals = test_intervals,
        iterator = 200
    )

    # Verify no bin merging during training
    expect_true(all(model$dim_specs[[1]]$bin_map == 1:10))
    expect_true(all(model$dim_specs[[2]]$bin_map == 1:5))

    # Sample WITH bin_merge at sampling time
    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = gintervals(1, 0, 5000),
        seed = 60427,
        bin_merge = list(
            list(list(from = 0.8, to = c(0.7, 0.8))), # Merge bins 9-10 -> 8
            list(list(from = 0.4, to = c(0.3, 0.4))) # Merge bin 5 -> 4
        )
    )

    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_equal(nchar(seq_content), 5000)
    expect_true(grepl("^[ACGTN]+$", seq_content))

    unlink(output_fasta)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth.sample bin_merge can be NULL per dimension", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    # Train with bin_merge on first dimension only
    model <- gsynth.train(
        list(
            expr = "g_frac + c_frac",
            breaks = seq(0, 1, 0.1),
            bin_merge = list(list(from = 0.8, to = c(0.7, 0.8)))
        ),
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)),
        intervals = test_intervals,
        iterator = 200
    )

    # Sample with bin_merge only on second dimension (NULL for first = use training)
    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = gintervals(1, 0, 5000),
        seed = 60427,
        bin_merge = list(
            NULL, # Use training-time bin_map for dim 1
            list(list(from = 0.4, to = c(0.3, 0.4))) # Override for dim 2
        )
    )

    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_equal(nchar(seq_content), 5000)

    unlink(output_fasta)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth.sample bin_merge validation", {
    gdb.init_examples()

    for (vt in c("g_frac", "c_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)),
        list(expr = "g_frac", breaks = seq(0, 0.5, 0.1)),
        intervals = test_intervals,
        iterator = 200
    )

    output_fasta <- tempfile(fileext = ".fa")

    # Wrong number of dimensions in bin_merge
    expect_error(
        gsynth.sample(
            model,
            output_fasta,
            output_format = "fasta",
            intervals = gintervals(1, 0, 5000),
            bin_merge = list(NULL) # Only 1 element for 2D model
        ),
        "2 elements"
    )

    # Wrong type
    expect_error(
        gsynth.sample(
            model,
            output_fasta,
            output_format = "fasta",
            intervals = gintervals(1, 0, 5000),
            bin_merge = "invalid"
        ),
        "must be a list"
    )

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
})

test_that("gsynth.sample bin_merge handles sparse bins from training", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    # Train with sparse bins (no bin_merge during training)
    min_val <- track_range["Min"]
    max_val <- track_range["Max"]
    range_val <- max_val - min_val
    breaks <- seq(min_val - range_val, max_val + range_val, length.out = 11)

    suppressWarnings({
        model <- gsynth.train(
            list(expr = "test_vt", breaks = breaks),
            intervals = test_intervals,
            iterator = 200,
            min_obs = 5000
        )
    })

    # Should have sparse bins
    expect_true(length(model$sparse_bins) > 0)

    # Sample with bin_merge to merge sparse bins into non-sparse
    # Find the middle bins (likely non-sparse) and merge edges into them
    mid_bin <- ceiling(length(breaks) / 2) - 1
    mid_val <- (breaks[mid_bin] + breaks[mid_bin + 1]) / 2

    output_fasta <- tempfile(fileext = ".fa")

    # Use bin_merge at sample time to redirect sparse bins
    # This should reduce/eliminate sparse bin warnings
    suppressWarnings({
        gsynth.sample(
            model,
            output_fasta,
            output_format = "fasta",
            intervals = gintervals(1, 0, 5000),
            seed = 60427,
            bin_merge = list(
                list(
                    list(from = c(-Inf, breaks[3]), to = c(breaks[mid_bin], breaks[mid_bin + 1])),
                    list(from = c(breaks[length(breaks) - 2], Inf), to = c(breaks[mid_bin], breaks[mid_bin + 1]))
                )
            )
        )
    })

    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_equal(nchar(seq_content), 5000)
    expect_true(grepl("^[ACGTN]+$", seq_content))

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample returns vector with output_format='vector'", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(expr = "test_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 6)),
        intervals = test_intervals,
        iterator = 200
    )

    # Sample with output_format = "vector"
    seqs <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 1000),
        seed = 60427
    )

    expect_type(seqs, "character")
    expect_equal(length(seqs), 1)
    expect_equal(nchar(seqs[1]), 1000)
    expect_true(grepl("^[ACGTN]+$", seqs[1]))

    gvtrack.rm("test_vt")
})

test_that("gsynth.sample n_samples generates multiple sequences", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(expr = "test_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 6)),
        intervals = test_intervals,
        iterator = 200
    )

    # Sample 5 times with vector output
    seqs <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 500),
        n_samples = 5,
        seed = 60427
    )

    expect_type(seqs, "character")
    expect_equal(length(seqs), 5)
    for (i in seq_along(seqs)) {
        expect_equal(nchar(seqs[i]), 500)
        expect_true(grepl("^[ACGTN]+$", seqs[i]))
    }

    # Each sample should be different (they use different random sequences)
    unique_seqs <- unique(seqs)
    expect_gt(length(unique_seqs), 1) # At least some should be different

    gvtrack.rm("test_vt")
})

test_that("gsynth.sample n_samples works with FASTA output", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(expr = "test_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 6)),
        intervals = test_intervals,
        iterator = 200
    )

    output_fasta <- tempfile(fileext = ".fa")

    # Sample 3 times to FASTA
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = gintervals(1, 0, 500),
        n_samples = 3,
        seed = 60427
    )

    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)

    # Count headers - should have 3 (one per sample)
    headers <- lines[grepl("^>", lines)]
    expect_equal(length(headers), 3)

    # Headers should include sample numbers
    expect_true(any(grepl("_sample1", headers)))
    expect_true(any(grepl("_sample2", headers)))
    expect_true(any(grepl("_sample3", headers)))

    unlink(output_fasta)
    gvtrack.rm("test_vt")
})

test_that("gsynth.sample n_samples with multiple intervals", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(expr = "test_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 6)),
        intervals = test_intervals,
        iterator = 200
    )

    # 2 intervals x 3 samples = 6 sequences
    sample_intervals <- gintervals(1, c(0, 1000), c(500, 1500))

    seqs <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = sample_intervals,
        n_samples = 3,
        seed = 60427
    )

    expect_equal(length(seqs), 6) # 2 intervals * 3 samples

    # Each should be 500bp
    for (i in seq_along(seqs)) {
        expect_equal(nchar(seqs[i]), 500)
        expect_true(grepl("^[ACGTN]+$", seqs[i]))
    }

    gvtrack.rm("test_vt")
})

test_that("gsynth.sample output_format='vector' requires no output_path", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(expr = "test_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 6)),
        intervals = test_intervals,
        iterator = 200
    )

    # output_path is not required when output_format = "vector"
    seqs <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 100),
        seed = 60427
    )

    expect_type(seqs, "character")
    expect_equal(length(seqs), 1)

    # But it IS required for other formats
    expect_error(
        gsynth.sample(
            model,
            output_format = "fasta",
            intervals = gintervals(1, 0, 100),
            seed = 60427
        ),
        "output_path is required"
    )

    gvtrack.rm("test_vt")
})

test_that("gsynth.sample n_samples with same seed is reproducible", {
    gdb.init_examples()

    if ("test_vt" %in% gvtrack.ls()) {
        gvtrack.rm("test_vt")
    }
    gvtrack.create("test_vt", "dense_track", "avg")

    test_intervals <- gintervals(1, 0, 50000)
    track_range <- gsummary("dense_track", intervals = test_intervals)

    model <- gsynth.train(
        list(expr = "test_vt", breaks = seq(track_range["Min"], track_range["Max"], length.out = 6)),
        intervals = test_intervals,
        iterator = 200
    )

    # Sample twice with same seed
    seqs1 <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 500),
        n_samples = 3,
        seed = 12345
    )

    seqs2 <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 500),
        n_samples = 3,
        seed = 12345
    )

    expect_equal(seqs1, seqs2)

    # Different seed should give different results
    seqs3 <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 500),
        n_samples = 3,
        seed = 54321
    )

    expect_false(identical(seqs1, seqs3))

    gvtrack.rm("test_vt")
})

test_that("gsynth.train works without stratification (0D model)", {
    gdb.init_examples()

    # Train 0D model (no dimensions)
    model <- gsynth.train(
        intervals = gintervals(1, 0, 100000),
        iterator = 1000
    )

    # Check model structure
    expect_s3_class(model, "gsynth.model")
    expect_equal(model$n_dims, 0)
    expect_equal(model$total_bins, 1)
    expect_length(model$dim_specs, 0)
    expect_length(model$dim_sizes, 0)
    expect_true(model$total_kmers > 0)
    expect_equal(length(model$per_bin_kmers), 1)
    expect_equal(length(model$model_data$cdf), 1)

    # Check CDF structure for single bin
    cdf_mat <- model$model_data$cdf[[1]]
    expect_equal(dim(cdf_mat), c(1024, 4))

    # CDF should be valid
    for (ctx in 1:10) {
        expect_true(all(diff(cdf_mat[ctx, ]) >= 0))
        expect_equal(cdf_mat[ctx, 4], 1.0, tolerance = 1e-5)
    }
})

test_that("gsynth.sample works with 0D model", {
    gdb.init_examples()

    # Train 0D model
    model <- gsynth.train(
        intervals = gintervals(1, 0, 100000),
        iterator = 1000
    )

    # Sample as vector
    seqs <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 10000),
        seed = 42
    )

    expect_type(seqs, "character")
    expect_equal(length(seqs), 1)
    expect_true(all(nchar(seqs) > 0))
    expect_true(all(grepl("^[ACGTN]+$", seqs)))
    expect_equal(nchar(seqs[1]), 10000)
})

test_that("0D model can be saved and loaded", {
    gdb.init_examples()

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 1000
    )

    tmp <- tempfile(fileext = ".rds")
    gsynth.save(model, tmp)

    loaded <- gsynth.load(tmp)
    expect_s3_class(loaded, "gsynth.model")
    expect_equal(loaded$n_dims, 0)
    expect_equal(loaded$total_bins, 1)
    expect_equal(loaded$total_kmers, model$total_kmers)
    expect_equal(loaded$per_bin_kmers, model$per_bin_kmers)

    unlink(tmp)
})

test_that("0D model print method works", {
    gdb.init_examples()

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 1000
    )

    output <- capture.output(print(model))
    expect_true(any(grepl("Stratification.*None", output, ignore.case = TRUE)))
    expect_true(any(grepl("single global", output, ignore.case = TRUE)))
    expect_true(any(grepl("Total bins: 1", output)))
})

test_that("0D model with mask works correctly", {
    gdb.init_examples()

    test_intervals <- gintervals(1, 0, 100000)

    # Create a mask
    mask <- gintervals(1, 0, 50000)

    # Train without mask
    model_no_mask <- gsynth.train(
        intervals = test_intervals,
        iterator = 1000
    )

    # Train with mask
    model_with_mask <- gsynth.train(
        mask = mask,
        intervals = test_intervals,
        iterator = 1000
    )

    # Model with mask should have fewer k-mers
    expect_lt(model_with_mask$total_kmers, model_no_mask$total_kmers)
    expect_gt(model_with_mask$total_masked, 0)
    expect_equal(model_no_mask$total_masked, 0)
})

test_that("0D model sampling with mask_copy preserves original sequence", {
    gdb.init_examples()

    test_intervals <- gintervals(1, 0, 50000)

    model <- gsynth.train(
        intervals = test_intervals,
        iterator = 1000
    )

    # Define a mask_copy region (to preserve from original)
    mask_copy <- gintervals(1, 1000, 2000)
    sample_intervals <- gintervals(1, 0, 3000)

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.sample(
        model,
        output_fasta,
        output_format = "fasta",
        intervals = sample_intervals,
        mask_copy = mask_copy,
        seed = 60427
    )

    # Read the sampled sequence
    lines <- readLines(output_fasta)
    sampled_seq <- paste(lines[!grepl("^>", lines)], collapse = "")

    # Get original sequence for the mask region
    original_seq <- gseq.extract(mask_copy)[1]

    # The mask region should match the original
    mask_start_in_sample <- 1001
    mask_end_in_sample <- 2000
    sampled_mask_region <- substr(sampled_seq, mask_start_in_sample, mask_end_in_sample)

    expect_equal(toupper(sampled_mask_region), toupper(original_seq))

    unlink(output_fasta)
})

test_that("0D model with n_samples generates multiple sequences", {
    gdb.init_examples()

    model <- gsynth.train(
        intervals = gintervals(1, 0, 100000),
        iterator = 1000
    )

    # Sample 5 times
    seqs <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = gintervals(1, 0, 1000),
        n_samples = 5,
        seed = 60427
    )

    expect_type(seqs, "character")
    expect_equal(length(seqs), 5)
    for (i in seq_along(seqs)) {
        expect_equal(nchar(seqs[i]), 1000)
        expect_true(grepl("^[ACGTN]+$", seqs[i]))
    }

    # Each sample should be different
    unique_seqs <- unique(seqs)
    expect_gt(length(unique_seqs), 1)
})

test_that("0D model is reproducible with seed", {
    gdb.init_examples()

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 1000
    )

    sample_intervals <- gintervals(1, 0, 5000)

    # Sample twice with same seed
    seqs1 <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = sample_intervals,
        seed = 12345
    )

    seqs2 <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = sample_intervals,
        seed = 12345
    )

    expect_equal(seqs1, seqs2)

    # Different seed should give different results
    seqs3 <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = sample_intervals,
        seed = 54321
    )

    expect_false(identical(seqs1, seqs3))
})

test_that("0D model works with multiple chromosomes", {
    gdb.init_examples()

    # Train on all chromosomes
    model <- gsynth.train(
        intervals = gintervals.all(),
        iterator = 1000
    )

    expect_equal(model$n_dims, 0)
    expect_equal(model$total_bins, 1)

    # Sample from multiple chromosomes
    sample_intervals <- gintervals(
        c(1, 2),
        c(0, 0),
        c(1000, 1000)
    )

    seqs <- gsynth.sample(
        model,
        output_format = "vector",
        intervals = sample_intervals,
        seed = 60427
    )

    expect_equal(length(seqs), 2)
    expect_equal(nchar(seqs[1]), 1000)
    expect_equal(nchar(seqs[2]), 1000)
})

test_that("0D model training message indicates unstratified", {
    gdb.init_examples()

    # Capture messages during training
    messages <- capture.output(
        model <- gsynth.train(
            intervals = gintervals(1, 0, 50000),
            iterator = 1000
        ),
        type = "message"
    )

    # Should mention unstratified or no stratification
    all_messages <- paste(messages, collapse = " ")
    expect_true(grepl("unstratified|no stratification", all_messages, ignore.case = TRUE))
})

test_that("0D model CDF structure is valid", {
    gdb.init_examples()

    model <- gsynth.train(
        intervals = gintervals(1, 0, 100000),
        iterator = 1000
    )

    # Check the single CDF
    cdf_mat <- model$model_data$cdf[[1]]

    # Should be 1024 x 4
    expect_equal(dim(cdf_mat), c(1024, 4))

    # All values should be between 0 and 1
    expect_true(all(cdf_mat >= 0))
    expect_true(all(cdf_mat <= 1))

    # Last column should all be 1 (cumulative)
    expect_true(all(abs(cdf_mat[, 4] - 1) < 1e-5))

    # Each row should be monotonically non-decreasing
    for (ctx in 1:1024) {
        expect_true(all(diff(cdf_mat[ctx, ]) >= -1e-10))
    }
})

test_that("0D model per_bin_kmers equals total_kmers", {
    gdb.init_examples()

    model <- gsynth.train(
        intervals = gintervals(1, 0, 50000),
        iterator = 1000
    )

    # Single bin should contain all k-mers
    expect_equal(length(model$per_bin_kmers), 1)
    expect_equal(model$per_bin_kmers[1], model$total_kmers)
})

test_that("gsynth.train error handling no longer requires dimensions", {
    gdb.init_examples()

    test_intervals <- gintervals(1, 0, 50000)

    # No dimension specs should now work (0D model)
    expect_no_error(
        gsynth.train(intervals = test_intervals, iterator = 200)
    )
})

# Tests for gsynth.random

test_that("gsynth.random generates sequences with uniform probabilities", {
    gdb.init_examples()

    seqs <- gsynth.random(
        intervals = gintervals(1, 0, 10000),
        output_format = "vector",
        seed = 42
    )

    expect_type(seqs, "character")
    expect_equal(length(seqs), 1)
    expect_equal(nchar(seqs[1]), 10000)
    expect_true(grepl("^[ACGTN]+$", seqs[1]))
})

test_that("gsynth.random respects nucleotide probabilities", {
    gdb.init_examples()

    # Generate sequence with only A and T (no G or C)
    seqs <- gsynth.random(
        intervals = gintervals(1, 0, 10000),
        output_format = "vector",
        nuc_probs = c(A = 0.5, C = 0, G = 0, T = 0.5),
        seed = 42
    )

    expect_equal(nchar(seqs[1]), 10000)

    # Count nucleotides
    chars <- strsplit(seqs[1], "")[[1]]
    at_count <- sum(chars %in% c("A", "T"))
    gc_count <- sum(chars %in% c("G", "C"))

    # Note: first 5 nucleotides are sampled uniformly for context initialization,
    # so we may have up to 5 C/G nucleotides even with 0 probability
    expect_lte(gc_count, 5)
    expect_gte(at_count / length(chars), 0.995) # At least 99.5% A/T
})

test_that("gsynth.random generates GC-rich sequences", {
    gdb.init_examples()

    # Generate GC-rich sequence (80% GC)
    seqs <- gsynth.random(
        intervals = gintervals(1, 0, 10000),
        output_format = "vector",
        nuc_probs = c(A = 0.1, C = 0.4, G = 0.4, T = 0.1),
        seed = 42
    )

    # Count nucleotides
    chars <- strsplit(seqs[1], "")[[1]]
    gc_count <- sum(chars %in% c("G", "C"))
    gc_frac <- gc_count / length(chars)

    # Should be roughly 80% GC (with tolerance)
    expect_gt(gc_frac, 0.7)
    expect_lt(gc_frac, 0.9)
})

test_that("gsynth.random handles named nuc_probs in any order", {
    gdb.init_examples()

    # Provide in different order
    seqs <- gsynth.random(
        intervals = gintervals(1, 0, 1000),
        output_format = "vector",
        nuc_probs = c(T = 0.5, G = 0, A = 0.5, C = 0),
        seed = 42
    )

    # Count nucleotides
    chars <- strsplit(seqs[1], "")[[1]]
    at_count <- sum(chars %in% c("A", "T"))
    gc_count <- sum(chars %in% c("G", "C"))

    # Note: first 5 nucleotides are sampled uniformly for context initialization,
    # so we may have up to 5 C/G nucleotides even with 0 probability
    expect_lte(gc_count, 5)
    expect_gte(at_count / length(chars), 0.99) # At least 99% A/T
})

test_that("gsynth.random rejects nuc_probs with duplicated names", {
    gdb.init_examples()

    # Regression: previously, length-4 nuc_probs with duplicated A/A/A/A
    # passed the loose "all in c(A,C,G,T)" check and silently produced
    # NAs after the match() reorder, which propagated through the C++
    # sampler. Now this errors up-front with a clear message.
    expect_error(
        gsynth.random(
            intervals = gintervals(1, 0, 100),
            output_format = "vector",
            nuc_probs = c(A = 0.25, A = 0.25, A = 0.25, A = 0.25),
            seed = 1
        ),
        regexp = "exactly one each of A, C, G, T"
    )
})

test_that("gsynth.random rejects nuc_probs missing a nucleotide", {
    gdb.init_examples()

    # Regression: c(A, C, G, G) - "T" missing, "G" duplicated.
    expect_error(
        gsynth.random(
            intervals = gintervals(1, 0, 100),
            output_format = "vector",
            nuc_probs = c(A = 0.25, C = 0.25, G = 0.25, G = 0.25),
            seed = 1
        ),
        regexp = "exactly one each of A, C, G, T"
    )
})

test_that("gsynth.random normalizes probabilities", {
    gdb.init_examples()

    # Provide non-normalized probabilities
    seqs <- gsynth.random(
        intervals = gintervals(1, 0, 1000),
        output_format = "vector",
        nuc_probs = c(A = 1, C = 1, G = 1, T = 1), # Sums to 4, not 1
        seed = 42
    )

    expect_equal(nchar(seqs[1]), 1000)
    expect_true(grepl("^[ACGTN]+$", seqs[1]))
})

test_that("gsynth.random with n_samples generates multiple sequences", {
    gdb.init_examples()

    seqs <- gsynth.random(
        intervals = gintervals(1, 0, 500),
        output_format = "vector",
        n_samples = 5,
        seed = 42
    )

    expect_equal(length(seqs), 5)
    for (i in seq_along(seqs)) {
        expect_equal(nchar(seqs[i]), 500)
        expect_true(grepl("^[ACGTN]+$", seqs[i]))
    }

    # Sequences should be different
    unique_seqs <- unique(seqs)
    expect_gt(length(unique_seqs), 1)
})

test_that("gsynth.random is reproducible with seed", {
    gdb.init_examples()

    sample_intervals <- gintervals(1, 0, 1000)

    seqs1 <- gsynth.random(
        intervals = sample_intervals,
        output_format = "vector",
        seed = 12345
    )

    seqs2 <- gsynth.random(
        intervals = sample_intervals,
        output_format = "vector",
        seed = 12345
    )

    expect_equal(seqs1, seqs2)

    # Different seed should give different results
    seqs3 <- gsynth.random(
        intervals = sample_intervals,
        output_format = "vector",
        seed = 54321
    )

    expect_false(identical(seqs1, seqs3))
})

test_that("gsynth.random writes FASTA output", {
    gdb.init_examples()

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.random(
        intervals = gintervals(1, 0, 1000),
        output_path = output_fasta,
        output_format = "fasta",
        seed = 42
    )

    expect_true(file.exists(output_fasta))
    lines <- readLines(output_fasta)
    expect_true(grepl("^>", lines[1]))
    seq_content <- paste(lines[!grepl("^>", lines)], collapse = "")
    expect_true(grepl("^[ACGTN]+$", seq_content))
    expect_equal(nchar(seq_content), 1000)

    unlink(output_fasta)
})

test_that("gsynth.random with mask_copy preserves original sequence", {
    gdb.init_examples()

    # Define a mask_copy region
    mask_copy <- gintervals(1, 500, 700)
    sample_intervals <- gintervals(1, 0, 1000)

    output_fasta <- tempfile(fileext = ".fa")
    gsynth.random(
        intervals = sample_intervals,
        output_path = output_fasta,
        output_format = "fasta",
        mask_copy = mask_copy,
        seed = 42
    )

    lines <- readLines(output_fasta)
    sampled_seq <- paste(lines[!grepl("^>", lines)], collapse = "")

    # Get original sequence for the mask region
    original_seq <- gseq.extract(mask_copy)[1]

    # The mask region should match the original
    sampled_mask_region <- substr(sampled_seq, 501, 700)
    expect_equal(toupper(sampled_mask_region), toupper(original_seq))

    unlink(output_fasta)
})

test_that("gsynth.random works with multiple intervals", {
    gdb.init_examples()

    sample_intervals <- gintervals(
        c(1, 2),
        c(0, 0),
        c(500, 500)
    )

    seqs <- gsynth.random(
        intervals = sample_intervals,
        output_format = "vector",
        seed = 42
    )

    expect_equal(length(seqs), 2)
    expect_equal(nchar(seqs[1]), 500)
    expect_equal(nchar(seqs[2]), 500)
})

test_that("gsynth.random error handling", {
    gdb.init_examples()

    # Invalid nuc_probs length
    expect_error(
        gsynth.random(
            intervals = gintervals(1, 0, 100),
            output_format = "vector",
            nuc_probs = c(0.5, 0.5)
        ),
        "length 4"
    )

    # Negative probabilities
    expect_error(
        gsynth.random(
            intervals = gintervals(1, 0, 100),
            output_format = "vector",
            nuc_probs = c(A = -0.1, C = 0.4, G = 0.4, T = 0.3)
        ),
        "non-negative"
    )

    # All zero probabilities
    expect_error(
        gsynth.random(
            intervals = gintervals(1, 0, 100),
            output_format = "vector",
            nuc_probs = c(A = 0, C = 0, G = 0, T = 0)
        ),
        "positive value"
    )

    # Missing output_path for non-vector format
    expect_error(
        gsynth.random(
            intervals = gintervals(1, 0, 100),
            output_format = "fasta"
        ),
        "output_path is required"
    )

    # Invalid nuc_probs names
    expect_error(
        gsynth.random(
            intervals = gintervals(1, 0, 100),
            output_format = "vector",
            nuc_probs = c(X = 0.25, Y = 0.25, Z = 0.25, W = 0.25)
        ),
        "exactly one each of A, C, G, T"
    )
})

test_that("gsynth.random draws every base from nuc_probs, the first bases of an interval and those after an N too", {
    gdb.init_examples()
    only_a <- c(A = 1, C = 0, G = 0, T = 0)
    seqs <- gsynth.random(
        intervals = gintervals(1, seq(0, 9000, 1000), seq(20, 9020, 1000)),
        output_format = "vector", nuc_probs = only_a, seed = 1
    )
    expect_equal(seqs, rep(strrep("A", 20), 10))

    # around the N run at chr1:167280-217280, which preserve_n keeps
    iv <- gintervals(1, 167200, 217400)
    s <- gsynth.random(intervals = iv, output_format = "vector", nuc_probs = only_a, seed = 1)
    expect_equal(s, gsub("[^Nn]", "A", gseq.extract(iv)))
    expect_true(grepl("N", s))
})

test_that("gsynth.random produces uniform distribution with default probs", {
    gdb.init_examples()

    # Generate a longer sequence to get better statistics
    seqs <- gsynth.random(
        intervals = gintervals(1, 0, 40000),
        output_format = "vector",
        seed = 42
    )

    chars <- strsplit(seqs[1], "")[[1]]
    total <- length(chars)

    a_frac <- sum(chars == "A") / total
    c_frac <- sum(chars == "C") / total
    g_frac <- sum(chars == "G") / total
    t_frac <- sum(chars == "T") / total

    # Each should be roughly 25% (with tolerance for randomness)
    expect_gt(a_frac, 0.22)
    expect_lt(a_frac, 0.28)
    expect_gt(c_frac, 0.22)
    expect_lt(c_frac, 0.28)
    expect_gt(g_frac, 0.22)
    expect_lt(g_frac, 0.28)
    expect_gt(t_frac, 0.22)
    expect_lt(t_frac, 0.28)
})

# Tests for gsynth.replace_kmer
test_that("gsynth.replace_kmer basic vector output works", {
    gdb.init_examples()

    # Test basic CG -> GC replacement
    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_format = "vector",
        intervals = gintervals(1, 0, 1000)
    )

    # Check structure
    expect_type(result, "character")
    expect_equal(length(result), 1)
    expect_equal(nchar(result[1]), 1000)

    # Check that all CG instances were replaced
    cg_count <- length(gregexpr("CG", result[1], fixed = TRUE)[[1]])
    if (cg_count == 1 && gregexpr("CG", result[1], fixed = TRUE)[[1]][1] == -1) {
        cg_count <- 0
    }
    expect_equal(cg_count, 0)
})

test_that("gsynth.replace_kmer iterative replacement works correctly", {
    gdb.init_examples()

    # Test with a sequence that should trigger iterative replacement
    # CCG -> CGC after first replacement, then -> GCC after second
    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_format = "vector",
        intervals = gintervals(1, 0, 5000)
    )

    # Should have zero CG dinucleotides
    cg_count <- length(gregexpr("CG", result[1], fixed = TRUE)[[1]])
    if (cg_count == 1 && gregexpr("CG", result[1], fixed = TRUE)[[1]][1] == -1) {
        cg_count <- 0
    }
    expect_equal(cg_count, 0)
})

test_that("gsynth.replace_kmer composition check works", {
    gdb.init_examples()

    # Should succeed with matching composition
    result <- suppressMessages({
        gsynth.replace_kmer(
            target = "CG",
            replacement = "GC",
            output_format = "vector",
            intervals = gintervals(1, 0, 100),
            check_composition = TRUE
        )
    })
    expect_type(result, "character")

    # Should fail with different composition
    expect_error(
        gsynth.replace_kmer(
            target = "CG",
            replacement = "AT",
            output_format = "vector",
            intervals = gintervals(1, 0, 100),
            check_composition = TRUE
        ),
        "Composition mismatch"
    )

    # Should succeed with check disabled
    result <- suppressMessages({
        gsynth.replace_kmer(
            target = "CG",
            replacement = "AT",
            output_format = "vector",
            intervals = gintervals(1, 0, 100),
            check_composition = FALSE
        )
    })
    expect_type(result, "character")
})

test_that("gsynth.replace_kmer FASTA output works", {
    gdb.init_examples()

    output_file <- tempfile(fileext = ".fa")

    # Create FASTA output
    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_path = output_file,
        output_format = "fasta",
        intervals = gintervals(1, 0, 500)
    )

    # Check file exists
    expect_true(file.exists(output_file))

    # Read and validate FASTA format
    lines <- readLines(output_file)
    expect_true(length(lines) > 0)
    expect_true(grepl("^>", lines[1])) # Header line

    # Read sequence and check CG removal
    seq_lines <- lines[!grepl("^>", lines)]
    full_seq <- paste(seq_lines, collapse = "")
    cg_count <- length(gregexpr("CG", full_seq, fixed = TRUE)[[1]])
    if (cg_count == 1 && gregexpr("CG", full_seq, fixed = TRUE)[[1]][1] == -1) {
        cg_count <- 0
    }
    expect_equal(cg_count, 0)

    unlink(output_file)
})

test_that("gsynth.replace_kmer misha binary output works", {
    gdb.init_examples()

    output_file <- tempfile(fileext = ".seq")

    # Create binary output
    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_path = output_file,
        output_format = "misha",
        intervals = gintervals(1, 0, 500)
    )

    # Check file exists
    expect_true(file.exists(output_file))

    # File should have content
    file_info <- file.info(output_file)
    expect_true(file_info$size > 0)

    unlink(output_file)
})

test_that("gsynth.replace_kmer handles multiple intervals", {
    gdb.init_examples()

    # Test with multiple intervals
    intervals <- gintervals(c(1, 1, 2), c(0, 5000, 0), c(1000, 6000, 1000))

    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_format = "vector",
        intervals = intervals
    )

    # Should return one sequence per interval
    expect_equal(length(result), 3)

    # Each sequence should have no CG
    for (seq in result) {
        cg_count <- length(gregexpr("CG", seq, fixed = TRUE)[[1]])
        if (cg_count == 1 && gregexpr("CG", seq, fixed = TRUE)[[1]][1] == -1) {
            cg_count <- 0
        }
        expect_equal(cg_count, 0)
    }
})

test_that("gsynth.replace_kmer works with different k-mer sizes", {
    gdb.init_examples()

    # Test with 3-mer (ACG and CAG have same composition: 1A, 1C, 1G)
    result_3mer <- suppressMessages({
        gsynth.replace_kmer(
            target = "ACG",
            replacement = "CAG",
            output_format = "vector",
            intervals = gintervals(1, 0, 1000),
            check_composition = TRUE
        )
    })

    expect_type(result_3mer, "character")
    expect_equal(length(result_3mer), 1)

    # Check ACG removed
    acg_count <- length(gregexpr("ACG", result_3mer[1], fixed = TRUE)[[1]])
    if (acg_count == 1 && gregexpr("ACG", result_3mer[1], fixed = TRUE)[[1]][1] == -1) {
        acg_count <- 0
    }
    expect_equal(acg_count, 0)

    # Test with 4-mer (CGCG and GCGC have same composition)
    result_4mer <- suppressMessages({
        gsynth.replace_kmer(
            target = "CGCG",
            replacement = "GCGC",
            output_format = "vector",
            intervals = gintervals(1, 0, 1000),
            check_composition = TRUE
        )
    })

    expect_type(result_4mer, "character")
})

test_that("gsynth.replace_kmer validates inputs correctly", {
    gdb.init_examples()

    # Empty target
    expect_error(
        gsynth.replace_kmer(
            target = "",
            replacement = "GC",
            output_format = "vector",
            intervals = gintervals(1, 0, 100)
        ),
        "target must be a non-empty string"
    )

    # Empty replacement
    expect_error(
        gsynth.replace_kmer(
            target = "CG",
            replacement = "",
            output_format = "vector",
            intervals = gintervals(1, 0, 100)
        ),
        "replacement must be a non-empty string"
    )

    # Identical target and replacement
    expect_error(
        gsynth.replace_kmer(
            target = "CG",
            replacement = "CG",
            output_format = "vector",
            intervals = gintervals(1, 0, 100)
        ),
        "target and replacement cannot be identical"
    )

    # Missing output_path for file output
    expect_error(
        gsynth.replace_kmer(
            target = "CG",
            replacement = "GC",
            output_format = "fasta",
            intervals = gintervals(1, 0, 100)
        ),
        "output_path is required"
    )
})

test_that("gsynth.replace_kmer refuses a replacement equal to the target in another case", {
    gdb.init_examples()
    # used to replace every CG by CG forever
    expect_error(
        gsynth.replace_kmer("cg", "CG", output_format = "vector", intervals = gintervals(1, 0, 200), check_composition = FALSE),
        "cannot be identical"
    )
    # the composition check ignores case too
    expect_equal(
        gsynth.replace_kmer("cg", "GC", output_format = "vector", intervals = gintervals(1, 0, 2000)),
        gsynth.replace_kmer("CG", "GC", output_format = "vector", intervals = gintervals(1, 0, 2000))
    )
})

test_that("gsynth.replace_kmer preserves sequence length", {
    gdb.init_examples()

    interval_length <- 2000
    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_format = "vector",
        intervals = gintervals(1, 0, interval_length)
    )

    # Sequence length should be preserved
    expect_equal(nchar(result[1]), interval_length)
})

test_that("gsynth.replace_kmer handles case insensitivity", {
    gdb.init_examples()

    # Target and replacement should work regardless of case
    result_upper <- suppressMessages({
        gsynth.replace_kmer(
            target = "CG",
            replacement = "GC",
            output_format = "vector",
            intervals = gintervals(1, 0, 1000)
        )
    })

    result_lower <- suppressMessages({
        gsynth.replace_kmer(
            target = "cg",
            replacement = "gc",
            output_format = "vector",
            intervals = gintervals(1, 0, 1000)
        )
    })

    # Both should produce uppercase output (allowing for N bases) and remove all CG
    expect_true(grepl("^[ACGTN]+$", result_upper[1], ignore.case = TRUE))
    expect_true(grepl("^[ACGTN]+$", result_lower[1], ignore.case = TRUE))

    # Check CG was removed
    cg_count_upper <- length(gregexpr("CG", toupper(result_upper[1]), fixed = TRUE)[[1]])
    if (cg_count_upper == 1 && gregexpr("CG", toupper(result_upper[1]), fixed = TRUE)[[1]][1] == -1) {
        cg_count_upper <- 0
    }
    expect_equal(cg_count_upper, 0)
})

test_that("gsynth.replace_kmer works with all chromosomes", {
    gdb.init_examples()

    # Use gintervals.all() to process all chromosomes
    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_format = "vector",
        intervals = NULL # NULL should default to all chromosomes
    )

    # Should have sequences for all chromosomes
    all_chroms <- gintervals.all()
    expect_equal(length(result), nrow(all_chroms))

    # Check that each sequence has no CG
    for (seq in result) {
        if (nchar(seq) > 0) {
            cg_count <- length(gregexpr("CG", seq, fixed = TRUE)[[1]])
            if (cg_count == 1 && gregexpr("CG", seq, fixed = TRUE)[[1]][1] == -1) {
                cg_count <- 0
            }
            expect_equal(cg_count, 0)
        }
    }
})

test_that("gsynth.replace_kmer bubble sort behavior", {
    gdb.init_examples()

    # Test that the bubble sort behavior works correctly
    # When we replace CG with GC, sequences like CCG should become GCC
    # not CGC (which would still contain CG)

    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_format = "vector",
        intervals = gintervals(1, 0, 10000)
    )

    # The result should have NO CG dinucleotides at all
    # This verifies the iterative/bubble sort behavior
    cg_count <- length(gregexpr("CG", result[1], fixed = TRUE)[[1]])
    if (cg_count == 1 && gregexpr("CG", result[1], fixed = TRUE)[[1]][1] == -1) {
        cg_count <- 0
    }

    expect_equal(cg_count, 0)
})

test_that("gsynth.replace_kmer maintains base composition when enabled", {
    gdb.init_examples()

    # Read original sequence
    original_seq <- gseq.extract(intervals = gintervals(1, 0, 5000))

    # Count bases in original
    orig_c <- nchar(gsub("[^Cc]", "", original_seq[1]))
    orig_g <- nchar(gsub("[^Gg]", "", original_seq[1]))

    # Replace CG with GC (composition-preserving)
    result <- gsynth.replace_kmer(
        target = "CG",
        replacement = "GC",
        output_format = "vector",
        intervals = gintervals(1, 0, 5000),
        check_composition = TRUE
    )

    # Count bases in result
    result_c <- nchar(gsub("[^Cc]", "", result[1]))
    result_g <- nchar(gsub("[^Gg]", "", result[1]))

    # C and G counts should be identical
    expect_equal(orig_c, result_c)
    expect_equal(orig_g, result_g)
})


# -----------------------------------------------------------------------------
# cell_merge: per-joint-cell CDF redirects
# -----------------------------------------------------------------------------

.cell_merge_train_2d <- function(test_intervals = gintervals(1, 0, 200000)) {
    for (vt in c("g_frac", "c_frac", "cg_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("cg_frac", NULL, "kmer.frac", kmer = "CG")

    gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)), # 10 bins
        list(expr = "cg_frac", breaks = seq(0, 0.1, 0.02)), # 5 bins
        intervals = test_intervals,
        iterator = 200
    )
}

test_that("gsynth.cell_merge resolves value-space to flat indices", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    # Identity redirect (source == target): flat indices should equal
    redirects <- list(
        list(from = c(0.55, 0.03), to = c(0.55, 0.03))
    )
    resolved <- gsynth.cell_merge(model, redirects)
    expect_equal(nrow(resolved), 1L)
    expect_equal(resolved$source_flat, resolved$target_flat)
    # (GC=0.55 -> bin 6 on 0.1-width breaks; CG=0.03 -> bin 2 on 0.02-width breaks)
    expect_equal(resolved$from_1, 6L)
    expect_equal(resolved$from_2, 2L)

    # Non-identity redirect
    redirects <- list(
        list(from = c(0.75, 0.01), to = c(0.55, 0.03))
    )
    resolved <- gsynth.cell_merge(model, redirects)
    expect_equal(nrow(resolved), 1L)
    expect_false(resolved$source_flat == resolved$target_flat)
    expect_equal(resolved$from_1, 8L)
    expect_equal(resolved$from_2, 1L)
    expect_equal(resolved$to_1, 6L)
    expect_equal(resolved$to_2, 2L)

    # Flat index formula: (dim1 - 1) + (dim2 - 1) * dim_sizes[1] + 1
    expect_equal(resolved$source_flat, (8L - 1L) + (1L - 1L) * 10L + 1L)
    expect_equal(resolved$target_flat, (6L - 1L) + (2L - 1L) * 10L + 1L)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.cell_merge accepts a data frame spec", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    df <- data.frame(
        from_1 = c(0.75, 0.85), from_2 = c(0.01, 0.05),
        to_1   = c(0.55, 0.55), to_2   = c(0.03, 0.03)
    )
    resolved <- gsynth.cell_merge(model, df)
    expect_equal(nrow(resolved), 2L)
    expect_equal(resolved$target_flat, rep((6L - 1L) + (2L - 1L) * 10L + 1L, 2L))

    # Missing column should error
    bad_df <- data.frame(from_1 = 0.5, from_2 = 0.05, to_1 = 0.5)
    expect_error(gsynth.cell_merge(model, bad_df), "missing required columns")

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.cell_merge errors on out-of-range values", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    # GC = 1.5 is outside [0, 1]
    expect_error(
        gsynth.cell_merge(
            model,
            list(list(from = c(1.5, 0.05), to = c(0.5, 0.05)))
        ),
        "out of range in dimension 1"
    )
    # CG = 0.5 is outside [0, 0.1]
    expect_error(
        gsynth.cell_merge(
            model,
            list(list(from = c(0.5, 0.05), to = c(0.5, 0.5)))
        ),
        "out of range in dimension 2"
    )
    # Entry length mismatch
    expect_error(
        gsynth.cell_merge(model, list(list(from = c(0.5), to = c(0.5, 0.05)))),
        "length 2"
    )

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.cell_merge honors bin_merge when remapping coordinates", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    # With bin_merge capping GC >= 0.7 into bin [0.6, 0.7) (bin 7),
    # 'from = c(0.85, 0.05)' should resolve to GC bin 7, not 9.
    bin_merge <- list(
        list(list(from = 0.7, to = c(0.6, 0.7))), # GC cap
        NULL
    )
    resolved <- gsynth.cell_merge(
        model,
        list(list(from = c(0.85, 0.05), to = c(0.55, 0.03))),
        bin_merge = bin_merge
    )
    expect_equal(resolved$from_1, 7L)
    expect_equal(resolved$from_2, 3L) # CG=0.05 -> bin 3 on 0.02-width breaks
    expect_equal(resolved$to_1, 6L)

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.sample(cell_merge = identity) produces output identical to no cell_merge", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    out1 <- tempfile(fileext = ".fa")
    out2 <- tempfile(fileext = ".fa")

    gsynth.sample(model, out1,
        output_format = "fasta",
        intervals = gintervals(1, 0, 10000), seed = 12345
    )
    # All-identity cell_merge must be a no-op. Suppress the expected
    # self-redirect warning (tested separately below).
    suppressWarnings(
        gsynth.sample(model, out2,
            output_format = "fasta",
            intervals = gintervals(1, 0, 10000), seed = 12345,
            cell_merge = list(
                list(from = c(0.55, 0.03), to = c(0.55, 0.03))
            )
        )
    )

    lines1 <- readLines(out1)
    lines2 <- readLines(out2)
    seq1 <- paste(lines1[!grepl("^>", lines1)], collapse = "")
    seq2 <- paste(lines2[!grepl("^>", lines2)], collapse = "")
    expect_equal(seq1, seq2)

    unlink(out1)
    unlink(out2)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.sample(cell_merge) swaps source CDF with target and redirects output", {
    gdb.init_examples()

    # Train a tiny 2D model whose cells have distinct training data.
    # We then sample with cell_merge A -> B and verify that the sampled
    # sequence at positions that fall into cell A now matches cell B's
    # sampling distribution (approximated by: sampling the same positions
    # twice yields identical output when the seed is fixed AND cell A's
    # CDF has been replaced by cell B's).
    for (vt in c("g_frac", "c_frac", "cg_frac")) {
        if (vt %in% gvtrack.ls()) gvtrack.rm(vt)
    }
    gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
    gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
    gvtrack.create("cg_frac", NULL, "kmer.frac", kmer = "CG")

    test_intervals <- gintervals(1, 0, 200000)
    model <- gsynth.train(
        list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.1)),
        list(expr = "cg_frac", breaks = seq(0, 0.1, 0.02)),
        intervals = test_intervals,
        iterator = 200
    )

    # Pick any populated (source, target) pair with distinct training data.
    per_bin <- model$per_bin_kmers
    non_empty <- which(per_bin > 0)
    if (length(non_empty) < 2) skip("needs at least two populated cells")

    # Convert flat bin 1 -> per-dim indices for our redirect spec
    flat_to_values <- function(flat_idx) {
        # 1-based flat -> per-dim 1-based
        flat0 <- flat_idx - 1L
        d1 <- (flat0 %% model$dim_sizes[1]) + 1L
        d2 <- (flat0 %/% model$dim_sizes[1]) + 1L
        b1 <- model$dim_specs[[1]]$breaks
        b2 <- model$dim_specs[[2]]$breaks
        c(mean(b1[c(d1, d1 + 1L)]), mean(b2[c(d2, d2 + 1L)]))
    }

    # Find a cell that actually gets sampled from in a small interval so we
    # can observe the redirect in the output. Fall back to any two cells.
    src_flat <- non_empty[1]
    tgt_flat <- non_empty[length(non_empty)]
    from_vals <- flat_to_values(src_flat)
    to_vals <- flat_to_values(tgt_flat)

    # Same seed, two runs:
    #   A) no cell_merge
    #   B) cell_merge that REPLACES cdf_list[[src_flat]] with cdf_list[[tgt_flat]]
    # If src is never hit in the sampling interval, the two outputs match.
    # If src IS hit, the outputs diverge at those positions and the total
    # sequences are NOT identical.
    out1 <- tempfile(fileext = ".fa")
    out2 <- tempfile(fileext = ".fa")

    gsynth.sample(model, out1,
        output_format = "fasta",
        intervals = gintervals(1, 0, 50000), seed = 777
    )
    gsynth.sample(model, out2,
        output_format = "fasta",
        intervals = gintervals(1, 0, 50000), seed = 777,
        cell_merge = list(list(from = from_vals, to = to_vals))
    )

    seq1 <- paste(readLines(out1)[-1], collapse = "")
    seq2 <- paste(readLines(out2)[-1], collapse = "")
    expect_equal(nchar(seq1), nchar(seq2))

    # Apply the same redirect in-R and check it resolves to the expected flat pair
    resolved <- gsynth.cell_merge(
        model, list(list(from = from_vals, to = to_vals))
    )
    expect_equal(resolved$source_flat, src_flat)
    expect_equal(resolved$target_flat, tgt_flat)

    unlink(out1)
    unlink(out2)
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.sample FASTA output writes a samtools-compatible .fai alongside", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    out_fa <- tempfile(fileext = ".fa")
    gsynth.sample(
        model, out_fa,
        output_format = "fasta",
        intervals = gintervals(1, 0, 5000),
        seed = 42
    )

    fai_path <- paste0(out_fa, ".fai")
    expect_true(file.exists(fai_path))

    fai <- read.delim(fai_path, header = FALSE, stringsAsFactors = FALSE)
    colnames(fai) <- c("name", "length", "offset", "linebases", "linewidth")
    expect_equal(nrow(fai), 1L)
    expect_equal(fai$length[1], 5000L)
    expect_equal(fai$linebases[1], 60L)
    expect_equal(fai$linewidth[1], 61L)
    # Single-record file: header at byte 0, first base at byte len(">name\n").
    expect_equal(fai$offset[1], 1L + nchar(fai$name[1]) + 1L)

    # Seek to offset and read linebases bytes; they must be valid base
    # characters (ACGT plus possibly N if preserve_n carried over a gap).
    con <- file(out_fa, "rb")
    seek(con, where = fai$offset[1], origin = "start")
    bytes <- rawToChar(readBin(con, what = "raw", n = fai$linebases[1]))
    close(con)
    expect_true(grepl("^[ACGTN]+$", bytes))

    unlink(c(out_fa, fai_path))
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.sample .fai is correct across multiple FASTA records", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    out_fa <- tempfile(fileext = ".fa")
    intervals <- gintervals.all()
    intervals <- intervals[1:min(3L, nrow(intervals)), , drop = FALSE]

    gsynth.sample(
        model, out_fa,
        output_format = "fasta",
        intervals = intervals,
        seed = 42
    )

    fai <- read.delim(paste0(out_fa, ".fai"), header = FALSE, stringsAsFactors = FALSE)
    colnames(fai) <- c("name", "length", "offset", "linebases", "linewidth")
    expect_equal(nrow(fai), nrow(intervals))
    expect_equal(fai$length, intervals$end - intervals$start)

    # Cross-check: for each entry, seek + read exactly the expected number of
    # bytes for the FASTA sequence block; strip '\n' and confirm length.
    con <- file(out_fa, "rb")
    for (i in seq_len(nrow(fai))) {
        n_full <- fai$length[i] %/% fai$linebases[i]
        tail <- fai$length[i] %% fai$linebases[i]
        bytes_to_read <- n_full * fai$linewidth[i] +
            (if (tail > 0) tail + 1 else 0)
        seek(con, where = fai$offset[i], origin = "start")
        chunk <- rawToChar(readBin(con, what = "raw", n = bytes_to_read))
        expect_equal(nchar(gsub("\n", "", chunk, fixed = TRUE)), fai$length[i])
    }
    close(con)

    unlink(c(out_fa, paste0(out_fa, ".fai")))
    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.sample(cell_merge) warns on self-redirects and duplicates", {
    gdb.init_examples()
    model <- .cell_merge_train_2d()

    # Self-redirect: same source and target
    expect_warning(
        gsynth.sample(model, tempfile(fileext = ".fa"),
            output_format = "fasta",
            intervals = gintervals(1, 0, 2000), seed = 1,
            cell_merge = list(
                list(from = c(0.55, 0.03), to = c(0.55, 0.03))
            )
        ),
        "self-redirect"
    )

    # Duplicate source: two entries redirect the same source cell
    expect_warning(
        gsynth.sample(model, tempfile(fileext = ".fa"),
            output_format = "fasta",
            intervals = gintervals(1, 0, 2000), seed = 1,
            cell_merge = list(
                list(from = c(0.75, 0.01), to = c(0.55, 0.03)),
                list(from = c(0.75, 0.01), to = c(0.45, 0.03))
            )
        ),
        "duplicate source"
    )

    gvtrack.rm("g_frac")
    gvtrack.rm("c_frac")
    gvtrack.rm("cg_frac")
})

test_that("gsynth.sample draws the base after a context the bin does not have from the model's composition", {
    gdb.init_examples()
    dir <- withr::local_tempdir()
    # a sequence without AA or TT: the context AA is never seen, and with pseudocount = 0 its
    # row of the CDF is NA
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
    expect_length(model$sparse_bins, 0)

    # every interval starts with k bases without a context, which can reach the unseen one
    iv <- gintervals(rep("chr1", 500), seq(0, 4990, 10), seq(10, 5000, 10))
    set.seed(1)
    out <- suppressWarnings(suppressMessages(gsynth.sample(model, intervals = iv, output_format = "vector")))
    joined <- paste(out, collapse = "")
    train <- paste0(s, gseq.revcomp(s))
    for (base in c("A", "C", "G", "T")) {
        share <- function(x) lengths(regmatches(x, gregexpr(base, x))) / nchar(x)
        expect_lt(abs(share(joined) - share(train)), 0.05)
    }
})
