create_isolated_test_db()

test_that("gtrack.liftover multi-target aggregation policies", {
    local_db_state()

    # Source genome with a single chromosome
    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 400), collapse = ""), "\n")))

    # Dense track with three bins (values 1, 2, 3; binsize 10)
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 3),
        start = c(0, 10, 20),
        end = c(10, 20, 30),
        stringsAsFactors = FALSE
    )
    src_values <- c(1, 2, 3)
    gtrack.create_dense("agg_dense_src", "Aggregation dense source", src_intervals, src_values, 10, NaN)
    src_track_dir <- file.path(source_db, "tracks", "agg_dense_src.track")

    # Variant with NA in the middle bin
    src_values_na <- c(1, NaN, 3)
    gtrack.create_dense("agg_dense_src_na", "Aggregation dense source NA", src_intervals, src_values_na, 10, NaN)
    src_track_dir_na <- file.path(source_db, "tracks", "agg_dense_src_na.track")

    # Target genome
    setup_db(list(paste0(">chrA\n", paste(rep("T", 400), collapse = ""), "\n")))

    # Chain mappings: all three bins map (partially) into chrA[0,10)
    chain_file <- new_chain_file()
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 400, "+", 0, 10, "chrA", 400, "+", 0, 10, 1) # coverage len 10, value 1
    write_chain_entry(chain_file, "chrsource1", 400, "+", 10, 20, "chrA", 400, "+", 3, 13, 2) # coverage len 7, value 2
    write_chain_entry(chain_file, "chrsource1", 400, "+", 20, 30, "chrA", 400, "+", 7, 17, 3) # coverage len 3, value 3

    lifted_track <- "agg_dense_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    extract_bin <- function(track) {
        res <- gextract(track, gintervals("chrA", 0, 10))
        unique(as.numeric(res[[track]]))
    }

    liftover_with <- function(..., track_dir = src_track_dir, agg = "mean", params = NULL,
                              na.rm = TRUE, min_n = NULL, tgt_policy = "agg", desc = "lifted") {
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
        gtrack.liftover(
            lifted_track, desc, track_dir, chain_file,
            tgt_overlap_policy = tgt_policy,
            multi_target_agg = agg,
            params = params,
            na.rm = na.rm,
            min_n = min_n
        )
        extract_bin(lifted_track)
    }

    expect_equal(liftover_with(), 2) # mean of 1,2,3
    expect_equal(liftover_with(agg = "sum"), 6)
    expect_equal(liftover_with(agg = "min"), 1)
    expect_equal(liftover_with(agg = "max"), 3)
    expect_equal(liftover_with(agg = "median"), 2)
    expect_equal(liftover_with(agg = "count"), 3)

    expect_equal(liftover_with(agg = "first"), 1)
    expect_equal(liftover_with(agg = "last"), 3)
    expect_equal(liftover_with(agg = "nth", params = 2), 2)
    expect_equal(liftover_with(agg = "nth", params = list(n = 3)), 3)

    expect_equal(liftover_with(agg = "max.coverage_len"), 1)
    expect_equal(liftover_with(agg = "min.coverage_len"), 3)
    expect_equal(liftover_with(agg = "max.coverage_frac"), 1)
    expect_equal(liftover_with(agg = "min.coverage_frac"), 3)

    # NA handling
    expect_equal(liftover_with(track_dir = src_track_dir_na, agg = "mean", na.rm = TRUE), 2)
    expect_true(is.nan(liftover_with(track_dir = src_track_dir_na, agg = "mean", na.rm = FALSE)))

    # min_n gating
    expect_true(is.nan(liftover_with(track_dir = src_track_dir_na, agg = "mean", na.rm = TRUE, min_n = 3)))
    expect_equal(liftover_with(track_dir = src_track_dir_na, agg = "mean", na.rm = TRUE, min_n = 2), 2)
})

test_that("gtrack.liftover aggregation edge cases: all NAs", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 100), collapse = ""), "\n")))

    # All NA values
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 3),
        start = c(0, 10, 20),
        end = c(10, 20, 30),
        stringsAsFactors = FALSE
    )
    src_values <- c(NaN, NaN, NaN)
    gtrack.create_dense("all_na_src", "All NA source", src_intervals, src_values, 10, NaN)
    src_track_dir <- file.path(source_db, "tracks", "all_na_src.track")

    setup_db(list(paste0(">chrA\n", paste(rep("T", 100), collapse = ""), "\n")))

    chain_file <- new_chain_file()
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 100, "+", 0, 10, "chrA", 100, "+", 0, 10, 1)
    write_chain_entry(chain_file, "chrsource1", 100, "+", 10, 20, "chrA", 100, "+", 3, 13, 2)
    write_chain_entry(chain_file, "chrsource1", 100, "+", 20, 30, "chrA", 100, "+", 7, 17, 3)

    lifted_track <- "all_na_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # All aggregators should return NA when all values are NA (with na.rm=TRUE)
    for (agg in c("mean", "sum", "min", "max", "median", "first", "last", "max.coverage_len")) {
        gtrack.liftover(
            lifted_track, "test", src_track_dir, chain_file,
            tgt_overlap_policy = "agg",
            multi_target_agg = agg,
            na.rm = TRUE
        )
        res <- gextract(lifted_track, gintervals("chrA", 0, 10))
        expect_true(all(is.nan(res[[lifted_track]])), info = paste("aggregator:", agg))
        gtrack.rm(lifted_track, force = TRUE)
    }

    # count should return 0 for all NAs
    gtrack.liftover(
        lifted_track, "test", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "count",
        na.rm = TRUE
    )
    res <- gextract(lifted_track, gintervals("chrA", 0, 10))
    expect_equal(unique(res[[lifted_track]]), 0)
})

test_that("gtrack.liftover aggregation edge cases: ties and sorting with dense tracks", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 200), collapse = ""), "\n")))

    # Create dense track with values 5, 3, 5, 2 (testing ties)
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 4),
        start = c(0, 10, 20, 30),
        end = c(10, 20, 30, 40),
        stringsAsFactors = FALSE
    )
    src_values <- c(5, 3, 5, 2)
    gtrack.create_dense("tie_src", "Tie source", src_intervals, src_values, 10, NaN)
    src_track_dir <- file.path(source_db, "tracks", "tie_src.track")

    setup_db(list(paste0(">chrB\n", paste(rep("G", 200), collapse = ""), "\n")))

    chain_file <- new_chain_file()
    # Map all to overlapping target locus [50,60)
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 200, "+", 0, 10, "chrB", 200, "+", 50, 60, 1)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 10, 20, "chrB", 200, "+", 50, 60, 2)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 20, 30, "chrB", 200, "+", 50, 60, 3)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 30, 40, "chrB", 200, "+", 50, 60, 4)

    lifted_track <- "tie_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # first: all lie at [50,60), so they go by chain id: chains 1-4 hold 5,3,5,2 -> first (5)
    gtrack.liftover(
        lifted_track, "first", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "first"
    )
    res <- gextract(lifted_track, gintervals("chrB", 50, 60))
    expect_equal(unique(res[[lifted_track]]), 5)
    gtrack.rm(lifted_track, force = TRUE)

    # last: chain 4 (2)
    gtrack.liftover(
        lifted_track, "last", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "last"
    )
    res <- gextract(lifted_track, gintervals("chrB", 50, 60))
    expect_equal(unique(res[[lifted_track]]), 2)
    gtrack.rm(lifted_track, force = TRUE)

    # nth with n=2: chain 2 (3)
    gtrack.liftover(
        lifted_track, "nth", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "nth",
        params = 2
    )
    res <- gextract(lifted_track, gintervals("chrB", 50, 60))
    expect_equal(unique(res[[lifted_track]]), 3)
    gtrack.rm(lifted_track, force = TRUE)

    # min: should be 2
    gtrack.liftover(
        lifted_track, "min", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "min"
    )
    res <- gextract(lifted_track, gintervals("chrB", 50, 60))
    expect_equal(unique(res[[lifted_track]]), 2)
    gtrack.rm(lifted_track, force = TRUE)

    # max: should be 5
    gtrack.liftover(
        lifted_track, "max", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "max"
    )
    res <- gextract(lifted_track, gintervals("chrB", 50, 60))
    expect_equal(unique(res[[lifted_track]]), 5)
})

test_that("gtrack.liftover median with even/odd numbers of contributors", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 200), collapse = ""), "\n")))

    # Create track with 4 values for even-count median test
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 4),
        start = c(0, 10, 20, 30),
        end = c(10, 20, 30, 40),
        stringsAsFactors = FALSE
    )
    src_values <- c(1, 2, 3, 4)
    gtrack.create_dense("median_even_src", "Median even", src_intervals, src_values, 10, NaN)
    src_track_dir_even <- file.path(source_db, "tracks", "median_even_src.track")

    # Create track with 3 values for odd-count median test
    src_intervals_odd <- data.frame(
        chrom = rep("chrsource1", 3),
        start = c(50, 60, 70),
        end = c(60, 70, 80),
        stringsAsFactors = FALSE
    )
    src_values_odd <- c(5, 7, 9)
    gtrack.create_dense("median_odd_src", "Median odd", src_intervals_odd, src_values_odd, 10, NaN)
    src_track_dir_odd <- file.path(source_db, "tracks", "median_odd_src.track")

    setup_db(list(paste0(">chrD\n", paste(rep("T", 200), collapse = ""), "\n")))

    # Even count test
    chain_file_even <- new_chain_file()
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file_even, "chrsource1", 200, "+", 0, 10, "chrD", 200, "+", 10, 20, 1)
    write_chain_entry(chain_file_even, "chrsource1", 200, "+", 10, 20, "chrD", 200, "+", 10, 20, 2)
    write_chain_entry(chain_file_even, "chrsource1", 200, "+", 20, 30, "chrD", 200, "+", 10, 20, 3)
    write_chain_entry(chain_file_even, "chrsource1", 200, "+", 30, 40, "chrD", 200, "+", 10, 20, 4)

    lifted_track <- "median_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # Median of 1,2,3,4 should be (2+3)/2 = 2.5
    gtrack.liftover(
        lifted_track, "median even", src_track_dir_even, chain_file_even,
        tgt_overlap_policy = "agg",
        multi_target_agg = "median"
    )
    res <- gextract(lifted_track, gintervals("chrD", 10, 20))
    expect_equal(unique(res[[lifted_track]]), 2.5)
    gtrack.rm(lifted_track, force = TRUE)

    # Odd count test
    chain_file_odd <- new_chain_file()
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file_odd, "chrsource1", 200, "+", 50, 60, "chrD", 200, "+", 30, 40, 1)
    write_chain_entry(chain_file_odd, "chrsource1", 200, "+", 60, 70, "chrD", 200, "+", 30, 40, 2)
    write_chain_entry(chain_file_odd, "chrsource1", 200, "+", 70, 80, "chrD", 200, "+", 30, 40, 3)

    # Median of 5,7,9 should be 7
    gtrack.liftover(
        lifted_track, "median odd", src_track_dir_odd, chain_file_odd,
        tgt_overlap_policy = "agg",
        multi_target_agg = "median"
    )
    res <- gextract(lifted_track, gintervals("chrD", 30, 40))
    expect_equal(unique(res[[lifted_track]]), 7)
})

test_that("gtrack.liftover aggregation for sparse tracks", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 200), collapse = ""), "\n")))

    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 3),
        start = c(0, 10, 20),
        end = c(10, 20, 30),
        stringsAsFactors = FALSE
    )
    src_vals <- c(5, 7, 11)
    gtrack.create_sparse("agg_sparse_src", "Aggregation sparse source", src_intervals, src_vals)
    src_track_dir <- file.path(source_db, "tracks", "agg_sparse_src.track")

    setup_db(list(paste0(">chrB\n", paste(rep("G", 200), collapse = ""), "\n")))

    chain_file <- new_chain_file()
    # Map each interval onto the same target locus
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 200, "+", 0, 10, "chrB", 200, "+", 100, 110, 1)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 10, 20, "chrB", 200, "+", 100, 110, 2)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 20, 30, "chrB", 200, "+", 100, 110, 3)

    lifted_track <- "agg_sparse_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    gtrack.liftover(
        lifted_track, "sum sparse", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "sum"
    )
    vals <- gextract(lifted_track, gintervals("chrB", 100, 110))[[lifted_track]]
    expect_true(all(vals == 23))

    gtrack.rm(lifted_track, force = TRUE)
    gtrack.liftover(
        lifted_track, "count sparse", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "count"
    )
    vals <- gextract(lifted_track, gintervals("chrB", 100, 110))[[lifted_track]]
    expect_true(all(vals == 3))

    gtrack.rm(lifted_track, force = TRUE)
    gtrack.liftover(
        lifted_track, "first sparse", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "first"
    )
    # the three pieces lie at [100,110), so they go by chain id: chain 1 holds 5
    vals <- gextract(lifted_track, gintervals("chrB", 100, 110))[[lifted_track]]
    expect_true(all(vals == 5))

    gtrack.rm(lifted_track, force = TRUE)
    gtrack.liftover(
        lifted_track, "nth sparse", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "nth",
        params = 2
    )
    vals <- gextract(lifted_track, gintervals("chrB", 100, 110))[[lifted_track]]
    expect_true(all(vals == 7))

    gtrack.rm(lifted_track, force = TRUE)
    gtrack.liftover(
        lifted_track, "min_n sparse", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "sum",
        min_n = 4
    )
    vals <- gextract(lifted_track, gintervals("chrB", 100, 110))[[lifted_track]]
    expect_true(all(is.nan(vals)))
})

test_that("gtrack.liftover nth aggregator validates params", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 100), collapse = ""), "\n")))

    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 1),
        start = 0,
        end = 10,
        stringsAsFactors = FALSE
    )
    src_vals <- 1
    gtrack.create_sparse("agg_sparse_single", "single", src_intervals, src_vals)
    src_track_dir <- file.path(source_db, "tracks", "agg_sparse_single.track")

    setup_db(list(paste0(">chrC\n", paste(rep("C", 100), collapse = ""), "\n")))

    chain_file <- new_chain_file()
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 100, "+", 0, 10, "chrC", 100, "+", 0, 10, 1)

    expect_error(
        gtrack.liftover(
            "nth_bad", "desc", src_track_dir, chain_file,
            multi_target_agg = "nth",
            tgt_overlap_policy = "agg"
        ),
        "params must be supplied for 'nth' aggregation"
    )

    expect_error(
        gtrack.liftover(
            "nth_bad2", "desc", src_track_dir, chain_file,
            multi_target_agg = "nth",
            params = list(),
            tgt_overlap_policy = "agg"
        ),
        "params list must contain an element 'n' for 'nth'",
        fixed = TRUE
    )
})

test_that("gtrack.liftover aggregation with non-consecutive overlapping chains", {
    local_db_state()

    # Test aggregation when overlapping chains are separated by non-overlapping ones
    # This tests that the aggregation finds ALL overlapping chains, not just consecutive ones

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 200), collapse = ""), "\n")))

    # Create track with interval that overlaps first two chains (but not the third)
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = "chrsource1",
        start = 20,
        end = 30,
        stringsAsFactors = FALSE
    )
    gtrack.create_sparse("nc_overlap_src", "Non-consecutive overlap", src_intervals, 100)
    src_track_dir <- file.path(source_db, "tracks", "nc_overlap_src.track")

    setup_db(list(
        ">chr1\n", paste(rep("A", 100), collapse = ""), "\n",
        ">chr2\n", paste(rep("C", 100), collapse = ""), "\n",
        ">chr3\n", paste(rep("G", 100), collapse = ""), "\n"
    ))

    chain_file <- new_chain_file()
    # Chains with same start (will be consecutive in sorted array)
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 200, "+", 10, 40, "chr1", 100, "+", 0, 30, 1)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 10, 40, "chr2", 100, "+", 0, 30, 2)
    # Non-overlapping chain that separates the above in iteration order
    write_chain_entry(chain_file, "chrsource1", 200, "+", 50, 60, "chr3", 100, "+", 0, 10, 3)

    lifted_track <- "nc_overlap_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # Should find both overlapping chains and aggregate (count=2)
    gtrack.liftover(
        lifted_track, "test", src_track_dir, chain_file,
        src_overlap_policy = "keep",
        tgt_overlap_policy = "agg",
        multi_target_agg = "count"
    )

    result <- gextract(lifted_track, gintervals.all())

    # Both chr1 and chr2 should appear (the source interval overlaps both chains)
    expect_true("chr1" %in% result$chrom)
    expect_true("chr2" %in% result$chrom)
    expect_false("chr3" %in% result$chrom)
})

test_that("gtrack.liftover aggregation with chains of varying lengths starting at same position", {
    local_db_state()

    # Multiple chains starting at same source position but with different lengths
    # Tests deterministic ordering and correct aggregation

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 300), collapse = ""), "\n")))

    # Interval that overlaps all chains
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = "chrsource1",
        start = 105,
        end = 115,
        stringsAsFactors = FALSE
    )
    gtrack.create_sparse("varylen_src", "Varying length", src_intervals, 50)
    src_track_dir <- file.path(source_db, "tracks", "varylen_src.track")

    setup_db(list(
        ">chr1\n", paste(rep("T", 200), collapse = ""), "\n",
        ">chr2\n", paste(rep("C", 200), collapse = ""), "\n",
        ">chr3\n", paste(rep("G", 200), collapse = ""), "\n"
    ))

    chain_file <- new_chain_file()
    # All start at 100 but have different lengths
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 300, "+", 100, 120, "chr1", 200, "+", 0, 20, 1) # len=20
    write_chain_entry(chain_file, "chrsource1", 300, "+", 100, 103, "chr2", 200, "+", 0, 3, 2) # len=3 (won't overlap interval at 105)
    write_chain_entry(chain_file, "chrsource1", 300, "+", 100, 130, "chr3", 200, "+", 0, 30, 3) # len=30

    lifted_track <- "varylen_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # Our interval [105,115) overlaps chains 1 and 3, but not 2 (which ends at 103)
    gtrack.liftover(
        lifted_track, "test", src_track_dir, chain_file,
        src_overlap_policy = "keep",
        tgt_overlap_policy = "agg",
        multi_target_agg = "count"
    )

    result <- gextract(lifted_track, gintervals.all())

    # Should get 2 results (chr1 and chr3)
    expect_equal(nrow(result), 2)
    expect_true("chr1" %in% result$chrom)
    expect_true("chr3" %in% result$chrom)
    expect_false("chr2" %in% result$chrom)
})

test_that("gtrack.liftover aggregation with reverse strand preserves correct values", {
    local_db_state()

    # Test that aggregation works correctly with reverse strand mappings

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 200), collapse = ""), "\n")))

    # Create track with three distinct values
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 3),
        start = c(10, 50, 100),
        end = c(20, 60, 110),
        stringsAsFactors = FALSE
    )
    src_vals <- c(10, 20, 30)
    gtrack.create_sparse("rev_strand_src", "Reverse strand", src_intervals, src_vals)
    src_track_dir <- file.path(source_db, "tracks", "rev_strand_src.track")

    setup_db(list(">chr1\n", paste(rep("T", 300), collapse = ""), "\n"))

    chain_file <- new_chain_file()
    # Map with reverse strand
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 200, "+", 0, 150, "chr1", 300, "-", 150, 300, 1)

    lifted_track <- "rev_strand_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # Test sum aggregation
    gtrack.liftover(
        lifted_track, "test", src_track_dir, chain_file,
        tgt_overlap_policy = "agg",
        multi_target_agg = "sum"
    )

    result <- gextract(lifted_track, gintervals.all())

    # All three intervals should be mapped
    expect_equal(nrow(result), 3)
    # Sum of all values in result should equal sum of source values
    expect_equal(sum(result[[lifted_track]]), sum(src_vals))
})

test_that("gtrack.liftover aggregation finds earlier long overlap when hint is to the right", {
    local_db_state()

    # Tests the prefix-max fallback logic for finding earlier overlapping chains
    # when the hint points past them

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 200), collapse = ""), "\n")))

    # Two intervals: Q1 and Q2
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = "chrsource1",
        start = c(70, 90),
        end = c(71, 91),
        stringsAsFactors = FALSE
    )
    src_vals <- c(100, 200)
    gtrack.create_sparse("long_overlap_src", "Long overlap", src_intervals, src_vals)
    src_track_dir <- file.path(source_db, "tracks", "long_overlap_src.track")

    setup_db(list(
        ">chr1\n", paste(rep("A", 200), collapse = ""), "\n",
        ">chr2\n", paste(rep("C", 200), collapse = ""), "\n",
        ">chr3\n", paste(rep("G", 200), collapse = ""), "\n"
    ))

    chain_file <- new_chain_file()
    # A: [0,100) -> chr1 (overlaps both Q1 and Q2)
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 200, "+", 0, 100, "chr1", 200, "+", 0, 100, 1)
    # B: [15,16) -> chr2 (does not overlap Q1 or Q2)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 15, 16, "chr2", 200, "+", 0, 1, 2)
    # C: [80,110) -> chr3 (overlaps Q2 only)
    write_chain_entry(chain_file, "chrsource1", 200, "+", 80, 110, "chr3", 200, "+", 0, 30, 3)

    lifted_track <- "long_overlap_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    gtrack.liftover(
        lifted_track, "test", src_track_dir, chain_file,
        src_overlap_policy = "keep",
        tgt_overlap_policy = "agg",
        multi_target_agg = "sum"
    )

    result <- gextract(lifted_track, gintervals.all())

    # Q1 (val=100) should map to chr1 only: 1 occurrence
    # Q2 (val=200) should map to chr1 AND chr3: 2 occurrences
    # Total: 3 rows
    expect_equal(nrow(result), 3)
    expect_equal(sum(result[[lifted_track]] == 100), 1)
    expect_equal(sum(result[[lifted_track]] == 200), 2)
    expect_true("chr1" %in% result$chrom[result[[lifted_track]] == 200])
    expect_true("chr3" %in% result$chrom[result[[lifted_track]] == 200])
})

test_that("gtrack.liftover aggregation with dense cluster of same-start chains", {
    local_db_state()

    # Many chains starting at same position with varying lengths
    # Tests that aggregation handles large numbers of contributors correctly

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 1000), collapse = ""), "\n")))

    # Interval that overlaps many chains
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = "chrsource1",
        start = 60,
        end = 61,
        stringsAsFactors = FALSE
    )
    gtrack.create_sparse("dense_cluster_src", "Dense cluster", src_intervals, 77)
    src_track_dir <- file.path(source_db, "tracks", "dense_cluster_src.track")

    setup_db(list(
        ">chr1\n", paste(rep("A", 5000), collapse = ""), "\n",
        ">chr2\n", paste(rep("C", 5000), collapse = ""), "\n"
    ))

    chain_file <- new_chain_file()
    # Create 50 chains all starting at source1[50] with varying lengths
    for (i in 1:50) {
        len <- i + 10 # lengths 11 to 60
        target_chrom <- if (i %% 2 == 0) "chr1" else "chr2"
        # Chain file uses "chrsource1" to match database chromosome name
        write_chain_entry(
            chain_file, "chrsource1", 1000, "+", 50, 50 + len,
            target_chrom, 5000, "+", i * 20, i * 20 + len, i
        )
    }

    lifted_track <- "dense_cluster_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # Query at 60 overlaps chains where 50+length > 60, i.e., length > 10
    # All 50 chains have length >= 11, so all should overlap
    gtrack.liftover(
        lifted_track, "test", src_track_dir, chain_file,
        src_overlap_policy = "keep",
        tgt_overlap_policy = "agg",
        multi_target_agg = "mean"
    )

    result <- gextract(lifted_track, gintervals.all())

    # Should find many overlapping chains
    expect_true(nrow(result) >= 40) # At least most chains
    expect_true(nrow(result) <= 50) # At most all chains

    # All values should be 77 (mean of 77 is 77)
    expect_true(all(result[[lifted_track]] == 77))
})

test_that("gtrack.liftover aggregation with partial overlaps and varying coverage", {
    local_db_state()

    # Test coverage-based aggregators with varying overlap lengths
    # Create source intervals that will have different coverage lengths when lifted

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 200), collapse = ""), "\n")))

    # Create track with intervals that will map with different coverage
    # Database chromosome name is "chrsource1" (from filename chrsource1.fasta)
    src_intervals <- data.frame(
        chrom = rep("chrsource1", 3),
        start = c(10, 40, 70),
        end = c(40, 70, 100), # all 30bp long
        stringsAsFactors = FALSE
    )
    src_vals <- c(100, 200, 300)
    gtrack.create_sparse("partial_overlap_src", "Partial overlap", src_intervals, src_vals)
    src_track_dir <- file.path(source_db, "tracks", "partial_overlap_src.track")

    setup_db(list(">chr1\n", paste(rep("C", 300), collapse = ""), "\n"))

    chain_file <- new_chain_file()
    # Create overlapping chains that will create different coverage lengths
    # Chain 1: source1[0,50) -> chr1[0,50) - will cover all of interval 1 (30bp) and part of interval 2
    # Chain file uses "chrsource1" to match database chromosome name
    write_chain_entry(chain_file, "chrsource1", 200, "+", 0, 50, "chr1", 300, "+", 0, 50, 1)
    # Chain 2: chrsource1[30,80) -> chr1[30,80) - overlaps all three source intervals partially
    write_chain_entry(chain_file, "chrsource1", 200, "+", 30, 80, "chr1", 300, "+", 30, 80, 2)
    # Chain 3: chrsource1[60,120) -> chr1[60,120) - will cover all of interval 3 (30bp) and part of interval 2
    write_chain_entry(chain_file, "chrsource1", 200, "+", 60, 120, "chr1", 300, "+", 60, 120, 3)

    lifted_track <- "partial_overlap_lifted"
    withr::defer({
        if (gtrack.exists(lifted_track)) gtrack.rm(lifted_track, force = TRUE)
    })

    # Use max.coverage_len - should pick the contributor with longest overlap
    # Use auto policy to handle target overlaps properly
    gtrack.liftover(
        lifted_track, "test", src_track_dir, chain_file,
        src_overlap_policy = "keep",
        tgt_overlap_policy = "auto",
        multi_target_agg = "max.coverage_len"
    )

    result <- gextract(lifted_track, gintervals.all())

    # Should have at least one result
    expect_true(nrow(result) > 0)
    # All values should be from our source track
    expect_true(all(result[[lifted_track]] %in% c(100, 200, 300)))
})

# Regression: under tgt_overlap_policy = "agg", a source contribution whose mapped
# target interval spans a bin boundary must not be dropped when an overlapping
# sibling (a parallel chain kept by "agg") shares that interval. The FIXED_BIN
# sweep used to over-advance its cursor past the first of two overlapping
# contributions, so the spanning contribution was lost for the *next* bin. With a
# finite + NaN pair this surfaced as a spurious NaN; with two finite values it
# silently dropped one. (Found via a mouse->human lift where a main-chrom chain and
# an unplaced-scaffold chain mapped to the same target interval.)
test_that("gtrack.liftover agg: boundary-spanning contribution survives an overlapping NaN sibling", {
    local_db_state()

    src_seq <- paste(rep("A", 60), collapse = "")
    source_db <- setup_source_db(list(
        paste0(">source1\n", src_seq, "\n"),
        paste0(">source2\n", src_seq, "\n")
    ))
    # Dense binsize-20 source: source1 finite (5), source2 NaN.
    gtrack.create_dense(
        "agg_span_src", "boundary-span source",
        data.frame(
            chrom = c("chrsource1", "chrsource2"),
            start = c(0L, 0L), end = c(60L, 60L), stringsAsFactors = FALSE
        ),
        c(5, NaN), 20, NaN
    )
    src_dir <- file.path(source_db, "tracks", "agg_span_src.track")

    setup_db(list(paste0(">chrA\n", paste(rep("T", 60), collapse = ""), "\n")))

    # Both source chroms map their first 20bp bin onto the SAME target interval
    # [10,30), which straddles target bins [0,20) and [20,40). Distinct chain ids;
    # chrsource1 (finite) sorts before chrsource2 (NaN).
    chain <- new_chain_file()
    write_chain_entry(chain, "chrsource1", 60, "+", 0, 20, "chrA", 60, "+", 10, 30, 1)
    write_chain_entry(chain, "chrsource2", 60, "+", 0, 20, "chrA", 60, "+", 10, 30, 2)

    lifted <- "agg_span_lifted"
    withr::defer(if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE))
    gtrack.liftover(lifted, "x", src_dir, chain,
        tgt_overlap_policy = "agg", multi_target_agg = "max"
    )
    res <- gextract(lifted, gintervals("chrA", 0, 40), iterator = 20)
    # Both bins overlapping [10,30) keep the finite value; pre-fix bin [20,40)
    # collected only the NaN sibling and returned NaN.
    expect_equal(res[res$start == 0, lifted], 5)
    expect_equal(res[res$start == 20, lifted], 5)
})

test_that("gtrack.liftover agg: overlapping sibling does not drop a boundary-spanning finite value", {
    local_db_state()

    src_seq <- paste(rep("A", 60), collapse = "")
    source_db <- setup_source_db(list(
        paste0(">source1\n", src_seq, "\n"),
        paste0(">source2\n", src_seq, "\n")
    ))
    # Two finite sources (5 and 9) mapping to the same boundary-spanning interval.
    gtrack.create_dense(
        "agg_span_src2", "boundary-span source 2",
        data.frame(
            chrom = c("chrsource1", "chrsource2"),
            start = c(0L, 0L), end = c(60L, 60L), stringsAsFactors = FALSE
        ),
        c(5, 9), 20, NaN
    )
    src_dir <- file.path(source_db, "tracks", "agg_span_src2.track")

    setup_db(list(paste0(">chrA\n", paste(rep("T", 60), collapse = ""), "\n")))

    chain <- new_chain_file()
    write_chain_entry(chain, "chrsource1", 60, "+", 0, 20, "chrA", 60, "+", 10, 30, 1)
    write_chain_entry(chain, "chrsource2", 60, "+", 0, 20, "chrA", 60, "+", 10, 30, 2)

    lifted <- "agg_span_lifted2"
    withr::defer(if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE))
    gtrack.liftover(lifted, "x", src_dir, chain,
        tgt_overlap_policy = "agg", multi_target_agg = "max"
    )
    res <- gextract(lifted, gintervals("chrA", 0, 40), iterator = 20)
    # max over both overlapping chains = 9 in BOTH bins; pre-fix the second bin
    # dropped one contributor.
    expect_equal(res[res$start == 0, lifted], 9)
    expect_equal(res[res$start == 20, lifted], 9)
})

# Regression: under na.rm=TRUE, when ONE chain maps both a finite and a NaN source
# bin into the same target bin (common with phase-offset chains), aggregate_values
# used to OR-merge is_na over the whole chain and drop the finite value too.
test_that("gtrack.liftover agg: na.rm keeps a chain's finite piece when the same chain also maps a NaN piece into the bin", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 80), collapse = ""), "\n")))
    # dense 20bp: bin0=5 (finite), bin1=NaN, bin2=5
    gtrack.create_dense(
        "isna_src", "mixed finite/NaN source",
        data.frame(chrom = "chrsource1", start = c(0L, 20L, 40L), end = c(20L, 40L, 60L), stringsAsFactors = FALSE),
        c(5, NaN, 5), 20, NaN
    )
    src_dir <- file.path(source_db, "tracks", "isna_src.track")

    setup_db(list(paste0(">chrA\n", paste(rep("T", 80), collapse = ""), "\n")))

    # One chain, 1:1, offset 10: src[0,60)->tgt[10,70). So src bin0[0,20)->tgt[10,30),
    # bin1[20,40)(NaN)->tgt[30,50). Target bin [20,40) then gets a finite piece (bin0,
    # tgt[20,30)) and a NaN piece (bin1, tgt[30,40)) from the SAME chain.
    chain <- new_chain_file()
    write_chain_entry(chain, "chrsource1", 80, "+", 0, 60, "chrA", 80, "+", 10, 70, 1)

    lifted <- "isna_lifted"
    withr::defer(if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE))
    for (agg in c("mean", "max")) {
        if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE)
        gtrack.liftover(lifted, "x", src_dir, chain, tgt_overlap_policy = "agg", multi_target_agg = agg, na.rm = TRUE)
        v <- gextract(lifted, gintervals("chrA", 20, 40), iterator = 20)[[lifted]]
        expect_equal(v, 5, info = agg) # finite piece survives; NaN piece must not poison the bin
    }
})

# Regression: the 2D liftover walked source rects in quadtree (spatial) order while
# carrying a map_interval hint, which is only valid for coordinate-sorted access. A
# multi-block chain then dropped rects whose iteration order moved the hint backward.
test_that("gtrack.liftover 2D: a multi-block chain does not drop rects", {
    local_db_state()

    SZ <- 10000L
    mk_pc_db <- function(nm) {
        d <- tempfile("liftagg2d_")
        dir.create(d)
        fa <- file.path(d, paste0(nm, ".fasta")) # chrom name derives from the file name
        cat(sprintf(">%s\n%s\n", nm, paste(rep("A", SZ), collapse = "")), file = fa)
        db <- tempfile("liftagg2d_db_")
        suppressMessages(gdb.create(groot = db, fasta = fa, format = "per-chromosome"))
        withr::defer(
            {
                unlink(db, recursive = TRUE)
                unlink(d, recursive = TRUE)
            },
            envir = testthat::teardown_env()
        )
        db
    }

    src_db <- mk_pc_db("source1")
    gdb.init(src_db)
    # two rects: one at high x, one at low x, so spatial iteration moves the hint backward
    intervs <- gintervals.2d("source1", c(5000, 750), c(5050, 800), "source1", c(5000, 0), c(5050, 50))
    gtrack.2d.create("src2d", "x", intervs, c(11, 31))
    src_dir <- file.path(src_db, "tracks", "src2d.track")

    tgt_db <- mk_pc_db("chr1")
    gdb.init(tgt_db)
    chain <- new_chain_file()
    for (s in seq(0L, SZ - 200L, by = 200L)) {
        write_chain_entry(chain, "source1", SZ, "+", s, s + 200, "chr1", SZ, "+", s, s + 200, s / 200 + 1)
    }

    lifted <- "lh2d"
    withr::defer(if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE))
    gtrack.liftover(lifted, "x", src_dir, chain, tgt_overlap_policy = "keep")
    res <- gextract(lifted, gintervals.2d.all())
    expect_equal(nrow(res), 2L) # both rects survive; pre-fix the low-x rect was dropped
    expect_setequal(res[["lh2d"]], c(11, 31))
})

# Regression for #142: 2D liftover must aggregate OVERLAPPING mapped rectangles.
# Disjoint source rects can map onto overlapping target rects (x and y are shifted
# independently by a multi-block "keep" chain). Pre-fix those overlapping rects were
# inserted straight into the StatQuadTree (corruption / double-counting) and
# multi_target_agg was a no-op for 2D. Now the 2D path coordinate-compresses into
# disjoint cells and aggregates per cell, like the 1D path.
test_that("gtrack.liftover 2D: overlapping mapped rects are aggregated", {
    local_db_state()

    SZ <- 1000L
    mk_pc_db <- function(nm) {
        d <- tempfile("lift2dagg_")
        dir.create(d)
        fa <- file.path(d, paste0(nm, ".fasta"))
        cat(sprintf(">%s\n%s\n", nm, paste(rep("A", SZ), collapse = "")), file = fa)
        db <- tempfile("lift2dagg_db_")
        suppressMessages(gdb.create(groot = db, fasta = fa, format = "per-chromosome"))
        withr::defer(
            {
                unlink(db, recursive = TRUE)
                unlink(d, recursive = TRUE)
            },
            envir = testthat::teardown_env()
        )
        db
    }

    src_db <- mk_pc_db("source1")
    gdb.init(src_db)
    # R1 = x[0,10] x y[100,110] (val 10); R2 = x[100,110] x y[0,10] (val 20). Disjoint.
    intervs <- gintervals.2d("source1", c(0, 100), c(10, 110), "source1", c(100, 0), c(110, 10))
    gtrack.2d.create("src2d", "x", intervs, c(10, 20))
    src_dir <- file.path(src_db, "tracks", "src2d.track")

    tgt_db <- mk_pc_db("chr1")
    gdb.init(tgt_db)
    # Chain: src[0,10]->tgt[0,10] and src[100,110]->tgt[5,15] (overlapping targets, kept).
    # => R1 -> x[0,10] x y[5,15]; R2 -> x[5,15] x y[0,10]; overlap = x[5,10] x y[5,10].
    chain <- new_chain_file()
    write_chain_entry(chain, "source1", SZ, "+", 0, 10, "chr1", SZ, "+", 0, 10, 1)
    write_chain_entry(chain, "source1", SZ, "+", 100, 110, "chr1", SZ, "+", 5, 15, 2)

    overlap_val <- function(agg) {
        lifted <- paste0("lh2d_", agg)
        withr::defer(if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE))
        gtrack.liftover(lifted, "x", src_dir, chain, tgt_overlap_policy = "keep", multi_target_agg = agg)
        res <- gextract(lifted, gintervals.2d.all())
        hit <- res[res$start1 <= 7 & res$end1 > 7 & res$start2 <= 7 & res$end2 > 7, ]
        expect_equal(nrow(hit), 1L) # disjoint output: exactly one rect covers the overlap centre
        hit[[lifted]]
    }

    expect_equal(overlap_val("mean"), 15)
    expect_equal(overlap_val("sum"), 30)
    expect_equal(overlap_val("max"), 20)
})

# Regression: distinct source bins of ONE chain that land in the same target bin
# (via a phase-offset chain) must be aggregated, not collapsed to the first bin's
# value. The aggregation deduped contributions by chain_id alone, which correctly
# folds the pieces of a single source bin split by "agg" segmentation but wrongly
# also folded different source bins of the same chain. The key now includes the
# source bin index. Verified against UCSC liftOver: both source bins map into the
# output bin.
test_that("gtrack.liftover agg: distinct source bins of one chain are aggregated, not collapsed to the first", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 80), collapse = ""), "\n")))
    # dense 20bp: three distinct values
    gtrack.create_dense(
        "multibin_src", "distinct-value source bins",
        data.frame(chrom = "chrsource1", start = c(0L, 20L, 40L), end = c(20L, 40L, 60L), stringsAsFactors = FALSE),
        c(5, 7, 9), 20, NaN
    )
    src_dir <- file.path(source_db, "tracks", "multibin_src.track")

    setup_db(list(paste0(">chrA\n", paste(rep("T", 80), collapse = ""), "\n")))

    # One chain, 1:1, offset 10: src[0,60)->tgt[10,70). Output bin chrA[20,40) gets
    # source bin0 (value 5, piece tgt[20,30)) AND source bin1 (value 7, piece tgt[30,40)),
    # both via the SAME chain_id.
    chain <- new_chain_file()
    write_chain_entry(chain, "chrsource1", 80, "+", 0, 60, "chrA", 80, "+", 10, 70, 1)

    lifted <- "multibin_lifted"
    withr::defer(if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE))
    expected <- list(max = 7, sum = 12, mean = 6, count = 2, min = 5)
    for (agg in names(expected)) {
        if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE)
        gtrack.liftover(lifted, "x", src_dir, chain, tgt_overlap_policy = "agg", multi_target_agg = agg)
        v <- gextract(lifted, gintervals("chrA", 20, 40), iterator = 20)[[lifted]]
        expect_equal(v, expected[[agg]], info = agg)
    }
})

# Cluster target-overlap policies are implemented only for gintervals.liftover.
# gtrack.liftover used to fail deep in C++ with a confusing message; it now rejects
# them up front with an actionable error.
test_that("gtrack.liftover rejects cluster target-overlap policies with a clear error", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 100), collapse = ""), "\n")))
    gtrack.create_dense(
        "cl_src", "x",
        data.frame(chrom = "chrsource1", start = 0L, end = 100L, stringsAsFactors = FALSE),
        1, 20, NaN
    )
    src_dir <- file.path(source_db, "tracks", "cl_src.track")
    setup_db(list(paste0(">chrA\n", paste(rep("T", 100), collapse = ""), "\n")))
    chain <- new_chain_file()
    write_chain_entry(chain, "chrsource1", 100, "+", 0, 100, "chrA", 100, "+", 0, 100, 1)

    for (pol in c("best_source_cluster", "best_cluster_union", "best_cluster_sum", "best_cluster_max")) {
        expect_error(
            gtrack.liftover("cl_lift", "x", src_dir, chain, tgt_overlap_policy = pol),
            "only supported by gintervals.liftover"
        )
    }
})

# A dense target bin that nothing lands in counts 0 under "count" (as in gtrack.create_dense), on a
# chromosome that something lands on and on one that nothing lands on (which was NaN). Below min_n
# the count is NaN; the other aggregators give NaN.
test_that("gtrack.liftover count: a dense bin nothing lands in is 0 on every chromosome", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", paste(rep("A", 100), collapse = ""), "\n")))
    gtrack.create_dense(
        "cnt_src", "x",
        data.frame(chrom = "chrsource1", start = 0L, end = 10L, stringsAsFactors = FALSE),
        5, 10, NaN
    )
    src_dir <- file.path(source_db, "tracks", "cnt_src.track")
    setup_db(list(
        ">chrA\n", paste(rep("T", 200), collapse = ""), "\n",
        ">chrB\n", paste(rep("C", 200), collapse = ""), "\n"
    ))
    chain <- new_chain_file()
    write_chain_entry(chain, "chrsource1", 100, "+", 0, 10, "chrA", 200, "+", 0, 10, 1)

    lifted <- "cnt_lifted"
    withr::defer(if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE))
    iv <- gintervals(c("chrA", "chrA", "chrB"), c(0, 100, 100), c(10, 110, 110))
    lift <- function(agg, min_n = NULL) {
        if (gtrack.exists(lifted)) gtrack.rm(lifted, force = TRUE)
        gtrack.liftover(lifted, "x", src_dir, chain, multi_target_agg = agg, min_n = min_n)
        gextract(lifted, iv, iterator = iv)[[lifted]]
    }
    expect_equal(lift("count"), c(1, 0, 0))
    expect_equal(lift("count", min_n = 0), c(1, 0, 0))
    expect_equal(lift("count", min_n = 1), c(1, NaN, NaN))
    expect_equal(lift("sum"), c(5, NaN, NaN))
})

# A chain that names no chromosome of the source: the track lifted from an indexed dense source had no bin
# size, and reading it ended the R session; that of a 2D source was a sparse track
test_that("gtrack.liftover by a chain that names no source chromosome warns and writes an empty track", {
    local_db_state()

    chain <- new_chain_file()
    write_chain_entry(chain, "other", 100, "+", 0, 10, "chrA", 200, "+", 0, 10, 1)
    for (src_indexed in c(TRUE, FALSE)) {
        withr::local_options(gmulticontig.indexed_format = src_indexed)
        source_db <- setup_source_db(list(paste0(">source1\n", strrep("A", 100), "\n")))
        iv <- data.frame(chrom = "chrsource1", start = 0, end = 10)
        gtrack.create_dense("none_dense", "x", iv, 5, 10, NaN)
        gtrack.create_sparse("none_sparse", "x", iv, 5)
        gtrack.2d.create("none_rects", "x", gintervals.2d("chrsource1", 0, 10, "chrsource1", 20, 30), 5)
        contacts <- withr::local_tempfile(fileext = ".tsv")
        cat("chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tvalue\nchrsource1\t0\t1\tchrsource1\t20\t21\t5\n", file = contacts)
        gtrack.2d.import_contacts("none_points", "x", contacts, fends = NULL)
        for (tgt_indexed in c(TRUE, FALSE)) {
            withr::local_options(gmulticontig.indexed_format = tgt_indexed)
            setup_db(list(paste0(">chrA\n", strrep("T", 200), "\n"), paste0(">chrB\n", strrep("C", 100), "\n")))
            types <- c(none_dense = "dense", none_sparse = "sparse", none_rects = "rectangles", none_points = "points")
            for (track in names(types)) {
                info <- paste(track, "source indexed", src_indexed, "target indexed", tgt_indexed)
                src_dir <- file.path(source_db, "tracks", paste0(track, ".track"))
                expect_equal(file.exists(file.path(src_dir, "track.idx")), src_indexed, info = info)
                writeLines("not a file of the track", file.path(src_dir, "README.txt"))
                expect_warning(gtrack.liftover("none_lifted", "x", src_dir, chain), "None of the source track's chromosomes is a source chromosome of the chain \\(for example other\\)")
                expect_equal(gtrack.info("none_lifted")$type, types[[track]], info = info)
                if (types[[track]] %in% c("dense", "sparse")) {
                    res <- gextract("none_lifted", gintervals.all(), iterator = 10)
                    expect_equal(nrow(res), 30, info = info)
                    expect_true(all(is.na(res$none_lifted)), info = info)
                    expect_equal(gsummary("none_lifted")[["Sum"]], NaN, info = info)
                } else {
                    expect_null(gextract("none_lifted", gintervals.2d.all()), info = info)
                    res <- gextract("none_lifted", gintervals.2d.all(), iterator = c(100, 100))
                    expect_true(all(is.na(res$none_lifted)), info = info)
                    expect_equal(gsummary("none_lifted", gintervals.2d.all())[["Total intervals"]], 0, info = info)
                }
                if (track == "none_dense") expect_equal(gtrack.info("none_lifted")$bin.size, 10, info = info)
                gtrack.rm("none_lifted", force = TRUE)
            }
        }
    }
})

test_that("gtrack.liftover by a chain that names no source chromosome takes a track outside a database", {
    local_db_state()

    withr::local_options(gmulticontig.indexed_format = FALSE)
    source_db <- setup_source_db(list(paste0(">source1\n", strrep("A", 100), "\n")))
    iv <- data.frame(chrom = "chrsource1", start = 0, end = 10)
    gtrack.create_dense("away_dense", "x", iv, 5, 10, NaN)
    gtrack.create_sparse("away_sparse", "x", iv, 5)
    chain <- new_chain_file()
    write_chain_entry(chain, "other", 100, "+", 0, 10, "chrA", 200, "+", 0, 10, 1)
    away <- withr::local_tempdir()
    setup_db(list(paste0(">chrA\n", strrep("T", 200), "\n")))
    for (type in c("dense", "sparse")) {
        file.copy(file.path(source_db, "tracks", paste0("away_", type, ".track")), away, recursive = TRUE)
        src_dir <- file.path(away, paste0("away_", type, ".track"))
        # text files, one of a whole number of values
        writeLines("not a file of the track", file.path(src_dir, "README.txt"))
        cat("a note of 20 bytes..", file = file.path(src_dir, "NOTES"))
        expect_warning(gtrack.liftover("away_lifted", "x", src_dir, chain), "None of the source track's chromosomes")
        info <- gtrack.info("away_lifted")
        expect_equal(info$type, type)
        if (type == "dense") expect_equal(info$bin.size, 10)
        expect_true(all(is.na(gextract("away_lifted", gintervals.all(), iterator = 10)$away_lifted)))
        gtrack.rm("away_lifted", force = TRUE)
    }
})

test_that("reading an indexed dense track without a bin size is an error", {
    local_db_state()

    withr::local_options(gmulticontig.indexed_format = TRUE)
    setup_db(list(paste0(">chrA\n", strrep("T", 200), "\n")))
    gtrack.create_dense("no_bins", "x", data.frame(chrom = "chrA", start = 0, end = 10), 5, 10, NaN)
    dir <- file.path(.misha$GROOT, "tracks", "no_bins.track")
    # the index gtrack.liftover wrote: one chromosome of length 0
    header <- c("4d495348415444580100000000000000", "010000000100000000000000bce4bb48", "b4242072")
    bytes <- strsplit(paste(c(header, strrep("00", 24)), collapse = ""), "")[[1]]
    writeBin(as.raw(strtoi(paste0(bytes[c(TRUE, FALSE)], bytes[c(FALSE, TRUE)]), 16)), file.path(dir, "track.idx"))
    writeBin(raw(0), file.path(dir, "track.dat"))
    expect_error(gsummary("no_bins"), "must be positive")
    expect_error(gextract("no_bins", gintervals.all(), iterator = 20), "no bin size")
    gvtrack.create("no_bins_v", "no_bins", "max")
    withr::defer(gvtrack.rm("no_bins_v"))
    expect_error(gextract("no_bins_v", gintervals.all(), iterator = 20), "no bin size")
    gtrack.rm("no_bins", force = TRUE)
    expect_false(gtrack.exists("no_bins"))
})

# two source chromosomes of 100 bases onto chrA, by chains of ids `ids`
two_source_chain <- function(ids) {
    chain <- new_chain_file()
    for (i in 1:2) write_chain_entry(chain, paste0("chrsource", i), 100, "+", 0, 100, "chrA", 200, "+", 0, 100, ids[i])
    chain
}

test_that("gtrack.liftover aggregates chains of one id on two source chromosomes", {
    local_db_state()

    source_db <- setup_source_db(list(paste0(">source1\n", strrep("A", 100), "\n"), paste0(">source2\n", strrep("A", 100), "\n")))
    iv <- gintervals(c("chrsource1", "chrsource2"), 0, 100)
    iv <- giterator.intervals(intervals = iv, iterator = 10)[, 1:3]
    gtrack.create_dense("two_dense", "x", iv, 1:20, 10)
    gtrack.create_sparse("two_sparse", "x", iv, 1:20)
    setup_db(list(paste0(">chrA\n", strrep("T", 200), "\n")))
    withr::defer(if (gtrack.exists("two_lifted")) gtrack.rm("two_lifted", force = TRUE))
    for (track in c("two_dense", "two_sparse")) {
        for (ids in list(c(1, 2), c(1, 1))) {
            if (gtrack.exists("two_lifted")) gtrack.rm("two_lifted", force = TRUE)
            gtrack.liftover("two_lifted", "x", file.path(source_db, "tracks", paste0(track, ".track")), two_source_chain(ids),
                tgt_overlap_policy = "keep", multi_target_agg = "sum"
            )
            expect_equal(gextract("two_lifted", gintervals("chrA", 0, 100), iterator = 10)$two_lifted, 1:10 + 11:20)
        }
    }
})

test_that("gtrack.liftover stops on a damaged source file and skips a missing one", {
    local_db_state()

    withr::local_options(gmulticontig.indexed_format = FALSE)
    source_db <- setup_source_db(list(paste0(">source1\n", strrep("A", 100), "\n"), paste0(">source2\n", strrep("A", 100), "\n")))
    iv <- giterator.intervals(intervals = gintervals(c("chrsource1", "chrsource2"), 0, 100), iterator = 10)[, 1:3]
    gtrack.create_dense("cut_dense", "x", iv, 1:20, 10)
    gtrack.create_sparse("cut_sparse", "x", iv, 1:20)
    pairs <- gintervals.2d(rep(c("chrsource1", "chrsource2"), 2), 0, 50, rep(c("chrsource1", "chrsource2"), each = 2), 0, 50)
    gtrack.2d.create("cut_rects", "x", pairs, 1:4)
    setup_db(list(paste0(">chrA\n", strrep("T", 200), "\n")))
    withr::defer(if (gtrack.exists("cut_lifted")) gtrack.rm("cut_lifted", force = TRUE))

    for (track in c("cut_dense", "cut_sparse", "cut_rects")) {
        dir <- file.path(source_db, "tracks", paste0(track, ".track"))
        file <- file.path(dir, if (track == "cut_rects") "chrsource2-chrsource2" else "chrsource2")
        expect_true(file.exists(file))
        bytes <- readBin(file, "raw", 1e6)
        writeBin(bytes[1:21], file)
        expect_error(gtrack.liftover("cut_lifted", "x", dir, two_source_chain(1:2), tgt_overlap_policy = "keep"), "chrsource2")
        expect_false(gtrack.exists("cut_lifted"))
        unlink(file)
        gtrack.liftover("cut_lifted", "x", dir, two_source_chain(1:2), tgt_overlap_policy = "keep", multi_target_agg = "sum")
        if (track == "cut_rects") {
            expect_equal(gextract("cut_lifted", gintervals.2d("chrA", 0, 100, "chrA", 0, 100))$cut_lifted, 6)
        } else {
            expect_equal(gextract("cut_lifted", gintervals("chrA", 0, 100), iterator = 10)$cut_lifted, 1:10)
        }
        gtrack.rm("cut_lifted", force = TRUE)
    }
})
