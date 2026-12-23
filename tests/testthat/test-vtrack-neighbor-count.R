create_isolated_test_db()

test_that("neighbor.count counts nearby intervals correctly", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- rbind(
        gintervals(1, 100, 110),
        gintervals(1, 300, 320),
        gintervals(1, 305, 320)
    )
    gvtrack.create("near10_simple", src, "neighbor.count", 10)

    query <- rbind(
        gintervals(1, 90, 100),
        gintervals(1, 295, 305),
        gintervals(1, 600, 700)
    )
    res <- gextract("near10_simple", query, iterator = query)

    expect_equal(res$near10_simple, c(1, 2, 0))
})

test_that("neighbor.count defaults to zero distance", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- gintervals(1, 100, 110)
    gvtrack.create("near0_default", src, "neighbor.count")

    query <- rbind(
        gintervals(1, 95, 110),
        gintervals(1, 120, 140)
    )
    res <- gextract("near0_default", query, iterator = query)

    expect_equal(res$near0_default, c(1, 0))
})

test_that("neighbor.count counts overlapping sources separately", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- rbind(
        gintervals(1, 100, 120),
        gintervals(1, 105, 125)
    )
    gvtrack.create("near_multi", src, "neighbor.count", 5)

    res <- gextract("near_multi", gintervals(1, 110, 115), iterator = gintervals(1, 110, 115))

    expect_equal(res$near_multi, 2)
})

test_that("neighbor.count honors iterator modifiers", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- gintervals(1, 100, 110)
    gvtrack.create("near_shift", src, "neighbor.count", 0)

    query <- gintervals(1, 200, 210)
    res <- gextract("near_shift", query, iterator = query)
    expect_equal(res$near_shift, 0)

    gvtrack.iterator("near_shift", sshift = -100, eshift = -100)
    res_shifted <- gextract("near_shift", query, iterator = query)
    expect_equal(res_shifted$near_shift, 1)
})

test_that("neighbor.count respects chromosome boundaries and separation", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    genome <- gintervals.all()
    skip_if(nrow(genome) < 2, "requires at least two chromosomes")
    chrom1 <- genome[1, ]
    chrom_label <- as.character(chrom1$chrom)
    chrom_start <- as.numeric(chrom1$start)
    chrom_end <- as.numeric(chrom1$end)
    other_chrom_label <- as.character(genome$chrom[2])

    src <- rbind(
        gintervals(chrom_label, chrom_start, chrom_start + 5),
        gintervals(chrom_label, chrom_end - 5, chrom_end),
        gintervals(other_chrom_label, 200, 220)
    )
    gvtrack.create("near_bounds", src, "neighbor.count", 50)

    query <- rbind(
        gintervals(chrom_label, chrom_start, chrom_start + 10),
        gintervals(chrom_label, chrom_end - 10, chrom_end),
        gintervals(other_chrom_label, 0, 100)
    )
    res <- gextract("near_bounds", query, iterator = query)

    expect_equal(res$near_bounds, c(1, 1, 0))
})

test_that("neighbor.count rejects invalid parameters", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- gintervals(1, 0, 10)

    expect_error(gvtrack.create("near_bad_neg", src, "neighbor.count", -1))
    expect_error(gvtrack.create("near_bad_vec", src, "neighbor.count", c(1, 2)))
    expect_error(gvtrack.create("near_bad_type", src, "neighbor.count", "foo"))
})

test_that("neighbor.count handles touching intervals correctly", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Source intervals that touch each other
    src <- rbind(
        gintervals(1, 100, 150),
        gintervals(1, 150, 200),
        gintervals(1, 300, 350)
    )
    gvtrack.create("near_touch", src, "neighbor.count", 1)

    # With params=1 the sources at distance 0 (touching) and 1 count
    query <- rbind(
        gintervals(1, 150, 160), # overlaps [150,200), distance=0 from [100,150) → count=2
        gintervals(1, 200, 250), # distance=0 from [150,200) → count=1
        gintervals(1, 350, 400), # distance=0 from [300,350) → count=1
        gintervals(1, 351, 400) # distance=1 from [300,350) → count=1
    )
    res <- gextract("near_touch", query, iterator = query)

    expect_equal(res$near_touch, c(2, 1, 1, 1))
})

test_that("neighbor.count with varying distances", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- gintervals(1, 500, 600)

    # Test different distance thresholds (distance <= params)
    gvtrack.create("near_dist5", src, "neighbor.count", 5)
    gvtrack.create("near_dist20", src, "neighbor.count", 20)
    gvtrack.create("near_dist99", src, "neighbor.count", 99)
    gvtrack.create("near_dist100", src, "neighbor.count", 100)

    query <- rbind(
        gintervals(1, 300, 400), # distance=100 from [500,600)
        gintervals(1, 480, 490), # distance=10 from [500,600)
        gintervals(1, 700, 800) # distance=100 from [500,600)
    )

    res5 <- gextract("near_dist5", query, iterator = query)
    res20 <- gextract("near_dist20", query, iterator = query)
    res99 <- gextract("near_dist99", query, iterator = query)
    res100 <- gextract("near_dist100", query, iterator = query)

    expect_equal(res5$near_dist5, c(0, 0, 0))
    expect_equal(res20$near_dist20, c(0, 1, 0))
    expect_equal(res99$near_dist99, c(0, 1, 0))
    expect_equal(res100$near_dist100, c(1, 1, 1))
})

test_that("neighbor.count handles completely overlapping query", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- rbind(
        gintervals(1, 100, 200),
        gintervals(1, 150, 250),
        gintervals(1, 400, 500)
    )
    gvtrack.create("near_overlap", src, "neighbor.count", 5)

    # Query completely overlaps first two sources
    query <- gintervals(1, 50, 300)
    res <- gextract("near_overlap", query, iterator = query)

    expect_equal(res$near_overlap, 2)
})

test_that("neighbor.count with nested source intervals", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Nested intervals
    src <- rbind(
        gintervals(1, 100, 500),
        gintervals(1, 200, 300),
        gintervals(1, 250, 275)
    )
    gvtrack.create("near_nest", src, "neighbor.count", 0)

    query <- rbind(
        gintervals(1, 225, 260), # overlaps all three
        gintervals(1, 350, 400), # overlaps only first
        gintervals(1, 600, 700) # overlaps none
    )
    res <- gextract("near_nest", query, iterator = query)

    expect_equal(res$near_nest, c(3, 1, 0))
})

test_that("neighbor.count with empty source", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Empty source - create empty data frame
    src <- data.frame(chrom = character(0), start = numeric(0), end = numeric(0))
    gvtrack.create("near_empty_src", src, "neighbor.count", 10)

    query <- gintervals(1, 100, 200)
    res <- gextract("near_empty_src", query, iterator = query)

    expect_equal(res$near_empty_src, 0)
})

test_that("neighbor.count across multiple chromosomes", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    genome <- gintervals.all()
    skip_if(nrow(genome) < 3, "requires at least three chromosomes")

    chrom1 <- as.character(genome$chrom[1])
    chrom2 <- as.character(genome$chrom[2])
    chrom3 <- as.character(genome$chrom[3])

    src <- rbind(
        gintervals(chrom1, 100, 200),
        gintervals(chrom1, 500, 600),
        gintervals(chrom2, 100, 200),
        gintervals(chrom3, 100, 200)
    )
    gvtrack.create("near_multi_chrom", src, "neighbor.count", 50)

    query <- rbind(
        gintervals(chrom1, 150, 160), # overlaps 1 on chrom1
        gintervals(chrom1, 400, 450), # distance=50 from [500,600)
        gintervals(chrom2, 50, 90), # distance=10 from [100,200)
        gintervals(chrom3, 300, 400), # distance=100 from [100,200)
        gintervals(chrom2, 150, 160) # overlaps 1 on chrom2
    )
    res <- gextract("near_multi_chrom", query, iterator = query)

    # Results in genomic order: chrom1[150,160], chrom1[400,450], chrom2[50,90], chrom2[150,160], chrom3[300,400]
    expect_equal(res$near_multi_chrom, c(1, 1, 1, 1, 0))
})

test_that("neighbor.count with very large distance", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- rbind(
        gintervals(1, 1000, 2000),
        gintervals(1, 100000, 110000),
        gintervals(1, 500000, 510000)
    )
    gvtrack.create("near_large_dist", src, "neighbor.count", 100000)

    query <- gintervals(1, 50000, 60000)
    res <- gextract("near_large_dist", query, iterator = query)

    # Query [50000, 60000): distance=48000 from [1000,2000), distance=40000 from [100000,110000)
    # Both distances <= 100000, so count=2
    expect_equal(res$near_large_dist, 2)
})

test_that("neighbor.count with half-open coordinate edge cases", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- gintervals(1, 100, 200)
    gvtrack.create("near_exact", src, "neighbor.count", 50)

    query <- rbind(
        gintervals(1, 250, 300), # distance=50, counts
        gintervals(1, 249, 300), # distance=49, counts
        gintervals(1, 251, 300), # distance=51 > 50, doesn't count
        gintervals(1, 0, 50), # distance=50, counts
        gintervals(1, 0, 51) # distance=49, counts
    )
    res <- gextract("near_exact", query, iterator = query)

    # Results in genomic order: [0,50), [0,51), [249,300), [250,300), [251,300)
    expect_equal(res$near_exact, c(1, 1, 1, 1, 0))
})

test_that("neighbor.count with many nearby sources", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Create many nearby intervals
    starts <- seq(100, 1000, by = 100)
    src <- gintervals(1, starts, starts + 50)
    gvtrack.create("near_many", src, "neighbor.count", 60)

    query <- rbind(
        gintervals(1, 500, 510), # should overlap and be near several
        gintervals(1, 50, 60), # near first
        gintervals(1, 2000, 2100) # far from all
    )
    res <- gextract("near_many", query, iterator = query)

    # Results sorted by genomic position:
    # Query [50,60): distance=40 to [100,150) → count=1
    # Query [500,510): overlaps [500,550), distance=50 to [400,450) → count=2
    # Query [2000,2100): far from all → count=0
    expect_equal(res$near_many, c(1, 2, 0))
})

test_that("neighbor.count with single base intervals", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Single base source intervals
    src <- rbind(
        gintervals(1, 100, 101),
        gintervals(1, 200, 201),
        gintervals(1, 300, 301)
    )
    gvtrack.create("near_single", src, "neighbor.count", 10)

    query <- rbind(
        gintervals(1, 90, 111), # overlaps first
        gintervals(1, 190, 211), # overlaps second
        gintervals(1, 150, 170) # between first and second, far from both
    )
    res <- gextract("near_single", query, iterator = query)

    # Results are sorted by genomic position
    expect_equal(res$near_single, c(1, 0, 1))
})

test_that("neighbor.count with identical source and query intervals", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    intervals <- rbind(
        gintervals(1, 100, 200),
        gintervals(1, 300, 400),
        gintervals(1, 500, 600)
    )

    gvtrack.create("near_identical", intervals, "neighbor.count", 0)

    # Query with same intervals
    res <- gextract("near_identical", intervals, iterator = intervals)

    # Each interval should overlap itself
    expect_equal(res$near_identical, c(1, 1, 1))
})

test_that("neighbor.count distance calculation with gaps", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Source with specific distances between intervals
    src <- rbind(
        gintervals(1, 100, 200),
        gintervals(1, 250, 350), # distance=50 from first
        gintervals(1, 500, 600) # distance=150 from second
    )

    gvtrack.create("near_gap25", src, "neighbor.count", 25)
    gvtrack.create("near_gap50", src, "neighbor.count", 50)
    gvtrack.create("near_gap90", src, "neighbor.count", 90)

    # Query in the middle gaps
    query <- rbind(
        gintervals(1, 220, 230), # distance=20 from both [100,200) and [250,350)
        gintervals(1, 400, 410) # distance=50 from [250,350), distance=90 from [500,600)
    )

    res25 <- gextract("near_gap25", query, iterator = query)
    res50 <- gextract("near_gap50", query, iterator = query)
    res90 <- gextract("near_gap90", query, iterator = query)

    # Query 1: distances=20,20 → counts with all params
    # Query 2: distances=50,90 → needs params>=50 for the first, params>=90 for the second
    expect_equal(res25$near_gap25, c(2, 0))
    expect_equal(res50$near_gap50, c(2, 1))
    expect_equal(res90$near_gap90, c(2, 2))
})

test_that("neighbor.count with filter catches early overlapping expanded intervals", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Bug scenario: large early interval [0,1000) and later small interval [400,401)
    # Query [900,910) should overlap the expanded [0,1000) interval
    # But with filter, backward scan might miss [0,1000) if it only steps back once
    src <- rbind(
        gintervals(1, 0, 1000), # Large early interval
        gintervals(1, 400, 401) # Small later interval
    )
    gvtrack.create("near_filter", src, "neighbor.count", 0)

    # Create a filter that excludes a tiny region to trigger filtered code path
    filter_mask <- gintervals(1, 905, 906)
    gvtrack.filter("near_filter", filter = filter_mask)

    # Query that should overlap the large early interval [0,1000)
    # The filter excludes [905,906), so eval_intervals will have multiple pieces
    query <- gintervals(1, 900, 910)
    res <- gextract("near_filter", query, iterator = query)

    # Should count the [0,1000) interval
    expect_equal(res$near_filter, 1)
})

test_that("neighbor.count with iterator modifier catches early overlapping expanded intervals", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Similar bug scenario with iterator modifier
    src <- rbind(
        gintervals(1, 0, 1000), # Large early interval
        gintervals(1, 400, 401), # Small later interval
        gintervals(1, 900, 902) # Interval near the query
    )
    gvtrack.create("near_iter_mod", src, "neighbor.count", 0)
    gvtrack.iterator("near_iter_mod", sshift = 10, eshift = 10)

    # Query [900,910) with shift becomes [910,920)
    # Should still find the large [0,1000) interval after expansion
    query <- gintervals(1, 900, 910)
    res <- gextract("near_iter_mod", query, iterator = query)

    # Should count [0,1000) which overlaps [910,920)
    # [900,902) and [400,401) do not overlap with [910,920)
    expect_equal(res$near_iter_mod, 1)
})

test_that("neighbor.count matches gintervals.neighbors for basic overlap", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Test case that triggered the bug
    src <- rbind(
        gintervals(1, 0, 1000),
        gintervals(1, 400, 401)
    )
    query <- gintervals(1, 900, 910)

    # Using virtual track
    gvtrack.create("near_ref", src, "neighbor.count", 0)
    vtrack_res <- gextract("near_ref", query, iterator = query)

    # Manual verification: [900,910) overlaps [0,1000) but not [400,401)
    expect_equal(vtrack_res$near_ref, 1)
})

test_that("neighbor.count matches gintervals.neighbors with distance threshold", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- rbind(
        gintervals(1, 100, 200),
        gintervals(1, 250, 350),
        gintervals(1, 500, 600)
    )
    query <- rbind(
        gintervals(1, 220, 230), # between first two
        gintervals(1, 400, 410) # between last two
    )

    # Test with distance threshold of 51
    gvtrack.create("near_dist51", src, "neighbor.count", 51)
    vtrack_res <- gextract("near_dist51", query, iterator = query)

    expected_counts <- numeric(nrow(query))
    for (i in seq_len(nrow(query))) {
        q <- query[i, ]
        neighbors <- gintervals.neighbors(q, src, maxneighbors = 1000, mindist = -51, maxdist = 51)
        expected_counts[i] <- if (is.null(neighbors)) 0 else nrow(neighbors)
    }

    expect_equal(vtrack_res$near_dist51, expected_counts)
})

test_that("neighbor.count matches gintervals.neighbors with filter", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Bug scenario with filter
    src <- rbind(
        gintervals(1, 0, 1000),
        gintervals(1, 400, 401)
    )
    gvtrack.create("near_filter_ref", src, "neighbor.count", 0)

    # Create a filter that excludes a small region
    filter_mask <- gintervals(1, 905, 906)
    gvtrack.filter("near_filter_ref", filter = filter_mask)

    query <- gintervals(1, 900, 910)
    vtrack_res <- gextract("near_filter_ref", query, iterator = query)

    # With the filter, the query [900,910) minus [905,906) gives [900,905) and [906,910)
    # Both pieces should find the large [0,1000) interval
    # Manual verification: only [0,1000) overlaps
    expect_equal(vtrack_res$near_filter_ref, 1)
})

test_that("neighbor.count matches gintervals.neighbors for multiple queries with distance", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- rbind(
        gintervals(1, 100, 200),
        gintervals(1, 250, 350),
        gintervals(1, 500, 600)
    )

    query <- rbind(
        gintervals(1, 50, 120), # overlaps first
        gintervals(1, 400, 420), # between second and third
        gintervals(1, 800, 900) # far from all
    )

    # Use distance=100 to test expanded intervals
    gvtrack.create("near_multi", src, "neighbor.count", 100)
    vtrack_res <- gextract("near_multi", query, iterator = query)

    # Get reference counts using gintervals.neighbors
    expected_counts <- numeric(nrow(query))
    for (i in seq_len(nrow(query))) {
        q <- query[i, ]
        neighbors <- gintervals.neighbors(q, src, maxneighbors = 1000, mindist = -100, maxdist = 100)
        expected_counts[i] <- if (is.null(neighbors)) 0 else nrow(neighbors)
    }

    expect_equal(vtrack_res$near_multi, expected_counts)
})

test_that("neighbor.count works with overlapping input intervals", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # Source intervals
    src <- rbind(
        gintervals(1, 100, 120),
        gintervals(1, 300, 330),
        gintervals(1, 500, 520)
    )
    gvtrack.create("nc_overlap", src, "neighbor.count", 10)

    # Overlapping input regions - cause backward access in the iterator
    regions <- rbind(
        gintervals(1, 50, 200),
        gintervals(1, 150, 400),
        gintervals(1, 280, 600)
    )

    # Extract with small iterator so bins go backward between overlapping regions
    res_overlap <- gextract("nc_overlap", regions, iterator = 20)

    # Extract one region at a time (no backward access possible)
    res_individual <- do.call(rbind, lapply(1:nrow(regions), function(i) {
        gextract("nc_overlap", regions[i, , drop = FALSE], iterator = 20)
    }))

    # Results should be identical
    merged <- merge(res_overlap, res_individual, by = c("chrom", "start", "end"), suffixes = c(".overlap", ".individual"))
    expect_equal(merged$nc_overlap.overlap, merged$nc_overlap.individual)
})

test_that("neighbor.count finds a long source interval after an overlapping scope moves back", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    # In start order the long [0,1000) is followed by [10,20), which ends before
    # the later queries but does not hide [0,1000) from them
    src <- rbind(
        gintervals(1, 0, 1000),
        gintervals(1, 10, 20),
        gintervals(1, 1100, 1200)
    )
    gvtrack.create("nc_back", src, "neighbor.count", 0)

    scope <- rbind(gintervals(1, 400, 1160), gintervals(1, 500, 520))
    res <- gextract("nc_back", scope, iterator = 10)
    expect_equal(res$nc_back[res$intervalID == 2], c(1, 1))
    alone <- do.call(rbind, lapply(1:2, function(i) gextract("nc_back", scope[i, ], iterator = 10)))
    expect_equal(res$nc_back, alone$nc_back)

    scope <- rbind(gintervals(1, 0, 1200), gintervals(1, 420, 600))
    itr <- rbind(gintervals(1, 400, 450), gintervals(1, 1100, 1150))
    res <- gextract("nc_back", scope, iterator = itr)
    expect_equal(res$nc_back, c(1, 1, 1))
})

test_that("neighbor.count with shifts or a filter finds a long source interval before shorter ones", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())

    src <- rbind(
        gintervals(1, 0, 1000),
        gintervals(1, 10, 20),
        gintervals(1, 30, 40),
        gintervals(2, 0, 50),
        gintervals(2, 100, 2000),
        gintervals(2, 110, 120)
    )
    scope <- rbind(gintervals(1, 0, 1100), gintervals(2, 0, 2100))

    gvtrack.create("nc_shift", src, "neighbor.count", 0)
    gvtrack.iterator("nc_shift", sshift = 5, eshift = 15)
    res <- gextract("nc_shift", scope, iterator = 100)
    expect_equal(res$nc_shift, c(3, rep(1, 9), 0, 3, 2, rep(1, 18), 0))

    gvtrack.create("nc_filt", src, "neighbor.count", 0)
    gvtrack.filter("nc_filt", rbind(gintervals(1, 600, 650), gintervals(2, 1500, 1600)))
    res <- gextract("nc_filt", scope, iterator = 100)
    # an interval that ends where the bin starts, or starts where it ends, is at distance 0
    expect_equal(res$nc_filt, c(3, rep(1, 9), 1, 2, 2, rep(1, 13), NaN, rep(1, 4), 1))
})

test_that("neighbor.count is the number of sources whose distance is at most params", {
    remove_all_vtracks()
    withr::defer(remove_all_vtracks())
    withr::local_seed(60427)

    random_intervals <- function(n, max_len) {
        chrom <- sample(1:2, n, replace = TRUE)
        start <- sample(0:20000, n, replace = TRUE)
        iv <- gintervals(chrom, start, start + sample(max_len, n, replace = TRUE))
        iv[!duplicated(iv), ]
    }
    # the bases between two intervals: 0 when they overlap or touch
    edge_distance <- function(start, end, src) pmax(src$start - end, start - src$end, 0)

    src <- random_intervals(80, 500)
    query <- random_intervals(120, 300)
    query <- rbind(query, gintervals(1, src$end[src$chrom == "chr1"][1:3] + 50, src$end[src$chrom == "chr1"][1:3] + 60))
    mask <- gintervals.canonic(random_intervals(60, 100))
    for (dist in c(0, 1, 50, 50.5, 100)) {
        gvtrack.create("nc", src, "neighbor.count", dist)
        gvtrack.create("nc_mask", src, "neighbor.count", dist)
        gvtrack.filter("nc_mask", mask)
        gvtrack.create("nc_shift", src, "neighbor.count", dist)
        gvtrack.iterator("nc_shift", sshift = 7, eshift = 30)
        gvtrack.create("edge", src, "distance.edge")
        got <- gextract("nc", "nc_mask", "nc_shift", "edge", query, iterator = query)

        count <- function(chrom, start, end) {
            on_chrom <- src[src$chrom == chrom, ]
            near <- rep(FALSE, nrow(on_chrom))
            for (i in seq_along(start)) near <- near | edge_distance(start[i], end[i], on_chrom) <= dist
            sum(near)
        }
        expected <- mapply(count, as.character(got$chrom), got$start, got$end, USE.NAMES = FALSE)
        expect_equal(got$nc, expected, info = paste("params", dist))
        expect_equal(got$nc > 0, abs(got$edge) <= dist, info = paste("params", dist))
        expect_equal(got$nc_shift, mapply(count, as.character(got$chrom), got$start + 7, got$end + 30, USE.NAMES = FALSE), info = paste("params", dist))

        # with a filter: the sources near one of the unmasked parts
        unmasked <- sapply(seq_len(nrow(got)), function(i) {
            parts <- gintervals.diff(got[i, 1:3], mask)
            if (is.null(parts) || !nrow(parts)) NaN else count(as.character(got$chrom[i]), parts$start, parts$end)
        })
        expect_equal(got$nc_mask, unmasked, info = paste("params", dist))
    }
})
