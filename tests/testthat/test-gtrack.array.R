create_isolated_test_db()

test_that("Basic gtrack.array.extract functions", {
    expect_error(gtrack.array.extract("test.fixedbin", NULL, .misha$ALLGENOME))
    expect_regression(gtrack.array.extract("test.array", NULL, gintervals(c(1, 2))), "gtrack_array_extract_array_intervals")
    expect_regression(gtrack.array.extract("test.array", c("col1", "col3", "col5"), gintervals(c(1, 2))), "gtrack_array_extract_array_cols_intervals")
})

test_that("gtrack.array.extract with tmpresfile", {
    gtrack.array.extract("test.array", NULL, gintervals(c(1, 2)), file = "tmpresfile")
    withr::defer(unlink("tmpresfile"))
    r <- read.table("tmpresfile", sep = "\t", nrows = 1000)
    expect_regression(r, "gtrack_array_extract_tmpresfile")
})

test_that("gtrack.array.extract with tmpresfile and columns", {
    gtrack.array.extract("test.array", c("col1", "col3", "col5"), gintervals(c(1, 2)), file = "tmpresfile")
    withr::defer(unlink("tmpresfile"))
    r <- read.table("tmpresfile", sep = "\t", nrows = 1000)
    expect_regression(r, "gtrack_array_extract_tmpresfile_cols")
})

test_that("gtrack.array.extract with intervals after sampling", {
    temp_track_name <- paste0("test.tmptrack_", sample(1:1e9, 1))
    gintervals.rm(temp_track_name, force = TRUE)
    withr::defer(gintervals.rm(temp_track_name, force = TRUE))
    intervs <- gscreen("test.fixedbin>0.2", gintervals(c(2, 4, 5, 10)))
    set.seed(60427)
    intervs <- intervs[sample(nrow(intervs)), ]
    gtrack.array.extract("test.array", c("col1", "col3", "col5"), intervs, intervals.set.out = temp_track_name)
    r <- gintervals.load(temp_track_name)
    expect_regression(r, "gtrack_array_extract_sampled_intervals")
})

test_that("gtrack.array.extract saves an empty set when no interval holds values", {
    set_name <- paste0("test.tmpset_", sample(1:1e9, 1))
    gintervals.rm(set_name, force = TRUE)
    withr::defer(gintervals.rm(set_name, force = TRUE))
    intervs <- gintervals(1, 60, 90)
    expect_null(gtrack.array.extract("test.array", c("col1", "col3"), intervs))

    gtrack.array.extract("test.array", c("col1", "col3"), intervs, intervals.set.out = set_name)
    expect_true(gintervals.exists(set_name))
    r <- gintervals.load(set_name)
    expect_equal(nrow(r), 0)
    expect_equal(colnames(r), c("chrom", "start", "end", "col1", "col3"))
})

test_that("Testing gtrack.array column name functions", {
    expect_error(gtrack.array.get_colnames("test.fixedbin"))
    expect_regression(gtrack.array.get_colnames("test.array"), "gtrack_array_colnames_array")
    expect_error(gtrack.array.set_colnames("test.fixedbin", "col1"))
    expect_error(gtrack.array.set_colnames("test.array", "col1"))
    # on a copy: the track's directory in the overlay is a link to that of the shared database
    track <- random_track_name()
    gtrack.copy("test.array", track)
    withr::defer(gtrack.rm(track, force = TRUE))
    cols <- gtrack.array.get_colnames(track)
    gtrack.array.set_colnames(track, paste(cols, "blabla", sep = ""))
    r <- gtrack.array.get_colnames(track)
    expect_identical(gtrack.array.get_colnames("test.array"), cols)
    expect_regression(r, "gtrack_array_set_colnames")
})

test_that("Import and extraction with gtrack.array", {
    withr::local_options(list(.ginteractive = FALSE))
    f1 <- tempfile()
    gextract("test.sparse", gintervals(c(1, 2)), file = f1)
    f2 <- tempfile()
    gtrack.array.extract("test.array", c("col2", "col3", "col4"), gintervals(c(1, 2)), file = f2)
    f3 <- tempfile()
    withr::defer(unlink(c(f1, f2, f3)))
    withr::defer(try(gtrack.rm("test_track1", TRUE), silent = TRUE))
    withr::defer(try(gtrack.rm("test_track2", TRUE), silent = TRUE))
    gtrack.array.extract("test.array", c("col1", "col3"), gintervals(c(1, 2)), file = f3)

    gtrack.array.import("test_track1", "", f1, f2)
    r1 <- gtrack.array.extract("test_track1", NULL, .misha$ALLGENOME)

    gtrack.array.import("test_track2", "", "test_track1", f3)
    r2 <- gtrack.array.extract("test_track2", NULL, .misha$ALLGENOME)

    r <- list(r1 = r1, r2 = r2)

    gtrack.rm("test_track1", TRUE)
    gtrack.rm("test_track2", TRUE)
    unlink(c(f1, f2, f3))

    expect_regression(r, "gtrack_array_import_extract")
})
