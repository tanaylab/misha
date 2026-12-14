# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

gdb.init_examples()

test_that("gintervals.is_indexed tells an indexed big intervals set", {
    withr::defer(gintervals.rm("test_is_indexed_1d", force = TRUE))
    intervs <- gintervals(c(1, 1, 2), c(0, 5000, 1000), c(2000, 6000, 3000))
    withr::with_options(list(gmax.data.size = 1), gintervals.save("test_is_indexed_1d", intervs))
    expect_false(gintervals.is_indexed("test_is_indexed_1d"))

    gintervals.convert_to_indexed("test_is_indexed_1d", remove.old = TRUE, force = TRUE)
    expect_true(gintervals.is_indexed("test_is_indexed_1d"))
    expect_equal(nrow(gintervals.load("test_is_indexed_1d")), 3)
})

test_that("gintervals.is_indexed tells an indexed 2D big intervals set", {
    withr::defer(gintervals.rm("test_is_indexed_2d", force = TRUE))
    intervs <- gintervals.2d(c(1, 1, 2), c(0, 10000, 0), c(5000, 15000, 5000), c(1, 2, 2), c(0, 0, 10000), c(5000, 5000, 15000))
    withr::with_options(list(gmax.data.size = 1), gintervals.save("test_is_indexed_2d", intervs))
    expect_false(gintervals.is_indexed("test_is_indexed_2d"))

    gintervals.2d.convert_to_indexed("test_is_indexed_2d", remove.old = TRUE, force = TRUE)
    expect_true(gintervals.is_indexed("test_is_indexed_2d"))
})

test_that("gintervals.is_indexed is FALSE for a small set and a set that does not exist", {
    expect_false(gintervals.is_indexed("annotations"))
    expect_false(gintervals.is_indexed("no_such_intervals_set"))
    expect_error(gintervals.is_indexed(), "Usage")
    expect_error(gintervals.is_indexed(c("a", "b")), "intervals.set")
})
