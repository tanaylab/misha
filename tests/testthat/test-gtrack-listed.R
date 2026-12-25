test_that(".gtrack_listed() answers as %in% the list of tracks, before and after the list is indexed", {
    gtracks <- get("GTRACKS", envir = .misha)
    withr::defer(assign("GTRACKS", gtracks, envir = .misha))
    lists <- list(
        gtracks,
        c("a", "b.c", NA, "NA.x", "é", "a"),
        c("a", "NA"),
        character(0)
    )
    names <- list(
        gtracks[1], "a", "b.c", "b", "", "NA", NA_character_, "é", iconv("é", "UTF-8", "latin1"),
        c("a", "zzz"), character(0), NULL, 1, factor("a"), list("a")
    )
    for (tracks in lists) {
        assign("GTRACKS", tracks, envir = .misha)
        # asked more times than it takes for the list to be indexed
        for (i in 1:40) {
            for (name in names) {
                expect_identical(.gtrack_listed(name), name %in% tracks)
            }
        }
    }
})

test_that("gtrack.exists() follows tracks that are created and removed", {
    skip_if_no_test_db()
    withr::defer(if (gtrack.exists("test.tmp_listed")) gtrack.rm("test.tmp_listed", force = TRUE))
    for (i in 1:40) expect_false(gtrack.exists("test.tmp_listed"))
    gtrack.create_sparse("test.tmp_listed", "", gintervals(1, 0, 100), 1)
    for (i in 1:40) expect_true(gtrack.exists("test.tmp_listed"))
    expect_true(gtrack.exists("test.fixedbin"))
    gtrack.rm("test.tmp_listed", force = TRUE)
    for (i in 1:40) expect_false(gtrack.exists("test.tmp_listed"))
    expect_true(gtrack.exists("test.fixedbin"))
})
