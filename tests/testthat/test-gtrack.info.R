create_isolated_test_db()
test_that("gtrack.info works", {
    expect_equal(
        gtrack.info("test.fixedbin"),
        list(
            type = "dense", dimensions = 1L,
            size.in.bytes = if (getOption("gmulticontig.indexed_format", FALSE)) 246434320 else 246433708,
            format = if (getOption("gmulticontig.indexed_format", FALSE)) "indexed" else "per-chromosome",
            bin.size = 50L
        )
    )
    expect_equal(
        gtrack.info("test.sparse"),
        list(
            type = "sparse", dimensions = 1L,
            size.in.bytes = if (getOption("gmulticontig.indexed_format", FALSE)) 37365928 else 37365316,
            format = if (getOption("gmulticontig.indexed_format", FALSE)) "indexed" else "per-chromosome"
        )
    )
    expect_equal(
        gtrack.info("test.array"),
        list(
            type = "array", dimensions = 1L,
            size.in.bytes = if (getOption("gmulticontig.indexed_format", FALSE)) 164406424 else 164405812,
            format = if (getOption("gmulticontig.indexed_format", FALSE)) "indexed" else "per-chromosome"
        )
    )
    expect_equal(
        gtrack.info("test.rects"),
        list(
            type = "rectangles", dimensions = 2L,
            size.in.bytes = 214645968,
            format = "per-chromosome"
        )
    )
    expect_equal(
        gtrack.info("test.computed2d"),
        list(
            type = "computed", dimensions = 2L,
            size.in.bytes = 496780680,
            format = "per-chromosome"
        )
    )
})

test_that("gtrack.info(validate = TRUE) checks the index of a 2D track as a 2D index", {
    gdir.create("temp", showWarnings = FALSE)
    track <- "temp.info_validate_2d"
    gtrack.rm(track, force = TRUE)
    withr::defer(gtrack.rm(track, force = TRUE))
    intervs <- gintervals.2d(
        chroms1 = c(1, 2), starts1 = c(100, 300), ends1 = c(200, 400),
        chroms2 = c(1, 2), starts2 = c(300, 500), ends2 = c(400, 600)
    )
    gtrack.2d.create(track, "", intervs, c(1, 2))
    gtrack.2d.convert_to_indexed(track, remove.old = TRUE)

    info <- gtrack.info(track, validate = TRUE)
    expect_equal(info$type, "rectangles")
    expect_equal(info$format, "indexed")
    expect_equal(gtrack.info(track), info)
})
