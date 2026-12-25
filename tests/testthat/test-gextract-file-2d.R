# The tab-delimited file of gextract() for 2D intervals: the coordinates are decimal integers and the values
# are printed with 15 significant digits, with and without multitasking

test_that("gextract of 2D intervals to a file writes the rows of the data frame", {
    restore_groot_on_exit()
    db <- tempfile("extract_file_2d_")
    withr::defer(unlink(db, recursive = TRUE))
    create_test_db(db, data.frame(chrom = c("chr1", "chr2"), size = c(2000000, 1234567)))
    suppressMessages(gsetroot(db))

    x <- c(0, 20, 40, 99990, 100000, 999980, 1000000, 1999990)
    y <- c(0, 7, 12345, 99990, 100000, 654321, 999999, 1234557)
    intervals <- rbind(
        gintervals.2d("chr1", x, x + 5, "chr1", rev(x), rev(x) + 10),
        gintervals.2d("chr1", x, x + 1, "chr2", y, y + 10),
        gintervals.2d("chr2", y, y + 3, "chr2", y, y + 1)
    )
    values <- c(1, -2.5, 0, 1e-7, 123456.789, NaN, 3e10, 1 / 3)
    gtrack.2d.create("rects", "", intervals, rep(values, 3))
    gvtrack.create("v_area", "rects", "area")

    lines_of <- function(rows) {
        num <- function(v) ifelse(is.nan(v), "nan", sprintf("%.15g", v))
        c(
            paste(c("chrom1", "start1", "end1", "chrom2", "start2", "end2", "rects", "v_area"), collapse = "\t"),
            sprintf(
                "%s\t%d\t%d\t%s\t%d\t%d\t%s\t%s", as.character(rows$chrom1), as.integer(rows$start1), as.integer(rows$end1),
                as.character(rows$chrom2), as.integer(rows$start2), as.integer(rows$end2), num(rows$rects), num(rows$v_area)
            )
        )
    }
    for (multitasking in c(FALSE, TRUE)) {
        withr::local_options(gmultitasking = multitasking, gmin.scope4process = 0, gmax.processes = 3)
        for (scope in list(gintervals.2d.all(), gintervals.2d("chr1", 5, 1500000, "chr1", 20, 1999995))) {
            for (iterator in list("rects", c(500000, 400000))) {
                rows <- gextract("rects", "v_area", scope, iterator = iterator)
                expect_gte(nrow(rows), 4)
                path <- withr::local_tempfile()
                gextract("rects", "v_area", scope, iterator = iterator, file = path)
                # the sign of a NaN is not a value: it is printed as nan or -nan
                expect_identical(gsub("\t-nan", "\tnan", readLines(path), fixed = TRUE), lines_of(rows))
            }
        }
    }
})
