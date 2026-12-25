# Re-roots into databases of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

array_values <- function() {
    cbind(
        a = c(1, NaN, 9),
        b = c(2, 6, NaN),
        c = c(NaN, 7, 11),
        d = c(4, 8, NaN)
    )
}

for (format in c("per-chromosome", "indexed")) {
    test_that(sprintf("gtrack.array.create round-trips the values (%s database)", format), {
        local_two_chrom_db(format)
        intervs <- gintervals(c("chr1", "chr1", "chr2"), c(0, 200, 0), c(100, 300, 50))
        vals <- array_values()
        gtrack.array.create("arr", "roundtrip", intervs, vals)

        expect_equal(gtrack.info("arr")$type, "array")
        expect_equal(gtrack.array.get_colnames("arr"), c("a", "b", "c", "d"))
        expect_equal(gtrack.attr.get("arr", "description"), "roundtrip")
        out <- gtrack.array.extract("arr", NULL, gintervals.all())
        expect_equal(out$start, c(0, 200, 0))
        expect_equal(unname(as.matrix(out[, c("a", "b", "c", "d")])), unname(vals))
        if (format == "indexed") {
            expect_true(file.exists(file.path(gtrack.path("arr"), "track.idx")))
        }

        # array virtual tracks read the values
        gvtrack.create("arr_a", "arr", "avg")
        gvtrack.array.slice("arr_a", "a", "avg")
        withr::defer(gvtrack.rm("arr_a"))
        got <- gextract("arr_a", intervs, iterator = intervs)
        expect_equal(got$arr_a, vals[, "a"])
    })

    test_that(sprintf("gtrack.array.create writes the files gtrack.array.import writes (%s database)", format), {
        local_two_chrom_db(format)
        set.seed(60427)
        intervs <- gintervals(c("chr1", "chr1", "chr1", "chr2"), c(0, 120, 500, 10), c(100, 400, 1000, 330))
        vals <- matrix(rnorm(4 * 3), ncol = 3, dimnames = list(NULL, c("x", "y", "z")))
        vals[2, 2] <- NaN
        vals[3, ] <- NaN
        tsv <- withr::local_tempfile(fileext = ".tsv")
        utils::write.table(
            data.frame(intervs, formatC(vals, digits = 17, format = "g")),
            tsv,
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("chrom", "start", "end", "x", "y", "z")
        )
        gtrack.array.import("imported", "", tsv)
        gtrack.array.create("created", "", intervs, vals)

        files <- setdiff(list.files(gtrack.path("imported"), all.files = TRUE, no.. = TRUE), c(".attributes", ".data.lock"))
        expect_setequal(setdiff(list.files(gtrack.path("created"), all.files = TRUE, no.. = TRUE), c(".attributes", ".data.lock")), files)
        for (f in files) {
            expect_identical(
                readBin(file.path(gtrack.path("created"), f), "raw", 1e6),
                readBin(file.path(gtrack.path("imported"), f), "raw", 1e6),
                info = f
            )
        }
        expect_equal(
            gtrack.array.extract("created", NULL, gintervals.all()),
            gtrack.array.extract("imported", NULL, gintervals.all())
        )
    })
}

test_that("gtrack.array.create sorts the intervals and takes a vector for one column", {
    local_two_chrom_db()
    gtrack.array.create("s", "", data.frame(chrom = "chr1", start = c(200, 0), end = c(300, 100)), c(1, 2), colnames = "q")
    out <- gtrack.array.extract("s", NULL, gintervals.all())
    expect_equal(out$start, c(0, 200))
    expect_equal(out$q, c(2, 1))
    expect_equal(gtrack.array.get_colnames("s"), "q")
})

test_that("gtrack.array.create refuses bad input and leaves no track", {
    local_two_chrom_db()
    intervs <- gintervals("chr1", c(0, 50), c(100, 150))
    expect_error(gtrack.array.create("bad", "", intervs, cbind(a = 1:2)), "overlap")
    expect_error(
        gtrack.array.create("bad", "", gintervals("chr1", 0, 100), matrix(c(1, 2), 1), colnames = c("a", "b", "c")),
        "number of column names"
    )
    expect_error(gtrack.array.create("bad", "", gintervals("chr1", 0, 100), matrix(c(1, 2), 1)), "colnames")
    expect_error(gtrack.array.create("bad", "", gintervals("chr1", 0, 100), cbind(a = 1, a = 2)), "more than once")
    expect_error(gtrack.array.create("bad", "", gintervals("chr1", c(0, 200), c(100, 300)), cbind(a = 1)), "number of rows")
    expect_error(gtrack.array.create("bad", "", gintervals("chr1", 0, 2000), cbind(a = 1)))
    expect_error(
        gtrack.array.create("bad", "", gintervals("chr1", 0, 100), matrix(numeric(0), 1, 0), colnames = character(0)),
        "no columns"
    )
    expect_false(gtrack.exists("bad"))
    expect_equal(list.files(file.path(.misha$GROOT, "tracks"), all.files = TRUE, no.. = TRUE), character(0))

    gtrack.array.create("dup", "", gintervals("chr1", 0, 100), cbind(a = 1))
    expect_error(gtrack.array.create("dup", "", gintervals("chr1", 0, 100), cbind(a = 1)), "already exists")
})
