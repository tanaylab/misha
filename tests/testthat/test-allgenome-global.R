# The global ALLGENOME of misha before 4.2.0 is accepted as the scope of a function, with a warning.
# There is no object of this name, so a function that evaluated its argument first failed with
# "object 'ALLGENOME' not found".

load_test_db()

# `expr` gives the same with ALLGENOME in place of .misha$ALLGENOME, with the deprecation warning only
with_old_global <- function(expr, env = parent.frame()) {
    expr <- substitute(expr)
    old <- function(e) {
        if (identical(e, quote(.misha$ALLGENOME))) {
            quote(ALLGENOME)
        } else if (is.call(e)) {
            as.call(lapply(e, old))
        } else {
            e
        }
    }
    res <- withCallingHandlers(eval(old(expr), env), warning = function(w) {
        expect_match(conditionMessage(w), "deprecated at version 4.2.0", fixed = TRUE)
        invokeRestart("muffleWarning")
    })
    expect_equal(res, eval(expr, env))
}

test_that("ALLGENOME[[1]] and ALLGENOME[[2]] are the 1D and 2D genome", {
    with_old_global(giterator.intervals(intervals = .misha$ALLGENOME[[1]], iterator = 1e6))
    with_old_global(gsummary("test.fixedbin", .misha$ALLGENOME[[1]]))
    with_old_global(gsummary("test.rects", .misha$ALLGENOME[[2]]))
    with_old_global(gintervals.force_range(.misha$ALLGENOME[[1]]))
})

test_that("functions that need intervals accept ALLGENOME", {
    all1d <- gintervals.all()
    with_old_global(gextract("test.fixedbin", intervals = .misha$ALLGENOME, iterator = 1e6))
    with_old_global(gextract("test.fixedbin", .misha$ALLGENOME, iterator = 1e6))
    with_old_global(gextract("test.fixedbin", .misha$ALLGENOME[[1]], iterator = 1e6))
    with_old_global(gpartition("test.fixedbin", c(0, 0.1, 1), .misha$ALLGENOME))
    with_old_global(gdist("test.fixedbin", c(0, 0.1, 1), .misha$ALLGENOME))
    with_old_global(gcor("test.fixedbin", "test.fixedbin", .misha$ALLGENOME, iterator = 1e6))
    with_old_global(glookup(c(1, 2), "test.fixedbin", c(0, 0.1, 1), .misha$ALLGENOME, iterator = 1e6))
    with_old_global(glookup(c(1, 2), "test.fixedbin", c(0, 0.1, 1), intervals = .misha$ALLGENOME, iterator = 1e6))
    with_old_global(gintervals.quantiles("test.fixedbin", 0.5, .misha$ALLGENOME[[1]]))
    with_old_global(gintervals.summary("test.fixedbin", .misha$ALLGENOME[[1]]))
    with_old_global(gintervals.mapply(max, "test.fixedbin", .misha$ALLGENOME[[1]], iterator = 1e6))
    with_old_global(gintervals.mapply(max, "test.fixedbin", intervals = .misha$ALLGENOME[[1]], iterator = 1e6))
    with_old_global(gintervals.canonic(.misha$ALLGENOME[[1]]))
    with_old_global(gintervals.chrom_sizes(.misha$ALLGENOME[[1]]))
    with_old_global(gintervals.covered_bp(all1d, .misha$ALLGENOME[[1]]))
    with_old_global(gintervals.coverage_fraction(.misha$ALLGENOME[[1]], .misha$ALLGENOME[[1]]))
    with_old_global(gintervals.2d.band_intersect(.misha$ALLGENOME[[2]], c(-1000, 0)))
    with_old_global(gtrack.array.extract("test.array", NULL, .misha$ALLGENOME[[1]]))
})

test_that("tracks and interval sets are created over ALLGENOME", {
    n <- nrow(gintervals.all())
    withr::defer({
        gtrack.rm("temp.allgenome_sparse", force = TRUE)
        gtrack.rm("temp.allgenome_rects", force = TRUE)
        gintervals.rm("temp.allgenome_set", force = TRUE)
    })
    expect_warning(gtrack.create_sparse("temp.allgenome_sparse", "", ALLGENOME[[1]], seq_len(n)), "deprecated")
    expect_equal(gextract("temp.allgenome_sparse", gintervals.all())[[4]], seq_len(n))
    expect_warning(gintervals.save("temp.allgenome_set", ALLGENOME[[1]]), "deprecated")
    expect_equal(gintervals.load("temp.allgenome_set"), gintervals.all(), ignore_attr = TRUE)
    expect_warning(
        gtrack.2d.create("temp.allgenome_rects", "", ALLGENOME[[2]], seq_len(nrow(.misha$ALLGENOME[[2]]))),
        "deprecated"
    )
    expect_match(gtrack.attr.get("temp.allgenome_rects", "created.by"), "ALLGENOME[[2]]", fixed = TRUE)
})

test_that("an ALLGENOME of the caller's own is used", {
    ALLGENOME <- list(gintervals(1, 0, 1000))
    expect_no_warning(res <- giterator.intervals(intervals = ALLGENOME[[1]], iterator = 100))
    expect_equal(nrow(res), 10)
})

test_that("ALLGENOME without a database says that the database is not set", {
    local_root <- .misha$GROOT
    withr::defer(assign("GROOT", local_root, envir = .misha))
    assign("GROOT", NULL, envir = .misha)
    expect_error(gextract("test.fixedbin", ALLGENOME), "gdb.init")
})
