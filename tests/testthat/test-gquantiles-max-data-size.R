# gquantiles() keeps up to gmax.data.size values and samples beyond that, in one process and in several

quantile_kids <- function(code) {
    child_time <- function() sum(proc.time()[c("user.child", "sys.child")])
    t0 <- child_time()
    withr::with_options(list(gmultitasking = TRUE, gmin.scope4process = 1, gmax.processes = 4), force(code))
    # the kids ran: their CPU time is the parent's child time
    expect_gt(child_time(), t0)
}

# A 3 Mb database with a dense track of 10 bp bins
max_data_db <- function(env = parent.frame()) {
    local_db_state(env)
    db <- withr::local_tempdir(.local_envir = env)
    sizes <- c(chr1 = 1.6e6, chr2 = 8e5, chr3 = 4e5, chr4 = 2e5)
    create_test_db(db, chrom_sizes = data.frame(chrom = names(sizes), size = as.integer(sizes)))
    suppressMessages(gsetroot(db))
    iv <- giterator.intervals(intervals = gintervals.all(), iterator = 10)
    vals <- withr::with_seed(60427, rnorm(nrow(iv)))
    vals[seq(1, length(vals), 17)] <- NaN
    gtrack.create_dense("dense", "", iv, vals, 10, NaN)
}

type7 <- function(x, p) unname(quantile(x, p, na.rm = TRUE, type = 7))

test_that("multitasked quantiles are exact while all the values together fit gmax.data.size", {
    max_data_db()
    p <- seq(0, 1, length.out = 101)
    gvtrack.create("filtered", "dense", "avg")
    gvtrack.filter("filtered", gintervals("chr1", 1000, 50000))
    # no values kept beside the sample, which could make a sampled quantile exact
    withr::local_options(gquantile.edge.data.size = 0)
    ivs <- giterator.intervals(intervals = gintervals.all(), iterator = 20)
    for (args in list(list("dense", NULL), list("dense", 5), list("filtered", 10), list("dense", ivs))) {
        withr::local_options(gmax.data.size = 1e7)
        x <- gextract(args[[1]], gintervals.all(), iterator = args[[2]], colnames = "v")
        n <- sum(!is.na(x$v))
        # chr1 alone has more than a process's share of the limit
        expect_gt(sum(!is.na(x$v[x$chrom == "chr1"])), n / 4)
        withr::local_options(gmax.data.size = n)
        quantile_kids(expect_no_warning(res <- gquantiles(args[[1]], p, iterator = args[[2]])))
        expect_equal(unname(res), type7(x$v, p), tolerance = 1e-6)
        withr::local_options(gmultitasking = FALSE)
        expect_no_warning(one <- gquantiles(args[[1]], p, iterator = args[[2]]))
        expect_equal(res, one, tolerance = 1e-12)
        withr::local_options(gmax.data.size = 0.9 * n)
        quantile_kids(expect_warning(gquantiles(args[[1]], 0.5, iterator = args[[2]]), "sampled to fit the limit"))
    }
})

test_that("beyond gmax.data.size the quantiles are those of a sample, exact among the values at the edges", {
    max_data_db()
    x <- gextract("dense", gintervals.all())$dense
    n <- sum(!is.na(x))
    p <- c(0, 0.001, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999, 1)
    exact <- type7(x, p)
    edge <- pmin(p, 1 - p) * (n - 1) < 9999
    withr::local_options(gmax.data.size = 20000, gquantile.edge.data.size = 10000)
    run <- function() {
        set.seed(60427)
        expect_warning(res <- gquantiles("dense", p), "sampled to fit the limit")
        unname(res)
    }
    quantile_kids(kids <- run())
    quantile_kids(again <- run())
    withr::local_options(gmultitasking = FALSE)
    one <- run()
    expect_equal(kids, again)
    for (res in list(kids, one)) {
        expect_equal(res[edge], exact[edge], tolerance = 1e-6)
        expect_true(all(res[!edge] != exact[!edge]))
        expect_equal(res, exact, tolerance = 0.03)
        expect_false(is.unsorted(res))
    }
    # a limit of a few values
    withr::local_options(gmax.data.size = 1, gquantile.edge.data.size = 0)
    quantile_kids(res <- suppressWarnings(gquantiles("dense", p)))
    expect_true(all(res %in% as.numeric(x)))
})

test_that("without a limit a process holds its share of the memory misha may use", {
    max_data_db()
    p <- c(0.1, 0.5, 0.9)
    # 3 Mb of 1 bp bins, where the smallest arena (16 MB) holds 2,097,152 values
    withr::local_options(gmax.data.size = Inf, gmax.mem.usage = 1, gquantile.edge.data.size = 0)
    exact <- type7(gextract("dense", gintervals.all())$dense, p)
    quantile_kids(expect_warning(res <- gquantiles("dense", p, iterator = 1), "half the RAM"))
    expect_equal(unname(res), exact, tolerance = 0.03)
    # the share of a finite limit is kept when it is more
    withr::local_options(gmax.data.size = 1e7)
    quantile_kids(expect_no_warning(res <- gquantiles("dense", p, iterator = 1)))
    expect_equal(unname(res), exact, tolerance = 1e-4)
})

test_that("multitasked gintervals.quantiles is exact while the values of each interval fit gmax.data.size", {
    max_data_db()
    p <- c(0.01, 0.3, 0.5, 0.99)
    iv <- gintervals(paste0("chr", c(1, 1, 2, 3, 4)), c(0, 6e5, 0, 0, 0), c(5e5, 9e5, 3e5, 4e5, 2e5))
    x <- gextract("dense", iv)
    n <- max(table(x$intervalID[!is.na(x$dense)]))
    withr::local_options(gmax.data.size = n, gquantile.edge.data.size = 0)
    quantile_kids(expect_no_warning(res <- gintervals.quantiles("dense", p, iv)))
    expected <- t(sapply(split(x$dense, x$intervalID), type7, p))
    expect_equal(unname(as.matrix(res[, -(1:3)])), unname(expected), tolerance = 1e-6)
    withr::local_options(gmax.data.size = n - 1)
    quantile_kids(expect_warning(gintervals.quantiles("dense", p, iv), "exceeds the limit"))
})

test_that("under a memory limit of the job the memory decides, and gmax.data.size where the values fit in it", {
    max_data_db()
    p <- c(0.1, 0.5, 0.9)
    withr::local_options(gquantile.edge.data.size = 0, gmultitasking = FALSE)
    x <- gextract("dense", gintervals.all())
    n <- sum(!is.na(x$dense))
    exact <- gquantiles("dense", p)
    exact_bp <- gquantiles("dense", p, iterator = 1)
    iv <- gintervals(c("chr1", "chr2"), 0, c(1.5e6, 1e5))
    exact_iv <- gintervals.quantiles("dense", p, iv, iterator = 1)
    # A call may add 16 MiB, the least that is left for one: 1,048,576 values in several processes, 2,097,152 in one
    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = format(64 * 2^20))
    withr::local_options(gmax.mem.usage = .default_max_mem_usage(NA, 64 * 2^20), gmax.data.size = 1e7)
    memory <- "approximate.*memory limit of the job"

    # all the values fit: exact up to gmax.data.size of them, though chr1 has more than a process's share
    withr::local_options(gmax.data.size = n)
    quantile_kids(expect_no_warning(res <- gquantiles("dense", p)))
    expect_equal(res, exact, tolerance = 1e-12)
    quantile_kids(expect_no_warning(res <- gquantiles("dense", p, iterator = 10)))
    expect_equal(res, exact, tolerance = 1e-12)
    withr::local_options(gmax.data.size = 0.9 * n)
    quantile_kids(expect_warning(gquantiles("dense", 0.5), "gmax.data.size limit"))

    # 3,000,000 values do not fit, whatever gmax.data.size allows a process
    withr::local_options(gmax.data.size = 1e7)
    quantile_kids(expect_warning(res <- gquantiles("dense", p, iterator = 1), memory))
    expect_equal(res, exact_bp, tolerance = 0.03)
    # those of chr1, 1,600,000, fit in one process
    withr::with_options(list(gmultitasking = TRUE, gmin.scope4process = 1, gmax.processes = 4), {
        halves <- gintervals("chr1", c(0, 8e5), c(799999, 1.6e6))
        expect_no_warning(res <- gquantiles("dense", p, rbind(halves, gintervals("chr2", 0, 10)), iterator = 1))
    })
    withr::with_options(list(gmultitasking = FALSE), expect_equal(res, gquantiles("dense", p, rbind(halves, gintervals("chr2", 0, 10)), iterator = 1), tolerance = 1e-12))
    # an interval of 1,500,000 values as well, beside another
    withr::with_options(list(gmultitasking = TRUE, gmin.scope4process = 1, gmax.processes = 4), {
        expect_no_warning(res <- gintervals.quantiles("dense", p, iv, iterator = 1))
    })
    expect_equal(res, exact_iv, tolerance = 1e-12)
    # without an iterator, whose bins are the track's, and without a limit on the number of values
    withr::with_options(list(gmax.data.size = Inf), {
        quantile_kids(expect_no_warning(res <- gintervals.quantiles("dense", p, iv)))
        quantile_kids(expect_no_warning(all <- gquantiles("dense", p)))
    })
    expect_equal(res, gintervals.quantiles("dense", p, iv), tolerance = 1e-12)
    expect_equal(all, exact, tolerance = 1e-12)
    # and with a gmax.data.size it does not fit in, a sample
    withr::local_options(gmax.data.size = 1e6)
    quantile_kids(expect_warning(gintervals.quantiles("dense", p, iv, iterator = 1), "exceeds the limit \\(1000000\\)"))
})

test_that("gmax.mem.usage = Inf leaves the shared memory within the job's limit", {
    max_data_db()
    withr::local_options(gquantile.edge.data.size = 0, gmax.data.size = 1e7)
    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = format(64 * 2^20))
    withr::local_options(gmax.mem.usage = Inf)
    # half of the limit holds 4,194,304 values, half of them in the processes
    quantile_kids(expect_warning(gquantiles("dense", 0.5, iterator = 1), "memory limit of the job"))
    quantile_kids(expect_no_warning(gquantiles("dense", 0.5, iterator = 2)))
})
