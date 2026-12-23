# The defaults sized by the RAM respect the memory limit of the process's cgroup (a batch job's, a container's).
# As PyMisha's test_memory_limit.py. MISHA_TEST_MEMORY_LIMIT, in bytes, stands in for the limit in a fresh R.

GB <- 1e9

test_that("the memory limit of the cgroup is read from cgroup v1 and v2 files", {
    skip_if(Sys.info()[["sysname"]] != "Linux", "cgroups are Linux's")
    v1_base <- "/sys/fs/cgroup/memory"
    v2_base <- "/sys/fs/cgroup"
    v1_mount <- function(root = "/") {
        sprintf("32 25 0:28 %s %s rw,nosuid shared:14 - cgroup cgroup rw,memory", root, v1_base)
    }
    v2_mount <- function(at = v2_base) sprintf("28 22 0:25 / %s rw,nosuid shared:4 - cgroup2 cgroup2 rw,nsdelegate", at)
    v1 <- function(dir, limit) stats::setNames(limit, paste0(v1_base, dir, "/memory.limit_in_bytes"))
    v2 <- function(dir, limit) stats::setNames(limit, paste0(v2_base, dir, "/memory.max"))
    v1_none <- "9223372036854771712"

    expect_limit <- function(limit, cgroup, mounts, files = character(0)) {
        root <- withr::local_tempdir()
        proc <- withr::local_tempdir()
        writeLines(cgroup, file.path(proc, "cgroup"))
        writeLines(c("22 1 8:3 / / rw,relatime shared:1 - xfs /dev/sda3 rw", mounts), file.path(proc, "mountinfo"))
        for (path in names(files)) {
            dir.create(dirname(file.path(root, path)), recursive = TRUE, showWarnings = FALSE)
            writeLines(files[[path]], file.path(root, path))
        }
        expect_identical(.process_memory_limit(proc, root), limit)
    }

    # a Slurm job, v1 and v2: the limit is in ancestors of the cgroup of the process
    task <- "/slurm/uid_1/job_2/step_batch/task_0"
    cgroup <- c("10:freezer:/slurm/uid_1/job_2/step_batch", paste0("6:memory:", task), "3:cpuset:/")
    expect_limit(268435456, cgroup, v1_mount(), c(
        v1(task, v1_none), v1(dirname(task), "268435456"), v1("/slurm/uid_1/job_2", "536870912"), v1("", v1_none)
    ))
    task <- "/system.slice/slurmstepd.scope/job_2/step_batch/user/task_0"
    expect_limit(268435456, paste0("0::", task), v2_mount(), c(
        v2(task, "max"), v2(dirname(task), "268435456"), v2("/system.slice/slurmstepd.scope/job_2", "268435456"), v2("/system.slice", "max")
    ))
    # a container: its cgroup is the root of the mount
    expect_limit(1048576, "6:memory:/docker/abc", v1_mount("/docker/abc"), v1("", "1048576"))
    expect_limit(1048576, "0::/", v2_mount(), v2("", "1048576"))
    # the memory controller in a v1 hierarchy beside an empty v2 one
    expect_limit(1048576, c("6:memory:/job", "0::/job"), c(v1_mount(), v2_mount("/sys/fs/cgroup/unified")), v1("/job", "1048576"))
    # no limit, a limit above the RAM, malformed files, another controller's hierarchy
    expect_limit(0, "6:memory:/job", v1_mount(), v1("/job", v1_none))
    expect_limit(0, "0::/job", v2_mount(), v2("/job", "max"))
    expect_limit(0, "0::/job", v2_mount(), v2("/job", "1000000000000000000"))
    expect_limit(0, "0::/job", v2_mount(), v2("/job", "1e6"))
    expect_limit(0, "0::/job", v2_mount(), v2("/job", "-1"))
    expect_limit(0, "6:cpuset:/job", v1_mount(), v1("/job", "1048576"))
    expect_limit(0, "0::/job", character(0))
    expect_limit(1, "0::/job", v2_mount(), v2("/job", "0"))
})

test_that("without a memory limit the defaults are those of the RAM and the cores of the node", {
    for (ram in c(8 * GB, 256 * GB, 1e12)) {
        for (cpus in c(1, 40, parallel::detectCores())) {
            expect_identical(.default_max_data_size(ram, 0, cpus), calculate_optimal_gmax_data_size(ram))
        }
        expect_identical(.default_max_mem_usage(ram, 0), max(10000000, floor(ram * 0.8 / 1024)))
    }
})

test_that("the defaults under a memory limit", {
    local_mocked_bindings(detectCores = function(...) 128L, .package = "parallel")
    # a job of 4 CPUs and 16 GB of a node of 128 CPUs and 1 TB
    expect_identical(.default_max_data_size(1e12, 16 * GB, 4), 16 * GB * 0.7 / 4)
    # a memory limit alone: the processes are 70% of the node's CPUs
    expect_identical(.default_max_data_size(1e12, 16 * GB, 128), 16 * GB * 0.7 / 89)
    # never above the default without the limit
    expect_identical(.default_max_data_size(1e12, 900 * GB, 1), 1e12 * 0.7 / 89)
    # 80% of the limit, not at least 10 GB
    expect_identical(.default_max_mem_usage(1e12, 4 * GB), floor(4 * GB * 0.8 / 1024))
    expect_identical(.default_max_mem_usage(1e12, 1), 1)
})

# Runs code as in a job of limit bytes whose session started under that limit. This session holds more than
# such a job has, so a call may add 16 MiB, the least that is left for one: 262,144 intervals of gscreen, at 64
# bytes each.
with_memory_limit <- function(code, limit = 64 * 2^20) {
    withr::with_envvar(
        c(MISHA_TEST_MEMORY_LIMIT = format(limit, scientific = FALSE)),
        withr::with_options(list(gmax.mem.usage = .default_max_mem_usage(NA, limit)), code)
    )
}

over_memory <- function(func, unit) {
    sprintf("^%s: the result \\(at least [0-9]+ %s, which take about [0-9]+ bytes each.*memory limit of the job", func, unit)
}

test_that("a call whose result needs more memory than the job has left is an error, in one process and in several", {
    create_isolated_test_db()
    withr::local_options(gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L)
    scope <- function(rows) gintervals(c(1, 2), 0, rows / 2 * 10) # of 10 bp
    calls <- list(
        gextract = list(func = "gextract", unit = "rows", over = 1e6, under = 2e5, rows = 2e5, run = function(n) gextract("test.fixedbin", scope(n), iterator = 10)),
        extract_exprs = list(func = "gextract", unit = "rows", over = 3e5, under = 1e5, run = function(n) gextract("test.fixedbin", "test.fixedbin * 2", "test.fixedbin + 1", scope(n), iterator = 10)),
        gscreen = list(func = "gscreen", unit = "intervals", over = 3e6, under = 1e5, rows = 5e4, run = function(n) gscreen("start %% 20 == 0", scope(n), iterator = 10)),
        giterator = list(func = "giterator.intervals", unit = "intervals", over = 1e6, under = 2e5, rows = 2e5, run = function(n) giterator.intervals(intervals = scope(n), iterator = 10)),
        glookup = list(func = "glookup", unit = "rows", over = 1e6, under = 1.5e5, rows = 1.5e5, run = function(n) glookup(1:2, "test.fixedbin", c(0, 0.2, 1), intervals = scope(n), iterator = 10)),
        gdist = list(func = "gdist", unit = "bins", over = 3e6, under = 1e5, run = function(n) gdist("test.fixedbin", seq(0, 1, length.out = n + 1), intervals = gintervals(c(1, 2), 0, 1e6)))
    )
    # (every other bin is an interval of the screen)
    gvtrack.create("start", function(intervals) intervals$start)
    withr::defer(gvtrack.rm("start"))

    for (multitasking in c(FALSE, TRUE)) {
        if (multitasking && parallel::detectCores() < 2L) next
        withr::local_options(gmultitasking = multitasking)
        for (name in names(calls)) {
            x <- calls[[name]]
            expect_error(with_memory_limit(x$run(x$over)), over_memory(x$func, x$unit), info = name)
            under <- with_memory_limit(x$run(x$under))
            expect_identical(under, x$run(x$under), info = name)
            if (!is.null(x$rows)) expect_equal(nrow(under), x$rows, info = name)
        }
    }
})

test_that("functions that make their result of intervals are errors where it does not fit the job's memory", {
    create_isolated_test_db()
    n <- 5e5
    many <- data.frame(chrom = "chr1", start = seq(0, by = 40, length.out = n), end = seq(20, by = 40, length.out = n))
    shifted <- transform(many, start = start + 5, end = end + 5)
    shifted$v <- 1
    few <- 1:5000
    calls <- list(
        function(i) gintervals.union(many[i, ], shifted[i, ]),
        function(i) gintervals.intersect(many[i, ], shifted[i, ]),
        function(i) gintervals.diff(many[i, ], shifted[i, ]),
        function(i) gintervals.canonic(many[i, ]),
        function(i) gintervals.normalize(many[i, ], 50),
        function(i) gintervals.neighbors(many[i, ], shifted[i, ]),
        function(i) gintervals.annotate(many[i, ], shifted[i, ]),
        function(i) gintervals.force_range(many[i, ]),
        function(i) gintervals.expand(many[i, ], 5),
        function(i) gintervals.rbind(many[i, ], many[i, ]),
        function(i) gintervals.summary("test.fixedbin", many[i, ]),
        function(i) gintervals.quantiles("test.fixedbin", 0.5, many[i, ]),
        function(i) gseq.extract(many[i, ]),
        function(i) gextract("test.fixedbin", many[i, ], iterator = many[i, ])
    )
    for (call in calls) {
        expect_error(with_memory_limit(call(seq_len(n))), "needs more memory than is left under the memory limit of the job")
        expect_identical(with_memory_limit(call(few)), call(few))
    }
    expect_error(with_memory_limit(gseq.extract(gintervals(1, 0, 2e7))), over_memory("gseq.extract", "sequences"))
    expect_error(with_memory_limit(gextract.matrix("test.fixedbin", gintervals(1, 0, 2.4e8), iterator = 10)), over_memory("gextract.matrix", "cells"))
    windows <- gintervals(1, seq(0, 9e5, 1000), seq(0, 9e5, 1000) + 1000)
    expect_identical(with_memory_limit(gextract.matrix("test.fixedbin", windows, iterator = 10)), gextract.matrix("test.fixedbin", windows, iterator = 10))
})

test_that("gmax.mem.usage = Inf switches the check of the job's memory off", {
    create_isolated_test_db()
    withr::local_options(gmultitasking = FALSE)
    large <- function() gextract("test.fixedbin", gintervals(c(1, 2), 0, 5e6), iterator = 10)
    whole <- large()
    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = as.character(64 * 2^20))
    withr::with_options(list(gmax.mem.usage = Inf), expect_identical(large(), whole))
    expect_error(withr::with_options(list(gmax.mem.usage = 10000), large()), over_memory("gextract", "rows"))
    # the count of records is checked as before
    withr::with_options(list(gmax.mem.usage = Inf, gmax.data.size = 1000), expect_error(large(), "exceeded the maximum allowed \\(1000 "))

    skip_if(parallel::detectCores() < 2L, "Multitasking test needs at least 2 cores")
    withr::local_options(gmultitasking = TRUE, gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L, gmax.mem.usage = Inf)
    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = as.character(32 * 2^20))
    expect_error(large(), "Result size exceeded the maximal allowed.*the memory limit of this session")
})

test_that("gquantiles samples what does not fit the job's memory, with a warning, and is exact below it", {
    create_isolated_test_db()
    withr::local_options(gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L)
    quantiles <- function(n) gquantiles("test.fixedbin", c(0.001, 0.5), gintervals(c(1, 2), 0, n / 2 * 10), iterator = 10)
    exact <- quantiles(5e6)
    for (multitasking in c(FALSE, TRUE)) {
        if (multitasking && parallel::detectCores() < 2L) next
        withr::local_options(gmultitasking = multitasking)
        # 16 MiB hold 2,097,152 values in one process, 1,048,576 in several: a call of 1.9M values is made in one
        expect_identical(expect_no_warning(with_memory_limit(quantiles(1.9e6))), quantiles(1.9e6))
        expect_warning(sampled <- with_memory_limit(quantiles(5e6)), "approximate.*memory limit of the job")
        expect_identical(sampled[[1]], exact[[1]]) # among the lowest 100,000 values
        expect_equal(sampled[[2]], exact[[2]], tolerance = 0.05)

        # one interval with more values than fit
        iv <- gintervals(1, 0, c(5e7, 1e6))
        expect_warning(q <- with_memory_limit(gintervals.quantiles("test.fixedbin", c(0.001, 0.5), iv, iterator = 10)), "approximate.*memory limit of the job")
        expect_equal(q, gintervals.quantiles("test.fixedbin", c(0.001, 0.5), iv, iterator = 10), tolerance = 0.05)
    }
})

test_that("a call that a virtual track's function makes in a child process counts its own records only", {
    skip_if(parallel::detectCores() < 2L, "Multitasking test needs at least 2 cores")
    create_isolated_test_db()
    withr::local_options(gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L, gmultitasking = TRUE)
    gvtrack.create("nested", function(intervals) gextract("test.fixedbin", intervals, iterator = intervals)$test.fixedbin)
    withr::defer(gvtrack.rm("nested"))
    screen <- function() gscreen("is.na(nested) | nested >= 0", gintervals(c(1, 2), 0, 1e6), iterator = 100)
    expect_identical(with_memory_limit(screen()), screen())
})

test_that("gextract of many tracks over an intervals iterator divides the scope where its workers' copies do not fit", {
    skip_if(parallel::detectCores() < 2L, "Multitasking test needs at least 2 cores")
    create_isolated_test_db()
    withr::local_options(gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L, gmultitasking = TRUE)
    n <- 5e4
    bins <- data.frame(chrom = rep(c("chr1", "chr2"), each = n / 2), start = rep(seq(0, by = 20, length.out = n / 2), 2))
    bins$end <- bins$start + 20
    many <- function() do.call(gextract, c(as.list(paste0("test.fixedbin + ", 1:8)), list(intervals = bins, iterator = bins)))
    local_mocked_bindings(.gextract_track_parallel = function(...) stop("track-parallel"))
    expect_error(many(), "track-parallel")
    under <- with_memory_limit(many())
    expect_equal(dim(under), c(n, 12))
    expect_identical(under, withr::with_options(list(gmultitasking.strategy = "tiles"), many()))
})

test_that("the rows that decide the strategy of gextract are those of the result, not of the intervals", {
    skip_if(parallel::detectCores() < 2L, "Multitasking test needs at least 2 cores")
    create_isolated_test_db()
    withr::local_options(gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L, gmultitasking = TRUE)
    scope <- gintervals(c(1, 2), 0, 5e5)
    n <- 5e4
    bins <- giterator.intervals(intervals = scope, iterator = 20)
    expect_equal(nrow(bins), n)
    gintervals.save("test.many_bins", bins)
    withr::defer(gintervals.rm("test.many_bins", force = TRUE))
    exprs <- as.list(paste0("test.fixedbin + ", 1:8))
    extract <- function(...) do.call(gextract, c(exprs, list(...)))

    calls <- list(
        named_set = function() extract(intervals = scope, iterator = "test.many_bins"),
        bin_size = function() extract(intervals = scope, iterator = 20),
        # (every bin intersects both of the overlapping intervals)
        overlapping = function() extract(intervals = gintervals(1, c(0, 100), 5e5), iterator = bins)
    )
    for (name in names(calls)) {
        tracks <- function() withr::with_options(list(gmultitasking.strategy = "tracks"), calls[[name]]())
        whole <- tracks()
        expect_gt(nrow(whole), n - 10)
        local({
            local_mocked_bindings(.gextract_track_parallel = function(...) stop("track-parallel"))
            expect_error(tracks(), "track-parallel", info = name)
            expect_identical(with_memory_limit(tracks()), whole, info = name)
        })
        # a result that no strategy has the memory for is an error
        exprs <- as.list(paste0("test.fixedbin + ", 1:40))
        expect_error(with_memory_limit(tracks()), over_memory("gextract", "rows"), info = name)
        exprs <- exprs[1:8]
    }

    # the workers are used where their copies fit
    small <- function() withr::with_options(list(gmultitasking.strategy = "tracks"), extract(intervals = gintervals(1, 0, 1e5), iterator = 20))
    local_mocked_bindings(.gextract_track_parallel = function(...) stop("track-parallel"))
    expect_error(with_memory_limit(small()), "track-parallel")
})

test_that("gextract's most rows are never fewer than its rows", {
    create_isolated_test_db()
    scope <- gintervals(c(1, 1, 2), c(3, 1005, 7), c(1000, 1006, 2011))
    iterators <- gintervals(c(1, 1, 2, 2), c(0, 500, 0, 1500), c(400, 2000, 100, 3000))
    for (iterator in list(7, 50, 1e4, iterators)) {
        expect_gte(.gextract_most_rows(scope, iterator), nrow(gextract("test.fixedbin", scope, iterator = iterator)))
    }
    expect_equal(.gextract_most_rows(scope, 7), nrow(gextract("test.fixedbin", scope, iterator = 7)))
    expect_identical(.gextract_most_rows(gintervals(1, c(0, 5), c(10, 20)), iterators), Inf)
    expect_identical(.gextract_most_rows(scope, "test.sparse"), Inf)
    expect_identical(.gextract_most_rows(scope, NULL), Inf)
})

test_that("gintervals.annotate counts the rows of all the neighbors", {
    create_isolated_test_db()
    intervs <- gintervals(1, seq(0, 9900, 100), seq(50, 9950, 100))
    ann <- gintervals(1, seq(0, 19990, 10), seq(5, 19995, 10))
    ann$v <- seq_len(nrow(ann))
    annotate <- function(k) gintervals.annotate(intervs, ann, maxneighbors = k)
    expect_identical(with_memory_limit(annotate(20)), annotate(20))
    counted <- list()
    real <- .gverify_memory
    local_mocked_bindings(.gverify_memory = function(func, num_records, ...) {
        counted[[length(counted) + 1]] <<- c(func, num_records)
        real(func, num_records, ...)
    })
    annotate(20)
    expect_true(list(c("gintervals.annotate", "2000")) %in% counted)
})

test_that("2D tracks give the same values when the memory limit bounds the part of them that is held", {
    create_isolated_test_db()
    withr::local_options(gmultitasking = FALSE)
    scope <- gintervals.2d.all()
    calls <- list(
        function() gsummary("test.rects", scope),
        function() gextract("test.rects", gintervals.2d(1, 0, 1e7, 1, 0, 1e7)),
        function() gextract("test.rects", scope, iterator = c(2e7, 2e7))
    )
    for (call in calls) {
        expect_identical(with_memory_limit(call()), call())
    }
})
