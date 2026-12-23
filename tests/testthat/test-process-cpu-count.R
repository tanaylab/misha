# The default numbers of processes and threads come from the CPUs the session may use: its affinity mask, at
# most the CPU limit of its cgroup. As PyMisha's test_process_cpu_count.py.

test_that("the default gmax.processes is all the CPUs of a share of the node, 70% of a whole node", {
    rule <- function(cpus, node) sapply(cpus, .default_max_processes, node_cpus = node)
    expect_identical(rule(c(1, 2, 4, 8, 32, 33, 127), 128), c(1L, 2L, 4L, 8L, 32L, 32L, 32L))
    expect_identical(rule(128, 128), 32L)
    whole <- c(1, 2, 4, 8, 46, 128)
    expect_identical(sapply(whole, function(n) .default_max_processes(n, n)), c(1L, 1L, 2L, 5L, 32L, 32L))
    # the node's CPUs could not be counted
    expect_identical(rule(whole, NA_integer_), c(1L, 1L, 2L, 5L, 32L, 32L))
})

test_that("the default gmax.processes follows the affinity mask", {
    affinity <- parallel::mcaffinity()
    skip_if(length(affinity) < 4, "needs an affinity mask of 4 CPUs")
    # with a mask of k CPUs, in a forked process
    with_cpus <- function(k) {
        job <- parallel::mcparallel({
            parallel::mcaffinity(affinity[seq_len(k)])
            c(.process_cpu_count(), .default_max_processes())
        })
        parallel::mccollect(job)[[1]]
    }
    whole <- .process_cpu_count()
    for (k in c(1, 3, 4)) {
        n <- min(k, whole)
        expect_equal(with_cpus(k), c(n, if (n < parallel::detectCores()) n else max(1, as.integer(n * 0.7))))
    }
})

test_that("a call forks at most two processes for each CPU of the affinity mask", {
    skip_if(is.null(parallel::mcaffinity()), "no affinity mask")
    skip_if(length(parallel::mcaffinity()) < 4, "needs 4 CPUs")
    create_isolated_test_db()
    pids <- function() {
        dir <- withr::local_tempdir()
        assign("cpu_count_dir", dir, envir = globalenv())
        withr::defer(rm("cpu_count_dir", envir = globalenv()))
        withr::local_options(gmax.processes = 8, gmin.scope4process = 0, gmultitasking = TRUE)
        r <- gsummary("{ file.create(file.path(cpu_count_dir, Sys.getpid())); test.fixedbin }", gintervals.all())
        list(n = length(list.files(dir)), r = r)
    }
    whole <- pids()
    old <- parallel::mcaffinity()
    withr::defer(parallel::mcaffinity(old))
    parallel::mcaffinity(old[1])
    expect_equal(.process_cpu_count(), 1L)
    one <- pids()
    expect_lte(one$n, 2)
    expect_gt(whole$n, one$n)
    expect_equal(one$r, whole$r)
})

test_that("the CPU limit of the cgroup is read from cgroup v1 and v2 files", {
    skip_if(Sys.info()[["sysname"]] != "Linux", "cgroups are Linux's")
    v1_base <- "/sys/fs/cgroup/cpu,cpuacct"
    v2_base <- "/sys/fs/cgroup"
    v1_mount <- function(root = "/", at = v1_base) {
        sprintf("39 29 0:35 %s %s rw,nosuid shared:11 - cgroup cgroup rw,seclabel,cpu,cpuacct", root, at)
    }
    v2_mount <- function(at = v2_base) sprintf("30 22 0:26 / %s rw,nosuid shared:4 master:1 - cgroup2 cgroup2 rw,nsdelegate", at)
    v1_cgroup <- c("12:freezer:/", "10:cpuset:/", "7:cpu,cpuacct:/job/task", "1:name=systemd:/user.slice")
    v2_cgroup <- "0::/job/task"
    v1 <- function(dir, quota, period = 100000, base = v1_base) {
        stats::setNames(c(quota, period), paste0(base, dir, c("/cpu.cfs_quota_us", "/cpu.cfs_period_us")))
    }
    v2 <- function(dir, limit) stats::setNames(limit, paste0(v2_base, dir, "/cpu.max"))

    affinity <- length(parallel::mcaffinity())
    # limit: the CPUs the files allow, NULL for no limit
    expect_limit <- function(limit, cgroup, mounts, files = character(0)) {
        root <- withr::local_tempdir()
        proc <- withr::local_tempdir()
        writeLines(cgroup, file.path(proc, "cgroup"))
        writeLines(c(
            "22 1 8:3 / / rw,relatime shared:1 - xfs /dev/sda3 rw",
            "42 29 0:38 / /sys/fs/cgroup/cpuset rw,nosuid shared:14 - cgroup cgroup rw,seclabel,cpuset",
            mounts
        ), file.path(proc, "mountinfo"))
        for (path in names(files)) {
            dir.create(dirname(file.path(root, path)), recursive = TRUE, showWarnings = FALSE)
            writeLines(format(files[[path]], scientific = FALSE), file.path(root, path))
        }
        expect_equal(.process_cpu_count(proc, root), min(affinity, limit))
    }

    # v1: 1.5 CPUs round up to 2; a limit of the parent holds too, and the lowest wins; -1 is no limit
    expect_limit(2, v1_cgroup, v1_mount(), c(v1("", -1), v1("/job", -1), v1("/job/task", 150000)))
    expect_limit(1, v1_cgroup, v1_mount(), c(v1("/job", 100000), v1("/job/task", -1)))
    expect_limit(2, v1_cgroup, v1_mount(), c(v1("/job", 200000), v1("/job/task", 900000, 300000)))
    expect_limit(1, v1_cgroup, v1_mount(), v1("/job/task", 50000))
    expect_limit(NULL, v1_cgroup, v1_mount(), c(v1("/job", -1), v1("/job/task", -1)))
    # a container: its cgroup is the root of the mount
    expect_limit(2, "5:cpuacct,cpu:/docker/abc", v1_mount("/docker/abc"), v1("", 200000))
    expect_limit(NULL, "5:cpuacct,cpu:/other", v1_mount("/docker/abc"), v1("", 100000))
    expect_limit(NULL, c("10:cpuset:/job", "8:cpuacct:/job"), v1_mount(), v1("/job", 100000))
    expect_limit(1, v1_cgroup, v1_mount(at = "/sys/fs/cgroup/cpu\\040x"), v1("/job/task", 100000, base = "/sys/fs/cgroup/cpu x"))
    expect_limit(NULL, v1_cgroup, v1_mount(), v1("/job/task", "abc"))
    # v2
    expect_limit(3, v2_cgroup, v2_mount(), c(v2("/job", "max 100000"), v2("/job/task", "250000 100000")))
    expect_limit(1, v2_cgroup, v2_mount(), c(v2("/job", "100000 100000"), v2("/job/task", "max 100000")))
    expect_limit(NULL, v2_cgroup, v2_mount(), v2("/job", "max 100000"))
    expect_limit(2, "0::/", v2_mount(), v2("", "200000 100000"))
    expect_limit(NULL, "0::/../other/task", v2_mount(), v2("/other/task", "100000 100000"))
    expect_limit(NULL, v2_cgroup, v2_mount(), v2("/job/task", "1e5 100000"))
    # the controllers in v1 hierarchies beside an empty v2 one, and no mounts at all
    expect_limit(1, c("7:cpu,cpuacct:/job/task", "0::/job/task"), c(v1_mount(), v2_mount("/sys/fs/cgroup/unified")), v1("/job/task", 100000))
    expect_limit(NULL, v2_cgroup, character(0))
})
