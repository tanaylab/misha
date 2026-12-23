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

test_that("a result over half the memory limit is an error, not a kill", {
    skip_if(parallel::detectCores() < 2L, "Multitasking test needs at least 2 cores")
    create_isolated_test_db()
    withr::local_options(gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L, gmultitasking = TRUE)
    scope <- gintervals(c(1, 2), 0, 5e6)
    large <- function() gextract("test.fixedbin", scope, iterator = 10) # 1,000,000 rows
    small <- function() gextract("test.fixedbin", scope, iterator = 1000)
    screen <- function() gscreen("test.fixedbin > 0.2", scope)
    whole <- large()
    expect_equal(nrow(whole), 1e6)
    small_whole <- small()
    screen_whole <- screen()

    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = as.character(32L * 2L^20L))
    expect_error(large(), "Result size exceeded the maximal allowed.*the memory limit of this session")
    # not when gmax.mem.usage is what bounds the shared memory: one process computes the result
    withr::with_options(list(gmax.mem.usage = 10000), expect_identical(large(), whole))
    # results that fit are the same
    expect_identical(small(), small_whole)
    expect_identical(screen(), screen_whole)
    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = as.character(256L * 2L^20L))
    expect_identical(large(), whole)
    # the option is not changed by the limit
    withr::with_options(list(gmax.data.size = 1000), expect_error(large(), "exceeded the maximum allowed \\(1000 "))
})

test_that("multitasked gquantiles over half the memory limit samples, with a warning", {
    skip_if(parallel::detectCores() < 2L, "Multitasking test needs at least 2 cores")
    create_isolated_test_db()
    withr::local_options(gmax.processes = 2L, gmax.processes2core = 2L, gmin.scope4process = 0L, gmultitasking = TRUE)
    quantiles <- function() gquantiles("test.fixedbin", c(0.001, 0.5), gintervals(c(1, 2), 0, 1.5e7), iterator = 10) # 3,000,000 values
    exact <- quantiles()
    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = as.character(256L * 2L^20L))
    expect_identical(expect_no_warning(quantiles()), exact)
    withr::local_envvar(MISHA_TEST_MEMORY_LIMIT = as.character(32L * 2L^20L))
    expect_warning(sampled <- quantiles(), "approximate.*memory limit of the job")
    expect_identical(sampled[[1]], exact[[1]]) # among the lowest 100,000 values
    expect_equal(sampled[[2]], exact[[2]], tolerance = 0.05)
})
