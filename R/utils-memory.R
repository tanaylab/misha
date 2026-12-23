# Memory utilities for auto-sizing gmax.data.size

#' Get system memory in bytes
#'
#' @return Total system memory in bytes, or 8GB fallback if detection fails
#' @keywords internal
#' @noRd
get_system_memory <- function() {
    tryCatch(
        {
            # Use ps package for cross-platform system memory detection
            mem_info <- ps::ps_system_memory()

            # ps_system_memory() returns a named list with 'total' in bytes
            if (!is.null(mem_info$total) && mem_info$total > 0) {
                return(mem_info$total)
            }
        },
        error = function(e) {
            # Silently fall through to fallback
        }
    )

    # Fallback: conservative 8GB default if ps fails
    return(8e9)
}

#' Calculate optimal gmax.data.size based on system memory and cores
#'
#' @param sys_mem Total system memory in bytes (from get_system_memory())
#' @return Recommended gmax.data.size value
#' @keywords internal
#' @noRd
calculate_optimal_gmax_data_size <- function(sys_mem) {
    # Get number of cores for process estimation
    num_cores <- parallel::detectCores(logical = TRUE)
    if (is.na(num_cores) || num_cores < 1) {
        num_cores <- 1
    }

    # Estimate max processes that will be used.
    #
    # Deliberately NOT getOption("gmax.processes"): this stays at the uncapped 70%
    # of all the node's cores even though .onLoad caps gmax.processes at 32 and counts only
    # the cores this process may use. Reading the capped
    # value here would raise gmax.data.size on high-core hosts and change which calls
    # start sub-sampling, which is a separate decision. Keeping the old divisor leaves
    # gmax.data.size byte-for-byte what it was. A session given more than 70% of the node's
    # cores, but not all of them, may have more processes than this estimate.
    estimated_processes <- as.integer(num_cores * 0.7)
    if (estimated_processes < 1) {
        estimated_processes <- 1
    }

    # Calculate buffer size:
    # - Total memory budget: 70% of RAM
    # - Divide by number of processes (since each can use gmax.data.size)
    # - Cap at practical mmap limit (10GB proven to work)
    #
    # This ensures: gmax.processes * gmax.data.size <= 70% of RAM
    #
    # Examples:
    # - 4 cores, 8GB RAM: 2 procs * 2.8GB = 5.6GB (70% of 8GB)
    # - 16 cores, 32GB RAM: 11 procs * 2.0GB = 22.4GB (70% of 32GB)
    # - 128 cores, 256GB RAM: 89 procs * 2.0GB = 179.2GB (70% of 256GB)
    #
    # The cap of 10GB is empirically determined - larger allocations fail
    # even though system limits permit them
    total_ram_budget <- sys_mem * 0.7
    per_process_buffer <- total_ram_budget / estimated_processes
    optimal_size <- min(per_process_buffer, 10e9)

    # Note: We do NOT enforce a minimum buffer size (e.g., 1GB) because that
    # would violate the budget constraint on high-core/low-RAM systems.
    # Example: 128 cores, 16GB RAM would give 89 * 1GB = 89GB > 11.2GB budget
    # It's better to have a small buffer that respects the constraint than to
    # violate the memory budget and risk OOM.

    return(optimal_size)
}

# The CPUs this process may run on: those of its affinity mask (taskset, a batch job's share of the node),
# at most the CPU limit of its cgroup (a container's --cpus). parallel::detectCores() counts all the CPUs of
# the node. proc_dir and sys_root: the files the cgroup limit is read from, given by tests (see CpuCount.h).
.process_cpu_count <- function(proc_dir = NULL, sys_root = "") {
    .Call("gprocess_cpu_count", proc_dir, sys_root)
}

# The default of gmax.processes, from the cores this process may use (cpus) and those of the node (NA: not
# known):
# - Fewer than the node's cores (a batch job's or a container's share, which nobody else uses): all of them
# - The whole node: use 70% of them for parallelism while leaving headroom for the system
# - Cap at 32. Past that the fork + shared-memory + result-merge cost per worker
#   outweighs the extra parallelism: on a 128-core host, 70% of cores (89 workers)
#   measured slower than 32 on every workload tried, and up to 3x slower on
#   medium-sized scans. Cold-NFS whole-genome scans, where multitasking helps most,
#   saturate at ~32 workers too. On a whole node the cap only binds above 46 cores. Raise the option by hand for workloads that scale
#   further.
# - Floor at 1 so that a single core does not give 0.
.default_max_processes <- function(cpus = .process_cpu_count(), node_cpus = parallel::detectCores(logical = TRUE)) {
    min(32L, .uncapped_processes(cpus, node_cpus))
}

# .default_max_processes() before its cap of 32
.uncapped_processes <- function(cpus, node_cpus) {
    n <- if (!is.na(node_cpus) && cpus < node_cpus) cpus else cpus * 0.7
    max(1L, as.integer(n))
}

# The memory limit in bytes this process runs under, as a batch job or a container sets it: the lowest of its
# cgroup and the ancestors of it (v1 memory.limit_in_bytes, v2 memory.max), where that is lower than the RAM;
# 0 otherwise. proc_dir and sys_root as for .process_cpu_count().
.process_memory_limit <- function(proc_dir = NULL, sys_root = "") {
    .Call("gprocess_memory_limit", proc_dir, sys_root)
}

# The default of gmax.data.size. Under a memory limit (0: none), at most 70% of it over the processes of
# .default_max_processes() before the cap of 32.
.default_max_data_size <- function(sys_mem, limit = .process_memory_limit(), cpus = .process_cpu_count(),
                                   node_cpus = parallel::detectCores(logical = TRUE)) {
    size <- calculate_optimal_gmax_data_size(sys_mem)
    if (limit > 0) min(size, limit * 0.7 / .uncapped_processes(cpus, node_cpus)) else size
}

# The default of gmax.mem.usage, in KB: 80% of the RAM, to avoid memory throttling with many parallel kids, at
# least 10 GB; under a memory limit 80% of that, which 10 GB may exceed.
.default_max_mem_usage <- function(sys_mem, limit = .process_memory_limit()) {
    if (limit > 0) max(1, floor(limit * 0.8 / 1024)) else max(10000000, floor(sys_mem * 0.8 / 1024))
}

# Under a memory limit of the job, stops with an error when num_records records (unit: what they are) of the
# result of func, which take record_bytes bytes each while it is made in R, need more memory than is left:
# ConfigurationManager::verify_memory_now() in C++. Nothing without a limit.
.gverify_memory <- function(func, num_records, record_bytes, unit = "intervals") {
    invisible(.Call("gverify_memory", func, as.numeric(num_records), as.numeric(record_bytes), unit))
}

# The most rows of record_bytes bytes that a call may hold: options(gmax.data.size), or fewer under a memory
# limit of the job, as many as fit into share of what is left of it
.gmax_rows <- function(record_bytes, share = 1) {
    .Call("gmax_rows", as.numeric(record_bytes), as.numeric(share))
}

#' Format bytes as human-readable string
#'
#' @param bytes Number of bytes
#' @return Formatted string like "1.5 GB"
#' @keywords internal
#' @noRd
format_bytes <- function(bytes) {
    if (bytes >= 1e12) {
        sprintf("%.1f TB", bytes / 1e12)
    } else if (bytes >= 1e9) {
        sprintf("%.1f GB", bytes / 1e9)
    } else if (bytes >= 1e6) {
        sprintf("%.1f MB", bytes / 1e6)
    } else if (bytes >= 1e3) {
        sprintf("%.1f KB", bytes / 1e3)
    } else {
        sprintf("%d bytes", as.integer(bytes))
    }
}
