#ifndef CPUCOUNT_H_
#define CPUCOUNT_H_

#include <cstdint>
#include <string>

// The CPUs this process may run on, which the default numbers of processes and threads of a call
// are sized by: the CPUs of the calling thread's affinity mask (sched_getaffinity), or the CPUs
// online where there is no such call (macOS), at most the CPU bandwidth limit of the process's
// cgroup in CPUs, rounded up (cgroup_cpu_limit). At least 1. The mask is read at each call, so the
// count follows a mask changed while the process runs; the cgroup limit is read once, at the
// first call. .process_cpu_count() returns it to R (gprocess_cpu_count).
int process_cpu_count();

// The same with the cgroup limit read now from the files of proc_dir and sys_root (see
// cgroup_cpu_limit), for tests
int process_cpu_count(const std::string &proc_dir, const std::string &sys_root);

// The CPU bandwidth limit, in CPUs rounded up, of the cgroup this process belongs to and of its
// ancestors up to the root of their mount, the lowest of them; 0 for none. cgroup v1: the
// cpu.cfs_quota_us and cpu.cfs_period_us files of the hierarchy of the cpu controller (a negative
// quota is no limit); cgroup v2: cpu.max ("max" is no limit). The cgroups are found from
// proc_dir/cgroup and proc_dir/mountinfo (proc_dir is /proc/self), and sys_root is prepended to the
// mount points (""; tests give directories of their own). A file that cannot be read or parsed
// sets no limit.
int64_t cgroup_cpu_limit(const std::string &proc_dir, const std::string &sys_root);

// The memory limit in bytes of the cgroup this process belongs to and of its ancestors, the lowest
// of them, found as cgroup_cpu_limit finds the CPU limit; 0 for none. cgroup v1: memory.limit_in_bytes
// of the hierarchy of the memory controller, whose value without a limit is larger than any RAM;
// cgroup v2: memory.max ("max" is no limit).
int64_t cgroup_memory_limit(const std::string &proc_dir, const std::string &sys_root);

// The RAM of the node in bytes; 0 when it cannot be read
uint64_t physical_memory();

// The memory limit in bytes this process runs under (a batch job's, a container's): its cgroup's,
// where that is lower than the RAM, else 0. Read once, at the first call. .process_memory_limit()
// returns it to R (gprocess_memory_limit). The environment variable MISHA_TEST_MEMORY_LIMIT, in
// bytes, stands in for the cgroup's limit in the tests.
uint64_t process_memory_limit();

#endif
