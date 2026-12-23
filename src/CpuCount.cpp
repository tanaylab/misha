/*
 * CpuCount.cpp
 *
 * process_cpu_count(): the CPUs this process may run on, process_memory_limit(): the memory limit it
 * runs under (see CpuCount.h), and their R entry points, gprocess_cpu_count and gprocess_memory_limit.
 */

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <sched.h>
#include <unistd.h>

#include "CpuCount.h"
#include "rdbutils.h"

namespace {

// The CPUs of the calling thread's affinity mask; 0 where it cannot be read
int64_t affinity_cpu_count()
{
#ifdef __linux__
    // sched_getaffinity fails with EINVAL when the mask is smaller than the kernel's, as cpu_set_t
    // (1024 CPUs) is on larger machines
    for (int ncpus = CPU_SETSIZE; ncpus <= (1 << 22); ncpus *= 2) {
        cpu_set_t *set = CPU_ALLOC(ncpus);
        if (!set)
            return 0;
        const size_t size = CPU_ALLOC_SIZE(ncpus);
        const int res = sched_getaffinity(0, size, set);
        const int err = errno;
        const int64_t n = res ? 0 : CPU_COUNT_S(size, set);
        CPU_FREE(set);
        if (!res || err != EINVAL)
            return n;
    }
#endif
    return 0;
}

// The lines of a file; none if it cannot be read
std::vector<std::string> read_lines(const std::string &path)
{
    std::vector<std::string> lines;
    std::ifstream f(path);
    std::string line;
    while (std::getline(f, line))
        lines.push_back(line);
    return lines;
}

std::vector<std::string> split(const std::string &s, char sep)
{
    std::vector<std::string> fields;
    std::string field;
    std::istringstream in(s);
    while (std::getline(in, field, sep))
        fields.push_back(field);
    if (!s.empty() && s.back() == sep)
        fields.push_back("");
    return fields;
}

bool has_token(const std::string &list, const char *token)
{
    for (const std::string &t : split(list, ','))
        if (t == token)
            return true;
    return false;
}

// A path of /proc/self/mountinfo with its octal escapes (\040 for a space, as getmntent(3) writes
// them) decoded
std::string unescape(const std::string &s)
{
    std::string out;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == '\\' && i + 3 < s.size() && s[i + 1] >= '0' && s[i + 1] <= '3' && s[i + 2] >= '0' && s[i + 2] <= '7' &&
            s[i + 3] >= '0' && s[i + 3] <= '7') {
            out += (char)((s[i + 1] - '0') * 64 + (s[i + 2] - '0') * 8 + (s[i + 3] - '0'));
            i += 3;
        } else
            out += s[i];
    }
    return out;
}

// A whole decimal number that fills the string; false for anything else
bool parse_int(const std::string &s, int64_t &v)
{
    if (s.empty())
        return false;
    char *end;
    errno = 0;
    long long x = strtoll(s.c_str(), &end, 10);
    if (errno || *end)
        return false;
    v = x;
    return true;
}

// The first word of a file
std::string first_word(const std::string &path)
{
    std::ifstream f(path);
    std::string word;
    f >> word;
    return word;
}

// quota over period in CPUs, rounded up; 0 for no limit
int64_t cpus_of(int64_t quota, int64_t period)
{
    if (quota <= 0 || period <= 0)
        return 0;
    return quota / period + (quota % period != 0);
}

// A function of a cgroup directory and whether it is v2's: the limit set in it, 0 for none
typedef int64_t (*DirLimit)(const std::string &dir, bool v2);

// The CPU limit set in one cgroup directory: cpu.max (v2) or cpu.cfs_quota_us and cpu.cfs_period_us
// (v1); 0 for none
int64_t dir_cpu_limit(const std::string &dir, bool v2)
{
    int64_t quota, period;
    if (v2) {
        std::ifstream f(dir + "/cpu.max");
        std::string q, p;
        if (!(f >> q >> p) || q == "max" || !parse_int(q, quota) || !parse_int(p, period))
            return 0;
    } else if (!parse_int(first_word(dir + "/cpu.cfs_quota_us"), quota) || !parse_int(first_word(dir + "/cpu.cfs_period_us"), period))
        return 0;
    return cpus_of(quota, period);
}

// The memory limit in bytes set in one cgroup directory: memory.max (v2) or memory.limit_in_bytes
// (v1); 0 for none ("max"). v1 writes no limit as the largest number of pages in 64 bits, more than
// any RAM. A limit of 0 bytes, which no process can run under, counts as 1.
int64_t dir_memory_limit(const std::string &dir, bool v2)
{
    int64_t limit;
    if (!parse_int(first_word(dir + (v2 ? "/memory.max" : "/memory.limit_in_bytes")), limit) || limit < 0)
        return 0;
    return std::max(limit, (int64_t)1);
}

// The lowest limit of the cgroup at path (as /proc/self/cgroup gives it) and of its ancestors, in
// the hierarchy mounted with the given root at mount_point: 0 for none, -1 when path is not under
// the mount's root
int64_t hierarchy_limit(const std::string &path, const std::string &root, const std::string &mount_point, bool v2, DirLimit dir_limit)
{
    std::string rel;
    if (root == "/")
        rel = path;
    else if (path == root || path.compare(0, root.size() + 1, root + "/") == 0)
        rel = path.substr(root.size());
    else
        return -1;
    if (!rel.empty() && rel[0] != '/')
        return -1;
    // a path outside the root of this process's cgroup namespace ("/../...") is not in the mount
    for (const std::string &part : split(rel, '/'))
        if (part == "..")
            return -1;
    while (!rel.empty() && rel.back() == '/')
        rel.pop_back();

    int64_t limit = 0;
    for (;;) {
        const int64_t l = dir_limit(mount_point + rel, v2);
        if (l > 0 && (!limit || l < limit))
            limit = l;
        if (rel.empty())
            break;
        rel.erase(rel.rfind('/'));
    }
    return limit;
}

// The lowest limit of the cgroup of the process and of its ancestors, of the given controller:
// see cgroup_cpu_limit
int64_t cgroup_limit(const std::string &proc_dir, const std::string &sys_root, const char *controller, DirLimit dir_limit)
{
    // hierarchy-ID:controller-list:cgroup-path (cgroups(7)): v1 lines name their controllers,
    // the v2 line is "0::path"
    std::string v1_path, v2_path;
    bool v1 = false, v2 = false;
    for (const std::string &line : read_lines(proc_dir + "/cgroup")) {
        const size_t c1 = line.find(':');
        const size_t c2 = c1 == std::string::npos ? c1 : line.find(':', c1 + 1);
        if (c2 == std::string::npos)
            continue;
        const std::string id = line.substr(0, c1), controllers = line.substr(c1 + 1, c2 - c1 - 1), path = line.substr(c2 + 1);
        if (id == "0" && controllers.empty()) {
            v2 = true;
            v2_path = path;
        } else if (has_token(controllers, controller)) {
            v1 = true;
            v1_path = path;
        }
    }
    // mountinfo (proc(5)): mount-ID parent-ID major:minor root mount-point options [optional
    // fields] - fstype source super-options
    int64_t limit = 0;
    for (const std::string &line : read_lines(proc_dir + "/mountinfo")) {
        if (!v1 && !v2)
            break;
        std::vector<std::string> f = split(line, ' ');
        size_t sep = 6;
        while (sep < f.size() && f[sep] != "-")
            ++sep;
        if (sep + 3 >= f.size())
            continue;
        const std::string &fstype = f[sep + 1];
        int64_t l;
        if (v2 && fstype == "cgroup2") {
            l = hierarchy_limit(v2_path, unescape(f[3]), sys_root + unescape(f[4]), true, dir_limit);
            v2 = l < 0;    // the first mount the cgroup is in
        } else if (v1 && fstype == "cgroup" && has_token(f[sep + 3], controller)) {
            l = hierarchy_limit(v1_path, unescape(f[3]), sys_root + unescape(f[4]), false, dir_limit);
            v1 = l < 0;
        } else
            continue;
        if (l > 0 && (!limit || l < limit))
            limit = l;
    }
    return limit;
}

} // namespace

int64_t cgroup_cpu_limit(const std::string &proc_dir, const std::string &sys_root)
{
    return cgroup_limit(proc_dir, sys_root, "cpu", dir_cpu_limit);
}

int64_t cgroup_memory_limit(const std::string &proc_dir, const std::string &sys_root)
{
    return cgroup_limit(proc_dir, sys_root, "memory", dir_memory_limit);
}

uint64_t physical_memory()
{
    const long pages = sysconf(_SC_PHYS_PAGES), page_size = sysconf(_SC_PAGE_SIZE);
    return pages > 0 && page_size > 0 ? (uint64_t)pages * (uint64_t)page_size : 0;
}

namespace {

// limit where it is lower than the RAM, else 0
uint64_t below_ram(int64_t limit)
{
    const uint64_t ram = physical_memory();
    return limit > 0 && (!ram || (uint64_t)limit < ram) ? (uint64_t)limit : 0;
}

} // namespace

uint64_t process_memory_limit()
{
    // stands in for the cgroup's limit in the tests
    if (const char *test_limit = getenv("MISHA_TEST_MEMORY_LIMIT"))
        return below_ram(strtoll(test_limit, NULL, 10));
#ifdef __linux__
    static const uint64_t limit = below_ram(cgroup_memory_limit("/proc/self", ""));
    return limit;
#else
    return 0;
#endif
}

namespace {

// The CPUs of the affinity mask (the CPUs online where it cannot be read), at most limit (0: none)
int cpu_count(int64_t limit)
{
    int64_t n = affinity_cpu_count();
    if (n < 1)
        n = sysconf(_SC_NPROCESSORS_ONLN);
    if (n < 1)
        n = 1;
    if (limit > 0)
        n = std::min(n, limit);
    return (int)std::min<int64_t>(n, INT_MAX);
}

} // namespace

int process_cpu_count()
{
#ifdef __linux__
    // reading /proc/self/mountinfo takes some 0.2 ms on a host with NFS mounts, so the limit is
    // read once; the mask, a system call, at each call
    static const int64_t limit = cgroup_cpu_limit("/proc/self", "");
    return cpu_count(limit);
#else
    return cpu_count(0);
#endif
}

int process_cpu_count(const std::string &proc_dir, const std::string &sys_root)
{
    return cpu_count(cgroup_cpu_limit(proc_dir, sys_root));
}

extern "C" {

// The CPUs this process may run on: process_cpu_count(). Tests give _proc_dir and _sys_root, the
// files the cgroup limit is read from (see cgroup_cpu_limit); NULL _proc_dir means this process.
SEXP gprocess_cpu_count(SEXP _proc_dir, SEXP _sys_root)
{
    try {
        const int n = Rf_isNull(_proc_dir) ? process_cpu_count() :
            process_cpu_count(CHAR(STRING_ELT(_proc_dir, 0)), CHAR(STRING_ELT(_sys_root, 0)));
        return Rf_ScalarInteger(n);
    } catch (const std::exception &e) {
        rdb::rerror("%s", e.what());
    }
    return R_NilValue;
}

// The memory limit in bytes this process runs under, 0 for none: process_memory_limit(). Tests give
// _proc_dir and _sys_root, as for gprocess_cpu_count.
SEXP gprocess_memory_limit(SEXP _proc_dir, SEXP _sys_root)
{
    try {
        const uint64_t limit = Rf_isNull(_proc_dir) ? process_memory_limit() :
            below_ram(cgroup_memory_limit(CHAR(STRING_ELT(_proc_dir, 0)), CHAR(STRING_ELT(_sys_root, 0))));
        return Rf_ScalarReal((double)limit);
    } catch (const std::exception &e) {
        rdb::rerror("%s", e.what());
    }
    return R_NilValue;
}

}
