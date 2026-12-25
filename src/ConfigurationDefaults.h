/*
 * ConfigurationDefaults.h
 *
 * Centralized configuration defaults for the misha package.
 * This file defines the single source of truth for all default configuration values
 * used by the C++ layer.
 *
 * NOTE: If you modify a default here, ensure the corresponding value in
 * R/config-defaults.R is also updated to maintain consistency between R and C++.
 */

#ifndef CONFIGURATIONDEFAULTS_H_
#define CONFIGURATIONDEFAULTS_H_

#include <cstdint>
#include <limits>

namespace misha {
namespace config {

// ============================================================================
// Default values (must match R/config-defaults.R)
// ============================================================================

// Threshold for converting interval sets to disk-based "big" format (1 million)
constexpr uint64_t DEFAULT_BIG_INTERVALS_SIZE = 1000000;

// Max memory for child processes (in KB = 10 GB)
constexpr uint64_t DEFAULT_MAX_MEM_USAGE_KB = 10000000;

// Evaluation buffer size for vectorized R expression evaluation
constexpr uint64_t DEFAULT_BUF_SIZE = 1000;

// Multiplier for inflating max_records estimates when preallocating shared memory
constexpr double DEFAULT_MULTITASK_MAX_RECORDS_FACTOR = 64.0;

// Min genomic scope per parallel process (base pairs)
constexpr uint64_t DEFAULT_MIN_SCOPE4PROCESS = 10000;

// Min sequence workload per parallel process of gseq.pwm, in bases x PSSM rows x strands (four
// times that in "lse" mode): the scoring that takes as long as starting a process and collecting
// its results, about 3.5 ms. See C_gseq_pwm_multitask for the number of processes it gives.
constexpr uint64_t DEFAULT_MIN_SEQS_WORK4PROCESS = 6500000;

// Buffer size for high-precision quantile edge values
constexpr uint64_t DEFAULT_QUANTILE_EDGE_DATA_SIZE = 100000;

// Chunk size for 2D tracks (base pairs)
constexpr uint64_t DEFAULT_TRACK_CHUNK_SIZE = 100000;

// Maximal number of chunks of an open 2D track kept in memory (0 = unlimited)
constexpr uint64_t DEFAULT_TRACK_NUM_CHUNKS = 1000;

// Max concurrent processes (absolute limit)
constexpr uint64_t DEFAULT_MAX_PROCESSES = 64;

// Max processes per CPU core
constexpr uint64_t DEFAULT_MAX_PROCESSES2CORE = 4;

// ============================================================================
// Thresholds and multipliers (with documented rationale)
// ============================================================================

/*
 * Minimum records per process before multitasking overhead exceeds benefit.
 *
 * Rationale:
 * - Fork overhead is approximately ~1ms per child process
 * - Processing 1000 records takes approximately ~10ms
 * - This gives ~10% overhead, which is an acceptable tradeoff for parallelism
 *
 * Empirical validation: Testing with 89 processes was slower at 20K total records,
 * confirming that the dynamic threshold (max_processes * MIN_RECORDS_PER_PROCESS)
 * effectively prevents unnecessary parallelization overhead.
 */
constexpr uint64_t MIN_RECORDS_PER_PROCESS = 1000;

/*
 * Sentinel value for "unlimited" or "unknown" size.
 * Used when:
 * - An R option is not set (defaults to unlimited)
 * - Size estimation cannot determine a valid estimate
 */
constexpr uint64_t UNLIMITED = std::numeric_limits<uint64_t>::max();

// What gmax.data.size means by "no limit" (Inf, a value of 2^53 or more, or the option unset).
// The limit is multiplied by record and element sizes to size buffers and the multitasking shared
// memory; UINT64_MAX overflowed there (multitasked gquantiles crashed its kids), 2^53 cannot.
constexpr uint64_t MAX_DATA_SIZE_NO_LIMIT = (uint64_t)1 << 53;

// The smallest arena get_ram_shm_size() returns, whatever gmax.mem.usage is: a smaller one left
// no room for even one value of a kid's quantile sample.
constexpr uint64_t MIN_RAM_SHM_SIZE = (uint64_t)16 << 20;

// The least ConfigurationManager::memory_budget(): a session that holds more than gmax.mem.usage
// still makes small calls
constexpr uint64_t MIN_MEMORY_BUDGET = (uint64_t)16 << 20;

}  // namespace config
}  // namespace misha

#endif /* CONFIGURATIONDEFAULTS_H_ */
