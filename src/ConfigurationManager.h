#ifndef CONFIGURATIONMANAGER_H_
#define CONFIGURATIONMANAGER_H_

#include <cstdint>
#include <R.h>
#include <Rinternals.h>

// Undefine R macros that conflict with C++ standard library
#ifdef length
#undef length
#endif
#ifdef error
#undef error
#endif
#ifdef warning
#undef warning
#endif

namespace rdb {
	enum MultitaskingMode : int;
}

class ConfigurationManager {
public:
	ConfigurationManager(SEXP envir) { (void)envir; }

	// Returns true if multitasking is switched on
	bool get_multitasking() const;

	// Returns absolute maximal number of concurrently opened processes for parallel computation
	uint64_t get_max_processes() const;

	// Returns the maximal number of concurrently opened processes per core for parallel computation
	uint64_t get_max_processes2core() const;

	// Returns minimal scope range per process for parallel computation
	uint64_t get_min_scope4process() const;

	// Returns minimal sequence workload per process for parallel computation (for gseq.pwm, gseq.kmer)
	uint64_t get_min_seqs_work4process() const;

	// Returns the upper limit for data size
	uint64_t get_max_data_size() const;

	// Returns the upper limit for memory usage
	uint64_t get_max_mem_usage() const;

	// Returns the threshold for creating a big intervals set
	uint64_t get_big_intervals_size() const;

	// Returns the size of the buffer used to store highest/lowest values for high-precision computation of quantiles
	uint64_t get_quantile_edge_data_size() const;

	// Returns multiplier for inflating multitask max_records estimates
	double get_multitask_max_records_factor() const;

	// Returns the chunk size of 2D track
	uint64_t get_track_chunk_size() const;

	// Returns the number of chunks of 2D track
	uint64_t get_track_num_chunks() const;

	// Selects the appropriate multitasking mode based on estimated result size
	// is_deterministic: true if result size can be known precisely before running
	// estimated_size: estimated number of result records (intervals, values, etc.)
	rdb::MultitaskingMode select_multitasking_mode(bool is_deterministic, uint64_t estimated_size) const;

	// Verifies that the data size, a number of records, does not exceed the maximum allowed.
	// If check_all_kids == true then the limit is checked cumulatively for all child processes.
	// suggestion: a line the error message lists first among the suggestions, or NULL; unit: what
	// the message calls the records.
	void verify_max_data_size(uint64_t data_size, const char *data_name = "Result", bool check_all_kids = true,
							  const char *suggestion = NULL, const char *unit = "records") const;

	// Under a memory limit of the job or the container (process_memory_limit()), the bytes this call
	// may add to what the session holds, so that the kernel does not kill the session: gmax.mem.usage
	// (80% of the limit by default) less the private memory of the process, at least
	// MIN_MEMORY_BUDGET. 0 for no check: no such limit, or gmax.mem.usage sets none. Read when
	// it is first asked for and by set_record_bytes(). Forked kids have their parent's.
	uint64_t memory_budget() const;

	// Declares what a record of the result of func (the R function, for the error) takes in memory at
	// the peak of the call: the vectors it is collected in while they grow, the kids' copies, the
	// shared memory and the R objects made of them together, as measured in a job (the figure stands
	// where this is called). From here on verify_max_data_size() and wait_for_kids() check the
	// records against memory_budget() too. unit: what the error calls the records. collected_bytes:
	// what a record takes while the records are collected; what the call holds beyond that (tracks and
	// intervals it loaded) is read every VERIFY_HELD_RECORDS records and counted with them.
	void set_record_bytes(const char *func, uint64_t record_bytes, const char *unit = "rows", uint64_t collected_bytes = 0) const;

	// Names the R function for the errors before set_record_bytes() is called
	void set_record_func(const char *func) const { m_record_func = func; }

	// The error of set_record_bytes() for num_records records: called where their number is known
	// before the work is done
	void verify_memory(uint64_t num_records) const { if (num_records > m_max_records) memory_error(num_records); }

	// verify_memory() for the records collected so far, with what the call holds besides them; a part
	// of verify_max_data_size()
	void verify_collected(uint64_t num_records) const {
		if (m_max_records != ~(uint64_t)0) {
			verify_memory(num_records);
			// (num_records starts again from 0 where the records are saved by chromosome)
			if (num_records - m_held_verified_at >= VERIFY_HELD_RECORDS) {
				m_held_verified_at = num_records;
				verify_held(num_records);
			}
		}
	}

	// set_record_bytes() and verify_memory() with what the session holds now, not at the start of the call.
	// func: NULL for the function that set_record_bytes() named.
	void verify_memory_now(const char *func, uint64_t num_records, uint64_t record_bytes, const char *unit) const;

	// The records of set_record_bytes() that fit in the budget; the largest uint64_t for no check
	uint64_t max_memory_records() const { return m_max_records; }

	// The most values of value_bytes bytes a function that samples beyond a limit keeps:
	// get_max_data_size(), or as many as memory_budget() holds in num_processes processes, where that
	// is fewer. other_bytes: what else the call takes of the budget
	uint64_t max_sample_size(uint64_t value_bytes, uint64_t num_processes = 1, uint64_t other_bytes = 0) const;

	// max_sample_size() of the values of one window of a virtual track's quantile, which each process
	// holds as floats in a vector that grows
	uint64_t max_window_sample() const { return memory_budget() ? max_sample_size(2 * sizeof(float), get_multitasking() ? get_max_processes() : 1) : get_max_data_size(); }

	// verify_memory() for the records of all the kids together, and what they hold besides
	void verify_kids_memory() const;

	// Called in a kid once it is forked
	void start_kid() const;

private:
	// Mutable cache for lazy-loaded configuration values
	mutable int                   m_multitasking{-1};
	mutable uint64_t              m_max_data_size{0};
	mutable uint64_t              m_max_mem_usage{0};
	mutable uint64_t              m_big_intervals_size{0};
	mutable uint64_t              m_max_processes{0};
	mutable uint64_t              m_max_processes2core{0};
	mutable uint64_t              m_min_scope4process{0};
	mutable uint64_t              m_min_seqs_work4process{0};
	mutable uint64_t              m_quantile_edge_data_size{0};
	mutable double                m_multitask_max_records_factor{0.0};
	mutable uint64_t              m_track_chunk_size{0};
	mutable uint64_t              m_track_num_chunks{0};
	// memory_budget(), and what set_record_bytes() set
	mutable bool                  m_memory_budget_read{false};
	mutable uint64_t              m_memory_budget{0};
	mutable uint64_t              m_memory_held{0};
	mutable uint64_t              m_max_records{~(uint64_t)0};
	mutable uint64_t              m_record_bytes{0};
	mutable const char           *m_record_func{""};
	mutable const char           *m_record_unit{"rows"};
	mutable uint64_t              m_collected_bytes{0};
	mutable uint64_t              m_held_verified_at{0};
	mutable uint64_t              m_kid_held{0};             // a kid's private memory when it was forked
	static const uint64_t         VERIFY_HELD_RECORDS = 65536;

	void read_memory_budget() const;
	void verify_held(uint64_t num_records) const;

	[[noreturn]] void memory_error(uint64_t num_records) const;

	// Helper function to update cumulative data size for child processes
	void update_res_data_size(uint64_t data_size) const;
};

#endif /* CONFIGURATIONMANAGER_H_ */
