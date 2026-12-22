#include <algorithm>
#include <atomic>
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

#include "ReadAhead.h"

namespace ReadAhead {

namespace {

constexpr uint64_t DEFAULT_BUFFER_BYTES = 64 << 20;

std::atomic<uint64_t> s_calls{0};
std::atomic<uint64_t> s_bytes{0};
std::atomic<uint64_t> s_buffer_bytes{DEFAULT_BUFFER_BYTES};

uint64_t page_size()
{
	static const uint64_t page = (uint64_t)sysconf(_SC_PAGESIZE);
	return page;
}

}  // namespace

uint64_t buffer_bytes()
{
	return s_buffer_bytes.load(std::memory_order_relaxed);
}

void set_buffer_bytes(uint64_t bytes)
{
	s_buffer_bytes.store(bytes ? bytes : DEFAULT_BUFFER_BYTES, std::memory_order_relaxed);
}

void ask(std::vector<Range> &ranges, const unsigned char *base, int fd, Last &last, uint64_t &budget)
{
#ifndef POSIX_FADV_WILLNEED
	if (!base)
		return;   // no such hint for an open file on this system
#endif
	if (ranges.empty())
		return;

	const uint64_t page = page_size();
	for (Range &r : ranges)
		r.start -= r.start % page;   // madvise takes a page-aligned address; a mapping starts on a page
	auto by_start = [](const Range &a, const Range &b) { return a.start < b.start; };
	if (!std::is_sorted(ranges.begin(), ranges.end(), by_start))
		std::sort(ranges.begin(), ranges.end(), by_start);
	size_t n = 0;
	for (size_t i = 1; i < ranges.size(); ++i) {
		if (ranges[i].start <= ranges[n].end + page)
			ranges[n].end = std::max(ranges[n].end, ranges[i].end);
		else
			ranges[++n] = ranges[i];
	}
	ranges.resize(n + 1);

	// the ranges of either call are in order and more than a page apart, so that a range continues at
	// most one of the last call's: the first that does not end more than a page before it
	size_t iprev = 0;
	last.next.clear();
	for (const Range &r : ranges) {
		while (iprev < last.pieces.size() && last.pieces[iprev].range.end + page < r.start)
			++iprev;
		const bool continues = iprev < last.pieces.size() && last.pieces[iprev].range.start <= r.start;
		// the start of a mapping is the kernel's (ReadAhead.h)
		const bool file_start = base && r.start < PIECE;
		const bool sequential = (continues && last.pieces[iprev].continued) || file_start;
		last.next.push_back({r, continues || file_start});
		if (sequential)
			continue;
		for (uint64_t a = r.start; a < r.end && budget; ) {
			const uint64_t len = std::min(std::min(r.end - a, PIECE), budget);
			if (base)
				madvise((void *)(base + a), len, MADV_WILLNEED);
#ifdef POSIX_FADV_WILLNEED
			else
				posix_fadvise(fd, (off_t)a, (off_t)len, POSIX_FADV_WILLNEED);
#else
			(void)fd;
#endif
			s_calls.fetch_add(1, std::memory_order_relaxed);
			s_bytes.fetch_add(len, std::memory_order_relaxed);
			budget -= len;
			a += len;
		}
	}
	last.pieces.swap(last.next);
}

void stats(uint64_t &calls, uint64_t &bytes, bool reset)
{
	calls = reset ? s_calls.exchange(0) : s_calls.load();
	bytes = reset ? s_bytes.exchange(0) : s_bytes.load();
}

}  // namespace ReadAhead
