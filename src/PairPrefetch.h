/*
 * PairPrefetch.h
 *
 * Reads the data of a chromosome pair of a 2D track into the page cache ahead of a walk of its quad
 * tree. The walk reads the pair in buffer-sized pieces in the order of the tree, about 1.5 times its
 * size; on a network file system that is several times slower than this read followed by the walk
 * from the cache.
 */

#ifndef PAIRPREFETCH_H_
#define PAIRPREFETCH_H_

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <fcntl.h>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "rdbutils.h"
#include "TrackIndex2D.h"
#include "WorkerThreads.h"

// Reads bytes [offset, offset + length) of a file, in reads of 16 MB by nthreads threads. Errors are
// ignored: it is only a hint, the walk reads the file anyway.
inline void prefetch_file(const std::string &path, uint64_t offset, uint64_t length, unsigned nthreads)
{
	const uint64_t READ = 16 << 20;
	int fd = open(path.c_str(), O_RDONLY);
	if (fd < 0)
		return;
	// the threads read a round of 16 reads each, and then the calling thread looks for an interrupt
	const uint64_t round = 16 * READ * nthreads;
	try {
		for (uint64_t start = 0; start < length; start += round) {
			const uint64_t end = std::min(length, start + round);
			std::atomic<uint64_t> next(start);
			run_in_threads((unsigned)std::min<uint64_t>(nthreads, (end - start + READ - 1) / READ), [&]() {
				std::vector<char> buf(std::min<uint64_t>(READ, 1 << 20));
				for (uint64_t from; (from = next.fetch_add(READ)) < end; ) {
					const uint64_t to = std::min(end, from + READ);
					while (from < to) {
						const ssize_t n = pread(fd, buf.data(), std::min<uint64_t>(buf.size(), to - from), offset + from);
						if (n <= 0)
							return;
						from += n;
					}
				}
			});
			rdb::check_interrupt();
		}
	} catch (...) {
		close(fd);
		throw;
	}
	close(fd);
}

// The data of the pair (chromid1, chromid2) of the track at trackpath: its part of track.dat for an
// indexed track, the file filename otherwise
inline void prefetch_pair(const std::string &trackpath, const std::string &filename, bool indexed, int chromid1, int chromid2,
						  unsigned nthreads)
{
	if (indexed) {
		auto idx = TrackIndex2D::get_track_index_2d(trackpath);
		const Track2DPairEntry *e = idx ? idx->get_entry(chromid1, chromid2) : NULL;
		if (e)
			prefetch_file(trackpath + "/track.dat", e->offset, e->length, nthreads);
	} else {
		struct stat st;
		if (!stat(filename.c_str(), &st))
			prefetch_file(filename, 0, st.st_size, nthreads);
	}
}

#endif /* PAIRPREFETCH_H_ */
