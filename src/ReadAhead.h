/*
 * ReadAhead.h
 *
 * A scan reads the pages of a file when it reaches them: a page fault on a mapped dense track, a
 * read() of the sequence. When the file is not in the page cache, each such miss waits for the disk
 * or the file server, one after another, and on a network file system a buffer of scattered
 * intervals then waits about a round trip per interval and track. Before it reads a buffer, a scan
 * asks the kernel for the pages of the whole buffer (MADV_WILLNEED on a mapping,
 * POSIX_FADV_WILLNEED on an open file), so that their reads go out together. Only the pages the
 * buffer reads are asked for, and what is read does not change.
 *
 * A range that continues a range of the buffer before it in the same file, which itself continued
 * one of the buffer before that, is part of a scan along a chromosome and is left to the kernel's
 * own sequential read-ahead; one continuation alone (an interval cut between two buffers) is asked
 * for. A scan of a track together with shifted virtual tracks of it reads several such ranges a
 * buffer, each the continuation of its own. A range of a mapping that starts in its first PIECE
 * bytes, and the ranges that continue it, are left to the kernel too: when the first pages of a file
 * mapped for reading in order (MADV_SEQUENTIAL) were asked for before a scan from its start, the
 * kernel read the rest of the scan a window at a time, waiting for each, and the scan took 1.7 times
 * as long (Linux 4.18, NFS). A buffer asks for at most buffer_bytes(); what lies beyond is read as
 * before.
 *
 * PyMisha's src/ReadAhead.h, short of its environment variable, with the start of a mapping left to
 * the kernel and with all the ranges of the last buffer remembered.
 */

#ifndef READAHEAD_H_
#define READAHEAD_H_

#include <cstdint>
#include <vector>

namespace ReadAhead {

// Linux reads at most the file system's read-ahead window (read_ahead_kb, 128 KB on the NFS mounts
// measured) for one WILLNEED call, so a longer range is asked for in pieces of this size
constexpr uint64_t PIECE = 128 << 10;

// The most one buffer asks for: 64 MB unless set otherwise (tests)
uint64_t buffer_bytes();
void set_buffer_bytes(uint64_t bytes);

// Bytes [start, end) of a file or of a mapping
struct Range {
	uint64_t start;
	uint64_t end;
};

// What was asked for or skipped last in a file: the merged ranges of the last call, in order (empty:
// none yet), and whether each continued a range of the call before it
struct Last {
	struct Piece {
		Range range;
		bool  continued;
	};
	std::vector<Piece> pieces;
	std::vector<Piece> next;   // the pieces of the call being made
};

// Asks for the pages of ranges, of the mapping that starts at base (madvise) or, with base null, of
// the open file fd (posix_fadvise). The ranges are sorted and merged here (a gap of up to a page is
// asked for too). A range continues a range of the last call when it starts inside it or up to a page
// after its end; it is skipped when that one continued too. A range of a mapping that starts in its
// first PIECE bytes is skipped, and counts as a continuation. last is updated. All the ranges a
// buffer reads in a file go in one call. budget is lowered by the bytes asked for, and nothing more is
// asked once it is 0. Errors are ignored: it is a hint.
void ask(std::vector<Range> &ranges, const unsigned char *base, int fd, Last &last, uint64_t &budget);

// The number of calls made and of bytes asked for in this process; reset sets them to 0 after
// reading them (tests)
void stats(uint64_t &calls, uint64_t &bytes, bool reset);

}  // namespace ReadAhead

#endif /* READAHEAD_H_ */
