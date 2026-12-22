#ifndef TEXTCHUNKREADER_H_
#define TEXTCHUNKREADER_H_

#include <cstdint>
#include <cstdio>
#include <memory>
#include <string>

#include <zlib.h>

//----------------------------------------------------------------------------
// TextChunkReader reads the lines of a part of a text file that is plain, gzipped, or bgzipped (BGZF, the
// blocked gzip of bgzip: see Bgzf.h). A plain or a bgzipped file can be cut at any byte offsets into
// consecutive parts that are read independently, by different processes, and each line of the file is read
// by exactly one part: the part that holds the newline before the line, or, for the first line, the part
// that starts at offset 0. A part reads past its end as far as its last line goes.
//
// The part [begin, end) of a plain file holds its bytes from begin to end. The part [begin, end) of a
// bgzipped file holds the blocks that start in [begin, end), so that it can be read without inflating what
// lies before it. It finds its first block by looking for a block header at begin and after it, and takes a
// candidate only if the block inflates to the length and CRC32 that its trailer declares and is followed by
// another block header or by the end of the file. Every block read is checked the same way, a block cut
// short by the end of the file is an error, and so is a bgzipped file that does not end with the BGZF
// end-of-file block (checked by the part that starts the file). A gzipped file that is not bgzipped cannot
// be cut: it is read whole, and zlib checks it.
//
// Errors are raised by verror().

class TextChunkReader {
public:
	enum Compression { PLAIN, GZIP, BGZF };

	TextChunkReader() {}
	~TextChunkReader() { close(); }

	TextChunkReader(const TextChunkReader &) = delete;
	TextChunkReader &operator=(const TextChunkReader &) = delete;

	// The compression of a file, from its first bytes
	static Compression compression(const std::string &filename);

	// Opens the part [begin, end) of a file; a gzipped file that is not bgzipped is read whole, whatever
	// begin and end are
	void open(const std::string &filename, Compression compression, int64_t begin, int64_t end);
	void close();

	// The next line of the part, without its newline and a carriage return before it; line stays valid until
	// the next call. Empty lines are returned too. Returns false past the last line of the part.
	bool next(const char *&line, size_t &len);

	// An offset in the file before which lie all the bytes of the lines returned so far
	int64_t read_offset() const;

private:
	std::string                m_filename;
	Compression                m_compression{PLAIN};
	FILE                      *m_fp{nullptr};
	gzFile                     m_gz{nullptr};
	z_stream                   m_zs;
	bool                       m_zs_init{false};
	int64_t                    m_begin{0};
	int64_t                    m_end{0};
	int64_t                    m_file_size{0};
	bool                       m_first{true};    // the part starts the file
	bool                       m_started{false};
	bool                       m_eof{false};     // no data is left to read
	bool                       m_done{false};    // no line of the part is left

	// The data of the part (the inflated bytes of a compressed file), from the first byte of the part on.
	// Positions in it are counted from 0. A line that starts at position s belongs to the part if
	// 0 < s <= m_own, or if s == 0 and the part starts the file.
	std::unique_ptr<char[]>    m_buf;
	size_t                     m_cap{0};         // the size of m_buf
	uint64_t                   m_off{0};         // the position of m_buf[0]
	size_t                     m_pos{0};         // the first byte not returned yet
	size_t                     m_scan{0};        // where the search for the next newline goes on
	size_t                     m_len{0};         // bytes in m_buf
	uint64_t                   m_own{0};         // the data of the part up to this position belong to it
	bool                       m_own_known{false}; // m_own is final

	// BGZF: compressed bytes read and not inflated yet
	std::unique_ptr<unsigned char[]> m_cbuf;
	size_t                     m_cpos{0};
	size_t                     m_clen{0};
	int64_t                    m_cbuf_offset{0}; // the offset in the file of m_cbuf[0]

	void reserve(size_t n);
	// Appends more data to m_buf. Returns false if there is none left.
	bool fill();
	// Finds the next newline from m_scan on, reading more data as needed (which may move m_buf). Returns
	// false if the data ends first.
	bool find_newline(size_t &nl);
	// BGZF: reads more compressed bytes into m_cbuf. Returns false at the end of the file.
	bool read_compressed();
	// BGZF: inflates the next block onto the end of m_buf. Returns false at the end of the file.
	bool inflate_block();
	// BGZF: inflates the block of size bytes at block into dst, which has room for BGZF_MAX_BLOCK bytes.
	// Returns the inflated length, or -1 if the block does not inflate to the length and CRC32 its trailer
	// declares.
	int64_t inflate_to(const unsigned char *block, size_t size, unsigned char *dst);
	// BGZF: positions m_cpos at the first block that starts at m_begin or after it
	void find_first_block();
};

#endif /* TEXTCHUNKREADER_H_ */
