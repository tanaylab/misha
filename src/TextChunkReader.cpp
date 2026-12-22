#include <errno.h>
#include <sys/stat.h>
#include <sys/types.h>

#include <algorithm>
#include <cstring>

#include "Bgzf.h"
#include "TextChunkReader.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

namespace {

const size_t READ_SIZE = 1 << 20;        // bytes read (or inflated) at a time
const size_t CBUF_SIZE = 1 << 21;        // compressed bytes held: much more than a block and the next header

inline uint32_t le32(const unsigned char *p)
{
	return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

} // namespace

TextChunkReader::Compression TextChunkReader::compression(const string &filename)
{
	FILE *fp = fopen(filename.c_str(), "rb");
	if (!fp)
		verror("Failed to open file %s: %s", filename.c_str(), strerror(errno));

	unsigned char header[512];
	size_t n = fread(header, 1, sizeof(header), fp);
	fclose(fp);

	if (n < 2 || header[0] != 0x1f || header[1] != 0x8b)
		return PLAIN;
	return bgzf_block_size(header, n) > 0 ? BGZF : GZIP;
}

void TextChunkReader::open(const string &filename, Compression compression, int64_t begin, int64_t end)
{
	close();
	m_filename = filename;
	m_compression = compression;
	m_begin = begin;
	m_end = end;
	m_first = begin == 0 || compression == GZIP;
	m_started = m_eof = m_done = false;
	m_off = 0;
	m_pos = m_scan = m_len = 0;

	if (compression == GZIP) {
		m_gz = gzopen(filename.c_str(), "rb");
		if (!m_gz)
			verror("Failed to open file %s: %s", filename.c_str(), strerror(errno));
		gzbuffer(m_gz, READ_SIZE);
		m_own = UINT64_MAX;
		m_own_known = true;
		return;
	}

	m_fp = fopen(filename.c_str(), "rb");
	if (!m_fp)
		verror("Failed to open file %s: %s", filename.c_str(), strerror(errno));

	struct stat st;
	if (fstat(fileno(m_fp), &st))
		verror("Failed to read file %s: %s", filename.c_str(), strerror(errno));
	m_file_size = st.st_size;
	m_begin = min(max(begin, (int64_t)0), m_file_size);
	m_end = min(max(end, m_begin), m_file_size);

	if (compression == PLAIN) {
		if (fseeko(m_fp, (off_t)m_begin, SEEK_SET))
			verror("Failed to read file %s: %s", filename.c_str(), strerror(errno));
		m_own = m_end - m_begin;
		m_own_known = true;
		return;
	}

	// BGZF
	if (m_begin == 0) {
		unsigned char tail[sizeof(BGZF_EOF)];

		if (m_file_size < (int64_t)sizeof(BGZF_EOF) || fseeko(m_fp, (off_t)(m_file_size - sizeof(BGZF_EOF)), SEEK_SET) ||
		    fread(tail, 1, sizeof(tail), m_fp) != sizeof(tail) || memcmp(tail, BGZF_EOF, sizeof(tail)))
			verror("File %s is truncated or corrupt: it does not end with the BGZF end-of-file block", filename.c_str());
	}

	memset(&m_zs, 0, sizeof(m_zs));
	if (inflateInit2(&m_zs, -15) != Z_OK)
		verror("Failed to read file %s: zlib initialization failed", filename.c_str());
	m_zs_init = true;
	if (!m_cbuf)
		m_cbuf.reset(new unsigned char[CBUF_SIZE]);
	m_cpos = m_clen = 0;
	m_own = 0;
	m_own_known = false;

	if (fseeko(m_fp, (off_t)m_begin, SEEK_SET))
		verror("Failed to read file %s: %s", filename.c_str(), strerror(errno));
	m_cbuf_offset = m_begin;
	if (m_begin)
		find_first_block();
}

void TextChunkReader::close()
{
	if (m_fp) {
		fclose(m_fp);
		m_fp = nullptr;
	}
	if (m_gz) {
		gzclose(m_gz);
		m_gz = nullptr;
	}
	if (m_zs_init) {
		inflateEnd(&m_zs);
		m_zs_init = false;
	}
}

int64_t TextChunkReader::read_offset() const
{
	if (m_compression == PLAIN)
		return m_begin + (int64_t)(m_off + m_pos);
	if (m_compression == BGZF)
		return m_cbuf_offset + (int64_t)m_cpos;
	return m_file_size;
}

bool TextChunkReader::read_compressed()
{
	if (m_cpos) {
		memmove(m_cbuf.get(), m_cbuf.get() + m_cpos, m_clen - m_cpos);
		m_clen -= m_cpos;
		m_cbuf_offset += m_cpos;
		m_cpos = 0;
	}

	size_t added = 0;

	while (m_clen < CBUF_SIZE) {
		size_t n = fread(m_cbuf.get() + m_clen, 1, CBUF_SIZE - m_clen, m_fp);

		if (!n) {
			if (ferror(m_fp))
				verror("Failed to read file %s: %s", m_filename.c_str(), strerror(errno));
			break;
		}
		m_clen += n;
		added += n;
	}
	return added > 0;
}

int64_t TextChunkReader::inflate_to(const unsigned char *block, size_t size, unsigned char *dst)
{
	size_t xlen = block[10] | (block[11] << 8);
	uint32_t length = le32(block + size - 4);

	if (length > BGZF_MAX_BLOCK)
		return -1;

	inflateReset(&m_zs);
	m_zs.next_in = (Bytef *)(block + 12 + xlen);
	m_zs.avail_in = (uInt)(size - 12 - xlen - 8);
	m_zs.next_out = dst;
	m_zs.avail_out = length;

	unsigned char dummy;

	if (!length) {
		m_zs.next_out = &dummy;
		m_zs.avail_out = 0;
	}

	int ret = inflate(&m_zs, Z_FINISH);

	if (ret != Z_STREAM_END || m_zs.avail_out || m_zs.avail_in)
		return -1;
	if (crc32(crc32(0L, Z_NULL, 0), dst, length) != le32(block + size - 8))
		return -1;
	return length;
}

void TextChunkReader::find_first_block()
{
	unique_ptr<unsigned char[]> scratch(new unsigned char[BGZF_MAX_BLOCK]);

	read_compressed();

	// A block is at most BGZF_MAX_BLOCK bytes, so one starts within that many bytes of begin, unless the file
	// ends first
	for (size_t p = 0; p < m_clen; ++p) {
		if (p > BGZF_MAX_BLOCK)
			verror("File %s is corrupt: no BGZF block starts at offset %lld or in the %zu bytes after it",
			       m_filename.c_str(), (long long)m_begin, BGZF_MAX_BLOCK);

		const unsigned char *q = (const unsigned char *)memchr(m_cbuf.get() + p, 0x1f, m_clen - p);

		if (!q)
			break;
		p = q - m_cbuf.get();

		int64_t size = bgzf_block_size(q, m_clen - p);

		if (size <= 0 || p + size > m_clen)
			continue;

		// followed by another block header or by the end of the file
		if (m_cbuf_offset + (int64_t)(p + size) != m_file_size && bgzf_block_size(q + size, m_clen - p - size) <= 0)
			continue;

		if (inflate_to(q, size, scratch.get()) < 0)
			continue;

		m_cpos = p;
		return;
	}

	// no block starts in the part or after it: the part holds nothing
	m_cpos = m_clen;
	m_eof = true;
	m_own_known = true;
}

bool TextChunkReader::inflate_block()
{
	int64_t size;

	while (1) {
		size = bgzf_block_size(m_cbuf.get() + m_cpos, m_clen - m_cpos);
		if (size < 0)
			verror("File %s is corrupt: no valid BGZF block at offset %lld", m_filename.c_str(),
			       (long long)(m_cbuf_offset + m_cpos));
		if (size && m_cpos + size <= m_clen)
			break;
		if (!read_compressed()) {
			if (m_clen == m_cpos)
				return false;
			verror("File %s is truncated or corrupt: its last BGZF block is incomplete", m_filename.c_str());
		}
	}

	int64_t block_offset = m_cbuf_offset + m_cpos;

	reserve(BGZF_MAX_BLOCK);

	int64_t length = inflate_to(m_cbuf.get() + m_cpos, size, (unsigned char *)m_buf.get() + m_len);

	if (length < 0)
		verror("File %s is corrupt: the BGZF block at offset %lld does not inflate to the length and CRC32 it declares",
		       m_filename.c_str(), (long long)block_offset);

	m_len += length;
	m_cpos += size;

	if (!m_own_known) {
		if (block_offset < m_end)
			m_own += length;
		else
			m_own_known = true;
	}
	return true;
}

void TextChunkReader::reserve(size_t n)
{
	if (m_cap < m_len + n) {
		size_t cap = max(m_len + n, 2 * m_cap);
		unique_ptr<char[]> buf(new char[cap]);

		if (m_len)
			memcpy(buf.get(), m_buf.get(), m_len);
		m_buf = std::move(buf);
		m_cap = cap;
	}
}

bool TextChunkReader::fill()
{
	if (m_eof)
		return false;

	if (m_compression == PLAIN) {
		reserve(READ_SIZE);

		size_t n = fread(m_buf.get() + m_len, 1, READ_SIZE, m_fp);

		if (!n) {
			if (ferror(m_fp))
				verror("Failed to read file %s: %s", m_filename.c_str(), strerror(errno));
			m_eof = true;
			return false;
		}
		m_len += n;
		return true;
	}

	if (m_compression == GZIP) {
		reserve(READ_SIZE);

		int n = gzread(m_gz, m_buf.get() + m_len, READ_SIZE);
		int err = Z_OK;
		const char *msg = gzerror(m_gz, &err);

		if (n < 0 || (err != Z_OK && err != Z_STREAM_END))
			verror("File %s is truncated or corrupt: %s", m_filename.c_str(), msg);
		if (!n) {
			m_eof = true;
			return false;
		}
		m_len += n;
		return true;
	}

	size_t added = 0;

	while (added < READ_SIZE) {
		size_t len = m_len;

		if (!inflate_block()) {
			m_eof = true;
			m_own_known = true;
			break;
		}
		added += m_len - len;
	}
	return added > 0;
}

bool TextChunkReader::find_newline(size_t &nl)
{
	while (1) {
		const char *p = m_scan < m_len ? (const char *)memchr(m_buf.get() + m_scan, '\n', m_len - m_scan) : nullptr;

		if (p) {
			nl = p - m_buf.get();
			return true;
		}
		m_scan = m_len;

		// keep the bytes not returned yet at the front of the buffer
		if (m_pos) {
			memmove(m_buf.get(), m_buf.get() + m_pos, m_len - m_pos);
			m_off += m_pos;
			m_len -= m_pos;
			m_scan -= m_pos;
			m_pos = 0;
		}

		if (!fill())
			return false;
	}
}

bool TextChunkReader::next(const char *&line, size_t &len)
{
	if (m_done)
		return false;

	size_t nl;

	if (!m_started) {
		m_started = true;

		// the bytes up to the first newline end a line that an earlier part reads
		if (!m_first) {
			if (!find_newline(nl)) {
				m_done = true;
				return false;
			}
			m_pos = m_scan = nl + 1;
		}
	}

	uint64_t start = m_off + m_pos;

	if (start || !m_first) {
		while (!m_own_known && start > m_own && fill())
			;
		if (start > m_own) {
			m_done = true;
			return false;
		}
	}

	bool found = find_newline(nl);

	if (!found) {
		if (m_pos == m_len) {
			m_done = true;
			return false;
		}
		nl = m_len;   // the last line of the file has no newline
	}

	line = m_buf.get() + m_pos;
	len = nl - m_pos;
	if (len && line[len - 1] == '\r')
		--len;
	m_pos = m_scan = found ? nl + 1 : nl;
	return true;
}
