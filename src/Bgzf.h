#ifndef BGZF_H_
#define BGZF_H_

#include <cstddef>
#include <cstdint>

//----------------------------------------------------------------------------
// BGZF, the blocked gzip of BAM and bgzip (SAM/BAM specification, section 4.1): a series of gzip
// members, each holding at most 64 KB of data and declaring its own size in a "BC" extra subfield.
// Shared by BamReader and TextChunkReader.

// The BGZF end-of-file block: an empty block that every BGZF writer appends (section 4.1.2)
const unsigned char BGZF_EOF[28] = {
	0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
	0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00
};

const size_t BGZF_MAX_BLOCK = 65536;  // the largest block, compressed or inflated

// Size of the BGZF block at p, of which avail bytes are at hand: 0 if more bytes are needed to tell,
// -1 if p is not a BGZF block header (the gzip magic, deflate, FEXTRA, and a BC subfield), or if
// the size it declares cannot hold the header and the trailer
inline int64_t bgzf_block_size(const unsigned char *p, size_t avail)
{
	auto le16 = [](const unsigned char *q) { return (size_t)(q[0] | (q[1] << 8)); };

	if (avail < 12)
		return avail >= 4 && (p[0] != 0x1f || p[1] != 0x8b || p[2] != 8 || !(p[3] & 4)) ? -1 : 0;
	if (p[0] != 0x1f || p[1] != 0x8b || p[2] != 8 || !(p[3] & 4))
		return -1;
	size_t xlen = le16(p + 10);
	if (avail < 12 + xlen)
		return 0;
	for (size_t i = 12; i + 4 <= 12 + xlen; ) {
		size_t slen = le16(p + i + 2);
		if (p[i] == 66 && p[i + 1] == 67 && slen == 2 && i + 6 <= 12 + xlen) {
			size_t size = le16(p + i + 4) + 1;
			return size >= 12 + xlen + 8 ? (int64_t)size : -1;
		}
		i += 4 + slen;
	}
	return -1;
}

#endif /* BGZF_H_ */
