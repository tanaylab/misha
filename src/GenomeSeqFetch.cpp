#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <errno.h>
#include <sys/stat.h>

#include "port.h"

#include "GenomeSeqFetch.h"
#include "GenomeIndex.h"

// Scattered short intervals, the usual case, are read through m_bfile's buffer, which a miss fills
// (a request at least as large goes straight to the file), so its size is what each such interval
// costs to read. A read that starts inside the previous read, or right at its end, and runs past it
// (bins or tiles scanned in order) fills a larger read-ahead instead, which also asks the kernel
// for sequential read-ahead: a small buffer alone would make a scan of short bins issue a read per
// buffer, a round trip each when the file is not in the page cache.
static const unsigned SEQ_BUFFER_SIZE = 4096;
static const int64_t  SEQ_READAHEAD_SIZE = 131072;

GenomeSeqFetch::GenomeSeqFetch()
    : m_cur_chromid(-1), m_bfile(SEQ_BUFFER_SIZE), m_cache_valid(false), m_indexed_mode(false), m_index(nullptr), m_fasta_mode(false)
{
    reset_readahead();
}

GenomeSeqFetch::~GenomeSeqFetch() {
    if (m_index) {
        delete m_index;
    }
}

void GenomeSeqFetch::reset_readahead()
{
    m_readahead_start = m_readahead_end = 0;
    m_prev_start = m_prev_end = -1;
}

uint64_t GenomeSeqFetch::read_file(int64_t offset, char *buf, uint64_t size)
{
    const int64_t end = offset + (int64_t)size;
    const bool sequential = offset > m_prev_start && offset <= m_prev_end && end > m_prev_end;

    m_prev_start = offset;
    m_prev_end = end;

    if (offset >= m_readahead_start && end <= m_readahead_end) {
        memcpy(buf, &m_readahead[offset - m_readahead_start], size);
        return size;
    }

    m_bfile.seek(offset, SEEK_SET);
    if (!sequential || size >= SEQ_BUFFER_SIZE)
        return m_bfile.read(buf, size);

    const uint64_t want = (uint64_t)std::max<int64_t>(std::min(SEQ_READAHEAD_SIZE, m_bfile.file_size() - offset), (int64_t)size);
    m_readahead.resize(SEQ_READAHEAD_SIZE);
    const uint64_t got = m_bfile.read(m_readahead.data(), want);
    m_readahead_start = offset;
    m_readahead_end = offset + (int64_t)got;
    const uint64_t n = std::min(size, got);
    memcpy(buf, m_readahead.data(), n);
    return n;
}

void GenomeSeqFetch::set_seqdir(const std::string &dir) {
    m_seqdir = dir;
    reset_readahead();

    // Indexed format: genome.idx and genome.seq both, as R (.is_per_chromosome_db,
    // gdb.convert_to_indexed) and rdb::is_db_indexed count it; a genome.idx left alone by an
    // interrupted conversion is not
    std::string idx_path = m_seqdir + "/genome.idx";
    std::string genome_seq_path = m_seqdir + "/genome.seq";
    struct stat st;

    m_cache_valid = false;
    m_cur_chromid = -1;
    if (m_bfile.opened())
        m_bfile.close();

    // Drop any index from a previous set_seqdir() call so repeated calls on
    // the same object don't leak the earlier GenomeIndex.
    delete m_index;
    m_index = nullptr;

    // FASTA genome: the private root that gsetroot() makes for a FASTA file, marked by
    // seq/fasta_genome, reads seq/genome.fa through its .fai. A database that merely has a
    // genome.fa in seq/ reads its own sequence files.
    m_fasta_mode = false;
    m_fai.clear();
    std::string fa_path = m_seqdir + "/genome.fa";
    if (stat((m_seqdir + "/fasta_genome").c_str(), &st) == 0) {
        m_indexed_mode = false;
        m_fasta_mode = true;
        // the marker holds the path of the FASTA, which error messages name
        m_fasta_name = fa_path;
        if (FILE *mf = fopen((m_seqdir + "/fasta_genome").c_str(), "r")) {
            char line[PATH_MAX];
            if (fgets(line, sizeof(line), mf)) {
                line[strcspn(line, "\r\n")] = '\0';
                if (*line)
                    m_fasta_name = line;
            }
            fclose(mf);
        }
        struct stat fa_st;
        if (stat(fa_path.c_str(), &fa_st))
            TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "Failed to open %s: %s", fa_path.c_str(), strerror(errno));
        load_fai(fa_path + ".fai", (int64_t)fa_st.st_size);
        if (m_bfile.open(fa_path.c_str(), "rb") < 0 || m_bfile.error())
            TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "Failed to open %s: %s", fa_path.c_str(), strerror(errno));
        return;
    }

    if (stat(idx_path.c_str(), &st) == 0 && stat(genome_seq_path.c_str(), &st) == 0) {
        // Indexed mode: load index and open main genome.seq file
        m_indexed_mode = true;
        m_index = new GenomeIndex();
        m_index->load(idx_path);

        // Open the consolidated genome.seq file
        std::string seq_path = m_seqdir + "/genome.seq";
        m_bfile.open(seq_path.c_str(), "rb");
        if (m_bfile.error()) {
            TGLError<GenomeSeqFetch>(FILE_READ_FAILED,
                "Failed to open genome.seq: %s", strerror(errno));
        }
    } else {
        // Per-chromosome mode
        m_indexed_mode = false;
        m_index = nullptr;
    }
}

// A field of digits only of at most 2^63-1, as gsetroot() (.gfasta_read_fai) requires
static bool parse_fai_number(const char *b, const char *e, int64_t &v)
{
    if (b == e)
        return false;
    v = 0;
    for (; b < e; ++b) {
        if (*b < '0' || *b > '9')
            return false;
        const int d = *b - '0';
        if (v > (INT64_MAX - d) / 10)
            return false;
        v = v * 10 + d;
    }
    return true;
}

// Whether [b, e) is a chromosome name as gsetroot() (.gfasta_read_fai) requires: not empty, UTF-8
// text, no byte 0 to 32 (space and control characters) or 127
static bool valid_fai_name(const unsigned char *b, const unsigned char *e)
{
    if (b == e)
        return false;
    while (b < e) {
        const unsigned char c = *b;
        if (c <= 0x20 || c == 0x7f)
            return false;
        if (c < 0x80) {
            ++b;
            continue;
        }
        int n;
        uint32_t cp;
        if (c >= 0xc2 && c <= 0xdf) {
            n = 1;
            cp = c & 0x1f;
        } else if (c >= 0xe0 && c <= 0xef) {
            n = 2;
            cp = c & 0x0f;
        } else if (c >= 0xf0 && c <= 0xf4) {
            n = 3;
            cp = c & 0x07;
        } else
            return false;
        if (e - b <= n)
            return false;
        for (int i = 1; i <= n; ++i) {
            if ((b[i] & 0xc0) != 0x80)
                return false;
            cp = (cp << 6) | (b[i] & 0x3f);
        }
        // overlong, surrogate or past U+10FFFF
        if ((n == 2 && cp < 0x800) || (n == 3 && cp < 0x10000) || cp > 0x10ffff || (cp >= 0xd800 && cp <= 0xdfff))
            return false;
        b += n + 1;
    }
    return true;
}

// Reads the .fai as gsetroot() (.gfasta_read_fai) does, as bytes, with the same checks: lines end
// at LF, CRLF or a lone CR, a line of only spaces and tabs is skipped, the fields are split on
// tabs (a NUL byte fails the checks, and a UTF-8 byte-order mark at the start is part of the
// first name), and each record must pass the checks of gsetroot() against the FASTA of
// fasta_size bytes. An index that gsetroot() would refuse is an error: the FASTA or the index
// changed since gsetroot() checked them.
void GenomeSeqFetch::load_fai(const std::string &fai_path, int64_t fasta_size)
{
    FILE *f = fopen(fai_path.c_str(), "rb");
    if (!f)
        TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "Failed to open %s: %s", fai_path.c_str(), strerror(errno));
    std::string data;
    char chunk[65536];
    size_t got;
    while ((got = fread(chunk, 1, sizeof(chunk), f)) > 0)
        data.append(chunk, got);
    const bool failed = ferror(f);
    fclose(f);
    if (failed)
        TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "Failed to read %s: %s", fai_path.c_str(), strerror(errno));

    m_fai.reserve(std::count(data.begin(), data.end(), '\n') + 1);
    const char *p = data.data(), *end = p + data.size();
    while (p < end) {
        const char *eol = p;
        while (eol < end && *eol != '\n' && *eol != '\r')
            ++eol;
        const char *line = p;
        p = eol;
        if (p < end)
            p += *p == '\r' && p + 1 < end && p[1] == '\n' ? 2 : 1;

        const char *q = line;
        while (q < eol && (*q == ' ' || *q == '\t'))
            ++q;
        if (q == eol)
            continue;

        const char *col[6];
        int ncols = 0;
        col[ncols++] = line;
        for (q = line; q < eol && ncols < 6; ++q) {
            if (*q == '\t')
                col[ncols++] = q + 1;
        }
        // field i is [col[i], col[i + 1] - 1), the last one ends at the line end
        auto field_end = [&](int i) { return i + 1 < ncols ? col[i + 1] - 1 : eol; };
        const std::string name(line, field_end(0) - line);
        const char *why = nullptr;
        FaiEntry e;
        if (ncols != 5)
            why = "it does not have 5 tab-separated columns (name, length, offset, line bases, line bytes)";
        else if (!valid_fai_name((const unsigned char *)line, (const unsigned char *)field_end(0)))
            why = "the name is empty, not UTF-8 text, or has whitespace or a control character";
        else if (!parse_fai_number(col[1], field_end(1), e.size) || !parse_fai_number(col[2], field_end(2), e.offset) ||
                 !parse_fai_number(col[3], field_end(3), e.line_bases) || !parse_fai_number(col[4], field_end(4), e.line_bytes))
            why = "the length, offset, line bases and line bytes must be non-negative integers of at most 2^63-1";
        else if (e.size > 0 && (e.line_bases <= 0 || e.line_bytes < e.line_bases || e.line_bytes - e.line_bases > 2))
            why = "a line needs at least one base and at most 2 line-end bytes";
        // the record ends past the end of the FASTA (each term is checked against the file size
        // first, so the sum cannot overflow)
        else if (e.size > 0 && (e.offset > fasta_size || e.size > fasta_size ||
                 e.offset + e.size + (e.line_bytes - e.line_bases) * ((e.size - 1) / e.line_bases) > fasta_size))
            why = "the record runs past the end of the FASTA";
        else if (!m_fai.emplace(name, e).second)
            why = "the chromosome appears more than once";
        if (why) {
            // the name as text: a control character, or any byte past ASCII of a name that is
            // not UTF-8, as \xNN
            std::string probe = name;
            for (char &c : probe) {
                if ((unsigned char)c <= 0x20 || (unsigned char)c == 0x7f)
                    c = 'x';
            }
            const bool utf8 = probe.empty() || valid_fai_name((const unsigned char *)probe.data(), (const unsigned char *)probe.data() + probe.size());
            std::string shown;
            for (unsigned char c : name) {
                if (c < 0x20 || c == 0x7f || (c >= 0x80 && !utf8)) {
                    char esc[5];
                    snprintf(esc, sizeof(esc), "\\x%02x", c);
                    shown += esc;
                } else
                    shown += (char)c;
            }
            TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "The FASTA index of %s refuses chromosome '%s': %s; if the FASTA or its index changed since gsetroot(), call gsetroot() again",
                m_fasta_name.c_str(), shown.c_str(), why);
        }
    }
}

void GenomeSeqFetch::set_substitution(const SeqSubstitution &sub)
{
	if (sub == m_sub)
		return;
	m_sub = sub;
	m_cache_valid = false;  // the cached read may carry the previous substitution
}

void GenomeSeqFetch::read_interval(const GInterval &interval, const GenomeChromKey &chromkey, vector<char> &result)
{
	// Check cache first
	if (m_cache_valid &&
	    m_cached_interval.chromid == interval.chromid &&
	    m_cached_interval.start == interval.start &&
	    m_cached_interval.end == interval.end &&
	    m_cached_interval.strand == interval.strand) {
		// Cache hit! Return cached sequence
		result = m_cached_seq;
		return;
	}

	result.clear();

	if (m_fasta_mode) {
		read_fasta(interval, chromkey, result);
	} else if (m_indexed_mode) {
		// INDEXED MODE: Read from consolidated genome.seq using index
		const ContigIndexEntry *entry = m_index->get_entry(interval.chromid);
		if (!entry) {
			TGLError<GenomeSeqFetch>(FILE_READ_FAILED,
				"Contig ID %d not found in genome index", interval.chromid);
		}

		// Validate interval bounds
		if (interval.start < 0 || interval.end < 0) {
			TGLError<GenomeSeqFetch>(INVALID_INTERVAL,
				"Invalid interval coordinates: start=%ld end=%ld",
				interval.start, interval.end);
		}

		if (interval.end > (int64_t)entry->length) {
			TGLError<GenomeSeqFetch>(INVALID_INTERVAL,
				"Interval end %ld exceeds contig length %lu for contig %s",
				interval.end, entry->length, entry->name.c_str());
		}

		// Calculate absolute position in genome.seq
		uint64_t abs_offset = entry->offset + interval.start;
		int64_t size = interval.end - interval.start;

		if (size <= 0) {
			if (size == 0)
				size = 1;
			else
				return;
		}

		// Seek and read from consolidated file
		result.resize(size);
		if (read_file(abs_offset, &*result.begin(), result.size()) != result.size()) {
			if (m_bfile.error())
				TGLError<GenomeSeqFetch>(FILE_READ_FAILED,
					"Failed to read sequence data from genome.seq: %s", strerror(errno));
			TGLError<GenomeSeqFetch>(FILE_READ_FAILED,
				"Failed to read sequence data from genome.seq");
		}

	} else {
		// PER-CHROMOSOME MODE: Read from per-chromosome files
		if (m_cur_chromid != interval.chromid) {
			char filename[PATH_MAX];
			const char *chrom_name = chromkey.id2chrom(interval.chromid).c_str();

			// set only once the file is open, so a failed open is tried again on the next read
			m_cur_chromid = -1;
			m_cache_valid = false;  // Invalidate cache on chromosome change
			reset_readahead();

			// Try chromosome name as-is first
			snprintf(filename, sizeof(filename), "%s/%s.seq", m_seqdir.c_str(), chrom_name);
			m_bfile.close();
			m_bfile.open(filename, "rb");

			// If file doesn't exist and name doesn't start with "chr", try with "chr" prefix (backward compatibility)
			if (m_bfile.error() && strncmp(chrom_name, "chr", 3) != 0) {
				snprintf(filename, sizeof(filename), "%s/chr%s.seq", m_seqdir.c_str(), chrom_name);
				m_bfile.open(filename, "rb");
			}

			if (m_bfile.error())
				TGLError<GenomeSeqFetch>(FILE_READ_FAILED, "Reading sequence file %s failed: %s", filename, strerror(errno));
			m_cur_chromid = interval.chromid;
		}

		interval.verify(chromkey, false);

		int64_t size = min(interval.end, m_bfile.file_size()) - interval.start;

		if (size < 0)
			return;

		if (!size)
			size++;

		// Resize output buffer to required size; reserve a bit more to avoid reallocations
		result.resize(size);
		if (read_file(interval.start, &*result.begin(), result.size()) != result.size()) {
			if (m_bfile.error())
				TGLError<GenomeSeqFetch>(FILE_READ_FAILED, "Reading sequence file %s failed: %s", m_bfile.file_name().c_str(), strerror(errno));

			TGLError<GenomeSeqFetch>(FILE_READ_FAILED, "Reading sequence file %s failed", m_bfile.file_name().c_str());
		}
	}

	// The substituted base takes the case of the base it replaces, so masked.*
	// sees the same mask. Applied before the reverse complement, in genome
	// coordinates; the read starts at interval.start in both modes.
	if (m_sub.chromid == interval.chromid && m_sub.pos >= interval.start &&
	    m_sub.pos < interval.start + (int64_t)result.size()) {
		char &c = result[m_sub.pos - interval.start];
		c = islower((unsigned char)c) ? (char)tolower(m_sub.base) : m_sub.base;
	}

	// Apply reverse-complement if needed (same for both modes)
	if (interval.strand == -1) {
		size_t len = result.size();
		for (size_t i = 0; i < len / 2; ++i) {
			char tmp = basepair2complementary(result[len - 1 - i]);
			result[len - 1 - i] = basepair2complementary(result[i]);
			result[i] = tmp;
		}
		// Handle middle element for odd-length sequences
		if (len % 2 == 1) {
			result[len / 2] = basepair2complementary(result[len / 2]);
		}
	}

	// Update cache only for reasonably small sequences to avoid expensive copies
	if (result.size() <= 131072) { // <=128KB
		m_cached_interval = interval;
		m_cached_seq = result;
		m_cache_valid = true;
	} else {
		m_cache_valid = false;
	}
}

void GenomeSeqFetch::read_fasta(const GInterval &interval, const GenomeChromKey &chromkey, vector<char> &result)
{
	const std::string &name = chromkey.id2chrom(interval.chromid);
	auto it = m_fai.find(name);
	if (it == m_fai.end())
		TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "Chromosome %s is not in the FASTA index", name.c_str());
	const FaiEntry &e = it->second;
	if (interval.start < 0 || interval.end > e.size)
		TGLError<GenomeSeqFetch>(INVALID_INTERVAL, "Interval %s:%ld-%ld is outside the chromosome (size %ld)",
			name.c_str(), (long)interval.start, (long)interval.end, (long)e.size);
	int64_t start = interval.start, end = interval.end;
	if (end < start)
		return;
	if (end == start) {     // as the other formats: an empty interval reads one base
		if (start >= e.size)
			return;
		end = start + 1;
	}
	if (e.line_bases <= 0 || e.line_bytes < e.line_bases || e.line_bytes - e.line_bases > 2)
		TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "The FASTA index of %s has line bases %lld and line bytes %lld for chromosome %s",
			m_fasta_name.c_str(), (long long)e.line_bases, (long long)e.line_bytes, name.c_str());
	// file offsets of the first base and one past the last; the bytes between hold the bases
	// and the line ends, which are dropped
	auto at = [&e](int64_t pos) { return e.offset + pos / e.line_bases * e.line_bytes + pos % e.line_bases; };
	const int64_t from = at(start), to = at(end - 1) + 1;
	std::vector<char> raw(to - from);
	if (read_file(from, raw.data(), raw.size()) != raw.size())
		TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "Reading %s failed: %s", m_fasta_name.c_str(),
			m_bfile.error() ? strerror(errno) : "short read; the FASTA index may not match the file");
	result.resize(end - start);
	char *out = result.data();
	for (int64_t pos = start; pos < end;) {          // a line at a time
		const int64_t n = std::min(e.line_bases - pos % e.line_bases, end - pos);
		memcpy(out, raw.data() + (at(pos) - from), n);
		// a line end among the bases: the line width of the index is not the file's
		if (memchr(out, '\n', n) || memchr(out, '\r', n))
			TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "The FASTA index does not match %s: chromosome %s has a line end among its bases",
				m_fasta_name.c_str(), name.c_str());
		out += n;
		pos += n;
	}
}
