#include <algorithm>
#include <cctype>
#include <cstdio>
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
        load_fai(fa_path + ".fai");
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

// A field of digits only, as gsetroot() (.gfasta_read_fai) requires
static bool parse_fai_number(const std::string &s, int64_t &v)
{
    if (s.empty() || s.find_first_not_of("0123456789") != std::string::npos)
        return false;
    errno = 0;
    v = strtoll(s.c_str(), nullptr, 10);
    return errno == 0;
}

// Reads the .fai as gsetroot() (.gfasta_read_fai) does: lines end at LF, CRLF or a lone CR (as R's
// readLines), a line of only spaces and tabs is skipped, and the fields are split on tabs, the
// name kept as it is. An index changed since gsetroot() into one it would refuse is an error.
void GenomeSeqFetch::load_fai(const std::string &fai_path)
{
    FILE *f = fopen(fai_path.c_str(), "rb");
    if (!f)
        TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "Failed to open %s: %s", fai_path.c_str(), strerror(errno));
    std::string line;
    int c;
    do {
        line.clear();
        while ((c = getc(f)) != EOF && c != '\n' && c != '\r')
            line.push_back((char)c);
        if (c == '\r') {
            int next = getc(f);
            if (next != '\n' && next != EOF)
                ungetc(next, f);
        }
        if (line.find_first_not_of(" \t") == std::string::npos)
            continue;
        std::vector<std::string> cols;
        size_t from = 0, tab;
        while ((tab = line.find('\t', from)) != std::string::npos) {
            cols.push_back(line.substr(from, tab - from));
            from = tab + 1;
        }
        cols.push_back(line.substr(from));
        FaiEntry e;
        if (cols.size() != 5 || !parse_fai_number(cols[1], e.size) || !parse_fai_number(cols[2], e.offset) ||
            !parse_fai_number(cols[3], e.line_bases) || !parse_fai_number(cols[4], e.line_bytes) ||
            !m_fai.emplace(cols[0], e).second) {
            fclose(f);
            TGLError<GenomeSeqFetch>(FASTA_READ_FAILED, "The FASTA index of %s has changed since gsetroot() into one it refuses (chromosome %s); call gsetroot() again",
                m_fasta_name.c_str(), cols[0].c_str());
        }
    } while (c != EOF);
    fclose(f);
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

			m_cur_chromid = interval.chromid;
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
