#include <cinttypes>
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <errno.h>
#include <fcntl.h>
#include <numeric>
#include <sys/stat.h>
#include <unistd.h>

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

void GenomeSeqFetch::ask_read_ahead(const GInterval *intervals, size_t num_intervals, const GenomeChromKey &chromkey,
                                    uint64_t &budget)
{
	if (!num_intervals || !budget || m_fasta_mode || m_seqdir.empty())
		return;

	std::vector<size_t> order(num_intervals);
	std::iota(order.begin(), order.end(), 0);
	std::sort(order.begin(), order.end(), [intervals](size_t a, size_t b) {
		return intervals[a].chromid != intervals[b].chromid ? intervals[a].chromid < intervals[b].chromid
		                                                     : intervals[a].start < intervals[b].start;
	});

	const int dat_fd = m_indexed_mode ? open((m_seqdir + "/genome.seq").c_str(), O_RDONLY) : -1;
	for (size_t i = 0, j; i < num_intervals && budget; i = j) {
		const int chromid = intervals[order[i]].chromid;
		for (j = i + 1; j < num_intervals && intervals[order[j]].chromid == chromid; ++j)
			;
		if (chromid < 0 || (uint64_t)chromid >= chromkey.get_num_chroms())
			continue;

		// the file of the chromosome's sequence, and where it starts there
		int64_t size = (int64_t)chromkey.get_chrom_size(chromid);
		uint64_t base = 0;
		int fd = dat_fd;
		if (m_indexed_mode) {
			const ContigIndexEntry *entry = m_index ? m_index->get_entry(chromid) : nullptr;
			if (!entry)
				continue;
			base = entry->offset;
			size = std::min<int64_t>(size, (int64_t)entry->length);
		} else {
			// as read_raw() finds it
			const std::string &name = chromkey.id2chrom(chromid);
			fd = open((m_seqdir + "/" + name + ".seq").c_str(), O_RDONLY);
			if (fd < 0 && strncmp(name.c_str(), "chr", 3))
				fd = open((m_seqdir + "/chr" + name + ".seq").c_str(), O_RDONLY);
		}
		if (fd < 0)
			continue;

		m_ra_ranges.clear();
		for (size_t k = i; k < j; ++k) {
			const int64_t s = std::max<int64_t>(0, intervals[order[k]].start);
			const int64_t e = std::min<int64_t>(size, intervals[order[k]].end);
			if (s < e)
				m_ra_ranges.push_back({base + (uint64_t)s, base + (uint64_t)e});
		}
		ReadAhead::ask(m_ra_ranges, nullptr, fd, m_ra_last[chromid], budget);
		if (fd != dat_fd)
			close(fd);
	}
	if (dat_fd >= 0)
		close(dat_fd);
}

void GenomeSeqFetch::set_seqdir(const std::string &dir) {
    m_seqdir = dir;
    reset_readahead();
    m_ra_last.clear();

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

void SeqEdits::add(int64_t s, int64_t e, std::string bases)
{
	start.push_back(s);
	end.push_back(e);
	seq.push_back(std::move(bases));
}

void SeqEdits::finish()
{
	const size_t n = start.size();
	std::vector<size_t> order(n);
	for (size_t i = 0; i < n; ++i)
		order[i] = i;
	std::stable_sort(order.begin(), order.end(), [this](size_t x, size_t y) {
		return start[x] != start[y] ? start[x] < start[y] : end[x] < end[y];
	});
	std::vector<int64_t> s(n), e(n);
	std::vector<std::string> b(n);
	for (size_t i = 0; i < n; ++i) {
		s[i] = start[order[i]];
		e[i] = end[order[i]];
		b[i] = std::move(seq[order[i]]);
	}
	start.swap(s);
	end.swap(e);
	seq.swap(b);

	index();
}

void SeqEdits::assign_sorted(const int64_t *s, const int64_t *e, const char *chars, const uint32_t *at, size_t n)
{
	start.assign(s, s + n);
	end.assign(e, e + n);
	seq.resize(n);
	for (size_t i = 0; i < n; ++i)
		seq[i].assign(chars + at[i], at[i + 1] - at[i]);
	index();
}

void SeqEdits::index()
{
	const size_t n = start.size();
	m_after.resize(n);
	m_changing.clear();
	int64_t total = 0;
	for (size_t i = 0; i < n; ++i) {
		if (end[i] < start[i])
			TGLError("edit with end < start");
		if (i && start[i] < end[i - 1])
			TGLError("edits of one sequence overlap");
		const int64_t change = (int64_t)seq[i].size() - (end[i] - start[i]);
		if (change)
			m_changing.push_back(i);
		total += change;
		m_after[i] = total;
	}
}

void SeqEdits::overwrite(int64_t pos, char *buf, int64_t n) const
{
	// the ends are sorted as the starts are, since the edits do not overlap
	for (size_t i = std::upper_bound(end.begin(), end.end(), pos) - end.begin(); i < start.size() && start[i] < pos + n; ++i) {
		if ((int64_t)seq[i].size() != end[i] - start[i])
			continue;
		const int64_t from = std::max(start[i], pos), to = std::min(end[i], pos + n);
		if (to <= from)
			continue;
		char *dst = buf + (from - pos);
		const char *src = seq[i].data() + (from - start[i]);
		if (!ref_case)
			memcpy(dst, src, to - from);
		else
			for (int64_t k = 0; k < to - from; ++k)
				dst[k] = islower((unsigned char)dst[k]) ? (char)tolower((unsigned char)src[k]) : src[k];
	}
}

void SeqRowEdits::set(const int64_t *row, const int64_t *s, const int64_t *e, std::vector<char> &&chars, std::vector<uint32_t> &&at,
                      bool keep)
{
	const size_t n = at.size() - 1;
	auto before = [&](size_t x, size_t y) {
		return row[x] != row[y] ? row[x] < row[y] : s[x] != s[y] ? s[x] < s[y] : e[x] < e[y];
	};
	bool sorted = true;
	for (size_t i = 1; i < n && sorted; ++i)
		sorted = !before(i, i - 1);

	std::vector<int64_t> sorted_row;
	if (sorted) {
		if (!keep) {
			m_start.assign(s, s + n);
			m_end.assign(e, e + n);
		}
		bases = std::move(chars);
		seq_at = std::move(at);
	} else {
		std::vector<size_t> order(n);
		for (size_t i = 0; i < n; ++i)
			order[i] = i;
		std::stable_sort(order.begin(), order.end(), before);
		m_start.resize(n);
		m_end.resize(n);
		seq_at.resize(n + 1);
		bases.resize(chars.size());
		sorted_row.resize(n);
		uint32_t pos = 0;
		for (size_t i = 0; i < n; ++i) {
			const size_t j = order[i];
			m_start[i] = s[j];
			m_end[i] = e[j];
			sorted_row[i] = row[j];
			seq_at[i] = pos;
			std::copy(chars.begin() + at[j], chars.begin() + at[j + 1], bases.begin() + pos);
			pos += at[j + 1] - at[j];
		}
		seq_at[n] = pos;
		row = sorted_row.data();
	}
	start = sorted && keep ? s : m_start.data();
	end = sorted && keep ? e : m_end.data();
	rows.clear();
	first.clear();
	for (size_t i = 0; i < n; ++i) {
		if (!i || row[i] != row[i - 1]) {
			rows.push_back(row[i]);
			first.push_back((uint32_t)i);
		}
	}
	first.push_back((uint32_t)n);
	rows.shrink_to_fit();
	first.shrink_to_fit();

	changing.assign(rows.size(), 0);
	for (size_t k = 0; k < rows.size(); ++k) {
		for (size_t i = first[k]; i < first[k + 1]; ++i) {
			if (end[i] < start[i])
				TGLError("edit with end < start");
			if (i > first[k] && start[i] < end[i - 1])
				TGLError("edits of one sequence overlap");
			if ((int64_t)(seq_at[i + 1] - seq_at[i]) != end[i] - start[i])
				changing[k] = 1;
		}
	}
}

void SeqRowEdits::overwrite(size_t k, int64_t pos, char *buf, int64_t n) const
{
	// the ends are sorted as the starts are, since the edits do not overlap
	const size_t hi = first[k + 1];
	for (size_t i = std::upper_bound(end + first[k], end + hi, pos) - end; i < hi && start[i] < pos + n; ++i) {
		if ((int64_t)(seq_at[i + 1] - seq_at[i]) != end[i] - start[i])
			continue;
		const int64_t from = std::max(start[i], pos), to = std::min(end[i], pos + n);
		if (to <= from)
			continue;
		char *dst = buf + (from - pos);
		const char *src = bases.data() + seq_at[i] + (from - start[i]);
		if (!ref_case)
			memcpy(dst, src, to - from);
		else
			for (int64_t j = 0; j < to - from; ++j)
				dst[j] = islower((unsigned char)dst[j]) ? (char)tolower((unsigned char)src[j]) : src[j];
	}
}

size_t SeqRowEdits::find(int64_t row, size_t hint) const
{
	const size_t n = rows.size();
	if (hint < n && rows[hint] == row)
		return hint;
	if (hint + 1 < n && rows[hint + 1] == row)
		return hint + 1;
	const size_t i = std::lower_bound(rows.begin(), rows.end(), row) - rows.begin();
	return i < n && rows[i] == row ? i : n;
}

bool SeqEdits::changes_length(int64_t a, int64_t b) const
{
	// the first such edit that ends at a or later
	auto it = std::partition_point(m_changing.begin(), m_changing.end(), [&](size_t i) { return end[i] < a; });
	return it != m_changing.end() && start[*it] <= b;
}

void GenomeSeqFetch::set_edits(std::vector<SeqEdits> &&edits, int anchor)
{
	m_edits = std::move(edits);
	m_row_edits.reset();
	m_row_cur = nullptr;
	m_row_idx = 0;
	m_anchor = anchor;
	m_piece_on = false;
	m_cache_valid = false;
}

void GenomeSeqFetch::set_row_edits(std::shared_ptr<const SeqRowEdits> edits, int anchor)
{
	m_row_edits = edits && !edits->empty() ? std::move(edits) : nullptr;
	m_row_buf.ref_case = m_row_edits && m_row_edits->ref_case;
	m_edits.clear();
	m_row_cur = nullptr;
	m_row_idx = m_row_edits ? m_row_edits->rows.size() : 0;
	m_row_hint = 0;
	m_row_chromid = -1;
	m_anchor = anchor;
	m_piece_on = false;
	m_cache_valid = false;
}

bool GenomeSeqFetch::set_row(int64_t row, int chromid)
{
	const SeqRowEdits &all = *m_row_edits;   // has_row_edits()
	const size_t idx = all.find(row, m_row_hint);
	const bool has = idx < all.rows.size();
	// Rows without edits read the same bases
	if (idx == m_row_idx && (!has || chromid == m_row_chromid))
		return false;
	m_row_cur = nullptr;
	if (has) {
		m_row_hint = idx;
		if (all.changing[idx]) {
			const size_t lo = all.first[idx];
			m_row_buf.assign_sorted(all.start + lo, all.end + lo, all.bases.data(),
			                        all.seq_at.data() + lo, all.first[idx + 1] - lo);
			m_row_cur = &m_row_buf;
		}
	}
	m_row_idx = idx;
	m_row_chromid = chromid;
	m_piece_on = false;
	m_cache_valid = false;
	return true;
}

bool GenomeSeqFetch::set_piece(int chromid, int64_t start, int64_t end, const GenomeChromKey &chromkey)
{
	const SeqEdits *edits = edits_of(chromid);
	const bool touched = edits && end > start && edits->changes_length(start, end);
	if (!touched) {
		if (!m_piece_on)
			return false;
		m_piece_on = false;
		m_cache_valid = false;
		return true;
	}
	if (m_piece_on && m_piece_chromid == chromid && m_piece_start == start && (int64_t)m_piece.size() == end - start)
		return false;
	m_piece_on = false;
	m_cache_valid = false;
	m_piece.resize(end - start);
	edits->window(start, end - start, m_anchor, [&](int64_t pos, int64_t n, char *dst) {
		read_reference(chromid, pos, n, chromkey, dst);
	}, m_piece.data());
	m_piece_chromid = chromid;
	m_piece_start = start;
	m_piece_on = true;
	return true;
}

void GenomeSeqFetch::read_reference(int chromid, int64_t pos, int64_t n, const GenomeChromKey &chromkey, char *dst)
{
	const int64_t from = std::max<int64_t>(pos, 0);
	const int64_t to = std::min<int64_t>(pos + n, (int64_t)chromkey.get_chrom_size(chromid));
	memset(dst, 'N', n);
	if (from >= to)
		return;
	read_raw(GInterval(chromid, from, to, 0), chromkey, m_ref_buf);
	// a per-chromosome sequence file shorter than its chromosome gives fewer bases
	if (!m_ref_buf.empty())
		memcpy(dst + (from - pos), m_ref_buf.data(), std::min<int64_t>((int64_t)m_ref_buf.size(), to - from));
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

	// Inside the piece: its edited bases. No scorer reads past the piece while one is set
	// (exact_reads()); a read that did would take the usual path below.
	if (m_piece_on && interval.chromid == m_piece_chromid && interval.start >= m_piece_start &&
	    interval.end > interval.start && interval.end <= m_piece_start + (int64_t)m_piece.size()) {
		result.assign(m_piece.begin() + (interval.start - m_piece_start), m_piece.begin() + (interval.end - m_piece_start));
	} else {
		// A short .seq file gives fewer bases than asked. Edits may write past its end: the read
		// is padded with a mark for them to overwrite, and keeps the bases up to the last one an
		// edit wrote (the marks before it read as N), so that it is as long as without edits
		// unless an edit reaches past the file.
		const SeqEdits *edits = edits_of(interval.chromid);
		const bool row_edits = row_has_edits() && interval.chromid == m_row_chromid;
		read_raw(interval, chromkey, result);
		const size_t raw = result.size();
		const bool padded = (edits || row_edits) && interval.end - interval.start > (int64_t)raw;
		if (padded)
			result.resize(interval.end - interval.start, '\0');

		// Edits that keep the length, in genome coordinates, before the reverse complement.
		// Their bases carry their case, or take that of the bases they replace (ref_case).
		if (edits)
			edits->overwrite(interval.start, result.data(), (int64_t)result.size());
		else if (row_edits)
			m_row_edits->overwrite(m_row_idx, interval.start, result.data(), (int64_t)result.size());
		if (padded) {
			size_t n = result.size();
			while (n > raw && result[n - 1] == '\0')
				--n;
			result.resize(n);
			std::replace(result.begin() + raw, result.end(), '\0', 'N');
		}

		// The substituted base takes the case of the base it replaces, so masked.*
		// sees the same mask. Applied before the reverse complement, in genome
		// coordinates; the read starts at interval.start in both modes.
		if (m_sub.chromid == interval.chromid && m_sub.pos >= interval.start &&
		    m_sub.pos < interval.start + (int64_t)result.size()) {
			char &c = result[m_sub.pos - interval.start];
			c = islower((unsigned char)c) ? (char)tolower(m_sub.base) : m_sub.base;
		}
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

void GenomeSeqFetch::read_raw(const GInterval &interval, const GenomeChromKey &chromkey, vector<char> &result)
{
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
				"Invalid interval coordinates: start=%" PRId64 " end=%" PRId64,
				interval.start, interval.end);
		}

		if (interval.end > (int64_t)entry->length) {
			TGLError<GenomeSeqFetch>(INVALID_INTERVAL,
				"Interval end %" PRId64 " exceeds contig length %" PRIu64 " for contig %s",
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

		if (!size) {
			// an interval that starts at the end of a sequence file shorter than its chromosome
			// reads nothing
			if (interval.end > interval.start)
				return;
			size++;
		}

		// Resize output buffer to required size; reserve a bit more to avoid reallocations
		result.resize(size);
		if (read_file(interval.start, &*result.begin(), result.size()) != result.size()) {
			if (m_bfile.error())
				TGLError<GenomeSeqFetch>(FILE_READ_FAILED, "Reading sequence file %s failed: %s", m_bfile.file_name().c_str(), strerror(errno));

			TGLError<GenomeSeqFetch>(FILE_READ_FAILED, "Reading sequence file %s failed", m_bfile.file_name().c_str());
		}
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
