#include <algorithm>
#include <cinttypes>
#include <cctype>
#include <cmath>
#include <cstdarg>
#include <cstdlib>
#include <cstring>
#include <errno.h>
#include <limits>
#include <unistd.h>

#include "GInterval.h"
#include "TrackImport.h"
#include "rdbutils.h"

#include <R_ext/Utils.h>

using namespace rdb;

// Bytes read from a file at a time
static const size_t BLOCK_SIZE = 1 << 20;

string strprintf(const char *fmt, ...)
{
	char buf[10000];
	va_list ap;

	va_start(ap, fmt);
	vsnprintf(buf, sizeof(buf), fmt, ap);
	va_end(ap);
	return buf;
}

// Reads a decimal number without an exponent as strtod() reads it. Returns its end, or NULL, for strtod() to
// read the string, if it is not one or is too long.
static inline const char *parse_plain_decimal(const char *str, double &v)
{
	// A number of at most 2^53 without its point, with at most 22 digits after it, is the quotient of two
	// integers that a double holds exactly, so it is rounded once, as strtod() rounds it
	static const double POW10[] = { 1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
	                                1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22 };
	const char *p = str;
	bool neg = *p == '-';
	uint64_t mantissa = 0;
	int num_digits = 0, num_decimals = 0;

	if (*p == '-' || *p == '+')
		++p;
	for (; *p >= '0' && *p <= '9'; ++p, ++num_digits)
		mantissa = mantissa * 10 + (*p - '0');
	if (*p == '.') {
		for (++p; *p >= '0' && *p <= '9'; ++p, ++num_digits, ++num_decimals)
			mantissa = mantissa * 10 + (*p - '0');
	}
	if (*p || !num_digits || num_digits > 19 || mantissa > (uint64_t)1 << 53)
		return NULL;
	v = (double)mantissa / POW10[num_decimals];
	if (neg)
		v = -v;
	return p;
}

double parse_double(const char *str, char **endp)
{
	double v;
	const char *end = parse_plain_decimal(str, v);

	if (!end)
		return strtod(str, endp);
	*endp = (char *)end;
	return v;
}

string clipped_record(int64_t lineno, const GenomeChromKey &chromkey, int chromid, int64_t start, int64_t end)
{
	return strprintf("line %" PRId64 ": (%s, %" PRId64 ", %" PRId64 "), chromosome size %" PRIu64, lineno,
	                 chromkey.id2chrom(chromid).c_str(), start, end, chromkey.get_chrom_size(chromid));
}

//------------------------------------- TextLines ----------------------------------------

void TextLines::open(const char *filename, const char *name, const char *command, bool is_bed)
{
	close();
	m_name = name;
	m_pos = m_end = 0;
	m_eof = false;
	m_lineno = m_first_lineno = 0;
	m_first_line.clear();
	m_is_command = command != NULL;

	if (is_bed && !command) {
		m_gz = gzopen(filename, "rb");   // reads a file that is not gzipped as it is
		if (m_gz)
			gzbuffer(m_gz, BLOCK_SIZE);
	} else
		m_fp = command ? popen(command, "r") : fopen(filename, "rb");
	if (!m_gz && !m_fp)
		verror("Failed to open %s file %s: %s", is_bed ? "BED" : "WIG", name, strerror(errno));
}

void TextLines::close()
{
	if (m_fp) {
		if (m_is_command)
			pclose(m_fp);
		else
			fclose(m_fp);
		m_fp = NULL;
	}
	if (m_gz) {
		gzclose(m_gz);
		m_gz = NULL;
	}
}

size_t TextLines::read(char *buf, size_t size)
{
	check_interrupt();

	if (m_gz) {
		int n = gzread(m_gz, buf, size);
		int err = Z_OK;

		gzerror(m_gz, &err);
		if (err == Z_ERRNO)
			verror("Failed to read file %s: %s", m_name.c_str(), strerror(errno));
		if (n < 0 || (err != Z_OK && err != Z_STREAM_END))
			verror("Failed to decompress %s. The file appears to be truncated or corrupt.", m_name.c_str());
		return n;
	}

	size_t len = 0;

	while (len < size) {
		ssize_t n = ::read(fileno(m_fp), buf + len, size - len);

		if (n < 0 && errno == EINTR)
			continue;
		if (n < 0)
			verror("Failed to read file %s: %s", m_name.c_str(), strerror(errno));
		if (!n)
			break;
		len += n;
	}
	return len;
}

bool TextLines::next(char *&line, size_t &len, bool &terminated)
{
	size_t scan = m_pos;

	while (1) {
		char *nl = scan < m_end ? (char *)memchr(m_buf.data() + scan, '\n', m_end - scan) : NULL;

		if (nl || m_eof) {
			if (!nl && m_pos == m_end)
				return false;
			line = m_buf.data() + m_pos;
			terminated = nl != NULL;
			len = (nl ? nl : m_buf.data() + m_end) - line;
			m_pos += len + terminated;
			++m_lineno;
			if (!m_first_lineno) {
				m_first_line.assign(line, len);
				m_first_line.erase(remove(m_first_line.begin(), m_first_line.end(), '\r'), m_first_line.end());
				if (!m_first_line.empty())
					m_first_lineno = m_lineno;
			}
			return true;
		}

		// Keep the partial line and read more after it; one byte stays free for a NUL
		size_t left = m_end - m_pos;

		memmove(m_buf.data(), m_buf.data() + m_pos, left);
		if (m_buf.size() < left + BLOCK_SIZE + 1)
			m_buf.resize(left + BLOCK_SIZE + 1);
		m_pos = 0;
		scan = m_end = left;

		size_t n = read(m_buf.data() + left, BLOCK_SIZE);

		m_end += n;
		m_eof = !n;
	}
}

void TextLines::verify_unzipped()
{
	if (!m_is_command && !m_gz)
		return;
	m_pos = m_end = 0;
	m_buf.resize(BLOCK_SIZE + 1);
	while (!m_eof)
		m_eof = !read(m_buf.data(), BLOCK_SIZE);

	if (m_is_command && m_fp) {
		int status = pclose(m_fp);

		m_fp = NULL;
		check_interrupt();   // Ctrl-C ends the command too
		if (status)
			verror("Failed to unzip file %s", m_name.c_str());
	}
}

//------------------------------------- RecordSorter ----------------------------------------

RecordSorter::~RecordSorter()
{
	if (m_fp)
		fclose(m_fp);
}

inline bool RecordSorter::less(const ImportRecord &a, const ImportRecord &b) const
{
	if (a.chromid != b.chromid)
		return a.chromid < b.chromid;
	if (a.start != b.start)
		return a.start < b.start;
	return m_by_end && a.end < b.end;
}

void RecordSorter::write_run()
{
	std::sort(m_records.begin(), m_records.end(), [this](const ImportRecord &a, const ImportRecord &b) {
		return less(a, b) || (!less(b, a) && a.line < b.line);
	});

	if (!m_fp) {
		string path = m_tmpdir + "/misha_import_XXXXXX";
		int fd = mkstemp(&path[0]);

		if (fd < 0)
			verror("Failed to create a temporary file in %s: %s", m_tmpdir.c_str(), strerror(errno));
		unlink(path.c_str());   // the space is freed when the file is closed, however the import ends
		m_fp = fdopen(fd, "w+b");
		if (!m_fp) {
			::close(fd);
			verror("Failed to create a temporary file in %s: %s", m_tmpdir.c_str(), strerror(errno));
		}
	}

	Run run;
	run.offset = ftello(m_fp);
	run.left = m_records.size();
	if (fwrite(m_records.data(), sizeof(ImportRecord), run.left, m_fp) != run.left || fflush(m_fp))
		verror("Failed to write a temporary file in %s: %s. The import sorts the records there, %zu bytes each.",
		       m_tmpdir.c_str(), strerror(errno), sizeof(ImportRecord));
	m_runs.push_back(std::move(run));
	m_records.clear();
	check_interrupt();
}

bool RecordSorter::fill(Run &run)
{
	// together the runs take as much memory as the records did when they were read
	size_t n = min(run.left, max(m_max_in_memory / m_runs.size(), (size_t)1024));

	run.pos = 0;
	run.records.resize(n);
	if (!n)
		return false;
	if (fseeko(m_fp, run.offset, SEEK_SET) || fread(run.records.data(), sizeof(ImportRecord), n, m_fp) != n)
		verror("Failed to read a temporary file in %s: %s", m_tmpdir.c_str(), strerror(errno));
	run.offset += n * sizeof(ImportRecord);
	run.left -= n;
	check_interrupt();
	return true;
}

// For the heap, whose top is the greatest: the run with the lowest next record is the greatest
bool RecordSorter::run_after(size_t a, size_t b) const
{
	const ImportRecord &rec_a = m_runs[a].records[m_runs[a].pos];
	const ImportRecord &rec_b = m_runs[b].records[m_runs[b].pos];

	return less(rec_b, rec_a) || (!less(rec_a, rec_b) && a > b);   // a later run is later in the file
}

void RecordSorter::sort()
{
	auto cmp = [this](const ImportRecord &a, const ImportRecord &b) { return less(a, b); };

	if (spilled()) {
		if (!m_records.empty())
			write_run();
		vector<ImportRecord>().swap(m_records);
		for (size_t irun = 0; irun < m_runs.size(); ++irun) {
			fill(m_runs[irun]);
			m_heap.push_back(irun);
		}
		make_heap(m_heap.begin(), m_heap.end(), [this](size_t a, size_t b) { return run_after(a, b); });
		return;
	}

	if (is_sorted(m_records.begin(), m_records.end(), cmp))
		return;
	if (!m_by_chrom) {
		std::sort(m_records.begin(), m_records.end(), cmp);
		return;
	}

	stable_sort(m_records.begin(), m_records.end(),
	            [](const ImportRecord &a, const ImportRecord &b) { return a.chromid < b.chromid; });
	for (vector<ImportRecord>::iterator ibegin = m_records.begin(); ibegin != m_records.end(); ) {
		vector<ImportRecord>::iterator iend = ibegin;

		while (iend != m_records.end() && iend->chromid == ibegin->chromid)
			++iend;
		if (!is_sorted(ibegin, iend, cmp))
			std::sort(ibegin, iend, cmp);
		ibegin = iend;
	}
}

const ImportRecord *RecordSorter::next()
{
	if (!spilled())
		return m_pos < m_records.size() ? &m_records[m_pos++] : NULL;

	auto cmp = [this](size_t a, size_t b) { return run_after(a, b); };

	// the record returned last is still at the top: move its run to its next record
	if (m_pos) {
		pop_heap(m_heap.begin(), m_heap.end(), cmp);

		Run &run = m_runs[m_heap.back()];

		if (++run.pos < run.records.size() || fill(run))
			push_heap(m_heap.begin(), m_heap.end(), cmp);
		else
			m_heap.pop_back();
	}
	m_pos = 1;
	if (m_heap.empty())
		return NULL;

	const Run &run = m_runs[m_heap.front()];
	return &run.records[run.pos];
}

//------------------------------------- the readers ----------------------------------------

// The chromosome ids of names that come mostly in runs of one name
class ChromLookup {
public:
	ChromLookup(const GenomeChromKey &chromkey, ImportReport &report) :
		m_chromkey(chromkey), m_report(report), m_matched(chromkey.get_num_chroms(), false) {}

	// -1 for a name that the database does not have
	int find(const char *name, size_t len)
	{
		if (m_last_chromid != -2 && len == m_last.size() && !memcmp(name, m_last.data(), len))
			return m_last_chromid;
		m_last.assign(name, len);
		m_last_chromid = m_chromkey.find_chromid(m_last);
		if (m_last_chromid < 0)
			m_report.unknown.record(m_last);
		else if (!m_matched[m_last_chromid]) {
			m_matched[m_last_chromid] = true;
			++m_report.num_matched;
		}
		return m_last_chromid;
	}

private:
	const GenomeChromKey &m_chromkey;
	ImportReport         &m_report;
	vector<bool>          m_matched;
	string                m_last;
	int                   m_last_chromid{-2};
};

struct Field {
	char  *str;    // NUL-terminated
	size_t len;
};

// Splits a line at its tabs, in place. Returns the number of fields, of which up to max_fields are set.
static size_t split_tabs(char *line, size_t len, Field *fields, size_t max_fields)
{
	size_t num_fields = 0;
	char *end = line + len;

	while (1) {
		char *tab = (char *)memchr(line, '\t', end - line);
		char *field_end = tab ? tab : end;

		if (num_fields < max_fields) {
			*field_end = '\0';
			fields[num_fields] = Field{ line, (size_t)(field_end - line) };
		}
		++num_fields;
		if (!tab)
			return num_fields;
		line = tab + 1;
	}
}

bool is_tab_delimited_header(const string &line)
{
	string prefix;

	for (int i = 0; i < GInterval::NUM_COLS; ++i)
		prefix += string(GInterval::COL_NAMES[i]) + '\t';
	return !line.compare(0, prefix.size(), prefix);
}

void read_tab_delimited(TextLines &text, const char *wig_error, const GenomeChromKey &chromkey, RecordSorter &sorter,
                        ImportReport &report, RecordError &coord_error, RecordError &val_error)
{
	enum { VALUE = GInterval::NUM_COLS, NUM_FIELDS };

	const char *fname = text.name();
	const size_t num_columns = count(text.first_line().begin(), text.first_line().end(), '\t') + 1;
	ChromLookup chroms(chromkey, report);
	Field fields[NUM_FIELDS];
	int64_t lineno = text.first_lineno();
	int64_t val_error_start = 0;
	char *line, *endp;
	size_t len;
	bool terminated;

	while (text.next(line, len, terminated)) {
		// '\r' is dropped wherever it is
		if (memchr(line, '\r', len)) {
			len = remove(line, line + len, '\r') - line;
			line[len] = '\0';
		}
		if (!len)
			continue;

		int64_t prev_lineno = lineno;   // of the last line that was not empty
		lineno = text.lineno();

		size_t num_fields = split_tabs(line, len, fields, NUM_FIELDS);

		if (num_fields != num_columns)
			verror("Unrecognized format of file %s.\nWIG parser error: %s\nCSV parser error: File %s, line %" PRId64
			       ": expecting %zu columns, read %zu", fname, wig_error, fname, lineno, num_columns, num_fields);

		int chromid = chroms.find(fields[GInterval::CHROM].str, fields[GInterval::CHROM].len);

		if (chromid < 0)
			continue;

		int64_t start = strtoll(fields[GInterval::START].str, &endp, 10);
		if (*endp || start < 0) {
			coord_error.set(chromid, strprintf("File %s, line %" PRId64 ": invalid format of start coordinate", fname, lineno));
			continue;
		}

		int64_t end = strtoll(fields[GInterval::END].str, &endp, 10);
		if (*endp) {
			coord_error.set(chromid, strprintf("File %s, line %" PRId64 ": invalid format of end coordinate", fname, lineno));
			continue;
		}
		if (start >= end) {
			coord_error.set(chromid, strprintf("File %s, line %" PRId64 ": start coordinate exceeds or equals the end coordinate",
			                                   fname, lineno));
			continue;
		}

		int64_t chromsize = chromkey.get_chrom_size(chromid);
		if (end > chromsize) {
			if (report.first_clipped.empty())
				report.first_clipped = clipped_record(lineno, chromkey, chromid, start, end);
			if (start >= chromsize) {
				++report.num_dropped;
				continue;
			}
			++report.num_clipped;
			end = chromsize;
		}

		float val = numeric_limits<float>::quiet_NaN();
		if (fields[VALUE].len) {
			val = parse_double(fields[VALUE].str, &endp);
			// of the invalid values of a chromosome, that of the first interval is reported
			if (*endp && (chromid < val_error.chromid || (chromid == val_error.chromid && start < val_error_start))) {
				val_error.chromid = chromid;
				val_error.msg = strprintf("File %s, line %" PRId64 ", column %d: invalid value", fname, lineno, (int)VALUE);
				val_error_start = start;
			}
		}
		sorter.add(ImportRecord{ start, end, prev_lineno, chromid, val });
	}

	if (num_columns != NUM_FIELDS)
		verror("More than one value column appears in file %s", fname);
}

// The number that R's as.numeric() reads in a string. False if it is NA or NaN.
static bool as_number(const char *str, double &v)
{
	if (parse_plain_decimal(str, v))
		return true;
	while (isspace((unsigned char)*str))
		++str;
	if (!*str)
		return false;

	char *endp;

	v = R_strtod(str, &endp);
	while (isspace((unsigned char)*endp))
		++endp;
	return !*endp && !std::isnan(v);
}

void read_bed(TextLines &text, const GenomeChromKey &chromkey, RecordSorter &sorter, BedReport &report)
{
	enum { CHROM, START, END, NAME, SCORE, NUM_FIELDS };

	const char *fname = text.name();
	ChromLookup chroms(chromkey, report);
	Field fields[NUM_FIELDS];
	size_t num_columns = 0;
	bool bad_coord = false;
	char *line;
	size_t len;
	bool terminated;

	while (text.next(line, len, terminated)) {
		line[len] = '\0';
		if (!len || line[0] == '#' || !strncmp(line, "track", 5) || !strncmp(line, "browser", 7))
			continue;

		if (line[len - 1] == '\r' && !--len)
			continue;

		size_t num_fields = split_tabs(line, len, fields, NUM_FIELDS);

		num_columns = max(num_columns, num_fields);

		double start, end;

		if (num_fields <= END || !as_number(fields[START].str, start) || !as_number(fields[END].str, end)) {
			bad_coord = true;
			continue;
		}
		if (bad_coord)
			continue;

		Field &chrom = fields[CHROM];

		while (chrom.len && *chrom.str == ' ') {
			++chrom.str;
			--chrom.len;
		}
		while (chrom.len && chrom.str[chrom.len - 1] == ' ')
			--chrom.len;

		int chromid = chroms.find(chrom.str, chrom.len);

		if (chromid < 0)
			continue;

		// Records past the end of the chromosome are clipped to it, and those left empty, and the empty ones,
		// are dropped. A record that ends before it starts is an error.
		double chromsize = chromkey.get_chrom_size(chromid);
		bool empty = start == end;

		if (end > chromsize && start <= end) {
			if (start >= chromsize)
				empty = true;
			else if (!empty)
				++report.num_clipped;
			end = chromsize;
		}
		if (empty) {
			++report.num_empty;
			continue;
		}
		++report.num_kept;
		if (!report.error.empty())
			continue;

		if (!(fabs(start) < 9.2e18 && fabs(end) < 9.2e18)) {   // not an int64_t
			report.error = strprintf("Invalid format of interval at index %" PRIu64, report.num_kept);
			continue;
		}

		ImportRecord rec{ (int64_t)start, (int64_t)end, text.lineno(), chromid, 1 };

		try {
			GInterval(chromid, rec.start, rec.end, 0).verify(chromkey);
		} catch (TGLException &e) {
			report.error = e.msg();
			continue;
		}

		double score;

		if (num_fields > SCORE && as_number(fields[SCORE].str, score))
			rec.val = score;
		sorter.add(rec);
	}

	if (!num_columns)
		verror("BED file %s appears to be empty or contains no data intervals", fname);
	if (num_columns <= END)
		verror("BED file %s appears to be malformed (less than 3 columns)", fname);
	if (bad_coord)
		verror("Non-numeric coordinates detected in BED file %s", fname);
}
