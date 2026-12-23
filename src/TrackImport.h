#ifndef TRACKIMPORT_H_
#define TRACKIMPORT_H_

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include <zlib.h>

#include "GenomeChromKey.h"
#include "UnknownChroms.h"

using namespace std;

//----------------------------------------------------------------------------
// The readers of gtrack.import. Each reads its file from start to end, a block at a time, and passes the
// records on as it reads them, so that the memory does not depend on the size of the file.
// Wig.h has the reader of WIG / bedGraph text, and BigWig.h that of bigWig files.

// Takes the records of an imported file. Those of a chromosome come together, sorted by start (then by end)
// and within the chromosome; the chromosomes come in any order.
class RecordSink {
public:
	virtual ~RecordSink() {}
	virtual void add(int chromid, int64_t start, int64_t end, float val) = 0;
};

// The error of a record on one of the database's chromosomes. Of several, the import reports that of the
// first chromosome of the database, and on it the first in the file.
struct RecordError {
	int    chromid{INT32_MAX};
	string msg;

	void set(int _chromid, const string &_msg)
	{
		if (_chromid < chromid) {
			chromid = _chromid;
			msg = _msg;
		}
	}
	bool empty() const { return chromid == INT32_MAX; }
};

// What a reader found in a file besides the records it passed on
struct ImportReport {
	UnknownChroms unknown;          // chromosomes the database does not have
	uint64_t      num_matched{0};   // chromosomes it has
	uint64_t      num_clipped{0};   // records past the end of their chromosome: clipped to it, or
	uint64_t      num_dropped{0};   // dropped (starting at or past it)
	string        first_clipped;    // the first of those in the file
};

// The lines of a text file, read a block at a time
class TextLines {
public:
	TextLines() {}
	~TextLines() { close(); }

	TextLines(const TextLines &) = delete;
	TextLines &operator=(const TextLines &) = delete;

	// Opens a file. name is what messages call it. If command is not NULL, the text is the output of
	// that shell command, which unzips the file. A BED file may be gzipped whatever its name: it is unzipped
	// as it is read.
	void open(const char *filename, const char *name, const char *command, bool is_bed);

	// The next line, without its '\n', and whether it had one (the last line of a file may not). It can be
	// overwritten, and so can line[len]. Returns false at the end of the file.
	bool next(char *&line, size_t &len, bool &terminated)
	{
		// most calls: the line is in the buffer
		if (m_first_lineno && m_pos < m_end) {
			line = m_buf.data() + m_pos;

			char *nl = (char *)memchr(line, '\n', m_end - m_pos);

			if (nl) {
				len = nl - line;
				terminated = true;
				m_pos += len + 1;
				++m_lineno;
				return true;
			}
		}
		return read_line(line, len, terminated);
	}

	// The number of the lines returned so far
	int64_t lineno() const { return m_lineno; }

	// The first line that is not empty, without its '\r's, and its number (0 before it was returned)
	const string &first_line() const { return m_first_line; }
	int64_t first_lineno() const { return m_first_lineno; }

	const char *name() const { return m_name.c_str(); }

	// Reads what is left of a compressed file, and fails if the file is not whole. To be called after the
	// last line, and also when the text is in error, as text cut short usually is.
	void verify_unzipped();

private:
	string       m_name;
	FILE        *m_fp{NULL};
	bool         m_is_command{false};
	gzFile       m_gz{NULL};

	// [m_pos, m_end) is the part of the buffer not returned yet
	vector<char> m_buf;
	size_t       m_pos{0};
	size_t       m_end{0};
	bool         m_eof{false};
	int64_t      m_lineno{0};
	string       m_first_line;
	int64_t      m_first_lineno{0};

	size_t read(char *buf, size_t size);
	bool   read_line(char *&line, size_t &len, bool &terminated);
	void   close();
};

// A record of a file whose records may come in any order
struct ImportRecord {
	int64_t start;
	int64_t end;
	int64_t line;      // increases along the file
	int     chromid;
	float   val;
};

// Holds the records of a file whose records may come in any order, and returns them sorted by chromosome and
// start (for a dense track of a BED file, then by end). Up to max_in_memory records are held in memory; more
// go to a temporary file in tmpdir, sizeof(ImportRecord) = 32 bytes each.
class RecordSorter {
public:
	enum Format { TAB_DELIMITED, BED_SPARSE, BED_DENSE };

	RecordSorter(const char *tmpdir, Format format, size_t max_in_memory) :
		m_tmpdir(tmpdir), m_by_end(format == BED_DENSE), m_by_chrom(format == TAB_DELIMITED), m_max_in_memory(max_in_memory) {}
	~RecordSorter();

	RecordSorter(const RecordSorter &) = delete;
	RecordSorter &operator=(const RecordSorter &) = delete;

	void add(const ImportRecord &rec)
	{
		if (m_records.size() >= m_max_in_memory)
			write_run();
		m_records.push_back(rec);
	}

	// Whether the records did not fit in memory. Records that are equal in the order then come in the order
	// of the file. Otherwise they come in the order in which the import has always sorted them: that of
	// std::sort(), over the records of a chromosome of a tab-delimited file, and over all those of a BED file.
	bool spilled() const { return !m_runs.empty(); }

	// To be called once, after the last add(). Then next() returns the records, NULL after the last one.
	void sort();
	const ImportRecord *next();

private:
	// A sorted run in the temporary file, and the part of it that is in memory
	struct Run {
		int64_t              offset;     // in the file, of the records not read yet
		size_t               left;       // their number
		vector<ImportRecord> records;
		size_t               pos{0};
	};

	string               m_tmpdir;
	bool                 m_by_end;
	bool                 m_by_chrom;     // each chromosome is sorted by itself
	size_t               m_max_in_memory;
	vector<ImportRecord> m_records;
	size_t               m_pos{0};
	FILE                *m_fp{NULL};
	vector<Run>          m_runs;
	vector<size_t>       m_heap;       // the runs, by their next record

	bool less(const ImportRecord &a, const ImportRecord &b) const;
	bool run_after(size_t a, size_t b) const;
	void write_run();
	bool fill(Run &run);
};

// Reads the rest of a tab-delimited file, after its header, which is text.first_line(), into sorter. Throws
// the error of a line with a wrong number of columns, quoting wig_error, why the file is not a WIG file, and
// of a file with several value columns. coord_error is set to that of a record that is not an interval,
// val_error to that of a value that is not a number.
void read_tab_delimited(TextLines &text, const char *wig_error, const GenomeChromKey &chromkey, RecordSorter &sorter,
                        ImportReport &report, RecordError &coord_error, RecordError &val_error);

// Whether line is the header of a tab-delimited file: chrom, start, end and one more column at least
bool is_tab_delimited_header(const string &line);

// What read_bed() finds
struct BedReport : ImportReport {
	uint64_t num_empty{0};    // records that are empty, or left so by the chromosome end: dropped
	uint64_t num_kept{0};
	string   error;           // of the first record that is not an interval
	bool     integer_chroms{true};   // all the chromosome names are digits
	bool     leading_zeros{false};   // some of them start with a 0
};

// Reads a BED file into sorter. Throws the errors of the file as a whole: no records, less than 3 columns,
// coordinates that are not numbers. With strip_zeros, the leading zeros of chromosome names are ignored.
void read_bed(TextLines &text, const GenomeChromKey &chromkey, bool strip_zeros, RecordSorter &sorter, BedReport &report);

// "line N: (chrom, start, end), chromosome size N", for ImportReport::first_clipped
string clipped_record(int64_t lineno, const GenomeChromKey &chromkey, int chromid, int64_t start, int64_t end);

// Reads a decimal number without an exponent as strtod() reads it. Returns its end, or NULL, for strtod() to
// read the string, if it is not one or is too long.
inline const char *parse_plain_decimal(const char *str, double &v)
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

// strtod(), faster for a plain decimal number
inline double parse_double(const char *str, char **endp)
{
	double v;
	const char *end = parse_plain_decimal(str, v);

	if (!end)
		return strtod(str, endp);
	*endp = (char *)end;
	return v;
}

[[gnu::format(printf, 1, 2)]] string strprintf(const char *fmt, ...);

#endif /* TRACKIMPORT_H_ */
