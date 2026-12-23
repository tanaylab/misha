#ifndef WIG_H_
#define WIG_H_

#include <cinttypes>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include "GenomeChromKey.h"
#include "TGLException.h"
#include "TrackImport.h"

using namespace std;

//----------------------------------------------------------------------------
// Wig class reads a file in WIG or BedGraph formats from start to end, and passes its records on as it
// reads them.
//
// The records of a chromosome must be together, sorted, and must not overlap. A record that runs past the end
// of its chromosome is clipped to it, and one that starts at or past the end is dropped. Records on
// chromosomes that the database lacks are skipped, once their line is parsed.
//
// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!

class Wig {
public:
	// The errors that read() throws of type Wig: the text is not that of a WIG / BedGraph file
	enum Errors { INVALID_FORMAT, BAD_START, BAD_STEP, BAD_SPAN, BAD_VAL, BAD_COORD };

	Wig(TextLines &text, const GenomeChromKey &chromkey, RecordSink &sink, ImportReport &report) :
		m_text(text), m_chromkey(chromkey), m_sink(sink), m_report(report), m_seen(chromkey.get_num_chroms(), false) {}

	// Reads the file. The errors of single records do not end the reading: see get_error(). No record is
	// passed on after the first of them.
	void read();

	// The error of records that are not intervals, whose span exceeds the step, or that overlap. Empty if
	// there is none.
	const string &get_error() const { return m_overlap.chromid < m_bad_record.chromid ? m_overlap.msg : m_bad_record.msg; }

private:
	enum { CHROM_FIELD, START_FIELD, STEP_FIELD, SPAN_FIELD, NUM_FIELDS };
	enum Section { NONE, FIXED_STEP, VAR_STEP, BEDGRAPH };

	// A field of the line being parsed: NUL-terminated in the line buffer. len is its full
	// length, which a NUL byte inside the field makes longer than strlen(str).
	struct Field {
		char  *str;
		size_t len;

		bool operator==(const char *s) const { return len == strlen(s) && !memcmp(str, s, len); }
		bool starts_with(const string &prefix) const { return len >= prefix.size() && !memcmp(str, prefix.data(), prefix.size()); }
	};

	static string FIELDS_STRS[NUM_FIELDS];

	TextLines            &m_text;
	const GenomeChromKey &m_chromkey;
	RecordSink           &m_sink;
	ImportReport         &m_report;
	vector<Field>         m_fields;

	vector<bool>          m_seen;                 // the database's chromosomes that the file named
	string                m_last_chrom;           // the last name looked up and its id
	int                   m_last_chromid{-1};
	bool                  m_has_last_chrom{false};

	// The chromosome of the records being read, -1 for one the database does not have
	int                   m_chromid{-1};
	int64_t               m_chromsize{0};
	int64_t               m_last_end{0};          // of the previous record of the chromosome

	RecordError           m_bad_record;
	RecordError           m_overlap;

	void split_fields(char *line, size_t len);
	void parse_line(int64_t lineno, Section &section, int64_t &start, int64_t &step, int64_t &span);
	void set_chrom(const char *chrom);
	void add(int64_t start, int64_t end, float val, int64_t lineno);

	const char *fname() const { return m_text.name(); }

	int64_t str2span(const char *str, int64_t lineno);
	int64_t str2step(const char *str, int64_t lineno);
	int64_t str2start(const char *str, int64_t lineno);
	int64_t str2coord(const char *str, int64_t base, int64_t lineno);
	float   str2val(const char *str, int64_t lineno);
};


//-------------------------------------IMPLEMENTATION -----------------------------------------

inline int64_t Wig::str2span(const char *str, int64_t lineno)
{
	char *endptr;
	int64_t span = strtoll(str, &endptr, 10);
	if (*endptr || span < 1)
		TGLError<Wig>(BAD_SPAN, "WIG file %s, line %" PRId64 ": invalid value of span", fname(), lineno);
	return span;
}

inline int64_t Wig::str2step(const char *str, int64_t lineno)
{
	char *endptr;
	int64_t step = strtoll(str, &endptr, 10);
	if (*endptr || step < 1)
		TGLError<Wig>(BAD_STEP, "WIG file %s, line %" PRId64 ": invalid value of step", fname(), lineno);
	return step;
}

inline int64_t Wig::str2start(const char *str, int64_t lineno)
{
	char *endptr;
	int64_t start = strtoll(str, &endptr, 10);
	if (*endptr || start < 1)
		TGLError<Wig>(BAD_START, "WIG file %s, line %" PRId64 ": invalid value of start", fname(), lineno);
	return start - 1;
}

inline int64_t Wig::str2coord(const char *str, int64_t base, int64_t lineno)
{
	char *endptr;
	int64_t coord = strtoll(str, &endptr, 10);
	if (*endptr || coord < base)
		TGLError<Wig>(BAD_COORD, "WIG file %s, line %" PRId64 ": invalid coordinate", fname(), lineno);
	return coord - base;
}

inline float Wig::str2val(const char *str, int64_t lineno)
{
	char *endptr;
	float val = parse_double(str, &endptr);
	if (*endptr)
		TGLError<Wig>(BAD_VAL, "WIG file %s, line %" PRId64 ": invalid value", fname(), lineno);
	return val;
}

#endif /* WIG_H_ */
