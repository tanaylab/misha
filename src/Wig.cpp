#include <algorithm>
#include <cinttypes>

#include "port.h"
#include "Wig.h"

string Wig::FIELDS_STRS[NUM_FIELDS] = { "chrom=", "start=", "step=", "span=" };

// The characters that separate fields: isspace() of the C locale ('\n' ends a line, and '\r' is
// removed before a line is split)
static const struct SpaceChars {
	bool is[256];

	SpaceChars() {
		memset(is, 0, sizeof(is));
		is[(unsigned char)' '] = is[(unsigned char)'\t'] = is[(unsigned char)'\v'] = is[(unsigned char)'\f'] = true;
	}
} s_space;

// Splits a line into m_fields, in place
void Wig::split_fields(char *line, size_t len)
{
	m_fields.clear();

	// '\r' is dropped wherever it is, not only before '\n'
	if (memchr(line, '\r', len))
		len = std::remove(line, line + len, '\r') - line;

	char *p = line;
	char *end = line + len;
	bool trailing_space = len && s_space.is[(unsigned char)line[len - 1]];

	while (1) {
		while (p < end && s_space.is[(unsigned char)*p])
			++p;
		if (p == end)
			break;
		char *field = p;
		while (p < end && !s_space.is[(unsigned char)*p])
			++p;
		m_fields.push_back(Field{ field, (size_t)(p - field) });
		*p = '\0';  // a separator, the '\n' or the byte after the last line
		if (p < end)
			++p;
	}
	// As split_line_by_space_chars: space after the last field adds one empty field
	if (!m_fields.empty() && trailing_space) {
		*end = '\0';
		m_fields.push_back(Field{ end, 0 });
	}
}

// a + b for a, b >= 0, capped at INT64_MAX: a record that far is past the chromosome end and dropped
static inline int64_t add_capped(int64_t a, int64_t b)
{
	return b > INT64_MAX - a ? INT64_MAX : a + b;
}

// Starts the records of a chromosome. Consecutive records nearly always name the same one: the last name
// is looked up once.
void Wig::set_chrom(const char *chrom)
{
	size_t len = strlen(chrom);

	if (!m_has_last_chrom || len != m_last_chrom.size() || memcmp(chrom, m_last_chrom.data(), len)) {
		m_last_chrom.assign(chrom, len);
		m_last_chromid = m_chromkey.find_chromid(m_last_chrom);
		m_has_last_chrom = true;
		if (m_last_chromid < 0)
			m_report.unknown.record(m_last_chrom);
	}

	if (m_last_chromid == m_chromid)
		return;

	// a block of a chromosome that resumes after another one, known or not, is out of order
	m_chromid = m_last_chromid;
	if (m_chromid < 0)
		return;
	if (m_seen[m_chromid])
		TGLError<Wig>(INVALID_FORMAT, "Invalid format of WIG file %s: file is not sorted by chromosomes", fname());
	m_seen[m_chromid] = true;
	++m_report.num_matched;
	m_chromsize = m_chromkey.get_chrom_size(m_chromid);
	m_last_end = 0;
}

inline void Wig::add(int64_t start, int64_t end, float val, int64_t lineno)
{
	if (end > m_chromsize) {
		if (m_report.first_clipped.empty())
			m_report.first_clipped = clipped_record(lineno, m_chromkey, m_chromid, start, end);
		if (start >= m_chromsize) {
			++m_report.num_dropped;
			return;
		}
		++m_report.num_clipped;
		end = m_chromsize;
	}
	if (start < m_last_end && m_chromid < m_overlap.chromid)
		m_overlap.set(m_chromid, string("Invalid format of WIG file ") + fname() + ": file contains overlapping intervals");
	m_last_end = end;
	if (m_overlap.empty() && m_bad_record.empty())
		m_sink.add(m_chromid, start, end, val);
}

void Wig::read()
{
	Section section = NONE;   // of the last header, or the last BedGraph record
	int64_t start = 0;        // of the next value of a fixedStep section
	int64_t step = 0;
	int64_t span = 0;
	char *line;
	size_t len;
	bool terminated;

	while (m_text.next(line, len, terminated)) {
		// A number alone on a line of a fixedStep section: all the lines but a few of a per-base file
		if (section == FIXED_STEP && len && ((*line >= '0' && *line <= '9') || *line == '-' || *line == '.')) {
			char *endptr;

			line[len] = '\0';
			float val = parse_double(line, &endptr);
			if (endptr == line + len) {
				if (m_chromid >= 0) {
					add(start, add_capped(start, span), val, m_text.lineno());
					start = add_capped(start, step);
				}
				continue;
			}
		}

		split_fields(line, len);

		// Empty lines and UCSC header lines
		if (m_fields.empty() || m_fields[0] == "track" || m_fields[0] == "browser" || m_fields[0].str[0] == '#')
			continue;
		parse_line(m_text.lineno(), section, start, step, span);
	}
}

void Wig::parse_line(int64_t lineno, Section &section, int64_t &start, int64_t &step, int64_t &span)
{
	const vector<Field> &fields = m_fields;

	if (fields[0] == "variableStep") {
		if (fields.size() < 2 || fields.size() > 3 ||
				!fields[1].starts_with(FIELDS_STRS[CHROM_FIELD]) ||
				(fields.size() == 3 && !fields[2].starts_with(FIELDS_STRS[SPAN_FIELD])))
			TGLError<Wig>(INVALID_FORMAT, "Invalid format of WIG file %s, line %" PRId64, fname(), lineno);

		span = fields.size() == 3 ? str2span(fields[2].str + FIELDS_STRS[SPAN_FIELD].length(), lineno) : 1;
		section = VAR_STEP;
		set_chrom(fields[1].str + FIELDS_STRS[CHROM_FIELD].length());
		return;
	}

	if (fields[0] == "fixedStep") {
		if (fields.size() < 4 || fields.size() > 5 ||
				!fields[1].starts_with(FIELDS_STRS[CHROM_FIELD]) ||
				!fields[2].starts_with(FIELDS_STRS[START_FIELD]) ||
				!fields[3].starts_with(FIELDS_STRS[STEP_FIELD]) ||
				(fields.size() == 5 && !fields[4].starts_with(FIELDS_STRS[SPAN_FIELD])))
			TGLError<Wig>(INVALID_FORMAT, "Invalid format of WIG file %s, line %" PRId64, fname(), lineno);

		start = str2start(fields[2].str + FIELDS_STRS[START_FIELD].length(), lineno);
		step = str2step(fields[3].str + FIELDS_STRS[STEP_FIELD].length(), lineno);
		span = fields.size() == 5 ? str2span(fields[4].str + FIELDS_STRS[SPAN_FIELD].length(), lineno) : 1;
		section = FIXED_STEP;
		set_chrom(fields[1].str + FIELDS_STRS[CHROM_FIELD].length());
		if (m_chromid >= 0 && span > step)
			m_bad_record.set(m_chromid, strprintf("Invalid format of WIG file %s, line %" PRId64 ": span exceeds step", fname(), lineno));
		return;
	}

	if (fields.size() == 1) {
		float val = str2val(fields[0].str, lineno);

		if (section != FIXED_STEP)
			TGLError<Wig>(INVALID_FORMAT, "Invalid format of WIG file %s, line %" PRId64 ": value is not preceeded by fixedStep header",
					fname(), lineno);
		if (m_chromid >= 0) {
			add(start, add_capped(start, span), val, lineno);
			start = add_capped(start, step);
		}
		return;
	}

	if (fields.size() == 2) {
		int64_t coord = str2coord(fields[0].str, 1, lineno);
		float val = str2val(fields[1].str, lineno);

		if (section != VAR_STEP)
			TGLError<Wig>(INVALID_FORMAT, "Invalid format of WIG file %s, line %" PRId64 ": value is not preceeded by variableStep header",
					fname(), lineno);
		if (m_chromid >= 0)
			add(coord, add_capped(coord, span), val, lineno);
		return;
	}

	// Treat 4 fields as bedGraph regardless of chrom-name prefix: the contig names of many genomes
	// (Ensembl-style, non-mammalian, etc.) don't start with chr.
	//
	// We still need to distinguish a real bedGraph row from a malformed WIG line that happens to split
	// into 4 tokens (e.g. a value glued onto a fixedStep header by missing newlines: "0.5fixedStep
	// chrom=X start=1 step=1"). Such lines carry "=" inside their fields; a real bedGraph row never does.
	bool looks_like_bedgraph = fields.size() == 4;

	for (size_t i = 0; i < fields.size() && looks_like_bedgraph; ++i) {
		if (memchr(fields[i].str, '=', fields[i].len))
			looks_like_bedgraph = false;
	}
	if (!looks_like_bedgraph)
		TGLError<Wig>(INVALID_FORMAT, "Invalid format of WIG file %s, line %" PRId64, fname(), lineno);

	int64_t rec_start = str2coord(fields[1].str, 0, lineno);
	int64_t rec_end = str2coord(fields[2].str, 0, lineno);
	float val = str2val(fields[3].str, lineno);

	section = BEDGRAPH;
	set_chrom(fields[0].str);
	if (m_chromid < 0)
		return;
	if (rec_start >= rec_end)
		m_bad_record.set(m_chromid, strprintf("WIG file %s, line %" PRId64 ": start coordinate exceeds end coordinate", fname(), lineno));
	else
		add(rec_start, rec_end, val, lineno);
}
