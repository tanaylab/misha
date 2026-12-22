/*
 * GenomeChromKey.cpp
 *
 * The aliases file of a database, <groot>/chrom_aliases.tsv
 */

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <sys/stat.h>

#include "GenomeChromKey.h"

void GenomeChromKey::set_aliases_file(const string &path)
{
	m_aliases_file = std::make_shared<AliasesFile>(path);
}

const GenomeChromKey::Name2id &GenomeChromKey::file_aliases() const
{
	AliasesFile &file = *m_aliases_file;
	std::call_once(file.read, [this, &file]() { read_aliases_file(file); });
	if (!file.warning.empty() && !file.warned.load())
		report_aliases_file_warning(file);
	return file.alias2id;
}

// Not reported here: R reads the same file when the database is opened (.compute_chrom_aliases) and
// reports what it finds wrong in it then
void GenomeChromKey::report_aliases_file_warning(AliasesFile &file) const
{
	file.warned = true;
}

namespace {

bool is_blank(const string &line)
{
	return line.find_first_not_of(' ') == string::npos;
}

// The position of the double quote that closes the field quoted at `open` in text: the first one
// after it that is followed by a tab or by the end of the text (spaces between allowed); npos if
// none does
size_t closing_quote(const string &text, size_t open)
{
	for (size_t quote = open;;) {
		quote = text.find('"', quote + 1);
		if (quote == string::npos)
			return quote;
		size_t after = text.find_first_not_of(' ', quote + 1);
		if (after == string::npos || text[after] == '\t')
			return quote;
	}
}

// The records of a file as data.table::fread reads them. A line ends at "\n", with the "\r"s
// before it ("\r\n"), and, in a file whose first line ends with a "\r" alone, also at a "\r"
// (elsewhere such a "\r" is part of a field). A record is a line, or several when a field opens
// a double quote that the line does not close and a later one does: the first double quote after
// it, followed by a tab or by the end of its line. The record then holds the line ends in between,
// in the field. A quote that no line within MAX_SPAN_LINES closes so, or that another quote follows
// before, stays a character of its field (a quote that does not close).
class Records {
public:
	explicit Records(FILE *fp) : m_fp(fp) {}
	~Records() { free(m_buf); }
	Records(const Records &) = delete;
	Records &operator=(const Records &) = delete;

	// The next record and the number of its first line; false at the end of the file
	bool next(string &record, uint64_t &lineno);

private:
	struct Line {
		string text, end;   // the line, and its line end ("" at the end of the file)
	};
	static const size_t MAX_SPAN_LINES = 10000;
	static const size_t MAX_SPAN_BYTES = 1 << 20;

	// The i-th line not taken yet; false past the end of the file
	bool peek(size_t i, Line *&line);
	// Reads the lines up to the next "\n"; false at the end of the file
	bool read();

	FILE *m_fp;
	char *m_buf{nullptr};
	size_t m_cap{0};
	bool m_first{true};
	bool m_lone_cr{false};      // a "\r" alone ends a line
	std::deque<Line> m_lines;   // the lines read and not taken
	uint64_t m_taken{0};        // the lines taken
};

bool Records::read()
{
	ssize_t len = getline(&m_buf, &m_cap, m_fp);
	if (len < 0)
		return false;
	string raw(m_buf, len);
	if (m_first) {
		m_first = false;
		if (!raw.compare(0, 3, "\xEF\xBB\xBF"))
			raw.erase(0, 3);
		// (the first line end of the file decides, as in fread)
		size_t cr = raw.find('\r');
		if (cr != string::npos) {
			size_t after = raw.find_first_not_of('\r', cr);
			m_lone_cr = after == string::npos || raw[after] != '\n';
		}
	}
	const bool newline = !raw.empty() && raw.back() == '\n';
	if (newline)
		raw.pop_back();
	const string end_of_raw = newline ? "\n" : "";
	if (!m_lone_cr) {
		size_t end = raw.size();
		while (end > 0 && raw[end - 1] == '\r')
			--end;
		m_lines.push_back({raw.substr(0, end), raw.substr(end) + end_of_raw});
		return true;
	}
	for (size_t start = 0;;) {
		size_t cr = raw.find('\r', start);
		if (cr == string::npos) {
			m_lines.push_back({raw.substr(start), end_of_raw});
			break;
		}
		if (cr + 1 == raw.size() && newline) {
			m_lines.push_back({raw.substr(start, cr - start), "\r\n"});
			break;
		}
		m_lines.push_back({raw.substr(start, cr - start), "\r"});
		start = cr + 1;
		if (start == raw.size() && !newline)
			break;
	}
	return true;
}

bool Records::peek(size_t i, Line *&line)
{
	while (m_lines.size() <= i) {
		if (!read())
			return false;
	}
	line = &m_lines[i];
	return true;
}

bool Records::next(string &record, uint64_t &lineno)
{
	Line *line;
	if (!peek(0, line))
		return false;
	lineno = m_taken + 1;
	record = line->text;
	string end = line->end;     // the line end of the record's last line
	size_t taken = 1;
	// the fields, looking for a quote that the record's last line opens and does not close
	for (size_t pos = 0;;) {
		size_t start = record.find_first_not_of(' ', pos);
		if (start == string::npos)
			break;
		if (record[start] == '"') {
			size_t close = closing_quote(record, start);
			if (close == string::npos && record.find('"', start + 1) == string::npos && !end.empty()) {
				string joined = record + end;
				for (size_t k = taken; k < taken + MAX_SPAN_LINES && joined.size() <= MAX_SPAN_BYTES; ++k) {
					Line *later;
					if (!peek(k, later))
						break;
					size_t quote = later->text.find('"');
					if (quote == string::npos) {
						if (later->end.empty())
							break;
						joined += later->text + later->end;
						continue;
					}
					size_t after = later->text.find_first_not_of(' ', quote + 1);
					if (after != string::npos && later->text[after] != '\t')
						break;
					close = joined.size() + quote;
					joined += later->text;
					record.swap(joined);
					end = later->end;
					taken = k + 1;
					break;
				}
			}
			if (close != string::npos) {
				size_t tab = record.find('\t', close + 1);
				if (tab == string::npos)
					break;
				pos = tab + 1;
				continue;
			}
		}
		size_t tab = record.find('\t', start);
		if (tab == string::npos)
			break;
		pos = tab + 1;
	}
	for (size_t i = 0; i < taken; ++i)
		m_lines.pop_front();
	m_taken += taken;
	return true;
}

// The fields of a line as R's data.table::fread reads them: separated by tabs, each without the
// spaces around it, and a field that starts with a double quote is what is up to the quote that
// ends it (one followed by a tab or by the end of the line), tabs included. A field whose quote is
// not closed keeps it, and *unclosed is set. The strings of *fields are reused (a file has millions
// of lines), so its size is the number of fields of the line.
void split_fields(const string &line, vector<string> &fields, bool *unclosed)
{
	size_t n = 0;
	auto add = [&fields, &n](const string &src, size_t pos, size_t len) {
		if (n == fields.size())
			fields.emplace_back();
		fields[n++].assign(src, pos, len);
	};

	size_t pos = 0;
	for (;;) {
		size_t start = pos;
		while (start < line.size() && line[start] == ' ')
			++start;
		if (start < line.size() && line[start] == '"') {
			size_t quote = closing_quote(line, start);
			if (quote != string::npos) {
				add(line, start + 1, quote - start - 1);
				size_t next = line.find('\t', quote + 1);
				if (next == string::npos)
					break;
				pos = next + 1;
				continue;
			}
			*unclosed = true;
		}
		size_t next = line.find('\t', start);
		size_t end = next == string::npos ? line.size() : next;
		while (end > start && line[end - 1] == ' ')
			--end;
		add(line, start, end - start);
		if (next == string::npos)
			break;
		pos = next + 1;
	}
	fields.resize(n);
}

int column(const vector<string> &header, const char *name)
{
	for (size_t i = 0; i < header.size(); ++i) {
		if (header[i] == name)
			return (int)i;
	}
	return -1;
}

}  // namespace

// The format R's .compute_chrom_aliases reads (with data.table::fread): tab-separated
// fields (split_fields) under a header line, which names the columns. Two layouts:
//   - "canonical", "alias" and "source" columns (written by gdb_build_genome): each row maps its
//     alias to its canonical name;
//   - "canonical" and any of "refseqAccession", "genbankAccession", "sequenceName" and
//     "chrName" (written by the NCBI builds of misha before 5.6.30): each of those maps to the
//     canonical name of its row, the earlier column of the list winning over a later one.
// Other columns are not read, and a file without a "canonical" column or any alias column adds
// no aliases. A row adds its aliases when its canonical name is a chromosome of the database
// (as its chrom_sizes.txt names it, with the "chr" prefix of a per-chromosome database). An empty
// alias, or one that is a chromosome name or an alias of add_chrom_alias, is skipped, and of the
// rows that give the same alias the first one wins. As fread finds the table, the header is the
// first line with as many fields as the line after it (a UTF-8 byte order mark and blank lines
// before it are skipped), and the rows end at the first blank line or at the first line whose
// number of fields differs from the header's: the rows after it are not read, with a warning. A
// quote that does not close is a warning too. A file that cannot be read adds no aliases, as in R.
void GenomeChromKey::read_aliases_file(AliasesFile &file) const
{
	FILE *fp = fopen(file.path.c_str(), "r");
	if (!fp)
		return;

	Records records(fp);
	uint64_t lineno = 0;        // the number of the first line of the record in `line`
	string line;
	bool pushed_back = false;

	// the next record (Records); false at the end of the file
	auto next_line = [&]() {
		if (pushed_back) {
			pushed_back = false;
			return true;
		}
		return records.next(line, lineno);
	};

	vector<string> header;
	vector<string> fields;
	bool unclosed = false;  // a field opened a double quote and did not close it
	while (next_line()) {
		if (is_blank(line))
			continue;
		split_fields(line, fields, &unclosed);
		if (header.empty()) {
			header.swap(fields);
			continue;
		}
		if (fields.size() == header.size()) {
			pushed_back = true;
			break;
		}
		header.swap(fields);    // the line before was not the header
	}

	if (header.empty()) {
		fclose(fp);
		file.warning = file.path + " is empty: it adds no chromosome aliases";
		return;
	}

	int canonical_col = column(header, "canonical");
	vector<int> alias_cols;
	if (column(header, "alias") >= 0 && column(header, "source") >= 0)
		alias_cols.push_back(column(header, "alias"));
	else {
		for (const char *name : { "refseqAccession", "genbankAccession", "sequenceName", "chrName" }) {
			if (column(header, name) >= 0)
				alias_cols.push_back(column(header, name));
		}
	}

	if (canonical_col < 0 || alias_cols.empty()) {
		fclose(fp);
		return;
	}

	// a guess of the number of rows, from the size of the file
	struct stat st;
	if (!fstat(fileno(fp), &st))
		file.alias2id.reserve(st.st_size / 32);

	// the aliases of the columns after the first one, added once all the rows are read
	vector<vector<pair<string, int>>> later_cols(alias_cols.size() - 1);
	uint64_t blank_line = 0;

	auto add = [this, &file](const string &alias, int id) {
		if (alias.empty() || m_name2id.count(alias) || m_alias2id.count(alias))
			return;
		file.alias2id.emplace(alias, id);
	};

	while (next_line()) {
		if (is_blank(line)) {
			if (!blank_line)
				blank_line = lineno;
			continue;
		}
		if (blank_line) {
			file.warning = file.path + ": line " + to_string(blank_line) +
				" is blank, so the chromosome aliases after it are not read";
			break;
		}

		split_fields(line, fields, &unclosed);
		if (fields.size() != header.size()) {
			file.warning = file.path + ": line " + to_string(lineno) + " has " + to_string(fields.size()) +
				" fields where the header line has " + to_string(header.size()) +
				", so the chromosome aliases from it on are not read";
			break;
		}

		Name2id::const_iterator icanonical = m_name2id.find(fields[canonical_col]);
		if (icanonical == m_name2id.end())
			continue;
		add(fields[alias_cols[0]], icanonical->second);
		for (size_t i = 1; i < alias_cols.size(); ++i)
			later_cols[i - 1].emplace_back(fields[alias_cols[i]], icanonical->second);
	}

	for (const auto &col : later_cols) {
		for (const auto &alias : col)
			add(alias.first, alias.second);
	}

	if (file.warning.empty() && unclosed)
		file.warning = file.path + ": a field opens a double quote that does not close, so the field is read with the quote";

	fclose(fp);
}
