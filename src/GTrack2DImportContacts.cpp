#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <unistd.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <fstream>
#include <map>
#include <numeric>
#include <sstream>
#include <unordered_map>

#include "ConfigurationDefaults.h"
#include "HashFunc.h"
#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"
#include "strutil.h"

#include "GenomeTrackRects.h"
#include "GenomeTrackSparse.h"
#include "GTrack2DImport.h"
#include "TextChunkReader.h"

using namespace std;
using namespace rdb;

// The checks of the 1D importers (GenomeTrackImportWig.cpp)
void verify_chroms_matched(const GenomeChromKey &chromkey, const char *fname, const UnknownChroms &unknown, uint64_t num_matched, SEXP envir);
void report_skipped_chroms(const char *fname, const UnknownChroms &unknown, uint64_t num_matched, SEXP envir);

typedef pair<uint32_t, uint32_t> Chrom_pair;

class Contact_chrom_files : public unordered_map<Chrom_pair, BufferedFile *> {
public:
	Contact_chrom_files() : unordered_map<Chrom_pair, BufferedFile *>() {}

	~Contact_chrom_files() {
		for (iterator ifile = begin(); ifile != end(); ++ifile)
			delete ifile->second;
	}

	// The intermediate file of a chromosome pair, opened the first time it is asked for
	BufferedFile &get(const string &dirname, int chromid1, int chromid2, int kid) {
		iterator ifile = find(Chrom_pair(chromid1, chromid2));

		if (ifile == end()) {
			string filename = pair_file_name(dirname, chromid1, chromid2, kid);

			ifile = insert(make_pair(Chrom_pair(chromid1, chromid2), new BufferedFile())).first;
			if (ifile->second->open(filename.c_str(), "wb"))
				verror("Writing an intermediate file %s: %s\n", filename.c_str(), strerror(errno));
		}
		return *ifile->second;
	}

	// Closes the files and checks: a kid ends without unwinding, and the last buffered writes can still fail.
	// It also keeps the number of open files low for the next stage.
	void close() {
		for (iterator ifile = begin(); ifile != end(); ++ifile) {
			if (ifile->second->close())
				verror("Writing an intermediate file %s: %s\n", ifile->second->file_name().c_str(), strerror(errno));
		}
	}
};

// The largest fend id accepted
static const int64_t MAX_FEND_ID = INT32_MAX;

// The chromosome and coordinate of each fend, by fend id. Held in arrays indexed by the id (12 bytes an id)
// while the ids are dense enough, as real fends files number their fends 1..N; once an id would make the
// arrays too sparse for the number of fends (ids near 1e9 would take 12 GB), in a hash table, and back in
// arrays as soon as the fends added since make the ids dense again (a file not sorted by id can start with
// large ids). The two thresholds differ by a factor of 2, so that the number of fends at least doubles
// between two switches: each switch copies every fend.
class FendIndex {
public:
	enum { NOT_LISTED = -2, UNKNOWN_CHROM = -1 };

	// Adds a fend; returns false if the id is already there
	bool add(int64_t id, int chromid, int64_t coord)
	{
		++m_num_fends;
		m_max_id = max(m_max_id, id);
		if (m_sparse) {
			bool added = m_map.emplace(id, Fend{ chromid, coord }).second;
			if ((uint64_t)m_max_id < max(MIN_DENSE_IDS, DENSE_IDS_PER_FEND * m_num_fends))
				to_dense();
			return added;
		}

		if ((uint64_t)id >= m_chromids.size()) {
			if ((uint64_t)id >= max(MIN_DENSE_IDS, MAX_IDS_PER_FEND * m_num_fends)) {
				to_sparse();
				return m_map.emplace(id, Fend{ chromid, coord }).second;
			}
			// grow only: the ids need not be sorted, and shrinking would drop the fends read so far
			m_chromids.resize(id + 1, NOT_LISTED);
			m_coords.resize(id + 1);
		}
		if (m_chromids[id] != NOT_LISTED)
			return false;
		m_chromids[id] = chromid;
		m_coords[id] = coord;
		return true;
	}

	// The chromosome of the fend (NOT_LISTED if the file does not list it) and its coordinate
	int chromid(int64_t id) const
	{
		if (m_sparse) {
			auto it = m_map.find(id);
			return it == m_map.end() ? NOT_LISTED : it->second.chromid;
		}
		return id >= 0 && (uint64_t)id < m_chromids.size() ? m_chromids[id] : NOT_LISTED;
	}

	int64_t coord(int64_t id) const { return m_sparse ? m_map.find(id)->second.coord : m_coords[id]; }

	// Calls f(fragment) for each fragment that has a fend 2 * fragment or 2 * fragment + 1, in increasing order
	template <typename F>
	void for_each_fragment(F f) const
	{
		if (!m_sparse) {
			for (int64_t frag = 0; frag <= m_max_id / 2 && m_num_fends; ++frag) {
				if (chromid(2 * frag) != NOT_LISTED || chromid(2 * frag + 1) != NOT_LISTED)
					f(frag);
			}
			return;
		}

		vector<int64_t> frags;

		frags.reserve(m_map.size());
		for (const auto &fend : m_map)
			frags.push_back(fend.first / 2);
		sort(frags.begin(), frags.end());
		frags.erase(unique(frags.begin(), frags.end()), frags.end());
		for (int64_t frag : frags)
			f(frag);
	}

private:
	struct Fend {
		int     chromid;
		int64_t coord;
	};

	// Arrays of MIN_DENSE_IDS ids are kept whatever the number of fends. Past that, an id of
	// MAX_IDS_PER_FEND ids a fend or more moves the fends to the hash table, and they move back once the
	// largest id is below DENSE_IDS_PER_FEND ids a fend.
	static constexpr uint64_t MIN_DENSE_IDS = 1 << 24;
	static constexpr uint64_t MAX_IDS_PER_FEND = 8;
	static constexpr uint64_t DENSE_IDS_PER_FEND = 4;

	bool                              m_sparse{false};
	uint64_t                          m_num_fends{0};
	int64_t                           m_max_id{-1};
	vector<int>                       m_chromids;
	vector<int64_t>                   m_coords;
	unordered_map<int64_t, Fend>      m_map;

	void to_sparse()
	{
		m_map.reserve(m_num_fends);
		for (size_t id = 0; id < m_chromids.size(); ++id) {
			if (m_chromids[id] != NOT_LISTED)
				m_map.emplace(id, Fend{ m_chromids[id], m_coords[id] });
		}
		vector<int>().swap(m_chromids);
		vector<int64_t>().swap(m_coords);
		m_sparse = true;
	}

	void to_dense()
	{
		m_chromids.assign(m_max_id + 1, NOT_LISTED);
		m_coords.assign(m_max_id + 1, 0);
		for (const auto &fend : m_map) {
			m_chromids[fend.first] = fend.second.chromid;
			m_coords[fend.first] = fend.second.coord;
		}
		unordered_map<int64_t, Fend>().swap(m_map);
		m_sparse = false;
	}
};

// The restriction fragments of a fragment ends file, for the reads of .pairs files: fends 2f and 2f + 1 are the first
// and the last base of fragment f. A read is assigned as the script sampair2adj.pl of the lab's Hi-C pipeline (with
// map3c/ReDB.pm) does it, so that new tracks can be used together with those made from its output:
//   - Fragments shorter than MIN_LEN are left out.
//   - A fragment [start, end) marks two bins of BIN bp: that of start + 10 and that of end - 10. The marked bins
//     increase from fragment to fragment, as the fragments do not overlap.
//   - The coordinate tested is about 20 bp into the read. The read belongs to the fragment of the marked bin that is
//     nearest to the coordinate's bin; on a tie, of the one at the higher coordinate. If it is MAX_BINS bins away or
//     more the read has no fragment.
//   - A + read belongs to the fragment's last base, a - read to its first.
class Fragments {
public:
	struct Fragment {
		int64_t start;
		int64_t end;
		int64_t id;

		int64_t lo_bin() const { return min((start + BIN) / BIN, (end - BIN) / BIN); }
		int64_t hi_bin() const { return max((start + BIN) / BIN, (end - BIN) / BIN); }
	};

	void init(const FendIndex &fends, const char *fname, const GenomeChromKey &chromkey)
	{
		m_frags.resize(chromkey.get_num_chroms());

		fends.for_each_fragment([&](int64_t id) {
			long long fend1 = 2 * id, fend2 = fend1 + 1;
			int chromid1 = fends.chromid(fend1), chromid2 = fends.chromid(fend2);

			if (chromid1 == FendIndex::NOT_LISTED || chromid2 == FendIndex::NOT_LISTED)
				verror("Fragment ends file %s has fend %lld but not fend %lld: .pairs files need fends 2f and 2f + 1 to be the two ends of a fragment",
				       fname, chromid1 == FendIndex::NOT_LISTED ? fend2 : fend1, chromid1 == FendIndex::NOT_LISTED ? fend1 : fend2);
			if (chromid1 != chromid2)
				verror("Fragment ends file %s: fends %lld and %lld, the two ends of a fragment, are on different chromosomes", fname, fend1, fend2);
			if (chromid1 == FendIndex::UNKNOWN_CHROM)
				return;
			if (fends.coord(fend2) < fends.coord(fend1))
				verror("Fragment ends file %s: fend %lld, the end of a fragment, lies before fend %lld, its start", fname, fend2, fend1);
			m_frags[chromid1].push_back(Fragment{ fends.coord(fend1), fends.coord(fend2) + 1, id });
			check_interrupt();
		});

		for (vector<Fragment> &frags : m_frags) {
			auto by_start = [](const Fragment &a, const Fragment &b) { return a.start < b.start; };

			if (!is_sorted(frags.begin(), frags.end(), by_start))
				sort(frags.begin(), frags.end(), by_start);
			for (size_t i = 1; i < frags.size(); ++i) {
				if (frags[i].start < frags[i - 1].end)
					verror("Fragment ends file %s: the fragments of fends %lld, %lld and %lld, %lld overlap", fname,
					       (long long)(2 * frags[i - 1].id), (long long)(2 * frags[i - 1].id + 1),
					       (long long)(2 * frags[i].id), (long long)(2 * frags[i].id + 1));
			}
			frags.erase(remove_if(frags.begin(), frags.end(), [](const Fragment &f) { return f.end - f.start < MIN_LEN; }), frags.end());
		}
	}

	// The fragment of a read, NULL if it has none. pos is its 1-based 5' end, as in a .pairs file.
	const Fragment *find(int chromid, int64_t pos, bool forward) const
	{
		const vector<Fragment> &frags = m_frags[chromid];
		// the script tests POS + 20 of a + read and POS + length - 20 of a - read; / rounds a negative one up to bin 0
		int64_t bin = (forward ? pos + 20 : pos - 19) / BIN;
		auto next = partition_point(frags.begin(), frags.end(), [&](const Fragment &f) { return f.hi_bin() < bin; });
		const Fragment *nearest = NULL;
		int64_t dist = MAX_BINS;

		if (next != frags.end()) {
			int64_t d = next->lo_bin() <= bin ? min(bin - next->lo_bin(), next->hi_bin() - bin) : next->lo_bin() - bin;

			if (d < dist) {
				nearest = &*next;
				dist = d;
			}
		}
		if (next != frags.begin() && bin - (next - 1)->hi_bin() < dist)
			nearest = &*(next - 1);
		return nearest;
	}

private:
	static constexpr int64_t BIN = 10;
	static constexpr int64_t MIN_LEN = 15;
	static constexpr int64_t MAX_BINS = 500;

	vector<vector<Fragment>> m_frags;   // by chromosome, sorted
};

static const int64_t CONTACT_RECORD_SIZE = 2 * sizeof(int64_t) + sizeof(float);

// Peak memory of building a chromosome pair, in bytes per contact (see pair_mem): the sorted vector of the
// records that sums the duplicates plus the quad trees, which hold every contact twice (mirrored in a cis pair,
// one tree per orientation in a trans pair). Measured as the peak RSS of a serial import of one pair of 2M - 40M
// Hi-C-like contacts: at most 167.3 bytes a contact (cis, no duplicates; trans and duplicates need less).
// Rounded up to a multiple of 8.
static const uint64_t CONTACT_MEM = 168;

static unsigned read_header(BufferedFile &file, const char *fname, const char *ftype, const char *colnames[], int num_cols, vector<int> &fcol_idx)
{
	vector<string> fields;

	if (file.open(fname, "r"))
		verror("Failed to open %s file %s: %s", ftype, fname, strerror(errno));

	fcol_idx.resize(num_cols, -1);

	split_line(file, fields, '\t');
	if (fields.empty())
		verror("Invalid format of %s file %s", ftype, fname);

	if (file.error())
		verror("Error while reading %s file %s: %s", ftype, fname, strerror(errno));

	for (int i = 0; i < num_cols; ++i) {
		for (vector<string>::const_iterator ifield = fields.begin(); ifield != fields.end(); ++ifield) {
			if (*ifield == colnames[i]) {
				if (fcol_idx[i] == -1)
					fcol_idx[i] = ifield - fields.begin();
				else
					verror("Invalid format of %s file %s: column %s appears more than once", ftype, fname, colnames[i]);
			}
		}

		if (fcol_idx[i] < 0)
			verror("Invalid format of %s file %s: column %s was not found", ftype, fname, colnames[i]);
	}

	return fields.size();
}

static void write_contact(BufferedFile &file, int64_t coord1, int64_t coord2, float value)
{
	file.write(&coord1, sizeof(coord1));
	file.write(&coord2, sizeof(coord2));
	file.write(&value, sizeof(value));
	if (file.error())
		verror("Writing file %s: %s\n", file.file_name().c_str(), strerror(errno));
}

// Calls f on every contact of the intermediate files, in order, and deletes each file once it is read
template <typename F>
static void for_each_contact(const vector<string> &files, F f)
{
	int64_t coord1, coord2;
	float value;

	for (const string &fname : files) {
		BufferedFile file;

		if (file.open(fname.c_str(), "r"))
			verror("Opening an intermediate file %s: %s\n", fname.c_str(), strerror(errno));

		while (1) {
			file.read(&coord1, sizeof(coord1));
			file.read(&coord2, sizeof(coord2));
			file.read(&value, sizeof(value));

			if (file.eof())
				break;

			if (file.error())
				verror("Reading file %s: %s\n", file.file_name().c_str(), strerror(errno));

			f(coord1, coord2, value);
			check_interrupt();
		}
		file.close();
		unlink(fname.c_str());
	}
}

static vector<int64_t> get_files_sizes(SEXP _files)
{
	vector<int64_t> sizes;

	for (int ifile = 0; ifile < Rf_length(_files); ++ifile) {
		const char *fname = CHAR(STRING_ELT(_files, ifile));
		struct stat st;

		if (stat(fname, &st))
			verror("Accessing file %s: %s", fname, strerror(errno));
		sizes.push_back(st.st_size);
	}
	return sizes;
}

//------------------------------- .pairs files (4DN pairs format) ------------------------------------
//
// The .pairs format of the 4DN consortium (pairs_format_specification.md of 4dn-dcic/pairix): a header of
// lines that start with '#', the first of them "## pairs format v1.0", then a line per read pair, tab-separated.
// The columns are named by the "#columns:" header line; the first seven are readID, chr1, pos1, chr2, pos2,
// strand1, strand2 (pairtools calls them chrom1 and chrom2). pos1 and pos2 are 1-based and give the 5' end of
// each read, so the strands are not needed to place a contact. Each line is a contact of value 1 at
// (pos1 - 1, pos2 - 1): the midpoints of the 1 bp intervals [pos - 1, pos) of the "intervals-value" format.
// With a fragment ends file it is at the fragment ends that the two reads are assigned to (see Fragments), which
// needs the strands. A line whose pair_type column is "DD" is a duplicate that "pairtools dedup --mark-dups" kept in the
// file: it is not a contact.
// A plain or bgzipped file is cut into parts that stage 1 kids read in parallel (see TextChunkReader.h).

enum { PAIRS_CHROM1, PAIRS_POS1, PAIRS_CHROM2, PAIRS_POS2, PAIRS_MAPQ1, PAIRS_MAPQ2, PAIRS_STRAND1, PAIRS_STRAND2, PAIRS_TYPE,
       NUM_PAIRS_COLS };
static const char *PAIRS_COL_NAMES[NUM_PAIRS_COLS] = { "chrom1", "pos1", "chrom2", "pos2", "mapq1", "mapq2", "strand1", "strand2",
                                                       "pair_type" };

// What the parent learns from the header of a .pairs file for the kids that read it
struct PairsFile {
	TextChunkReader::Compression compression;
	int                          col[NUM_PAIRS_COLS];  // the index of each column, -1 if the file has none
	int                          num_cols;             // the columns a line must have
	int64_t                      data_offset;          // the header lies before this offset in the file
	map<int, uint64_t>           header_sizes;         // chromid -> size in a #chromsize line that differs from the database's
};

// What a kid counted in the .pairs files it read: the lines marked as duplicates, and the others. Lines with an
// unmapped side or a chromosome that the database does not have are not counted.
struct PairsCounts {
	uint64_t duplicates;    // lines marked as duplicates
	uint64_t pairs;         // the other read pairs
	uint64_t low_mapq;      // of them, those with a MAPQ below min.mapq
	uint64_t no_fragment;   // then those with a read that has no fragment
	uint64_t same_fragment; // and those with both reads in one fragment

	PairsCounts &operator+=(const PairsCounts &o) {
		duplicates += o.duplicates;
		pairs += o.pairs;
		low_mapq += o.low_mapq;
		no_fragment += o.no_fragment;
		same_fragment += o.same_fragment;
		return *this;
	}
};

// A part of an input file that a kid reads: a whole "intervals-value" file, or a part of a .pairs file
struct InputPart {
	int     ifile;
	int64_t begin;
	int64_t end;
	bool    pairs;
};

static bool starts_with(const char *s, size_t len, const char *prefix)
{
	size_t n = strlen(prefix);
	return len >= n && !memcmp(s, prefix, n);
}

// The value of a decimal number of 1 - 18 digits, -1 if s is not one
static int64_t parse_count(const char *s, size_t len)
{
	if (!len || len > 18)
		return -1;

	int64_t v = 0;

	for (size_t i = 0; i < len; ++i) {
		if (s[i] < '0' || s[i] > '9')
			return -1;
		v = v * 10 + (s[i] - '0');
	}
	return v;
}

// The whitespace-separated words of s
static vector<string> split_words(const string &s)
{
	istringstream in(s);
	vector<string> words;

	for (string word; in >> word; )
		words.push_back(word);
	return words;
}

// True if fname is a .pairs file: a regular file whose first line starts with "## pairs format"
static bool is_pairs_file(const string &fname)
{
	struct stat st;

	if (stat(fname.c_str(), &st) || !S_ISREG(st.st_mode) || !st.st_size)
		return false;

	TextChunkReader reader;
	const char *line;
	size_t len;

	reader.open(fname, TextChunkReader::compression(fname), 0, st.st_size);
	return reader.next(line, len) && starts_with(line, len, "## pairs format");
}

// Reads the header of a .pairs file. min_mapq > 0 needs the mapq1 and mapq2 columns, and with_strands strand1 and
// strand2. mismatches receives a line for each chromosome whose size in a #chromsize line differs from the database's.
static void read_pairs_header(const GenomeChromKey &chromkey, const string &fname, int64_t min_mapq, bool with_strands, PairsFile &pf,
                              vector<string> &mismatches)
{
	TextChunkReader reader;
	const char *line;
	size_t len;
	vector<string> colnames;
	bool has_columns = false;
	long lineno = 0;

	pf.compression = TextChunkReader::compression(fname);
	reader.open(fname, pf.compression, 0, BufferedFile::file_size(fname.c_str()));

	while (reader.next(line, len)) {
		++lineno;
		if (!len)
			continue;
		if (line[0] != '#')
			break;

		string hline(line, len);

		if (starts_with(line, len, "#columns:")) {
			if (has_columns)
				verror("File %s, line %ld: a second #columns line", fname.c_str(), lineno);
			has_columns = true;
			colnames = split_words(hline.substr(strlen("#columns:")));
		} else if (starts_with(line, len, "#chromsize:")) {
			vector<string> words = split_words(hline.substr(strlen("#chromsize:")));
			int64_t size = words.size() == 2 ? parse_count(words[1].c_str(), words[1].size()) : -1;
			int chromid = size >= 0 ? chromkey.find_chromid(words[0]) : -1;

			if (chromid >= 0 && (uint64_t)size != chromkey.get_chrom_size(chromid) && !pf.header_sizes.count(chromid)) {
				pf.header_sizes[chromid] = size;
				mismatches.push_back(words[0] + " (" + words[1] + " bp in the file, " +
				                     to_string(chromkey.get_chrom_size(chromid)) + " in the database)");
			}
		}
	}
	pf.data_offset = reader.read_offset();

	for (int c = 0; c < NUM_PAIRS_COLS; ++c)
		pf.col[c] = -1;

	if (has_columns) {
		for (size_t i = 0; i < colnames.size(); ++i) {
			const string &name = colnames[i];
			int c = -1;

			if (name == "chrom1" || name == "chr1")
				c = PAIRS_CHROM1;
			else if (name == "chrom2" || name == "chr2")
				c = PAIRS_CHROM2;
			else {
				for (int ic = 0; ic < NUM_PAIRS_COLS; ++ic) {
					if (name == PAIRS_COL_NAMES[ic] && (with_strands || (ic != PAIRS_STRAND1 && ic != PAIRS_STRAND2)))
						c = ic;
				}
			}

			if (c >= 0) {
				if (pf.col[c] >= 0)
					verror("File %s: column %s appears more than once in its #columns line", fname.c_str(), name.c_str());
				pf.col[c] = i;
			}
		}

		for (int c = PAIRS_CHROM1; c <= PAIRS_POS2; ++c) {
			if (pf.col[c] < 0)
				verror("File %s: its #columns line has no %s column%s", fname.c_str(), PAIRS_COL_NAMES[c],
				       c == PAIRS_CHROM1 ? " (or chr1)" : c == PAIRS_CHROM2 ? " (or chr2)" : "");
		}
	} else {
		// the columns that the specification reserves
		pf.col[PAIRS_CHROM1] = 1;
		pf.col[PAIRS_POS1] = 2;
		pf.col[PAIRS_CHROM2] = 3;
		pf.col[PAIRS_POS2] = 4;
		pf.col[PAIRS_STRAND1] = 5;
		pf.col[PAIRS_STRAND2] = 6;
	}

	if (min_mapq > 0 && (pf.col[PAIRS_MAPQ1] < 0 || pf.col[PAIRS_MAPQ2] < 0))
		verror("File %s has no mapq1 and mapq2 columns, which min.mapq filters by", fname.c_str());
	if (with_strands && (pf.col[PAIRS_STRAND1] < 0 || pf.col[PAIRS_STRAND2] < 0))
		verror("File %s has no strand1 and strand2 columns, which are needed to assign its reads to fragment ends", fname.c_str());

	pf.num_cols = 0;
	for (int c = 0; c < NUM_PAIRS_COLS; ++c) {
		// pair_type is read when a line has it
		if (c <= PAIRS_POS2 || (min_mapq > 0 && (c == PAIRS_MAPQ1 || c == PAIRS_MAPQ2)) ||
			(with_strands && (c == PAIRS_STRAND1 || c == PAIRS_STRAND2)))
			pf.num_cols = max(pf.num_cols, pf.col[c] + 1);
	}
}

// Cuts a .pairs file into parts of about part_size bytes, after its header. A gzipped file that is not bgzipped
// is one part.
static void split_pairs_file(int ifile, const PairsFile &pf, int64_t size, int64_t part_size, vector<InputPart> &parts)
{
	int64_t data_size = size - pf.data_offset;

	if (pf.compression == TextChunkReader::GZIP || data_size <= part_size) {
		parts.push_back(InputPart{ ifile, 0, size, true });
		return;
	}

	int64_t num_parts = (data_size + part_size - 1) / part_size;
	int64_t begin = 0;

	for (int64_t i = 1; i <= num_parts; ++i) {
		// data_size * i / num_parts, without the overflow of the product
		int64_t end = i == num_parts ? size :
			pf.data_offset + data_size / num_parts * i + data_size % num_parts * i / num_parts;

		parts.push_back(InputPart{ ifile, begin, end, true });
		begin = end;
	}
}

[[noreturn]] static void pairs_line_error(const string &fname, long lineno, const char *line, size_t len, const char *what)
{
	if (lineno > 0)
		verror("File %s, line %ld: %s", fname.c_str(), lineno, what);
	verror("File %s, line \"%.*s%s\": %s", fname.c_str(), (int)min(len, (size_t)200), line, len > 200 ? "..." : "", what);
}

// Reads the contacts of a part of a .pairs file into the kid's intermediate files: a contact of value 1 per line,
// unless a chromosome is "!" (an unmapped read in pairtools' files), the database does not have a chromosome
// (noted in kid_chroms), or a MAPQ is below min_mapq. With fragments, the contact is at the fragment ends that the
// two reads are assigned to, and a pair with a read that has no fragment or with both reads in one is skipped too.
// The lines that are marked as duplicates (pair_type "DD") are skipped before anything else in them is looked at.
static void read_pairs_part(const GenomeChromKey &chromkey, const string &dirname, const string &fname, const PairsFile &pf,
                            const InputPart &part, int64_t min_mapq, const Fragments *fragments, Contact_chrom_files &contact_chrom_files,
                            KidChroms &kid_chroms, PairsCounts &counts, Progress_reporter &progress, int kid)
{
	struct ChromCache {
		string name;
		int    chromid{-2};
	};

	TextChunkReader reader;
	const char *line;
	size_t len;
	const char *field[NUM_PAIRS_COLS];
	size_t field_len[NUM_PAIRS_COLS];
	const int num_read_cols = max(pf.num_cols, pf.col[PAIRS_TYPE] + 1);
	vector<int> col2field(num_read_cols, -1);
	unordered_map<string, int> chromids;
	ChromCache cache[2];
	bool in_header = part.begin == 0;   // the part that starts the file starts with the header
	bool lineno_known = part.begin == 0;
	long lineno = 0;
	int64_t reported = 0;               // the bytes of the part reported to progress
	char msg[200];

	for (int c = 0; c < NUM_PAIRS_COLS; ++c) {
		if (pf.col[c] >= 0 && pf.col[c] < num_read_cols)
			col2field[pf.col[c]] = c;
	}

	auto chromid = [&](ChromCache &cc, const char *name, size_t n) {
		if (cc.chromid == -2 || cc.name.size() != n || memcmp(cc.name.data(), name, n)) {
			cc.name.assign(name, n);

			auto ichromid = chromids.find(cc.name);

			if (ichromid == chromids.end()) {
				int id = chromkey.find_chromid(cc.name);

				kid_chroms.note(id, cc.name);
				ichromid = chromids.emplace(cc.name, id).first;
			}
			cc.chromid = ichromid->second;
		}
		return cc.chromid;
	};

	reader.open(fname, pf.compression, part.begin, part.end);

	while (reader.next(line, len)) {
		++lineno;
		if (!(lineno & 4095)) {
			check_interrupt();
			// a gzipped file that is not bgzipped tells no offset until it is read
			if (pf.compression != TextChunkReader::GZIP) {
				int64_t done = min(reader.read_offset(), part.end) - part.begin;

				if (done > reported) {
					progress.report(done - reported);
					reported = done;
				}
			}
		}

		long where = lineno_known ? lineno : 0;

		if (!len)
			continue;

		if (line[0] == '#') {
			if (in_header)
				continue;
			pairs_line_error(fname, where, line, len, "a header line after the data lines");
		}
		in_header = false;

		const char *p = line;
		const char *end = line + len;
		int icol = 0;

		field_len[PAIRS_TYPE] = 0;
		while (icol < num_read_cols) {
			const char *tab = (const char *)memchr(p, '\t', end - p);
			const char *field_end = tab ? tab : end;

			if (col2field[icol] >= 0) {
				field[col2field[icol]] = p;
				field_len[col2field[icol]] = field_end - p;
			}
			++icol;
			if (!tab)
				break;
			p = tab + 1;
		}

		if (icol < pf.num_cols) {
			snprintf(msg, sizeof(msg), "%d columns, fewer than the %d the import reads", icol, pf.num_cols);
			pairs_line_error(fname, where, line, len, msg);
		}

		if (field_len[PAIRS_TYPE] == 2 && !memcmp(field[PAIRS_TYPE], "DD", 2)) {
			++counts.duplicates;
			continue;
		}

		// pairtools writes the side of an unmapped read as chromosome "!"
		if ((field_len[PAIRS_CHROM1] == 1 && *field[PAIRS_CHROM1] == '!') || (field_len[PAIRS_CHROM2] == 1 && *field[PAIRS_CHROM2] == '!'))
			continue;

		int chromid1 = chromid(cache[0], field[PAIRS_CHROM1], field_len[PAIRS_CHROM1]);
		int chromid2 = chromid(cache[1], field[PAIRS_CHROM2], field_len[PAIRS_CHROM2]);

		if (chromid1 < 0 || chromid2 < 0)
			continue;

		++counts.pairs;

		if (min_mapq > 0) {
			int64_t mapq1 = parse_count(field[PAIRS_MAPQ1], field_len[PAIRS_MAPQ1]);
			int64_t mapq2 = parse_count(field[PAIRS_MAPQ2], field_len[PAIRS_MAPQ2]);

			if (mapq1 < 0)
				pairs_line_error(fname, where, line, len, "invalid mapq1");
			if (mapq2 < 0)
				pairs_line_error(fname, where, line, len, "invalid mapq2");
			if (mapq1 < min_mapq || mapq2 < min_mapq) {
				++counts.low_mapq;
				continue;
			}
		}

		int64_t coord[2];
		const int chromids_of_side[2] = { chromid1, chromid2 };

		for (int side = 0; side < 2; ++side) {
			int c = side ? PAIRS_POS2 : PAIRS_POS1;
			int64_t pos = parse_count(field[c], field_len[c]);
			uint64_t chrom_size = chromkey.get_chrom_size(chromids_of_side[side]);

			if (pos < 0) {
				snprintf(msg, sizeof(msg), "invalid %s", PAIRS_COL_NAMES[c]);
				pairs_line_error(fname, where, line, len, msg);
			}

			if (pos < 1 || (uint64_t)pos > chrom_size) {
				auto iheader_size = pf.header_sizes.find(chromids_of_side[side]);
				string header_size = iheader_size == pf.header_sizes.end() ? string() :
					", " + to_string(iheader_size->second) + " in the file's #chromsize line";

				snprintf(msg, sizeof(msg), "%s %lld is outside %s (1 - %llu in the database%s)", PAIRS_COL_NAMES[c],
				         (long long)pos, chromkey.id2chrom(chromids_of_side[side]).c_str(),
				         (unsigned long long)chrom_size, header_size.c_str());
				pairs_line_error(fname, where, line, len, msg);
			}
			coord[side] = pos - 1;
		}

		if (fragments) {
			const Fragments::Fragment *frag[2];
			bool forward[2];

			for (int side = 0; side < 2; ++side) {
				int c = side ? PAIRS_STRAND2 : PAIRS_STRAND1;

				if (field_len[c] != 1 || (*field[c] != '+' && *field[c] != '-')) {
					snprintf(msg, sizeof(msg), "invalid %s", PAIRS_COL_NAMES[c]);
					pairs_line_error(fname, where, line, len, msg);
				}
				forward[side] = *field[c] == '+';
				frag[side] = fragments->find(chromids_of_side[side], coord[side] + 1, forward[side]);
			}
			if (!frag[0] || !frag[1]) {
				++counts.no_fragment;
				continue;
			}
			if (frag[0] == frag[1]) {
				++counts.same_fragment;
				continue;
			}
			for (int side = 0; side < 2; ++side)
				coord[side] = forward[side] ? frag[side]->end - 1 : frag[side]->start;
		}

		int64_t coord1 = coord[0];
		int64_t coord2 = coord[1];

		if (chromid1 > chromid2 || (chromid1 == chromid2 && coord1 > coord2)) {
			swap(chromid1, chromid2);
			swap(coord1, coord2);
		}

		write_contact(contact_chrom_files.get(dirname, chromid1, chromid2, kid), coord1, coord2, 1.);
	}
	progress.report(part.end - part.begin - reported);
}

// What became of the read pairs of the .pairs files srcname that were assigned to the fragment ends of fends_fname
static string pairs_counts_message(const PairsCounts &counts, int64_t min_mapq, const string &srcname, const string &fends_fname)
{
	uint64_t imported = counts.pairs - counts.low_mapq - counts.no_fragment - counts.same_fragment;
	string msg = to_string(imported) + " read pair(s) of " + srcname + " were assigned to the fragment ends of " + fends_fname + ". Skipped: " +
		to_string(counts.duplicates) + " marked as duplicates (pair_type DD), ";

	if (min_mapq > 0)
		msg += to_string(counts.low_mapq) + " with a MAPQ below " + to_string(min_mapq) + ", ";
	return msg + to_string(counts.no_fragment) + " with a read that has no fragment end within 5,000 bp, " +
		to_string(counts.same_fragment) + " with both reads in one fragment";
}

// STAGE 1, "intervals-value" format and .pairs files. unknown receives the chromosome names of the files that the
// database does not have, and mismatches the chromosomes whose sizes in the #chromsize lines of a .pairs file differ
// from the database's: the file and the chromosomes. min_mapq > 0 requires every file to be a .pairs file with
// mapq1 and mapq2 columns. With fragments every file is a .pairs file, whose contacts are placed at fragment ends, and
// counts receives the numbers of its read pairs. Returns the number of chromosome names of the input that the database has.
static uint64_t process_contacts_as_intervals(IntervUtils &iu, SEXP _files, const string &dirname, int64_t min_mapq, int64_t part_size,
                                              const Fragments *fragments, UnknownChroms &unknown, vector<pair<string, string>> &mismatches,
                                              PairsCounts &counts)
{
	REprintf("Reading input file(s)...\n");

	vector<int64_t> sizes = get_files_sizes(_files);
	vector<string> fnames;
	vector<PairsFile> pairs_files(sizes.size());
	vector<InputPart> parts;
	vector<int64_t> part_sizes;

	for (int ifile = 0; ifile < Rf_length(_files); ++ifile)
		fnames.push_back(CHAR(STRING_ELT(_files, ifile)));

	// A contacts file in "intervals-value" format is one part, a .pairs file is cut into parts of about part_size
	// bytes (see split_pairs_file)
	for (int ifile = 0; ifile < (int)fnames.size(); ++ifile) {
		const string &fname = fnames[ifile];

		if (!is_pairs_file(fname)) {
			if (min_mapq > 0)
				verror("File %s is not a .pairs file: min.mapq filters the contacts of .pairs files only", fname.c_str());
			parts.push_back(InputPart{ ifile, 0, sizes[ifile], false });
			continue;
		}

		vector<string> file_mismatches;

		read_pairs_header(iu.get_chromkey(), fname, min_mapq, fragments != NULL, pairs_files[ifile], file_mismatches);
		if (!file_mismatches.empty()) {
			string chroms;

			for (size_t i = 0; i < file_mismatches.size(); ++i)
				chroms += (i ? ", " : "") + file_mismatches[i];
			mismatches.emplace_back(fname, chroms);
		}
		split_pairs_file(ifile, pairs_files[ifile], sizes[ifile], part_size, parts);
	}

	for (const InputPart &part : parts)
		part_sizes.push_back(part.end - part.begin);

	// STEP 1: Read the input files and split them into binary files each holding the intervals of specific chromosomes pair.
	// Each kid reads a contiguous block of the parts of the files, in order.
	vector<int> bounds = split_files(part_sizes, import_num_kids(iu, part_sizes.size()));

	SharedMem counts_shm((bounds.size() - 1) * sizeof(PairsCounts));
	PairsCounts *kids_counts = (PairsCounts *)counts_shm.addr;

	run_kids(iu, bounds.size() - 1, [&](int kid) {
		Progress_reporter progress;
		Contact_chrom_files contact_chrom_files;
		KidChroms kid_chroms;
		int64_t start1, start2, end1, end2;
		float val;

		progress.init(accumulate(part_sizes.begin() + bounds[kid], part_sizes.begin() + bounds[kid + 1], (int64_t)0), 10000000);
		for (int ipart = bounds[kid]; ipart < bounds[kid + 1]; ++ipart) {
			const InputPart &part = parts[ipart];

			if (part.pairs) {
				read_pairs_part(iu.get_chromkey(), dirname, fnames[part.ifile], pairs_files[part.ifile], part, min_mapq,
				                fragments, contact_chrom_files, kid_chroms, kids_counts[kid], progress, kid);
				continue;
			}

			int ifile = part.ifile;
			vector<string> fields;
			long lineno = 0;
			BufferedFile infile;
			if (infile.open(CHAR(STRING_ELT(_files, ifile)), "r"))
				verror("Failed to open file %s: %s", CHAR(STRING_ELT(_files, ifile)), strerror(errno));

			lineno += split_line(infile, fields, '\t');

			if (fields.empty())
				continue;

			if (fields.size() < GInterval2D::NUM_COLS + 1)
				verror("File %s, line %ld: invalid format", infile.file_name().c_str(), lineno);

			for (int i = 0; i < GInterval2D::NUM_COLS; ++i) {
				if (fields[i] != GInterval2D::COL_NAMES[i])
					verror("File %s, line %ld: invalid format", infile.file_name().c_str(), lineno);
			}

			while (1) {
				int64_t fpos = infile.tell();
				int chromid1, chromid2;
				char *endptr;

				// read the interval from tab-delimited file
				lineno += split_line(infile, fields, '\t');

				progress.report(infile.tell() - fpos);
				check_interrupt();

				if (fields.empty())
					break;

				if (fields.size() < GInterval2D::NUM_COLS + 1)
					verror("File %s, line %ld: invalid format", infile.file_name().c_str(), lineno);

				// there might be unrecognized chromosomes: skip them, and report them once the track is written
				chromid1 = iu.get_chromkey().find_chromid(fields[GInterval2D::CHROM1]);
				chromid2 = iu.get_chromkey().find_chromid(fields[GInterval2D::CHROM2]);
				kid_chroms.note(chromid1, fields[GInterval2D::CHROM1]);
				kid_chroms.note(chromid2, fields[GInterval2D::CHROM2]);
				if (chromid1 < 0 || chromid2 < 0)
					continue;

				start1 = strtoll(fields[GInterval2D::START1].c_str(), &endptr, 10);
				if (*endptr || start1 < 0)
					verror("File %s, line %ld: invalid format of start1 coordinate", infile.file_name().c_str(), lineno);

				end1 = strtoll(fields[GInterval2D::END1].c_str(), &endptr, 10);
				if (*endptr || end1 < 0)
					verror("File %s, line %ld: invalid format of end1 coordinate", infile.file_name().c_str(), lineno);

				if (start1 >= end1)
					verror("File %s, line %ld: start1 coordinate exceeds or equals the end1 coordinate", infile.file_name().c_str(), lineno);

				if ((uint64_t)end1 > iu.get_chromkey().get_chrom_size(chromid1))
					verror("File %s, line %ld: end1 coordinate exceeds chromosome's size", infile.file_name().c_str(), lineno);

				start2 = strtoll(fields[GInterval2D::START2].c_str(), &endptr, 10);
				if (*endptr || start2 < 0)
					verror("File %s, line %ld: invalid format of start2 coordinate", infile.file_name().c_str(), lineno);

				end2 = strtoll(fields[GInterval2D::END2].c_str(), &endptr, 10);
				if (*endptr || end2 < 0)
					verror("File %s, line %ld: invalid format of end2 coordinate", infile.file_name().c_str(), lineno);

				if (start2 >= end2)
					verror("File %s, line %ld: start2 coordinate exceeds or equals the end2 coordinate", infile.file_name().c_str(), lineno);

				if ((uint64_t)end2 > iu.get_chromkey().get_chrom_size(chromid2))
					verror("File %s, line %ld: end2 coordinate exceeds chromosome's size", infile.file_name().c_str(), lineno);

				val = strtod(fields[GInterval2D::NUM_COLS].c_str(), &endptr);
				if (*endptr)
					verror("File %s, line %ld: invalid value", infile.file_name().c_str(), lineno);

				int64_t coord1 = (start1 + end1) / 2;
				int64_t coord2 = (start2 + end2) / 2;

				if (chromid1 > chromid2 || (chromid1 == chromid2 && coord1 > coord2)) {
					swap(chromid1, chromid2);
					swap(coord1, coord2);
				}


				// Write down the interval + value in binary format
				write_contact(contact_chrom_files.get(dirname, chromid1, chromid2, kid), coord1, coord2, val);
			}
		}
		progress.report_last();
		contact_chrom_files.close();
		kid_chroms.save(dirname, kid);
		return (char)0;
	});

	for (size_t kid = 0; kid + 1 < bounds.size(); ++kid)
		counts += kids_counts[kid];

	set<int> matched;
	load_kid_chroms(dirname, bounds.size() - 1, matched, unknown);
	return matched.size();
}

// Reads a fragment ends file. unknown receives its chromosome names that the database does not have. Returns the number
// of its chromosomes that the database has.
static uint64_t read_fends(const GenomeChromKey &chromkey, const char *fends_fname, FendIndex &fends, UnknownChroms &unknown)
{
	enum { COL_FEND, COL_CHR, COL_COORD, NUM_FENDS_COLS };
	const char *FENDS_COLS[] = { "fend", "chr", "coord" };
	vector<int> fends_col_idx;
	unsigned fends_cols_total;
	vector<string> fields;
	Progress_reporter progress;
	BufferedFile fends_file;
	fends_cols_total = read_header(fends_file, fends_fname, "fragment ends", FENDS_COLS, NUM_FENDS_COLS, fends_col_idx);

	// read fends file
	REprintf("Reading fends file...\n");

	set<int> matched_chromids;
	int64_t lineno;
	char *endptr;
	int64_t fendid;
	int64_t coord;

	progress.init(fends_file.file_size(), 10000000);
	lineno = 1;
	while (1) {
		int64_t fpos = fends_file.tell();

		lineno++;
		split_line(fends_file, fields, '\t');
		if (fields.empty())
			break;

		if (fields.size() != fends_cols_total)
			verror("Error reading fragment ends file %s, line %" PRId64 ": invalid file format", fends_fname, lineno);

		const char *fendid_str = fields[fends_col_idx[COL_FEND]].c_str();
		const char *chr_str = fields[fends_col_idx[COL_CHR]].c_str();
		const char *coord_str = fields[fends_col_idx[COL_COORD]].c_str();

		errno = 0;
		fendid = strtoll(fendid_str, &endptr, 10);
		if (*endptr || endptr == fendid_str)
			verror("Error reading fragment ends file %s, line %" PRId64 ": invalid %s", fends_fname, lineno, FENDS_COLS[COL_FEND]);

		if (fendid < 0 || errno == ERANGE || fendid > MAX_FEND_ID)
			verror("Error reading fragment ends file %s, line %" PRId64 ": %s %s is out of range (0 - %lld)", fends_fname, lineno,
				   FENDS_COLS[COL_FEND], fendid_str, (long long)MAX_FEND_ID);

		if (fends.chromid(fendid) != FendIndex::NOT_LISTED)
			verror("Error reading fragment ends file %s, line %" PRId64 ": %s %lld appears more than once", fends_fname, lineno,
				   FENDS_COLS[COL_FEND], (long long)fendid);

		// Use chromosome name as-is (no forced chr prefix)
		int chromid = chromkey.find_chromid(chr_str);
		if (chromid < 0)
			chromid = FendIndex::UNKNOWN_CHROM;

		coord = strtoll(coord_str, &endptr, 10);
		if (*endptr)
			verror("Error reading fragment ends file %s, line %" PRId64 ": invalid %s", fends_fname, lineno, FENDS_COLS[COL_COORD]);

		if (chromid == FendIndex::UNKNOWN_CHROM)
			unknown.record(chr_str);
		else if (coord < 0 || coord >= (int64_t)chromkey.get_chrom_size(chromid))
			verror("Error reading fragment ends file %s, line %" PRId64 ": %s is out of range", fends_fname, lineno, FENDS_COLS[COL_COORD]);
		else
			matched_chromids.insert(chromid);

		fends.add(fendid, chromid, coord);
		progress.report(fends_file.tell() - fpos);
		check_interrupt();
	}
	progress.report_last();
	fends_file.close();
	return matched_chromids.size();
}

// The contacts of the fends whose chromosome (in unknown) the database does not have are skipped. Returns the number of
// chromosomes of the fends file that the database has.
static uint64_t process_contacts_as_fends(IntervUtils &iu, SEXP _contacts, SEXP _fends, const string &dirname, UnknownChroms &unknown)
{
	enum { COL_FEND1, COL_FEND2, COL_COUNT, NUM_CONTACTS_COLS };
	const char *CONTACTS_COLS[] = { "fend1", "fend2", "count" };

	vector<int64_t> sizes = get_files_sizes(_contacts);
	// chromid of a fend: FendIndex::NOT_LISTED, FendIndex::UNKNOWN_CHROM, or the chromosome of the fend
	FendIndex fends;
	uint64_t num_matched = read_fends(iu.get_chromkey(), CHAR(STRING_ELT(_fends, 0)), fends, unknown);

	// STEP 1: Read the contacts and split them into binary files each holding the contacts of specific pair of chromosomes.
	// Each kid reads a contiguous block of the contacts files.
	REprintf("Reading contacts...\n");

	vector<int> bounds = split_files(sizes, import_num_kids(iu, sizes.size()));

	run_kids(iu, bounds.size() - 1, [&](int kid) {
		Progress_reporter progress;
		Contact_chrom_files contact_chrom_files;
		vector<string> fields;
		int64_t lineno;
		char *endptr;
		float value;

		progress.init(accumulate(sizes.begin() + bounds[kid], sizes.begin() + bounds[kid + 1], (int64_t)0), 10000000);

		for (int icontact_file = bounds[kid]; icontact_file < bounds[kid + 1]; ++icontact_file) {
			int64_t fend1, fend2;
			const char *contacts_fname = CHAR(STRING_ELT(_contacts, icontact_file));
			vector<int> contacts_col_idx;
			unsigned contacts_cols_total;
			BufferedFile contacts_file;

			contacts_cols_total = read_header(contacts_file, contacts_fname, "contacts", CONTACTS_COLS, NUM_CONTACTS_COLS, contacts_col_idx);

			lineno = 1;
			while (1) {
				int64_t fpos = contacts_file.tell();

				lineno++;
				split_line(contacts_file, fields, '\t');
				if (fields.empty())
					break;

				if (fields.size() != contacts_cols_total)
					verror("Error reading contacts ends file %s, line %" PRId64 ": invalid file format", contacts_fname, lineno);

				const char *fend1_str = fields[contacts_col_idx[COL_FEND1]].c_str();
				const char *fend2_str = fields[contacts_col_idx[COL_FEND2]].c_str();
				const char *value_str = fields[contacts_col_idx[COL_COUNT]].c_str();

				fend1 = strtoll(fend1_str, &endptr, 10);
				if (*endptr)
					verror("Error reading contacts file %s, line %" PRId64 ": invalid %s", contacts_fname, lineno, CONTACTS_COLS[COL_FEND1]);
				int chromid1 = fends.chromid(fend1);
				if (chromid1 < 0)
					continue;

				fend2 = strtoll(fend2_str, &endptr, 10);
				if (*endptr)
					verror("Error reading contacts file %s, line %" PRId64 ": invalid %s", contacts_fname, lineno, CONTACTS_COLS[COL_FEND2]);
				int chromid2 = fends.chromid(fend2);
				if (chromid2 < 0)
					continue;

				value = strtod(value_str, &endptr);
				if (*endptr)
					verror("Error reading contacts file %s, line %" PRId64 ": invalid %s", contacts_fname, lineno, CONTACTS_COLS[COL_COUNT]);

				int64_t coord1 = fends.coord(fend1);
				int64_t coord2 = fends.coord(fend2);
				if (chromid1 > chromid2 || (chromid1 == chromid2 && coord1 > coord2)) {
					swap(chromid1, chromid2);
					swap(coord1, coord2);
				}

				write_contact(contact_chrom_files.get(dirname, chromid1, chromid2, kid), coord1, coord2, value);
				progress.report(contacts_file.tell() - fpos);
				check_interrupt();
			}
		}
		progress.report_last();
		contact_chrom_files.close();
		return (char)0;
	});
	return num_matched;
}

// The number of subtrees of a pair's quad trees: a cis pair holds every contact twice, mirrored around the diagonal
static int64_t contacts_num_subtrees(const IntervUtils &iu, const PairFiles &pair_files)
{
	int64_t num_contacts = pair_files.size / CONTACT_RECORD_SIZE;

	return pair_num_subtrees(iu, pair_files.chromid1 == pair_files.chromid2 ? 2 * num_contacts : num_contacts,
						   pair_files.chromid1 == pair_files.chromid2 ? CONTACT_MEM / 2 : CONTACT_MEM);
}

// STAGE 2 for a chromosome pair whose quad trees have several subtrees: splits its contacts into one file per
// subtree, mirrored around the diagonal in a cis pair. Returns the number of contacts of the largest subtree,
// which the memory of the pair is estimated by.
static uint64_t split_pair(IntervUtils &iu, const string &dirname, const PairFiles &pair_files)
{
	int chromid1 = pair_files.chromid1;
	int chromid2 = pair_files.chromid2;
	int64_t num_subtrees = contacts_num_subtrees(iu, pair_files);
	Rectangles subarenas = PointsQuadTreeCachedSerializer::split_arena(0, 0, iu.get_chromkey().get_chrom_size(chromid1),
																		iu.get_chromkey().get_chrom_size(chromid2), num_subtrees);
	BufferedFiles subtrees_files(num_subtrees);
	vector<uint64_t> num_contacts(num_subtrees, 0);

	for (uint64_t i = 0; i < subtrees_files.size(); ++i) {
		string fname = subtree_file_name(dirname, chromid1, chromid2, i);

		subtrees_files[i] = new BufferedFile();
		if (subtrees_files[i]->open(fname.c_str(), "w"))
			verror("Opening an intermediate file %s: %s\n", fname.c_str(), strerror(errno));
	}

	auto write_to_subtree = [&](int64_t coord1, int64_t coord2, float value) {
		Point point(coord1, coord2);
		for (Rectangles::const_iterator isubarena = subarenas.begin(); isubarena != subarenas.end(); ++isubarena) {
			if (point.do_intersect(*isubarena)) {
				write_contact(*subtrees_files[isubarena - subarenas.begin()], coord1, coord2, value);
				num_contacts[isubarena - subarenas.begin()]++;
				break;
			}
		}
	};

	for_each_contact(pair_files.files, [&](int64_t coord1, int64_t coord2, float value) {
		write_to_subtree(coord1, coord2, value);

		// if it's a pair of identical chromosomes, mirror the contact around the diagonal
		if (chromid1 == chromid2 && coord1 != coord2)
			write_to_subtree(coord2, coord1, value);
	});

	for (uint64_t i = 0; i < subtrees_files.size(); ++i) {
		if (subtrees_files[i]->close())
			verror("Writing an intermediate file %s: %s\n", subtrees_files[i]->file_name().c_str(), strerror(errno));
	}

	return *max_element(num_contacts.begin(), num_contacts.end());
}

// STAGE 3 for one chromosome pair: builds its quad trees from its intermediate files, or from its subtree files
// if split_pair split it.
static void write_pair(IntervUtils &iu, const string &dirname, const PairFiles &pair_files, bool allow_duplicates)
{
	uint64_t chromid1 = pair_files.chromid1;
	uint64_t chromid2 = pair_files.chromid2;
	int64_t num_subtrees = contacts_num_subtrees(iu, pair_files);

	GenomeTrackRectsPoints gtrack1(iu.get_track_chunk_size(), iu.get_track_num_chunks());
	GenomeTrackRectsPoints gtrack2(iu.get_track_chunk_size(), iu.get_track_num_chunks());
	PointsQuadTreeCachedSerializer qtree_serializer1, qtree_serializer2;
	string filename = dirname + "/" + GenomeTrack::get_2d_filename(iu.get_chromkey(), chromid1, chromid2);

	gtrack1.init_write(filename.c_str(), chromid1, chromid2);
	gtrack1.init_serializer(qtree_serializer1, 0, 0, iu.get_chromkey().get_chrom_size(chromid1), iu.get_chromkey().get_chrom_size(chromid2), num_subtrees, false);

	if (chromid1 != chromid2) {
		filename = dirname + "/" + GenomeTrack::get_2d_filename(iu.get_chromkey(), chromid2, chromid1);
		gtrack2.init_write(filename.c_str(), chromid2, chromid1);
		gtrack2.init_serializer(qtree_serializer2, 0, 0, iu.get_chromkey().get_chrom_size(chromid2), iu.get_chromkey().get_chrom_size(chromid1), num_subtrees, false);
	}

	// the files to read for each subtree
	vector<vector<string>> subtree_srcs(1, pair_files.files);

	if (num_subtrees > 1) {
		subtree_srcs.clear();
		for (int64_t i = 0; i < num_subtrees; ++i)
			subtree_srcs.push_back(vector<string>(1, subtree_file_name(dirname, chromid1, chromid2, i)));
	}

	struct Contact {
		uint64_t coord1;
		uint64_t coord2;
		float value;
	};

	// Read the contacts of a subtree, sum up the duplicates and insert them to StatQuadTreeCachedSerializer
	// in coordinate order. A hash map used to sum them, and its iteration order, which depends on the C++
	// library, decided the bytes of the track files. Sorting needs less memory than the map did.
	for (const vector<string> &srcs : subtree_srcs) {
		uint64_t num_records = 0;

		for (const string &fname : srcs) {
			struct stat st;

			if (stat(fname.c_str(), &st))
				verror("Accessing an intermediate file %s: %s\n", fname.c_str(), strerror(errno));
			num_records += st.st_size / CONTACT_RECORD_SIZE;
		}

		vector<Contact> contacts;
		contacts.reserve(num_records);
		for_each_contact(srcs, [&](int64_t coord1, int64_t coord2, float value) {
			contacts.push_back(Contact{(uint64_t)coord1, (uint64_t)coord2, value});
		});

		// stable: the duplicates of a contact are summed in the order they were read
		stable_sort(contacts.begin(), contacts.end(), [](const Contact &a, const Contact &b) {
			return a.coord1 < b.coord1 || (a.coord1 == b.coord1 && a.coord2 < b.coord2);
		});

		for (size_t i = 0; i < contacts.size(); ) {
			int64_t coord1 = contacts[i].coord1;
			int64_t coord2 = contacts[i].coord2;
			double sum = contacts[i].value;
			size_t j = i + 1;

			for (; j < contacts.size() && contacts[j].coord1 == contacts[i].coord1 && contacts[j].coord2 == contacts[i].coord2; ++j)
				sum += contacts[j].value;

			if (j - i > 1 && !allow_duplicates)
				verror("Duplicated contact (%s, %" PRId64 ")-(%s, %" PRId64 ")", iu.id2chrom(chromid1).c_str(), coord1, iu.id2chrom(chromid2).c_str(), coord2);

			float value = sum;

			qtree_serializer1.insert(PointsQuadTree::ValueType(coord1, coord2, value));

			if (chromid1 != chromid2)
				qtree_serializer2.insert(PointsQuadTree::ValueType(coord2, coord1, value));
			else if (num_subtrees == 1 && coord1 != coord2)
				qtree_serializer1.insert(PointsQuadTree::ValueType(coord2, coord1, value));

			i = j;
			check_interrupt();
		}

		check_interrupt();
	}

	qtree_serializer1.end();

	if (chromid1 != chromid2)
		qtree_serializer2.end();
}

extern "C" {

// _min_mapq: the lines of a .pairs file whose mapq1 or mapq2 is below it are skipped; above 0 every file must be a
// .pairs file with these columns. _pairs_part_size: the size in bytes of the parts that a plain or bgzipped .pairs
// file is cut into, each read by one kid (see split_pairs_file).
SEXP gtrack_import_contacts(SEXP _track, SEXP _contacts, SEXP _fends, SEXP _allow_duplicates, SEXP _min_mapq, SEXP _pairs_part_size, SEXP _envir)
{
	try {
		string dirname;
		string srcname;
		vector<PairFiles> pairs;
		UnknownChroms unknown;
		uint64_t num_matched = 0;
		// a (file, chromosomes) pair for each .pairs file whose #chromsize lines give other sizes than the database's
		vector<pair<string, string>> mismatches;
		// .pairs files whose reads are assigned to the fragment ends of _fends: what became of their read pairs
		bool fends_of_pairs = false;
		// the chromosomes of _fends that the database does not have, and the number of those it has
		UnknownChroms fends_unknown;
		uint64_t num_fends_matched = 0;
		PairsCounts counts = {};
		string counts_msg;

		// Each stage has its own RdbInitializer: the multitasking state (shared memory, kid bookkeeping)
		// is set up once per RdbInitializer, so the kids of each stage need a fresh one. A new RdbInitializer
		// also clears a pending Ctrl-C, so the stages check for one before they end.
		{
			RdbInitializer rdb_init;

			if (!Rf_isString(_track) || Rf_length(_track) != 1)
				verror("Track argument is not a string");

			if (!Rf_isNull(_fends) && (!Rf_isString(_fends) || Rf_length(_fends) != 1))
				verror("Fends argument is not a string");

			if (!Rf_isString(_contacts) || Rf_length(_contacts) < 1)
				verror("Contacts argument is not a string");

			if (!is_true_or_false(_allow_duplicates))
				verror("Allow duplicates argument is not a boolean");

			if (Rf_length(_min_mapq) != 1 || (!Rf_isReal(_min_mapq) && !Rf_isInteger(_min_mapq)))
				verror("min.mapq argument is not an integer");

			double min_mapq_value = Rf_isReal(_min_mapq) ? REAL(_min_mapq)[0] :
				INTEGER(_min_mapq)[0] == NA_INTEGER ? NA_REAL : INTEGER(_min_mapq)[0];

			if (!R_FINITE(min_mapq_value) || min_mapq_value != floor(min_mapq_value))
				verror("min.mapq argument is not an integer");
			if (min_mapq_value < 0)
				verror("min.mapq cannot be negative");

			// a MAPQ of a .pairs file has at most 18 digits (parse_count)
			int64_t min_mapq = (int64_t)min(min_mapq_value, 1e18);

			if (Rf_length(_pairs_part_size) != 1 || (!Rf_isReal(_pairs_part_size) && !Rf_isInteger(_pairs_part_size)))
				verror("Pairs part size argument is not a number");

			double part_size_value = Rf_isReal(_pairs_part_size) ? REAL(_pairs_part_size)[0] : INTEGER(_pairs_part_size)[0];
			int64_t part_size = part_size_value >= 1 ? (int64_t)min(part_size_value, 1e18) : 1;

			IntervUtils iu(_envir);
			const char *track = CHAR(STRING_ELT(_track, 0));
			dirname = create_track_dir(_envir, track);

			// The number of contacts might be huge. We might not be even able to hold the contacts of one chromosome in the memory and to build the quad tree with it.
			// Our strategy is therefore that:
			// 1. Read the contacts and split them into binary files each holding the contacts of specific pair of chromosomes.
			// 2. Check what is the number of contacts in a chromosome pair and based on that number decide how many subtrees would be needed in StatQuadTreeCachedSerializer.
			//    (Creating a quad tree through seriaizer would be the only feasible method considering the enormous number of contacts.)
			//    Split contacts of a chromosome pair of several subtrees to binary files - each holding contacts of a subtree. We assume that we will be able to hold in the memory the contacts of one subtree.
			// 3. Read the contacts of a subtree, sum up the duplicates and insert them to StatQuadTreeCachedSerializer.
			// Step 1 runs in parallel over the input files, steps 2 and 3 over the chromosome pairs (see GTrack2DImport.h).

			// STAGE 1: Read the contacts and split them into binary files each holding the contacts of specific pair of chromosomes.
			vector<string> fnames;

			for (int ifile = 0; ifile < Rf_length(_contacts); ++ifile)
				fnames.push_back(CHAR(STRING_ELT(_contacts, ifile)));

			if (!Rf_isNull(_fends)) {
				get_files_sizes(_contacts); // reports a file that is not there

				size_t num_pairs_files = count_if(fnames.begin(), fnames.end(), is_pairs_file);
				size_t iother = find_if_not(fnames.begin(), fnames.end(), is_pairs_file) - fnames.begin();

				if (num_pairs_files && num_pairs_files < fnames.size())
					verror("File %s is not a .pairs file and other contacts files are: with fends import them separately", fnames[iother].c_str());
				if (!num_pairs_files && min_mapq > 0)
					verror("File %s is not a .pairs file: min.mapq filters the contacts of .pairs files only", fnames[iother].c_str());
				fends_of_pairs = num_pairs_files > 0;
			}

			if (Rf_isNull(_fends) || fends_of_pairs) {
				Fragments fragments;

				if (fends_of_pairs) {
					const char *fends_fname = CHAR(STRING_ELT(_fends, 0));
					FendIndex fends;

					num_fends_matched = read_fends(iu.get_chromkey(), fends_fname, fends, fends_unknown);

					verify_chroms_matched(iu.get_chromkey(), fends_fname, fends_unknown, num_fends_matched, _envir);
					fragments.init(fends, fends_fname, iu.get_chromkey());
				}
				srcname = import_src_name(fnames);
				num_matched = process_contacts_as_intervals(iu, _contacts, dirname, min_mapq, part_size, fends_of_pairs ? &fragments : NULL,
				                                            unknown, mismatches, counts);
				if (fends_of_pairs)
					counts_msg = pairs_counts_message(counts, min_mapq, srcname, CHAR(STRING_ELT(_fends, 0)));
			} else {
				srcname = CHAR(STRING_ELT(_fends, 0));
				num_matched = process_contacts_as_fends(iu, _contacts, _fends, dirname, unknown);
			}

			pairs = list_pair_files(dirname);
			verify_chroms_matched(iu.get_chromkey(), srcname.c_str(), unknown, num_matched, _envir);
			if (pairs.empty()) {
				if (fends_of_pairs && counts.pairs)
					verror("%s. A 2D track needs at least one contact.", counts_msg.c_str());
				if (!Rf_isNull(_fends) && !fends_of_pairs)
					verror("No contact of %s could be placed: none was read, or their fragment ends are missing from %s or lie on chromosomes "
						   "that the genome database does not have. A 2D track needs at least one contact.",
						   import_src_name(fnames).c_str(), srcname.c_str());

				string duplicates = counts.duplicates ? " (" + to_string(counts.duplicates) + " line(s) marked as duplicates, pair_type DD, were skipped)" : string();

				if (num_matched) {
					string mapq = min_mapq ? " and a MAPQ of at least " + to_string(min_mapq) + " on both reads" : string();

					verror("No contact of %s has both of its chromosomes in the genome database%s, so nothing is left to import: a 2D track needs at least one contact%s",
						   srcname.c_str(), mapq.c_str(), duplicates.c_str());
				}
				verror("No contacts were read from %s: a 2D track needs at least one%s", srcname.c_str(), duplicates.c_str());
			}
			check_interrupt();
		}

		bool allow_duplicates = LOGICAL(_allow_duplicates)[0];

		split_and_build(_envir, pairs, CONTACT_RECORD_SIZE, contacts_num_subtrees,
			[&](IntervUtils &iu, const PairFiles &pair_files) { return split_pair(iu, dirname, pair_files); },
			CONTACT_MEM,
			[&](IntervUtils &iu, const PairFiles &pair_files) { write_pair(iu, dirname, pair_files, allow_duplicates); });

		// the chromosomes that got data, not all the names that matched
		RdbInitializer rdb_init;
		report_skipped_chroms(srcname.c_str(), unknown, pairs_num_chroms(pairs), _envir);
		if (fends_of_pairs)
			report_skipped_chroms(CHAR(STRING_ELT(_fends, 0)), fends_unknown, num_fends_matched, _envir);

		if (fends_of_pairs)
			add_pending_diagnostic(_envir, "message", (counts_msg + ".").c_str());
		else if (counts.duplicates) {
			string msg = to_string(counts.duplicates) + " line(s) in " + srcname +
				" are marked as duplicates (pair_type DD) and were skipped.";

			add_pending_diagnostic(_envir, "message", msg.c_str());
		}

		for (const auto &mismatch : mismatches) {
			string msg = "The #chromsize lines of " + mismatch.first + " give other sizes than the genome database for " +
				mismatch.second + ": the file may have been aligned to another assembly";

			add_pending_diagnostic(_envir, "warning", msg.c_str());
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	} catch (const std::exception &e) {
		rerror("%s", e.what());
	}

	return R_NilValue;
}

}
