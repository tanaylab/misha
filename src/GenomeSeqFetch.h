/*
 * GenomeSeqFetch.h
 *
 *  Created on: Nov 21, 2010
 *      Author: hoichman
 */

#ifndef GENOMESEQFETCH_H_
#define GENOMESEQFETCH_H_

#include <algorithm>
#include <cstring>
#include <memory>
#include <string>
#include <typeinfo>
#include <unordered_map>
#include <vector>

#include "BufferedFile.h"
#include "GenomeChromKey.h"
#include "GenomeUtils.h"
#include "GInterval.h"
#include "ReadAhead.h"
#include "TGLException.h"

// Forward declaration
class GenomeIndex;

// One substituted base, applied by read_interval() to every read that covers
// it (gextract.variants). chromid -1 means none.
struct SeqSubstitution {
	int     chromid = -1;
	int64_t pos = -1;
	char    base = 0;   // 'A', 'C', 'G' or 'T'

	bool operator==(const SeqSubstitution &o) const {
		return chromid == o.chromid && pos == o.pos && base == o.base;
	}
};

// Literal edits of one sequence (a chromosome, or the edits of one window): edit i writes seq[i]
// in place of [start[i], end[i]). After finish() they are sorted by (start, end), equal ones in
// the order given, and do not overlap; an insertion at p may come before an edit that starts
// at p. These are the edits and the order of PyMisha's gseq_extract_edited.
struct SeqEdits {
	std::vector<int64_t>     start, end;
	std::vector<std::string> seq;
	// Whether overwrite() gives each base it writes the case of the base it replaces
	bool ref_case = false;

	bool empty() const { return start.empty(); }
	void add(int64_t s, int64_t e, std::string bases);
	// Sorts and checks the edits; throws TGLException for end < start or an overlap.
	void finish();
	// The n edits given, which are sorted as finish() leaves them, in place of the edits held.
	// Allocates nothing once the vectors have grown, short of bases too long for a string to
	// keep in place.
	// Edit i writes the bases [at[i], at[i + 1]) of chars.
	void assign_sorted(const int64_t *s, const int64_t *e, const char *chars, const uint32_t *at, size_t n);

	// Writes the edits that keep the length over buf, which holds [pos, pos + n).
	void overwrite(int64_t pos, char *buf, int64_t n) const;
	// Whether an edit that changes the length touches [a, b] (both ends included, so that an
	// insertion at either end counts).
	bool changes_length(int64_t a, int64_t b) const;

	// The len bases of the window [wstart, wstart + len) after the edits, to out. Where the
	// length changes the anchor (0 the window's start, 1 its end, 2 its middle) keeps its place
	// and bases leave or enter at the far edge, by this rule: an edit before the
	// anchor moves the sequence on its left, an insertion at the anchor goes to its right, an
	// edit across the anchor counts for its part before it. ref(pos, n, dst) writes the n
	// reference bases from pos.
	template <class Ref> void window(int64_t wstart, int64_t len, int anchor, Ref &&ref, char *out) const;

private:
	std::vector<int64_t> m_after;     // length change up to and with edit i
	std::vector<size_t>  m_changing;  // the edits that change the length

	// Position of edit i in the edited sequence
	int64_t edited_start(size_t i) const { return start[i] + (i ? m_after[i - 1] : 0); }
	// Checks the sorted edits and fills m_after and m_changing
	void index();
};

// The edits of the rows of an iterator, each row's sorted as SeqEdits::finish() sorts them, in
// one set of columns: those of row rows[k] are [first[k], first[k + 1]), and edit i writes the
// bases [seq_at[i], seq_at[i + 1]) of bases. Not changed once set, so that the fetchers of one
// query read the same one.
struct SeqRowEdits {
	std::vector<int64_t>  rows;    // the rows that have edits, ascending
	std::vector<uint32_t> first;   // rows.size() + 1 offsets into the columns
	const int64_t        *start = nullptr, *end = nullptr;
	std::vector<uint32_t> seq_at;  // one more than the edits
	std::vector<char>     bases;
	std::vector<uint8_t>  changing;   // per row of rows: whether one of its edits changes the length
	bool                  ref_case = false;

	bool empty() const { return rows.empty(); }
	// Takes edit i as the bases [at[i], at[i + 1]) of chars in place of [s[i], e[i]) of row
	// row[i], at.size() - 1 edits. Sorts them by row, and within a row as SeqEdits::finish()
	// does; throws TGLException for end < start or an overlap within a row. With keep, s and e
	// stay as they are for as long as this object is read, and are read in place when they
	// are sorted already.
	void set(const int64_t *row, const int64_t *s, const int64_t *e, std::vector<char> &&chars, std::vector<uint32_t> &&at,
	         bool keep = false);
	// The index in rows of a row, rows.size() when it has no edits. hint: the index the
	// previous call returned (rows are mostly asked for in ascending order).
	size_t find(int64_t row, size_t hint) const;
	// SeqEdits::overwrite() with the edits of rows[k]
	void overwrite(size_t k, int64_t pos, char *buf, int64_t n) const;

	SeqRowEdits() {}
	SeqRowEdits(const SeqRowEdits &) = delete;
	SeqRowEdits &operator=(const SeqRowEdits &) = delete;
	virtual ~SeqRowEdits() {}

private:
	std::vector<int64_t> m_start, m_end;   // start and end, unless they are the caller's
};

template <class Ref> void SeqEdits::window(int64_t wstart, int64_t len, int anchor, Ref &&ref, char *out) const
{
	const int64_t a = wstart + (anchor == 1 ? len : anchor == 2 ? len / 2 : 0);
	const size_t n = start.size();

	// the length change of the edits that start before the anchor; of these only the last can
	// end past it
	const size_t before = std::lower_bound(start.begin(), start.end(), a) - start.begin();
	int64_t shift = before ? m_after[before - 1] : 0;
	if (before && end[before - 1] > a) {
		const size_t j = before - 1;
		const int64_t m = (int64_t)seq[j].size();
		shift -= m - (end[j] - start[j]) + std::max<int64_t>(a - start[j] - m, 0);
	}

	// q walks the edited sequence; i is the last edit at or before q
	int64_t q = wstart + shift;
	const int64_t qend = q + len;
	size_t lo = 0, hi = n;
	while (lo < hi) {
		const size_t mid = (lo + hi) / 2;
		if (edited_start(mid) <= q)
			lo = mid + 1;
		else
			hi = mid;
	}
	int64_t i = (int64_t)lo - 1;
	while (q < qend) {
		while (i + 1 < (int64_t)n && edited_start(i + 1) <= q)
			++i;
		int64_t cnt;
		if (i >= 0 && q < edited_start(i) + (int64_t)seq[i].size()) {
			const int64_t k = q - edited_start(i);
			cnt = std::min<int64_t>((int64_t)seq[i].size() - k, qend - q);
			memcpy(out, seq[i].data() + k, cnt);
		} else {
			cnt = (i + 1 < (int64_t)n ? std::min(edited_start(i + 1), qend) : qend) - q;
			ref(q - (i >= 0 ? m_after[i] : 0), cnt, out);
		}
		q += cnt;
		out += cnt;
	}
}

// -------------------- GenomeSeqFetch  -----------------------
// !!!!!!!!! IN CASE OF ERROR THIS CLASS THROWS TGLException  !!!!!!!!!!!!!!!!
//
// !!!!!!!!! NEVER READ THROUGH ONE INSTANCE FROM SEVERAL FORKED PROCESSES !!!!!!!!!!!!!!!!
// Forked processes inherit the same open file description, i.e. the same file offset, so two
// children seeking and reading concurrently hand each other's bytes back -- silently, with the
// right length and the wrong bases. Multitasking code must construct its GenomeSeqFetch (and
// anything owning one, such as TrackExprScanner) AFTER distribute_task() returns in the child.
// set_seqdir() opens genome.seq immediately on an indexed database (and genome.fa on a FASTA
// genome), and the per-chromosome mode keeps its file open across reads, so every format is affected.

class GenomeSeqFetch {
public:
	// FASTA_READ_FAILED: the FASTA of a FASTA genome or its index cannot be read as the index says
	enum Errors { FILE_READ_FAILED, INVALID_INTERVAL, FASTA_READ_FAILED };

	// Whether e is a failed read of the FASTA of a FASTA genome. The sequence virtual tracks give 0
	// or NaN for an interval whose sequence cannot be read, except for this, which they raise.
	static bool is_fasta_read_error(const TGLException &e) {
		return e.type() == typeid(GenomeSeqFetch) && e.code() == FASTA_READ_FAILED;
	}

	GenomeSeqFetch();
	~GenomeSeqFetch();

	void set_seqdir(const std::string &dir);
	void set_substitution(const SeqSubstitution &sub);
	// Whether reads currently carry a substituted base (gextract.variants).
	bool has_substitution() const { return m_sub.chromid >= 0; }
	void read_interval(const GInterval &interval, const GenomeChromKey &chromkey, std::vector<char> &result);

	// Asks the kernel to read ahead the sequence of these intervals, cut to their chromosomes,
	// before they are read (ReadAhead.h); budget is lowered by the bytes asked for. Nothing for a
	// FASTA genome.
	void ask_read_ahead(const GInterval *intervals, size_t num_intervals, const GenomeChromKey &chromkey,
	                    uint64_t &budget);

	// The edits every read carries from now on, by chromosome id, and the anchor of those that
	// change the length (as SeqEdits::window takes it). An edit that keeps the length is
	// written over each read. One that changes it is seen only by the reads inside a piece
	// (set_piece) that it touches.
	void set_edits(std::vector<SeqEdits> &&edits, int anchor);
	// Edits by row of the query's iterator in place of edits by chromosome: reads carry the
	// edits of the row set_row() names, on that row's chromosome only.
	void set_row_edits(std::shared_ptr<const SeqRowEdits> edits, int anchor);
	bool has_row_edits() const { return (bool)m_row_edits; }
	// Called before the reads of an iterator row, on chromid. Returns whether the bases that
	// reads return may have changed since the previous row (either has edits), so that scores
	// kept from earlier reads must be dropped. Leaves piece mode when they may.
	bool set_row(int64_t row, int chromid);
	bool has_edits() const { return !m_edits.empty() || m_row_edits; }
	// Called before the reads of [start, end) of chromid. When an edit that changes the length
	// touches it, the reads inside it are served from the piece's edited sequence
	// (SeqEdits::window), until the next call; otherwise reads take the usual path. Returns
	// whether the bases that reads return may have changed since the previous call (a piece was
	// entered, replaced or left), so that scores kept from earlier reads must be dropped.
	bool set_piece(int chromid, int64_t start, int64_t end, const GenomeChromKey &chromkey);
	// Whether a read may differ from the same read at another time (a piece, a row with edits):
	// a scorer must then not keep or score bases beyond the read it was asked for. A scorer
	// drops what it kept when set_row() says the reads changed.
	bool exact_reads() const { return m_piece_on || row_has_edits(); }
	// The n reference bases from pos of chromid, without edits, to dst; 'N' outside the chromosome.
	void read_reference(int chromid, int64_t pos, int64_t n, const GenomeChromKey &chromkey, char *dst);

private:
	std::string  m_seqdir;
	int          m_cur_chromid;
	BufferedFile m_bfile;
	SeqSubstitution m_sub;

	std::vector<SeqEdits> m_edits;
	std::shared_ptr<const SeqRowEdits> m_row_edits;   // nullptr when no row has edits
	size_t                m_row_idx = 0;         // the current row in m_row_edits->rows; their number
	                                             // when it has no edits
	size_t                m_row_hint = 0;        // the last row found there
	SeqEdits              m_row_buf;             // the edits of the current row when one changes the length
	const SeqEdits       *m_row_cur = nullptr;   // m_row_buf then, or nullptr: edits that keep the
	                                             // length are read from m_row_edits as they are
	int                   m_row_chromid = -1;
	int                   m_anchor = 0;
	bool                  m_piece_on = false;
	int                   m_piece_chromid = -1;
	int64_t               m_piece_start = 0;
	std::vector<char>     m_piece;
	std::vector<char>     m_ref_buf;

	bool row_has_edits() const { return m_row_edits && m_row_idx < m_row_edits->rows.size(); }

	// The edits that reads of chromid carry now, short of those of a row where none changes
	// the length; nullptr for none
	const SeqEdits *edits_of(int chromid) const {
		if (m_row_edits)
			return chromid == m_row_chromid ? m_row_cur : nullptr;
		return chromid >= 0 && chromid < (int)m_edits.size() && !m_edits[chromid].empty() ? &m_edits[chromid] : nullptr;
	}

	// The bases of interval as the genome has them, on the forward strand
	void read_raw(const GInterval &interval, const GenomeChromKey &chromkey, std::vector<char> &result);

	// Read-ahead for sequential reads, kept apart from m_bfile's buffer, which is small for
	// scattered intervals. Offsets are positions in the open file; the previous read decides
	// whether the next one is sequential.
	std::vector<char>  m_readahead;
	int64_t            m_readahead_start;
	int64_t            m_readahead_end;
	int64_t            m_prev_start;
	int64_t            m_prev_end;

	// Reads size bytes at offset of the open file into buf; returns the number of bytes read.
	uint64_t read_file(int64_t offset, char *buf, uint64_t size);
	void reset_readahead();

	// ask_read_ahead: what was asked for or skipped last, by chromosome (offsets in its file), and
	// the ranges of a call
	std::unordered_map<int, ReadAhead::Last> m_ra_last;
	std::vector<ReadAhead::Range> m_ra_ranges;

	// Single-interval cache for sequence-based vtracks
	bool               m_cache_valid;
	GInterval          m_cached_interval;
	std::vector<char>  m_cached_seq;

	// Indexed genome support
	bool               m_indexed_mode;
	GenomeIndex*       m_index;

	// FASTA genome (seq/genome.fa with its .fai in the root that gsetroot() makes for a FASTA file,
	// marked by seq/fasta_genome): name -> .fai line
	struct FaiEntry { int64_t size, offset, line_bases, line_bytes; };
	bool                                      m_fasta_mode;
	std::string                               m_fasta_name;
	std::unordered_map<std::string, FaiEntry> m_fai;
	void read_fasta(const GInterval &interval, const GenomeChromKey &chromkey, std::vector<char> &result);
	void load_fai(const std::string &fai_path, int64_t fasta_size);
};

#endif /* GENOMESEQFETCH_H_ */
