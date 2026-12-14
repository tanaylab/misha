/*
 * GenomeSeqFetch.h
 *
 *  Created on: Nov 21, 2010
 *      Author: hoichman
 */

#ifndef GENOMESEQFETCH_H_
#define GENOMESEQFETCH_H_

#include <string>
#include <typeinfo>
#include <unordered_map>
#include <vector>

#include "BufferedFile.h"
#include "GenomeChromKey.h"
#include "GenomeUtils.h"
#include "GInterval.h"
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

private:
	std::string  m_seqdir;
	int          m_cur_chromid;
	BufferedFile m_bfile;
	SeqSubstitution m_sub;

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
