// gdb.install_redb: the restriction fragments of a genome, as the text files and Sparse tracks of the
// lab's TG3C scripts (map3c::ReDB::build_from_genome and re_frags_to_fends_tab.pl in umi4cPackage).
//
// The files have readers outside misha, so what those scripts wrote is kept as it was:
// - a fragment of the sites p < q is [p + CUT_OFFSET, q + CUT_OFFSET) whatever the enzyme's cut
//   position; the first one of a chromosome has p = 0
// - its length and its base counts are those of [p, q), not of the shifted fragment
// - each site uses up a fragment id, also the ones that give no fragment: a site at position 0 and
//   one max_frag or more after the previous site
// - the bases after the last site of a chromosome are in no fragment and use up no id

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "BufferedFile.h"
#include "GenomeSeqFetch.h"
#include "GenomeTrackSparse.h"
#include "rdbinterval.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

namespace {

const int64_t CUT_OFFSET = 2;

// Appends tab-separated lines to a file that exists
class TabWriter {
public:
	explicit TabWriter(const string &path) {
		if (m_file.open(path.c_str(), "ab"))
			TGLError("Failed to open %s: %s", path.c_str(), strerror(errno));
	}

	TabWriter &operator<<(const string &s) { sep(); m_buf += s; return *this; }
	TabWriter &operator<<(int64_t v) { sep(); m_buf += to_string(v); return *this; }

	void end_line() {
		m_buf += '\n';
		m_line_start = true;
		if (m_buf.size() >= FLUSH_SIZE)
			flush();
	}

	void finish() {
		flush();
		if (m_file.flush())
			fail();
	}

private:
	static const size_t FLUSH_SIZE = 1 << 20;

	BufferedFile m_file;
	string       m_buf;
	bool         m_line_start = true;

	void sep() {
		if (!m_line_start)
			m_buf += '\t';
		m_line_start = false;
	}

	void flush() {
		if (!m_buf.empty() && m_file.write(m_buf.data(), m_buf.size()) != m_buf.size())
			fail();
		m_buf.clear();
	}

	void fail() { TGLError("Failed to write %s: %s", m_file.file_name().c_str(), strerror(errno)); }
};

// The files of one chromosome in two tracks: one with a value per fragment and one with the value at
// the first and the last base of each fragment. Created with the first fragment; without any,
// create() makes the empty files that a per-chromosome database needs. Nothing is written when there
// are no track directories (a FASTA genome).
class FragTracks {
public:
	FragTracks(const string &frag_dir, const string &fend_dir, const string &filename, int chromid) :
		m_frag_path(frag_dir + "/" + filename), m_fend_path(fend_dir + "/" + filename), m_chromid(chromid), m_on(!frag_dir.empty()) {}

	void create() {
		if (m_created || !m_on)
			return;
		m_frags.init_write(m_frag_path.c_str(), m_chromid);
		m_fends.init_write(m_fend_path.c_str(), m_chromid);
		m_created = true;
	}

	void write(int64_t start, int64_t end, float val) {
		if (!m_on)
			return;
		create();
		m_frags.write_next_interval(GInterval(m_chromid, start, end, 0), val);
		m_fends.write_next_interval(GInterval(m_chromid, start, start + 1, 0), val);
		// both ends of a 1 bp fragment are the same base
		if (end - 1 > start)
			m_fends.write_next_interval(GInterval(m_chromid, end - 1, end, 0), val);
	}

private:
	string            m_frag_path, m_fend_path;
	int               m_chromid;
	bool              m_on;
	bool              m_created = false;
	GenomeTrackSparse m_frags, m_fends;
};

// The lines of a per-fragment file and of its per-end file
void write_lines(TabWriter &frags, TabWriter &fends, const string &chrom, int64_t start, int64_t end, const string &val)
{
	frags << chrom << start << end << val;
	frags.end_line();
	fends << chrom << start << start + 1 << val;
	fends.end_line();
	fends << chrom << end - 1 << end << val;
	fends.end_line();
}

string format_val(double val)
{
	if (std::isnan(val))
		return "nan";
	char buf[64];
	snprintf(buf, sizeof(buf), "%.15g", val);
	return buf;
}

} // namespace

extern "C" {

// Appends the fragments of the chromosomes _chroms to the text files <_prefix>.frags, .fends,
// .frags_cont, _flen and _gc and fe<re_seq>_flen and _gc in _dir, and writes the files of these
// chromosomes of the four tracks in _track_dirs (flen, gc, fe flen, fe gc), none if it is empty.
// _fid: the id of the first site. Fragments of _max_frag bases or more are left out.
// Returns list(next id, number of fragments, chromosomes, starts, ends), the last three (the
// chromosome as an index into _chroms from 1) NULL unless _return_frags.
SEXP gredb_write_frags(SEXP _re_seq, SEXP _chroms, SEXP _dir, SEXP _track_dirs, SEXP _fid, SEXP _max_frag,
                       SEXP _return_frags, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		const string re_seq = CHAR(STRING_ELT(_re_seq, 0));
		const string dir = CHAR(STRING_ELT(_dir, 0));
		const int64_t max_frag = (int64_t)REAL(_max_frag)[0];
		const bool return_frags = LOGICAL(_return_frags)[0];
		int64_t fid = (int64_t)REAL(_fid)[0];
		int64_t num_frags = 0;
		string track_dirs[4];
		for (int i = 0; i < min(4, Rf_length(_track_dirs)); ++i)
			track_dirs[i] = CHAR(STRING_ELT(_track_dirs, i));

		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		const bool empty_files = !is_db_indexed(_envir);
		GenomeSeqFetch seqfetch;
		seqfetch.set_seqdir(string(get_groot(_envir)) + "/seq");

		const string base = dir + "/" + re_seq, fe_base = dir + "/fe" + re_seq;
		TabWriter frags(base + ".frags"), fends(base + ".fends"), cont(base + ".frags_cont");
		TabWriter flen(base + "_flen"), gc(base + "_gc"), fe_flen(fe_base + "_flen"), fe_gc(fe_base + "_gc");

		vector<char> seq;
		vector<int> out_chrom;
		vector<double> out_start, out_end;

		for (int ichrom = 0; ichrom < Rf_length(_chroms); ++ichrom) {
			const string chrom = CHAR(STRING_ELT(_chroms, ichrom));
			const int chromid = chromkey.chrom2id(chrom);
			const int64_t size = (int64_t)chromkey.get_chrom_size(chromid);
			// the .frags, .fends and .frags_cont files name the chromosomes without "chr"
			const string short_chrom = chrom.compare(0, 3, "chr") ? chrom : chrom.substr(3);
			const string filename = GenomeTrack::get_1d_filename(chromkey, chromid);
			FragTracks flen_tracks(track_dirs[0], track_dirs[2], filename, chromid);
			FragTracks gc_tracks(track_dirs[1], track_dirs[3], filename, chromid);
			if (empty_files) {
				flen_tracks.create();
				gc_tracks.create();
			}

			check_interrupt();
			if (size < (int64_t)re_seq.size())
				continue;
			seqfetch.read_interval(GInterval(chromid, 0, size, 0), chromkey, seq);
			if ((int64_t)seq.size() < size) {
				char msg[1000];
				snprintf(msg, sizeof(msg),
				         "The sequence of %s has %lld bases, while chrom_sizes.txt says %lld: the fragments are those of the sequence",
				         chrom.c_str(), (long long)seq.size(), (long long)size);
				add_pending_diagnostic(_envir, "warning", msg);
			}
			for (char &c : seq) {
				if (c >= 'a' && c <= 'z')
					c -= 'a' - 'A';
			}

			const char *s = seq.data(), *s_end = s + seq.size();
			int64_t prev = 0;
			for (const char *p = s; (p = (const char *)memmem(p, s_end - p, re_seq.data(), re_seq.size())); ++p, ++fid) {
				const int64_t pos = p - s;
				if (pos && pos - prev < max_frag) {
					int64_t counts[256] = {0};
					for (int64_t i = prev; i < pos; ++i)
						++counts[(unsigned char)s[i]];
					const int64_t na = counts['A'], nc = counts['C'], ng = counts['G'], nt = counts['T'];
					const int64_t total = na + nc + ng + nt;
					// per mille, rounded down
					const double gc_frac = (total ? 1000 * (nc + ng) / total : 0) / 1000.;
					const int64_t start = prev + CUT_OFFSET, end = pos + CUT_OFFSET, len = pos - prev;

					frags << fid << short_chrom << start << end;
					frags.end_line();
					fends << 2 * fid << short_chrom << start;
					fends.end_line();
					fends << 2 * fid + 1 << short_chrom << end - 1;
					fends.end_line();
					cont << fid << short_chrom << start << end << na << nc << ng << nt;
					cont.end_line();
					write_lines(flen, fe_flen, chrom, start, end, to_string(len));
					write_lines(gc, fe_gc, chrom, start, end, format_val(gc_frac));
					flen_tracks.write(start, end, (float)len);
					gc_tracks.write(start, end, (float)gc_frac);

					if (return_frags) {
						out_chrom.push_back(ichrom + 1);
						out_start.push_back((double)start);
						out_end.push_back((double)end);
					}
					if (!(++num_frags % 10000))
						check_interrupt();
				}
				prev = pos;
			}
		}

		for (TabWriter *f : {&frags, &fends, &cont, &flen, &gc, &fe_flen, &fe_gc})
			f->finish();

		SEXP answer = rprotect_ptr(RSaneAllocVector(VECSXP, 5));
		SET_VECTOR_ELT(answer, 0, Rf_ScalarReal((double)fid));
		SET_VECTOR_ELT(answer, 1, Rf_ScalarReal((double)num_frags));
		if (return_frags) {
			SEXP chrom = RSaneAllocVector(INTSXP, out_chrom.size());
			SET_VECTOR_ELT(answer, 2, chrom);
			SEXP start = RSaneAllocVector(REALSXP, out_start.size());
			SET_VECTOR_ELT(answer, 3, start);
			SEXP end = RSaneAllocVector(REALSXP, out_end.size());
			SET_VECTOR_ELT(answer, 4, end);
			copy(out_chrom.begin(), out_chrom.end(), INTEGER(chrom));
			copy(out_start.begin(), out_start.end(), REAL(start));
			copy(out_end.begin(), out_end.end(), REAL(end));
		}
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

// Appends to <re_seq>_map and fe<re_seq>_map in _dir the values _vals of the fragments that
// gredb_write_frags returned for _chroms, and writes the files of these chromosomes of the two
// tracks in _track_dirs (map, fe map), none if it is empty.
SEXP gredb_write_map(SEXP _re_seq, SEXP _chroms, SEXP _dir, SEXP _track_dirs, SEXP _frag_chroms, SEXP _starts,
                     SEXP _ends, SEXP _vals, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		const string re_seq = CHAR(STRING_ELT(_re_seq, 0));
		const string dir = CHAR(STRING_ELT(_dir, 0));
		string frag_dir, fend_dir;
		if (Rf_length(_track_dirs)) {
			frag_dir = CHAR(STRING_ELT(_track_dirs, 0));
			fend_dir = CHAR(STRING_ELT(_track_dirs, 1));
		}
		const int64_t num_frags = Rf_xlength(_starts);
		if (!Rf_isReal(_vals) || Rf_xlength(_vals) != num_frags)
			verror("Expected %ld mappability values, one per fragment", (long)num_frags);

		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		const bool empty_files = !is_db_indexed(_envir);
		TabWriter map(dir + "/" + re_seq + "_map"), fe_map(dir + "/fe" + re_seq + "_map");

		int64_t i = 0;
		for (int ichrom = 0; ichrom < Rf_length(_chroms); ++ichrom) {
			const string chrom = CHAR(STRING_ELT(_chroms, ichrom));
			const int chromid = chromkey.chrom2id(chrom);
			FragTracks tracks(frag_dir, fend_dir, GenomeTrack::get_1d_filename(chromkey, chromid), chromid);
			if (empty_files)
				tracks.create();

			for (; i < num_frags && INTEGER(_frag_chroms)[i] == ichrom + 1; ++i) {
				const int64_t start = (int64_t)REAL(_starts)[i], end = (int64_t)REAL(_ends)[i];
				// the text holds the value as the track stores it
				const float val = (float)REAL(_vals)[i];
				write_lines(map, fe_map, chrom, start, end, format_val(val));
				tracks.write(start, end, val);
				if (!(i % 10000))
					check_interrupt();
			}
		}
		map.finish();
		fe_map.finish();
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}
