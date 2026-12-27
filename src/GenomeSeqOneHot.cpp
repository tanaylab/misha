// gseq.onehot / gextract.windows: one-hot arrays of genomic windows, read straight from the
// sequence store (no character strings in between), and of character strings. The encoding
// itself is in SeqOneHot.h, shared verbatim with pymisha.

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "port.h"

#include "GenomeSeqFetch.h"
#include "ReadAhead.h"
#include "SeqOneHot.h"
#include "rdbinterval.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

// The most windows gseq.onehot encodes after one read-ahead of their sequence
static const int64_t ONEHOT_PART_WINDOWS = 65536;

// dtype codes, as R/sequence-onehot.R passes them
enum OneHotType { ONEHOT_RAW = 0, ONEHOT_INTEGER = 1, ONEHOT_DOUBLE = 2 };

static SEXPTYPE onehot_sexptype(SEXP _dtype)
{
	if (!Rf_isInteger(_dtype) || Rf_length(_dtype) != 1)
		verror("dtype must be an integer code");
	switch (INTEGER(_dtype)[0]) {
	case ONEHOT_RAW: return RAWSXP;
	case ONEHOT_INTEGER: return INTSXP;
	case ONEHOT_DOUBLE: return REALSXP;
	default: verror("Unknown dtype code %d", INTEGER(_dtype)[0]);
	}
	return RAWSXP;
}

static bool codes_flag(SEXP _codes)
{
	if (!Rf_isLogical(_codes) || Rf_length(_codes) != 1)
		verror("codes must be logical");
	return LOGICAL(_codes)[0] == TRUE;
}

// An array of dim c(num, 4, width) of the given type, or c(num, width) for base codes, protected.
static SEXP alloc_onehot(SEXPTYPE type, int64_t num, int64_t width, bool codes)
{
	R_xlen_t len = (R_xlen_t)num * (codes ? 1 : 4) * (R_xlen_t)width;
	SEXP answer;
	SEXP dim;

	// not initialized: the encoders write every element, zeros included
	rprotect(answer = RSaneAllocVector(type, len));

	rprotect(dim = RSaneAllocVector(INTSXP, codes ? 2 : 3));
	INTEGER(dim)[0] = (int)num;
	if (!codes)
		INTEGER(dim)[1] = 4;
	INTEGER(dim)[codes ? 1 : 2] = (int)width;
	Rf_setAttrib(answer, R_DimSymbol, dim);
	runprotect(dim);
	return answer;
}

// Base codes of gseq.onehot(codes = TRUE): the channel of the base (A 0, C 1, G 2, T 3), 4 for any
// other byte. The table of the reverse complement has the code of the complement.
struct CodeTables {
	unsigned char fwd[256];
	unsigned char rev[256];
	CodeTables() {
		for (int b = 0; b < 256; ++b) {
			const int channel = seqonehot::base2channel((unsigned char)b);
			fwd[b] = channel < 0 ? 4 : channel;
			rev[b] = channel < 0 ? 4 : 3 - channel;
		}
	}
};

static const CodeTables &code_tables()
{
	static const CodeTables tables;
	return tables;
}

// Writes the codes of seq[0, len) into row n of the num x len matrix out.
template <typename T>
static void encode_codes(const char *seq, int64_t len, bool revcomp, int64_t n, int64_t num, T *out)
{
	const unsigned char *useq = (const unsigned char *)seq;
	const unsigned char *tab = revcomp ? code_tables().rev : code_tables().fwd;
	for (int64_t p = 0; p < len; ++p)
		out[n + p * num] = (T)tab[useq[revcomp ? len - 1 - p : p]];
}

// The codes of num windows, as seqonehot::encode_windows gives their one-hot encoding: window i is
// row first_n + i of out, a matrix of total rows.
template <typename T>
static void encode_code_windows(GenomeSeqFetch &seqfetch, const GenomeChromKey &chromkey, const int *chromids,
								const int64_t *starts, const unsigned char *revcomp, int64_t num, int64_t width,
								int64_t first_n, int64_t total, T *out)
{
	const int64_t block = seqonehot::block_size(width);
	const CodeTables &tables = code_tables();
	vector<char> buf(min(block, num) * width);
	vector<char> tmp;
	vector<int64_t> order;

	for (int64_t b0 = 0; b0 < num; b0 += block) {
		const int64_t nb = min(block, num - b0);

		// the reads go in genomic order
		order.resize(nb);
		for (int64_t k = 0; k < nb; ++k)
			order[k] = b0 + k;
		sort(order.begin(), order.end(), [&](int64_t a, int64_t b) {
			return chromids[a] != chromids[b] ? chromids[a] < chromids[b] : starts[a] < starts[b];
		});
		for (int64_t i : order)
			seqonehot::read_padded(seqfetch, chromkey, chromids[i], starts[i], width, tmp, &buf[(i - b0) * width]);

		// one position of every window of the block at a time: consecutive writes land next to each other
		for (int64_t p = 0; p < width; ++p) {
			T *dst = out + first_n + b0 + p * total;
			for (int64_t k = 0; k < nb; ++k) {
				const unsigned char *seq = (const unsigned char *)&buf[k * width];
				dst[k] = (T)(revcomp[b0 + k] ? tables.rev[seq[width - 1 - p]] : tables.fwd[seq[p]]);
			}
		}
		check_interrupt();
	}
}

// The spans of gseq.onehot(mask = ) and gseq.extract(mask = ): _rows (integer, 1-based), _from and
// _to (numeric, 1-based, inclusive), checked against num rows of len positions (len < 0: the length
// of each row is checked by the caller).
static void check_mask_spans(SEXP _rows, SEXP _from, SEXP _to, int64_t num, int64_t len)
{
	if (!Rf_isInteger(_rows) || !Rf_isReal(_from) || !Rf_isReal(_to))
		verror("rows must be integer, from and to numeric");
	int64_t nspans = Rf_xlength(_rows);
	if (Rf_xlength(_from) != nspans || Rf_xlength(_to) != nspans)
		verror("rows, from and to must have the same length");
	for (int64_t i = 0; i < nspans; ++i) {
		int row = INTEGER(_rows)[i];
		double from = REAL(_from)[i];
		double to = REAL(_to)[i];
		if (row == NA_INTEGER || row < 1 || row > num || !R_FINITE(from) || !R_FINITE(to) || from < 1 || to < from ||
			(len >= 0 && to > len))
			verror("Mask span %lld (row %d, %g to %g) is outside the sequences", (long long)(i + 1), row, from, to);
	}
}

template <typename T>
static void mask_spans(T *x, SEXP _rows, SEXP _from, SEXP _to, int64_t num, bool codes)
{
	int64_t nspans = Rf_xlength(_rows);
	for (int64_t i = 0; i < nspans; ++i) {
		int64_t row = INTEGER(_rows)[i] - 1;
		int64_t to = (int64_t)REAL(_to)[i];
		for (int64_t pos = (int64_t)REAL(_from)[i] - 1; pos < to; ++pos) {
			if (codes) {
				x[row + pos * num] = 4;
				continue;
			}
			T *cell = x + row + pos * 4 * num;
			cell[0] = cell[num] = cell[2 * num] = cell[3 * num] = 0;
		}
		if (!(i % 65536))
			check_interrupt();
	}
}

// _chroms: character (normalized chromosome names), _starts: numeric window starts, _width: the
// window width, _revcomp: logical (one per window), _pad: TRUE lets a window run past the ends of
// its chromosome (the outside positions are all zero), _dtype: see OneHotType, _codes: TRUE for a
// matrix of base codes (see CodeTables), where the outside positions are 4. _mrows, _mfrom, _mto: the
// spans of mask = (see check_mask_spans), whose four channels are set to 0 (codes: 4) in the new
// array, or NULL for none.
extern "C" {

SEXP C_gseq_onehot(SEXP _chroms, SEXP _starts, SEXP _width, SEXP _revcomp, SEXP _pad, SEXP _dtype, SEXP _codes, SEXP _mrows,
				   SEXP _mfrom, SEXP _mto, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;
		IntervUtils iu(_envir);

		if (!Rf_isString(_chroms))
			verror("chroms must be a character vector");
		if (!Rf_isReal(_starts) && !Rf_isInteger(_starts))
			verror("starts must be numeric");
		if (!Rf_isLogical(_revcomp) || !Rf_isLogical(_pad) || Rf_length(_pad) != 1)
			verror("revcomp and pad must be logical");
		if ((!Rf_isReal(_width) && !Rf_isInteger(_width)) || Rf_length(_width) != 1)
			verror("width must be a number");

		int64_t num = Rf_xlength(_chroms);
		if (Rf_xlength(_starts) != num || Rf_xlength(_revcomp) != num)
			verror("chroms, starts and revcomp must have the same length");

		int64_t width = (int64_t)(Rf_isReal(_width) ? REAL(_width)[0] : INTEGER(_width)[0]);
		if (width <= 0)
			verror("width must be positive");
		if (num > INT_MAX || width > INT_MAX)
			verror("Too many windows or too wide windows for an R array");

		bool pad = LOGICAL(_pad)[0] == TRUE;
		bool codes = codes_flag(_codes);
		SEXPTYPE type = onehot_sexptype(_dtype);
		const GenomeChromKey &chromkey = iu.get_chromkey();

		vector<int> chromids(num);
		vector<int64_t> starts(num);
		vector<unsigned char> revcomp(num);

		for (int64_t i = 0; i < num; ++i) {
			chromids[i] = chromkey.chrom2id(CHAR(STRING_ELT(_chroms, i)));
			double start = Rf_isReal(_starts) ? REAL(_starts)[i] : (INTEGER(_starts)[i] == NA_INTEGER ? NA_REAL : INTEGER(_starts)[i]);
			if (!R_FINITE(start) || start != (double)(int64_t)start)
				verror("Window %lld: start must be a finite whole number", (long long)(i + 1));
			starts[i] = (int64_t)start;
			if (!pad && (starts[i] < 0 || starts[i] + width > (int64_t)chromkey.get_chrom_size(chromids[i])))
				verror("Window (%s, %lld, %lld) runs past the end of its chromosome (use pad = TRUE to fill with zeros)",
					   chromkey.id2chrom(chromids[i]).c_str(), (long long)starts[i], (long long)(starts[i] + width));
			revcomp[i] = LOGICAL(_revcomp)[i] == TRUE;
		}

		bool masked = !Rf_isNull(_mrows);
		if (masked)
			check_mask_spans(_mrows, _mfrom, _mto, num, width);

		iu.verify_max_data_size((uint64_t)num * width, codes ? "Result matrix of base codes" : "Result one-hot array");
		iu.verify_memory_now("gseq.onehot", (uint64_t)num * width, (codes ? 1 : 4) * (type == RAWSXP ? 1 : type == INTSXP ? sizeof(int) : sizeof(double)), "bases");

		SEXP answer = alloc_onehot(type, num, width, codes);
		seqonehot::Strides s = { 1, num, 4 * num };

		GenomeSeqFetch seqfetch;
		seqfetch.set_seqdir(string(rdb::get_groot(_envir)) + "/seq");

		// The windows are encoded a part at a time, of at most ReadAhead::buffer_bytes() of sequence
		// and ONEHOT_PART_WINDOWS windows, and the reads of a part are asked for ahead (ReadAhead.h)
		const uint64_t part_bytes = ReadAhead::buffer_bytes();
		const int64_t part = max<int64_t>(1, min<int64_t>(ONEHOT_PART_WINDOWS, (int64_t)(part_bytes / (uint64_t)width)));
		vector<GInterval> ahead;
		auto interrupt = []() { check_interrupt(); };
		for (int64_t first = 0; first < num; first += part) {
			const int64_t n = min(part, num - first);
			ahead.clear();
			for (int64_t i = first; i < first + n; ++i)
				ahead.emplace_back(chromids[i], starts[i], starts[i] + width, 0);
			uint64_t budget = part_bytes;
			seqfetch.ask_read_ahead(ahead.data(), ahead.size(), chromkey, budget);

			const int *c = chromids.data() + first;
			const int64_t *st = starts.data() + first;
			const unsigned char *rc = revcomp.data() + first;
			auto encode = [&](auto *out) {
				if (codes)
					encode_code_windows(seqfetch, chromkey, c, st, rc, n, width, first, num, out);
				else
					seqonehot::encode_windows(seqfetch, chromkey, c, st, rc, n, width, first, out, s, interrupt);
			};
			if (type == RAWSXP)
				encode(RAW(answer));
			else if (type == INTSXP)
				encode(INTEGER(answer));
			else
				encode(REAL(answer));
		}

		if (masked) {
			if (type == RAWSXP)
				mask_spans(RAW(answer), _mrows, _mfrom, _mto, num, codes);
			else if (type == INTSXP)
				mask_spans(INTEGER(answer), _mrows, _mfrom, _mto, num, codes);
			else
				mask_spans(REAL(answer), _mrows, _mfrom, _mto, num, codes);
		}

		// still protected: ~RdbInitializer unprotects it on the way out
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

// One-hot (_codes TRUE: base codes) of character strings of equal length (NA is not allowed).
// _revcomp: logical, recycled.
SEXP C_gseq_onehot_strings(SEXP _seqs, SEXP _revcomp, SEXP _dtype, SEXP _codes)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_seqs))
			verror("seqs must be a character vector");
		if (!Rf_isLogical(_revcomp) || Rf_length(_revcomp) < 1)
			verror("revcomp must be logical");

		int64_t num = Rf_xlength(_seqs);
		SEXPTYPE type = onehot_sexptype(_dtype);
		bool codes = codes_flag(_codes);
		int64_t width = 0;

		for (int64_t i = 0; i < num; ++i) {
			SEXP s = STRING_ELT(_seqs, i);
			if (s == NA_STRING)
				verror("Sequence %lld is NA", (long long)(i + 1));
			int64_t len = Rf_xlength(s);
			if (!i)
				width = len;
			else if (len != width)
				verror("All sequences must have the same length (sequence 1 has %lld bases, sequence %lld has %lld)",
					   (long long)width, (long long)(i + 1), (long long)len);
		}
		if (num > INT_MAX || width > INT_MAX)
			verror("Too many or too long sequences for an R array");

		SEXP answer = alloc_onehot(type, num, width, codes);
		seqonehot::Strides st = { 1, num, 4 * num };
		int64_t nrc = Rf_xlength(_revcomp);

		for (int64_t i = 0; i < num; ++i) {
			const char *seq = CHAR(STRING_ELT(_seqs, i));
			bool rc = LOGICAL(_revcomp)[i % nrc] == TRUE;
			auto encode = [&](auto *out) {
				if (codes)
					encode_codes(seq, width, rc, i, num, out);
				else
					seqonehot::encode(seq, width, rc, i, out, st);
			};
			if (type == RAWSXP)
				encode(RAW(answer));
			else if (type == INTSXP)
				encode(INTEGER(answer));
			else
				encode(REAL(answer));
			if (!(i % 4096))
				check_interrupt();
		}

		// still protected: ~RdbInitializer unprotects it on the way out
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}

extern "C" {

// The strings _seqs with bytes from..to of string `row` set to 'N' for every span (_rows, _from,
// _to: 1-based, inclusive; bytes, as the sequences hold one byte a position). The strings without
// a span are the same objects.
SEXP C_gseq_mask_strings(SEXP _seqs, SEXP _rows, SEXP _from, SEXP _to)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_seqs))
			verror("seqs must be a character vector");
		int64_t num = Rf_xlength(_seqs);
		check_mask_spans(_rows, _from, _to, num, -1);
		int64_t nspans = Rf_xlength(_rows);

		// the spans of each row together, in their order
		vector<int64_t> order(nspans);
		for (int64_t i = 0; i < nspans; ++i)
			order[i] = i;
		const int *rows = INTEGER(_rows);
		stable_sort(order.begin(), order.end(), [rows](int64_t a, int64_t b) { return rows[a] < rows[b]; });

		SEXP answer;
		rprotect(answer = Rf_shallow_duplicate(_seqs));
		string buf;
		for (int64_t k = 0; k < nspans;) {
			int64_t row = rows[order[k]] - 1;
			SEXP s = STRING_ELT(_seqs, row);
			if (s == NA_STRING)
				verror("Sequence %lld is NA", (long long)(row + 1));
			int64_t len = Rf_xlength(s);
			buf.assign(CHAR(s), len);
			for (; k < nspans && rows[order[k]] - 1 == row; ++k) {
				int64_t from = (int64_t)REAL(_from)[order[k]];
				int64_t to = (int64_t)REAL(_to)[order[k]];
				if (to > len)
					verror("Mask span %lld (row %lld, %lld to %lld) is outside the sequence of %lld bytes",
						   (long long)(order[k] + 1), (long long)(row + 1), (long long)from, (long long)to, (long long)len);
				memset(&buf[from - 1], 'N', to - from + 1);
			}
			SET_STRING_ELT(answer, row, Rf_mkCharLenCE(buf.data(), (int)len, Rf_getCharCE(s)));
			check_interrupt();
		}
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}
