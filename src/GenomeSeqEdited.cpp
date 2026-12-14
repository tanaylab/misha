// The bases of genomic windows with literal edits applied, by the anchor rule that the sequence
// virtual tracks with edits read their pieces by (SeqEdits::window). Internal: the tests compare
// it with the rule applied by hand.

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <string>
#include <vector>

#include "GenomeSeqFetch.h"
#include "rdbinterval.h"
#include "rdbutils.h"

using namespace std;
using namespace rdb;

extern "C" {

// Window i is [_starts[i], _starts[i] + _length) of chromosome _chroms[i], with the edits whose
// _owners is i + 1 applied: _eseqs replaces [_estarts, _eends) of the window's chromosome.
// _anchor: 0 left, 1 right, 2 center. Returns one string per window, in the case the genome and
// the edits have; positions outside the chromosome are N.
SEXP C_gseq_edited(SEXP _chroms, SEXP _starts, SEXP _length, SEXP _estarts, SEXP _eends, SEXP _eseqs, SEXP _owners,
                   SEXP _anchor, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_chroms) || !Rf_isReal(_starts) || Rf_xlength(_starts) != Rf_xlength(_chroms) ||
			!Rf_isReal(_length) || Rf_length(_length) != 1 || !Rf_isInteger(_anchor) || Rf_length(_anchor) != 1)
			verror("Invalid windows");
		if (!Rf_isReal(_estarts) || !Rf_isReal(_eends) || !Rf_isString(_eseqs) || !Rf_isReal(_owners) ||
			Rf_xlength(_eends) != Rf_xlength(_estarts) || Rf_xlength(_eseqs) != Rf_xlength(_estarts) ||
			Rf_xlength(_owners) != Rf_xlength(_estarts))
			verror("Invalid edits");

		const R_xlen_t num = Rf_xlength(_starts);
		const R_xlen_t num_edits = Rf_xlength(_estarts);
		const int64_t length = (int64_t)REAL(_length)[0];
		const int anchor = INTEGER(_anchor)[0];
		if (length < 0 || anchor < 0 || anchor > 2)
			verror("The length must not be negative and the anchor must be 0, 1 or 2");
		for (R_xlen_t i = 0; i < num_edits; ++i) {
			if (!(REAL(_owners)[i] >= 1 && REAL(_owners)[i] <= num))
				verror("An edit belongs to a window that is not given");
		}

		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		GenomeSeqFetch seqfetch;
		seqfetch.set_seqdir(string(get_groot(_envir)) + "/seq");

		// the edits by window, in the order given within a window
		vector<R_xlen_t> order(num_edits);
		iota(order.begin(), order.end(), 0);
		stable_sort(order.begin(), order.end(), [&](R_xlen_t x, R_xlen_t y) { return REAL(_owners)[x] < REAL(_owners)[y]; });

		SEXP answer = rprotect_ptr(RSaneAllocVector(STRSXP, num));
		vector<char> bases(length);
		R_xlen_t next = 0;
		for (R_xlen_t i = 0; i < num; ++i) {
			const int chromid = iu.chrom2id(CHAR(STRING_ELT(_chroms, i)));
			SeqEdits edits;
			for (; next < num_edits && REAL(_owners)[order[next]] == i + 1; ++next) {
				const R_xlen_t k = order[next];
				edits.add((int64_t)REAL(_estarts)[k], (int64_t)REAL(_eends)[k], CHAR(STRING_ELT(_eseqs, k)));
			}
			edits.finish();
			edits.window((int64_t)REAL(_starts)[i], length, anchor, [&](int64_t pos, int64_t n, char *dst) {
				seqfetch.read_reference(chromid, pos, n, chromkey, dst);
			}, bases.data());
			SET_STRING_ELT(answer, i, RSaneMkCharLenCE(bases.data(), (int)length, CE_NATIVE));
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
