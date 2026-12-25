#include <cstdint>
#include <limits>

#include "rdbutils.h"
#include "BinsManager.h"

using namespace rdb;

BinsManager::BinsManager(SEXP _breaks, SEXP _include_lowest)
{
	if (!Rf_isVector(_breaks))
		TGLError<BinsManager>("Breaks argument must be a vector");

	if (!Rf_isLogical(_include_lowest) || Rf_length(_include_lowest) != 1 || LOGICAL(_include_lowest)[0] == NA_LOGICAL)
		TGLError<BinsManager>("include.lowest argument is not logical");

	unsigned num_breaks_sets = Rf_length(_breaks);

	m_include_lowest = LOGICAL(_include_lowest)[0];
	m_bin_finders.reserve(num_breaks_sets);
	m_track_mult.resize(num_breaks_sets);
	uint64_t totalbins = 1;

	for (unsigned i = 0; i < num_breaks_sets; ++i) {
		SEXP breaks = VECTOR_ELT(_breaks, i);

		if (!Rf_isReal(breaks) && !Rf_isInteger(breaks))
			TGLError<BinsManager>("breaks[%d] is not numeric", i + 1);

		m_bin_finders.push_back(BinFinder());

		m_bin_finders.back().init(num_vector(breaks), m_include_lowest);

		// the index of a bin is an int (vals2idx)
		totalbins *= m_bin_finders.back().get_numbins();
		if (totalbins > (uint64_t)numeric_limits<int>::max())
			TGLError<BinsManager>("The breaks define too many bins (over %d)", numeric_limits<int>::max());
		m_track_mult[i] = !i ? 1 : m_track_mult[i - 1] * m_bin_finders[i - 1].get_numbins();
	}
	m_totalbins = (unsigned)totalbins;
}

void BinsManager::set_dims(SEXP dim, SEXP dimnames) const
{
	for (unsigned i = 0; i < get_num_bin_finders(); i++) {
		const BinFinder &bin_finder = m_bin_finders[i];
		int numbins = bin_finder.get_numbins();
		INTEGER(dim)[i] = numbins;
		SEXP dimname;
		dimname = rprotect_ptr(RSaneAllocVector(STRSXP, numbins));

		for (int j = 0; j < numbins; j++) {
			char buf[10000];

			snprintf(buf, sizeof(buf), "%c%g,%g]", j || !m_include_lowest ? '(' : '[', bin_finder.get_breaks()[j], bin_finder.get_breaks()[j + 1]);

			SET_STRING_ELT(dimname, j, Rf_mkChar(buf));
		}
		SET_VECTOR_ELT(dimnames, i, dimname);
		runprotect(1);
	}
}
