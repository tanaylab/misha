#include <R.h>
#include <Rinternals.h>
#include <cmath>
#include <cstdio>
#include <string>

// Build "chrom:start-end" strings for n intervals.
//   chrom: STRSXP or factor (INTSXP with levels)
//   start, end: REALSXP, length n (a coordinate may be over 2^31)
// Returns: STRSXP of length n.
extern "C" SEXP C_intervals_coord_strings(SEXP chrom_sxp, SEXP start_sxp, SEXP end_sxp) {
    if (TYPEOF(start_sxp) != REALSXP || TYPEOF(end_sxp) != REALSXP) {
        Rf_error("`start` and `end` must be numeric vectors");
    }
    R_xlen_t n = XLENGTH(start_sxp);
    if (XLENGTH(end_sxp) != n) {
        Rf_error("`start` and `end` length mismatch");
    }

    int chrom_is_factor = Rf_isFactor(chrom_sxp);
    int chrom_is_char = (TYPEOF(chrom_sxp) == STRSXP);
    if (!chrom_is_factor && !chrom_is_char) {
        Rf_error("`chrom` must be character or factor");
    }
    if (XLENGTH(chrom_sxp) != n) {
        Rf_error("`chrom` length mismatch");
    }

    SEXP chrom_levels = R_NilValue;
    const int *chrom_ix = nullptr;
    if (chrom_is_factor) {
        chrom_levels = Rf_getAttrib(chrom_sxp, R_LevelsSymbol);
        chrom_ix = INTEGER(chrom_sxp);
    }

    const double *start = REAL(start_sxp);
    const double *end = REAL(end_sxp);

    SEXP out = PROTECT(Rf_allocVector(STRSXP, n));

    char buf[64];

    for (R_xlen_t i = 0; i < n; ++i) {
        const char *chrom_str;
        if (chrom_is_factor) {
            int lvl = chrom_ix[i];
            if (lvl == NA_INTEGER) {
                SET_STRING_ELT(out, i, NA_STRING);
                continue;
            }
            chrom_str = CHAR(STRING_ELT(chrom_levels, lvl - 1));
        } else {
            SEXP s = STRING_ELT(chrom_sxp, i);
            if (s == NA_STRING) {
                SET_STRING_ELT(out, i, NA_STRING);
                continue;
            }
            chrom_str = CHAR(s);
        }
        if (!R_FINITE(start[i]) || !R_FINITE(end[i])) {
            SET_STRING_ELT(out, i, NA_STRING);
            continue;
        }
        std::snprintf(buf, sizeof(buf), ":%.0f-%.0f", std::trunc(start[i]), std::trunc(end[i]));
        SET_STRING_ELT(out, i, Rf_mkChar((std::string(chrom_str) + buf).c_str()));
    }

    UNPROTECT(1);
    return out;
}
