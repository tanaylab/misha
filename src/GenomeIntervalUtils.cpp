/*
 * GenomeIntervalUtils.cpp
 *
 *  Created on: Aug 5, 2010
 *      Author: hoichman
 */

#include <cstdint>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "GenomeTrack.h"
#include "GenomeTrackArrays.h"
#include "GenomeTrackComputed.h"
#include "GenomeTrackRects.h"
#include "GenomeTrackSparse.h"
#include "GIntervalsMeta2D.h"
#include "GIntervalsBigSet1D.h"
#include "GIntervalsBigSet2D.h"
#include "IntervalsIndex1D.h"
#include "IntervalsIndex2D.h"
#include "DataFrameUtils.h"
#include "rdbinterval.h"
#include "rdbutils.h"
#include "StatQuadTree.h"

using namespace std;
using namespace rdb;

struct ImportedInterval {
	GInterval       interv;
	vector<int64_t> origin_ids;

	ImportedInterval(const GInterval &_interv, const vector<int64_t> &_origin_ids) : interv(_interv), origin_ids(_origin_ids) {}

	bool operator<(const ImportedInterval &obj) const { return interv.chromid < obj.interv.chromid || (interv.chromid == obj.interv.chromid && interv.start < obj.interv.start); }
};

typedef std::vector<ImportedInterval> ImportedIntervals;


// True when two character vectors (or two NULLs) hold the same strings. CHARSXPs are cached, so
// equal strings are almost always the same pointer; strcmp covers the rest without allocating.
static bool same_strings(SEXP a, SEXP b)
{
	if (a == b)
		return true;
	if (!Rf_isString(a) || !Rf_isString(b) || Rf_xlength(a) != Rf_xlength(b))
		return false;
	for (R_xlen_t i = 0; i < Rf_xlength(a); ++i) {
		SEXP x = STRING_ELT(a, i);
		SEXP y = STRING_ELT(b, i);
		if (x != y && (x == NA_STRING || y == NA_STRING || strcmp(CHAR(x), CHAR(y))))
			return false;
	}
	return true;
}

extern "C" {

SEXP grbind(SEXP _objs, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.rbind");

		if (!Rf_isVector(_objs))
			verror("Argument for grbind is not a list");

		SEXP answer;
		uint64_t numrows = 0;
		uint64_t numcols = 0;

		for (uint64_t i = 0; i < (uint64_t)Rf_length(_objs); ++i) {
			SEXP obj = VECTOR_ELT(_objs, i);
			SEXP src_class = Rf_getAttrib(obj, R_ClassSymbol);

			if (Rf_isNull(src_class) || !Rf_isString(src_class) || Rf_length(src_class) != 1 || strcmp(CHAR(STRING_ELT(src_class, 0)), "data.frame"))
				verror("Object for grbind is not a data frame");

			if (i) {
				if (numcols != (uint64_t)Rf_length(obj)) 
					verror("Data frames for grbind differ in the number of columns");
			} else
				numcols = Rf_length(obj);

			if (numcols) 
				numrows += Rf_length(VECTOR_ELT(obj, 0));
		}

		if (Rf_length(_objs))
			iu.verify_memory_now("gintervals.rbind", numrows, DataFrameUtils::row_bytes(VECTOR_ELT(_objs, 0)) + sizeof(int), "rows");

		// In complience with R additional attributes are copied from the first object in rbind
		answer = iu.create_data_frame(numrows, numcols, Rf_length(_objs) ? VECTOR_ELT(_objs, 0) : R_NilValue);
		vector<SEXP> src_cols;
		vector<SEXP> tgt_cols;
		iu.define_data_frame_cols(VECTOR_ELT(_objs, 0), src_cols, answer, tgt_cols, 0);

		uint64_t tgtrow = 0;

		for (int i = 0; i < Rf_length(_objs); ++i) {
			SEXP obj = VECTOR_ELT(_objs, i);
			uint64_t srcnumrows = Rf_length(VECTOR_ELT(obj, 0));

			for (int j = 0; j < Rf_length(obj); ++j) {
				src_cols[j] = VECTOR_ELT(obj, j);
				// The codes of a factor are copied as they are, so they must index the same levels
				// as the result's (the first object's). .grbind() gives all the objects one set.
				if (i && Rf_isFactor(src_cols[j]) && Rf_isFactor(tgt_cols[j]) &&
					!same_strings(Rf_getAttrib(src_cols[j], R_LevelsSymbol), Rf_getAttrib(tgt_cols[j], R_LevelsSymbol)))
					verror("Data frames for grbind differ in the levels of factor column %d", j + 1);
			}

			iu.copy_data_frame_rows(src_cols, 0, srcnumrows, tgt_cols, tgtrow, 0);
			tgtrow += srcnumrows;
		}

		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gintervsort(SEXP _intervs, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		GIntervals intervs;
		GIntervals2D intervs2d;
		iu.convert_rintervs(_intervs, &intervs, &intervs2d);

		if (!intervs.empty()) {
			SEXP rcolnames = Rf_getAttrib(_intervs, R_NamesSymbol);
			int strand_col;

			for (strand_col = 0; strand_col < Rf_length(rcolnames); ++strand_col) {
				if (!strcmp(CHAR(STRING_ELT(rcolnames, strand_col)), "strand"))
					break;
			}
			intervs.sort();

			if (strand_col == Rf_length(_intervs))
				return iu.convert_intervs(&intervs);

			SEXP answer = iu.convert_intervs(&intervs, GInterval::NUM_COLS + 1);
			SEXP strands;

			rprotect(strands = RSaneAllocVector(INTSXP, intervs.size()));
			for (GIntervals::const_iterator interv = intervs.begin(); interv != intervs.end(); ++interv)
				INTEGER(strands)[interv - intervs.begin()] = interv->strand;

			SET_VECTOR_ELT(answer, GInterval::NUM_COLS, strands);
			SET_STRING_ELT(Rf_getAttrib(answer, R_NamesSymbol), GInterval::NUM_COLS, Rf_mkChar("strand"));
			return answer;
		}

		intervs2d.sort();
		return iu.convert_intervs(&intervs2d);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

// intervals must be in canonic form
SEXP gintervunion(SEXP _intervs1, SEXP _intervs2, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.union");
		GIntervals res_intervs;
		GIntervals intervs[2];
		iu.convert_rintervs(_intervs1, &intervs[0], NULL);
		iu.convert_rintervs(_intervs2, &intervs[1], NULL);
		intervs[0].sort();
		intervs[1].sort();
		intervs[0].unify_overlaps();
		intervs[1].unify_overlaps();
		// (the intervals of both are merged before those that overlap are)
		iu.verify_memory_now("gintervals.union", intervs[0].size() + intervs[1].size(), sizeof(GInterval), "intervals");
		GIntervals::unify(intervs[0], intervs[1], res_intervs);
		return iu.convert_intervs(&res_intervs);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

// intervals must be in canonic form
SEXP gintervintersect(SEXP _intervs1, SEXP _intervs2, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.intersect");
		GIntervals intervs[2];
		GIntervals2D intervs2d[2];
		iu.convert_rintervs(_intervs1, &intervs[0], &intervs2d[0]);
		iu.convert_rintervs(_intervs2, &intervs[1], &intervs2d[1]);
		intervs[0].sort();
		intervs[1].sort();
		intervs[0].unify_overlaps();
		intervs[1].unify_overlaps();
		intervs2d[0].sort();
		intervs2d[1].sort();
		intervs2d[0].verify_no_overlaps(iu.get_chromkey());
		intervs2d[1].verify_no_overlaps(iu.get_chromkey());

		if ((intervs[0].empty() && intervs2d[0].empty()) || (intervs[1].empty() && intervs2d[1].empty()))
			return R_NilValue;

		if ((!intervs[0].empty() && intervs[1].empty()) || (intervs[0].empty() && !intervs[1].empty()) ||
            (!intervs2d[0].empty() && intervs2d[1].empty()) || (intervs2d[0].empty() && !intervs2d[1].empty()))
			verror("Cannot intersect 1D intervals with 2D intervals");

		if (!intervs[0].empty()) {
			GIntervals res_intervs;
			// the vector of the intervals while it grows
			iu.set_record_bytes("gintervals.intersect", 2 * sizeof(GInterval), "intervals", sizeof(GInterval));
			GIntervals::intersect(intervs[0], intervs[1], res_intervs, [&iu](uint64_t size) { iu.verify_collected(size); });

			if (res_intervs.empty())
				return R_NilValue;

			return iu.convert_intervs(&res_intervs);
		}

		// 2D
		GIntervals2D res_intervs;
		iu.set_record_bytes("gintervals.2d.intersect", 2 * sizeof(GInterval2D), "intervals", sizeof(GInterval2D));

		// build the minimal quad tree
		if (intervs2d[0].size() > intervs2d[1].size())
			intervs2d[0].swap(intervs2d[1]);

		GIntervals2D::const_iterator interv1 = intervs2d[0].begin();
		GIntervals2D::const_iterator interv2 = intervs2d[1].begin();
		Rectangles       intersection;
		vector<uint64_t> intersected_objs_indices;

		while (interv1 != intervs2d[0].end() && interv2 != intervs2d[1].end()) {
			RectsQuadTree qtree(0, 0, iu.get_chromkey().get_chrom_size(interv1->chromid1()), iu.get_chromkey().get_chrom_size(interv1->chromid2()));

			do {
				qtree.insert(*interv1);
				++interv1;
			} while (interv1 != intervs2d[0].end() && interv1->is_same_chrom(*(interv1 - 1)));

			while (interv2 != intervs2d[1].end() && *interv2 < *(interv1 - 1))
				++interv2;

			for (; interv2 != intervs2d[1].end() && interv2->is_same_chrom(*(interv1 - 1)); ++interv2) {
				qtree.intersect(*interv2, intersection, intersected_objs_indices);
				for (Rectangles::const_iterator iintersection = intersection.begin(); iintersection != intersection.end(); ++iintersection) {
					res_intervs.push_back(GInterval2D(interv2->chromid1(), interv2->chromid2(), *iintersection));
					iu.verify_collected(res_intervs.size());
				}
			}
		}

		if (res_intervs.empty())
			return R_NilValue;

		return iu.convert_intervs(&res_intervs);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

// intervals must be in canonic form
SEXP gintervdiff(SEXP _intervs1, SEXP _intervs2, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.diff");
		GIntervals res_intervs;
		GIntervals intervs[2];
		iu.convert_rintervs(_intervs1, &intervs[0], NULL);
		iu.convert_rintervs(_intervs2, &intervs[1], NULL);
		intervs[0].sort();
		intervs[1].sort();
		intervs[0].unify_overlaps();
		intervs[1].unify_overlaps();
		iu.set_record_bytes("gintervals.diff", 2 * sizeof(GInterval), "intervals", sizeof(GInterval));
		GIntervals::diff(intervs[0], intervs[1], res_intervs, [&iu](uint64_t size) { iu.verify_collected(size); });
		return iu.convert_intervs(&res_intervs);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gintervcanonic(SEXP _intervs, SEXP _unify_touching_intervals, SEXP _envir)
{
	try {
        RdbInitializer rdb_init;

        if (!is_true_or_false(_unify_touching_intervals))
            verror("unify_touching_intervals argument must be TRUE or FALSE");

        bool unify_touching_intervals = LOGICAL(_unify_touching_intervals)[0] == 1;
        IntervUtils iu(_envir);
        iu.set_record_func("gintervals.canonic");
        GIntervals intervs;
        GIntervals2D intervs2d;
        iu.convert_rintervs(_intervs, &intervs, &intervs2d);

        if (!intervs2d.empty()) {
            intervs2d.sort();
            intervs2d.verify_no_overlaps(iu.get_chromkey());

            SEXP old2new_mapping;

            rprotect(old2new_mapping = RSaneAllocVector(REALSXP, intervs2d.size()));

            // Match the 1D convention (and the documented contract / mark_overlaps):
            // mapping[original_index] = result_position + 1. 2D canonic only sorts
            // (verify_no_overlaps above rejects merges), so udata() is the original
            // index and this is a bijection.
            for (GIntervals2D::const_iterator interv = intervs2d.begin(); interv != intervs2d.end(); ++interv)
                REAL(old2new_mapping)[(int64_t)interv->udata()] = (interv - intervs2d.begin()) + 1;

			SEXP answer = iu.convert_intervs(&intervs2d);
			Rf_setAttrib(answer, Rf_install("mapping"), old2new_mapping);
			return answer;
		}

        if (intervs.empty())
            return R_NilValue;

        // an interval with the vector of the ones it is made of, 32 bytes on the heap, the mapping and the data
        // frame. Measured: 118 bytes.
        iu.verify_memory_now("gintervals.canonic", intervs.size(), sizeof(ImportedInterval) + 32 + sizeof(double) + IntervalConverter::INTERV1D_ROW_BYTES, "intervals");
        ImportedIntervals imported_intervs;
        vector<int64_t> origin_ids(1);
        imported_intervs.reserve(intervs.size());
        for (uint64_t interv = 0; interv < intervs.size(); ++interv) {
            origin_ids[0] = interv;
            imported_intervs.push_back(ImportedInterval(intervs[interv], origin_ids));
        }

        sort(imported_intervs.begin(), imported_intervs.end());
        uint64_t cur_idx = 0;

        for (uint64_t i = 1; i < imported_intervs.size(); i++) {
            if (imported_intervs[cur_idx].interv.chromid != imported_intervs[i].interv.chromid ||
                    imported_intervs[cur_idx].interv.end < imported_intervs[i].interv.start ||
                    (!unify_touching_intervals && imported_intervs[cur_idx].interv.end == imported_intervs[i].interv.start))
                imported_intervs[++cur_idx] = imported_intervs[i];
            // unite overlapping intervals
            else {
                if (imported_intervs[cur_idx].interv.end < imported_intervs[i].interv.end)
                    imported_intervs[cur_idx].interv.end = imported_intervs[i].interv.end;
                imported_intervs[cur_idx].origin_ids.push_back(imported_intervs[i].origin_ids.front());
            }
        }
        imported_intervs.erase(imported_intervs.begin() + cur_idx + 1, imported_intervs.end());

        // pack the result
        SEXP old2new_mapping;

        rprotect(old2new_mapping = RSaneAllocVector(REALSXP, intervs.size()));
        intervs.clear();

        for (ImportedIntervals::const_iterator iimported_interv = imported_intervs.begin(); iimported_interv != imported_intervs.end(); ++iimported_interv) {
            intervs.push_back(iimported_interv->interv);
            for (vector<int64_t>::const_iterator iid = iimported_interv->origin_ids.begin(); iid != iimported_interv->origin_ids.end(); ++iid)
                REAL(old2new_mapping)[*iid] = (iimported_interv - imported_intervs.begin()) + 1;
        }

        SEXP answer = iu.convert_intervs(&intervs);
        Rf_setAttrib(answer, Rf_install("mapping"), old2new_mapping);
        return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}


SEXP ginterv_intersectband(SEXP _intervs, SEXP _band, SEXP _intervals_set_out, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isNull(_intervals_set_out) && (!Rf_isString(_intervals_set_out) || Rf_length(_intervals_set_out) != 1))
			verror("intervals.set.out argument is not a string");

		string intervset_out = Rf_isNull(_intervals_set_out) ? "" : CHAR(STRING_ELT(_intervals_set_out, 0));

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.2d.band_intersect");
		GIntervalsFetcher2D *intervs = NULL;
		iu.convert_rintervs(_intervs, NULL, &intervs);
		unique_ptr<GIntervalsFetcher2D> intervs_guard(intervs);
		intervs->sort();
		intervs->verify_no_overlaps(iu.get_chromkey());

		DiagonalBand band(iu.convert_band(_band));

		if (!band.is_non_empty_area())
			return _intervs;

		iu.set_record_bytes("gintervals.2d.band_intersect", 2 * sizeof(GInterval2D), "intervals", sizeof(GInterval2D));
		GIntervals2D res_intervs;
		int chromid1 = 0;
		int chromid2 = 0;
		bool go_on;
		GIntervalsMeta2D::ChromStats2D chromstats;
		char error_prefix[1000];

		if (!intervset_out.empty())
			GIntervalsBigSet2D::begin_save(intervset_out.c_str(), iu, chromstats);

		while (1) {
			for (intervs->begin_chrom_iter(chromid1, chromid2); !intervs->isend_chrom(); intervs->next_in_chrom()) {
				const GInterval2D &interv = intervs->cur_interval();

				if (band.do_intersect(interv)) {
					if (!intervset_out.empty()) {
						if (res_intervs.empty())
							snprintf(error_prefix, sizeof(error_prefix), "Big intervals set %s, chroms (%s, %s)",
									 intervset_out.c_str(), iu.id2chrom(interv.chromid1()).c_str(), iu.id2chrom(interv.chromid2()).c_str());
						else if (!interv.is_same_chrom(res_intervs.front()))
							GIntervalsBigSet2D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervs, iu, chromstats);
					}

					if (band.do_contain(interv))
						res_intervs.push_back(interv);
					else {
						Rectangle intersection(interv.x1, interv.y1, interv.x2, interv.y2);
						band.shrink2intersected(intersection);
						res_intervs.push_back(GInterval2D(interv.chromid1(), interv.chromid2(), intersection, interv.udata()));
					}
					iu.verify_max_data_size(res_intervs.size(), intervset_out.empty() ? "Result" : error_prefix);
				}
			}

			while ((go_on = intervs->get_next_chroms(&chromid1, &chromid2))) {
				if (chromid1 == chromid2) 
					break;
			}

			if (!go_on) 
				break;
		}

		if (intervset_out.empty())
			return iu.convert_intervs(&res_intervs);

		GIntervalsBigSet2D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervs, iu, chromstats);
		GIntervalsBigSet2D::end_save_plain_intervals(intervset_out.c_str(), iu, chromstats);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gintervals_stats(SEXP _intervs, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		GIntervals intervs1d;
		GIntervals2D intervs2d;
		iu.convert_rintervs(_intervs, &intervs1d, &intervs2d);
		intervs1d.sort();
		intervs2d.sort();

		SEXP answer;
		SEXP colnames;
		SEXP rownames;

		if (intervs1d.size()) {
			GIntervalsBigSet1D::ChromStat chromstat = GIntervalsBigSet1D::get_chrom_stat(&intervs1d).second;
			rprotect(answer = RSaneAllocVector(VECSXP, GIntervalsBigSet1D::NUM_STAT_COLS - 1));
            rprotect(colnames = RSaneAllocVector(STRSXP, GIntervalsBigSet1D::NUM_STAT_COLS - 1));

			vector<int> idx2ridx(GIntervalsBigSet1D::NUM_STAT_COLS);
			int colidx = 0;

			for (int i = 0; i < GIntervalsBigSet1D::NUM_STAT_COLS; i++) {
				if (i != GIntervalsBigSet1D::CHROM_COL) {
					idx2ridx[i] = colidx;
					SET_STRING_ELT(colnames, colidx++, Rf_mkChar(GIntervalsBigSet1D::STAT_COL_NAMES[i]));
				}
			}

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarReal(chromstat.size));
    			SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet1D::SIZE_COL], rexp);
            }

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarReal(chromstat.unified_overlap_size));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet1D::UNIFIED_OVERLAP_SIZE_COL], rexp);
            }

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarReal(chromstat.unified_touching_size));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet1D::UNIFIED_TOUCHING_SIZE_COL], rexp);
            }

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarReal(chromstat.range));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet1D::RANGE_COL], rexp);
            }

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarReal(chromstat.unified_overlap_range));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet1D::UNIFIED_OVERLAP_RANGE_COL], rexp);
            }

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarLogical(chromstat.contains_overlaps));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet1D::CONTAINS_OVERLAPS_COL], rexp);
            }

            Rf_setAttrib(answer, R_NamesSymbol, colnames);
            Rf_setAttrib(answer, R_ClassSymbol, Rf_mkString("data.frame"));
		} else {
			GIntervalsBigSet2D::ChromStat chromstat = GIntervalsBigSet2D::get_chrom_stat(&intervs2d, iu).second;

			rprotect(answer = RSaneAllocVector(VECSXP, GIntervalsBigSet2D::NUM_STAT_COLS - 2));
            rprotect(colnames = RSaneAllocVector(STRSXP, GIntervalsBigSet2D::NUM_STAT_COLS - 2));

			vector<int> idx2ridx(GIntervalsBigSet2D::NUM_STAT_COLS);
			int colidx = 0;

			for (int i = 0; i < GIntervalsBigSet2D::NUM_STAT_COLS; i++) {
				if (i != GIntervalsBigSet2D::CHROM1_COL && i != GIntervalsBigSet2D::CHROM2_COL) {
					idx2ridx[i] = colidx;
					SET_STRING_ELT(colnames, colidx++, Rf_mkChar(GIntervalsBigSet2D::STAT_COL_NAMES[i]));
				}
			}

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarReal(chromstat.size));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet2D::SIZE_COL], rexp);
            }

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarReal(chromstat.surface));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet2D::SURFACE_COL], rexp);
            }

            {
                SEXP rexp;
                rprotect(rexp = Rf_ScalarLogical(chromstat.contains_overlaps));
                SET_VECTOR_ELT(answer, idx2ridx[GIntervalsBigSet2D::CONTAINS_OVERLAPS_COL], rexp);
            }

            Rf_setAttrib(answer, R_NamesSymbol, colnames);
            Rf_setAttrib(answer, R_ClassSymbol, Rf_mkString("data.frame"));
		}

        rprotect(rownames = RSaneAllocVector(INTSXP, 1));
        INTEGER(rownames)[0] = 1;
		Rf_setAttrib(answer, R_RowNamesSymbol, rownames);

		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gintervals_chrom_sizes(SEXP _intervals, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		IntervUtils iu(_envir);
		GIntervals intervals1d;
		GIntervals2D intervals2d;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d, false, NULL, "", NULL, false);
		intervals1d.sort();
		intervals2d.sort();

		unsigned intervs_type_mask = iu.get_rintervs_type_mask(_intervals);

		if (intervs_type_mask & IntervUtils::INTERVS1D && intervs_type_mask & IntervUtils::INTERVS2D) 
			verror("Dual intervals are not supported");

		vector<uint64_t> chrom_sizes;
		uint64_t num_chroms = iu.get_chromkey().get_num_chroms();
		int num_non_zero_chroms = 0;
		SEXP answer;

		if (intervs_type_mask & IntervUtils::INTERVS1D) { // do not use intervals1d.size() as the intervals might be empty and
														  // we still want to return chrom sizes that are not NULL
			chrom_sizes.resize(num_chroms);
			for (uint64_t chromid = 0; chromid < num_chroms; ++chromid) {
				uint64_t chrom_size = intervals1d.size(chromid);
				if (chrom_size) {
					chrom_sizes[chromid] = chrom_size;
					++num_non_zero_chroms;
				}
			}

			enum { CHROM, SIZE, NUM_COLS };

			SEXP chroms, chroms_idx, sizes, col_names;

			rprotect(answer = RSaneAllocVector(VECSXP, NUM_COLS));
            rprotect(chroms_idx = RSaneAllocVector(INTSXP, num_non_zero_chroms));
            rprotect(sizes = RSaneAllocVector(INTSXP, num_non_zero_chroms));
            rprotect(col_names = RSaneAllocVector(STRSXP, NUM_COLS));
            rprotect(chroms = RSaneAllocVector(STRSXP, num_chroms));

			uint64_t idx = 0;

			for (uint64_t chromid = 0; chromid < num_chroms; ++chromid) {
				SET_STRING_ELT(chroms, chromid, Rf_mkChar(iu.get_chromkey().id2chrom(chromid).c_str()));

				if (chrom_sizes[chromid]) {
					INTEGER(chroms_idx)[idx] = chromid + 1;
					INTEGER(sizes)[idx] = chrom_sizes[chromid];
					++idx;
				}
			}

			SET_STRING_ELT(col_names, CHROM, Rf_mkChar("chrom"));
			SET_STRING_ELT(col_names, SIZE, Rf_mkChar("size"));

            Rf_setAttrib(answer, R_NamesSymbol, col_names);
            Rf_setAttrib(chroms_idx, R_LevelsSymbol, chroms);
            Rf_setAttrib(chroms_idx, R_ClassSymbol, Rf_mkString("factor"));

            SET_VECTOR_ELT(answer, CHROM, chroms_idx);
            SET_VECTOR_ELT(answer, SIZE, sizes);
		} else {
			chrom_sizes.resize(num_chroms * num_chroms);
			for (uint64_t chromid1 = 0; chromid1 < num_chroms; ++chromid1) {
				for (uint64_t chromid2 = 0; chromid2 < num_chroms; ++chromid2) {
					uint64_t chrom_size = intervals2d.size(chromid1, chromid2);
					if (chrom_size) {
						chrom_sizes[chromid1 * num_chroms + chromid2] = chrom_size;
						++num_non_zero_chroms;
					}
				}
			}

			enum { CHROM1, CHROM2, SIZE, NUM_COLS };

			SEXP chroms1, chroms2, chroms_idx1, chroms_idx2, sizes, col_names;

			rprotect(answer = RSaneAllocVector(VECSXP, NUM_COLS));
            rprotect(chroms_idx1 = RSaneAllocVector(INTSXP, num_non_zero_chroms));
            rprotect(chroms_idx2 = RSaneAllocVector(INTSXP, num_non_zero_chroms));
            rprotect(sizes = RSaneAllocVector(INTSXP, num_non_zero_chroms));
            rprotect(col_names = RSaneAllocVector(STRSXP, NUM_COLS));
            rprotect(chroms1 = RSaneAllocVector(STRSXP, num_chroms));
            rprotect(chroms2 = RSaneAllocVector(STRSXP, num_chroms));

			uint64_t idx = 0;

			for (uint64_t chromid1 = 0; chromid1 < num_chroms; ++chromid1) {
				SET_STRING_ELT(chroms1, chromid1, Rf_mkChar(iu.get_chromkey().id2chrom(chromid1).c_str()));
				SET_STRING_ELT(chroms2, chromid1, Rf_mkChar(iu.get_chromkey().id2chrom(chromid1).c_str()));

				for (uint64_t chromid2 = 0; chromid2 < num_chroms; ++chromid2) {
					uint64_t chrom_size = chrom_sizes[chromid1 * num_chroms + chromid2];
					if (chrom_size) {
						INTEGER(chroms_idx1)[idx] = chromid1 + 1;
						INTEGER(chroms_idx2)[idx] = chromid2 + 1;
						INTEGER(sizes)[idx] = chrom_size;
						++idx;
					}
				}
			}

			SET_STRING_ELT(col_names, CHROM1, Rf_mkChar("chrom1"));
			SET_STRING_ELT(col_names, CHROM2, Rf_mkChar("chrom2"));
			SET_STRING_ELT(col_names, SIZE, Rf_mkChar("size"));

            Rf_setAttrib(answer, R_NamesSymbol, col_names);
            Rf_setAttrib(chroms_idx1, R_LevelsSymbol, chroms1);
            Rf_setAttrib(chroms_idx1, R_ClassSymbol, Rf_mkString("factor"));
            Rf_setAttrib(chroms_idx2, R_LevelsSymbol, chroms2);
            Rf_setAttrib(chroms_idx2, R_ClassSymbol, Rf_mkString("factor"));

            SET_VECTOR_ELT(answer, CHROM1, chroms_idx1);
            SET_VECTOR_ELT(answer, CHROM2, chroms_idx2);
            SET_VECTOR_ELT(answer, SIZE, sizes);
		}

		SEXP row_names;
        rprotect(row_names = RSaneAllocVector(INTSXP, num_non_zero_chroms));

		for (int i = 0; i < num_non_zero_chroms; ++i) 
			INTEGER(row_names)[i] = i + 1;

        Rf_setAttrib(answer, R_ClassSymbol, Rf_mkString("data.frame"));
        Rf_setAttrib(answer, R_RowNamesSymbol, row_names);

		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gintervals_normalize(SEXP _intervals, SEXP _size, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;
		
		// Validate size argument - can be single value or vector matching intervals length
		if (!Rf_isInteger(_size))
			verror("Size argument must be an integer or integer vector");

		int size_len = Rf_length(_size);
		if (size_len < 1)
			verror("Size argument cannot be empty");

		// Check if vector mode or scalar mode
		bool is_vector_mode = size_len > 1;

		// Validate all size values are positive
		const int* size_values = INTEGER(_size);
		for (int i = 0; i < size_len; ++i) {
			if (size_values[i] <= 0)
				verror("All size values must be positive integers");
		}
		
		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.normalize");
		GIntervals intervals;
		GIntervals2D intervals2d;
		iu.convert_rintervs(_intervals, &intervals, &intervals2d);
		
		if (!intervals2d.empty())
			verror("gintervals.normalize does not support 2D intervals");
		
		if (intervals.empty())
			return R_NilValue;

		// Validate vector length if in vector mode
		if (is_vector_mode && size_len != (int)intervals.size()) {
			verror("Length of size vector (%d) must match number of intervals (%d)",
				   size_len, (int)intervals.size());
		}

		iu.verify_memory_now("gintervals.normalize", intervals.size(), 2 * sizeof(GInterval), "intervals");
		GIntervals result_intervals;
		result_intervals.reserve(intervals.size());

		// Process each interval with its corresponding size
		for (size_t i = 0; i < intervals.size(); ++i) {
			const GInterval &interv = intervals[i];

			// Get size: per-interval (vector mode) or same for all (scalar mode)
			int64_t current_size = is_vector_mode ? size_values[i] : size_values[0];

			// Calculate center
			int64_t center = (interv.start + interv.end) / 2;

			// The window of current_size around the center, clipped at the chromosome ends below,
			// so it can be shorter there.
			// For even sizes: center is exactly in the middle
			// For odd sizes: extra bp goes to the right side
			int64_t new_start = center - (current_size / 2);
			int64_t new_end = new_start + current_size;

			// Ensure we don't cross chromosome boundaries
			int64_t chrom_size = iu.get_chromkey().get_chrom_size(interv.chromid);
			if (new_start < 0)
				new_start = 0;
			if (new_end > chrom_size)
				new_end = chrom_size;

			// Only add if the interval is valid
			if (new_start < new_end) {
				result_intervals.push_back(GInterval(interv.chromid, new_start, new_end, interv.strand, interv.udata));
			}
		}
		
		return iu.convert_intervs(&result_intervals);
		
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gtrack_intervals_load(SEXP _track, SEXP _chrom, SEXP _chrom1, SEXP _chrom2, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track) || Rf_length(_track) != 1)
			verror("Track argument is not a string");

		const char *track_str = CHAR(STRING_ELT(_track, 0));
		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.load");
		const string trackpath = track2path(_envir, track_str);
		auto chrom_arg = [](SEXP _chrom) -> const char * {
			return Rf_isString(_chrom) ? CHAR(STRING_ELT(_chrom, 0)) : CHAR(STRING_ELT(Rf_getAttrib(_chrom, R_LevelsSymbol), INTEGER(_chrom)[0] - 1));
		};
		auto one_chrom = [](SEXP _chrom) { return (Rf_isString(_chrom) || Rf_isFactor(_chrom)) && Rf_length(_chrom) == 1; };

		// A per-chromosome track's chromosome (pair) whose canonically named file is there is read from it,
		// which wins over the others, with no listing (a loop over the track's chromosomes would list its
		// directory each time); a file of the other dimension's type goes to the listing.
		string canonical;
		GenomeTrack::Type track_type = GenomeTrack::FIXED_BIN;
		struct stat st;
		if ((one_chrom(_chrom) || (one_chrom(_chrom1) && one_chrom(_chrom2))) && stat((trackpath + "/track.idx").c_str(), &st)) {
			bool is_1d = one_chrom(_chrom);
			canonical = trackpath + "/" + (is_1d ? GenomeTrack::get_1d_filename(iu.get_chromkey(), iu.chrom2id(chrom_arg(_chrom))) :
										   GenomeTrack::get_2d_filename(iu.get_chromkey(), iu.chrom2id(chrom_arg(_chrom1)), iu.chrom2id(chrom_arg(_chrom2))));
			if (!stat(canonical.c_str(), &st) && S_ISREG(st.st_mode)) {
				// a current type of the requested dimension; anything else (an obsolete format) the listing reports
				track_type = GenomeTrack::s_read_type(canonical.c_str());
				if (is_1d ? track_type != GenomeTrack::FIXED_BIN && track_type != GenomeTrack::SPARSE && track_type != GenomeTrack::ARRAYS :
							track_type != GenomeTrack::RECTS && track_type != GenomeTrack::POINTS && track_type != GenomeTrack::COMPUTED)
					canonical.clear();
			} else
				canonical.clear();
		}
		const GenomeTrack::ChromFiles *files = canonical.empty() ? &iu.get_chrom_files(trackpath) : NULL;
		if (files)
			track_type = GenomeTrack::get_type(*files, true);

		if (track_type == GenomeTrack::FIXED_BIN)
			verror("Track of type %s cannot be used in place of an intervals set", GenomeTrack::TYPE_NAMES[track_type]);

		if (track_type == GenomeTrack::SPARSE  || track_type == GenomeTrack::ARRAYS) {
			if ((!Rf_isString(_chrom) && !Rf_isFactor(_chrom)) || Rf_length(_chrom) != 1)
				verror("Chromosome argument is not a string");

			unique_ptr<GenomeTrack1D> track;
			GIntervals *intervals = NULL;

			SEXP chrom_levels = Rf_getAttrib(_chrom, R_LevelsSymbol);
			const char *chrom = Rf_isString(_chrom) ? CHAR(STRING_ELT(_chrom, 0)) : CHAR(STRING_ELT(chrom_levels, INTEGER(_chrom)[0] - 1));
			int chromid = iu.chrom2id(chrom);

			string filename(files ? files->path(chromid) : canonical);

			if (track_type == GenomeTrack::SPARSE) {
				track = unique_ptr<GenomeTrack1D>(new GenomeTrackSparse());
				((GenomeTrackSparse *)track.get())->init_read(filename.c_str(), chromid);
				intervals = (GIntervals *)&((GenomeTrackSparse *)track.get())->get_intervals();
			} else if (track_type == GenomeTrack::ARRAYS) {
				track = unique_ptr<GenomeTrack1D>(new GenomeTrackArrays());
				((GenomeTrackArrays *)track.get())->init_read(filename.c_str(), chromid);
				intervals = (GIntervals *)&((GenomeTrackArrays *)track.get())->get_intervals();
			}

			return iu.convert_intervs(intervals);
		} else if (track_type == GenomeTrack::RECTS || track_type == GenomeTrack::POINTS || track_type == GenomeTrack::COMPUTED) {
			if ((!Rf_isString(_chrom1) && !Rf_isFactor(_chrom1)) || Rf_length(_chrom1) != 1 || (!Rf_isString(_chrom2) && !Rf_isFactor(_chrom2)) || Rf_length(_chrom2) != 1)
				verror("Chromosome argument is not a string");

			unique_ptr<GenomeTrack2D> track;
			GIntervals2D intervals;
			uint64_t size = 0;

			SEXP chrom_levels1 = Rf_getAttrib(_chrom1, R_LevelsSymbol);
			SEXP chrom_levels2 = Rf_getAttrib(_chrom2, R_LevelsSymbol);
			const char *chrom1 = Rf_isString(_chrom1) ? CHAR(STRING_ELT(_chrom1, 0)) : CHAR(STRING_ELT(chrom_levels1, INTEGER(_chrom1)[0] - 1));
			const char *chrom2 = Rf_isString(_chrom2) ? CHAR(STRING_ELT(_chrom2, 0)) : CHAR(STRING_ELT(chrom_levels2, INTEGER(_chrom2)[0] - 1));
			int chromid1 = iu.chrom2id(chrom1);
			int chromid2 = iu.chrom2id(chrom2);

			string filename(files ? files->path(chromid1, chromid2) : canonical);

			if (track_type == GenomeTrack::RECTS) {
				track = unique_ptr<GenomeTrack2D>(new GenomeTrackRectsRects(iu.get_track_chunk_size(), iu.get_track_num_chunks()));
				((GenomeTrackRectsRects *)track.get())->init_read(filename.c_str(), chromid1, chromid2);
				size = ((GenomeTrackRectsRects *)track.get())->get_qtree().get_num_objs();
			} else if (track_type == GenomeTrack::POINTS) {
				track = unique_ptr<GenomeTrack2D>(new GenomeTrackRectsPoints(iu.get_track_chunk_size(), iu.get_track_num_chunks()));
				((GenomeTrackRectsPoints *)track.get())->init_read(filename.c_str(), chromid1, chromid2);
				size = ((GenomeTrackRectsPoints *)track.get())->get_qtree().get_num_objs();
			} else if (track_type == GenomeTrack::COMPUTED) {
				track = unique_ptr<GenomeTrack2D>(new GenomeTrackComputed(get_groot(_envir), iu.get_track_chunk_size(), iu.get_track_num_chunks()));
				((GenomeTrackComputed *)track.get())->init_read(filename.c_str(), chromid1, chromid2);
				size = ((GenomeTrackComputed *)track.get())->get_qtree().get_num_objs();
			}

			intervals.reserve(size);

			for (track->begin_interval(); !track->is_end_interval(); track->next_interval())
				intervals.push_back(track->cur_interval());

			return iu.convert_intervs(&intervals);
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

// The per-chromosome files of a track or intervals set directory (GenomeTrack::ChromFiles), for R: one
// element per file named by a chromosome (by a pair if is_2d): chrom (chrom1, chrom2), its canonical
// name(s); file; used, whether it is the file that the readers open.
SEXP gchrom_files(SEXP _dir, SEXP _is_2d, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_dir) || Rf_length(_dir) != 1)
			verror("Directory argument is not a string");

		if (!Rf_isLogical(_is_2d) || Rf_length(_is_2d) != 1 || LOGICAL(_is_2d)[0] == NA_LOGICAL)
			verror("is_2d argument is not a logical value");

		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		const GenomeTrack::ChromFiles &files = iu.get_chrom_files(CHAR(STRING_ELT(_dir, 0)));
		bool is_2d = LOGICAL(_is_2d)[0];
		vector<const GenomeTrack::ChromFiles::File *> rows;

		for (const GenomeTrack::ChromFiles::File &file : files.files()) {
			if (is_2d ? file.chromid1 >= 0 : file.chromid >= 0)
				rows.push_back(&file);
		}

		int ncols = is_2d ? 4 : 3;
		SEXP answer = rprotect_ptr(RSaneAllocVector(VECSXP, ncols));
		SEXP names = rprotect_ptr(RSaneAllocVector(STRSXP, ncols));
		SEXP rchroms1 = rprotect_ptr(RSaneAllocVector(STRSXP, rows.size()));
		SEXP rchroms2 = is_2d ? rprotect_ptr(RSaneAllocVector(STRSXP, rows.size())) : R_NilValue;
		SEXP rfiles = rprotect_ptr(RSaneAllocVector(STRSXP, rows.size()));
		SEXP rused = rprotect_ptr(RSaneAllocVector(LGLSXP, rows.size()));

		for (size_t i = 0; i < rows.size(); ++i) {
			const GenomeTrack::ChromFiles::File &file = *rows[i];
			// used: the file read for its chromosome (pair); none in a dimension whose files the readers stop
			// at (a conflict, a file that cannot be reached), so the listing serves gintervals.update, which
			// removes a chromosome's alias-named files whatever another chromosome's are
			bool used = false;
			try {
				used = is_2d ? files.filename(file.chromid1, file.chromid2) == file.name : files.filename(file.chromid) == file.name;
			} catch (TGLException &) {
			}
			if (is_2d) {
				SET_STRING_ELT(rchroms1, i, RSaneMkChar(chromkey.id2chrom(file.chromid1).c_str()));
				SET_STRING_ELT(rchroms2, i, RSaneMkChar(chromkey.id2chrom(file.chromid2).c_str()));
			} else
				SET_STRING_ELT(rchroms1, i, RSaneMkChar(chromkey.id2chrom(file.chromid).c_str()));
			LOGICAL(rused)[i] = used;
			SET_STRING_ELT(rfiles, i, RSaneMkChar(file.name.c_str()));
		}

		int icol = 0;
		SET_VECTOR_ELT(answer, icol, rchroms1);
		SET_STRING_ELT(names, icol++, RSaneMkChar(is_2d ? "chrom1" : "chrom"));
		if (is_2d) {
			SET_VECTOR_ELT(answer, icol, rchroms2);
			SET_STRING_ELT(names, icol++, RSaneMkChar("chrom2"));
		}
		SET_VECTOR_ELT(answer, icol, rfiles);
		SET_STRING_ELT(names, icol++, RSaneMkChar("file"));
		SET_VECTOR_ELT(answer, icol, rused);
		SET_STRING_ELT(names, icol++, RSaneMkChar("used"));
		Rf_setAttrib(answer, R_NamesSymbol, names);

		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

SEXP gbigintervs_load_chrom(SEXP _intervset, SEXP _chrom, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_intervset) || Rf_length(_intervset) != 1)
			verror("Intervals set argument is not a string");

		if ((!Rf_isString(_chrom) && !Rf_isFactor(_chrom)) || Rf_length(_chrom) != 1)
			verror("Chromosome argument is not a string");

		const char *intervset_str = CHAR(STRING_ELT(_intervset, 0));
		IntervUtils iu(_envir);
		string intervset_path = interv2path(_envir, intervset_str);

		SEXP chrom_levels = Rf_getAttrib(_chrom, R_LevelsSymbol);
		const char *chrom = Rf_isString(_chrom) ? CHAR(STRING_ELT(_chrom, 0)) : CHAR(STRING_ELT(chrom_levels, INTEGER(_chrom)[0] - 1));
		int chromid = iu.chrom2id(chrom);

		// Try per-chromosome file first. Next to the set's index only the canonically named file counts
		// (GenomeTrack::ChromFiles), so without one the index is read with no listing (a loop over the
		// set's chromosomes would list its directory once per chromosome).
		struct stat st;
		string canonical_path = intervset_path + "/" + GenomeTrack::get_1d_filename(iu.get_chromkey(), chromid);
		bool index_only = lstat(canonical_path.c_str(), &st) && errno == ENOENT && !stat((intervset_path + "/intervals.idx").c_str(), &st);
		const GenomeTrack::ChromFiles *files = index_only ? NULL : &iu.get_chrom_files(intervset_path);
		string chrom_filename = files ? files->path(chromid) : canonical_path;

		SEXP rintervals = R_NilValue;

		if (files && files->exists(chromid)) {
			// PER-CHROMOSOME PATH: Per-chromosome file exists
			rintervals = rprotect_ptr(RSaneUnserialize(chrom_filename.c_str()));
			runprotect(1);
			return rintervals;
		} else {
			// INDEXED PATH: Use intervals.dat with index
			string dat_path = intervset_path + "/intervals.dat";
			string idx_path = intervset_path + "/intervals.idx";

			// Check if indexed files exist
			if (stat(idx_path.c_str(), &st) != 0) {
				verror("Neither per-chromosome file %s nor indexed format (%s) found",
					   chrom_filename.c_str(), idx_path.c_str());
			}

			// Load index
			auto idx = std::make_shared<IntervalsIndex1D>();
			if (!idx->load(idx_path)) {
				verror("Failed to load intervals index from %s", idx_path.c_str());
			}

			// Get entry for this chromosome
			const IntervalsContigEntry* entry = idx->get_entry(chromid);
			if (!entry || entry->length == 0) {
				// Empty chromosome - return empty data frame with proper structure
				SEXP colnames;
				PROTECT(colnames = Rf_allocVector(STRSXP, 3));
				SET_STRING_ELT(colnames, 0, Rf_mkChar("chrom"));
				SET_STRING_ELT(colnames, 1, Rf_mkChar("start"));
				SET_STRING_ELT(colnames, 2, Rf_mkChar("end"));

				SEXP df;
				PROTECT(df = Rf_allocVector(VECSXP, 3));
				SET_VECTOR_ELT(df, 0, Rf_allocVector(INTSXP, 0));  // chrom (factor)
				SET_VECTOR_ELT(df, 1, Rf_allocVector(INTSXP, 0));  // start
				SET_VECTOR_ELT(df, 2, Rf_allocVector(INTSXP, 0));  // end

				Rf_setAttrib(df, R_NamesSymbol, colnames);
				Rf_setAttrib(df, R_ClassSymbol, Rf_mkString("data.frame"));
				Rf_setAttrib(df, R_RowNamesSymbol, Rf_allocVector(INTSXP, 0));

				UNPROTECT(2); // colnames, df
				return df;
			}

			// Open dat file and seek to position (unique_ptr keeps the
			// FILE* alive only until scope exit; if RSaneUnserialize throws
			// the file handle is closed by the deleter, not leaked).
			std::unique_ptr<FILE, int(*)(FILE*)> fp(fopen(dat_path.c_str(), "rb"), &fclose);
			if (!fp) {
				verror("Cannot open indexed intervals file %s: %s",
					   dat_path.c_str(), strerror(errno));
			}

			if (fseek(fp.get(), entry->offset, SEEK_SET) != 0) {
				verror("Failed to seek in %s: %s", dat_path.c_str(), strerror(errno));
			}

			// Read serialized R object from current position
			rintervals = rprotect_ptr(RSaneUnserialize(fp.get()));
			runprotect(1);

			return rintervals;
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

SEXP gbigintervs_load_chrom2d(SEXP _intervset, SEXP _chrom1, SEXP _chrom2, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_intervset) || Rf_length(_intervset) != 1)
			verror("Intervals set argument is not a string");

		if ((!Rf_isString(_chrom1) && !Rf_isFactor(_chrom1)) || Rf_length(_chrom1) != 1)
			verror("Chromosome1 argument is not a string");

		if ((!Rf_isString(_chrom2) && !Rf_isFactor(_chrom2)) || Rf_length(_chrom2) != 1)
			verror("Chromosome2 argument is not a string");

		const char *intervset_str = CHAR(STRING_ELT(_intervset, 0));
		IntervUtils iu(_envir);
		string intervset_path = interv2path(_envir, intervset_str);

		SEXP chrom1_levels = Rf_getAttrib(_chrom1, R_LevelsSymbol);
		SEXP chrom2_levels = Rf_getAttrib(_chrom2, R_LevelsSymbol);
		const char *chrom1 = Rf_isString(_chrom1) ? CHAR(STRING_ELT(_chrom1, 0)) : CHAR(STRING_ELT(chrom1_levels, INTEGER(_chrom1)[0] - 1));
		const char *chrom2 = Rf_isString(_chrom2) ? CHAR(STRING_ELT(_chrom2, 0)) : CHAR(STRING_ELT(chrom2_levels, INTEGER(_chrom2)[0] - 1));
		int chromid1 = iu.chrom2id(chrom1);
		int chromid2 = iu.chrom2id(chrom2);

		// Try per-pair file first; without a canonically named one next to the set's index, the index with
		// no listing (as for 1D above)
		struct stat st;
		string canonical_path = intervset_path + "/" + GenomeTrack::get_2d_filename(iu.get_chromkey(), chromid1, chromid2);
		bool index_only = lstat(canonical_path.c_str(), &st) && errno == ENOENT && !stat((intervset_path + "/intervals2d.idx").c_str(), &st);
		const GenomeTrack::ChromFiles *files = index_only ? NULL : &iu.get_chrom_files(intervset_path);
		string pair_filename = files ? files->path(chromid1, chromid2) : canonical_path;

		SEXP rintervals = R_NilValue;

		if (files && files->exists(chromid1, chromid2)) {
			// PER-PAIR PATH: Per-pair file exists
			rintervals = rprotect_ptr(RSaneUnserialize(pair_filename.c_str()));
			runprotect(1);
			return rintervals;
		} else {
			// INDEXED PATH: Use intervals2d.dat with index
			string dat_path = intervset_path + "/intervals2d.dat";
			string idx_path = intervset_path + "/intervals2d.idx";

			// Check if indexed files exist
			if (stat(idx_path.c_str(), &st) != 0) {
				verror("Neither per-pair file %s nor indexed format (%s) found",
					   pair_filename.c_str(), idx_path.c_str());
			}

			// Load index
			auto idx = std::make_shared<IntervalsIndex2D>();
			if (!idx->load(idx_path)) {
				verror("Failed to load intervals2d index from %s", idx_path.c_str());
			}

			// Get entry for this chromosome pair
			const IntervalsPairEntry* entry = idx->get_entry(chromid1, chromid2);
			if (!entry || entry->length == 0) {
				// Empty chromosome pair - return empty data frame with proper structure
				SEXP colnames;
				PROTECT(colnames = Rf_allocVector(STRSXP, 6));
				SET_STRING_ELT(colnames, 0, Rf_mkChar("chrom1"));
				SET_STRING_ELT(colnames, 1, Rf_mkChar("start1"));
				SET_STRING_ELT(colnames, 2, Rf_mkChar("end1"));
				SET_STRING_ELT(colnames, 3, Rf_mkChar("chrom2"));
				SET_STRING_ELT(colnames, 4, Rf_mkChar("start2"));
				SET_STRING_ELT(colnames, 5, Rf_mkChar("end2"));

				SEXP df;
				PROTECT(df = Rf_allocVector(VECSXP, 6));
				SET_VECTOR_ELT(df, 0, Rf_allocVector(INTSXP, 0));  // chrom1 (factor)
				SET_VECTOR_ELT(df, 1, Rf_allocVector(INTSXP, 0));  // start1
				SET_VECTOR_ELT(df, 2, Rf_allocVector(INTSXP, 0));  // end1
				SET_VECTOR_ELT(df, 3, Rf_allocVector(INTSXP, 0));  // chrom2 (factor)
				SET_VECTOR_ELT(df, 4, Rf_allocVector(INTSXP, 0));  // start2
				SET_VECTOR_ELT(df, 5, Rf_allocVector(INTSXP, 0));  // end2

				Rf_setAttrib(df, R_NamesSymbol, colnames);
				Rf_setAttrib(df, R_ClassSymbol, Rf_mkString("data.frame"));
				Rf_setAttrib(df, R_RowNamesSymbol, Rf_allocVector(INTSXP, 0));

				UNPROTECT(2); // colnames, df
				return df;
			}

			// Open dat file and seek to position (unique_ptr fclose-on-throw)
			std::unique_ptr<FILE, int(*)(FILE*)> fp(fopen(dat_path.c_str(), "rb"), &fclose);
			if (!fp) {
				verror("Cannot open indexed intervals2d file %s: %s",
					   dat_path.c_str(), strerror(errno));
			}

			if (fseek(fp.get(), entry->offset, SEEK_SET) != 0) {
				verror("Failed to seek in %s: %s", dat_path.c_str(), strerror(errno));
			}

			// Read serialized R object from current position
			rintervals = rprotect_ptr(RSaneUnserialize(fp.get()));
			runprotect(1);

			return rintervals;
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

// Load entire indexed 1D big interval set at once (avoiding per-chromosome iteration)
SEXP gbigintervs_load_all(SEXP _intervset, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_intervset) || Rf_length(_intervset) != 1)
			verror("Intervals set argument is not a string");

		const char *intervset_str = CHAR(STRING_ELT(_intervset, 0));
		IntervUtils iu(_envir);
		string intervset_path = interv2path(_envir, intervset_str);

		string idx_path = intervset_path + "/intervals.idx";
		string dat_path = intervset_path + "/intervals.dat";

		// Check if indexed files exist
		struct stat st;
		if (stat(idx_path.c_str(), &st) != 0) {
			verror("Indexed format not found: %s", idx_path.c_str());
		}

		// Load index
		auto idx = std::make_shared<IntervalsIndex1D>();
		if (!idx->load(idx_path)) {
			verror("Failed to load intervals index from %s", idx_path.c_str());
		}

		const vector<IntervalsContigEntry>& entries = idx->get_all_entries();

		// Count non-empty entries
		size_t non_empty_count = 0;
		for (const auto& entry : entries) {
			if (entry.length > 0) {
				non_empty_count++;
			}
		}

		if (non_empty_count == 0) {
			// Return empty data frame with proper structure
			SEXP colnames;
			PROTECT(colnames = Rf_allocVector(STRSXP, 3));
			SET_STRING_ELT(colnames, 0, Rf_mkChar("chrom"));
			SET_STRING_ELT(colnames, 1, Rf_mkChar("start"));
			SET_STRING_ELT(colnames, 2, Rf_mkChar("end"));

			SEXP df;
			PROTECT(df = Rf_allocVector(VECSXP, 3));
			SET_VECTOR_ELT(df, 0, Rf_allocVector(INTSXP, 0));
			SET_VECTOR_ELT(df, 1, Rf_allocVector(INTSXP, 0));
			SET_VECTOR_ELT(df, 2, Rf_allocVector(INTSXP, 0));

			Rf_setAttrib(df, R_NamesSymbol, colnames);
			Rf_setAttrib(df, R_ClassSymbol, Rf_mkString("data.frame"));
			Rf_setAttrib(df, R_RowNamesSymbol, Rf_allocVector(INTSXP, 0));

			UNPROTECT(2);
			return df;
		}

		// Open dat file (unique_ptr fclose-on-throw)
		std::unique_ptr<FILE, int(*)(FILE*)> fp(fopen(dat_path.c_str(), "rb"), &fclose);
		if (!fp) {
			verror("Cannot open indexed intervals file %s: %s",
				   dat_path.c_str(), strerror(errno));
		}

		// Load all non-empty chromosome data frames into a list
		// Return the list directly - R will combine them using rbind which handles
		// factor level merging correctly (grbind doesn't merge factor levels)
		SEXP obj_list;
		PROTECT(obj_list = Rf_allocVector(VECSXP, non_empty_count));

		size_t list_idx = 0;
		for (const auto& entry : entries) {
			if (entry.length == 0) continue;

			if (fseek(fp.get(), entry.offset, SEEK_SET) != 0) {
				UNPROTECT(1);
				verror("Failed to seek in %s: %s", dat_path.c_str(), strerror(errno));
			}

			SEXP chrom_intervs = RSaneUnserialize(fp.get());
			SET_VECTOR_ELT(obj_list, list_idx++, chrom_intervs);
		}

		UNPROTECT(1); // obj_list
		return obj_list;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

// Load entire indexed 2D big interval set at once (avoiding per-chromosome-pair iteration)
SEXP gbigintervs_load_all_2d(SEXP _intervset, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_intervset) || Rf_length(_intervset) != 1)
			verror("Intervals set argument is not a string");

		const char *intervset_str = CHAR(STRING_ELT(_intervset, 0));
		IntervUtils iu(_envir);
		string intervset_path = interv2path(_envir, intervset_str);

		string idx_path = intervset_path + "/intervals2d.idx";
		string dat_path = intervset_path + "/intervals2d.dat";

		// Check if indexed files exist
		struct stat st;
		if (stat(idx_path.c_str(), &st) != 0) {
			verror("Indexed 2D format not found: %s", idx_path.c_str());
		}

		// Load index
		auto idx = std::make_shared<IntervalsIndex2D>();
		if (!idx->load(idx_path)) {
			verror("Failed to load 2D intervals index from %s", idx_path.c_str());
		}

		const vector<IntervalsPairEntry>& entries = idx->get_all_entries();

		// Count non-empty entries
		size_t non_empty_count = 0;
		for (const auto& entry : entries) {
			if (entry.length > 0) {
				non_empty_count++;
			}
		}

		if (non_empty_count == 0) {
			// Return empty data frame with proper structure for 2D
			SEXP colnames;
			PROTECT(colnames = Rf_allocVector(STRSXP, 6));
			SET_STRING_ELT(colnames, 0, Rf_mkChar("chrom1"));
			SET_STRING_ELT(colnames, 1, Rf_mkChar("start1"));
			SET_STRING_ELT(colnames, 2, Rf_mkChar("end1"));
			SET_STRING_ELT(colnames, 3, Rf_mkChar("chrom2"));
			SET_STRING_ELT(colnames, 4, Rf_mkChar("start2"));
			SET_STRING_ELT(colnames, 5, Rf_mkChar("end2"));

			SEXP df;
			PROTECT(df = Rf_allocVector(VECSXP, 6));
			for (int i = 0; i < 6; i++) {
				SET_VECTOR_ELT(df, i, Rf_allocVector(INTSXP, 0));
			}

			Rf_setAttrib(df, R_NamesSymbol, colnames);
			Rf_setAttrib(df, R_ClassSymbol, Rf_mkString("data.frame"));
			Rf_setAttrib(df, R_RowNamesSymbol, Rf_allocVector(INTSXP, 0));

			UNPROTECT(2);
			return df;
		}

		// Open dat file (unique_ptr fclose-on-throw)
		std::unique_ptr<FILE, int(*)(FILE*)> fp(fopen(dat_path.c_str(), "rb"), &fclose);
		if (!fp) {
			verror("Cannot open indexed intervals2d file %s: %s",
				   dat_path.c_str(), strerror(errno));
		}

		// Load all non-empty chromosome pair data frames into a list
		// Return the list directly - R will combine them using rbind which handles
		// factor level merging correctly (grbind doesn't merge factor levels)
		SEXP obj_list;
		PROTECT(obj_list = Rf_allocVector(VECSXP, non_empty_count));

		size_t list_idx = 0;
		for (const auto& entry : entries) {
			if (entry.length == 0) continue;

			if (fseek(fp.get(), entry.offset, SEEK_SET) != 0) {
				UNPROTECT(1);
				verror("Failed to seek in %s: %s", dat_path.c_str(), strerror(errno));
			}

			SEXP chrom_intervs = RSaneUnserialize(fp.get());
			SET_VECTOR_ELT(obj_list, list_idx++, chrom_intervs);
		}

		UNPROTECT(1); // obj_list
		return obj_list;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

// Check if a big interval set is in indexed format
SEXP gbigintervs_is_indexed(SEXP _intervset, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_intervset) || Rf_length(_intervset) != 1)
			verror("Intervals set argument is not a string");

		const char *intervset_str = CHAR(STRING_ELT(_intervset, 0));
		string intervset_path = interv2path(_envir, intervset_str);

		// Check for 1D indexed format
		string idx_path_1d = intervset_path + "/intervals.idx";
		struct stat st;
		if (stat(idx_path_1d.c_str(), &st) == 0) {
			return Rf_ScalarLogical(TRUE);
		}

		// Check for 2D indexed format
		string idx_path_2d = intervset_path + "/intervals2d.idx";
		if (stat(idx_path_2d.c_str(), &st) == 0) {
			return Rf_ScalarLogical(TRUE);
		}

		return Rf_ScalarLogical(FALSE);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

}
