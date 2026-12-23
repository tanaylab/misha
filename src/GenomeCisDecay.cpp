#include <cstdint>
#include "rdbinterval.h"
#include "rdbutils.h"
#include "BinsManager.h"
#include "TrackExpressionScanner.h"

using namespace std;
using namespace rdb;

extern "C" {

SEXP C_gcis_decay(SEXP _expr, SEXP _breaks, SEXP _src_intervals, SEXP _domain_intervals, SEXP _intervals,
				SEXP _include_lowest, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		// check the arguments
		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track argument is not a character string");

		if (!is_num_vector(_breaks))
			verror("Breaks argument is not a number");

		if (!Rf_isLogical(_include_lowest) || Rf_length(_include_lowest) != 1 || LOGICAL(_include_lowest)[0] == NA_LOGICAL)
			verror("include.lowest argument is not logical");

		BinFinder bin_finder(num_vector(_breaks), LOGICAL(_include_lowest)[0]);

		IntervUtils iu(_envir);
		iu.verify_max_data_size(bin_finder.get_numbins(), "Result");
		iu.verify_memory_now("gcis_decay", bin_finder.get_numbins(), 4 * sizeof(double), "bins");
		vector<uint64_t> inter_domain_dist(bin_finder.get_numbins(), 0);
		vector<uint64_t> intra_domain_dist(bin_finder.get_numbins(), 0);

		// divide src and domain intervals to chromosomes (this will make the search faster)
		vector<GIntervals> src_intervals(iu.get_chromkey().get_num_chroms());
		vector<GIntervals> domain_intervals(iu.get_chromkey().get_num_chroms());

		{
			GIntervals tmp_intervals;
			iu.convert_rintervs(_src_intervals, &tmp_intervals, NULL, false, NULL, "Source intervals: ");
			tmp_intervals.sort();
			tmp_intervals.unify_overlaps(true);
			for (GIntervals::const_iterator iinterv = tmp_intervals.begin(); iinterv != tmp_intervals.end(); ++iinterv) 
				src_intervals[iinterv->chromid].push_back(*iinterv);
		}

		{
			GIntervals tmp_intervals;
			iu.convert_rintervs(_domain_intervals, &tmp_intervals, NULL, false, NULL, "Domain intervals: ");
			tmp_intervals.sort();
			tmp_intervals.verify_no_overlaps(iu.get_chromkey(), "Domain intervals: ");
			for (GIntervals::const_iterator iinterv = tmp_intervals.begin(); iinterv != tmp_intervals.end(); ++iinterv) 
				domain_intervals[iinterv->chromid].push_back(*iinterv);
		}

		GIntervalsFetcher2D *initial_scope = NULL;
		iu.convert_rintervs(_intervals, NULL, &initial_scope);
		unique_ptr<GIntervalsFetcher2D> initial_scope_guard(initial_scope);

		set<ChromPair> chrompairs_mask;

		// Exclude trans chrom pairs from the scope. The cis pairs come from the scope itself
		// rather than from the whole-genome 2D intervals set: above gmulticontig.2d.threshold
		// contigs that set is a deferred placeholder with no rows, which left this mask empty
		// and reduced the scope to nothing - an all-zero decay curve, or NULL under
		// multitasking, for a scope the caller passed explicitly. Masking by the scope's own
		// cis pairs yields the identical masked copy when the whole-genome set is
		// materialised, since a mask entry for a pair the scope does not hold selects nothing.
		GIntervals2D *dense_scope = dynamic_cast<GIntervals2D *>(initial_scope);

		if (dense_scope) {
			// O(n) over the intervals. GIntervals2D::get_next_chroms() would walk (and
			// build_chrom_map() would allocate) a dense (max chromid + 1)^2 space instead.
			for (GIntervals2D::const_iterator iinterval = dense_scope->begin(); iinterval != dense_scope->end(); ++iinterval) {
				if (iinterval->chromid1() == iinterval->chromid2())
					chrompairs_mask.insert(ChromPair(iinterval->chromid1(), iinterval->chromid2()));
			}
		} else {
			// Sparse walk over the populated pairs, primed with the (0, 0) check because
			// get_next_chroms() returns the pair *after* the one it is given.
			int chromid1 = 0;
			int chromid2 = 0;

			if (initial_scope->size(0, 0))
				chrompairs_mask.insert(ChromPair(0, 0));
			while (initial_scope->get_next_chroms(&chromid1, &chromid2)) {
				if (chromid1 == chromid2 && initial_scope->size(chromid1, chromid2))
					chrompairs_mask.insert(ChromPair(chromid1, chromid2));
			}
		}

		unique_ptr<GIntervalsFetcher2D> scope(initial_scope->create_masked_copy(chrompairs_mask));
		scope->sort();
		scope->verify_no_overlaps(iu.get_chromkey());

		int num_kids = 0;

		if (iu.get_multitasking()) {
			num_kids = iu.prepare4multitasking(_expr, NULL, scope.get(), _iterator_policy);
			if (!num_kids)
				rreturn(R_NilValue);
		}

		// num_kids == 1 means the whole scope went to one kid: forking it buys no parallelism,
		// so take the serial branch below instead.
		if (num_kids > 1) {
			if (iu.distribute_task(2 * bin_finder.get_numbins() * sizeof(uint64_t), 0)) { // child process
				uint64_t *distribution = (uint64_t *)allocate_res(0);
				uint64_t *intra_domain_dist = distribution;
				uint64_t *inter_domain_dist = distribution + bin_finder.get_numbins();
				memset(distribution, 0, 2 * bin_finder.get_numbins() * sizeof(uint64_t));

				// Constructed AFTER the fork: TrackExprScanner opens the genome sequence eagerly on an
				// indexed database, and forked processes share the file offset of an inherited
				// descriptor -- kids seeking concurrently would read each other's bytes.
				TrackExprScanner scanner(iu);

				for (scanner.begin(_expr, NULL, iu.get_kid_intervals2d(), _iterator_policy, _band); !scanner.isend(); scanner.next()) {
					const GInterval2D &interv = scanner.last_interval2d();
					GInterval contact1(interv.chromid1(), interv.start1(), interv.end1(), 0);
					GInterval contact2(interv.chromid2(), interv.start2(), interv.end2(), 0);

					if (!src_intervals[contact1.chromid].containing_interval(contact1)) 
						continue;

					const GInterval *domain_interv1 = domain_intervals[contact1.chromid].containing_interval(contact1);
					const GInterval *domain_interv2 = domain_intervals[contact2.chromid].containing_interval(contact2);

					// distance between contacts is defined as distance between the intervals centers
					int64_t distance = llabs((contact1.start + contact1.end - contact2.start - contact2.end) / 2);
					int index = bin_finder.val2bin(distance);

					if (index >= 0) {
						if (domain_interv1 && domain_interv1 == domain_interv2)
							intra_domain_dist[index]++;
						else
							inter_domain_dist[index]++;
					}
				}
				rreturn(R_NilValue);
			} else {  // parent process
				// collect results from kids
				for (int i = 0; i < get_num_kids(); ++i) {
					uint64_t *kid_distribution = (uint64_t *)get_kid_res(i);
					uint64_t *kid_intra_domain_dist = kid_distribution;
					uint64_t *kid_inter_domain_dist = kid_distribution + bin_finder.get_numbins();

					for (uint64_t ibin = 0; ibin < bin_finder.get_numbins(); ++ibin) {
						intra_domain_dist[ibin] += kid_intra_domain_dist[ibin];
						inter_domain_dist[ibin] += kid_inter_domain_dist[ibin];
					}
				}
			}
		} else {   // no multitasking
			TrackExprScanner scanner(iu);

			for (scanner.begin(_expr, NULL, scope.get(), _iterator_policy, _band); !scanner.isend(); scanner.next()) {
				const GInterval2D &interv = scanner.last_interval2d();
				GInterval contact1(interv.chromid1(), interv.start1(), interv.end1(), 0);
				GInterval contact2(interv.chromid2(), interv.start2(), interv.end2(), 0);

				if (!src_intervals[contact1.chromid].containing_interval(contact1)) 
					continue;

				const GInterval *domain_interv1 = domain_intervals[contact1.chromid].containing_interval(contact1);
				const GInterval *domain_interv2 = domain_intervals[contact2.chromid].containing_interval(contact2);

				// distance between contacts is defined as distance between the intervals centers
				int64_t distance = llabs((contact1.start + contact1.end - contact2.start - contact2.end) / 2);
				int index = bin_finder.val2bin(distance);

				if (index >= 0) {
					if (domain_interv1 && domain_interv1 == domain_interv2)
						intra_domain_dist[index]++;
					else
						inter_domain_dist[index]++;
				}
			}
		}

		// pack the answer
		SEXP answer, dim, dimnames, dimname;
		answer = rprotect_ptr(RSaneAllocVector(REALSXP, 2 * bin_finder.get_numbins()));
		double *panswer = REAL(answer);

		for (unsigned i = 0; i < bin_finder.get_numbins(); i++) {
			panswer[i] = intra_domain_dist[i];
			panswer[i + bin_finder.get_numbins()] = inter_domain_dist[i];
		}

		dim = rprotect_ptr(RSaneAllocVector(INTSXP, 2));
		dimnames = rprotect_ptr(RSaneAllocVector(VECSXP, 2));

		SEXP breaks_sets;
		breaks_sets = rprotect_ptr(RSaneAllocVector(VECSXP, 1));
		SET_VECTOR_ELT(breaks_sets, 0, _breaks);

		BinsManager bins_manager(breaks_sets, _include_lowest);
		bins_manager.set_dims(dim, dimnames);
		INTEGER(dim)[1] = 2;

		dimname = rprotect_ptr(RSaneAllocVector(STRSXP, 2));
		SET_STRING_ELT(dimname, 0, Rf_mkChar("intra"));
		SET_STRING_ELT(dimname, 1, Rf_mkChar("inter"));
		SET_VECTOR_ELT(dimnames, 1, dimname);

		Rf_setAttrib(answer, R_DimSymbol, dim);
		Rf_setAttrib(answer, R_DimNamesSymbol, dimnames);
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	rreturn(R_NilValue);
}

}
