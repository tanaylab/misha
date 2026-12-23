/*
 * GenomeTrackSummary.cpp
 *
 *  Created on: Jul 25, 2010
 *      Author: hoichman
 */

#include <cstdint>
#include <cmath>

#include "rdbinterval.h"
#include "rdbutils.h"
#include "BinsManager.h"
#include "GenomeTrack.h"
#include "GIntervalsBigSet1D.h"
#include "GIntervalsBigSet2D.h"
#include "TrackExpressionScanner.h"

using namespace std;
using namespace rdb;

struct IntervalSummary {
	double num_bins;
	double num_non_nan_bins;
	double total;
	double minval;
	double maxval;
	// For the standard deviation: sums of (x - shift) and (x - shift)^2, shifted by the
	// first value. Unshifted, sum(x^2) - N*mean^2 cancels catastrophically when the
	// variance is small relative to mean^2 (offset 1e8 gave 3.16 instead of 1.07).
	double shift;
	double shifted_sum;
	double shifted_sq_sum;

	double get_mean() const { return total / num_non_nan_bins; }

	// sum((x - mean)^2). Rounding can leave it slightly negative; NaN (an infinite value) is
	// kept, so the standard deviation is NaN as in R's sd().
	double get_sq_dev_sum() const {
		double sq_dev_sum = shifted_sq_sum - shifted_sum * shifted_sum / num_non_nan_bins;
		return sq_dev_sum < 0 ? 0 : sq_dev_sum;
	}

	// unbiased standard deviation: sqrt(sum((x-mean)^2) / (N-1))
	double get_stdev() const { return sqrt(get_sq_dev_sum() / (num_non_nan_bins - 1)); }

	void update(double v) {
		++num_bins;
		if (!std::isnan(v)) {
			if (!num_non_nan_bins)
				shift = v;
			num_non_nan_bins++;
			total += v;
			minval = min(minval, v);
			maxval = max(maxval, v);
			double d = v - shift;
			shifted_sum += d;
			shifted_sq_sum += d * d;
		}
	}

	void merge(const IntervalSummary &obj) {
		if (obj.num_non_nan_bins) {
			if (!num_non_nan_bins) {
				shift = obj.shift;
				shifted_sum = obj.shifted_sum;
				shifted_sq_sum = obj.shifted_sq_sum;
			} else {
				// Combine (mean, sum of squared deviations) pairwise (Chan et al.), then
				// store the result relative to this summary's shift
				double n1 = num_non_nan_bins, n2 = obj.num_non_nan_bins, n = n1 + n2;
				// mean2 - mean1, without forming the means themselves (they may be large)
				double delta = (obj.shift - shift) + (obj.shifted_sum / n2 - shifted_sum / n1);
				double sq_dev_sum = get_sq_dev_sum() + obj.get_sq_dev_sum() + delta * delta * n1 * n2 / n;
				shifted_sum = shifted_sum + obj.shifted_sum + n2 * (obj.shift - shift);
				shifted_sq_sum = sq_dev_sum + shifted_sum * shifted_sum / n;
			}
		}
		num_bins += obj.num_bins;
		num_non_nan_bins += obj.num_non_nan_bins;
		total += obj.total;
		minval = min(minval, obj.minval);
		maxval = max(maxval, obj.maxval);
	}

	IntervalSummary() :
		num_bins(0),
		num_non_nan_bins(0),
		total(0),
		minval(numeric_limits<double>::infinity()),
		maxval(-numeric_limits<double>::infinity()),
		shift(0),
		shifted_sum(0),
		shifted_sq_sum(0) {}
};

enum IntervalSummaryCols { TOTAL_BINS, TOTAL_NAN_BINS, MIN, MAX, SUM, MEAN, STDEV, NUM_COLS };

static const char *IntervalSummaryColNames[NUM_COLS] = { "Total intervals", "NaN intervals", "Min", "Max", "Sum", "Mean", "Std dev" };

static SEXP build_rintervals_summary(GIntervalsFetcher1D *intervals1d, GIntervalsFetcher2D *intervals2d,
									 const vector<IntervalSummary> &summaries, IntervUtils &iu, bool use_original_index)
{
	SEXP answer, rsummary[NUM_COLS], colnames;
	unsigned num_interv_cols;
	uint64_t num_intervs;
	unsigned protect_mark = protect_depth();

	if (intervals1d) {
		num_interv_cols = GInterval::NUM_COLS;
		answer = iu.convert_intervs(intervals1d, num_interv_cols + NUM_COLS, false, use_original_index);
		num_intervs = intervals1d->size();
	} else {
		num_interv_cols = GInterval2D::NUM_COLS;
		answer = iu.convert_intervs(intervals2d, num_interv_cols + NUM_COLS, false, use_original_index);
		num_intervs = intervals2d->size();
	}

    colnames = rprotect_ptr(Rf_getAttrib(answer, R_NamesSymbol));

    for (unsigned icol = 0; icol < NUM_COLS; ++icol){
        rsummary[icol] = rprotect_ptr(RSaneAllocVector(REALSXP, num_intervs));
	}

	for (unsigned i = 0; i < num_intervs; i++) {
		REAL(rsummary[TOTAL_BINS])[i] = summaries[i].num_bins;
		REAL(rsummary[TOTAL_NAN_BINS])[i] = summaries[i].num_bins - summaries[i].num_non_nan_bins;
		REAL(rsummary[MIN])[i] = summaries[i].num_non_nan_bins ? summaries[i].minval : numeric_limits<double>::quiet_NaN();
		REAL(rsummary[MAX])[i] = summaries[i].num_non_nan_bins ? summaries[i].maxval : numeric_limits<double>::quiet_NaN();
		REAL(rsummary[SUM])[i] = summaries[i].num_non_nan_bins ? summaries[i].total : numeric_limits<double>::quiet_NaN();
		REAL(rsummary[MEAN])[i] = summaries[i].num_non_nan_bins ? summaries[i].get_mean() : numeric_limits<double>::quiet_NaN();
		REAL(rsummary[STDEV])[i] = summaries[i].num_non_nan_bins > 1 ? summaries[i].get_stdev() : numeric_limits<double>::quiet_NaN();
	}

    for (unsigned icol = 0; icol < NUM_COLS; ++icol) {
        SET_VECTOR_ELT(answer, num_interv_cols + icol, rsummary[icol]);
        SET_STRING_ELT(colnames, num_interv_cols + icol, Rf_mkChar(IntervalSummaryColNames[icol]));
    }

	// Keep "answer" (protected first by convert_intervs) and drop the scratch this
	// function added on top - all of it is reachable from "answer" now. The
	// intervals.set.out path calls this once per contig, so anything left here
	// accumulates on R's 50,000-slot protect stack.
	runprotect_to(protect_mark + 1);
    return answer;
}

extern "C" {

SEXP gtracksummary(SEXP _expr, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		// check the arguments
		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track expression argument is not a string");

		IntervUtils iu(_envir);
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals1d->unify_overlaps();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		IntervalSummary summary;
		TrackExprScanner scanner(iu);

		for (scanner.begin(_expr, intervals1d, intervals2d, _iterator_policy, _band); !scanner.isend(); scanner.next())
			summary.update(scanner.last_real(0));

        SEXP answer;
        SEXP colnames;

        answer = rprotect_ptr(RSaneAllocVector(REALSXP, NUM_COLS));
        colnames = rprotect_ptr(RSaneAllocVector(STRSXP, NUM_COLS));

		REAL(answer)[TOTAL_BINS] = summary.num_bins;
		REAL(answer)[TOTAL_NAN_BINS] = summary.num_bins - summary.num_non_nan_bins;
		REAL(answer)[MIN] = summary.num_non_nan_bins ? summary.minval : numeric_limits<double>::quiet_NaN();
		REAL(answer)[MAX] = summary.num_non_nan_bins ? summary.maxval : numeric_limits<double>::quiet_NaN();
		REAL(answer)[SUM] = summary.num_non_nan_bins ? summary.total : numeric_limits<double>::quiet_NaN();
		REAL(answer)[MEAN] = summary.num_non_nan_bins ? summary.get_mean() : numeric_limits<double>::quiet_NaN();
		REAL(answer)[STDEV] = summary.num_non_nan_bins > 1 ? summary.get_stdev() : numeric_limits<double>::quiet_NaN();

		for (int i = 0; i < NUM_COLS; i++)
			SET_STRING_ELT(colnames, i, Rf_mkChar(IntervalSummaryColNames[i]));

        Rf_setAttrib(answer, R_NamesSymbol, colnames);

        runprotect(2);
        return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gtracksummary_multitask(SEXP _expr, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	bool single_shard = false;

	try {
		RdbInitializer rdb_init;

		// check the arguments
		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track expression argument is not a string");

		IntervUtils iu(_envir);
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals1d->unify_overlaps();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		IntervalSummary summary;

		bool allow_range_split = !Rf_isNull(_iterator_policy);
		int num_kids = iu.prepare4multitasking(_expr, intervals1d, intervals2d, _iterator_policy, _band, allow_range_split);

		if (!num_kids)
			rreturn(R_NilValue);

		if (num_kids == 1)
			throw rdb::SingleShard();

		if (iu.distribute_task(sizeof(summary), 0)) { // child process
			TrackExprScanner scanner(iu);

			for (scanner.begin(_expr, iu.get_kid_intervals1d(), iu.get_kid_intervals2d(), _iterator_policy, _band); !scanner.isend(); scanner.next())
				summary.update(scanner.last_real(0));

			void *result = allocate_res(0);
			pack_data(result, summary, 1);
		} else { // parent process
			// collect results from kids
			for (int i = 0; i < get_num_kids(); ++i) {
				void *ptr = get_kid_res(i);
				IntervalSummary kid_summary;

				unpack_data(ptr, kid_summary, 1);
				summary.merge(kid_summary);
			}

            SEXP answer;
            SEXP colnames;

            answer = rprotect_ptr(RSaneAllocVector(REALSXP, NUM_COLS));
            colnames = rprotect_ptr(RSaneAllocVector(STRSXP, NUM_COLS));

			REAL(answer)[TOTAL_BINS] = summary.num_bins;
			REAL(answer)[TOTAL_NAN_BINS] = summary.num_bins - summary.num_non_nan_bins;
			REAL(answer)[MIN] = summary.num_non_nan_bins ? summary.minval : numeric_limits<double>::quiet_NaN();
			REAL(answer)[MAX] = summary.num_non_nan_bins ? summary.maxval : numeric_limits<double>::quiet_NaN();
			REAL(answer)[SUM] = summary.num_non_nan_bins ? summary.total : numeric_limits<double>::quiet_NaN();
			REAL(answer)[MEAN] = summary.num_non_nan_bins ? summary.get_mean() : numeric_limits<double>::quiet_NaN();
			REAL(answer)[STDEV] = summary.num_non_nan_bins > 1 ? summary.get_stdev() : numeric_limits<double>::quiet_NaN();

			for (int i = 0; i < NUM_COLS; i++)
				SET_STRING_ELT(colnames, i, Rf_mkChar(IntervalSummaryColNames[i]));

            Rf_setAttrib(answer, R_NamesSymbol, colnames);

            runprotect(2);
            rreturn(answer);
		}
	} catch (rdb::SingleShard &) {
		// the serial entry point below re-queues whatever it warrants
		clear_pending_diagnostics(_envir);
		single_shard = true;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }

	// The scope fits in a single shard: forking one kid would buy no parallelism, only a
	// fork, a shared-memory segment and a wait. Run the serial entry point instead - the
	// very path gmultitasking = FALSE takes. This must happen out here, after the try
	// block has destroyed our RdbInitializer (see rdb::SingleShard).
	if (single_shard)
		return gtracksummary(_expr, _intervals, _iterator_policy, _band, _envir);

	rreturn(R_NilValue);
}

SEXP gintervals_summary(SEXP _expr, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _intervals_set_out, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track argument is not a string");

		if (!Rf_isNull(_intervals_set_out) && (!Rf_isString(_intervals_set_out) || Rf_length(_intervals_set_out) != 1))
			verror("intervals.set.out argument is not a string");

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.summary");
		TrackExprScanner scanner(iu);
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		scanner.begin(_expr, intervals1d, intervals2d, _iterator_policy, _band);

		uint64_t num_intervals = scanner.get_iterator()->is_1d() ? intervals1d->size() : intervals2d->size();
		vector<IntervalSummary> summaries;

		if (!num_intervals) 
			return R_NilValue;

		// the summary of an interval, its columns and the data frame, whose chromosomes are made again.
		// Measured in 1D: 142 bytes.
		iu.set_record_bytes("gintervals.summary", sizeof(IntervalSummary) + NUM_COLS * sizeof(double) + (scanner.get_iterator()->is_1d() ?
							IntervalConverter::INTERV1D_ROW_BYTES + 2 * sizeof(int) : IntervalConverter::INTERV2D_ROW_BYTES + 4 * sizeof(int)), "intervals");

		bool do_small_intervset_out = !Rf_isNull(_intervals_set_out) && !iu.needs_bigset(num_intervals);
		bool do_big_intervset_out = !Rf_isNull(_intervals_set_out) && !do_small_intervset_out;
		string intervset_out = Rf_isNull(_intervals_set_out) ? "" : CHAR(STRING_ELT(_intervals_set_out, 0));
		SEXP answer = R_NilValue;

		if (do_big_intervset_out) {
			vector<GIntervalsBigSet1D::ChromStat> chromstats1d;
			GIntervalsMeta2D::ChromStats2D chromstats2d;
			GInterval last_scope_interval1d;
			GInterval2D last_scope_interval2d;
			int64_t cur_interval_idx = -1;
			int64_t cur_interval_chrom_idx = -1;
			set<int> chroms1d;
			set<ChromPair> chroms2d;

			if (scanner.get_iterator()->is_1d()) {
				GIntervalsBigSet1D::begin_save(intervset_out.c_str(), iu, chromstats1d);
				for (int chromid = 0; (uint64_t)chromid < iu.get_chromkey().get_num_chroms(); ++chromid) {
					if (intervals1d->size(chromid))
						chroms1d.insert(chromid);
				}
			} else {
				GIntervalsBigSet2D::begin_save(intervset_out.c_str(), iu, chromstats2d);
				// Phase 7b: enumerate populated chrom-pairs via sparse walker
				// instead of an O(N*N) probe loop (untenable on 1M-contig DBs).
				int c1 = 0, c2 = 0;
				if (intervals2d->size(0, 0))
					chroms2d.insert(ChromPair(0, 0));
				while (intervals2d->get_next_chroms(&c1, &c2)) {
					if (intervals2d->size(c1, c2))
						chroms2d.insert(ChromPair(c1, c2));
				}
			}

			while (!scanner.isend()) {
				double val = scanner.last_real(0);

				if (cur_interval_idx != scanner.last_scope_idx()) {
					uint64_t size;
					char error_prefix[1000];

					cur_interval_idx = scanner.last_scope_idx();
					cur_interval_chrom_idx = scanner.last_scope_chrom_idx();

					if (scanner.get_iterator()->is_1d()) {
						last_scope_interval1d = scanner.last_scope_interval1d();
						size = intervals1d->size(last_scope_interval1d.chromid);
						snprintf(error_prefix, sizeof(error_prefix), "Big intervals set %s, chrom %s",
								intervset_out.c_str(), iu.id2chrom(last_scope_interval1d.chromid).c_str());
					} else {
						last_scope_interval2d = scanner.last_scope_interval2d();
						size = intervals2d->size(last_scope_interval2d.chromid1(), last_scope_interval2d.chromid2());
						snprintf(error_prefix, sizeof(error_prefix), "Big intervals set %s, chroms (%s, %s)",
								intervset_out.c_str(), iu.id2chrom(last_scope_interval2d.chromid1()).c_str(), iu.id2chrom(last_scope_interval2d.chromid2()).c_str());
					}

					iu.verify_max_data_size(size, error_prefix, false);
					summaries.resize(size);
				}

				summaries[cur_interval_chrom_idx].update(val);

				scanner.next();

				// interval has finished => calculate the percentile
				if (scanner.get_iterator()->is_1d()) {
					if (scanner.isend() || last_scope_interval1d.chromid != scanner.last_scope_interval1d().chromid) {
						unique_ptr<GIntervalsFetcher1D> out_intervals(intervals1d->create_masked_copy(last_scope_interval1d.chromid));

						SEXP rintervals = build_rintervals_summary(out_intervals.get(), NULL, summaries, iu, false);
						GIntervalsBigSet1D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats1d);
						runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
						chroms1d.erase(last_scope_interval1d.chromid);
						summaries.clear();
					}
				} else {
					if (scanner.isend() || !last_scope_interval2d.is_same_chrom(scanner.last_scope_interval2d())) {
						unique_ptr<GIntervalsFetcher2D> out_intervals(
							intervals2d->create_masked_copy(last_scope_interval2d.chromid1(), last_scope_interval2d.chromid2()));

						SEXP rintervals = build_rintervals_summary(NULL, out_intervals.get(), summaries, iu, false);
						GIntervalsBigSet2D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats2d);
						runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
						chroms2d.erase(ChromPair(last_scope_interval2d.chromid1(), last_scope_interval2d.chromid2()));
						summaries.clear();
					}
				}
			}

			// finish saving (save skipped scope chromosomes + write meta)
			if (scanner.get_iterator()->is_1d()) {
				for (set<int>::const_iterator ichromid = chroms1d.begin(); ichromid != chroms1d.end(); ++ichromid) {
					unique_ptr<GIntervalsFetcher1D> out_intervals(intervals1d->create_masked_copy(*ichromid));

					int size = intervals1d->size(*ichromid);
					iu.verify_max_data_size(size, "Result", false);
					summaries.resize(size);
					SEXP rintervals = build_rintervals_summary(out_intervals.get(), NULL, summaries, iu, false);
					GIntervalsBigSet1D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats1d);
					runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
					summaries.clear();
				}

				GIntervals out_intervals;
				SEXP zeroline = build_rintervals_summary(&out_intervals, NULL, summaries, iu, false);
				GIntervalsBigSet1D::end_save(intervset_out.c_str(), zeroline, iu, chromstats1d);
			} else {
				for (set<ChromPair>::const_iterator ichrompair = chroms2d.begin(); ichrompair != chroms2d.end(); ++ichrompair)  {
					unique_ptr<GIntervalsFetcher2D> out_intervals(intervals2d->create_masked_copy(ichrompair->chromid1, ichrompair->chromid2));

					int size = intervals2d->size(ichrompair->chromid1, ichrompair->chromid2);
					iu.verify_max_data_size(size, "Result", false);
					summaries.resize(size);
					SEXP rintervals = build_rintervals_summary(NULL, out_intervals.get(), summaries, iu, false);
					GIntervalsBigSet2D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats2d);
					runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
					summaries.clear();
				}

				GIntervals2D out_intervals;
				SEXP zeroline = build_rintervals_summary(NULL, &out_intervals, summaries, iu, false);
				GIntervalsBigSet2D::end_save(intervset_out.c_str(), zeroline, iu, chromstats2d);
			}
		} else {
			iu.verify_max_data_size(num_intervals, "Result");
			summaries.resize(num_intervals);

			for (; !scanner.isend(); scanner.next()) {
				double v = scanner.last_real(0);
				IntervalSummary &summary = summaries[
					scanner.get_iterator()->is_1d() ?
						iu.get_orig_interv_idx(scanner.last_scope_interval1d()) :
						iu.get_orig_interv_idx(scanner.last_scope_interval2d())];

				summary.update(v);
			}

			// assemble the answer
			answer = scanner.get_iterator()->is_1d() ?
				build_rintervals_summary(intervals1d, NULL, summaries, iu, true) :
				build_rintervals_summary(NULL, intervals2d, summaries, iu, true);

			if (do_small_intervset_out) {
				string filename = interv2path(iu.get_env(), intervset_out);
				RSaneSerialize(answer, filename.c_str());
				answer = R_NilValue;
			}
		}

		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gbins_summary(SEXP _track_exprs, SEXP _breaks, SEXP _include_lowest, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track_exprs) || Rf_length(_track_exprs) < 1)
			verror("Track argument is not a string vector");

		unsigned numexpr = Rf_length(_track_exprs);
		BinsManager bins_manager(_breaks, _include_lowest);

		if (bins_manager.get_num_bin_finders() != numexpr - 1)
			verror("Number of breaks sets must be equal to the number of tracks used");

		IntervUtils iu(_envir);
		TrackExprScanner scanner(iu);
		unsigned totalbins = bins_manager.get_total_bins();
		iu.verify_max_data_size(totalbins, "Result");
		iu.verify_memory_now("gbins.summary", totalbins, sizeof(IntervalSummary) + NUM_COLS * sizeof(double), "bins");
		vector<IntervalSummary> summaries(totalbins);
		vector<double> vals(bins_manager.get_num_bin_finders());
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals1d->unify_overlaps();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		for (scanner.begin(_track_exprs, intervals1d, intervals2d, _iterator_policy, _band); !scanner.isend(); scanner.next()) {
			double val = scanner.last_real(0);
			for (unsigned i = 1; i < numexpr; ++i)
				vals[i - 1] = scanner.last_real(i);

			int index = bins_manager.vals2idx(vals);

			if (index >= 0)
				summaries[index].update(val);
		}

		// pack the answer
		SEXP answer, dim, dimnames;
        answer = rprotect_ptr(RSaneAllocVector(REALSXP, totalbins * NUM_COLS));

		for (unsigned i = 0; i < totalbins; i++) {
			REAL(answer)[totalbins * TOTAL_NAN_BINS + i] = summaries[i].num_bins - summaries[i].num_non_nan_bins;
			REAL(answer)[totalbins * TOTAL_BINS + i] = summaries[i].num_bins;
			REAL(answer)[totalbins * MIN + i] = summaries[i].num_non_nan_bins ? summaries[i].minval : numeric_limits<double>::quiet_NaN();
			REAL(answer)[totalbins * MAX + i] = summaries[i].num_non_nan_bins ? summaries[i].maxval : numeric_limits<double>::quiet_NaN();
			REAL(answer)[totalbins * SUM + i] = summaries[i].num_non_nan_bins ? summaries[i].total : numeric_limits<double>::quiet_NaN();
			REAL(answer)[totalbins * MEAN + i] = summaries[i].num_non_nan_bins ? summaries[i].get_mean() : numeric_limits<double>::quiet_NaN();
			REAL(answer)[totalbins * STDEV + i] = summaries[i].num_non_nan_bins > 1 ? summaries[i].get_stdev() : numeric_limits<double>::quiet_NaN();
		}

        dim = rprotect_ptr(RSaneAllocVector(INTSXP, bins_manager.get_num_bin_finders() + 1));
        dimnames = rprotect_ptr(RSaneAllocVector(VECSXP, bins_manager.get_num_bin_finders() + 1));
		bins_manager.set_dims(dim, dimnames);

		SEXP dimname;
        dimname = rprotect_ptr(RSaneAllocVector(STRSXP, NUM_COLS));
		for (unsigned i = 0; i < NUM_COLS; i++)
			SET_STRING_ELT(dimname, i, Rf_mkChar(IntervalSummaryColNames[i]));

		SET_VECTOR_ELT(dimnames, bins_manager.get_num_bin_finders(), dimname);
		INTEGER(dim)[bins_manager.get_num_bin_finders()] = NUM_COLS;

		Rf_setAttrib(answer, R_DimSymbol, dim);
		Rf_setAttrib(answer, R_DimNamesSymbol, dimnames);
        return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

}
