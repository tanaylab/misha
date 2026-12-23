/*
 * GenomeTrackScreener.cpp
 *
 *  Created on: Mar 14, 2010
 *      Author: hoichman
 */

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "GIntervalsBigSet1D.h"
#include "GIntervalsBigSet2D.h"
#include "rdbinterval.h"
#include "rdbutils.h"
#include "TrackExpressionScanner.h"
#include "TrackExpressionFixedBinIterator.h"
#include "TrackExpressionFixedRectIterator.h"
#include "TrackExpressionIntervals1DIterator.h"
#include "TrackExpressionSparseIterator.h"
#include "TGLException.h"

using namespace std;
using namespace rdb;

static uint64_t estimate_records_for_expr(
	IntervUtils &iu,
	SEXP expr,
	GIntervalsFetcher1D *scope1d,
	GIntervalsFetcher2D *scope2d,
	SEXP iterator_policy,
	SEXP band)
{
	uint64_t estimated = iu.estimate_num_bins(iterator_policy, scope1d, scope2d);
	if (estimated)
		return estimated;

	TrackExprScanner scanner(iu);
	TrackExpressionIteratorBase *expr_itr = scanner.create_expr_iterator(expr, scope1d, scope2d, iterator_policy, band, true);

	if (auto *bin_itr = dynamic_cast<TrackExpressionFixedBinIterator *>(expr_itr)) {
		int64_t binsize = bin_itr->get_bin_size();
		if (binsize > 0) {
			SEXP rbinsize = PROTECT(Rf_ScalarReal((double)binsize));
			estimated = iu.estimate_num_bins(rbinsize, scope1d, scope2d);
			UNPROTECT(1);
			return estimated;
		}
	}

	if (auto *rect_itr = dynamic_cast<TrackExpressionFixedRectIterator *>(expr_itr)) {
		int64_t width = rect_itr->get_width();
		int64_t height = rect_itr->get_height();
		if (width > 0 && height > 0) {
			SEXP rrect = PROTECT(Rf_allocVector(REALSXP, 2));
			REAL(rrect)[0] = (double)width;
			REAL(rrect)[1] = (double)height;
			estimated = iu.estimate_num_bins(rrect, scope1d, scope2d);
			UNPROTECT(1);
			return estimated;
		}
	}

	if (dynamic_cast<TrackExpressionSparseIterator *>(expr_itr)) {
		return 0;
	}

	// Intervals iterators can emit more records than the number of iterator intervals
	// when a long iterator interval overlaps multiple scope intervals.
	// Avoid underestimating shared-memory size by not capping in this case.
	if (dynamic_cast<TrackExpressionIntervals1DIterator *>(expr_itr)) {
		return 0;
	}

	return 0;
}

static uint64_t inflate_estimated_records(IntervUtils &iu, uint64_t estimated, double factor)
{
	if (!estimated)
		return 0;

	if (!(factor > 1.0))
		return estimated;

	long double inflated = (long double)estimated * factor;
	long double max_records = (long double)iu.get_max_data_size();

	if (inflated > max_records)
		return (uint64_t)max_records;
	if (inflated > (long double)std::numeric_limits<uint64_t>::max())
		return std::numeric_limits<uint64_t>::max();

	return (uint64_t)inflated;
}

#ifndef R_NO_REMAP
#  define R_NO_REMAP
#endif
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Parse.h>

// An interval at the peak of the call: the vector of the intervals while it grows (it and its copy), or
// with the shared memory. The data frame takes less. Measured: 57 to 61 bytes in 1D, in one process and
// in several.
static void set_screen_record_bytes(IntervUtils &iu, bool is_1d)
{
	const uint64_t interval_bytes = is_1d ? sizeof(GInterval) : sizeof(GInterval2D);
	iu.set_record_bytes("gscreen", 2 * interval_bytes, "intervals", interval_bytes);
}

void gscreen_add_interval2res(const GInterval &interval, GIntervals &res_intervals, const string &intervset_out,
							  vector<GIntervalsBigSet1D::ChromStat> &chromstats1d, IntervUtils &iu)
{
	static GInterval last_interval;

	if (last_interval.chromid != interval.chromid) {
		last_interval = interval;
	}

	if (!intervset_out.empty() && res_intervals.size() && res_intervals.front().chromid != interval.chromid)
		GIntervalsBigSet1D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervals, iu, chromstats1d);

	res_intervals.push_back(interval);

	if (intervset_out.empty()) {
		iu.verify_max_data_size(res_intervals.size(), "Result");
	} else {
		// Only format the error string if we're actually going to error
		// This defers the expensive snprintf until it's truly needed
		if (res_intervals.size() > iu.get_max_data_size()) {
			char error_prefix[1000];
			snprintf(error_prefix, sizeof(error_prefix), "Big intervals set %s, chrom %s",
				intervset_out.c_str(), iu.id2chrom(interval.chromid).c_str());
			iu.verify_max_data_size(res_intervals.size(), error_prefix, false);
		} else {
			iu.verify_max_data_size(res_intervals.size(), "", false);
		}
	}
}

void gscreen_add_interval2res(const GInterval2D &interval, GIntervals2D &res_intervals, const string &intervset_out,
							  GIntervalsMeta2D::ChromStats2D &chromstats2d, IntervUtils &iu)
{
	static GInterval2D last_interval;

	if (!last_interval.is_same_chrom(interval)) {
		last_interval = interval;
	}

	if (!intervset_out.empty() && res_intervals.size() && !res_intervals.front().is_same_chrom(interval))
		GIntervalsBigSet2D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervals, iu, chromstats2d);

	res_intervals.push_back(interval);

	if (intervset_out.empty()) {
		iu.verify_max_data_size(res_intervals.size(), "Result");
	} else {
		// Only format the error string if we're actually going to error
		// This defers the expensive snprintf until it's truly needed
		if (res_intervals.size() > iu.get_max_data_size()) {
			char error_prefix[1000];
			snprintf(error_prefix, sizeof(error_prefix), "Big intervals set %s, chroms (%s, %s)",
				intervset_out.c_str(), iu.id2chrom(interval.chromid1()).c_str(), iu.id2chrom(interval.chromid2()).c_str());
			iu.verify_max_data_size(res_intervals.size(), error_prefix, false);
		} else {
			iu.verify_max_data_size(res_intervals.size(), "", false);
		}
	}
}

extern "C" {

SEXP C_gscreen(SEXP _expr, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _intervals_set_out, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Expression argument is not a string");

		if (!Rf_isNull(_intervals_set_out) && (!Rf_isString(_intervals_set_out) || Rf_length(_intervals_set_out) != 1))
			verror("intervals.set.out argument is not a string");

		string intervset_out = Rf_isNull(_intervals_set_out) ? "" : CHAR(STRING_ELT(_intervals_set_out, 0));

		IntervUtils iu(_envir);
		iu.set_record_func("gscreen");
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals1d->unify_overlaps();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		TrackExprScanner scanner(iu);

		scanner.begin(_expr, intervals1d, intervals2d, _iterator_policy, _band);
		set_screen_record_bytes(iu, scanner.get_iterator()->is_1d());

		if (scanner.get_iterator()->is_1d()) {
			GIntervals res_intervals;
			GInterval interval(-1, -1, -1, -1);
			vector<GIntervalsBigSet1D::ChromStat> chromstats;

			if (!intervset_out.empty())
				GIntervalsBigSet1D::begin_save(intervset_out.c_str(), iu, chromstats);

			for (; !scanner.isend(); scanner.next()) {
				if (scanner.last_logical(0) == 1) {
					const GInterval &last_interval = scanner.last_interval1d();

					if (interval.end != last_interval.start || interval.chromid != last_interval.chromid) {
						if (interval.start != -1)
							gscreen_add_interval2res(interval, res_intervals, intervset_out, chromstats, iu);
						interval = last_interval;
					} else
						interval.end = last_interval.end;
				} else if (interval.start != -1) { // result can be false or NA (in case that one of the arguments is NA or NaN)
					gscreen_add_interval2res(interval, res_intervals, intervset_out, chromstats, iu);
					interval.start = -1;
				}
			}

			if (interval.start != -1)
				gscreen_add_interval2res(interval, res_intervals, intervset_out, chromstats, iu);

			if (intervset_out.empty())
				return iu.convert_intervs(&res_intervals);

			GIntervalsBigSet1D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervals, iu, chromstats);
			GIntervalsBigSet1D::end_save_plain_intervals(intervset_out.c_str(), iu, chromstats);
		} else {
			GIntervals2D res_intervals;
			GIntervalsMeta2D::ChromStats2D chromstats;

			if (!intervset_out.empty())
				GIntervalsBigSet2D::begin_save(intervset_out.c_str(), iu, chromstats);

			for (; !scanner.isend(); scanner.next()) {
				if (scanner.last_logical(0) == 1)
					gscreen_add_interval2res(scanner.last_interval2d(), res_intervals, intervset_out, chromstats, iu);
			}

			if (intervset_out.empty())
				return iu.convert_intervs(&res_intervals);

			GIntervalsBigSet2D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervals, iu, chromstats);
			GIntervalsBigSet2D::end_save_plain_intervals(intervset_out.c_str(), iu, chromstats);
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	return R_NilValue;
}

SEXP gscreen_multitask(SEXP _expr, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _intervals_set_out, SEXP _envir)
{
	bool single_shard = false;

	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Expression argument is not a string");

		if (!Rf_isNull(_intervals_set_out) && (!Rf_isString(_intervals_set_out) || Rf_length(_intervals_set_out) != 1))
			verror("intervals.set.out argument is not a string");

		string intervset_out = Rf_isNull(_intervals_set_out) ? "" : CHAR(STRING_ELT(_intervals_set_out, 0));
		IntervUtils iu(_envir);
		iu.set_record_func("gscreen");
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals1d->unify_overlaps();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		// Enable sub-chromosome range splitting when the iterator is explicit (not NULL)
		// and results are not being saved to intervals.set.out, following the same
		// safety guards as gextract. This allows large chromosomes (e.g. hg38 chr1, 249Mb)
		// to be split across multiple worker processes for better parallel efficiency.
		bool allow_range_split = !Rf_isNull(_iterator_policy) && intervset_out.empty();
		int num_kids = iu.prepare4multitasking(_expr, intervals1d, intervals2d, _iterator_policy, _band, allow_range_split);

		if (!num_kids)
			rreturn(R_NilValue);

		if (num_kids == 1)
			throw rdb::SingleShard();

		GIntervals res_intervals1d;
		GIntervals2D res_intervals2d;
		bool is_1d_iterator = iu.is_1d_iterator(_expr, intervals1d, intervals2d, _iterator_policy);
		set_screen_record_bytes(iu, is_1d_iterator);
		vector<GIntervalsBigSet1D::ChromStat> chromstats1d;
		GIntervalsMeta2D::ChromStats2D chromstats2d;
		// Estimate number of records to cap shared-memory allocation size
		uint64_t base_estimated_records = estimate_records_for_expr(iu, _expr, intervals1d, intervals2d, _iterator_policy, _band);
		double max_records_factor = iu.get_multitask_max_records_factor();
		uint64_t estimated_records = inflate_estimated_records(iu, base_estimated_records, max_records_factor);

		if (!intervset_out.empty()) {
			if (is_1d_iterator)
				GIntervalsBigSet1D::begin_save(intervset_out.c_str(), iu, chromstats1d);
			else {
				GIntervalsBigSet2D::begin_save(intervset_out.c_str(), iu, chromstats2d);
				chromstats2d.set_max_pairs(intervals2d ? (size_t)intervals2d->num_chrom_pairs() : 0);
			}
		}

		bool do_child = false;
		for (;;) {
			try {
				if (intervset_out.empty()) {
					if (estimated_records > 0) {
						do_child = iu.distribute_task(0,
													  (is_1d_iterator ? sizeof(GInterval) : sizeof(GInterval2D)),
													  rdb::MT_MODE_MMAP,
													  estimated_records);
					} else {
						do_child = iu.distribute_task(0,
													  (is_1d_iterator ? sizeof(GInterval) : sizeof(GInterval2D)));
					}
				} else {
					do_child = iu.distribute_task(is_1d_iterator ?
												  sizeof(GIntervalsBigSet1D::ChromStat) * chromstats1d.size() :
												  GIntervalsMeta2D::ChromStats2D::max_pairs_bytes(chromstats2d.max_pairs()),
												  0);
				}
				break;
			} catch (TGLException &e) {
				string msg(e.msg());
				if (msg.find("Failed to allocate shared memory") != string::npos) {
					if (base_estimated_records > 0 && max_records_factor > 1.0) {
						max_records_factor = max(1.0, max_records_factor / 2.0);
						estimated_records = inflate_estimated_records(iu, base_estimated_records, max_records_factor);
						continue;
					}
					// Hand the serial run to the SingleShard tail below. Calling C_gscreen()
					// from here would run it while this frame still holds its RdbInitializer,
					// and an error inside it would longjmp past our destructor (see
					// rdb::SingleShard). A kid must never return to R, so it falls through to
					// the rethrow and reports through the outer catch instead.
					if (!RdbInitializer::is_kid())
						throw rdb::SingleShard();
				}
				throw;
			}
		}

		if (do_child)
		{ // child process
			TrackExprScanner scanner(iu);

			scanner.begin(_expr, iu.get_kid_intervals1d(), iu.get_kid_intervals2d(), _iterator_policy, _band);

			if (scanner.get_iterator()->is_1d()) {
				GInterval interval(-1, -1, -1, -1);

				for (; !scanner.isend(); scanner.next()) {
					if (scanner.last_logical(0) == 1) {
						const GInterval &last_interval = scanner.last_interval1d();

						if (interval.end != last_interval.start || interval.chromid != last_interval.chromid) {
							if (interval.start != -1)
								gscreen_add_interval2res(interval, res_intervals1d, intervset_out, chromstats1d, iu);
							interval = last_interval;
						} else
							interval.end = last_interval.end;
					} else if (interval.start != -1) { // result can be false or NA (in case that one of the arguments is NA or NaN)
						gscreen_add_interval2res(interval, res_intervals1d, intervset_out, chromstats1d, iu);
						interval.start = -1;
					}
				}

				if (interval.start != -1)
					gscreen_add_interval2res(interval, res_intervals1d, intervset_out, chromstats1d, iu);

				// pack the result into shared memory
				if (intervset_out.empty()) {
					uint64_t num_intervals = res_intervals1d.size();
					void *result = allocate_res(num_intervals);

					if (num_intervals)
						pack_data(result, res_intervals1d.front(), num_intervals);
				} else {
					if (res_intervals1d.size())
						GIntervalsBigSet1D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervals1d, iu, chromstats1d);

					void *ptr = allocate_res(0);
					pack_data(ptr, chromstats1d.front(), chromstats1d.size());
				}
			} else {
				for (; !scanner.isend(); scanner.next()) {
					if (scanner.last_logical(0) == 1)
						gscreen_add_interval2res(scanner.last_interval2d(), res_intervals2d, intervset_out, chromstats2d, iu);
				}

				// pack the result into shared memory
				if (intervset_out.empty()) {
					uint64_t num_intervals = res_intervals2d.size();
					void *result = allocate_res(num_intervals);

					if (num_intervals)
						pack_data(result, res_intervals2d.front(), num_intervals);
				} else {
					if (res_intervals2d.size())
						GIntervalsBigSet2D::save_chrom_plain_intervals(intervset_out.c_str(), res_intervals2d, iu, chromstats2d);

					void *ptr = allocate_res(0);
					chromstats2d.pack(ptr);
				}
			}
		} else { // parent process
			if (intervset_out.empty()) {
				GIntervals out_intervals1d;
				GIntervals2D out_intervals2d;

				uint64_t total_intervals = 0;
				for (int i = 0; i < get_num_kids(); ++i)
					total_intervals += get_kid_res_size(i);
				if (is_1d_iterator)
					out_intervals1d.reserve(total_intervals);
				else
					out_intervals2d.reserve(total_intervals);

				// collect results from kids
				for (int i = 0; i < get_num_kids(); ++i) {
					void *ptr = get_kid_res(i);
					uint64_t num_intervals = get_kid_res_size(i);

					if (!num_intervals)
						continue;

					if (is_1d_iterator) {
						out_intervals1d.insert(out_intervals1d.end(), (GInterval *)ptr, (GInterval *)ptr + num_intervals);
						free_kid_res(ptr, (GInterval *)ptr + num_intervals);
					} else {
						out_intervals2d.insert(out_intervals2d.end(), (GInterval2D *)ptr, (GInterval2D *)ptr + num_intervals);
						free_kid_res(ptr, (GInterval2D *)ptr + num_intervals);
					}
				}

				if (!out_intervals1d.empty()) {
					// Merge abutting intervals at sub-chromosome split boundaries.
					// Children coalesce adjacent matching bins independently, so intervals
					// that span a split point come back as two touching intervals.
					if (allow_range_split)
						out_intervals1d.unify_overlaps(true);
					rreturn(iu.convert_intervs(&out_intervals1d));
				}

				if (!out_intervals2d.empty()) 
					rreturn(iu.convert_intervs(&out_intervals2d));
			} else {
				vector<GIntervalsBigSet1D::ChromStat> kid_chromstats1d(chromstats1d.size());
				GIntervalsMeta2D::ChromStats2D kid_chromstats2d;

				// collect results from kids
				for (int i = 0; i < get_num_kids(); ++i) {
					void *ptr = get_kid_res(i);

					if (is_1d_iterator) {
						unpack_data(ptr, kid_chromstats1d.front(), kid_chromstats1d.size());
						for (vector<GIntervalsBigSet1D::ChromStat>::const_iterator istat = kid_chromstats1d.begin(); istat < kid_chromstats1d.end(); ++istat) {
							if (istat->size)
								chromstats1d[istat - kid_chromstats1d.begin()] = *istat;
						}
					} else {
						kid_chromstats2d.clear();
						kid_chromstats2d.unpack(ptr);
						chromstats2d.merge(kid_chromstats2d);
					}
				}

				// finish saving (write meta)
				if (is_1d_iterator)
					GIntervalsBigSet1D::end_save_plain_intervals(intervset_out.c_str(), iu, chromstats1d);
				else
					GIntervalsBigSet2D::end_save_plain_intervals(intervset_out.c_str(), iu, chromstats2d);
			}
		}
	} catch (rdb::SingleShard &) {
		// the serial entry point below re-queues whatever it warrants
		clear_pending_diagnostics(_envir);
		single_shard = true;
	} catch (TGLException &e) {
		// Only the parent may re-run the call serially: returning from a child process
		// hands control back to R inside the fork, and the child then exits through R's
		// own shutdown, deleting the session tempdir out from under the parent.
		// rerror() publishes the message to the parent, which retries. Not for a result over
		// half the job's memory limit: one process may be killed for it.
		if (RdbInitializer::reruns_in_one_process(e.msg())) {
			return C_gscreen(_expr, _intervals, _iterator_policy, _band, _intervals_set_out, _envir);
		}
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}
	// Multitasking is off the table: either the scope fits in a single shard (forking one
	// kid would buy no parallelism, only a fork, a shared-memory segment and a wait) or the
	// shared-memory arena could not be allocated. Run the serial entry point instead - the
	// very path gmultitasking = FALSE takes. This must happen out here, after the try
	// block has destroyed our RdbInitializer (see rdb::SingleShard).
	if (single_shard)
		return C_gscreen(_expr, _intervals, _iterator_policy, _band, _intervals_set_out, _envir);

	rreturn(R_NilValue);
}

}
