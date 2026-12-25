/*
 * GenomeTrackMedian.cpp
 *
 *  Created on: Jun 9, 2010
 *      Author: hoichman
 */

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <cmath>
#include <functional>
#include <queue>
#include <vector>

#include "rdbinterval.h"
#include "rdbutils.h"
#include "BinsManager.h"
#include "CpuCount.h"
#include "GenomeTrack.h"
#include "GIntervalsBigSet1D.h"
#include "GIntervalsBigSet2D.h"
#include "StreamSampler.h"
#include "StreamPercentiler.h"
#include "TrackExpressionCartesianGridIterator.h"
#include "TrackExpressionIntervals2DIterator.h"
#include "TrackExpressionTrackRectsIterator.h"
#include "TrackExpressionFixedBinIterator.h"
#include "TrackExpressionScanner.h"

using namespace std;
using namespace rdb;

struct Percentile {
	double    percentile;
	int64_t   index;
	bool      estimation;

	Percentile() {}
	Percentile(double _percentile, int64_t _index) : percentile(_percentile), index(_index) {}

	bool operator<(const Percentile &p) const { return percentile < p.percentile; }
};

// Write into buf the shortest decimal string that round-trips v, so nearby
// percentiles don't collapse to the same column name the way a fixed "%g"
// (6 significant digits) would (e.g. 0.123456789 and 0.1234567891 both ->
// "0.123457", and 0.9999999 -> "1" colliding with the 1.0 quantile).
static void format_percentile(char *buf, size_t bufsize, double v)
{
	for (int prec = 1; prec <= 17; ++prec) {
		snprintf(buf, bufsize, "%.*g", prec, v);
		if (strtod(buf, NULL) == v)
			return;
	}
}

static SEXP build_rintervals_quantiles(GIntervalsFetcher1D *out_intervals1d, GIntervalsFetcher2D *out_intervals2d,
									   const vector<Percentile> &percentiles, const vector<double> &quantiles,
									   IntervUtils &iu, bool use_original_index)
{
	SEXP answer;
	unsigned num_interv_cols;
	uint64_t num_intervs;
	unsigned protect_mark = protect_depth();

	if (out_intervals1d) {
		num_interv_cols = GInterval::NUM_COLS;
		answer = iu.convert_intervs(out_intervals1d, num_interv_cols + percentiles.size(), false, use_original_index);
		num_intervs = out_intervals1d->size();
	} else {
		num_interv_cols = GInterval2D::NUM_COLS;
		answer = iu.convert_intervs(out_intervals2d, num_interv_cols + percentiles.size(), false, use_original_index);
		num_intervs = out_intervals2d->size();
	}

    for (unsigned ipercentile = 0; ipercentile < percentiles.size(); ++ipercentile) {
        SEXP percentile_vals;
        percentile_vals = rprotect_ptr(RSaneAllocVector(REALSXP, num_intervs));
		// 0.0 for a zero of either sign, as gquantiles gives it
		for (uint64_t iinterv = 0; iinterv < num_intervs; ++iinterv) {
			double v = quantiles[iinterv * percentiles.size() + ipercentile];
			REAL(percentile_vals)[iinterv] = v == 0 ? 0. : v;
		}
		SET_VECTOR_ELT(answer, num_interv_cols + ipercentile, percentile_vals);
	}

    SEXP colnames = rprotect_ptr(Rf_getAttrib(answer, R_NamesSymbol));

	for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
		char buf[100];

		format_percentile(buf, sizeof(buf), ip->percentile);
		SET_STRING_ELT(colnames, num_interv_cols + ip->index, Rf_mkChar(buf));
	}

	// Keep "answer" (protected first by convert_intervs) and drop the scratch this
	// function added on top - all of it is reachable from "answer" now. The
	// intervals.set.out path calls this once per contig, so anything left here
	// accumulates on R's 50,000-slot protect stack.
	runprotect_to(protect_mark + 1);
    return answer;
}

bool calc_medians(StreamPercentiler<double> &sp, vector<Percentile> &percentiles, vector<double> &medians, uint64_t offset)
{
	bool estimated_results = false;

	offset *= percentiles.size();
	if (sp.stream_size()) {
		for (vector<Percentile>::iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			medians[offset + ip->index] = sp.get_percentile(ip->percentile, ip->estimation);
			if (ip->estimation)
				estimated_results = true;
		}

		for (vector<Percentile>::iterator ip = percentiles.begin() + 1; ip != percentiles.end(); ++ip) {
			if (ip->estimation)
				medians[offset + ip->index] = max(medians[offset + ip->index], medians[offset + (ip - 1)->index]);
		}
		for (vector<Percentile>::reverse_iterator ip = percentiles.rbegin() + 1; ip != percentiles.rend(); ++ip) {
			if (ip->estimation)
				medians[offset + ip->index] = min(medians[offset + ip->index], medians[offset + (ip - 1)->index]);
		}
	} else {
		for (vector<Percentile>::iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip)
			medians[offset + ip->index] = numeric_limits<double>::quiet_NaN();
	}
	return estimated_results;
}

// iu.estimate_num_bins(), under the memory limit of a job also for the bins of the track, when no iterator is given
static uint64_t estimate_num_values(IntervUtils &iu, SEXP expr, GIntervalsFetcher1D *intervals1d, GIntervalsFetcher2D *intervals2d, SEXP iterator_policy, SEXP band)
{
	uint64_t num_bins = iu.estimate_num_bins(iterator_policy, intervals1d, intervals2d);

	if (!num_bins && iu.memory_budget()) {
		TrackExprScanner scanner(iu);
		TrackExpressionIteratorBase *expr_itr = scanner.create_expr_iterator(expr, intervals1d, intervals2d, iterator_policy, band, true);
		if (auto *bin_itr = dynamic_cast<TrackExpressionFixedBinIterator *>(expr_itr)) {
			SEXP binsize = rprotect_ptr(Rf_ScalarReal((double)bin_itr->get_bin_size()));
			num_bins = iu.estimate_num_bins(binsize, intervals1d, intervals2d);
			runprotect(1);
		}
	}
	return num_bins;
}

// What the warning of approximate quantiles says of the limit
static const char *sampling_limit_note(bool bounded_by_memory)
{
	return bounded_by_memory ? "(The samples were bounded by the memory limit of the job, at most gmax.mem.usage)" :
		"(The limit can be controlled by gmax.data.size limit)";
}

// What an interval of gintervals.quantiles takes at the peak of the call beside its values: the quantiles while they
// are computed and copied, and the data frame; in several processes also the quantiles handed over and the kids'
// intervals, whose vectors double as they grow. Measured with 3 percentiles in 1D: 74 bytes in one process, 136 in 4.
static uint64_t interv_quantiles_bytes(bool is_1d, uint64_t num_percentiles, bool multitask)
{
	const uint64_t row_bytes = is_1d ? IntervalConverter::INTERV1D_ROW_BYTES : IntervalConverter::INTERV2D_ROW_BYTES;
	return row_bytes + sizeof(double) + 2 * num_percentiles * sizeof(double) + (multitask ? (num_percentiles + 1) * sizeof(double) + 2 * (is_1d ? sizeof(GInterval) : sizeof(GInterval2D)) : 0);
}

static void set_interv_quantiles_record_bytes(IntervUtils &iu, bool is_1d, uint64_t num_percentiles, bool multitask)
{
	iu.set_record_bytes("gintervals.quantiles", interv_quantiles_bytes(is_1d, num_percentiles, multitask), "intervals");
}

// The most values of an interval that each of num_processes processes keeps: 8 bytes each beside the results
static uint64_t max_interv_sample_size(IntervUtils &iu, uint64_t num_intervals, uint64_t num_percentiles, uint64_t num_processes)
{
	const uint64_t other = num_intervals * interv_quantiles_bytes(true, num_percentiles, num_processes > 1);
	return iu.max_sample_size(sizeof(double), num_processes, other);
}

extern "C" {

SEXP C_gquantiles(SEXP _intervals, SEXP _expr, SEXP _percentiles, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track argument is not a string");

		if (!is_num_vector(_percentiles) || Rf_length(_percentiles) < 1)
			verror("Percentile argument is not a vector of numbers");

		vector<Percentile> percentiles(Rf_length(_percentiles));
		for (int64_t i = 0; i < Rf_length(_percentiles); ++i)
			percentiles[i] = Percentile(num_elt(_percentiles, i), i);
		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			if (!(ip->percentile >= 0 && ip->percentile <= 1))
				verror("Percentile (%g) is not in [0, 1] range\n", ip->percentile);
		}
		sort(percentiles.begin(), percentiles.end());

		IntervUtils iu(_envir);
		iu.set_record_func("gquantiles");
		TrackExprScanner scanner(iu);
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals1d->unify_overlaps();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		// Under the memory limit of a job, as many values as fit, in a vector of that size from the start: 8
		// bytes a value, 16 while the vector grows
		uint64_t sampling_buf_size = iu.max_sample_size(sizeof(double));
		const bool bounded_by_memory = sampling_buf_size < iu.get_max_data_size();
		uint64_t estimated_bins = estimate_num_values(iu, _expr, intervals1d, intervals2d, _iterator_policy, _band);
		if (estimated_bins > 0 && estimated_bins < sampling_buf_size)
			sampling_buf_size = estimated_bins;
		StreamPercentiler<double> sp(sampling_buf_size, iu.get_quantile_edge_data_size(), iu.get_quantile_edge_data_size());
		if (iu.memory_budget())
			sp.samples_mutable().reserve(sampling_buf_size);

		for (scanner.begin(_expr, intervals1d, intervals2d, _iterator_policy, _band); !scanner.isend(); scanner.next()) {
			float val = scanner.last_real(0);

			if (!std::isnan(val))
				sp.add(val, r_unif_rand);
		}

		vector<double> medians(percentiles.size(), numeric_limits<float>::quiet_NaN());

		// Fast path: the entire stream fits in the reservoir, so sp.samples()
		// holds every non-NaN value with no sub-sampling. Compute percentiles
		// without the O(N log N) std::sort that StreamPercentiler::get_percentile
		// would otherwise run on first call.
		bool use_nth_element_path = sp.stream_size() > 0 &&
		                            sp.stream_size() <= sp.max_rnd_sampling_buf_size();
		if (use_nth_element_path) {
			vector<double> &samples = sp.samples_mutable();
			uint64_t N = samples.size();

			// Target ranks (i1, i2 pairs from linear interpolation), unique sorted ascending.
			vector<uint64_t> targets;
			targets.reserve(percentiles.size() * 2);
			for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
				double pct = max(0.0, min(1.0, ip->percentile));
				double idx = (double)(N - 1) * pct;
				targets.push_back((uint64_t)floor(idx));
				targets.push_back((uint64_t)ceil(idx));
			}
			sort(targets.begin(), targets.end());
			targets.erase(unique(targets.begin(), targets.end()), targets.end());

			vector<double> values_at_targets(targets.size());

			// nth_element-on-suffix is O(k * N) on average; std::sort is O(N log N).
			// Crossover at k ≈ log2(N). Above the crossover (e.g. .gtrack.prepare.pvals
			// asks for ~12k percentiles, ~24k unique target ranks), one sort is
			// far cheaper than k incremental partitions. For typical 21-percentile
			// gquantiles calls the suffix walk is still ~3x faster than a full sort.
			const size_t log2N = (N <= 2) ? 1 : (size_t)ceil(log2((double)N));
			const size_t crossover = max<size_t>(64, 2 * log2N);

			if (targets.size() <= crossover) {
				// Walk targets in ascending order, partitioning only the unconsumed
				// suffix each time. After nth_element on [prev_end, end) at rank r,
				// samples[r] is the r-th smallest globally and the suffix
				// (r, end) is bounded below by it, so the next nth_element starts
				// at r+1 instead of begin.
				uint64_t prev_end = 0;
				for (size_t t = 0; t < targets.size(); ++t) {
					uint64_t r = targets[t];
					nth_element(samples.begin() + prev_end, samples.begin() + r, samples.end());
					values_at_targets[t] = samples[r];
					prev_end = r + 1;
				}
			} else {
				sort(samples.begin(), samples.end());
				for (size_t t = 0; t < targets.size(); ++t)
					values_at_targets[t] = samples[targets[t]];
			}

			for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
				double pct = max(0.0, min(1.0, ip->percentile));
				double idx = (double)(N - 1) * pct;
				uint64_t i1 = (uint64_t)floor(idx);
				uint64_t i2 = (uint64_t)ceil(idx);
				double w = idx - (double)i1;
				auto pos1 = lower_bound(targets.begin(), targets.end(), i1) - targets.begin();
				auto pos2 = lower_bound(targets.begin(), targets.end(), i2) - targets.begin();
				medians[ip->index] = quantile_interpolate(values_at_targets[pos1], values_at_targets[pos2], w);
			}
		} else {
			// Sub-sampling case (stream > reservoir): existing path uses tail
			// buffers (lowest_vals/highest_vals) plus a single sort of the
			// reservoir-sized samples vector inside StreamPercentiler.
			if (calc_medians(sp, percentiles, medians, 0)){
				// Rf_warning() is unsafe here (see add_pending_diagnostic for why): the text
				// is queued and .gcall() raises it once the call has returned.
				char msg[1000];
				snprintf(msg, sizeof(msg),
						"Data size (%llu) exceeds the limit (%llu).\n"
						"The data was sampled to fit the limit and the resulted quantiles are hence approximate.\n"
						"%s", (unsigned long long)sp.stream_size(), (unsigned long long)min(iu.get_max_data_size(), iu.max_sample_size(sizeof(double))),
						sampling_limit_note(bounded_by_memory));
				add_pending_diagnostic(iu.get_env(), "warning", msg);
			}
		}

		// assemble the answer
		SEXP answer;
		SEXP colnames;

		answer = rprotect_ptr(RSaneAllocVector(REALSXP, percentiles.size()));
		colnames = rprotect_ptr(RSaneAllocVector(STRSXP, percentiles.size()));

		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			char buf[100];

			// 0.0 for a zero of either sign: which zero a rank holds is arbitrary when the values
			// hold both, and differs between the single-process and the multitask paths
			REAL(answer)[ip->index] = medians[ip->index] == 0 ? 0. : medians[ip->index];

			format_percentile(buf, sizeof(buf), ip->percentile);
			SET_STRING_ELT(colnames, ip->index, Rf_mkChar(buf));
		}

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

SEXP gquantiles_multitask(SEXP _intervals, SEXP _expr, SEXP _percentiles, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	bool single_shard = false;

	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track argument is not a string");

		if (!is_num_vector(_percentiles) || Rf_length(_percentiles) < 1)
			verror("Percentile argument is not a vector of numbers");

		vector<Percentile> percentiles(Rf_length(_percentiles));
		for (int64_t i = 0; i < Rf_length(_percentiles); ++i)
			percentiles[i] = Percentile(num_elt(_percentiles, i), i);
		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			if (!(ip->percentile >= 0 && ip->percentile <= 1))
				verror("Percentile (%g) is not in [0, 1] range\n", ip->percentile);
		}
		sort(percentiles.begin(), percentiles.end());

		IntervUtils iu(_envir);
		iu.set_record_func("gquantiles");
		TrackExprScanner scanner(iu);
		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals1d->unify_overlaps();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		vector<double> medians(percentiles.size(), numeric_limits<float>::quiet_NaN());

		int num_kids = iu.prepare4multitasking(_expr, intervals1d, intervals2d, _iterator_policy, _band);

		if (num_kids == 1)
			throw rdb::SingleShard();

		if (num_kids) {
			// Each kid hands over its values, up to gmax.data.size of them, so that values are sampled only
			// when all the kids' together exceed gmax.data.size, as in one process. Where they may take more
			// memory than there is (ram_values), a kid hands over at most its share of that. Without a memory
			// limit of the job the share is at least that of gmax.data.size where shared memory for it can be
			// mapped; under one, memory comes first.
			const uint64_t max_data_size = iu.get_max_data_size();
			const uint64_t fixed_bytes = 4 * sizeof(uint64_t) + 2 * iu.get_quantile_edge_data_size() * sizeof(double);
			const uint64_t estimated_bins = estimate_num_values(iu, _expr, intervals1d, intervals2d, _iterator_policy, _band);
			uint64_t kid_share = iu.get_kid_buf_size(num_kids, num_kids, sizeof(double), fixed_bytes,
													 estimated_bins ? estimated_bins : numeric_limits<uint64_t>::max());
			uint64_t ram_values = iu.get_ram_shm_size() / sizeof(double);
			// The most values the scan can give, 0 if not known: a track's own iterator gives at most one per bp
			uint64_t max_values = estimated_bins;
			if (!max_values && Rf_isNull(_iterator_policy)) {
				for (intervals1d->begin_iter(); !intervals1d->isend(); intervals1d->next())
					max_values += intervals1d->cur_interval().range();
			}

			if (process_memory_limit()) {
				// A value takes 8 bytes in the kid, whose vector has its size from the start, and 8 in the
				// shared memory, which does not get more than its part of the limit (get_ram_shm_size()) beside
				// the kids' fixed-size parts
				const uint64_t shm_size = iu.get_ram_shm_size(), fixed_size = num_kids * (fixed_bytes + 2 * sizeof(uint64_t));
				ram_values = shm_size > fixed_size ? (shm_size - fixed_size) / 2 / sizeof(double) : num_kids;
				if (iu.memory_budget()) {
					// (with the default gmax.mem.usage the shared memory has the place for half the budget)
					if (shm_size > fixed_size)
						ram_values = (shm_size - fixed_size) / sizeof(double);
					ram_values = min(ram_values, iu.memory_budget() / (2 * sizeof(double)));
				}
			}

			const bool all_fit = (max_values && max_values <= ram_values) || max_data_size <= ram_values / num_kids;
			// Values that fit in the memory of one process only are read in one
			if (iu.memory_budget() && !all_fit && estimated_bins && estimated_bins <= iu.memory_budget() / sizeof(double))
				throw rdb::SingleShard();

			uint64_t kid_rnd_sampling_buf_size = max_data_size;
			vector<double> kids_scope_share;
			if (!all_fit) {
				if (process_memory_limit()) {
					kids_scope_share = iu.get_kids_scope_share();
					kid_share = min(max_data_size, max((uint64_t)(ram_values * *max_element(kids_scope_share.begin(), kids_scope_share.end())), (uint64_t)1));
					kid_rnd_sampling_buf_size = kid_share;
				} else
					kid_rnd_sampling_buf_size = min(max_data_size, max(ram_values / num_kids, kid_share));
			}
			if (estimated_bins)
				kid_rnd_sampling_buf_size = min(kid_rnd_sampling_buf_size, estimated_bins);
			const bool bounded_by_ram = process_memory_limit() ? !all_fit && ram_values < max_data_size :
				kid_rnd_sampling_buf_size < max_data_size / num_kids && kid_rnd_sampling_buf_size != estimated_bins;

			const uint64_t kid_lowest_vals_buf_size = iu.get_quantile_edge_data_size();
			const uint64_t kid_highest_vals_buf_size = iu.get_quantile_edge_data_size();

			// A kid's result: the sizes of its stream, sample, lowest and highest values, then the values
			auto distribute = [&]() {
				uint64_t max_records;
				if (__builtin_mul_overflow(kid_rnd_sampling_buf_size, (uint64_t)num_kids, &max_records))
					max_records = numeric_limits<uint64_t>::max();
				// when the kids' buffers together are larger than this, the values are known to fit into it
				max_records = min(max_records, process_memory_limit() && !all_fit ? max(ram_values, (uint64_t)num_kids) : max(ram_values, kid_share * num_kids));
				return iu.distribute_task(4 * sizeof(uint64_t) + (kid_lowest_vals_buf_size + kid_highest_vals_buf_size) * sizeof(double),
										  sizeof(double), rdb::MT_MODE_MMAP, max_records, num_kids);
			};
			bool is_kid;
			try {
				is_kid = distribute();
			} catch (TGLException &e) {
				// a host that cannot map that much: the kids share gmax.data.size
				if (kid_rnd_sampling_buf_size <= kid_share || !strstr(e.msg(), "Failed to allocate shared memory"))
					throw;
				kid_rnd_sampling_buf_size = kid_share;
				is_kid = iu.distribute_task(4 * sizeof(uint64_t) +
											(kid_rnd_sampling_buf_size + kid_lowest_vals_buf_size + kid_highest_vals_buf_size) * sizeof(double),
											0);
			}

			if (is_kid)
			{ // child process
				if (!kids_scope_share.empty())
					kid_rnd_sampling_buf_size = min(kid_rnd_sampling_buf_size, max((uint64_t)(kids_scope_share[RdbInitializer::get_kid_idx()] * ram_values), (uint64_t)1));
				StreamPercentiler<double> sp(kid_rnd_sampling_buf_size, kid_lowest_vals_buf_size, kid_highest_vals_buf_size);
				if (iu.memory_budget()) {
					uint64_t num_bins = iu.estimate_num_bins(_iterator_policy, iu.get_kid_intervals1d(), iu.get_kid_intervals2d());
					if (!num_bins)
						num_bins = max_values;    // of all the kids; what is not written takes no memory
					sp.samples_mutable().reserve(num_bins ? min(num_bins, kid_rnd_sampling_buf_size) : kid_rnd_sampling_buf_size);
				}
				TrackExprScanner scanner(iu);

				for (scanner.begin(_expr, iu.get_kid_intervals1d(), iu.get_kid_intervals2d(), _iterator_policy, _band); !scanner.isend(); scanner.next()) {
					float val = scanner.last_real(0);

					if (!std::isnan(val))
						sp.add(val, r_unif_rand);
				}

				// Sort kid sample buffer in place so the parent can perform a
				// k-way merge instead of one giant single-threaded sort over
				// all kids' values (which on a dense binsize=1 mm10 track is
				// ~21 GB of doubles and was the cause of multi-minute hangs).
				// Each kid sorts ~max_reservoir/num_kids elements in parallel.
				// A sample needs no order: the parent sorts what it takes of it.
				if (sp.stream_size() <= sp.max_rnd_sampling_buf_size())
					sort(sp.samples_mutable().begin(), sp.samples_mutable().end());

				uint64_t kid_stream_size = sp.stream_size();
				uint64_t kid_samples_size = sp.samples().size();
				void *result = allocate_res(kid_samples_size);
				uint64_t kid_lowest_vals_size = sp.lowest_vals().size();
				uint64_t kid_highest_vals_size = sp.highest_vals().size();
				pack_data(result, kid_stream_size, 1);
				pack_data(result, kid_samples_size, 1);
				pack_data(result, kid_lowest_vals_size, 1);
				pack_data(result, kid_highest_vals_size, 1);
				pack_data(result, sp.samples().front(), kid_samples_size);
				pack_data(result, sp.lowest_vals().front(), kid_lowest_vals_size);
				pack_data(result, sp.highest_vals().front(), kid_highest_vals_size);

				rreturn(R_NilValue);
			} else { // parent process
				uint64_t stream_size = 0;
				vector<uint64_t> kids_stream_size(get_num_kids());
				vector<uint64_t> kids_samples_size(get_num_kids());
				vector<uint64_t> kids_lowest_vals_size(get_num_kids());
				vector<uint64_t> kids_highest_vals_size(get_num_kids());
				vector<double *> kids_vals(get_num_kids());
				vector<double> samples;
				vector<double> highest_vals;
				vector<double> lowest_vals;
				double min_sampling_rate = 1;

				// collect results from kids
				for (int i = 0; i < get_num_kids(); ++i) {
					void *result = get_kid_res(i);
					unpack_data(result, kids_stream_size[i], 1);
					unpack_data(result, kids_samples_size[i], 1);
					unpack_data(result, kids_lowest_vals_size[i], 1);
					unpack_data(result, kids_highest_vals_size[i], 1);
					kids_vals[i] = (double *)result;

					if (kids_stream_size[i]) {
						min_sampling_rate = min(min_sampling_rate, kids_samples_size[i] / (double)kids_stream_size[i]);
						stream_size += kids_stream_size[i];
					}
				}

				// more values than one process holds: thinned to as many
				if (stream_size > max_data_size)
					min_sampling_rate = min(min_sampling_rate, max_data_size / (double)stream_size);

				// Fast path: if nothing is sub-sampled (min_sampling_rate == 1), every
				// non-NaN value in the stream is present in some kid's samples
				// buffer, and each kid has already sorted its buffer in-place
				// inside shared memory. We can compute exact percentiles from
				// the per-kid sorted runs without ever
				// materialising a single concatenated samples vector. This
				// avoids both the giant std::vector::insert reallocations
				// (~21 GB on dense binsize=1 mm10) and the single-threaded
				// std::sort over all values that previously dominated wall
				// time.
				if (min_sampling_rate >= 1.0) {
					struct Run { const double *cur; const double *end; };
					vector<Run> runs;
					runs.reserve(get_num_kids());
					for (int i = 0; i < get_num_kids(); ++i) {
						if (!kids_samples_size[i]) continue;
						const double *base = kids_vals[i];
						runs.push_back({base, base + kids_samples_size[i]});
					}

					// Targets are the (index1, index2) pairs needed by linear
					// interpolation in StreamPercentiler::get_percentile, in
					// strictly ascending unique order.
					vector<uint64_t> targets;
					targets.reserve(percentiles.size() * 2);
					if (stream_size > 0) {
						for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
							double pct = max(0.0, min(1.0, ip->percentile));
							double idx = (double)(stream_size - 1) * pct;
							targets.push_back((uint64_t)floor(idx));
							targets.push_back((uint64_t)ceil(idx));
						}
						sort(targets.begin(), targets.end());
						targets.erase(unique(targets.begin(), targets.end()), targets.end());
					}

					// The value of rank t (0-based) in the merged order is the smallest value v with at
					// least t + 1 values <= v. It is found by bisection over the doubles in their bit
					// order (key_of maps a double to an unsigned integer in the same order as the values),
					// counting the values <= a candidate with one binary search per run: about
					// 64 * K * log(N / K) comparisons per target for K runs of N values in all, where a
					// k-way merge pops every rank up to the largest target (~2.6e9 for a 1 bp genome).
					auto key_of = [](double d) {
						uint64_t u;
						memcpy(&u, &d, sizeof(u));
						return (u >> 63) ? ~u : (u | (1ULL << 63));
					};
					auto val_of = [](uint64_t k) {
						uint64_t u = (k >> 63) ? (k & ~(1ULL << 63)) : ~k;
						double d;
						memcpy(&d, &u, sizeof(d));
						return d;
					};
					auto count_le = [&runs](double v) {
						uint64_t c = 0;
						for (const Run &rn : runs)
							c += upper_bound(rn.cur, rn.end, v) - rn.cur;
						return c;
					};

					vector<double> values_at_targets;
					values_at_targets.reserve(targets.size());
					if (!runs.empty()) {
						double vmin = *runs[0].cur, vmax = runs[0].end[-1];
						for (const Run &rn : runs) {
							vmin = min(vmin, *rn.cur);
							vmax = max(vmax, rn.end[-1]);
						}
						for (uint64_t t : targets) {
							uint64_t lo = key_of(vmin), hi = key_of(vmax);
							while (lo < hi) {
								uint64_t mid = lo + (hi - lo) / 2;
								if (count_le(val_of(mid)) >= t + 1)
									hi = mid;
								else
									lo = mid + 1;
							}
							// (a zero rank comes out as -0.0, which precedes 0.0 in the bit order; the
							// answer gives every zero as 0.0)
							values_at_targets.push_back(val_of(lo));
						}
					}

					// Linear interpolation between (index1, index2) per percentile,
					// matching StreamPercentiler::get_percentile semantics.
					for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
						if (stream_size == 0) {
							medians[ip->index] = numeric_limits<double>::quiet_NaN();
							continue;
						}
						double pct = max(0.0, min(1.0, ip->percentile));
						double idx = (double)(stream_size - 1) * pct;
						uint64_t i1 = (uint64_t)floor(idx);
						uint64_t i2 = (uint64_t)ceil(idx);
						double w = idx - (double)i1;
						auto pos1 = lower_bound(targets.begin(), targets.end(), i1) - targets.begin();
						auto pos2 = lower_bound(targets.begin(), targets.end(), i2) - targets.begin();
						medians[ip->index] = quantile_interpolate(values_at_targets[pos1], values_at_targets[pos2], w);
					}
				} else {
					// Sub-sampling path: the kids' values exceed gmax.data.size, or a
					// kid's exceeded its reservoir and it holds a thinned random subset
					// plus actual tail values in lowest_vals/highest_vals. Pre-reserve the parent
					// samples vector to avoid the O(N) reallocations that
					// previously dominated the merge alongside the sort.
					uint64_t expected_samples = 0;
					for (int i = 0; i < get_num_kids(); ++i) {
						if (!kids_stream_size[i]) continue;
						double kid_sampling_rate = kids_samples_size[i] / (double)kids_stream_size[i];
						if (kid_sampling_rate == min_sampling_rate)
							expected_samples += kids_samples_size[i];
						else
							expected_samples += (uint64_t)((double)kids_samples_size[i] * (min_sampling_rate / kid_sampling_rate) * 1.05) + 16;
					}
					samples.reserve(expected_samples);

					for (int i = 0; i < get_num_kids(); ++i) {
						if (!kids_stream_size[i])
							continue;

						double *kid_samples = kids_vals[i];
						double *kid_lowest_vals = kid_samples + kids_samples_size[i];
						double *kid_highest_vals = kid_lowest_vals + kids_lowest_vals_size[i];
						double kid_sampling_rate = kids_samples_size[i] / (double)kids_stream_size[i];

						if (kid_sampling_rate == min_sampling_rate)
							samples.insert(samples.end(), kid_samples, kid_samples + kids_samples_size[i]);
						else {
							double sampling_ratio = min_sampling_rate / kid_sampling_rate;
							for (uint64_t j = 0; j < kids_samples_size[i]; ++j) {
								if (r_unif_rand() < sampling_ratio)
									samples.push_back(kid_samples[j]);
							}
						}

						// A kid that did not sample has all its values in its samples, sorted ascending:
						// its lowest values are their prefix and its highest their suffix
						if (kids_lowest_vals_size[i])
							lowest_vals.insert(lowest_vals.end(), kid_lowest_vals, kid_lowest_vals + kids_lowest_vals_size[i]);
						else
							lowest_vals.insert(lowest_vals.end(), kid_samples, kid_samples + min(kids_samples_size[i], kid_lowest_vals_buf_size));

						if (kids_highest_vals_size[i])
							highest_vals.insert(highest_vals.end(), kid_highest_vals, kid_highest_vals + kids_highest_vals_size[i]);
						else
							highest_vals.insert(highest_vals.end(),
							                    kid_samples + kids_samples_size[i] - min(kids_samples_size[i], kid_highest_vals_buf_size),
							                    kid_samples + kids_samples_size[i]);
					}

					// a gmax.data.size of a few values may leave none
					for (int i = 0; samples.empty(); ++i) {
						if (kids_samples_size[i])
							samples.push_back(kids_vals[i][0]);
					}

					// Only kid_lowest_vals_buf_size of all lowest values are really the lowest
					// among all the samples - but the kids together may have handed over fewer
					// than that, whenever gquantile.edge.data.size exceeds what the whole stream
					// can supply (each kid's tail buffer holds at most its own stream size).
					// Both the partial_sort middle and the resize must therefore be clamped to
					// what was actually gathered: an unclamped middle makes make_heap() run past
					// the end of the vector (silently reading and reordering whatever follows
					// within the allocation, and corrupting the heap once it leaves it), and an
					// unclamped resize pads the tail buffer with zeroes that then sort to the
					// front and are handed back as the low quantiles.
					uint64_t num_lowest_vals = min(kid_lowest_vals_buf_size, (uint64_t)lowest_vals.size());
					partial_sort(lowest_vals.begin(), lowest_vals.begin() + num_lowest_vals, lowest_vals.end(), less<double>());
					lowest_vals.resize(num_lowest_vals);

					uint64_t num_highest_vals = min(kid_highest_vals_buf_size, (uint64_t)highest_vals.size());
					partial_sort(highest_vals.begin(), highest_vals.begin() + num_highest_vals, highest_vals.end(), greater<double>());
					highest_vals.resize(num_highest_vals);

					StreamPercentiler<double> sp;
					sp.init_with_swap(stream_size, samples, lowest_vals, highest_vals);

					// calculate the percentiles
					if (calc_medians(sp, percentiles, medians, 0))
						add_pending_diagnostic(iu.get_env(), "warning",
								bounded_by_ram ?
								(process_memory_limit() ?
								"The data was sampled to fit the limit and the resulted quantiles are hence approximate.\n"
								"(The samples were bounded by the memory limit of the job, at most gmax.mem.usage)" :
								"The data was sampled to fit the limit and the resulted quantiles are hence approximate.\n"
								"(gmax.data.size allows more values than shared memory can be allocated for, so the samples were bounded by half the RAM, at most gmax.mem.usage)") :
								"The data was sampled to fit the limit and the resulted quantiles are hence approximate.\n"
								"(The limit can be controlled by gmax.data.size limit)");
				}
			}
		}

		// assemble the answer
		SEXP answer;
		SEXP colnames;

		answer = rprotect_ptr(RSaneAllocVector(REALSXP, percentiles.size()));
		colnames = rprotect_ptr(RSaneAllocVector(STRSXP, percentiles.size()));

		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			char buf[100];

			// 0.0 for a zero of either sign: which zero a rank holds is arbitrary when the values
			// hold both, and differs between the single-process and the multitask paths
			REAL(answer)[ip->index] = medians[ip->index] == 0 ? 0. : medians[ip->index];

			format_percentile(buf, sizeof(buf), ip->percentile);
			SET_STRING_ELT(colnames, ip->index, Rf_mkChar(buf));
		}

		Rf_setAttrib(answer, R_NamesSymbol, colnames);

		runprotect(2);
		rreturn(answer);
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
		return C_gquantiles(_intervals, _expr, _percentiles, _iterator_policy, _band, _envir);

	rreturn(R_NilValue);
}

SEXP gintervals_quantiles(SEXP _intervals, SEXP _expr, SEXP _percentiles, SEXP _iterator_policy, SEXP _band, SEXP _intervals_set_out, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track argument is not a string");

		if (!is_num_vector(_percentiles) || Rf_length(_percentiles) < 1)
			verror("Percentile argument is not a vector of numbers");

		if (!Rf_isNull(_intervals_set_out) && (!Rf_isString(_intervals_set_out) || Rf_length(_intervals_set_out) != 1))
			verror("intervals.set.out argument is not a string");

		vector<Percentile> percentiles(Rf_length(_percentiles));
		uint64_t num_percentiles = percentiles.size();
		for (int64_t i = 0; i < Rf_length(_percentiles); ++i)
			percentiles[i] = Percentile(num_elt(_percentiles, i), i);
		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			if (!(ip->percentile >= 0 && ip->percentile <= 1))
				verror("Percentile (%g) is not in [0, 1] range\n", ip->percentile);
		}
		sort(percentiles.begin(), percentiles.end());

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.quantiles");
		TrackExprScanner scanner(iu);
		int64_t cur_interval_idx = -1;

		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		// estimate_num_bins iterates the scope (begin_iter + run to end), so it must run
		// BEFORE scanner.begin: the scanner's iterator shares this same scope object, and
		// estimating afterwards would leave the scope cursor at end(), silently truncating
		// the scan to the first evaluation buffer (see issue #149).
		uint64_t estimated_bins = iu.estimate_num_bins(_iterator_policy, intervals1d, intervals2d);

		scanner.begin(_expr, intervals1d, intervals2d, _iterator_policy, _band);

		uint64_t num_intervals = scanner.get_iterator()->is_1d() ? intervals1d->size() : intervals2d->size();
		if (!num_intervals)
			return R_NilValue;

		bool do_small_intervset_out = !Rf_isNull(_intervals_set_out) && !iu.needs_bigset(num_intervals);
		bool do_big_intervset_out = !Rf_isNull(_intervals_set_out) && !do_small_intervset_out;
		string intervset_out = Rf_isNull(_intervals_set_out) ? "" : CHAR(STRING_ELT(_intervals_set_out, 0));

		if (dynamic_cast<const TrackExpressionCartesianGridIterator *>(scanner.get_iterator()) ||
			dynamic_cast<const TrackExpressionIntervals2DIterator *>(scanner.get_iterator()) ||
			dynamic_cast<const TrackExpressionTrackRectsIterator *>(scanner.get_iterator()))
			verror("The type of iterator is currently not supported by the function");

		vector<double> medians;
		set_interv_quantiles_record_bytes(iu, scanner.get_iterator()->is_1d(), num_percentiles, false);
		if (!do_big_intervset_out)
			iu.verify_memory(num_intervals);
		uint64_t sampling_buf_size = max_interv_sample_size(iu, num_intervals, num_percentiles, 1);
		const bool bounded_by_memory = sampling_buf_size < iu.get_max_data_size();
		if (estimated_bins > 0 && estimated_bins < sampling_buf_size)
			sampling_buf_size = estimated_bins;
		StreamPercentiler<double> sp(sampling_buf_size, iu.get_quantile_edge_data_size(), iu.get_quantile_edge_data_size());
		if (iu.memory_budget())
			sp.samples_mutable().reserve(sampling_buf_size);
		bool generate_warning = false;
		SEXP answer = R_NilValue;

		if (do_big_intervset_out) {
			vector<GIntervalsBigSet1D::ChromStat> chromstats1d;
			GIntervalsMeta2D::ChromStats2D chromstats2d;
			GInterval last_scope_interval1d;
			GInterval2D last_scope_interval2d;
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
				// Phase 7b: enumerate populated chrom-pairs via the scope's
				// (now sparse) get_next_chroms walker instead of an O(N*N)
				// double loop. This is a no-op on a 100-contig DB but turns
				// a 10^12 probe loop into O(populated_pairs) on a 1M-contig DB.
				{
					int c1 = 0, c2 = 0;
					if (intervals2d->size(0, 0))
						chroms2d.insert(ChromPair(0, 0));
					while (intervals2d->get_next_chroms(&c1, &c2)) {
						if (intervals2d->size(c1, c2))
							chroms2d.insert(ChromPair(c1, c2));
					}
				}
			}

			while (!scanner.isend()) {
				float val = scanner.last_real(0);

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
					medians.resize(size * num_percentiles, numeric_limits<double>::quiet_NaN());
					sp.reset();
				}

				scanner.next();

				if (!std::isnan(val))
					sp.add(val, r_unif_rand);

				// interval has finished => calculate the percentile
				if (cur_interval_idx != scanner.last_scope_idx() || scanner.isend()) {
					generate_warning = calc_medians(sp, percentiles, medians, cur_interval_chrom_idx) | generate_warning;

					if (scanner.get_iterator()->is_1d()) {
						if (scanner.isend() || last_scope_interval1d.chromid != scanner.last_scope_interval1d().chromid) {
							unique_ptr<GIntervalsFetcher1D> out_intervals(intervals1d->create_masked_copy(last_scope_interval1d.chromid));

							SEXP rintervals = build_rintervals_quantiles(out_intervals.get(), NULL, percentiles, medians, iu, false);
							GIntervalsBigSet1D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats1d);
							runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
							chroms1d.erase(last_scope_interval1d.chromid);
							medians.clear();
						}
					} else {
						if (scanner.isend() || !last_scope_interval2d.is_same_chrom(scanner.last_scope_interval2d())) {
							unique_ptr<GIntervalsFetcher2D> out_intervals(
								intervals2d->create_masked_copy(last_scope_interval2d.chromid1(), last_scope_interval2d.chromid2()));

							SEXP rintervals = build_rintervals_quantiles(NULL, out_intervals.get(), percentiles, medians, iu, false);
							GIntervalsBigSet2D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats2d);
							runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
							chroms2d.erase(ChromPair(last_scope_interval2d.chromid1(), last_scope_interval2d.chromid2()));
							medians.clear();
						}
					}
				}
			}

			// finish saving (save skipped scope chromosomes + write meta)
			if (scanner.get_iterator()->is_1d()) {
				for (set<int>::const_iterator ichromid = chroms1d.begin(); ichromid != chroms1d.end(); ++ichromid) {
					unique_ptr<GIntervalsFetcher1D> out_intervals(intervals1d->create_masked_copy(*ichromid));

					int size = intervals1d->size(*ichromid);
					iu.verify_max_data_size(size, "Result", false);
					medians.resize(size * num_percentiles, numeric_limits<double>::quiet_NaN());
					SEXP rintervals = build_rintervals_quantiles(out_intervals.get(), NULL, percentiles, medians, iu, false);
					GIntervalsBigSet1D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats1d);
					runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
					medians.clear();
				}

				GIntervals out_intervals;
				SEXP zeroline = build_rintervals_quantiles(&out_intervals, NULL, percentiles, medians, iu, false);
				GIntervalsBigSet1D::end_save(intervset_out.c_str(), zeroline, iu, chromstats1d);
			} else {
				for (set<ChromPair>::const_iterator ichrompair = chroms2d.begin(); ichrompair != chroms2d.end(); ++ichrompair)  {
					unique_ptr<GIntervalsFetcher2D> out_intervals(intervals2d->create_masked_copy(ichrompair->chromid1, ichrompair->chromid2));

					int size = intervals2d->size(ichrompair->chromid1, ichrompair->chromid2);
					iu.verify_max_data_size(size, "Result", false);
					medians.resize(size * num_percentiles, numeric_limits<double>::quiet_NaN());
					SEXP rintervals = build_rintervals_quantiles(NULL, out_intervals.get(), percentiles, medians, iu, false);
					GIntervalsBigSet2D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats2d);
					runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
					medians.clear();
				}

				GIntervals2D out_intervals;
				SEXP zeroline = build_rintervals_quantiles(NULL, &out_intervals, percentiles, medians, iu, false);
				GIntervalsBigSet2D::end_save(intervset_out.c_str(), zeroline, iu, chromstats2d);
			}
		} else {
			uint64_t orig_scope_idx = 0;

			iu.verify_max_data_size(num_intervals, "Result");
			medians.resize(num_intervals * num_percentiles, numeric_limits<double>::quiet_NaN());

			while (!scanner.isend()) {
				float val = scanner.last_real(0);

				if (cur_interval_idx != scanner.last_scope_idx()) {
					cur_interval_idx = scanner.last_scope_idx();
					orig_scope_idx = scanner.get_iterator()->is_1d() ? iu.get_orig_interv_idx(scanner.last_scope_interval1d()) : iu.get_orig_interv_idx(scanner.last_scope_interval2d());
					sp.reset();
				}

				scanner.next();

				if (!std::isnan(val))
					sp.add(val, r_unif_rand);

				// interval has finished => calculate the percentile
				if (cur_interval_idx != scanner.last_scope_idx() || scanner.isend())
					generate_warning = calc_medians(sp, percentiles, medians, orig_scope_idx) | generate_warning;
			}

			// assemble the answer
			answer = scanner.get_iterator()->is_1d() ?
				build_rintervals_quantiles(intervals1d, NULL, percentiles, medians, iu, true) :
				build_rintervals_quantiles(NULL, intervals2d, percentiles, medians, iu, true);

			if (do_small_intervset_out) {
				string filename = interv2path(iu.get_env(), intervset_out);
				RSaneSerialize(answer, filename.c_str());
				answer = R_NilValue;
			}
		}

		if (generate_warning){
			char msg[1000];
			snprintf(msg, sizeof(msg),
					"Data size in one or more intervals exceeds the limit (%llu).\n"
					"The data was sampled to fit the limit and the resulted quantiles are hence approximate.\n"
					"%s", (unsigned long long)(bounded_by_memory ? sampling_buf_size : iu.get_max_data_size()), sampling_limit_note(bounded_by_memory));
			add_pending_diagnostic(iu.get_env(), "warning", msg);
		}
		
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

SEXP gintervals_quantiles_multitask(SEXP _intervals, SEXP _expr, SEXP _percentiles, SEXP _iterator_policy, SEXP _band, SEXP _intervals_set_out, SEXP _envir)
{
	bool single_shard = false;

	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Track argument is not a string");

		if (!is_num_vector(_percentiles) || Rf_length(_percentiles) < 1)
			verror("Percentile argument is not a vector of numbers");

		if (!Rf_isNull(_intervals_set_out) && (!Rf_isString(_intervals_set_out) || Rf_length(_intervals_set_out) != 1))
			verror("intervals.set.out argument is not a string");

		vector<Percentile> percentiles(Rf_length(_percentiles));
		uint64_t num_percentiles = percentiles.size();
		for (int64_t i = 0; i < Rf_length(_percentiles); ++i)
			percentiles[i] = Percentile(num_elt(_percentiles, i), i);
		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			if (!(ip->percentile >= 0 && ip->percentile <= 1))
				verror("Percentile (%g) is not in [0, 1] range\n", ip->percentile);
		}
		sort(percentiles.begin(), percentiles.end());

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.quantiles");

		GIntervalsFetcher1D *intervals1d = NULL;
		GIntervalsFetcher2D *intervals2d = NULL;
		iu.convert_rintervs(_intervals, &intervals1d, &intervals2d);
		unique_ptr<GIntervalsFetcher1D> intervals1d_guard(intervals1d);
		unique_ptr<GIntervalsFetcher2D> intervals2d_guard(intervals2d);
		intervals1d->sort();
		intervals2d->sort();
		intervals2d->verify_no_overlaps(iu.get_chromkey());

		bool is_1d_iterator = iu.is_1d_iterator(_expr, intervals1d, intervals2d, _iterator_policy);
		uint64_t num_intervals = is_1d_iterator ? intervals1d->size() : intervals2d->size();
		if (!num_intervals) 
			return R_NilValue;

		bool do_small_intervset_out = !Rf_isNull(_intervals_set_out) && !iu.needs_bigset(num_intervals);
		bool do_big_intervset_out = !Rf_isNull(_intervals_set_out) && !do_small_intervset_out;
		string intervset_out = Rf_isNull(_intervals_set_out) ? "" : CHAR(STRING_ELT(_intervals_set_out, 0));
		vector<double> medians;
		bool generate_warning = false;
		int cur_interval_idx = -1;
		int num_kids;
		SEXP answer = R_NilValue;

		if (!(num_kids = iu.prepare4multitasking(_expr, intervals1d, intervals2d, _iterator_policy, _band)))
			rreturn(R_NilValue);

		if (num_kids == 1)
			throw rdb::SingleShard();

		// a kid holds the values of one interval at a time, up to gmax.data.size of them, as one process does
		uint64_t kid_rnd_sampling_buf_size = iu.get_max_data_size();
		// (under a memory limit also the bins of the track, when no iterator is given)
		const uint64_t estimated_bins = estimate_num_values(iu, _expr, intervals1d, intervals2d, _iterator_policy, _band);
		bool bounded_by_memory = false;
		if (iu.memory_budget()) {
			set_interv_quantiles_record_bytes(iu, is_1d_iterator, num_percentiles, true);
			if (!do_big_intervset_out)
				iu.verify_memory(num_intervals);
			// (together, the kids hold at most the values of all the intervals)
			const uint64_t one_fits = max_interv_sample_size(iu, num_intervals, num_percentiles, 1);
			if (!estimated_bins || estimated_bins > one_fits) {
				const uint64_t fits = max_interv_sample_size(iu, num_intervals, num_percentiles, num_kids);
				bounded_by_memory = fits < kid_rnd_sampling_buf_size;
				kid_rnd_sampling_buf_size = min(kid_rnd_sampling_buf_size, fits);

				// an interval whose values fit in the memory of one process only
				if (estimated_bins && bounded_by_memory && is_1d_iterator) {
					GIntervals largest(1);
					for (intervals1d->begin_iter(); !intervals1d->isend(); intervals1d->next()) {
						if (intervals1d->cur_interval().range() > largest.front().range())
							largest.front() = intervals1d->cur_interval();
					}
					const uint64_t most_bins = estimate_num_values(iu, _expr, &largest, intervals2d, _iterator_policy, _band);
					if (most_bins > fits && most_bins <= one_fits)
						throw rdb::SingleShard();
				}
			}
		}
		if (estimated_bins > 0 && estimated_bins < kid_rnd_sampling_buf_size)
			kid_rnd_sampling_buf_size = estimated_bins;
		StreamPercentiler<double> sp(kid_rnd_sampling_buf_size, iu.get_quantile_edge_data_size(), iu.get_quantile_edge_data_size());
		if (iu.memory_budget())
			sp.samples_mutable().reserve(kid_rnd_sampling_buf_size);

		if (do_big_intervset_out) {
			vector<GIntervalsBigSet1D::ChromStat> chromstats1d;
			GIntervalsMeta2D::ChromStats2D chromstats2d;
			set<int> chroms1d;
			set<ChromPair> chroms2d;

			if (is_1d_iterator) {
				GIntervalsBigSet1D::begin_save(intervset_out.c_str(), iu, chromstats1d);
				for (int chromid = 0; (uint64_t)chromid < iu.get_chromkey().get_num_chroms(); ++chromid) {
					if (intervals1d->size(chromid))
						chroms1d.insert(chromid);
				}
			} else {
				GIntervalsBigSet2D::begin_save(intervset_out.c_str(), iu, chromstats2d);
				chromstats2d.set_max_pairs(intervals2d ? (size_t)intervals2d->num_chrom_pairs() : 0);
				// Phase 7b: enumerate populated chrom-pairs via sparse walker.
				int c1 = 0, c2 = 0;
				if (intervals2d->size(0, 0))
					chroms2d.insert(ChromPair(0, 0));
				while (intervals2d->get_next_chroms(&c1, &c2)) {
					if (intervals2d->size(c1, c2))
						chroms2d.insert(ChromPair(c1, c2));
				}
			}

			if (iu.distribute_task(sizeof(bool) +
								   (is_1d_iterator ? sizeof(GIntervalsBigSet1D::ChromStat) * chromstats1d.size()
								                   : GIntervalsMeta2D::ChromStats2D::max_pairs_bytes(chromstats2d.max_pairs())),
								   0))
			{ // child process
				GInterval last_scope_interval1d;
				GInterval2D last_scope_interval2d;
				int64_t cur_interval_chrom_idx = -1;

				TrackExprScanner scanner(iu);

				scanner.begin(_expr, iu.get_kid_intervals1d(), iu.get_kid_intervals2d(), _iterator_policy, _band);

				if (dynamic_cast<const TrackExpressionCartesianGridIterator *>(scanner.get_iterator()) ||
					dynamic_cast<const TrackExpressionIntervals2DIterator *>(scanner.get_iterator()) ||
					dynamic_cast<const TrackExpressionTrackRectsIterator *>(scanner.get_iterator()))
					verror("The type of iterator is currently not supported by the function");

				while (!scanner.isend()) {
					float val = scanner.last_real(0);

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
						medians.resize(size * num_percentiles, numeric_limits<double>::quiet_NaN());
						sp.reset();
					}

					scanner.next();

					if (!std::isnan(val))
						sp.add(val, r_unif_rand);

					// interval has finished => calculate the percentile
					if (cur_interval_idx != scanner.last_scope_idx() || scanner.isend()) {
						generate_warning = calc_medians(sp, percentiles, medians, cur_interval_chrom_idx) | generate_warning;

						if (scanner.get_iterator()->is_1d()) {
							if (scanner.isend() || last_scope_interval1d.chromid != scanner.last_scope_interval1d().chromid) {
								unique_ptr<GIntervalsFetcher1D> out_intervals(intervals1d->create_masked_copy(last_scope_interval1d.chromid));

								SEXP rintervals = build_rintervals_quantiles(out_intervals.get(), NULL, percentiles, medians, iu, false);
								GIntervalsBigSet1D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats1d);
								runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
								medians.clear();
							}
						} else {
							if (scanner.isend() || !last_scope_interval2d.is_same_chrom(scanner.last_scope_interval2d())) {
								unique_ptr<GIntervalsFetcher2D> out_intervals(
									intervals2d->create_masked_copy(last_scope_interval2d.chromid1(), last_scope_interval2d.chromid2()));

								SEXP rintervals = build_rintervals_quantiles(NULL, out_intervals.get(), percentiles, medians, iu, false);
								GIntervalsBigSet2D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats2d);
								runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
								medians.clear();
							}
						}
					}
				}

				// pack the result into shared memory
				void *ptr = allocate_res(0);

				pack_data(ptr, generate_warning, 1);
				if (scanner.get_iterator()->is_1d())
					pack_data(ptr, chromstats1d.front(), chromstats1d.size());
				else
					chromstats2d.pack(ptr);
			} else { // parent process
				vector<GIntervalsBigSet1D::ChromStat> kid_chromstats1d(chromstats1d.size());
				GIntervalsMeta2D::ChromStats2D kid_chromstats2d;

				for (int i = 0; i < get_num_kids(); ++i) {
					void *ptr = get_kid_res(i);
					bool kid_generate_warning;

					unpack_data(ptr, kid_generate_warning, 1);
					generate_warning |= kid_generate_warning;

					if (is_1d_iterator) {
						unpack_data(ptr, kid_chromstats1d.front(), kid_chromstats1d.size());
						for (vector<GIntervalsBigSet1D::ChromStat>::const_iterator istat = kid_chromstats1d.begin(); istat < kid_chromstats1d.end(); ++istat) {
							if (istat->size) {
								chromstats1d[istat - kid_chromstats1d.begin()] = *istat;
								chroms1d.erase(istat - kid_chromstats1d.begin());
							}
						}
					} else {
						kid_chromstats2d.clear();
						kid_chromstats2d.unpack(ptr);
						for (auto it = kid_chromstats2d.begin(); it != kid_chromstats2d.end(); ++it) {
							if (it->second.size) {
								int c1 = GIntervalsMeta2D::ChromStats2D::key_chrom1(it->first);
								int c2 = GIntervalsMeta2D::ChromStats2D::key_chrom2(it->first);
								chromstats2d.set(c1, c2, it->second);
								chroms2d.erase(ChromPair(c1, c2));
							}
						}
					}
				}

				// finish saving (save skipped scope chromosomes + write meta)
				if (is_1d_iterator) {
					for (set<int>::const_iterator ichromid = chroms1d.begin(); ichromid != chroms1d.end(); ++ichromid) {
						unique_ptr<GIntervalsFetcher1D> out_intervals(intervals1d->create_masked_copy(*ichromid));

						int size = intervals1d->size(*ichromid);
						iu.verify_max_data_size(size, "Result", false);
						medians.resize(size * num_percentiles, numeric_limits<double>::quiet_NaN());
						SEXP rintervals = build_rintervals_quantiles(out_intervals.get(), NULL, percentiles, medians, iu, false);
						GIntervalsBigSet1D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats1d);
						runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
						medians.clear();
					}

					GIntervals out_intervals;
					SEXP zeroline = build_rintervals_quantiles(&out_intervals, NULL, percentiles, medians, iu, false);
					GIntervalsBigSet1D::end_save(intervset_out.c_str(), zeroline, iu, chromstats1d);
				} else {
					for (set<ChromPair>::const_iterator ichrompair = chroms2d.begin(); ichrompair != chroms2d.end(); ++ichrompair)  {
						unique_ptr<GIntervalsFetcher2D> out_intervals(intervals2d->create_masked_copy(ichrompair->chromid1, ichrompair->chromid2));

						int size = intervals2d->size(ichrompair->chromid1, ichrompair->chromid2);
						iu.verify_max_data_size(size, "Result", false);
						medians.resize(size * num_percentiles, numeric_limits<double>::quiet_NaN());
						SEXP rintervals = build_rintervals_quantiles(NULL, out_intervals.get(), percentiles, medians, iu, false);
						GIntervalsBigSet2D::save_chrom(intervset_out.c_str(), out_intervals.get(), rintervals, iu, chromstats2d);
						runprotect(rintervals); // one contig's worth of protect slots; the loop runs per contig
						medians.clear();
					}

					GIntervals2D out_intervals;
					SEXP zeroline = build_rintervals_quantiles(NULL, &out_intervals, percentiles, medians, iu, false);
					GIntervalsBigSet2D::end_save(intervset_out.c_str(), zeroline, iu, chromstats2d);
				}
			}
		} else {  // !do_big_intervset_out
			vector<uint64_t> orig_scope_indices;

			iu.verify_max_data_size(num_intervals, "Result");
			if (iu.distribute_task(sizeof(bool), (intervals1d->size() ? sizeof(GInterval) : sizeof(GInterval2D)) + sizeof(double) * percentiles.size() + sizeof(uint64_t))) { // child process
				TrackExprScanner scanner(iu);
				scanner.begin(_expr, iu.get_kid_intervals1d(), iu.get_kid_intervals2d(), _iterator_policy, _band);

				if (dynamic_cast<const TrackExpressionCartesianGridIterator *>(scanner.get_iterator()) ||
					dynamic_cast<const TrackExpressionIntervals2DIterator *>(scanner.get_iterator()) ||
					dynamic_cast<const TrackExpressionTrackRectsIterator *>(scanner.get_iterator())) {
					verror("The type of iterator is currently not supported by the function");
				}

				while (!scanner.isend()) {
					float val = scanner.last_real(0);

					if (cur_interval_idx != scanner.last_scope_idx()) {
						cur_interval_idx = scanner.last_scope_idx();
						orig_scope_indices.push_back(scanner.get_iterator()->is_1d() ?
													 iu.get_orig_interv_idx(scanner.last_scope_interval1d()) :
													 iu.get_orig_interv_idx(scanner.last_scope_interval2d()));
						sp.reset();
					}

					scanner.next();

					if (!std::isnan(val))
						sp.add(val, r_unif_rand);

					// interval has finished => calculate the percentile
					if (cur_interval_idx != scanner.last_scope_idx() || scanner.isend()) {
						medians.resize(medians.size() + num_percentiles, numeric_limits<double>::quiet_NaN());
						generate_warning = calc_medians(sp, percentiles, medians, orig_scope_indices.size() - 1) | generate_warning;
					}
				}

				// pack the result into shared memory
				void *ptr = allocate_res(orig_scope_indices.size());

				pack_data(ptr, generate_warning, 1);
				pack_data(ptr, medians.front(), medians.size());
				pack_data(ptr, orig_scope_indices.front(), orig_scope_indices.size());
			} else { // parent process
				vector<double> kid_medians;
				vector<uint64_t> kid_orig_scope_indices;

				medians.resize(num_intervals * num_percentiles, numeric_limits<double>::quiet_NaN());

				// collect results from kids
				for (int i = 0; i < get_num_kids(); ++i) {
					void *ptr = get_kid_res(i);
					bool kid_generate_warning;
					uint64_t res_size = get_kid_res_size(i);

					kid_medians.resize(res_size * num_percentiles, numeric_limits<double>::quiet_NaN());
					kid_orig_scope_indices.resize(res_size);

					unpack_data(ptr, kid_generate_warning, 1);
					generate_warning |= kid_generate_warning;

					kid_medians.resize(res_size * num_percentiles);
					if(!kid_medians.empty() && ptr != nullptr) {
 					   unpack_data(ptr, kid_medians.front(), kid_medians.size());
					}					

					kid_orig_scope_indices.resize(res_size);
					if (!kid_orig_scope_indices.empty() && ptr != nullptr){
						unpack_data(ptr, kid_orig_scope_indices.front(), kid_orig_scope_indices.size());
					}

					for (uint64_t i = 0; i < kid_orig_scope_indices.size(); ++i) {
						uint64_t offset = i * num_percentiles;
						copy(kid_medians.begin() + offset, kid_medians.begin() + offset + num_percentiles,
							 medians.begin() + kid_orig_scope_indices[i] * num_percentiles);
					}
				}

				// assemble the answer
				answer = is_1d_iterator ?
					build_rintervals_quantiles(intervals1d, NULL, percentiles, medians, iu, true) :
					build_rintervals_quantiles(NULL, intervals2d, percentiles, medians, iu, true);

				if (do_small_intervset_out) {
					string filename = interv2path(iu.get_env(), intervset_out);
					RSaneSerialize(answer, filename.c_str());
					answer = R_NilValue;
				}
			}
		}

		if (generate_warning){
			char msg[1000];
			snprintf(msg, sizeof(msg),
					"Data size in one or more intervals exceeds the limit (%llu).\n"
					"The data was sampled to fit the limit and the resulted quantiles are hence approximate.\n"
					"%s", (unsigned long long)(bounded_by_memory ? kid_rnd_sampling_buf_size : iu.get_max_data_size()), sampling_limit_note(bounded_by_memory));
			add_pending_diagnostic(iu.get_env(), "warning", msg);
		}
		
		rreturn(answer);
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
		return gintervals_quantiles(_intervals, _expr, _percentiles, _iterator_policy, _band, _intervals_set_out, _envir);

	rreturn(R_NilValue);
}

SEXP gbins_quantiles(SEXP _track_exprs, SEXP _breaks, SEXP _include_lowest, SEXP _percentiles, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track_exprs) || Rf_length(_track_exprs) < 1)
			verror("Track argument is not a string vector");

		unsigned numexpr = Rf_length(_track_exprs);
		BinsManager bins_manager(_breaks, _include_lowest);

		if (bins_manager.get_num_bin_finders() != numexpr - 1)
			verror("Number of breaks sets must be equal to the number of tracks used");

		if (!is_num_vector(_percentiles) || Rf_length(_percentiles) < 1)
			verror("Percentile argument is not a vector of numbers");

		vector<Percentile> percentiles(Rf_length(_percentiles));
		for (int64_t i = 0; i < Rf_length(_percentiles); ++i)
			percentiles[i] = Percentile(num_elt(_percentiles, i), i);
		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			if (!(ip->percentile >= 0 && ip->percentile <= 1))
				verror("Percentile (%g) is not in [0, 1] range\n", ip->percentile);
		}
		sort(percentiles.begin(), percentiles.end());

		IntervUtils iu(_envir);
		iu.set_record_func("gbins.quantiles");
		TrackExprScanner scanner(iu);
		unsigned totalbins = bins_manager.get_total_bins();
		iu.verify_max_data_size(totalbins, "Result");
		iu.verify_memory_now("gbins.quantiles", totalbins, sizeof(StreamPercentiler<double>) + 2 * percentiles.size() * sizeof(double), "bins");
		vector< StreamPercentiler<double> > sps(bins_manager.get_total_bins());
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

		uint64_t sampling_buf_size = iu.get_max_data_size();
		uint64_t estimated_bins = iu.estimate_num_bins(_iterator_policy, intervals1d, intervals2d);
		if (estimated_bins > 0 && estimated_bins < sampling_buf_size)
			sampling_buf_size = estimated_bins;

		for (vector< StreamPercentiler<double> >::iterator isp = sps.begin(); isp != sps.end(); ++isp)
			isp->init(sampling_buf_size, iu.get_quantile_edge_data_size(), iu.get_quantile_edge_data_size());

		int64_t data_size = 0;

		// (the vectors of the values double as they grow)
		iu.set_record_bytes("gbins.quantiles", 2 * sizeof(double), "values", sizeof(double));

		for (scanner.begin(_track_exprs, intervals1d, intervals2d, _iterator_policy, _band); !scanner.isend(); scanner.next()) {
			float val = scanner.last_real(0);

			if (!std::isnan(val)) {
				for (unsigned i = 1; i < numexpr; ++i)
					vals[i - 1] = scanner.last_real(i);

				int index = bins_manager.vals2idx(vals);

				if (index >= 0) {
					StreamPercentiler<double> &sp = sps[index];
					uint64_t old_buf_size = sp.cur_rnd_sampling_buf_size();
					sp.add(val, r_unif_rand);
					data_size += sp.cur_rnd_sampling_buf_size() - old_buf_size;
					iu.verify_collected(data_size);
					if ((uint64_t)data_size > iu.get_max_data_size())
						verror("Memory limit was reached. To reduce memory usage you can lower down the number of bins.\n"
								"Note: the memory limit is controlled via gmax.data.size option (see options, getOptions).");
				}
			}
		}

		vector<double> medians(percentiles.size() * totalbins, numeric_limits<float>::quiet_NaN());
		bool generate_warning = false;

		for (unsigned i = 0; i < sps.size(); ++i) {
			if (!sps[i].stream_size())
				continue;

			bool estimation_occured = false;
			unsigned offset = i * percentiles.size();

			for (vector<Percentile>::iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
				medians[offset + ip->index] = sps[i].get_percentile(ip->percentile, ip->estimation);
				if (ip->estimation)
					estimation_occured = true;
			}

			if (estimation_occured) {
				generate_warning = true;

				// make sure the percentiles are ascending (precise and estimated results might be mixed altogether)
				for (vector<Percentile>::iterator ip = percentiles.begin() + 1; ip != percentiles.end(); ++ip) {
					if (ip->estimation)
						medians[offset + ip->index] = max(medians[offset + ip->index], medians[offset + (ip - 1)->index]);
				}
				for (vector<Percentile>::reverse_iterator ip = percentiles.rbegin() + 1; ip != percentiles.rend(); ++ip) {
					if (ip->estimation)
						medians[offset + ip->index] = min(medians[offset + ip->index], medians[offset + (ip - 1)->index]);
				}
			}
		}

		if (generate_warning){
			char msg[1000];
			snprintf(msg, sizeof(msg),
					"Data size in one or more intervals exceeds the limit (%llu).\n"
					"The data was sampled to fit the limit and the resulted quantiles are hence approximate.\n"
					"(The limit can be controlled by gmax.data.size limit)", (unsigned long long)iu.get_max_data_size());
			add_pending_diagnostic(iu.get_env(), "warning", msg);
		}

		// pack the answer
		SEXP answer, dim, dimnames;
		answer = rprotect_ptr(RSaneAllocVector(REALSXP, totalbins * percentiles.size()));

		for (unsigned i = 0; i < totalbins; i++) {
			unsigned offset = i * percentiles.size();

			// 0.0 for a zero of either sign, as gquantiles gives it
			for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip)
				REAL(answer)[totalbins * ip->index + i] = medians[offset + ip->index] == 0 ? 0. : medians[offset + ip->index];
		}

		dim = rprotect_ptr(RSaneAllocVector(INTSXP, bins_manager.get_num_bin_finders() + 1));
		dimnames = rprotect_ptr(RSaneAllocVector(VECSXP, bins_manager.get_num_bin_finders() + 1));
		bins_manager.set_dims(dim, dimnames);

		SEXP dimname;
		dimname = rprotect_ptr(RSaneAllocVector(STRSXP, percentiles.size()));
		for (vector<Percentile>::const_iterator ip = percentiles.begin(); ip != percentiles.end(); ++ip) {
			char buf[100];

			format_percentile(buf, sizeof(buf), ip->percentile);
			SET_STRING_ELT(dimname, ip->index, Rf_mkChar(buf));
		}
		SET_VECTOR_ELT(dimnames, bins_manager.get_num_bin_finders(), dimname);
		INTEGER(dim)[bins_manager.get_num_bin_finders()] = percentiles.size();

		Rf_setAttrib(answer, R_DimSymbol, dim);
		Rf_setAttrib(answer, R_DimNamesSymbol, dimnames);
		// answer, dim, dimnames, dimname. BinsManager::set_dims() ran in between and
		// is balanced (it releases each dimname inside its own loop iteration).
		runprotect(4);
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

}
