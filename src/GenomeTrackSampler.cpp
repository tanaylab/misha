#include <algorithm>
#include <iterator>

#include "BinFinder.h"
#include "RandomShuffle.h"
#include "rdbinterval.h"
#include "rdbutils.h"
#include "TrackExpressionScanner.h"

using namespace std;
using namespace rdb;

typedef iterator_traits<double *> traits;

extern "C" {

SEXP C_gsample(SEXP _expr, SEXP _num_samples, SEXP _intervals, SEXP _iterator_policy, SEXP _band, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		// check the arguments
		if (!Rf_isString(_expr) || Rf_length(_expr) != 1)
			verror("Expression argument is not a string");

		if ((!Rf_isReal(_num_samples) && !Rf_isInteger(_num_samples)) || Rf_length(_num_samples) != 1)
			verror("Number of samples argument must be a number");

		if (Rf_isReal(_num_samples) && (double)REAL(_num_samples)[0] != (double)(int)REAL(_num_samples)[0]) 
			verror("Number of samples is not an integer");

		int num_samples = Rf_isReal(_num_samples) ? (int)REAL(_num_samples)[0] : INTEGER(_num_samples)[0];

		if (num_samples < 1) 
			verror("Number of samples must be greater than zero");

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
		TrackExprScanner scanner(iu);

		// the reservoir and the vector made of it
		iu.set_record_bytes("gsample", 2 * sizeof(double), "samples", sizeof(double));
		const uint64_t num_bins = iu.estimate_num_bins(_iterator_policy, intervals1d, intervals2d);
		if (num_bins)
			iu.verify_memory(min((uint64_t)num_samples, num_bins));
		StreamSampler<double> sampler(num_samples, true);

		for (scanner.begin(_expr, intervals1d, intervals2d, _iterator_policy, _band); !scanner.isend(); scanner.next()) {
			sampler.add(scanner.last_real(0), r_unif_rand);
			iu.verify_max_data_size(sampler.samples().size(), "Result");
		}

		if (!sampler.samples().size()) 
			return R_NilValue;

		SEXP answer;

		answer = rprotect_ptr(RSaneAllocVector(REALSXP, sampler.samples().size()));
		double *vals = REAL(answer);

		for (vector<double>::const_iterator ival = sampler.samples().begin(); ival != sampler.samples().end(); ++ival) {
			*vals = *ival;
			++vals;
		}

		// The samples need to be reshuffled since sampler does not guarantee random order.
        tgs_random_shuffle(REAL(answer), REAL(answer) + sampler.samples().size(), r_unif_rand);

		runprotect(1);
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
	return R_NilValue;
}

}

