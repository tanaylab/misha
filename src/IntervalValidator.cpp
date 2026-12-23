#include <cinttypes>
#include "IntervalValidator.h"
#include "GenomeChromKey.h"
#include "rdbutils.h" // For verror
#include <cmath> // For ceil
#include <algorithm> // For max

using namespace std;
using namespace rdb;

IntervalValidator::IntervalValidator(const GenomeChromKey &chromkey) :
	m_chromkey(chromkey)
{
}

void IntervalValidator::restrict_bins(int64_t maxbins, GIntervals &intervals, unsigned binsize) const
{
	for (GIntervals::const_iterator iinterval = intervals.begin(); iinterval != intervals.end(); ++iinterval) {
		// cast to double so ceil() rounds the real division up (end/binsize is
		// integer division otherwise, making ceil a no-op and undercounting bins).
		int64_t bins = max((int64_t)0, (int64_t)ceil((double)iinterval->end / binsize) - (int64_t)(iinterval->start / binsize));

		if (bins > maxbins)
			verror("The interval %s [%" PRId64 ", %" PRId64 ") covers too wide range of samples that might cause memory allocation failure.\n"
					"(bins covered: %" PRId64 ", bins limit: %" PRId64 ")\n", m_chromkey.id2chrom(iinterval->chromid).c_str(), iinterval->start, iinterval->end, bins, maxbins);
	}
}

