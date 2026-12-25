/*
 * rdbinterval.cpp
 *
 *  Created on: Sep 7, 2010
 *      Author: hoichman
 */

#include <cstdint>
#include <cmath>
#include <cstring>
#include <cctype>
#include <limits>
#include <fstream>
#include <memory>
#include <mutex>
#include <time.h>
#include <unistd.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <sys/types.h>
#include <utility>

#include "CpuCount.h"
#include "rdbinterval.h"
#include "ConfigurationDefaults.h"
#include "rdbutils.h"
#include "TrackExpressionScanner.h"
#include "TrackExpressionFixedBinIterator.h"
#include "GIntervalsBigSet1D.h"
#include "GIntervalsBigSet2D.h"
#include "GTrackIntervalsFetcher1D.h"
#include "GTrackIntervalsFetcher2D.h"
#include "TrackNameIndex.h"

using namespace std;

#include "strutil.h"

using namespace rdb;

const char *IntervalPval::COL_NAMES[IntervalPval::NUM_COLS] = { "chrom", "start", "end", "pval" };

const char *ChainInterval::COL_NAMES[ChainInterval::NUM_COLS] = { "chrom", "start", "end", "strand", "chromsrc", "startsrc", "endsrc", "strandsrc", "chain_id", "score" };

// Process-wide cache for GenomeChromKey. The key is the identity of the
// (ALLGENOME, CHROM_ALIAS) SEXP pointers in the misha environment. Building
// this structure costs ~5M hash inserts on a 1.28M-contig genome (~1.5 s of
// kernel-and-CPU per C++ entry); caching it amortises that to ~zero on the
// common case where many misha calls run against the same set root.
//
// The cache holds R_PreserveObject-pinned SEXPs so the addresses stay valid
// across R GCs (R's GC is non-moving, but it can free objects and reuse
// addresses for unrelated allocations). Replacing the cache entry releases
// the previous pins.
namespace {
	std::mutex s_chrom_key_cache_mutex;
	std::shared_ptr<GenomeChromKey> s_chrom_key_cache;
	SEXP s_cached_allgenome = nullptr;
	SEXP s_cached_chrom_alias = nullptr;
}

const GenomeChromKey &IntervUtils::get_or_build_chrom_key(SEXP envir)
{
	// PROTECT both SEXPs upfront: find_in_misha returns unprotected values,
	// and the subsequent work allocates (make_shared, std::string in add_chrom,
	// R_PreserveObject's precious-list insert). Without explicit protection
	// across the find_in_misha calls and the build loop, R can move the
	// allgenome/chrom_alias SEXPs out from under us and later VECTOR_ELT /
	// STRING_ELT dereferences see a garbage address.
	SEXP allgenome = PROTECT(find_in_misha(envir, "ALLGENOME"));
	if (Rf_isNull(allgenome)) {
		UNPROTECT(1);
		verror("ALLGENOME variable does not exist");
	}
	if (!Rf_isVector(allgenome) || Rf_length(allgenome) != 2) {
		UNPROTECT(1);
		verror("ALLGENOME variable has invalid type");
	}

	SEXP chrom_alias = PROTECT(find_in_misha(envir, "CHROM_ALIAS"));
	// Normalise NULL/missing to R_NilValue so cache comparisons are stable.
	if (Rf_isNull(chrom_alias))
		chrom_alias = R_NilValue;

	{
		std::lock_guard<std::mutex> lock(s_chrom_key_cache_mutex);
		if (s_chrom_key_cache &&
		    s_cached_allgenome == allgenome &&
		    s_cached_chrom_alias == chrom_alias) {
			UNPROTECT(2);
			return *s_chrom_key_cache;
		}
	}

	auto new_key = std::make_shared<GenomeChromKey>();

	SEXP rallgenome1d = VECTOR_ELT(allgenome, 0);
	SEXP chroms = VECTOR_ELT(rallgenome1d, GInterval::CHROM);
	SEXP chrom_sizes = VECTOR_ELT(rallgenome1d, GInterval::END);
	SEXP chrom_levels = Rf_getAttrib(chroms, R_LevelsSymbol);
	unsigned num_intervals = (unsigned)Rf_length(chroms);

	for (unsigned i = 0; i < num_intervals; i++) {
		const char *chrom = Rf_isString(chroms) ? CHAR(STRING_ELT(chroms, i)) : CHAR(STRING_ELT(chrom_levels, INTEGER(chroms)[i] - 1));
		double chrom_size = Rf_isReal(chrom_sizes) ? REAL(chrom_sizes)[i] : INTEGER(chrom_sizes)[i];
		try {
			new_key->add_chrom(chrom, (uint64_t)chrom_size);
		} catch (TGLException &e) {
			UNPROTECT(2);
			verror("Reading ALLGENOME: %s", e.msg());
		}
	}

	if (chrom_alias != R_NilValue && Rf_isVector(chrom_alias)) {
		SEXP alias_names = Rf_getAttrib(chrom_alias, R_NamesSymbol);
		if (!Rf_isNull(alias_names)) {
			int n_aliases = Rf_length(chrom_alias);
			for (int i = 0; i < n_aliases; i++) {
				const char *alias = CHAR(STRING_ELT(alias_names, i));
				const char *canonical = CHAR(STRING_ELT(chrom_alias, i));
				try {
					int chrom_id = new_key->chrom2id(canonical);
					new_key->add_chrom_alias(alias, chrom_id);
				} catch (TGLException &) {
					// Silently skip aliases that point to non-existent chromosomes
				}
			}
		}
	}

	// The aliases of <groot>/chrom_aliases.tsv, which .gchroms() resolves on the R side but CHROM_ALIAS
	// leaves out: the file is read at the first name that is neither a chromosome nor an alias of
	// CHROM_ALIAS, so the C++ paths (data frames of intervals, set operations, track creation,
	// imports) take them too
	SEXP groot = find_in_misha(envir, "GROOT");
	if (Rf_isString(groot) && Rf_length(groot) == 1 && STRING_ELT(groot, 0) != NA_STRING) {
		string aliases_path = string(CHAR(STRING_ELT(groot, 0))) + "/chrom_aliases.tsv";
		struct stat st;
		if (!stat(aliases_path.c_str(), &st) && !S_ISDIR(st.st_mode))
			new_key->set_aliases_file(aliases_path);
	}

	std::lock_guard<std::mutex> lock(s_chrom_key_cache_mutex);
	// Double-checked: another thread may have populated since our miss check.
	if (s_chrom_key_cache &&
	    s_cached_allgenome == allgenome &&
	    s_cached_chrom_alias == chrom_alias) {
		UNPROTECT(2);
		return *s_chrom_key_cache;
	}
	// Release the previous pins (if any) before pinning the new SEXPs.
	if (s_cached_allgenome != nullptr)
		R_ReleaseObject(s_cached_allgenome);
	if (s_cached_chrom_alias != nullptr && s_cached_chrom_alias != R_NilValue)
		R_ReleaseObject(s_cached_chrom_alias);
	R_PreserveObject(allgenome);
	if (chrom_alias != R_NilValue)
		R_PreserveObject(chrom_alias);
	s_cached_allgenome = allgenome;
	s_cached_chrom_alias = chrom_alias;
	s_chrom_key_cache = std::move(new_key);
	UNPROTECT(2);
	return *s_chrom_key_cache;
}

IntervUtils::IntervUtils(SEXP envir) :
	m_chrom_key(get_or_build_chrom_key(envir)),
	m_envir(envir),
	m_num_planned_kids(0),
	m_kid_intervals1d(NULL),
	m_kid_intervals2d(NULL),
	m_config(envir),
	m_validator(m_chrom_key),
	m_chain_converter(*this),
	m_interval_converter(*this)
{
	m_kids_intervals1d.clear();
	m_kids_intervals2d.clear();

	// ALLGENOME has already been fetched and validated inside
	// get_or_build_chrom_key; re-fetch the SEXP pointer here so the
	// existing get_rallgenome1d / get_rallgenome2d accessors keep working.
	// rprotect_ptr pins it on misha's tracked PROTECT stack for the
	// lifetime of the enclosing RdbInitializer (i.e. the whole C entry).
	// Without this, later R allocations during the call could in
	// principle collect this SEXP -- the same family of failure the
	// chromkey cache fix addressed.
	m_allgenome = rprotect_ptr(find_in_misha(m_envir, "ALLGENOME"));

	GenomeTrack::set_rnd_func(r_unif_rand);
}

IntervUtils::~IntervUtils()
{
	// Only where the variable is still there, hidden: nothing is allocated then
	if (m_row_edits && m_row_edits != R_NilValue && find_in_misha(m_envir, "GVTRACK_ROW_EDITS") == R_NilValue)
		define_in_misha(m_envir, "GVTRACK_ROW_EDITS", m_row_edits);
	for (vector<GIntervalsFetcher1D *>::iterator iinterv = m_kids_intervals1d.begin(); iinterv != m_kids_intervals1d.end(); ++iinterv) 
		delete *iinterv;
	for (vector<GIntervalsFetcher2D *>::iterator iinterv = m_kids_intervals2d.begin(); iinterv != m_kids_intervals2d.end(); ++iinterv) 
		delete *iinterv;
}

SEXP IntervUtils::row_edits()
{
	if (!m_row_edits) {
		m_row_edits = R_NilValue;
		SEXP redits = find_in_misha(m_envir, "GVTRACK_ROW_EDITS");
		if (redits != R_UnboundValue && Rf_isVectorList(redits) && Rf_length(redits)) {
			m_row_edits = rprotect_ptr(redits);
			define_in_misha(m_envir, "GVTRACK_ROW_EDITS", R_NilValue);
		}
	}
	return m_row_edits;
}

const GenomeTrack::ChromFiles &IntervUtils::get_chrom_files(const string &dir) const
{
	auto ifiles = m_chrom_files.find(dir);
	if (ifiles == m_chrom_files.end())
		ifiles = m_chrom_files.emplace(dir, GenomeTrack::ChromFiles(m_chrom_key, dir)).first;
	return ifiles->second;
}

bool IntervUtils::track_exists(const char *track_name)
{
	return TrackNameIndex::gtracks(find_in_misha(get_env(), "GTRACKS"))->find(track_name) != NULL;
}

// Process-wide cache for the genome interval lists. Keyed on the SEXP
// pointers for ALLGENOME[[0]] (1D) / ALLGENOME[[1]] (2D), pinned by
// R_PreserveObject so the addresses remain stable across R GC cycles.
// Cached values are immutable after construction; callers that need a
// mutable copy (multitasking partitioning) go through the legacy
// out-parameter API which copies from the cache.
namespace {
	std::mutex s_all_genome_intervs_mutex;
	SEXP s_cached_rallgenome1d = nullptr;
	SEXP s_cached_rallgenome2d = nullptr;
	std::shared_ptr<GIntervals>   s_cached_all_genome_intervs1d;
	std::shared_ptr<GIntervals2D> s_cached_all_genome_intervs2d;
}

const GIntervals &IntervUtils::get_all_genome_intervs_cached1d() const
{
	// PROTECT rallgenome across the convert_rintervs walk + R_PreserveObject
	// call. Without this, on R 4.4 builds the walk over factor-level CHARSXPs
	// can read garbage when the shared-cache R_PreserveObject grows R's
	// precious list.
	SEXP rallgenome = PROTECT(get_rallgenome1d());
	{
		std::lock_guard<std::mutex> lock(s_all_genome_intervs_mutex);
		if (s_cached_all_genome_intervs1d && s_cached_rallgenome1d == rallgenome) {
			UNPROTECT(1);
			return *s_cached_all_genome_intervs1d;
		}
	}
	auto built = std::make_shared<GIntervals>();
	convert_rintervs(rallgenome, built.get(), NULL);
	built->sort();
	std::lock_guard<std::mutex> lock(s_all_genome_intervs_mutex);
	if (s_cached_all_genome_intervs1d && s_cached_rallgenome1d == rallgenome) {
		UNPROTECT(1);
		return *s_cached_all_genome_intervs1d;
	}
	if (s_cached_rallgenome1d != nullptr)
		R_ReleaseObject(s_cached_rallgenome1d);
	R_PreserveObject(rallgenome);
	s_cached_rallgenome1d = rallgenome;
	s_cached_all_genome_intervs1d = std::move(built);
	UNPROTECT(1);
	return *s_cached_all_genome_intervs1d;
}

const GIntervals2D &IntervUtils::get_all_genome_intervs_cached2d() const
{
	SEXP rallgenome = PROTECT(get_rallgenome2d());
	{
		std::lock_guard<std::mutex> lock(s_all_genome_intervs_mutex);
		if (s_cached_all_genome_intervs2d && s_cached_rallgenome2d == rallgenome) {
			UNPROTECT(1);
			return *s_cached_all_genome_intervs2d;
		}
	}
	auto built = std::make_shared<GIntervals2D>();
	// above gmulticontig.2d.threshold contigs .misha$ALLGENOME[[2]] is a placeholder with no intervals
	// (.create_deferred_2d): no 2D intervals here, as before, without the converter's check, which is
	// for a scope that a user gives (DEFERRED_2D_SCOPE_MSG)
	if (Rf_length(rallgenome))
		convert_rintervs(rallgenome, NULL, built.get());
	built->sort();
	std::lock_guard<std::mutex> lock(s_all_genome_intervs_mutex);
	if (s_cached_all_genome_intervs2d && s_cached_rallgenome2d == rallgenome) {
		UNPROTECT(1);
		return *s_cached_all_genome_intervs2d;
	}
	if (s_cached_rallgenome2d != nullptr)
		R_ReleaseObject(s_cached_rallgenome2d);
	R_PreserveObject(rallgenome);
	s_cached_rallgenome2d = rallgenome;
	s_cached_all_genome_intervs2d = std::move(built);
	UNPROTECT(1);
	return *s_cached_all_genome_intervs2d;
}

void IntervUtils::get_all_genome_intervs(GIntervals &intervals) const
{
	// Cache-backed: building once costs ~250 ms on a 1.28M-contig genome;
	// subsequent calls only pay the vector copy. clear()+insert() (rather
	// than operator=) preserves the existing GIntervals semantics: the
	// inherited m_chrom2itr cache is reset to match the new vector data,
	// not aliased to the source.
	const GIntervals &cached = get_all_genome_intervs_cached1d();
	intervals.clear();
	intervals.insert(intervals.end(), cached.begin(), cached.end());
}

void IntervUtils::get_all_genome_intervs(GIntervals2D &intervals) const
{
	// the deferred whole-genome 2D scope (a placeholder): a 2D computation over it builds it or stops
	if (!Rf_length(get_rallgenome2d()))
		set_deferred_2d_scope();
	const GIntervals2D &cached = get_all_genome_intervs_cached2d();
	intervals.clear();
	intervals.insert(intervals.end(), cached.begin(), cached.end());
}

bool IntervUtils::build_deferred_2d_scope(GIntervals2D &intervals) const
{
	if (RdbInitializer::is_kid())
		verror("Internal error: the whole-genome 2D scope was not built before the multitasking children started");
	// in misha's namespace, not get_env(), whose parent is the caller's frame (the global environment
	// for a user's call). Built into the scope itself, so not held twice; reused across calls through
	// options(gmulticontig.2d.cache) (.gintervals.2d.whole_genome).
	SEXP rintervals = run_in_R("misha:::.gintervals.2d.whole_genome()", R_BaseEnv);
	if (rintervals == R_NilValue)
		return false;
	intervals.clear();
	convert_rintervs(rintervals, NULL, &intervals);
	intervals.sort();
	m_deferred_2d_scope = false;
	return true;
}

GIntervalsFetcher1D *IntervUtils::get_kid_intervals1d()
{
	if (!m_kid_intervals1d && !m_kids_intervals1d.empty()) 
		return m_kids_intervals1d[RdbInitializer::get_kid_idx()];

	return NULL;
}

GIntervalsFetcher2D *IntervUtils::get_kid_intervals2d()
{
	if (!m_kid_intervals2d && !m_kids_intervals2d.empty())
		return m_kids_intervals2d[RdbInitializer::get_kid_idx()];

	return NULL;
}



DiagonalBand IntervUtils::convert_band(SEXP rband)
{
	if (Rf_isNull(rband))
		return DiagonalBand();

	if ((!Rf_isReal(rband) && !Rf_isInteger(rband)) || Rf_length(rband) != 2)
		verror("Invalid format of band argument");

	// Converting NA, an infinite value or one beyond int64 is undefined; 1e18 is past any genome
	for (int i = 0; i < 2; ++i) {
		double v = Rf_isReal(rband) ? REAL(rband)[i] : (INTEGER(rband)[i] == NA_INTEGER ? NA_REAL : INTEGER(rband)[i]);
		if (!std::isfinite(v) || std::fabs(v) > 1e18)
			verror("Invalid band argument: band distances must be finite numbers between -1e18 and 1e18");
	}

	int64_t d1 = Rf_isReal(rband) ? (int64_t)(REAL(rband)[0] > 0 ? REAL(rband)[0] + 0.5 : REAL(rband)[0] - 0.5) : INTEGER(rband)[0];
	int64_t d2 = Rf_isReal(rband) ? (int64_t)(REAL(rband)[1] > 0 ? REAL(rband)[1] + 0.5 : REAL(rband)[1] - 0.5) : INTEGER(rband)[1];

	if (d1 >= d2)
		verror("Invalid band argument: distance1 exceeds distance2");

	return DiagonalBand(d1, d2);
}



bool IntervUtils::is_1d_iterator(SEXP rtrack_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP riterator)
{
	TrackExprScanner scanner(*this);
	TrackExpressionIteratorBase *itr = scanner.create_expr_iterator(rtrack_exprs, scope1d, scope2d, riterator, R_NilValue, false);
	return itr->is_1d();
}

static void split_intervals_1d_by_range(const GIntervals &intervals, int desired_kids, int64_t split_align_1d, vector<GIntervalsFetcher1D *> &out_kids)
{
	out_kids.clear();
	if (intervals.empty())
		return;

	int64_t total_range = 0;
	for (GIntervals::const_iterator iinterv = intervals.begin(); iinterv != intervals.end(); ++iinterv)
		total_range += iinterv->range();

	if (total_range <= 0)
		return;

	desired_kids = max(1, desired_kids);
	if ((int64_t)desired_kids > total_range)
		desired_kids = (int)total_range;

	int kids_left = desired_kids;
	int64_t range_left = total_range;
	int64_t kid_range = 0;

	GIntervals *kid_intervals = new GIntervals();
	out_kids.push_back(kid_intervals);

	for (GIntervals::const_iterator iinterv = intervals.begin(); iinterv != intervals.end(); ++iinterv) {
		int64_t seg_start = iinterv->start;
		const int64_t seg_end_total = iinterv->end;

		while (seg_start < seg_end_total) {
			if (kids_left <= 1) {
				GInterval seg(iinterv->chromid, seg_start, seg_end_total, iinterv->strand, iinterv->udata);
				kid_intervals->push_back(seg);
				int64_t seg_range = seg_end_total - seg_start;
				kid_range += seg_range;
				range_left -= seg_range;
				seg_start = seg_end_total;
				continue;
			}

			// The kid's share of what was left when it started: range_left has
			// already lost the kid's own segments, so dividing it alone made each
			// kid stop at 1/(kids_left + 1) of the rest and left the last kid
			// about twice the share of the others whenever the scope has many
			// intervals (a genome of many contigs).
			int64_t target_kid_range = (range_left + kid_range + kids_left - 1) / kids_left;
			int64_t need = target_kid_range - kid_range;

			if (need <= 0 && !kid_intervals->empty()) {
				--kids_left;
				kid_intervals = new GIntervals();
				out_kids.push_back(kid_intervals);
				kid_range = 0;
				continue;
			}

			int64_t chunk_end = seg_end_total;
			if (need > 0 && seg_start + need < seg_end_total)
				chunk_end = seg_start + need;

			if (split_align_1d > 0 && chunk_end < seg_end_total) {
				int64_t aligned_end = (chunk_end / split_align_1d) * split_align_1d;
				if (aligned_end <= seg_start)
					aligned_end = ((seg_start / split_align_1d) + 1) * split_align_1d;
				// No bin boundary left inside the interval: don't cut it at an
				// unaligned point, or one iterator bin becomes two rows.
				chunk_end = aligned_end < seg_end_total ? aligned_end : seg_end_total;
			}

			if (chunk_end <= seg_start)
				chunk_end = seg_start + 1;

			GInterval seg(iinterv->chromid, seg_start, chunk_end, iinterv->strand, iinterv->udata);
			kid_intervals->push_back(seg);

			int64_t seg_range = chunk_end - seg_start;
			kid_range += seg_range;
			range_left -= seg_range;
			seg_start = chunk_end;

			if (kid_range >= target_kid_range && kids_left > 1) {
				--kids_left;
				kid_intervals = new GIntervals();
				out_kids.push_back(kid_intervals);
				kid_range = 0;
			}
		}
	}

	while (!out_kids.empty() && ((GIntervals *)out_kids.back())->empty()) {
		delete out_kids.back();
		out_kids.pop_back();
	}
}

// Test-only entry point: the bp each kid gets from split_intervals_1d_by_range()
// for consecutive intervals of the given lengths on one chromosome.
extern "C" SEXP C_split_by_range_shares(SEXP _lengths, SEXP _kids, SEXP _align)
{
	try {
		if (!Rf_isReal(_lengths) || !Rf_isInteger(_kids) || Rf_length(_kids) != 1 || !Rf_isInteger(_align) || Rf_length(_align) != 1)
			verror("lengths must be numeric, kids and align single integers");
		GIntervals intervals;
		int64_t pos = 0;
		for (R_xlen_t i = 0; i < Rf_xlength(_lengths); ++i) {
			const int64_t len = (int64_t)REAL(_lengths)[i];
			if (len <= 0)
				verror("lengths must be positive");
			intervals.push_back(GInterval(0, pos, pos + len, 0));
			pos += len;
		}
		vector<GIntervalsFetcher1D *> kids;
		split_intervals_1d_by_range(intervals, INTEGER(_kids)[0], INTEGER(_align)[0], kids);
		SEXP res = rprotect_ptr(RSaneAllocVector(REALSXP, kids.size()));
		for (size_t k = 0; k < kids.size(); ++k) {
			const GIntervals *kid = (GIntervals *)kids[k];
			double r = 0;
			for (const GInterval &iv : *kid)
				r += (double)iv.range();
			REAL(res)[k] = r;
			delete kids[k];
		}
		runprotect(1);
		return res;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	}
	return R_NilValue;
}

int IntervUtils::prepare4multitasking(SEXP track_exprs, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, SEXP iterator_policy, SEXP band,
									  bool allow_multichrom_1d_range_split, bool split_motif_by_bp)
{
	TrackExprScanner scanner(*this);
	int64_t split_align_1d = 0;

	scanner.check(track_exprs, scope1d, scope2d, iterator_policy, band);
	if (scanner.get_iterator()->is_1d()) {
		const TrackExpressionFixedBinIterator *fixed_bin_itr = dynamic_cast<const TrackExpressionFixedBinIterator *>(scanner.get_iterator());
		if (fixed_bin_itr)
			split_align_1d = fixed_bin_itr->get_bin_size();
	}
	if (scanner.get_iterator()->is_1d()) {
		if (scope2d && dynamic_cast<GIntervals2D *>(scope2d))
			((GIntervals2D *)scope2d)->clear();
	} else {
		if (scope1d && dynamic_cast<GIntervals *>(scope1d)) 
			((GIntervals *)scope1d)->clear();
	}

	return prepare4multitasking(scope1d, scope2d, split_align_1d, allow_multichrom_1d_range_split,
								split_motif_by_bp && scanner.has_motif_vars());
}

int IntervUtils::prepare4multitasking(GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d, int64_t split_align_1d,
									  bool allow_multichrom_1d_range_split, bool split_by_bp)
{
	if (scope1d && !scope1d->size() && scope2d && !scope2d->size()) 
		return 0;

	if ((scope1d && scope1d->size() && scope2d && scope2d->size()) || (!scope1d && !scope2d)) 
		verror("Cannot determine iterator policy");

	int num_cores = process_cpu_count();
	int max_num_pids = min(get_max_processes2core() * num_cores, get_max_processes());
	int num_chroms = scope1d && scope1d->size() ? scope1d->num_chroms() : scope2d->num_chrom_pairs();

	m_kids_intervals1d.clear();
	m_kids_intervals2d.clear();

	if (scope1d && scope1d->size()) {
		int64_t range = scope1d->range();
		int64_t kid_range = 0;
		int num_avail_kids = min(max_num_pids, num_chroms) - 1;
		int num_remaining_chroms = num_chroms - 1;

		GIntervals *intervals_fetcher = dynamic_cast<GIntervals *>(scope1d);
		// Keep range-based sharding on in-memory intervals only; non-GIntervals fetchers must stay masked/streaming.
		if (split_align_1d > 0 && allow_multichrom_1d_range_split && intervals_fetcher) {
			GIntervals intervals = *intervals_fetcher;

			int desired_kids = 1;
			uint64_t min_scope = get_min_scope4process();
			uint64_t total_bins = (uint64_t)((range + split_align_1d - 1) / split_align_1d);
			const uint64_t min_bins_per_kid = 50000;
			uint64_t by_bins = max<uint64_t>(1, (total_bins + min_bins_per_kid - 1) / min_bins_per_kid);

			// Floor for bp/kid: with iterator=1, min_bins_per_kid=50000 alone caps
			// each kid at 50 kbp of scope, which on a fast per-bp operation (PWM
			// scoring at ~200 ns/bp ≈ 10 ms work) is dwarfed by the per-kid
			// fork+setup cost (~15 ms). On 5 Mb scopes that meant max_processes
			// kids running ~10 ms of work each — measured 50% slower than the
			// unsplit path. 500 kbp/kid keeps each fork in the >100 ms work range
			// for fast PWM scans while leaving big workloads (e.g. chr15
			// iter=20 with 390 vtracks) capped by max_processes as before.
			const uint64_t min_bp_per_kid_range_split = 500000;
			uint64_t scope_floor = max(min_scope, min_bp_per_kid_range_split);

			// A motif scan (PWM, PWM edit distance, Potts) costs per bp of the bin and its
			// flanks, not per bin: pwm.max at iterator 1000 over 40 Mb is 40000 bins, one kid by
			// the bins cap, though seconds of work. The bp floor alone sizes its kids. Not for
			// k-mer and masked counts: at 2-15 ns per bp a 500 kbp kid is less work than its
			// fork, so they keep the bins cap.
			if ((uint64_t)range > scope_floor) {
				uint64_t by_scope = (uint64_t)((range + scope_floor - 1) / scope_floor);
				desired_kids = (int)min<uint64_t>(max_num_pids, split_by_bp ? by_scope : min(by_scope, by_bins));
			}
			desired_kids = max(desired_kids, 1);

			split_intervals_1d_by_range(intervals, desired_kids, split_align_1d, m_kids_intervals1d);
		} else {

			// GIntervals::range(chromid) and GIntervals::create_masked_copy() have complexity of O(n) (and only O(1) for GIntervalsBigSet).
			// Calling these functions for each chromosome might be painful - O(m x n) (m = num chromosomes)
			// So we are forced to write a designated code for GIntervals for the sake of efficiency. The total complexity for GIntervals is O(n).
			if (intervals_fetcher) {
				GIntervals *intervals = intervals_fetcher;

				m_kids_intervals1d.push_back(new GIntervals());

				for (GIntervals::const_iterator iinterv = intervals->begin(); iinterv != intervals->end(); ++iinterv) {
					if (iinterv != intervals->begin() && iinterv->chromid != (iinterv - 1)->chromid && num_avail_kids) {
						int64_t chrom_range = 0;
						for (GIntervals::const_iterator iinterv2 = iinterv; iinterv2 != intervals->end(); ++iinterv2) {
							if (iinterv->chromid != iinterv2->chromid) 
								break;
							chrom_range += iinterv2->range();
						}

						// should we allocate a new process?
						if ((uint64_t)kid_range > get_min_scope4process() && (uint64_t)range > get_min_scope4process() && (uint64_t)(kid_range + chrom_range) >= (uint64_t)(range / num_avail_kids)) {
							--num_avail_kids;
							kid_range = 0;
							m_kids_intervals1d.push_back(new GIntervals());
						}

						--num_remaining_chroms;
						num_avail_kids = min(num_avail_kids, num_remaining_chroms);
					}

					int64_t interv_range = iinterv->range();
					kid_range += interv_range;
					range -= interv_range;
					((GIntervals *)m_kids_intervals1d.back())->push_back(*iinterv);
				}
			} else {
				set<int> chromids_mask;
				GIntervals all_genome;
				get_all_genome_intervs(all_genome);

				for (GIntervals::const_iterator iinterv = all_genome.begin(); iinterv != all_genome.end(); ++iinterv) {
					int64_t chrom_range = scope1d->range(iinterv->chromid);

					if (!chrom_range) 
						continue;

					if (kid_range && num_avail_kids) {
						// should we allocate a new process?
						if ((uint64_t)kid_range > get_min_scope4process() && (uint64_t)range > get_min_scope4process() && kid_range + chrom_range >= range / num_avail_kids) {
							--num_avail_kids;
							kid_range = 0;
							m_kids_intervals1d.push_back(scope1d->create_masked_copy(chromids_mask));
							chromids_mask.clear();
						}

						--num_remaining_chroms;
						num_avail_kids = min(num_avail_kids, num_remaining_chroms);
					}

					kid_range += chrom_range;
					range -= chrom_range;
					chromids_mask.insert(iinterv->chromid);
				}

				if (!chromids_mask.empty()) 
					m_kids_intervals1d.push_back(scope1d->create_masked_copy(chromids_mask));
			}
		}
//int idx = 0;
//for (vector<GIntervalsFetcher1D *>::iterator i = m_kids_intervals1d.begin(); i != m_kids_intervals1d.end(); ++i){
//GIntervalsFetcher1D *fetcher = *i;
//REprintf("Kid %d:\n", ++idx);
//GIntervals all_genome;
//get_all_genome_intervs(all_genome);
//
//int64_t total_range = 0;
//for (GIntervals::const_iterator iinterv = all_genome.begin(); iinterv != all_genome.end(); ++iinterv) {
//int64_t chrom_range = fetcher->range(iinterv->chromid);
//if (chrom_range) {
//REprintf("\t%s\trange %ld\n", id2chrom(iinterv->chromid).c_str(), chrom_range);
//total_range += chrom_range;
//}
//}
//REprintf("total range: %ld\n\n", total_range);
//}

	} else if (scope2d && scope2d->size()) {
		double surface = scope2d->surface();
		double kid_surface = 0;
		int num_avail_kids = min(max_num_pids, num_chroms) - 1;
		int num_remaining_chroms = num_chroms - 1;

		// GIntervals2D::surface(chromid1, chromid2) and GIntervals2D::create_masked_copy() have complexity of O(n) (and only O(1) for GIntervalsBigSet2D).
		// Calling these functions for each chromosome might be painful - O(m^2 x n) (m = num chromosomes)
		// So we are forced to write a designated code for GIntervals2D for the sake of efficiency. The total complexity for GIntervals is O(n).
		if (dynamic_cast<GIntervals2D *>(scope2d)) {
			GIntervals2D *intervals = (GIntervals2D *)scope2d;

			m_kids_intervals2d.push_back(new GIntervals2D());

			for (GIntervals2D::const_iterator iinterv = intervals->begin(); iinterv != intervals->end(); ++iinterv) {
				if (iinterv != intervals->begin() && !iinterv->is_same_chrom(*(iinterv - 1)) && num_avail_kids) {
					double chrom_surface = 0;
					for (GIntervals2D::const_iterator iinterv2 = iinterv; iinterv2 != intervals->end(); ++iinterv2) {
						if (!iinterv->is_same_chrom(*iinterv2)) 
							break;
						chrom_surface += iinterv2->surface();
					}

					// should we allocate a new process?
					if (kid_surface > get_min_scope4process() && surface > get_min_scope4process() && kid_surface + chrom_surface >= surface / num_avail_kids) {
						--num_avail_kids;
						kid_surface = 0;
						m_kids_intervals2d.push_back(new GIntervals2D());
					}

					--num_remaining_chroms;
					num_avail_kids = min(num_avail_kids, num_remaining_chroms);
				}

				double interv_surface = iinterv->surface();
				kid_surface += interv_surface;
				surface -= interv_surface;
				((GIntervals2D *)m_kids_intervals2d.back())->push_back(*iinterv);
			}
		} else {
			// The chrom-pair universe must be taken from the scope itself, not from the
			// whole-genome 2D intervals set: above gmulticontig.2d.threshold contigs that
			// set is a deferred placeholder with no rows, so this loop never ran, no kid was
			// planned, and every 2D caller silently returned NULL for a scope it was given
			// explicitly. Walking the scope's own populated pairs is also what the
			// partitioner actually needs, and it drops an O(num_chroms^2) walk.
			// (Same idiom as GenomeTrackQuantiles.cpp "Phase 7b", including the (0,0) prime:
			// get_next_chroms() returns the pair *after* the one it is given.)
			vector<ChromPair> scope_chrompairs;
			{
				int chromid1 = 0;
				int chromid2 = 0;

				if (scope2d->size(0, 0))
					scope_chrompairs.push_back(ChromPair(0, 0));
				while (scope2d->get_next_chroms(&chromid1, &chromid2)) {
					if (scope2d->size(chromid1, chromid2))
						scope_chrompairs.push_back(ChromPair(chromid1, chromid2));
				}
			}

			set<ChromPair> chrompairs_mask;

			for (vector<ChromPair>::const_iterator ipair = scope_chrompairs.begin(); ipair != scope_chrompairs.end(); ++ipair) {
				double chrom_surface = scope2d->surface(ipair->chromid1, ipair->chromid2);

				if (!chrom_surface) 
					continue;

				if (kid_surface && num_avail_kids) {
					// should we allocate a new process?
					if (kid_surface > get_min_scope4process() && kid_surface > get_min_scope4process() && kid_surface + chrom_surface >= surface / num_avail_kids) {
						--num_avail_kids;
						kid_surface = 0;
						m_kids_intervals2d.push_back(scope2d->create_masked_copy(chrompairs_mask));
						chrompairs_mask.clear();
					}

					--num_remaining_chroms;
					num_avail_kids = min(num_avail_kids, num_remaining_chroms);
				}

				kid_surface += chrom_surface;
				surface -= chrom_surface;
				chrompairs_mask.insert(*ipair);
			}

			if (!chrompairs_mask.empty())
				m_kids_intervals2d.push_back(scope2d->create_masked_copy(chrompairs_mask));
		}

//int idx = 0;
//for (vector<GIntervalsFetcher2D *>::iterator i = m_kids_intervals2d.begin(); i != m_kids_intervals2d.end(); ++i){
//GIntervalsFetcher2D *fetcher = *i;
//REprintf("Kid %d:\n", ++idx);
//GIntervals2D all_genome;
//get_all_genome_intervs(all_genome);
//
//double total_surface = 0;
//for (GIntervals2D::const_iterator iinterv = all_genome.begin(); iinterv != all_genome.end(); ++iinterv) {
//double chrom_surface = fetcher->surface(iinterv->chromid1(), iinterv->chromid2());
//if (chrom_surface) {
//total_surface += chrom_surface;
//REprintf("\t%s\t%s\tsurface %g\n", id2chrom(iinterv->chromid1()).c_str(), id2chrom(iinterv->chromid2()).c_str(), chrom_surface);
//}
//}
//REprintf("total_surface: %g\n\n", total_surface);
//}
	}

	m_num_planned_kids = max(m_kids_intervals1d.size(), m_kids_intervals2d.size());
	return m_num_planned_kids;
}

int IntervUtils::prepare4multitasking_whole_intervals(GIntervals::const_iterator ibegin, GIntervals::const_iterator iend,
													  uint64_t interval_overhead, uint64_t desired_kids)
{
	m_kids_intervals1d.clear();
	m_kids_intervals2d.clear();
	m_num_planned_kids = 0;

	if (ibegin >= iend)
		return 0;

	uint64_t total_work = 0;
	for (GIntervals::const_iterator iinterv = ibegin; iinterv != iend; ++iinterv)
		total_work += (uint64_t)iinterv->range() + interval_overhead;

	if (!total_work)
		return 0;

	int num_cores = process_cpu_count();
	uint64_t max_num_pids = max<uint64_t>(1, min(get_max_processes2core() * (uint64_t)num_cores, get_max_processes()));

	// The chromosome-based splitters are implicitly bounded by the number of chromosomes; this one
	// is not, so cap it before RdbInitializer::prepare4multitasking errors out on MAX_KIDS.
	max_num_pids = min(max_num_pids, (uint64_t)MAX_KIDS);

	uint64_t num_kids = min(desired_kids, max_num_pids);
	num_kids = min(num_kids, (uint64_t)(iend - ibegin));

	if (num_kids < 2)
		return 0;

	// Kid k takes the intervals whose cumulative work falls in [k/num_kids, (k+1)/num_kids) of the
	// total. The boundary is tested before appending, so every kid gets at least one interval even
	// when a single huge interval spans several shares.
	m_kids_intervals1d.push_back(new GIntervals());

	uint64_t cum_work = 0;
	for (GIntervals::const_iterator iinterv = ibegin; iinterv != iend; ++iinterv) {
		if (m_kids_intervals1d.size() < num_kids && cum_work * num_kids >= total_work * m_kids_intervals1d.size())
			m_kids_intervals1d.push_back(new GIntervals());

		((GIntervals *)m_kids_intervals1d.back())->push_back(*iinterv);
		cum_work += (uint64_t)iinterv->range() + interval_overhead;
	}

	m_num_planned_kids = m_kids_intervals1d.size();
	return m_num_planned_kids;
}

static uint64_t estimate_fixed_bin_bins(GIntervalsFetcher1D *intervals1d, int64_t binsize)
{
	if (!intervals1d || binsize <= 0)
		return 0;

	uint64_t bins = 0;
	intervals1d->begin_iter();
	for (; !intervals1d->isend(); intervals1d->next()) {
		const GInterval &interval = intervals1d->cur_interval();
		int64_t start_bin = (int64_t)floor(interval.start / (double)binsize);
		int64_t end_bin = (int64_t)ceil(interval.end / (double)binsize);
		if (end_bin > start_bin)
			bins += (uint64_t)(end_bin - start_bin);
	}

	return bins;
}

static uint64_t estimate_fixed_rect_bins(GIntervalsFetcher2D *intervals2d, int64_t width, int64_t height)
{
	if (!intervals2d || width <= 0 || height <= 0)
		return 0;

	uint64_t bins = 0;
	intervals2d->begin_iter();
	for (; !intervals2d->isend(); intervals2d->next()) {
		const GInterval2D &interval = intervals2d->cur_interval();
		int64_t start_x = (int64_t)floor(interval.start1() / (double)width);
		int64_t end_x = (int64_t)ceil(interval.end1() / (double)width);
		int64_t start_y = (int64_t)floor(interval.start2() / (double)height);
		int64_t end_y = (int64_t)ceil(interval.end2() / (double)height);
		if (end_x > start_x && end_y > start_y) {
			uint64_t xbins = (uint64_t)(end_x - start_x);
			uint64_t ybins = (uint64_t)(end_y - start_y);
			if (xbins && ybins) {
				uint64_t add = xbins * ybins;
				if (add / xbins != ybins || bins > numeric_limits<uint64_t>::max() - add)
					return numeric_limits<uint64_t>::max();
				bins += add;
			}
		}
	}

	return bins;
}

uint64_t IntervUtils::estimate_num_bins(SEXP iterator_policy, GIntervalsFetcher1D *scope1d, GIntervalsFetcher2D *scope2d) const
{
	if (!iterator_policy || Rf_isNull(iterator_policy))
		return 0;

	if ((Rf_isReal(iterator_policy) || Rf_isInteger(iterator_policy)) && Rf_length(iterator_policy) == 1) {
		int64_t binsize = Rf_isReal(iterator_policy) ? (int64_t)REAL(iterator_policy)[0] : INTEGER(iterator_policy)[0];
		return estimate_fixed_bin_bins(scope1d, binsize);
	}

	if ((Rf_isReal(iterator_policy) || Rf_isInteger(iterator_policy)) && Rf_length(iterator_policy) == 2) {
		int64_t width = Rf_isReal(iterator_policy) ? (int64_t)REAL(iterator_policy)[0] : INTEGER(iterator_policy)[0];
		int64_t height = Rf_isReal(iterator_policy) ? (int64_t)REAL(iterator_policy)[1] : INTEGER(iterator_policy)[1];
		return estimate_fixed_rect_bins(scope2d, width, height);
	}

	return 0;
}

vector<double> IntervUtils::get_kids_scope_share() const
{
	const size_t num_kids = m_kids_intervals1d.size() + m_kids_intervals2d.size();
	vector<double> share;
	double range = 0;

	for (GIntervalsFetcher1D *intervs : m_kids_intervals1d) {
		share.push_back(intervs->range());
		range += share.back();
	}
	if (!m_kids_intervals2d.empty() || range <= 0)
		return vector<double>(num_kids, 1. / max(num_kids, (size_t)1));
	for (double &s : share)
		s /= range;
	return share;
}

uint64_t IntervUtils::get_ram_shm_size() const
{
	// Half the physical RAM, or half the memory limit of the process's cgroup (a batch job's, a
	// container's), which the arena's pages are charged to: once the kids are done the parent
	// copies their results out of the arena into R objects of about the same size, so arena and
	// copy together fit in it. Never more than gmax.mem.usage, the memory the user lets misha's
	// processes use (by default 80% of the same).
	uint64_t ram = process_memory_limit();
	if (!ram)
		ram = physical_memory();
	if (!ram)
		ram = (uint64_t)8e9; // 8 GB, the fallback of get_system_memory()
	return max(min(ram / 2, get_max_mem_usage()), misha::config::MIN_RAM_SHM_SIZE);
}

bool IntervUtils::is_data_size_unlimited() const
{
	return get_max_data_size() >= misha::config::MAX_DATA_SIZE_NO_LIMIT;
}

uint64_t IntervUtils::mappable_records(uint64_t num_records, uint64_t record_size) const
{
	uint64_t size;
	return !__builtin_mul_overflow(num_records, record_size, &size) && rdb::can_map_shared_memory(size) ? num_records : 0;
}

uint64_t IntervUtils::get_kid_buf_size(unsigned num_kids, uint64_t num_bufs, uint64_t record_size, uint64_t fixed_size, uint64_t max_size) const
{
	const uint64_t size = min(max_size, is_data_size_unlimited() ? numeric_limits<uint64_t>::max() : (uint64_t)ceil(get_max_data_size() / (double)num_kids));
	uint64_t ram = get_ram_shm_size();
	if (process_memory_limit()) {
		const uint64_t fixed = num_kids * (fixed_size + 2 * sizeof(uint64_t));
		ram = ram > fixed ? (ram - fixed) / 2 : 0;
	} else if (!is_data_size_unlimited()) {
		uint64_t bufs_size;
		if (!__builtin_mul_overflow(num_bufs * record_size, size, &bufs_size) &&
			!__builtin_add_overflow(bufs_size, num_kids * fixed_size, &bufs_size) && rdb::can_map_shared_memory(bufs_size))
			return size;
	}
	return min(size, max(ram / (max(num_bufs, (uint64_t)1) * record_size), (uint64_t)1));
}

// Original 2-parameter version for backward compatibility
bool IntervUtils::distribute_task(uint64_t res_const_size,    // data size in bytes for all the result
								  uint64_t res_record_size)   // size in bytes per datum in the result
{
	return distribute_task(res_const_size, res_record_size, rdb::MT_MODE_MMAP);
}

// New 3-parameter version with explicit mode
bool IntervUtils::distribute_task(uint64_t res_const_size,    // data size in bytes for all the result
								  uint64_t res_record_size,   // size in bytes per datum in the result
								  rdb::MultitaskingMode mode)
{
	return distribute_task(res_const_size, res_record_size, mode, 0);
}

bool IntervUtils::distribute_task(uint64_t res_const_size,    // data size in bytes for all the result
								  uint64_t res_record_size,   // size in bytes per datum in the result
								  rdb::MultitaskingMode mode,
								  uint64_t max_records,
								  unsigned num_results)
{
	// For now, we only support MMAP mode in this function
	// MT_MODE_SINGLE should be handled by the caller (not calling distribute_task at all)
	if (mode != rdb::MT_MODE_MMAP)
		verror("distribute_task called with unsupported mode %d", mode);

	uint64_t data_size_limit;
	if (__builtin_mul_overflow(get_max_data_size(), (uint64_t)num_results, &data_size_limit))
		data_size_limit = numeric_limits<uint64_t>::max();
	uint64_t max_records_limit = data_size_limit;
	if (max_records > 0 && max_records < max_records_limit)
		max_records_limit = max_records;

	// Saturated: the product overflowed for a large limit (gmax.data.size = Inf) and mapped a
	// tiny arena that the kids then wrote past.
	uint64_t max_res_size, const_size;
	if (__builtin_mul_overflow((uint64_t)m_num_planned_kids, res_const_size, &const_size))
		const_size = numeric_limits<uint64_t>::max();
	if (__builtin_mul_overflow(max_records_limit, res_record_size, &max_res_size) ||
		__builtin_add_overflow(max_res_size, const_size, &max_res_size) ||
		max_res_size > ((uint64_t)1 << 62))
		max_res_size = (uint64_t)1 << 62;

	// Under a cgroup's memory limit an arena larger than that allows is mapped all the same, and the
	// kernel kills a process that writes too much of it: size it from the limit from the start,
	// unless the kids' fixed-size blocks do not fit into it. A result that exceeds it fails in
	// allocate_res().
	// With set_record_bytes() the records that fit in the memory are counted, and the arena takes them.
	uint64_t ram_shm_size = get_ram_shm_size();
	uint64_t records_size;
	if (res_record_size && max_memory_records() != numeric_limits<uint64_t>::max() &&
		!__builtin_mul_overflow(max_memory_records() + 1, res_record_size, &records_size) &&
		!__builtin_add_overflow(records_size, const_size, &records_size))
		ram_shm_size = max(ram_shm_size, records_size);
	const bool res_size_from_limit = process_memory_limit() && max_res_size > ram_shm_size && const_size <= ram_shm_size;
	if (res_size_from_limit)
		max_res_size = ram_shm_size;

	try {
		rdb::prepare4multitasking(res_const_size, res_record_size, max_res_size, get_max_mem_usage(), m_num_planned_kids, res_size_from_limit);
	} catch (TGLException &e) {
		// The arena is sized for the most the limit allows, which cannot always be mapped:
		// gmax.data.size = Inf or unset means no limit, and a large finite limit can ask for more
		// than RAM and swap. Map one sized from RAM instead. The pages are only committed as the
		// kids write results, and a result that really exceeds this arena fails in allocate_res()
		// with the usual "Result size exceeded".
		// Only when the limit sized the arena: a caller that sized it from its own estimate
		// (gextract, gscreen) backs off the estimate first and then runs serially. And only
		// when the kids' fixed-size blocks fit into it: otherwise every kid would scan its share
		// and then fail, which a finite limit too large to map (gquantiles, gcor) used to report
		// at once.
		if (max_records_limit != data_size_limit || max_res_size <= ram_shm_size || const_size > ram_shm_size ||
			!strstr(e.msg(), "Failed to allocate shared memory"))
			throw;
		rdb::prepare4multitasking(res_const_size, res_record_size, ram_shm_size, get_max_mem_usage(), m_num_planned_kids, true);
	}

	rdb::set_kids_iu(this);

	rdb::warn_if_forks_are_slow(m_envir, m_kids_intervals1d.size() + m_kids_intervals2d.size());

	for (vector<GIntervalsFetcher1D *>::const_iterator ikid_intervs = m_kids_intervals1d.begin(); ikid_intervs != m_kids_intervals1d.end(); ++ikid_intervs) {
		if (!launch_process()) {
			m_config.start_kid();
			return true;
		}
	}

	for (vector<GIntervalsFetcher2D *>::const_iterator ikid_intervs = m_kids_intervals2d.begin(); ikid_intervs != m_kids_intervals2d.end(); ++ikid_intervs) {
		if (!launch_process()) {
			m_config.start_kid();
			return true;
		}
	}

	wait_for_kids(*this, num_results);
	return false;
}

void ChainIntervals::verify_no_src_overlaps(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom) const
{
	for (const_iterator iinterv = begin() + 1; iinterv < end(); ++iinterv) {
		if (ChainInterval::SrcCompare()(*iinterv, *(iinterv - 1)))
			TGLError<ChainIntervals>(UNSORTED_INTERVALS, "To verify overlaps chain intervals must be sorted by source");

		if (iinterv->chromid_src == (iinterv - 1)->chromid_src && (iinterv - 1)->end_src > iinterv->start_src)
			TGLError<ChainIntervals>(OVERLAPPING_INTERVAL, "Source of chain intervals %s and %s overlap",
					(iinterv - 1)->tostring(chromkey, src_id2chrom).c_str(), iinterv->tostring(chromkey, src_id2chrom).c_str());
	}
}

void ChainIntervals::verify_no_tgt_overlaps(const GenomeChromKey &chromkey, const vector<string> &src_id2chrom) const
{
	for (const_iterator iinterv = begin() + 1; iinterv < end(); ++iinterv) {
		if (*iinterv < *(iinterv - 1))
			TGLError<ChainIntervals>(UNSORTED_INTERVALS, "To verify overlaps chain intervals must be sorted by target");

		if (iinterv->chromid == (iinterv - 1)->chromid && (iinterv - 1)->end > iinterv->start)
			TGLError<ChainIntervals>(OVERLAPPING_INTERVAL, "Target of chain intervals %s and %s overlap",
					(iinterv - 1)->tostring(chromkey, src_id2chrom).c_str(), iinterv->tostring(chromkey, src_id2chrom).c_str());
	}
}

void ChainIntervals::handle_src_overlaps(const string &policy, const GenomeChromKey &chromkey, const vector<string> &src_id2chrom)
{
	if (policy == "error") {
		verify_no_src_overlaps(chromkey, src_id2chrom);
	} else if (policy == "keep") {
		// Do nothing - allow overlapping source intervals
	} else if (policy == "discard") {
		// Keep only the source bases that a single chain interval covers. A chain
		// interval maps the same way read from either side (minus strand too), so
		// run the target-side trim on intervals with the two sides swapped.
		auto swap_sides = [this]() {
			for (ChainInterval &ci : *this) {
				std::swap(ci.chromid, ci.chromid_src);
				std::swap(ci.start, ci.start_src);
				std::swap(ci.end, ci.end_src);
			}
		};
		swap_sides();
		sort_by_tgt();
		handle_tgt_overlaps("discard", chromkey, src_id2chrom);
		swap_sides();
		sort_by_src();
	} else if (policy == "discard_intervals") {
		// Mark all intervals that have overlapping sources. Sorted by source
		// start, interval i overlaps an earlier one iff the largest end_src
		// before it on its chrom exceeds its start; comparing only with i-1
		// missed A [0,100) vs C [50,150) with B [10,20) between them.
		vector<bool> to_discard(size(), false);
		int64_t max_end_src = 0;

		for (size_t i = 1; i < size(); ++i) {
			if ((*this)[i-1].chromid_src != (*this)[i].chromid_src) {
				max_end_src = 0;
				continue;
			}
			max_end_src = max(max_end_src, (*this)[i-1].end_src);
			if (max_end_src > (*this)[i].start_src)
				to_discard[i] = true;
			// i-1 overlaps a later interval iff it overlaps i, the later one
			// with the smallest start
			if ((*this)[i-1].end_src > (*this)[i].start_src)
				to_discard[i-1] = true;
		}

		// Remove marked intervals
		iterator new_end = begin();
		for (size_t i = 0; i < size(); ++i) {
			if (!to_discard[i]) {
				if (new_end != begin() + i)
					*new_end = (*this)[i];
				++new_end;
			}
		}
		erase(new_end, end());
	} else {
		TGLError("Invalid source overlap policy: %s. Must be 'error', 'keep', 'discard', or 'discard_intervals'", policy.c_str());
	}
}

void ChainIntervals::handle_tgt_overlaps(const string &policy, const GenomeChromKey &chromkey, const vector<string> &src_id2chrom)
{
	string effective_policy = policy;
	if (effective_policy == "auto")
		effective_policy = "auto_score";

	if (effective_policy == "error") {
		verify_no_tgt_overlaps(chromkey, src_id2chrom);
		return;
	}

	if (empty() || effective_policy == "keep")
		return;

	struct Event {
		int64_t pos;
		bool is_start;
		size_t idx;
		bool operator<(const Event &other) const {
			if (pos != other.pos)
				return pos < other.pos;
			if (is_start != other.is_start)
				return is_start < other.is_start; // closes before opens at same coordinate
			return idx < other.idx;
		}
	};

	auto append_slice = [](vector<ChainInterval> &out,
	                       const ChainInterval &interval,
	                       int64_t seg_start,
	                       int64_t seg_end,
	                       bool allow_merge) {
		if (seg_end <= seg_start)
			return;

		ChainInterval slice = interval;
		slice.start = seg_start;
		slice.end = seg_end;
		if (slice.strand == 0) {
			// Plus strand: target and source run in the same direction.
			const int64_t delta = seg_start - interval.start;
			slice.start_src = interval.start_src + delta;
			slice.end_src = slice.start_src + (seg_end - seg_start);
		} else {
			// Minus strand: target and source run in OPPOSITE directions, so a
			// target slice maps to the mirrored source range. Computing the source
			// coords with the forward formula (the previous behaviour) gave a
			// truncated/split minus chain the source coordinates of the discarded
			// half, inverting the lifted source<->target correspondence.
			slice.start_src = interval.start_src + (interval.end - seg_end);
			slice.end_src = interval.start_src + (interval.end - seg_start);
		}

		if (allow_merge && !out.empty()) {
			ChainInterval &prev = out.back();
			// On a reversed interval the next target slice lies just before the
			// previous one in source coordinates
			const bool src_adjacent = slice.strand == 0 ? prev.end_src == slice.start_src
			                                            : prev.start_src == slice.end_src;
			if (prev.chromid == slice.chromid &&
			    prev.chain_id == slice.chain_id &&
			    prev.strand == slice.strand &&
			    prev.chromid_src == slice.chromid_src &&
			    prev.strand_src == slice.strand_src &&
			    prev.end == slice.start &&
			    src_adjacent) {
				prev.end = slice.end;
				if (slice.strand == 0)
					prev.end_src = slice.end_src;
				else
					prev.start_src = slice.start_src;
				return;
			}
		}

		out.push_back(slice);
	};

	if (effective_policy == "discard_intervals") {
		vector<char> to_discard(size(), 0);

		size_t idx = 0;
		while (idx < size()) {
			const int chromid = (*this)[idx].chromid;
			size_t chrom_end = idx;
			while (chrom_end < size() && (*this)[chrom_end].chromid == chromid)
				++chrom_end;

			vector<Event> events;
			events.reserve((chrom_end - idx) * 2);
			for (size_t k = idx; k < chrom_end; ++k) {
				events.push_back({ (*this)[k].start, true, k });
				events.push_back({ (*this)[k].end, false, k });
			}
			sort(events.begin(), events.end());

			std::set<size_t> active;
			size_t e = 0;
			while (e < events.size()) {
				int64_t pos = events[e].pos;
				while (e < events.size() && events[e].pos == pos && !events[e].is_start) {
					active.erase(events[e].idx);
					++e;
				}
				while (e < events.size() && events[e].pos == pos && events[e].is_start) {
					active.insert(events[e].idx);
					++e;
				}
				if (e >= events.size())
					break;

				int64_t next_pos = events[e].pos;
				if (next_pos <= pos || active.size() <= 1)
					continue;

				for (size_t active_idx : active)
					to_discard[active_idx] = 1;
			}

			idx = chrom_end;
		}

		iterator new_end = begin();
		for (size_t i = 0; i < size(); ++i) {
			if (to_discard[i])
				continue;
			if (new_end != begin() + i)
				*new_end = (*this)[i];
			++new_end;
		}
		erase(new_end, end());
		return;
	}

	auto pick_by_score = [this](const std::set<size_t> &active) {
		size_t best = *active.begin();
		for (size_t idx : active) {
			const ChainInterval &candidate = (*this)[idx];
			const ChainInterval &current = (*this)[best];
			if (candidate.score > current.score)
				best = idx;
			else if (candidate.score == current.score) {
				const int64_t cand_span = candidate.end - candidate.start;
				const int64_t curr_span = current.end - current.start;
				if (cand_span > curr_span)
					best = idx;
				else if (cand_span == curr_span && candidate.chain_id < current.chain_id)
					best = idx;
			}
		}
		return best;
	};

	auto pick_by_length = [this](const std::set<size_t> &active) {
		size_t best = *active.begin();
		for (size_t idx : active) {
			const ChainInterval &candidate = (*this)[idx];
			const ChainInterval &current = (*this)[best];
			const int64_t cand_span = candidate.end - candidate.start;
			const int64_t curr_span = current.end - current.start;
			if (cand_span > curr_span)
				best = idx;
			else if (cand_span == curr_span) {
				if (candidate.score > current.score)
					best = idx;
				else if (candidate.score == current.score && candidate.chain_id < current.chain_id)
					best = idx;
			}
		}
		return best;
	};

	auto pick_first = [this](const std::set<size_t> &active) {
		size_t best = *active.begin();
		for (size_t idx : active) {
			if ((*this)[idx].chain_id < (*this)[best].chain_id)
				best = idx;
		}
		return best;
	};

	const bool is_auto_policy = effective_policy == "auto_first" ||
	                            effective_policy == "auto_longer" ||
	                            effective_policy == "auto_score";

	if (!is_auto_policy && effective_policy != "agg" && effective_policy != "discard")
		TGLError("Invalid target overlap policy: %s. Must be 'error', 'keep', 'auto_first', 'auto_longer', 'auto_score', 'agg', 'discard', or 'discard_intervals'", effective_policy.c_str());

	vector<ChainInterval> resolved;
	resolved.reserve(size() * 2);

	size_t idx = 0;
	while (idx < size()) {
		const int chromid = (*this)[idx].chromid;
		size_t chrom_end = idx;
		while (chrom_end < size() && (*this)[chrom_end].chromid == chromid)
			++chrom_end;

		vector<Event> events;
		events.reserve((chrom_end - idx) * 2);
		for (size_t k = idx; k < chrom_end; ++k) {
			events.push_back({ (*this)[k].start, true, k });
			events.push_back({ (*this)[k].end, false, k });
		}
		sort(events.begin(), events.end());

		std::set<size_t> active;
		size_t e = 0;
		while (e < events.size()) {
			int64_t pos = events[e].pos;
			while (e < events.size() && events[e].pos == pos && !events[e].is_start) {
				active.erase(events[e].idx);
				++e;
			}
			while (e < events.size() && events[e].pos == pos && events[e].is_start) {
				active.insert(events[e].idx);
				++e;
			}
			if (e >= events.size())
				break;

			int64_t next_pos = events[e].pos;
			if (next_pos <= pos || active.empty())
				continue;

			if (active.size() == 1) {
				// Only the auto policies join a winner's slices back together. "agg" keeps
				// its pieces apart, and "discard" keeps the pieces it is given: as the
				// source-side pass it must not merge the "agg" pieces of the target pass.
				append_slice(resolved, (*this)[*active.begin()], pos, next_pos, is_auto_policy);
				continue;
			}

			// "discard": a segment covered by several intervals maps nowhere
			if (effective_policy == "discard")
				continue;

			if (effective_policy == "agg") {
				for (size_t active_idx : active)
					append_slice(resolved, (*this)[active_idx], pos, next_pos, false);
				continue;
			}

			size_t winner = 0;
			if (effective_policy == "auto_score")
				winner = pick_by_score(active);
			else if (effective_policy == "auto_longer")
				winner = pick_by_length(active);
			else
				winner = pick_first(active);

			append_slice(resolved, (*this)[winner], pos, next_pos, true);
		}

		idx = chrom_end;
	}

	assign(resolved.begin(), resolved.end());
}

void ChainIntervals::buildSrcAux()
{
	const size_t n = size();
	m_pmax_end_src.assign(n, 0);

	if (n == 0)
		return;

	// Build chrom slices: first/last indices per chromid_src
	// chromid_src is a small dense int assigned by convert_rchain_intervs()
	// Track max id to size vectors
	m_max_src_chromid = -1;
	for (const auto &ci : *this)
		m_max_src_chromid = std::max(m_max_src_chromid, ci.chromid_src);

	// Initialize with sentinel values
	m_chrom_first.assign((size_t)m_max_src_chromid + 1, (size_t)-1);
	m_chrom_last_excl.assign((size_t)m_max_src_chromid + 1, (size_t)-1);

	// Fill first/last indices and compute prefix-max per chromosome
	size_t i = 0;
	while (i < n) {
		const int chrom = (*this)[i].chromid_src;
		size_t first = i;
		if (m_chrom_first[chrom] == (size_t)-1)
			m_chrom_first[chrom] = first;

		// Walk this chromosome slice and build prefix-max
		int64_t pmax = std::numeric_limits<int64_t>::min();
		for (; i < n && (*this)[i].chromid_src == chrom; ++i) {
			const auto &ci = (*this)[i];
			const int64_t end_src = ci.end_src;
			pmax = std::max(pmax, end_src);
			m_pmax_end_src[i] = pmax;
		}
		m_chrom_last_excl[chrom] = i; // exclusive end
	}
}

ChainIntervals::const_iterator ChainIntervals::map_interval(const GInterval &src_interval, GIntervals &tgt_intervs, ChainIntervals::const_iterator hint, std::vector<ChainMappingMetadata> *metadata)
{
	tgt_intervs.clear();
	if (metadata)
		metadata->clear();

	if (empty())
		return end();

	if (front().chromid_src > src_interval.chromid || (front().chromid_src == src_interval.chromid && front().start_src >= src_interval.end))
		return begin();

	// Query entirely past all chains?  Cross-chromosome: query's chromosome is
	// beyond the last chain's.  Same-chromosome: query starts at/after the
	// maximum source reach on that chromosome -- use the per-chrom prefix-max of
	// end_src, NOT back()'s own end_src, which is not the max reach when source
	// chains overlap (a wider earlier chain can reach past the last-by-start one).
	if (back().chromid_src < src_interval.chromid)
		return end() - 1;
	if (back().chromid_src == src_interval.chromid) {
		const size_t lastEx = m_chrom_last_excl[src_interval.chromid];
		if (m_pmax_end_src[lastEx - 1] <= src_interval.start)
			return end() - 1;
	}

	if (check_first_overlap_src(hint, src_interval))
		return add2tgt(hint, src_interval, tgt_intervs, metadata);

	// Note: hint+1 fast path removed to handle non-consecutive overlapping chains correctly
	// With overlapping sources, hint+1 might overlap but not be the *first* overlap

	// run the binary search
	const_iterator istart_interval = begin();
	const_iterator iend_interval = end();

	while (iend_interval - istart_interval > 1) {
		const_iterator imid_interval = istart_interval + (iend_interval - istart_interval) / 2;

		// If mid overlaps, use prefix-max to find the first overlapping chain
		if (imid_interval->do_overlap_src(src_interval)) {
			// Use prefix-max to find the true first overlap, not just consecutive first
			const int qchrom = src_interval.chromid;
			if (qchrom < 0 || qchrom > m_max_src_chromid || m_chrom_first[qchrom] == (size_t)-1) {
				// Shouldn't happen due to guards above, but fallback to consecutive scan
				const_iterator first_overlap = imid_interval;
				while (first_overlap > begin() && (first_overlap - 1)->do_overlap_src(src_interval))
					--first_overlap;
				return add2tgt(first_overlap, src_interval, tgt_intervs, metadata);
			}

			size_t first = m_chrom_first[qchrom];
			size_t mid_idx = imid_interval - begin();

			// Binary search leftmost L in [first..mid_idx] with pmax_end[L] > query.start
			// We know mid overlaps, so pmax_end[mid_idx] > query.start
			size_t lo = first, hi = mid_idx;
			while (lo < hi) {
				size_t mid = lo + (hi - lo) / 2;
				if (m_pmax_end_src[mid] > src_interval.start)
					hi = mid;
				else
					lo = mid + 1;
			}
			return add2tgt(begin() + lo, src_interval, tgt_intervs, metadata);
		}

		// is mid_interval < interval?
		if (imid_interval->chromid_src < src_interval.chromid || (imid_interval->chromid_src == src_interval.chromid && imid_interval->start_src < src_interval.start))
			istart_interval = imid_interval;
		else
			iend_interval = imid_interval;
	}

	// After binary search, use prefix-max to find the first overlapping chain efficiently
	// Get chromosome slice bounds for this source chromosome
	const int qchrom = src_interval.chromid;

	// Guard: if chromosome doesn't exist in our slices (shouldn't happen due to fast guards above)
	if (qchrom < 0 || qchrom > m_max_src_chromid || m_chrom_first[qchrom] == (size_t)-1) {
		// Fallback to checking iend_interval
		if (iend_interval != end() && iend_interval->do_overlap_src(src_interval))
			return add2tgt(iend_interval, src_interval, tgt_intervs, metadata);
		return istart_interval;
	}

	size_t first = m_chrom_first[qchrom];
	size_t lastEx = m_chrom_last_excl[qchrom];

	// Recompute pos: last index with start_src < query.start within [first, lastEx)
	const_iterator slice_begin = begin() + first;
	const_iterator slice_end = begin() + lastEx;
	auto lb = std::lower_bound(slice_begin, slice_end, src_interval.start,
		[](const ChainInterval &ci, int64_t qstart) {
			return ci.start_src < qstart;
		});

	// lower_bound returns first with start_src >= qstart; we want last < qstart
	ptrdiff_t pos_abs = (lb == slice_begin) ? -1 : (lb - begin() - 1);

	if (pos_abs >= 0) {
		size_t pos = (size_t)pos_abs;
		// Check if there exists an earlier overlap from the left: pmax_end[pos] > query.start
		if (m_pmax_end_src[pos] > src_interval.start) {
			// Binary search leftmost L in [first..pos] with pmax_end[L] > query.start
			size_t lo = first, hi = pos;
			while (lo < hi) {
				size_t mid = lo + (hi - lo) / 2;
				if (m_pmax_end_src[mid] > src_interval.start)
					hi = mid;
				else
					lo = mid + 1;
			}
			// Start enumeration from lo
			const_iterator last_checked = add2tgt(begin() + lo, src_interval, tgt_intervs, metadata);
			// Optimize hint for next query: return pos if it's ahead and in same chrom
			if (pos >= (size_t)(last_checked - begin()) && pos < lastEx)
				return begin() + pos;
			return last_checked;
		}
	}

	// No chain starting before the query reaches into it. The leftmost overlap, if
	// any, is then the first chain whose start_src >= query.start (lb). The previous
	// code checked iend_interval here, which after the binary search need not equal
	// lb, so a query that starts at or before its only overlapping chain was dropped
	// (e.g. a carried hint had advanced past that chain).
	if (lb != slice_end && lb->do_overlap_src(src_interval))
		return add2tgt(lb, src_interval, tgt_intervs, metadata);

	// Nothing overlaps
	return istart_interval;
}

ChainIntervals::const_iterator ChainIntervals::add2tgt(const_iterator hint, const GInterval &src_interval, GIntervals &tgt_intervs, std::vector<ChainMappingMetadata> *metadata)
{
	const_iterator last_checked = hint;

	// Temporary storage for all mapped intervals with their metadata
	struct MappedInterval {
		GInterval interval;
		double score;
		int64_t chain_id;
		int64_t span;
		const_iterator chain_iter;
		int     chromid_src;
		int64_t start_src_mapped;  // Intersection start (common_start)
		int64_t end_src_mapped;    // Intersection end (common_end)
	};
	std::vector<MappedInterval> all_mapped;

	// Continue until we reach a chain whose start_src >= src_interval.end or different chromid
	// This handles the case where overlapping source regions cause non-consecutive overlapping chains
	while (hint != end() && hint->chromid_src == src_interval.chromid && hint->start_src < src_interval.end) {
		// Quick early exit: if chain ends before query starts, no overlap possible
		if (hint->end_src <= src_interval.start) {
			last_checked = hint;
			++hint;
			continue;
		}

		if (hint->do_overlap_src(src_interval)) {
			int64_t common_start = max(hint->start_src, src_interval.start);
			int64_t common_end = min(hint->end_src, src_interval.end);

			int64_t tgt_start, tgt_end;
			if (hint->strand == 0) {
				// Target is on + strand: offset goes in positive direction
				tgt_start = hint->start + common_start - hint->start_src;
				tgt_end = hint->start + common_end - hint->start_src;
			} else {
				// Target is on - strand: offset goes in negative direction
				tgt_start = hint->end - (common_end - hint->start_src);
				tgt_end = hint->end - (common_start - hint->start_src);
			}

			MappedInterval mapped;
			mapped.interval = GInterval(hint->chromid, tgt_start, tgt_end, hint->strand);
			mapped.score = hint->score;
			mapped.chain_id = hint->chain_id;
			mapped.span = tgt_end - tgt_start;
			mapped.chain_iter = hint;
			mapped.chromid_src = hint->chromid_src;
			mapped.start_src_mapped = common_start;
			mapped.end_src_mapped = common_end;
			all_mapped.push_back(mapped);

			last_checked = hint;
			++hint;
		} else {
			// No overlap, but continue scanning in case there are non-consecutive overlaps
			last_checked = hint;
			++hint;
		}
	}

	// Apply score-based filtering if policy is auto_score
	if (m_tgt_overlap_policy == "auto_score" || m_tgt_overlap_policy == "auto") {
		if (!all_mapped.empty()) {
			// Build list of intervals to keep after score-based filtering
			std::vector<bool> keep(all_mapped.size(), true);

			// For each pair of overlapping target intervals, discard the worse one
			for (size_t i = 0; i < all_mapped.size(); ++i) {
				if (!keep[i]) continue;

				for (size_t j = i + 1; j < all_mapped.size(); ++j) {
					if (!keep[j]) continue;

					// Check if intervals overlap
					const GInterval &int_i = all_mapped[i].interval;
					const GInterval &int_j = all_mapped[j].interval;

					if (int_i.chromid == int_j.chromid && int_i.start < int_j.end && int_j.start < int_i.end) {
						// They overlap - compare and keep the better one
						bool i_wins;

						// Compare by score first
						if (all_mapped[i].score != all_mapped[j].score) {
							i_wins = all_mapped[i].score > all_mapped[j].score;
						}
						// If scores equal, compare by span
						else if (all_mapped[i].span != all_mapped[j].span) {
							i_wins = all_mapped[i].span > all_mapped[j].span;
						}
						// If spans also equal, use chain_id (lower is better for stability)
						else {
							i_wins = all_mapped[i].chain_id < all_mapped[j].chain_id;
						}

						if (i_wins) {
							keep[j] = false;
						} else {
							keep[i] = false;
							break; // i is discarded, no need to compare further
						}
					}
				}
			}

			// Copy filtered intervals to output
			for (size_t i = 0; i < all_mapped.size(); ++i) {
				if (keep[i]) {
					tgt_intervs.push_back(all_mapped[i].interval);
					if (metadata) {
						ChainMappingMetadata meta;
						meta.score = all_mapped[i].score;
						meta.chain_id = all_mapped[i].chain_id;
						meta.chromid_src = all_mapped[i].chromid_src;
						meta.start_src = all_mapped[i].start_src_mapped;
						meta.end_src = all_mapped[i].end_src_mapped;
						metadata->push_back(meta);
					}
				}
			}
		}
	} else {
		// For other policies (keep, etc.), add all intervals
		for (const auto &mapped : all_mapped) {
			tgt_intervs.push_back(mapped.interval);
			if (metadata) {
				ChainMappingMetadata meta;
				meta.score = mapped.score;
				meta.chain_id = mapped.chain_id;
				meta.chromid_src = mapped.chromid_src;
				meta.start_src = mapped.start_src_mapped;
				meta.end_src = mapped.end_src_mapped;
				metadata->push_back(meta);
			}
		}
	}

	return (last_checked != end()) ? last_checked : (hint != begin()) ? hint - 1 : begin();
}
