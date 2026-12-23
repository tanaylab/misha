#include <algorithm>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <set>

#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"

#include "AggregationHelpers.h"
#include "BigWig.h"
#include "GenomeArraysCsv.h"
#include "GenomeTrackFixedBin.h"
#include "GenomeTrackSparse.h"
#include "Wig.h"

using namespace std;
using namespace rdb;

// Formats names as "a, b, c (and N more)". "N+" when the count itself was capped.
string format_chrom_names(const vector<string> &names, uint64_t total, bool truncated)
{
	string res;

	for (size_t i = 0; i < names.size(); ++i) {
		if (i)
			res += ", ";
		res += names[i];
	}

	if (total > names.size()) {
		char buf[100];
		snprintf(buf, sizeof(buf), "%s(and %llu%s more)", names.empty() ? "" : " ",
		         (unsigned long long)(total - names.size()), truncated ? "+" : "");
		res += buf;
	}
	return res;
}

static string format_db_chroms(const GenomeChromKey &chromkey)
{
	vector<string> names;
	size_t shown = min((size_t)chromkey.get_num_chroms(), (size_t)UnknownChroms::MAX_REPORTED);

	for (size_t i = 0; i < shown; ++i)
		names.push_back(chromkey.id2chrom((int)i));
	return format_chrom_names(names, chromkey.get_num_chroms(), false);
}

string format_alias_hint(SEXP envir)
{
	string hint = "Chromosome aliases are resolved automatically (chr1 <-> 1, M <-> MT, plus ";

	hint += get_groot(envir);
	hint += "/chrom_aliases.tsv if present). If the file's names should map to database chromosomes, "
	        "add them to that file (tab separated: canonical<TAB>alias<TAB>source) and reload the database "
	        "with gdb.init(rescan = TRUE), or rename the chromosomes in the file.";
	return hint;
}

// A file that named chromosomes and matched none of them contributes nothing to the track:
// whatever the track would end up holding (all NaN, or defval everywhere) comes from nowhere
// in the file. Refuse before writing anything.
//
// A file that matched some of them is a different matter, and is left to
// report_skipped_chroms below. The distinction the importer can actually make here is
// between names in the file that resolved and names that did not - not between database
// chromosomes the file covered and ones it did not. A chr1-only bedGraph dropped nothing,
// so it is silent; it is unmatched names that prove data in the file never reached the track.
void verify_chroms_matched(const GenomeChromKey &chromkey, const char *fname,
                                  const UnknownChroms &unknown, uint64_t num_matched, SEXP envir)
{
	if (unknown.empty() || num_matched)
		return;

	verror("None of the chromosome names in %s exist in the genome database: no data from the file would reach the track.\n"
	       "File chromosomes: %s.\n"
	       "Database chromosomes: %s.\n"
	       "%s",
	       fname, format_chrom_names(unknown.names(), unknown.num(), unknown.truncated()).c_str(),
	       format_db_chroms(chromkey).c_str(), format_alias_hint(envir).c_str());
}

// Reports the names dropped by an import that did produce data. Which channel it goes to
// depends on what was dropped, because the two cases are not equally alarming:
//
//   - a scaffold / patch / unplaced contig (chrUn_*, *_random, GL000220.1): a database built
//     from the main chromosomes deliberately does not have it, no alias can fix it, and this
//     is what every whole-genome bigWig looks like. A message: visible and in order, and it
//     cannot be aggregated away into "there were 50 or more warnings".
//   - a primary chromosome (chr7, X): the database was supposed to have that one, so the
//     naming is probably wrong. A warning, with the alias hint. Mitochondria are the first
//     kind, not this one - see UnknownChroms.
void report_skipped_chroms(const char *fname, const UnknownChroms &unknown, uint64_t num_matched, SEXP envir)
{
	if (unknown.empty())
		return;

	char msg[10000];
	const char *severity;

	if (unknown.primary_names().empty()) {
		snprintf(msg, sizeof(msg),
		         "%llu%s chromosome name(s) in %s do not exist in the genome database and were skipped: %s. "
		         "Data for the remaining %llu chromosome(s) was imported.",
		         (unsigned long long)unknown.num(), unknown.truncated() ? "+" : "", fname,
		         format_chrom_names(unknown.names(), unknown.num(), unknown.truncated()).c_str(),
		         (unsigned long long)num_matched);
		severity = "message";
	} else {
		snprintf(msg, sizeof(msg),
		         "%llu%s chromosome name(s) in %s do not exist in the genome database and were skipped, among them "
		         "primary chromosome(s): %s. Data for the remaining %llu chromosome(s) was imported. %s",
		         (unsigned long long)unknown.num(), unknown.truncated() ? "+" : "", fname,
		         format_chrom_names(unknown.primary_names(), unknown.num_primary(), false).c_str(),
		         (unsigned long long)num_matched, format_alias_hint(envir).c_str());
		severity = "warning";
	}

	// Queued for .gcall() to raise once the call has returned (see add_pending_diagnostic
	// for why it cannot be raised here), and only once the import can no longer fail.
	add_pending_diagnostic(envir, severity, msg);
}

// Warns about the records of an import that ran past the end of their chromosome. Like
// report_skipped_chroms, it may only be called once the import can no longer fail.
static void report_clipped(const char *fname, uint64_t num_clipped, uint64_t num_dropped, const string &first_clipped, SEXP envir)
{
	if (!num_clipped && !num_dropped)
		return;

	char msg[10000];
	snprintf(msg, sizeof(msg),
	         "File %s: %llu record(s) running past the end of their chromosome were clipped to it, and %llu record(s) "
	         "starting at or past the chromosome end were dropped; the first: %s",
	         fname, (unsigned long long)num_clipped, (unsigned long long)num_dropped, first_clipped.c_str());
	add_pending_diagnostic(envir, "warning", msg);
}

// Turns records into the bins of a dense track as they arrive. Records must be sorted and must
// not overlap. A bin is the mean over its bases: a base under a record takes the record's value,
// any other base (or one under a NaN record) takes defval, and a bin left with no value is NaN.
// With another aggregation (gtrack.import(func = ...)) a bin is what gtrack.create_dense computes for
// the records with that func: the same values, in the same order, through the same arithmetic.
class DenseBinner {
public:
	DenseBinner(GenomeTrackFixedBin &track, uint64_t binsize, uint64_t chromsize, double defval, Progress_reporter &progress,
	            AggregationType agg = AggregationType::WEIGHTED_MEAN) :
		m_track(track), m_binsize(binsize), m_chromsize(chromsize), m_defval(defval), m_progress(progress), m_agg(agg) { m_bins.reserve(10000); }

	void add(uint64_t start, uint64_t end, float v)
	{
		// The parsers guarantee this; a record that broke it would loop past the chromosome end.
		if (start < m_bin_start || start > end || end > m_chromsize)
			verror("Internal error: import record %llu-%llu is out of order or outside the chromosome",
			       (unsigned long long)start, (unsigned long long)end);

		while (m_bin_start + m_binsize <= start)
			next_bin();

		while (1) {
			uint64_t bin_end = min(m_bin_start + m_binsize, m_chromsize);
			uint64_t overlap_len = min(end, bin_end) - max(start, m_bin_start);

			if (!std::isnan(v)) {
				if (m_agg == AggregationType::WEIGHTED_MEAN)
					// in double: a float product overflows to Inf for a value above FLT_MAX / overlap_len
					m_sum += (double)v * overlap_len;
				else
					add_contribution((double)v, overlap_len, bin_end - m_bin_start);
				m_covered += overlap_len;
			}
			if (end <= bin_end)
				break;
			next_bin();
		}
	}

	void finish()
	{
		while (m_bin_start < m_chromsize)
			next_bin();
		write();
	}

private:
	GenomeTrackFixedBin &m_track;
	uint64_t             m_binsize;
	uint64_t             m_chromsize;
	double               m_defval;
	Progress_reporter   &m_progress;
	AggregationType      m_agg;
	uint64_t             m_bin_start{0};
	double               m_sum{0};
	uint64_t             m_covered{0};
	vector<float>        m_bins;
	// the contributions to the bin, for the other aggregations
	uint64_t             m_num_contribs{0};
	double               m_extreme{0};
	vector<pair<double, double>> m_contribs;   // (value, overlap), for the median

	// aggregate_values() (AggregationHelpers.h) computed as the contributions arrive
	void add_contribution(double v, uint64_t overlap_len, uint64_t bin_len)
	{
		++m_num_contribs;
		switch (m_agg) {
		case AggregationType::WEIGHTED_SUM:
			m_sum += v * (double)overlap_len;
			break;
		case AggregationType::COVERAGE:
			m_sum += v * ((double)overlap_len / (double)bin_len);
			break;
		case AggregationType::MAX:
			m_extreme = m_num_contribs == 1 ? v : std::max(m_extreme, v);
			break;
		case AggregationType::MIN:
			m_extreme = m_num_contribs == 1 ? v : std::min(m_extreme, v);
			break;
		case AggregationType::WEIGHTED_MEDIAN:
			m_contribs.emplace_back(v, (double)overlap_len);
			break;
		default:
			break;
		}
	}

	double aggregate()
	{
		if (m_agg == AggregationType::COUNT)
			return (double)m_num_contribs;
		if (!m_num_contribs)
			return numeric_limits<double>::quiet_NaN();
		switch (m_agg) {
		case AggregationType::WEIGHTED_SUM:
		case AggregationType::COVERAGE:
			return m_sum;
		case AggregationType::MAX:
		case AggregationType::MIN:
			return m_extreme;
		case AggregationType::WEIGHTED_MEDIAN: {
			// lower weighted median: the overlaps are whole numbers, so their sums do not depend on the order
			sort(m_contribs.begin(), m_contribs.end(),
			     [](const pair<double, double> &a, const pair<double, double> &b) { return a.first < b.first; });
			double total = 0;
			for (const auto &c : m_contribs)
				total += c.second;
			if (total <= 0)
				return numeric_limits<double>::quiet_NaN();
			double half = total / 2.0;
			double acc = 0;
			for (const auto &c : m_contribs) {
				acc += c.second;
				if (acc >= half)
					return c.first;
			}
			return m_contribs.back().first;
		}
		default:
			return numeric_limits<double>::quiet_NaN();
		}
	}

	void next_bin()
	{
		uint64_t bin_len = min(m_bin_start + m_binsize, m_chromsize) - m_bin_start;

		if (m_agg == AggregationType::WEIGHTED_MEAN) {
			if (m_covered < bin_len && !std::isnan(m_defval)) {
				m_sum += m_defval * (bin_len - m_covered);
				m_covered = bin_len;
			}

			m_bins.push_back(m_covered ? (float)(m_sum / m_covered) : numeric_limits<float>::quiet_NaN());
		} else {
			// as gtrack.create_dense: the uncovered bases are one more contribution of defval, except for count
			if (m_covered < bin_len && !std::isnan(m_defval) && m_agg != AggregationType::COUNT)
				add_contribution(m_defval, bin_len - m_covered, bin_len);
			double v = aggregate();
			m_bins.push_back(std::isnan(v) ? numeric_limits<float>::quiet_NaN() : (float)v);
			m_num_contribs = 0;
			m_contribs.clear();
		}
		m_sum = 0;
		m_covered = 0;
		m_bin_start += m_binsize;

		if (m_bins.size() >= 10000) {
			write();
			m_progress.report(0);
			check_interrupt();
		}
	}

	void write()
	{
		if (!m_bins.empty())
			m_track.write_next_bins(m_bins.data(), m_bins.size());
		m_bins.clear();
	}
};

extern "C" {

// The chromosome check of the importers above, for gtrack.import of a BED file: its records are passed to
// gtrack_create_dense / gtrack_create_sparse, which accept only names the database has. Returns for each of the
// (distinct) names in _chroms whether the database has it, aliases resolved. With _report FALSE it fails as
// verify_chroms_matched does when none of the names exists. With _report TRUE, called once the track is created,
// it queues the report of the names that do not exist (report_skipped_chroms).
SEXP gimport_check_chroms(SEXP _chroms, SEXP _srcname, SEXP _report, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_chroms))
			verror("Chromosomes argument is not a vector of strings");

		if (!Rf_isString(_srcname) || Rf_length(_srcname) != 1)
			verror("Source name argument is not a string");

		if (!Rf_isLogical(_report) || Rf_length(_report) != 1)
			verror("Report argument is not a logical value");

		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		const char *srcname = CHAR(STRING_ELT(_srcname, 0));
		UnknownChroms unknown;
		set<int> matched;
		SEXP answer = rprotect_ptr(RSaneAllocVector(LGLSXP, Rf_length(_chroms)));

		for (int i = 0; i < Rf_length(_chroms); ++i) {
			const char *chrom = CHAR(STRING_ELT(_chroms, i));
			int chromid = chromkey.find_chromid(chrom);

			LOGICAL(answer)[i] = chromid >= 0;
			if (chromid >= 0)
				matched.insert(chromid);
			else
				unknown.record(chrom);
		}

		if (LOGICAL(_report)[0])
			report_skipped_chroms(srcname, unknown, matched.size(), _envir);
		else
			verify_chroms_matched(chromkey, srcname, unknown, matched.size(), _envir);
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}

	return R_NilValue;
}

SEXP gtrackimportwig(SEXP _track, SEXP _wig, SEXP _srcname, SEXP _binsize, SEXP _defvalue, SEXP _func, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track) || Rf_length(_track) != 1)
			verror("Track argument is not a string");

		if (!Rf_isString(_wig) || Rf_length(_wig) != 1)
			verror("Wig argument is not a string");

		if (!Rf_isString(_srcname) || Rf_length(_srcname) != 1)
			verror("Source name argument is not a string");

		if ((!Rf_isReal(_binsize) && !Rf_isInteger(_binsize)) || Rf_length(_binsize) != 1)
			verror("Binsize argument is not a number");

		if ((!Rf_isReal(_defvalue) && !Rf_isInteger(_defvalue)) || Rf_length(_defvalue) != 1)
			verror("Defvalue argument is not a number");

		if (!Rf_isString(_func) || Rf_length(_func) != 1)
			verror("func argument is not a string");

		const char *track = CHAR(STRING_ELT(_track, 0));
		const char *fname = CHAR(STRING_ELT(_wig, 0));
		// What the user asked to import. gtrack.import unzips a .gz / .zip into a
		// temporary file that is deleted before the call returns, so messages that name
		// fname would point at a path that no longer exists (and, in gtrack.import_set,
		// disagree with the file name reported as failed).
		const char *srcname = CHAR(STRING_ELT(_srcname, 0));
		double dbinsize = Rf_isReal(_binsize) ? REAL(_binsize)[0] : INTEGER(_binsize)[0];
		unsigned binsize = (unsigned)dbinsize;
		double defvalue = Rf_isReal(_defvalue) ? REAL(_defvalue)[0] : INTEGER(_defvalue)[0];

		if (dbinsize < 0 || binsize != dbinsize)
			verror("Invalid value of binsize argument: %g\n", dbinsize);

		AggregationType agg_type = parse_aggregation_type(CHAR(STRING_ELT(_func, 0)));

		string dirname = create_track_dir(_envir, track);
		IntervUtils iu(_envir);
		Wig wig;
		BigWig bigwig;
		GenomeArraysCsv csv;
		GIntervals data;
		vector<float> vals;
		char filename[FILENAME_MAX];
		bool is_bigwig = BigWig::is_bigwig(fname);
		bool is_csv = false;
		string wig_err_msg;

		if (is_bigwig)
			bigwig.init(iu.get_chromkey(), fname);
		else {
			try {
				wig.init(iu.get_chromkey(), fname, true);
			} catch (TGLException &e) {
				if (e.type() != typeid(Wig) || e.code() == Wig::FILE_ERROR)
					throw e;
				wig_err_msg = e.msg();
				is_csv = true;
			}
		}

		if (is_csv) {
			try {
				csv.init(fname, iu.get_chromkey(), true);
				if (csv.get_colnames().size() != 1)
					verror("More than one value column appears in file %s", fname);
			} catch (TGLException &e) {
				if (e.type() != typeid(GenomeArraysCsv) || e.code() == GenomeArraysCsv::FILE_ERROR)
					throw e;
				verror("Unrecognized format of file %s.\nWIG parser error: %s\nCSV parser error: %s",
				       fname, wig_err_msg.c_str(), e.msg());
			}

		}

		const UnknownChroms &unknown_chroms = is_bigwig ? bigwig.get_unknown_chroms() :
			is_csv ? csv.get_unknown_chroms() : wig.get_unknown_chroms();
		uint64_t num_matched_chroms = is_bigwig ? bigwig.get_num_matched_chroms() :
			is_csv ? csv.get_num_matched_chroms() : wig.get_num_matched_chroms();

		verify_chroms_matched(iu.get_chromkey(), srcname, unknown_chroms, num_matched_chroms, _envir);

		GIntervals all_genome_intervs;
		iu.get_all_genome_intervs(all_genome_intervs);

		Progress_reporter progress;
		progress.init(iu.get_chromkey().get_num_chroms(), 1);

		for (int chromid = 0; chromid < (int)iu.get_chromkey().get_num_chroms(); ++chromid) {
			uint64_t chromsize = iu.get_chromkey().get_chrom_size(chromid);
			GenomeTrackFixedBin dense;
			GenomeTrackSparse sparse;
			DenseBinner binner(dense, binsize, chromsize, defvalue, progress, agg_type);
			uint64_t num_recs = 0;

			check_interrupt();

			snprintf(filename, sizeof(filename), "%s/%s", dirname.c_str(), GenomeTrack::get_1d_filename(iu.get_chromkey(), chromid).c_str());
			if (binsize)
				dense.init_write(filename, binsize, chromid);
			else
				sparse.init_write(filename, chromid);

			auto add = [&](const GIntervals &intervals) {
				for (GIntervals::const_iterator iinterval = intervals.begin(); iinterval != intervals.end(); ++iinterval) {
					float v;

					if (is_csv) {
						csv.get_sliced_vals(iinterval, vals);
						v = vals.front();
					} else
						memcpy(&v, &iinterval->udata, sizeof(float));

					if (binsize)
						binner.add(iinterval->start, iinterval->end, v);
					else {
						sparse.write_next_interval(*iinterval, v);
						if (++num_recs % 10000 == 0) {
							progress.report(0);
							check_interrupt();
						}
					}
				}
			};

			if (is_csv)
				add(csv.get_intervals(chromid));
			else if (is_bigwig) {
				// one data block at a time: a whole chromosome of records can take gigabytes
				for (uint64_t iblock = 0; bigwig.get_data(chromid, iblock, data); ++iblock)
					add(data);
			} else {
				wig.get_data(chromid, data);
				add(data);
			}

			if (binsize)
				binner.finish();
			progress.report(1);
		}
		progress.report_last();

		// Only now, when nothing downstream can throw, is it safe to leave a pending
		// message behind for .gcall() to raise.
		report_clipped(srcname, is_bigwig ? bigwig.get_num_clipped() : is_csv ? csv.get_num_clipped() : wig.get_num_clipped(),
		               is_bigwig ? bigwig.get_num_dropped() : is_csv ? csv.get_num_dropped() : wig.get_num_dropped(),
		               is_bigwig ? bigwig.get_first_clipped() : is_csv ? csv.get_first_clipped() : wig.get_first_clipped(), _envir);
		report_skipped_chroms(srcname, unknown_chroms, num_matched_chroms, _envir);
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    } catch (const std::exception &e) {
        rerror("%s", e.what());
    }

	return R_NilValue;
}

// gintervals.import_bigwig: the records of a bigWig that overlap _intervals (all its records if
// _intervals is NULL), as chrom, start, end, value, sorted
SEXP gintervals_import_bigwig(SEXP _file, SEXP _intervals, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_file) || Rf_length(_file) != 1)
			verror("File argument is not a string");

		const char *fname = CHAR(STRING_ELT(_file, 0));
		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		bool all = Rf_isNull(_intervals);
		BigWig bigwig;
		GIntervals query, chrom_query, data, res;

		bigwig.init(chromkey, fname);
		verify_chroms_matched(chromkey, fname, bigwig.get_unknown_chroms(), bigwig.get_num_matched_chroms(), _envir);

		if (!all) {
			iu.convert_rintervs(_intervals, &query, NULL);
			query.sort();
			query.unify_overlaps();
		}

		GIntervals::const_iterator iquery = query.begin();

		// the vector of the records while it grows, or with the data frame
		iu.set_record_bytes("gintervals.import_bigwig", 2 * sizeof(GInterval), "intervals", sizeof(GInterval));

		for (int chromid = 0; chromid < (int)chromkey.get_num_chroms(); ++chromid) {
			if (all) {
				for (uint64_t iblock = 0; bigwig.get_data(chromid, iblock, data); ++iblock) {
					res.insert(res.end(), data.begin(), data.end());
					iu.verify_max_data_size(res.size(), "Result");
					check_interrupt();
				}
			} else {
				chrom_query.clear();
				for (; iquery != query.end() && iquery->chromid == chromid; ++iquery)
					chrom_query.push_back(*iquery);
				if (!chrom_query.empty()) {
					bigwig.get_data(chromid, chrom_query, data);
					res.insert(res.end(), data.begin(), data.end());
					iu.verify_max_data_size(res.size(), "Result");
				}
			}
			check_interrupt();
		}

		// no record over the intervals is a zero-row result; a file of no records is an error
		if (res.empty() && all)
			verror("bigWig file %s contains no records", fname);

		SEXP answer = iu.convert_intervs(&res, GInterval::NUM_COLS + 1, false);
		SEXP values = rprotect_ptr(RSaneAllocVector(REALSXP, res.size()));

		for (uint64_t i = 0; i < res.size(); ++i) {
			float v;
			memcpy(&v, &res[i].udata, sizeof(v));
			REAL(values)[i] = v;
		}
		SET_VECTOR_ELT(answer, GInterval::NUM_COLS, values);
		SET_STRING_ELT(Rf_getAttrib(answer, R_NamesSymbol), GInterval::NUM_COLS, RSaneMkChar("value"));

		report_clipped(fname, bigwig.get_num_clipped(), bigwig.get_num_dropped(), bigwig.get_first_clipped(), _envir);
		if (all)
			report_skipped_chroms(fname, bigwig.get_unknown_chroms(), bigwig.get_num_matched_chroms(), _envir);
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}

	return R_NilValue;
}

// gintervals.import_bed of a bigBed: all its records, in file order, as chrom, start, end and the
// fields the file declares past them
SEXP gintervals_import_bigbed(SEXP _file, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_file) || Rf_length(_file) != 1)
			verror("File argument is not a string");

		const char *fname = CHAR(STRING_ELT(_file, 0));
		IntervUtils iu(_envir);
		BigWig bigbed;
		BigWig::BedRecords records;

		bigbed.init(iu.get_chromkey(), fname, true);
		{
			// The vectors of the intervals and the fields while they grow, or with the data frame. A string takes
			// 32 bytes in the vector and 64 in R; what is longer is counted as it is read.
			uint64_t num_strings = 0;
			for (const BigWig::Field &field : bigbed.get_fields())
				num_strings += !field.numeric;
			const uint64_t num_values = bigbed.get_fields().size() - num_strings;
			iu.set_record_bytes("gintervals.import_bed", 2 * (sizeof(GInterval) + num_values * sizeof(double)) + num_strings * 104, "intervals",
								sizeof(GInterval) + num_values * sizeof(double) + num_strings * sizeof(string));
		}
		bigbed.read_bed(records, [&iu](uint64_t size) { iu.verify_collected(size); });
		verify_chroms_matched(iu.get_chromkey(), fname, bigbed.get_unknown_chroms(), bigbed.get_num_matched_chroms(), _envir);
		iu.verify_max_data_size(records.intervals.size(), "Result");

		const vector<BigWig::Field> &fields = bigbed.get_fields();
		uint64_t num_records = records.intervals.size();
		SEXP answer = iu.convert_intervs(&records.intervals, GInterval::NUM_COLS + fields.size(), false);
		SEXP colnames = Rf_getAttrib(answer, R_NamesSymbol);

		for (uint64_t ifield = 0; ifield < fields.size(); ++ifield) {
			SEXP col;

			if (fields[ifield].numeric) {
				col = rprotect_ptr(RSaneAllocVector(REALSXP, num_records));
				copy(records.values[ifield].begin(), records.values[ifield].end(), REAL(col));
			} else {
				col = rprotect_ptr(RSaneAllocVector(STRSXP, num_records));
				for (uint64_t i = 0; i < num_records; ++i)
					SET_STRING_ELT(col, i, RSaneMkChar(records.texts[ifield][i].c_str()));
			}
			SET_VECTOR_ELT(answer, GInterval::NUM_COLS + ifield, col);
			SET_STRING_ELT(colnames, GInterval::NUM_COLS + ifield, RSaneMkChar(fields[ifield].name.c_str()));
		}

		report_clipped(fname, bigbed.get_num_clipped(), bigbed.get_num_dropped(), bigbed.get_first_clipped(), _envir);
		report_skipped_chroms(fname, bigbed.get_unknown_chroms(), bigbed.get_num_matched_chroms(), _envir);
		return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}

	return R_NilValue;
}

}
