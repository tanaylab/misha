#include <algorithm>
#include <cinttypes>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <memory>
#include <set>

#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"

#include "AggregationHelpers.h"
#include "BigWig.h"
#include "DenseBinner.h"
#include "GenomeTrackFixedBin.h"
#include "GenomeTrackSparse.h"
#include "TrackImport.h"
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

// Writes the records of an import into the directory of a track, a dense track of binsize bp bins or, with a
// binsize of 0, a sparse one. The chromosomes come in any order, each once.
class ImportedTrack : public RecordSink {
public:
	ImportedTrack(const string &dirname, const GenomeChromKey &chromkey, unsigned binsize, double defval, AggregationType agg,
	              bool is_bed, Progress_reporter &progress) :
		m_dirname(dirname), m_chromkey(chromkey), m_binsize(binsize), m_defval(defval), m_agg(agg), m_is_bed(is_bed),
		m_progress(progress), m_written(chromkey.get_num_chroms(), false) {}

	// See DenseBinner::check_order()
	void check_order() { m_check_order = true; }
	bool order_matters() const { return m_order_matters || (m_binner && m_binner->order_matters()); }

	void add(int chromid, int64_t start, int64_t end, float val) override
	{
		if (chromid != m_chromid) {
			end_chrom();
			begin_chrom(chromid);
		}
		if (m_binsize)
			m_binner->add(start, end, val);
		else {
			m_sparse.write_next_interval(GInterval(chromid, start, end, 0), val);
			if (++m_num_recs % 10000 == 0) {
				m_progress.report(0);
				check_interrupt();
			}
		}
	}

	// After the last record of a chromosome
	void end_chrom()
	{
		if (m_chromid < 0)
			return;
		if (m_binsize) {
			m_binner->finish();
			m_order_matters = order_matters();
		}
		m_chromid = -1;
		m_progress.report(1);
	}

	// Writes the chromosomes that got no record
	void finish(bool is_indexed_db)
	{
		vector<string> empty_files;

		end_chrom();
		for (int chromid = 0; chromid < (int)m_written.size(); ++chromid) {
			if (m_written[chromid])
				continue;
			if (m_binsize) {
				begin_chrom(chromid);
				end_chrom();
			} else
				empty_files.push_back(filename(chromid));
		}
		// In an indexed database the conversion to the indexed format needs no files of the empty chromosomes,
		// and gives a different index without them. The track of a BED file is made without them, as that of
		// gtrack.create_sparse, and the tracks of the other formats with them.
		if (!m_is_bed || !is_indexed_db)
			create_empty_sparse_files(empty_files);
	}

private:
	const string          m_dirname;
	const GenomeChromKey &m_chromkey;
	const unsigned        m_binsize;
	const double          m_defval;
	const AggregationType m_agg;
	const bool            m_is_bed;
	Progress_reporter    &m_progress;
	vector<bool>          m_written;
	int                   m_chromid{-1};
	uint64_t              m_num_recs{0};
	bool                  m_check_order{false};
	bool                  m_order_matters{false};
	GenomeTrackFixedBin   m_dense;
	GenomeTrackSparse     m_sparse;
	unique_ptr<DenseBinner> m_binner;

	string filename(int chromid) const { return m_dirname + "/" + GenomeTrack::get_1d_filename(m_chromkey, chromid); }

	void begin_chrom(int chromid)
	{
		check_interrupt();
		m_chromid = chromid;
		m_written[chromid] = true;
		if (m_binsize) {
			m_dense.init_write(filename(chromid).c_str(), m_binsize, chromid);
			m_binner.reset(new DenseBinner(m_dense, m_binsize, m_chromkey.get_chrom_size(chromid), m_defval, m_agg, !m_is_bed, m_progress));
			if (m_check_order)
				m_binner->check_order();
		} else
			m_sparse.init_write(filename(chromid).c_str(), chromid);
	}
};

// The number of records of a BED or a tab-delimited file that are sorted in memory; more are sorted in a
// temporary file
static size_t s_max_sorted_in_memory = 1 << 21;

// Reads text, WIG / bedGraph or tab-delimited, into track. Returns why the file is not one of them, or
// breaks their rules, for the records of single chromosomes, or an empty string.
static string import_text(TextLines &text, const GenomeChromKey &chromkey, const char *tmpdir, ImportedTrack &track,
                          ImportReport &report)
{
	Wig wig(text, chromkey, track, report);
	string wig_error;

	try {
		wig.read();
		return wig.get_error();
	} catch (TGLException &e) {
		if (e.type() != typeid(Wig))
			throw;
		wig_error = e.msg();
	}

	const char *fname = text.name();

	// The first line of a tab-delimited file with a header cannot be read as WIG
	if (!is_tab_delimited_header(text.first_line()))
		verror("Unrecognized format of file %s.\nWIG parser error: %s\nCSV parser error: File %s, line %" PRId64 ": invalid format",
		       fname, wig_error.c_str(), fname, text.first_lineno());

	RecordSorter sorter(tmpdir, RecordSorter::TAB_DELIMITED, s_max_sorted_in_memory);
	RecordError coord_error, val_error;

	report = ImportReport();
	read_tab_delimited(text, wig_error.c_str(), chromkey, sorter, report, coord_error, val_error);
	sorter.sort();

	ImportRecord prev{0, 0, 0, -1, 0};

	while (const ImportRecord *rec = sorter.next()) {
		if (rec->chromid != prev.chromid) {
			// the errors of the chromosomes before this one, and those of its coordinates
			if (coord_error.chromid <= rec->chromid || val_error.chromid < rec->chromid)
				break;
		} else if (prev.end > rec->start)
			return strprintf("File %s, lines %" PRId64 " and %" PRId64 ": intervals overlap", fname, prev.line + 1, rec->line + 1);
		if (rec->chromid < val_error.chromid)
			track.add(rec->chromid, rec->start, rec->end, rec->val);
		prev = *rec;
	}
	return coord_error.chromid <= val_error.chromid ? coord_error.msg : val_error.msg;
}

// How import_bed() reads a BED file. At first both are false.
struct BedOptions {
	// Sort all the records in memory. A bin of a dense track sums equal intervals in the order in which the
	// sort leaves them, which is not that of the file. When too many records to sort in memory hold equal
	// intervals whose order can change the sum, however slightly, all are sorted in memory after all.
	bool in_memory{false};
	// Read the chromosomes as numbers, 01 as 1: when all of them are numbers
	bool strip_zeros{false};
};

// Reads a BED file into track. Returns false if the file has to be read again, with the options it set.
static bool import_bed(TextLines &text, const GenomeChromKey &chromkey, const char *tmpdir, BedOptions &options, bool is_dense,
                       ImportedTrack &track, BedReport &report, SEXP envir)
{
	const char *fname = text.name();
	RecordSorter sorter(tmpdir, is_dense ? RecordSorter::BED_DENSE : RecordSorter::BED_SPARSE,
	                    options.in_memory ? SIZE_MAX : s_max_sorted_in_memory);

	read_bed(text, chromkey, options.strip_zeros, sorter, report);
	text.verify_unzipped();
	if (report.integer_chroms && report.leading_zeros && !options.strip_zeros) {
		options.strip_zeros = true;
		return false;
	}
	verify_chroms_matched(chromkey, fname, report.unknown, report.num_matched, envir);
	if (!report.num_kept)
		verror("BED file %s: all of its %" PRIu64 " record(s) are empty (zero length, or starting at or past the end of their chromosome): nothing to import",
		       fname, report.num_empty);
	if (!report.error.empty())
		verror("%s", report.error.c_str());

	sorter.sort();
	if (is_dense && sorter.spilled())
		track.check_order();

	ImportRecord prev{0, 0, 0, -1, 0};

	while (const ImportRecord *rec = sorter.next()) {
		if (!is_dense && rec->chromid == prev.chromid && prev.end > rec->start) {
			const char *chrom = chromkey.id2chrom(rec->chromid).c_str();
			verror("Intervals (%s, %" PRId64 ", %" PRId64 ") and (%s, %" PRId64 ", %" PRId64 ") overlap",
			       chrom, prev.start, prev.end, chrom, rec->start, rec->end);
		}
		track.add(rec->chromid, rec->start, rec->end, rec->val);
		if (track.order_matters())
			break;
		prev = *rec;
	}
	track.end_chrom();
	options.in_memory |= track.order_matters();
	return !track.order_matters();
}

extern "C" {

// The chromosome check of the importers above, for importers written in R. Returns for each of the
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

// Creates a track from a file. _file is the file to read. If _unzip is not NULL, the text to read is instead the
// output of that shell command. _srcname is the name that messages call the file: what the user asked to
// import. _is_bed tells whether it is a BED file; the other formats are recognized by their content. More
// records than are sorted in memory are sorted in _tmpdir.
SEXP gtrackimport(SEXP _track, SEXP _file, SEXP _unzip, SEXP _srcname, SEXP _is_bed, SEXP _binsize, SEXP _defvalue, SEXP _func,
                  SEXP _tmpdir, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track) || Rf_length(_track) != 1)
			verror("Track argument is not a string");

		if (!Rf_isString(_file) || Rf_length(_file) != 1)
			verror("File argument is not a string");

		if (!Rf_isNull(_unzip) && (!Rf_isString(_unzip) || Rf_length(_unzip) != 1))
			verror("Unzip argument is not a string");

		if (!Rf_isString(_srcname) || Rf_length(_srcname) != 1)
			verror("Source name argument is not a string");

		if (!Rf_isLogical(_is_bed) || Rf_length(_is_bed) != 1)
			verror("BED argument is not a logical value");

		if ((!Rf_isReal(_binsize) && !Rf_isInteger(_binsize)) || Rf_length(_binsize) != 1)
			verror("Binsize argument is not a number");

		if ((!Rf_isReal(_defvalue) && !Rf_isInteger(_defvalue)) || Rf_length(_defvalue) != 1)
			verror("Defvalue argument is not a number");

		if (!Rf_isString(_func) || Rf_length(_func) != 1)
			verror("func argument is not a string");

		if (!Rf_isString(_tmpdir) || Rf_length(_tmpdir) != 1)
			verror("Temporary directory argument is not a string");

		const char *track = CHAR(STRING_ELT(_track, 0));
		const char *fname = CHAR(STRING_ELT(_file, 0));
		const char *unzip = Rf_isNull(_unzip) ? NULL : CHAR(STRING_ELT(_unzip, 0));
		const char *srcname = CHAR(STRING_ELT(_srcname, 0));
		const char *tmpdir = CHAR(STRING_ELT(_tmpdir, 0));
		bool is_bed = LOGICAL(_is_bed)[0] == TRUE;
		double dbinsize = Rf_isReal(_binsize) ? REAL(_binsize)[0] : INTEGER(_binsize)[0];
		unsigned binsize = (unsigned)dbinsize;
		double defvalue = Rf_isReal(_defvalue) ? REAL(_defvalue)[0] : INTEGER(_defvalue)[0];

		if (dbinsize < 0 || binsize != dbinsize)
			verror("Invalid value of binsize argument: %g\n", dbinsize);

		AggregationType agg_type = parse_aggregation_type(CHAR(STRING_ELT(_func, 0)));

		string dirname = create_track_dir(_envir, track);
		bool is_indexed_db = is_db_indexed(_envir);
		IntervUtils iu(_envir);
		const GenomeChromKey &chromkey = iu.get_chromkey();
		Progress_reporter progress;

		progress.init(chromkey.get_num_chroms(), 1);

		// Only once nothing downstream can throw is it safe to leave a pending message behind for .gcall()
		// to raise: the reports come last.
		if (!is_bed && !unzip && BigWig::is_bigwig(fname)) {
			ImportedTrack imported(dirname, chromkey, binsize, defvalue, agg_type, false, progress);
			BigWig bigwig;
			GIntervals data;

			bigwig.init(chromkey, fname);
			verify_chroms_matched(chromkey, srcname, bigwig.get_unknown_chroms(), bigwig.get_num_matched_chroms(), _envir);
			for (int chromid = 0; chromid < (int)chromkey.get_num_chroms(); ++chromid) {
				// one data block at a time: a whole chromosome of records can take gigabytes
				for (uint64_t iblock = 0; bigwig.get_data(chromid, iblock, data); ++iblock) {
					for (GIntervals::const_iterator iinterval = data.begin(); iinterval != data.end(); ++iinterval) {
						float v;
						memcpy(&v, &iinterval->udata, sizeof(float));
						imported.add(chromid, iinterval->start, iinterval->end, v);
					}
				}
			}
			imported.finish(is_indexed_db);
			progress.report_last();
			report_clipped(srcname, bigwig.get_num_clipped(), bigwig.get_num_dropped(), bigwig.get_first_clipped(), _envir);
			report_skipped_chroms(srcname, bigwig.get_unknown_chroms(), bigwig.get_num_matched_chroms(), _envir);
			return R_NilValue;
		}

		BedReport report;
		BedOptions bed_options;

		while (1) {
			ImportedTrack imported(dirname, chromkey, binsize, defvalue, agg_type, is_bed, progress);
			TextLines text;
			string error;
			bool done = true;

			report = BedReport();
			text.open(fname, srcname, unzip, is_bed);
			try {
				if (is_bed)
					done = import_bed(text, chromkey, tmpdir, bed_options, binsize > 0, imported, report, _envir);
				else
					error = import_text(text, chromkey, tmpdir, imported, report);
			} catch (TGLException &) {
				// text cut short is often in error itself
				text.verify_unzipped();
				throw;
			}
			if (!done)
				continue;
			text.verify_unzipped();
			verify_chroms_matched(chromkey, srcname, report.unknown, report.num_matched, _envir);
			if (!error.empty())
				verror("%s", error.c_str());
			imported.finish(is_indexed_db);
			break;
		}
		progress.report_last();

		if (is_bed) {
			report_skipped_chroms(srcname, report.unknown, report.num_matched, _envir);
			if (report.num_clipped || report.num_empty)
				add_pending_diagnostic(_envir, "warning",
				                       strprintf("BED file %s: %" PRIu64 " record(s) running past the end of their chromosome were clipped to it, and %" PRIu64
				                                 " empty record(s) (zero length, or starting at or past the chromosome end) were dropped",
				                                 srcname, report.num_clipped, report.num_empty).c_str());
		} else {
			report_clipped(srcname, report.num_clipped, report.num_dropped, report.first_clipped, _envir);
			report_skipped_chroms(srcname, report.unknown, report.num_matched, _envir);
		}
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    } catch (const std::exception &e) {
        rerror("%s", e.what());
    }

	return R_NilValue;
}

// Test support: the number of records of a BED or a tab-delimited file that gtrack.import sorts in memory.
// Returns the previous one. No RdbInitializer, like C_test_file_size_limit.
SEXP C_test_import_sort_records(SEXP _num_records)
{
	SEXP answer = Rf_ScalarReal((double)s_max_sorted_in_memory);

	s_max_sorted_in_memory = (size_t)Rf_asReal(_num_records);
	return answer;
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
