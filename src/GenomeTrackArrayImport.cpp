#include <cinttypes>
#include <cmath>
#include <list>
#include <vector>

#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"

#include "GenomeArraysCsv.h"
#include "GenomeTrackArrays.h"

using namespace std;
using namespace rdb;

// The checks of the 1D importers (GenomeTrackImportWig.cpp)
void verify_chroms_matched(const GenomeChromKey &chromkey, const char *fname, const UnknownChroms &unknown, uint64_t num_matched, SEXP envir);
void report_skipped_chroms(const char *fname, const UnknownChroms &unknown, uint64_t num_matched, SEXP envir);

class Source {
public:
	Source(const GenomeChromKey &chromkey, const char *src) : m_chromkey(chromkey) {
		m_src = src;
		m_csv.init(m_src.c_str(), m_chromkey, true);
		m_dependencies.resize(get_colnames().size());
		m_array_idxs.resize(get_colnames().size());
	}

	Source(const GenomeChromKey &chromkey, const char *src, const GenomeTrack::ChromFiles &chrom_files, SEXP colnames) : m_chromkey(chromkey) {
		m_src = src;
		m_chrom_files = &chrom_files;
		m_colnames.reserve(Rf_length(colnames));
		for (int i = 0; i < Rf_length(colnames); ++i) 
			m_colnames.push_back(CHAR(STRING_ELT(colnames, i)));
		m_dependencies.resize(get_colnames().size());
		m_array_idxs.resize(get_colnames().size());
	}

	const char *get_src() const { return m_src.c_str(); }
	const char *get_src_typename() const { return is_csv() ? "file" : "track"; }
	bool is_csv() const { return m_colnames.empty(); }

	const vector<string> &get_colnames() const { return is_csv() ? m_csv.get_colnames() : m_colnames; }

	const GenomeArraysCsv &get_csv() const { return m_csv; }

	const GIntervals &get_intervals() const { return *m_intervals; }

	void add_dependency(int slice1, const Source *src, int slice2) {
		m_dependencies[slice1] = Dependency(src, slice2);
		m_array_idxs[slice1] = src->m_array_idxs[slice2];
	}

	void start_chrom(int chromid) {
		if (is_csv())
			m_intervals = (GIntervals *)&m_csv.get_intervals(chromid);
		else {
			m_track.init_read(m_chrom_files->path(chromid).c_str(), chromid);
			m_intervals = (GIntervals *)&m_track.get_intervals();
		}

		m_last_interval.start = m_last_interval.end = 0;
	}

	const vector<float> &get_vals(GIntervals::const_iterator iinterval) {
		if (is_csv()) 
			m_csv.get_sliced_vals(iinterval, m_vals);
		else
			m_track.get_sliced_vals(iinterval, m_vals, m_colnames.size());
		m_last_interval = *iinterval;
		return m_vals;
	}

	bool is_dependent(int slice) const { return m_dependencies[slice].src != NULL; }

	bool check_writability(int slice) {
		Source *src1 = this;
		int slice1 = slice;

		while (src1->is_dependent(slice1)) {
			Source *src2 = (Source *)src1->m_dependencies[slice1].src;
			int slice2 = src1->m_dependencies[slice1].slice;
			const GInterval &interval2 = src2->m_last_interval;

			if (m_last_interval.start == interval2.start && m_last_interval.end == interval2.end) {
				float v1 = m_vals[slice];
				float v2 = src2->m_vals[slice2];

				if (v1 != v2 && !(std::isnan(v1) && std::isnan(v2)))
					verror("Non matching values (%g and %g) in column %s, interval (%s, %" PRId64 ", %" PRId64 ") contained in a %s %s and a %s %s",
						   v2, v1, get_colnames()[slice].c_str(),
						   m_chromkey.id2chrom(m_last_interval.chromid).c_str(), m_last_interval.start, m_last_interval.end,
						   src2->get_src_typename(), src2->get_src(),
						   get_src_typename(), get_src());
				return false;
			}

			src1 = src2;
			slice1 = slice2; 
		}

		return true;
	}

	unsigned get_array_idx(int slice) const { return m_array_idxs[slice]; }

	void set_array_idx(int slice, unsigned val) { m_array_idxs[slice] = val; }

private:
	struct Dependency {
		const Source *src;
		int           slice;

		Dependency() : src(NULL), slice(-1) {}
		Dependency(const Source *_src, int _slice) : src(_src), slice(_slice) {}
	};

	typedef vector<Dependency> Dependencies;

	const GenomeChromKey &m_chromkey;
	GenomeTrackArrays    m_track;
	GenomeArraysCsv      m_csv;
	string               m_src;
	const GenomeTrack::ChromFiles *m_chrom_files{NULL};
	vector<string>       m_colnames;
	vector<unsigned>     m_array_idxs;
	GIntervals          *m_intervals;
	GInterval            m_last_interval;
	Dependencies         m_dependencies;
	vector<float>        m_vals;
};

class Sources : public std::vector<Source *> {
public:
	Sources() : std::vector<Source *>() {}
	Sources(size_type n) : std::vector<Source *>(n) {}

	~Sources() {
		for (iterator isrc = begin(); isrc != end(); ++isrc) 
			delete *isrc;
	}
};

extern "C" {

SEXP garrays_import(SEXP _track, SEXP _src, SEXP _colnames, SEXP _envir)
{
	Sources sources;

	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track) || Rf_length(_track) != 1)
			verror("Track argument is not a string");

		if (!Rf_isString(_src)) 
			verror("Invalid source argument");

		if (!Rf_isVector(_colnames)) 
			verror("Invalid column names argument");

		if (Rf_length(_src) != Rf_length(_colnames)) 
			verror("Sources size does not match the columns names set size");

		IntervUtils iu(_envir);
		unsigned array_idx = 0;

		for (int i = 0; i < Rf_length(_src); ++i) {
			SEXP rcolnames = VECTOR_ELT(_colnames, i);
			const char *src = CHAR(STRING_ELT(_src, i));

			if (!Rf_isString(rcolnames)) 
				verror("Invalid column names argument");

			if (Rf_length(rcolnames))
				sources.push_back(new Source(iu.get_chromkey(), src, iu.get_chrom_files(track2path(_envir, src)), rcolnames));
			else {
				sources.push_back(new Source(iu.get_chromkey(), src));
				verify_chroms_matched(iu.get_chromkey(), src, sources.back()->get_csv().get_unknown_chroms(),
				                      sources.back()->get_csv().get_num_matched_chroms(), _envir);
			}

			Source *source = sources.back();
			const vector<string> &colnames1 = source->get_colnames();

			for (unsigned slice1 = 0; slice1 < colnames1.size(); ++slice1) {
				// Add dependencies in the opposite order so that a chain of dependencies is created: i.e.
				// src3 -> src2 -> src1 (vs. src3 -> src1 AND src2 -> src1)
				// We rely on chain dependencies when we check the writability of a value.
				for (int j = i - 1; j >= 0; --j) {
					const vector<string> &colnames2 = sources[j]->get_colnames();

					for (unsigned slice2 = 0; slice2 < colnames2.size(); ++slice2) {
						if (colnames1[slice1] == colnames2[slice2]) {
							source->add_dependency(slice1, sources[j], slice2);
							break;
						}
					}

					if (source->is_dependent(slice1))
						break;
				}

				if (!source->is_dependent(slice1))
					source->set_array_idx(slice1, array_idx++);
			}
		}

		const char *track_str = CHAR(STRING_ELT(_track, 0));
		string dirname = create_track_dir(_envir, track_str);
		GenomeTrackArrays track;
		char filename[FILENAME_MAX];
		vector<GIntervals::const_iterator> iintervals(sources.size());
		int max_chromid = iu.get_chromkey().get_num_chroms();
		Progress_reporter progress;

		progress.init(max_chromid, 1);

		for (int chromid = 0; chromid < max_chromid; ++chromid) {
			snprintf(filename, sizeof(filename), "%s/%s", dirname.c_str(), GenomeTrack::get_1d_filename(iu.get_chromkey(), chromid).c_str());
			track.init_write(filename, chromid);

			for (Sources::iterator isrc = sources.begin(); isrc != sources.end(); ++isrc) {
				(*isrc)->start_chrom(chromid);
				iintervals[isrc - sources.begin()] = (*isrc)->get_intervals().begin();
			}

			GenomeTrackArrays::ArrayVals array_vals;

			while (1) {
				// pick up the interval with the smallest start coordinate
				unsigned idx2write = 0;

				for (unsigned idx = 1; idx < sources.size(); ++idx) {
					if (iintervals[idx2write] == sources[idx2write]->get_intervals().end() ||
						(iintervals[idx] != sources[idx]->get_intervals().end() && iintervals[idx2write]->start > iintervals[idx]->start))
						idx2write = idx;
				}

				if (iintervals[idx2write] == sources[idx2write]->get_intervals().end()) 
					break;

				array_vals.clear();

				// check whether the interval fully overlaps intervals from other sources
				for (unsigned idx = 0; idx < sources.size(); ++idx) {

					if (iintervals[idx] != sources[idx]->get_intervals().end()) {
						// write the interval
						if (idx2write == idx || (iintervals[idx2write]->start == iintervals[idx]->start && iintervals[idx2write]->end == iintervals[idx]->end)) {
							const vector<float> &vals = sources[idx]->get_vals(iintervals[idx]);
							for (unsigned i = 0; i < vals.size(); ++i) {
								if (sources[idx]->check_writability(i) && !std::isnan(vals[i]))
									array_vals.push_back(GenomeTrackArrays::ArrayVal(vals[i], sources[idx]->get_array_idx(i)));
							}

							if (idx2write != idx) 
								++iintervals[idx];
						} else if (iintervals[idx]->do_overlap(*iintervals[idx2write]))
							verror("Interval (%s, %" PRId64 ", %" PRId64 ") contained in a %s %s overlaps interval (%s, %" PRId64 ", %" PRId64 ") contained in a %s %s",
								   iu.get_chromkey().id2chrom(iintervals[idx2write]->chromid).c_str(), iintervals[idx2write]->start, iintervals[idx2write]->end,
								   sources[idx2write]->get_src_typename(), sources[idx2write]->get_src(),
								   iu.get_chromkey().id2chrom(iintervals[idx]->chromid).c_str(), iintervals[idx]->start, iintervals[idx]->end,
								   sources[idx2write]->get_src_typename(), sources[idx]->get_src());
					}
				}

				if (array_vals.size()) 
					track.write_next_interval(*iintervals[idx2write], array_vals.begin(), array_vals.end());
				++iintervals[idx2write];

				progress.report(0);
				check_interrupt();
			}
			progress.report(1);
		}

		// Write the footer of the last chromosome explicitly. Leaving it to
		// ~GenomeTrackArrays() would mean a short write (ENOSPC/EDQUOT) throws
		// from a noexcept destructor, i.e. std::terminate, and the staging
		// directory would be orphaned because R never regains control.
		track.finish_writing();

		unsigned totcols = 0;
		for (Sources::const_iterator isrc = sources.begin(); isrc != sources.end(); ++isrc) {
			for (unsigned i = 0; i < (*isrc)->get_colnames().size(); ++i) {
				if (!(*isrc)->is_dependent(i)) 
					++totcols;
			}
		}
		progress.report_last();

		// One warning for the records past the end of their chromosome that the files held: clipped
		// to it, or dropped when they start at or past it, as gtrack.import does
		uint64_t num_clipped = 0, num_dropped = 0;
		string clipped_files, first_file, first_clipped;
		int num_clipped_files = 0;
		for (Source *source : sources) {
			if (!source->is_csv())
				continue;
			const GenomeArraysCsv &csv = source->get_csv();
			if (!csv.get_num_clipped() && !csv.get_num_dropped())
				continue;
			num_clipped += csv.get_num_clipped();
			num_dropped += csv.get_num_dropped();
			if (!num_clipped_files) {
				first_file = source->get_src();
				first_clipped = csv.get_first_clipped();
			}
			clipped_files += (num_clipped_files++ ? ", " : "") + string(source->get_src());
		}
		// as for BED: a file whose every record started past the end of its chromosome leaves nothing to import
		for (Source *source : sources) {
			if (source->is_csv() && !source->get_csv().get_num_kept() && source->get_csv().get_num_dropped())
				verror("File %s: all of its %llu record(s) start at or past the end of their chromosome: nothing to import",
				       source->get_src(), (unsigned long long)source->get_csv().get_num_dropped());
		}

		if (num_clipped_files) {
			char msg[10000];
			snprintf(msg, sizeof(msg),
			         "%s %s: %llu record(s) running past the end of their chromosome were clipped to it, and %llu record(s) "
			         "starting at or past the chromosome end were dropped; the first: %s",
			         num_clipped_files == 1 ? "File" : "Files", clipped_files.c_str(), (unsigned long long)num_clipped,
			         (unsigned long long)num_dropped,
			         (num_clipped_files == 1 ? first_clipped : "file " + first_file + ", " + first_clipped).c_str());
			add_pending_diagnostic(_envir, "warning", msg);
		}

		for (Source *source : sources) {
			if (source->is_csv())
				report_skipped_chroms(source->get_src(), source->get_csv().get_unknown_chroms(),
				                      source->get_csv().get_num_matched_chroms(), _envir);
		}

        SEXP answer;
		unsigned colidx = 0;
        answer = rprotect_ptr(RSaneAllocVector(STRSXP, totcols));
		for (Sources::const_iterator isrc = sources.begin(); isrc != sources.end(); ++isrc) {
			const vector<string> &colnames = (*isrc)->get_colnames();

			for (unsigned i = 0; i < colnames.size(); ++i) {
				if (!(*isrc)->is_dependent(i)) 
					SET_STRING_ELT(answer, colidx++, Rf_mkChar(colnames[i].c_str()));
			}
		}

        runprotect(1);
        return answer;
	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }

	return R_NilValue;
}


// Writes an array track from a data frame of 1D intervals and a numeric matrix of a row per interval and a
// column per array slice. NaN cells are not written; an interval with no value is not written at all.
SEXP garrays_create(SEXP _track, SEXP _intervals, SEXP _values, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_track) || Rf_length(_track) != 1)
			verror("Track argument is not a string");

		if (!Rf_isReal(_values) || !Rf_isMatrix(_values))
			verror("Values argument is not a numeric matrix");

		IntervUtils iu(_envir);
		GIntervals intervals;
		iu.convert_rintervs(_intervals, &intervals, NULL);

		uint64_t num_rows = Rf_nrows(_values);
		unsigned num_cols = Rf_ncols(_values);
		if (num_rows != intervals.size())
			verror("The number of rows of values (%llu) does not match the number of intervals (%llu)",
			       (unsigned long long)num_rows, (unsigned long long)intervals.size());

		const double *vals = REAL(_values);
		intervals.sort();
		for (uint64_t i = 1; i < intervals.size(); ++i) {
			if (intervals[i - 1].chromid == intervals[i].chromid && intervals[i - 1].end > intervals[i].start)
				verror("Intervals (%s, %lld, %lld) and (%s, %lld, %lld) overlap: the intervals of an array track must not overlap",
				       iu.get_chromkey().id2chrom(intervals[i - 1].chromid).c_str(), (long long)intervals[i - 1].start, (long long)intervals[i - 1].end,
				       iu.get_chromkey().id2chrom(intervals[i].chromid).c_str(), (long long)intervals[i].start, (long long)intervals[i].end);
		}

		const char *track_str = CHAR(STRING_ELT(_track, 0));
		string dirname = create_track_dir(_envir, track_str);
		GenomeTrackArrays track;
		GenomeTrackArrays::ArrayVals array_vals;
		char filename[FILENAME_MAX];
		int num_chroms = iu.get_chromkey().get_num_chroms();
		GIntervals::const_iterator iinterval = intervals.begin();
		Progress_reporter progress;

		progress.init(num_chroms, 1);

		for (int chromid = 0; chromid < num_chroms; ++chromid) {
			snprintf(filename, sizeof(filename), "%s/%s", dirname.c_str(), GenomeTrack::get_1d_filename(iu.get_chromkey(), chromid).c_str());
			track.init_write(filename, chromid);

			for (; iinterval != intervals.end() && iinterval->chromid == chromid; ++iinterval) {
				uint64_t row = iu.get_orig_interv_idx(*iinterval);

				array_vals.clear();
				for (unsigned col = 0; col < num_cols; ++col) {
					double v = vals[row + col * num_rows];
					if (!std::isnan(v))
						array_vals.push_back(GenomeTrackArrays::ArrayVal((float)v, col));
				}
				if (array_vals.size())
					track.write_next_interval(*iinterval, array_vals.begin(), array_vals.end());
				check_interrupt();
			}
			progress.report(1);
		}

		// as garrays_import: the footer of the last chromosome is written here, not by the destructor
		track.finish_writing();
		progress.report_last();
	} catch (TGLException &e) {
		rerror("%s", e.msg());
	} catch (const bad_alloc &e) {
		rerror("Out of memory");
	}

	return R_NilValue;
}

}
