#include <cstdint>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>

#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"

#include "AggregationHelpers.h"
#include "DenseBinner.h"
#include "GenomeTrackFixedBin.h"

using namespace std;
using namespace rdb;

// Writes the dense track file of one chromosome: the bins of the intervals sorted_data[begin, end) (all of them on
// the chromosome, sorted by start and then end) with their values, aggregated by agg_type.
static void write_dense_chrom(const char *filename, int chromid, uint64_t chromsize, unsigned binsize,
                              const GIntervals &sorted_data, const vector<float> &sorted_values, size_t begin, size_t end,
                              double defvalue, AggregationType agg_type,
                              Progress_reporter &progress)
{
    GenomeTrackFixedBin gtrack;
    gtrack.init_write(filename, binsize, chromid);

    // Fast path: the chromosome's intervals lie on the bin grid (one per bin at most, starting
    // at a multiple of binsize and ending at the bin's end), so a bin holds one contribution:
    // its interval's value, or defval where there is none or it is NaN. aggregate_single_value
    // computes what aggregate_values does for one contribution.
    bool on_grid = has_single_value_form(agg_type);
    for (size_t i = begin; on_grid && i < end; ++i) {
        const GInterval &interv = sorted_data[i];
        if (interv.start < 0 || (uint64_t)interv.start % binsize ||
            (uint64_t)interv.end != min((uint64_t)interv.start + binsize, chromsize) ||
            (i > begin && sorted_data[i - 1].start == interv.start))
            on_grid = false;
    }
    if (on_grid) {
        // Batch writing: accumulate bins and write in batches
        vector<float> bin_batch;
        bin_batch.reserve(10000);
        size_t i = begin;
        for (uint64_t start_coord = 0; start_coord < chromsize; ) {
            for (; start_coord < chromsize && bin_batch.size() < 10000; start_coord += binsize) {
                double len = (double)(min(start_coord + (uint64_t)binsize, chromsize) - start_coord);
                double v = numeric_limits<double>::quiet_NaN();
                if (i < end && (uint64_t)sorted_data[i].start == start_coord)
                    v = (double)sorted_values[i++];
                if (std::isnan(v))
                    v = defvalue;
                double agg_value = std::isnan(v) ? v : aggregate_single_value(agg_type, v, len);
                bin_batch.push_back(std::isnan(agg_value) ? numeric_limits<float>::quiet_NaN() : (float)agg_value);
            }
            gtrack.write_next_bins(bin_batch.data(), bin_batch.size());
            bin_batch.clear();
            progress.report(0);
            check_interrupt();
        }
        return;
    }

    DenseBinner binner(gtrack, binsize, chromsize, defvalue, agg_type, false, progress);
    for (size_t i = begin; i < end; ++i)
        binner.add(sorted_data[i].start, sorted_data[i].end, sorted_values[i]);
    binner.finish();
}

extern "C" {

SEXP gtrack_create_dense(SEXP _track, SEXP _data_frame, SEXP _binsize, SEXP _defvalue, SEXP _func, SEXP _envir)
{
    try {
        RdbInitializer rdb_init;

        if (!Rf_isString(_track) || Rf_length(_track) != 1)
            verror("Track argument is not a string");

        if (!Rf_inherits(_data_frame, "data.frame")){
            verror("Data frame argument is not a data frame");
        }

        if ((!Rf_isReal(_binsize) && !Rf_isInteger(_binsize)) || Rf_length(_binsize) != 1)
            verror("Binsize argument is not a number");

        if ((!Rf_isReal(_defvalue) && !Rf_isInteger(_defvalue)) || Rf_length(_defvalue) != 1)
            verror("Defvalue argument is not a number");

        if (!Rf_isString(_func) || Rf_length(_func) != 1)
            verror("func argument is not a string");

        const char *track = CHAR(STRING_ELT(_track, 0));
        double dbinsize = Rf_isReal(_binsize) ? REAL(_binsize)[0] : INTEGER(_binsize)[0];
        unsigned binsize = (unsigned)dbinsize;
        double defvalue = Rf_isReal(_defvalue) ? REAL(_defvalue)[0] : INTEGER(_defvalue)[0];
        const char *func_str = CHAR(STRING_ELT(_func, 0));

        if (dbinsize <= 0 || binsize != dbinsize)
            verror("Invalid value of binsize argument: %g\n", dbinsize);

        AggregationType agg_type = parse_aggregation_type(func_str);

        // Extract columns from the data frame
        SEXP chrom_col = VECTOR_ELT(_data_frame, 0);
        SEXP start_col = VECTOR_ELT(_data_frame, 1);
        SEXP end_col = VECTOR_ELT(_data_frame, 2);
        SEXP value_col = VECTOR_ELT(_data_frame, 3);

        if (!Rf_isString(chrom_col))
            verror("Chromosome column is not a character vector");

        if ((!Rf_isReal(start_col) && !Rf_isInteger(start_col)))
            verror("Start column is not numeric");

        if ((!Rf_isReal(end_col) && !Rf_isInteger(end_col)))
            verror("End column is not numeric");

        if ((!Rf_isReal(value_col) && !Rf_isInteger(value_col)))
            verror("Value column is not numeric");

        int num_rows = Rf_length(chrom_col);
        if (Rf_length(start_col) != num_rows || Rf_length(end_col) != num_rows || Rf_length(value_col) != num_rows)
            verror("Data frame columns have inconsistent lengths");

        string dirname = create_track_dir(_envir, track);
        IntervUtils iu(_envir);

        // Convert the data frame to intervals and values. convert_rintervs validates the intervals
        // (known chromosome, no NA, 0 <= start < end <= chromosome size) as gtrack.create_sparse does.
        GIntervals data;
        vector<float> values;

        iu.convert_rintervs(_data_frame, &data, NULL);
        for (const GInterval &interval : data) {
            uint64_t i = iu.get_orig_interv_idx(interval);
            values.push_back(Rf_isReal(value_col) ? REAL(value_col)[i] : INTEGER(value_col)[i]);
        }

        // Sort intervals
        auto less_interv = [](const GInterval &a, const GInterval &b) {
            // Compare chromid first
            if (a.chromid != b.chromid)
                return a.chromid < b.chromid;
            // Then start coordinate
            if (a.start != b.start)
                return a.start < b.start;
            // Then end coordinate
            return a.end < b.end;
        };

        GIntervals sorted_data;
        vector<float> sorted_values;
        // Intervals from gextract or giterator.intervals come sorted and distinct: no sort then.
        // Equal intervals still go through the sort, whose order of them is the order their values
        // are summed in.
        if (adjacent_find(data.begin(), data.end(),
                [&less_interv](const GInterval &a, const GInterval &b) { return !less_interv(a, b); }) == data.end()) {
            sorted_data.swap(data);
            sorted_values.swap(values);
        } else {
            vector<int> sorted_idx(data.size());
            for (size_t i = 0; i < sorted_idx.size(); ++i)
                sorted_idx[i] = i;

            sort(sorted_idx.begin(), sorted_idx.end(),
                [&data, &less_interv](int i1, int i2) { return less_interv(data[i1], data[i2]); });

            sorted_data.reserve(data.size());
            sorted_values.reserve(data.size());
            for (int idx : sorted_idx) {
                sorted_data.push_back(data[idx]);
                sorted_values.push_back(values[idx]);
            }
        }

        // Get all genome intervals
        GIntervals all_genome_intervs;
        iu.get_all_genome_intervs(all_genome_intervs);

        Progress_reporter progress;
        progress.init(iu.get_chromkey().get_num_chroms(), 1);

        // The first interval of the next chromosome
        size_t data_idx = 0;

        // Create track files for each chromosome
        for (int chromid = 0; chromid < (int)iu.get_chromkey().get_num_chroms(); ++chromid) {
            char filename[FILENAME_MAX];

            snprintf(filename, sizeof(filename), "%s/%s", dirname.c_str(),
                     GenomeTrack::get_1d_filename(iu.get_chromkey(), chromid).c_str());

            // Skip intervals from previous chromosomes
            while (data_idx < sorted_data.size() && sorted_data[data_idx].chromid < chromid) {
                data_idx++;
            }
            size_t chrom_end_idx = data_idx;
            while (chrom_end_idx < sorted_data.size() && sorted_data[chrom_end_idx].chromid == chromid)
                ++chrom_end_idx;

            write_dense_chrom(filename, chromid, iu.get_chromkey().get_chrom_size(chromid), binsize, sorted_data, sorted_values,
                              data_idx, chrom_end_idx, defvalue, agg_type, progress);
            data_idx = chrom_end_idx;
            progress.report(1);
        }

        progress.report_last();
    } catch (TGLException &e) {
        rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }

    return R_NilValue;
}

// Writes the files of chromosomes `_chroms` (canonical names) of dense tracks whose directories are `_dirs`, as
// gtrack_create_dense writes them: track i gets column i of the matrix `_values`, a row per interval of the data
// frame `_intervals` (chrom, start, end). The intervals must be on the chromosomes written; a chromosome with no
// interval is written as defval. Used by gtrack.writer to write tracks one chromosome at a time.
SEXP gtrack_create_dense_chroms(SEXP _dirs, SEXP _intervals, SEXP _values, SEXP _chroms, SEXP _binsize, SEXP _defvalue,
                                SEXP _func, SEXP _envir)
{
    try {
        RdbInitializer rdb_init;

        if (!Rf_isString(_dirs) || !Rf_length(_dirs))
            verror("Directories argument is not a character vector");

        if (!Rf_isString(_chroms))
            verror("Chromosomes argument is not a character vector");

        if (!Rf_isReal(_values) || !Rf_isMatrix(_values) || Rf_ncols(_values) != Rf_length(_dirs))
            verror("Values argument is not a numeric matrix of a column per directory");

        if ((!Rf_isReal(_binsize) && !Rf_isInteger(_binsize)) || Rf_length(_binsize) != 1)
            verror("Binsize argument is not a number");

        if ((!Rf_isReal(_defvalue) && !Rf_isInteger(_defvalue)) || Rf_length(_defvalue) != 1)
            verror("Defvalue argument is not a number");

        if (!Rf_isString(_func) || Rf_length(_func) != 1)
            verror("func argument is not a string");

        double dbinsize = Rf_isReal(_binsize) ? REAL(_binsize)[0] : INTEGER(_binsize)[0];
        unsigned binsize = (unsigned)dbinsize;
        double defvalue = Rf_isReal(_defvalue) ? REAL(_defvalue)[0] : INTEGER(_defvalue)[0];

        if (dbinsize <= 0 || binsize != dbinsize)
            verror("Invalid value of binsize argument: %g\n", dbinsize);

        AggregationType agg_type = parse_aggregation_type(CHAR(STRING_ELT(_func, 0)));

        IntervUtils iu(_envir);
        GIntervals data;
        iu.convert_rintervs(_intervals, &data, NULL);

        uint64_t num_rows = Rf_nrows(_values);
        if (num_rows != data.size())
            verror("The number of rows of values (%llu) does not match the number of intervals (%llu)",
                   (unsigned long long)num_rows, (unsigned long long)data.size());

        // The order of the intervals, as gtrack_create_dense sorts them
        auto less_interv = [](const GInterval &a, const GInterval &b) {
            if (a.chromid != b.chromid)
                return a.chromid < b.chromid;
            if (a.start != b.start)
                return a.start < b.start;
            return a.end < b.end;
        };
        vector<int> sorted_idx(data.size());
        for (size_t i = 0; i < sorted_idx.size(); ++i)
            sorted_idx[i] = i;
        if (adjacent_find(data.begin(), data.end(),
                [&less_interv](const GInterval &a, const GInterval &b) { return !less_interv(a, b); }) != data.end())
            sort(sorted_idx.begin(), sorted_idx.end(),
                [&data, &less_interv](int i1, int i2) { return less_interv(data[i1], data[i2]); });

        GIntervals sorted_data;
        sorted_data.reserve(data.size());
        for (int idx : sorted_idx)
            sorted_data.push_back(data[idx]);

        vector<int> chromids;
        for (int i = 0; i < Rf_length(_chroms); ++i)
            chromids.push_back(iu.get_chromkey().chrom2id(CHAR(STRING_ELT(_chroms, i))));

        for (const GInterval &interv : sorted_data) {
            if (find(chromids.begin(), chromids.end(), interv.chromid) == chromids.end())
                verror("Interval on chromosome %s, which is not written", iu.get_chromkey().id2chrom(interv.chromid).c_str());
        }

        const double *vals = REAL(_values);
        vector<float> sorted_values(sorted_data.size());
        Progress_reporter progress;
        progress.init(chromids.size() * Rf_length(_dirs), 1);

        for (int col = 0; col < Rf_length(_dirs); ++col) {
            const char *dirname = CHAR(STRING_ELT(_dirs, col));

            for (size_t i = 0; i < sorted_idx.size(); ++i)
                sorted_values[i] = vals[(size_t)iu.get_orig_interv_idx(sorted_data[i]) + col * num_rows];

            for (int chromid : chromids) {
                size_t begin = 0;
                while (begin < sorted_data.size() && sorted_data[begin].chromid != chromid)
                    ++begin;
                size_t end = begin;
                while (end < sorted_data.size() && sorted_data[end].chromid == chromid)
                    ++end;

                char filename[FILENAME_MAX];
                snprintf(filename, sizeof(filename), "%s/%s", dirname,
                         GenomeTrack::get_1d_filename(iu.get_chromkey(), chromid).c_str());
                write_dense_chrom(filename, chromid, iu.get_chromkey().get_chrom_size(chromid), binsize, sorted_data, sorted_values,
                                  begin, end, defvalue, agg_type, progress);
                progress.report(1);
            }
        }

        progress.report_last();
    } catch (TGLException &e) {
        rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }

    return R_NilValue;
}

}
