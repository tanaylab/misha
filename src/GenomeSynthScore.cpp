/*
 * GenomeSynthScore.cpp
 *
 * C++ implementation for scoring a reference sequence under a trained
 * stratified Markov-k model. Writes a misha fixed-bin dense track whose
 * value at each output bin is the summed natural-log conditional
 * probability of the reference sequence under the model.
 */

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <tuple>
#include <vector>

#include "GenomeChromKey.h"
#include "GenomeSeqFetch.h"
#include "GenomeTrackFixedBin.h"
#include "MaskUtils.h"
#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"
#include "StratifiedMarkovModel.h"

using namespace std;
using namespace rdb;

extern "C" {

/**
 * C_gsynth_score: Score reference sequence under a trained Markov model.
 *
 * The kernel writes one fixed-bin track file per chromosome listed in
 * _chromids. The track directory must already exist (the R wrapper
 * creates it once, even in parallel mode where multiple workers share
 * the dir).
 *
 * @param _log_p_list   List of log-p matrices (one per bin); each is
 *                      num_kmers x 4 in column-major R layout.
 * @param _bin_indices  Integer vector of bin indices for each
 *                      iter-position (0-based; -1 = NA).
 * @param _iter_starts  Integer vector of iter-position start coords.
 * @param _iter_ends    Integer vector of iter-position end coords.
 * @param _iter_ivids   Integer vector: the row of _intervals (0-based)
 *                      each iter-position belongs to. A position takes
 *                      its stratum from the iter-positions of its own
 *                      interval only.
 * @param _intervals    R intervals object (regions to score); must not
 *                      overlap (the R wrapper unifies overlaps).
 * @param _track_name   String: misha track name (used to look up the
 *                      track dir via rdb::track2path).
 * @param _chromids     Integer vector of chromids (0-based) the kernel
 *                      should write files for. NULL or empty = all
 *                      chroms in the chromkey.
 * @param _binsize      Integer: output bin size in bp (resolution).
 * @param _k            Integer: Markov order k.
 * @param _n_policy     Integer: context-N policy (0 = NA, 1 = uniform).
 *                      Predicted-base-N is always NA regardless of this
 *                      flag — the model has no log P for non-ACGT bases.
 * @param _sparse_policy Integer: 0 = NA, 1 = uniform.
 * @param _mask         R intervals object (positions to mark NA in the
 *                      output). NULL = no mask.
 * @param _envir        R environment.
 *
 * @return R_NilValue on success.
 */
SEXP C_gsynth_score(SEXP _log_p_list, SEXP _bin_indices,
                    SEXP _iter_starts, SEXP _iter_ends, SEXP _iter_ivids,
                    SEXP _intervals, SEXP _track_name, SEXP _chromids,
                    SEXP _binsize, SEXP _k,
                    SEXP _n_policy, SEXP _sparse_policy, SEXP _mask,
                    SEXP _envir) {
    try {
        RdbInitializer rdb_init;
        IntervUtils iu(_envir);

        // ---- Parse scalars ----
        int k = Rf_asInteger(_k);
        if (k < 1 || k > StratifiedMarkovModel::MAX_K) {
            verror("k must be between 1 and %d",
                   StratifiedMarkovModel::MAX_K);
        }
        int num_kmers = 1;
        for (int i = 0; i < k; ++i) num_kmers *= NUM_BASES;

        unsigned binsize = (unsigned)Rf_asInteger(_binsize);
        if (binsize <= 0) verror("binsize must be a positive integer");

        int n_policy = Rf_asInteger(_n_policy);            // 0=NA,1=unif
        int sparse_policy = Rf_asInteger(_sparse_policy);  // 0=NA,1=unif
        const float UNIFORM_LOGP = (float)std::log(0.25);

        // ---- Parse log_p list (num_bins entries, each num_kmers x 4) ----
        int num_bins = Rf_length(_log_p_list);
        if (num_bins <= 0) verror("log_p_list is empty");

        // Flat layout: log_p[bin][ctx * NUM_BASES + base].
        // A sparse bin (training-time min_obs filter) is marked by setting every cell of cdf to
        // NA in R, so log_p is NaN throughout. A bin that has only some NaN rows is not sparse:
        // with pseudocount = 0 a context the bin never saw has one.
        vector<vector<float>> log_p(num_bins);
        vector<bool> bin_is_sparse(num_bins, false);
        for (int b = 0; b < num_bins; ++b) {
            SEXP m = VECTOR_ELT(_log_p_list, b);
            if (!Rf_isReal(m)) verror("log_p_list[%d] is not numeric", b + 1);
            if (Rf_length(m) != num_kmers * NUM_BASES) {
                verror("log_p_list[%d] has wrong length (%d, expected %d)",
                       b + 1, Rf_length(m), num_kmers * NUM_BASES);
            }
            double *p = REAL(m);
            bin_is_sparse[b] = true;
            for (int ctx = 0; ctx < num_kmers && bin_is_sparse[b]; ++ctx)
                bin_is_sparse[b] = std::isnan(p[ctx]);
            log_p[b].resize(num_kmers * NUM_BASES);
            for (int ctx = 0; ctx < num_kmers; ++ctx) {
                for (int base = 0; base < NUM_BASES; ++base) {
                    // R matrices are column-major: [row + col * nrow]
                    double v = p[ctx + base * num_kmers];
                    log_p[b][ctx * NUM_BASES + base] = (float)v;
                }
            }
        }

        // ---- Parse bin indices ----
        int num_iter_positions = Rf_length(_bin_indices);
        if (Rf_length(_iter_starts) != num_iter_positions ||
            Rf_length(_iter_ends) != num_iter_positions ||
            Rf_length(_iter_ivids) != num_iter_positions)
            verror("iterator starts, ends and interval ids must match the bin indices in length");
        int *bin_indices = INTEGER(_bin_indices);
        int *iter_starts = INTEGER(_iter_starts);
        int *iter_ends = INTEGER(_iter_ends);
        int *iter_ivids = INTEGER(_iter_ivids);

        // ---- Parse intervals ----
        const GenomeChromKey &chromkey = iu.get_chromkey();
        int num_chroms = chromkey.get_num_chroms();
        vector<vector<GInterval>> sample_per_chrom(num_chroms);
        if (!Rf_isNull(_intervals)) {
            GIntervalsFetcher1D *si = NULL;
            iu.convert_rintervs(_intervals, &si, NULL);
            unique_ptr<GIntervalsFetcher1D> guard(si);
            si->sort();
            for (si->begin_iter(); !si->isend(); si->next()) {
                const GInterval &iv = si->cur_interval();
                if (iv.chromid >= 0 && iv.chromid < num_chroms)
                    sample_per_chrom[iv.chromid].push_back(iv);
            }
        }

        // ---- Parse mask intervals (positions to NA-mark in the output) ----
        vector<vector<GInterval>> mask_per_chrom(num_chroms);
        if (!Rf_isNull(_mask)) {
            GIntervalsFetcher1D *mi = NULL;
            iu.convert_rintervs(_mask, &mi, NULL);
            unique_ptr<GIntervalsFetcher1D> mguard(mi);
            mi->sort();
            for (mi->begin_iter(); !mi->isend(); mi->next()) {
                const GInterval &iv = mi->cur_interval();
                if (iv.chromid >= 0 && iv.chromid < num_chroms)
                    mask_per_chrom[iv.chromid].push_back(iv);
            }
        }

        // ---- Resolve track dir. R wrapper has already created it
        //      (mkdir before fork in parallel mode), so we only need
        //      the path; do not call create_track_dir which mkdir's
        //      and would fail concurrently for multiple workers. ----
        const char *track_name = CHAR(STRING_ELT(_track_name, 0));
        string track_dir_s = track2path(_envir, track_name);

        // ---- Build list of chromids the kernel should process. ----
        vector<int> chroms_to_process;
        if (Rf_isNull(_chromids) || Rf_length(_chromids) == 0) {
            chroms_to_process.reserve(num_chroms);
            for (int c = 0; c < num_chroms; ++c) {
                chroms_to_process.push_back(c);
            }
        } else {
            int *cids = INTEGER(_chromids);
            int n = Rf_length(_chromids);
            chroms_to_process.reserve(n);
            for (int i = 0; i < n; ++i) {
                if (cids[i] >= 0 && cids[i] < num_chroms) {
                    chroms_to_process.push_back(cids[i]);
                }
            }
        }

        // ---- Stratum bin lookup per interval: (start, end, bin index) of
        //      the iter-positions of each row of _intervals, sorted by start ----
        typedef std::tuple<int64_t, int64_t, int> IterBin;
        int max_ivid = -1;
        for (int i = 0; i < num_iter_positions; ++i)
            max_ivid = max(max_ivid, iter_ivids[i]);
        vector<vector<IterBin>> interval_bins(max_ivid + 1);
        for (int i = 0; i < num_iter_positions; ++i) {
            if (iter_ivids[i] >= 0)
                interval_bins[iter_ivids[i]].push_back(std::make_tuple(
                    (int64_t)iter_starts[i], (int64_t)iter_ends[i], bin_indices[i]));
        }
        for (auto &bins : interval_bins)
            sort(bins.begin(), bins.end());
        const vector<IterBin> no_bins;

        GenomeSeqFetch seqfetch;
        seqfetch.set_seqdir(string(rdb::get_groot(_envir)) + "/seq");

        // Total bp for progress reporting (only over chroms we'll process).
        uint64_t total_bp = 0;
        for (int chromid : chroms_to_process) {
            for (const auto &iv : sample_per_chrom[chromid])
                total_bp += iv.end - iv.start;
        }
        Progress_reporter progress;
        progress.init(total_bp, 1000000);

        const float NaN_FLOAT = numeric_limits<float>::quiet_NaN();

        // Iterate the assigned chromosomes. Every assigned chrom gets a
        // track file, even if no input intervals fall on it (writes
        // all-NaN). In parallel mode, workers split the chromkey set
        // such that every chrom is owned by exactly one worker, so the
        // resulting track dir always has a file per chrom.
        for (int chromid : chroms_to_process) {
            int64_t chrom_size = chromkey.get_chrom_size(chromid);
            if (chrom_size <= 0) continue;

            int64_t num_out_bins =
                ((int64_t)chrom_size + binsize - 1) / binsize;

            // Per-bin running state. We can't simply sum log_p as we go
            // because if any bp is NA the bin must be NA (strict
            // policy preserves T(a) = log P(seq[a..a+r-1] | ...)).
            //   running_sum[i]  -- accumulated log_p sum for bin i
            //   any_na[i]       -- true if any bp in bin i is NA
            //   covered_bp[i]   -- bp count in bin i inside any input
            //                      interval (0 => bin is outside data)
            vector<double> running_sum(num_out_bins, 0.0);
            vector<bool> any_na(num_out_bins, false);
            vector<int64_t> covered_bp(num_out_bins, 0);

            const vector<GInterval> &ivs = sample_per_chrom[chromid];
            const vector<GInterval> &mask_ivs = mask_per_chrom[chromid];

            for (size_t iv_idx = 0; iv_idx < ivs.size(); ++iv_idx) {
                const GInterval &iv = ivs[iv_idx];
                intptr_t ivid = (intptr_t)iv.udata;
                const vector<IterBin> &bins =
                    ivid >= 0 && ivid < (intptr_t)interval_bins.size() ? interval_bins[ivid] : no_bins;
                int64_t start = max<int64_t>(0, iv.start);
                int64_t end = min<int64_t>(chrom_size, iv.end);
                if (end <= start) continue;

                // Read sequence with k bp upstream context where
                // available. seq[0] = read_start; seq[up_pad] = start.
                int64_t read_start = max<int64_t>(0, start - k);
                GInterval read_iv(chromid, read_start, end, 0);
                vector<char> seq;
                seqfetch.read_interval(read_iv, chromkey, seq);

                // Forward cursor over the iter-size bin lookup. Bin queries
                // use pos - k (the leftmost base of the (k+1)-mer context),
                // matching the convention used by training. Initialize the
                // cursor against the first query position the loop will see.
                size_t bin_cursor = 0;
                int64_t first_query = start - k;
                if (!bins.empty()) {
                    while (bin_cursor + 1 < bins.size() &&
                           first_query >= std::get<0>(bins[bin_cursor + 1])) {
                        ++bin_cursor;
                    }
                }

                size_t mask_cursor = 0;

                for (int64_t pos = start; pos < end; ++pos) {
                    int64_t out_bin = pos / binsize;
                    if (out_bin < 0 || out_bin >= num_out_bins) continue;

                    covered_bp[out_bin]++;

                    if (any_na[out_bin]) {
                        // already poisoned — no need to score this bp
                        continue;
                    }

                    // Mask check (unconditional NA, before any model work).
                    if (!mask_ivs.empty() &&
                        is_position_masked(pos, mask_ivs, mask_cursor)) {
                        any_na[out_bin] = true;
                        continue;
                    }

                    // k upstream bases available?
                    int64_t rel = pos - read_start;
                    if (rel < k) {
                        // Hit chromosome start with < k context.
                        // Boundary NA is unconditional (not gated by
                        // n_policy or sparse_policy).
                        any_na[out_bin] = true;
                        continue;
                    }

                    // Encode k-mer context (k bases ending at pos-1).
                    int ctx_idx = StratifiedMarkovModel::encode_kmer(
                        &seq[rel - k], k);
                    int base_idx = StratifiedMarkovModel::encode_base(
                        seq[rel]);

                    // Predicted-base-N is unconditional NA: the model has
                    // no log P for non-ACGT bases. Substituting log(1/4)
                    // would be a fabrication so we never gate this on
                    // n_policy.
                    if (base_idx < 0) {
                        any_na[out_bin] = true;
                        continue;
                    }

                    // Stratum bin lookup at pos - k (context-leftmost
                    // position) to match training's convention.
                    int64_t bin_query_pos = pos - k;
                    int stratum_bin = -1;
                    if (!bins.empty()) {
                        while (bin_cursor + 1 < bins.size() &&
                               bin_query_pos >= std::get<0>(bins[bin_cursor + 1])) {
                            ++bin_cursor;
                        }
                        if (bin_query_pos >= std::get<0>(bins[bin_cursor]) &&
                            bin_query_pos < std::get<1>(bins[bin_cursor])) {
                            stratum_bin = std::get<2>(bins[bin_cursor]);
                        }
                    }

                    bool ctx_n = (ctx_idx < 0);
                    bool stratum_invalid =
                        (stratum_bin < 0 || stratum_bin >= num_bins);
                    bool sparse = (!stratum_invalid &&
                                   bin_is_sparse[stratum_bin]);

                    float contrib;
                    if (ctx_n) {
                        if (n_policy == 1) {
                            contrib = UNIFORM_LOGP;
                        } else {
                            any_na[out_bin] = true;
                            continue;
                        }
                    } else if (stratum_invalid) {
                        // Stratum NA is unconditional — there's no
                        // sensible default to score against.
                        any_na[out_bin] = true;
                        continue;
                    } else if (sparse) {
                        if (sparse_policy == 1) {
                            contrib = UNIFORM_LOGP;
                        } else {
                            any_na[out_bin] = true;
                            continue;
                        }
                    } else {
                        contrib = log_p[stratum_bin]
                                       [ctx_idx * NUM_BASES + base_idx];
                        // Defensive: cell could be NaN (p=0 even after
                        // pseudocount, very rare).
                        if (std::isnan(contrib)) {
                            any_na[out_bin] = true;
                            continue;
                        }
                    }
                    running_sum[out_bin] += contrib;
                }

                progress.report(end - start);
                check_interrupt();
            }

            // Stream per-bin output values through GenomeTrackFixedBin.
            char filename[FILENAME_MAX];
            snprintf(filename, sizeof(filename), "%s/%s",
                     track_dir_s.c_str(),
                     GenomeTrack::get_1d_filename(chromkey,
                                                   chromid).c_str());

            GenomeTrackFixedBin gtrack;
            gtrack.init_write(filename, binsize, chromid);

            vector<float> batch;
            batch.reserve(10000);
            for (int64_t i = 0; i < num_out_bins; ++i) {
                float v;
                if (covered_bp[i] == 0)
                    v = NaN_FLOAT;
                else if (any_na[i])
                    v = NaN_FLOAT;
                else
                    v = (float)running_sum[i];
                batch.push_back(v);
                if (batch.size() >= 10000) {
                    gtrack.write_next_bins(batch.data(), batch.size());
                    batch.clear();
                    check_interrupt();
                }
            }
            if (!batch.empty()) {
                gtrack.write_next_bins(batch.data(), batch.size());
            }
        }

        progress.report_last();
        return R_NilValue;

    } catch (TGLException &e) {
        rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }
    return R_NilValue;
}

}  // extern "C"
