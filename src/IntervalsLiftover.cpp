#include "port.h"

#include <algorithm>
#include "rdbinterval.h"
#include "rdbprogress.h"
#include "rdbutils.h"
#include "AggregationHelpers.h"

using namespace std;
using namespace rdb;

extern "C" {

SEXP gintervs_liftover(SEXP _src_intervs, SEXP _chain, SEXP _src_overlap_policy, SEXP _tgt_overlap_policy, SEXP _canonic, SEXP _include_metadata, SEXP _value_col, SEXP _multi_target_agg, SEXP _nth_param, SEXP _na_rm, SEXP _min_n, SEXP _envir)
{
	try {
		RdbInitializer rdb_init;

		if (!Rf_isString(_src_overlap_policy) || Rf_length(_src_overlap_policy) != 1)
			verror("Source overlap policy argument is not a string");

		if (!Rf_isString(_tgt_overlap_policy) || Rf_length(_tgt_overlap_policy) != 1)
			verror("Target overlap policy argument is not a string");

		if (!is_true_or_false(_canonic))
			verror("canonic must be TRUE or FALSE");
		if (!is_true_or_false(_include_metadata))
			verror("include_metadata must be TRUE or FALSE");
		bool canonic = LOGICAL(_canonic)[0];
		bool include_metadata = LOGICAL(_include_metadata)[0];

		// Parse aggregation parameters
		bool use_aggregation = false;
		const char *value_col_name = NULL;
		AggregationConfig agg_cfg;
		agg_cfg.na_rm = true;
		agg_cfg.min_n = -1;
		agg_cfg.nth_index = -1;
		SEXP value_col_data = R_NilValue;
		int value_col_idx = -1;

		if (!Rf_isNull(_value_col)) {
			use_aggregation = true;
			if (!Rf_isString(_value_col) || Rf_length(_value_col) != 1)
				verror("value_col must be a single string");

			value_col_name = CHAR(STRING_ELT(_value_col, 0));

			// Parse multi_target_agg
			if (!Rf_isString(_multi_target_agg) || Rf_length(_multi_target_agg) != 1)
				verror("multi_target_agg must be a single string");
			const char *agg_type_str = CHAR(STRING_ELT(_multi_target_agg, 0));
			agg_cfg.type = parse_aggregation_type(agg_type_str);

			// Parse na.rm
			if (!is_true_or_false(_na_rm))
				verror("na.rm must be TRUE or FALSE");
			agg_cfg.na_rm = LOGICAL(_na_rm)[0];

			// Parse min_n
			if (!Rf_isInteger(_min_n) || Rf_length(_min_n) != 1)
				verror("min_n must be a single integer");
			int min_n_val = INTEGER(_min_n)[0];
			if (min_n_val != NA_INTEGER)
				agg_cfg.min_n = min_n_val;

			// Parse nth_index for nth aggregation
			if (!Rf_isInteger(_nth_param) || Rf_length(_nth_param) != 1)
				verror("nth_param must be a single integer");
			int nth_val = INTEGER(_nth_param)[0];
			if (nth_val != NA_INTEGER)
				agg_cfg.nth_index = nth_val;
		}

		IntervUtils iu(_envir);
		iu.set_record_func("gintervals.liftover");
		const char *src_overlap_policy = CHAR(STRING_ELT(_src_overlap_policy, 0));
		const char *tgt_overlap_policy = CHAR(STRING_ELT(_tgt_overlap_policy, 0));
		std::string effective_tgt_policy = tgt_overlap_policy;
		bool is_agg_policy = !strcmp(tgt_overlap_policy, "agg");

		// Strategy enum for clustering policies
		enum ClusterStrategy { STRAT_UNION, STRAT_SUM, STRAT_MAX };
		bool use_clustering = false;
		ClusterStrategy strat = STRAT_UNION;

		if (!strcmp(tgt_overlap_policy, "best_cluster_union") || !strcmp(tgt_overlap_policy, "best_source_cluster")) {
			effective_tgt_policy = "keep"; // Load ALL chains to resolve later
			use_clustering = true;
			strat = STRAT_UNION;
		} else if (!strcmp(tgt_overlap_policy, "best_cluster_sum")) {
			effective_tgt_policy = "keep";
			use_clustering = true;
			strat = STRAT_SUM;
		} else if (!strcmp(tgt_overlap_policy, "best_cluster_max")) {
			effective_tgt_policy = "keep";
			use_clustering = true;
			strat = STRAT_MAX;
		} else if (!strcmp(tgt_overlap_policy, "auto")) {
			effective_tgt_policy = "auto_score";
		}

		ChainIntervals chain_intervs;
		vector<string> src_id2chrom;

		iu.convert_rchain_intervs(_chain, chain_intervs, src_id2chrom);

		// Source overlaps first, then target overlaps, as gintervals.load_chain resolves them
		chain_intervs.sort_by_src();
		chain_intervs.handle_src_overlaps(src_overlap_policy, iu.get_chromkey(), src_id2chrom);
		chain_intervs.sort_by_tgt();
		chain_intervs.handle_tgt_overlaps(effective_tgt_policy, iu.get_chromkey(), src_id2chrom);
		chain_intervs.set_tgt_overlap_policy(effective_tgt_policy);

		// Build auxiliary structures for efficient source interval mapping
		chain_intervs.sort_by_src();
		chain_intervs.buildSrcAux();

		GenomeChromKey src_chromkey;
		for (vector<string>::const_iterator ichrom = src_id2chrom.begin(); ichrom != src_id2chrom.end(); ++ichrom)
			src_chromkey.add_chrom(*ichrom, numeric_limits<int64_t>::max());

		// Number of source intervals, to tell "no chromosome in the chain" from "nothing given"
		int64_t orig_src_rows = -1;
		if (Rf_isVector(_src_intervs) && !Rf_isString(_src_intervs) && Rf_length(_src_intervs) >= GInterval::NUM_COLS) {
			SEXP starts = VECTOR_ELT(_src_intervs, GInterval::START);
			if (Rf_isReal(starts) || Rf_isInteger(starts))
				orig_src_rows = Rf_length(starts);
		}

		// Intervals on chromosomes the chain does not have are dropped: they map nowhere, and when none
		// is left the result is empty, as when no interval overlaps the chain
		GIntervals src_intervs1d;
		GIntervals2D src_intervs2d;
		iu.convert_rintervs(_src_intervs, &src_intervs1d, &src_intervs2d, false, &src_chromkey, "", NULL, true, true);
		// None of them at all is more likely a naming mismatch (e.g. "7" vs "chr7") than a real empty result
		if (orig_src_rows > 0 && src_intervs1d.empty() && src_intervs2d.empty()) {
			char msg[1000];
			snprintf(msg, sizeof(msg), "None of the intervals' chromosomes is a source chromosome of the chain (%s%s); the result is empty",
					 src_id2chrom.empty() ? "the chain is empty" : "for example ",
					 src_id2chrom.empty() ? "" : src_id2chrom.front().c_str());
			add_pending_diagnostic(_envir, "warning", msg);
		}
		src_intervs1d.sort();
		src_intervs2d.sort();

		// Extract value column if aggregation is enabled
		vector<double> src_values;
		if (use_aggregation) {
			// Find the value column in the source intervals dataframe
			SEXP col_names = Rf_getAttrib(_src_intervs, R_NamesSymbol);
			if (Rf_isNull(col_names))
				verror("Source intervals must have column names when value_col is specified");

			int ncols = Rf_length(_src_intervs);
			value_col_idx = -1;
			for (int i = 0; i < ncols; ++i) {
				if (!strcmp(CHAR(STRING_ELT(col_names, i)), value_col_name)) {
					value_col_idx = i;
					value_col_data = VECTOR_ELT(_src_intervs, i);
					break;
				}
			}

			if (value_col_idx < 0)
				verror("value_col '%s' not found in source intervals", value_col_name);

			// Extract values as doubles
			int n_rows = Rf_length(value_col_data);
			src_values.resize(n_rows);

			if (Rf_isReal(value_col_data)) {
				double *vals = REAL(value_col_data);
				for (int i = 0; i < n_rows; ++i)
					src_values[i] = vals[i];
			} else if (Rf_isInteger(value_col_data)) {
				int *vals = INTEGER(value_col_data);
				for (int i = 0; i < n_rows; ++i)
					src_values[i] = (vals[i] == NA_INTEGER) ? numeric_limits<double>::quiet_NaN() : static_cast<double>(vals[i]);
			} else {
				verror("value_col must be numeric or integer");
			}
		}

		vector<int> src_indices;
		vector<int64_t> chain_ids;
		vector<double> scores;
		vector<double> values;  // Track values for aggregation
		// the vectors of the intervals, IDs, chains, scores and values, and the data frame made of them; with
		// aggregation, the entries it sorts too
		iu.set_record_bytes("gintervals.liftover", src_intervs2d.empty() ? (use_aggregation ? 180 : 112) : 2 * (sizeof(GInterval2D) + sizeof(int)), "intervals",
							src_intervs2d.empty() ? (use_aggregation ? 60 : 52) : sizeof(GInterval2D) + sizeof(int));
		GIntervals tgt_intervs1d;
		GIntervals2D tgt_intervs2d;

		// 1D intervals
		if (!src_intervs1d.empty()) {
			GIntervals tmp_tgt_intervs;
			vector<ChainMappingMetadata> tmp_metadata;
			ChainIntervals::const_iterator hint = chain_intervs.begin();

			for (GIntervals::const_iterator isrc_interv = src_intervs1d.begin(); isrc_interv != src_intervs1d.end(); ++isrc_interv) {
				tmp_tgt_intervs.clear();
				tmp_metadata.clear();
				hint = chain_intervs.map_interval(*isrc_interv, tmp_tgt_intervs, hint, &tmp_metadata);

				// Clustering Strategy: cluster by source overlap (and same chain_id), keep heaviest cluster
				if (use_clustering && tmp_tgt_intervs.size() > 1) {
					// A. Zip intervals and metadata into candidates
					struct Candidate {
						GInterval interv;
						ChainMappingMetadata meta;
					};
					size_t n = tmp_tgt_intervs.size();
					vector<Candidate> candidates(n);
					for (size_t i = 0; i < n; ++i) {
						candidates[i].interv = tmp_tgt_intervs[i];
						if (i < tmp_metadata.size()) candidates[i].meta = tmp_metadata[i];
					}

					// B. Union-Find data structure for clustering
					vector<size_t> parent(n), rank_uf(n, 0);
					for (size_t i = 0; i < n; ++i) parent[i] = i;

					// Find with path compression
					std::function<size_t(size_t)> find_root = [&](size_t x) -> size_t {
						if (parent[x] != x) parent[x] = find_root(parent[x]);
						return parent[x];
					};

					// Union by rank
					auto unite = [&](size_t x, size_t y) {
						size_t rx = find_root(x), ry = find_root(y);
						if (rx == ry) return;
						if (rank_uf[rx] < rank_uf[ry]) std::swap(rx, ry);
						parent[ry] = rx;
						if (rank_uf[rx] == rank_uf[ry]) rank_uf[rx]++;
					};

					// C. Connect candidates with same chain_id
					unordered_map<int64_t, vector<size_t>> chain_id_groups;
					for (size_t i = 0; i < n; ++i) {
						chain_id_groups[candidates[i].meta.chain_id].push_back(i);
					}
					for (auto& kv : chain_id_groups) {
						vector<size_t>& group = kv.second;
						for (size_t i = 1; i < group.size(); ++i) {
							unite(group[0], group[i]);
						}
					}

					// D. Connect candidates that overlap in source space (sweep line)
					// Sort indices by source start
					vector<size_t> sorted_idx(n);
					for (size_t i = 0; i < n; ++i) sorted_idx[i] = i;
					sort(sorted_idx.begin(), sorted_idx.end(), [&](size_t a, size_t b) {
						return candidates[a].meta.start_src < candidates[b].meta.start_src;
					});

					// Sweep line to find overlaps
					int64_t max_end = -1;
					size_t max_end_idx = 0;
					for (size_t i = 0; i < n; ++i) {
						size_t idx = sorted_idx[i];
						if (candidates[idx].meta.start_src < max_end) {
							// Overlap with previous - connect to the one that set max_end
							unite(idx, max_end_idx);
						}
						if (candidates[idx].meta.end_src > max_end) {
							max_end = candidates[idx].meta.end_src;
							max_end_idx = idx;
						}
					}

					// E. Group candidates by their root (connected component)
					unordered_map<size_t, vector<size_t>> components;
					for (size_t i = 0; i < n; ++i) {
						components[find_root(i)].push_back(i);
					}

					// F. Calculate mass for each component and find the best
					vector<size_t> best_component_indices;
					int64_t best_mass = -1;
					int64_t best_min_start = INT64_MAX;  // For tie-breaking

					for (auto& kv : components) {
						vector<size_t>& comp = kv.second;

						// Sort component members by source start for mass calculation
						sort(comp.begin(), comp.end(), [&](size_t a, size_t b) {
							return candidates[a].meta.start_src < candidates[b].meta.start_src;
						});

						int64_t mass = 0;
						int64_t min_start = candidates[comp[0]].meta.start_src;  // First element after sort

						if (strat == STRAT_UNION) {
							// Union: count unique source bp
							int64_t union_end = -1;
							for (size_t idx : comp) {
								int64_t s = candidates[idx].meta.start_src;
								int64_t e = candidates[idx].meta.end_src;
								if (e > union_end) {
									mass += e - std::max(s, union_end);
									union_end = e;
								}
							}
						} else if (strat == STRAT_SUM) {
							// Sum: total of all segment lengths
							for (size_t idx : comp) {
								mass += candidates[idx].meta.end_src - candidates[idx].meta.start_src;
							}
						} else if (strat == STRAT_MAX) {
							// Max: largest single segment
							for (size_t idx : comp) {
								int64_t len = candidates[idx].meta.end_src - candidates[idx].meta.start_src;
								mass = std::max(mass, len);
							}
						}

						// Prefer higher mass, or earlier start position for ties
						if (mass > best_mass || (mass == best_mass && min_start < best_min_start)) {
							best_mass = mass;
							best_min_start = min_start;
							best_component_indices = comp;
						}
					}

					// G. Apply result: keep only the best component
					tmp_tgt_intervs.clear();
					tmp_metadata.clear();

					for (size_t idx : best_component_indices) {
						tmp_tgt_intervs.push_back(candidates[idx].interv);
						tmp_metadata.push_back(candidates[idx].meta);
					}
				}

				if (!tmp_tgt_intervs.empty()) {
					int src_idx = iu.get_orig_interv_idx(*isrc_interv);
					tgt_intervs1d.insert(tgt_intervs1d.end(), tmp_tgt_intervs.begin(), tmp_tgt_intervs.end());
					src_indices.insert(src_indices.end(), tmp_tgt_intervs.size(), src_idx + 1);
					for (size_t i = 0; i < tmp_metadata.size(); ++i) {
						chain_ids.push_back(tmp_metadata[i].chain_id);
						scores.push_back(tmp_metadata[i].score);
					}
					if (use_aggregation) {
						// Track value for this source interval
						double val = src_values[src_idx];
						values.insert(values.end(), tmp_tgt_intervs.size(), val);
					}
					iu.verify_max_data_size(tgt_intervs1d.size(), "Result");
				}
			}
		}
		// 2D intervals
		else {
			GInterval src_intervs[2];
			GIntervals tmp_tgt_intervs[2];
			ChainIntervals::const_iterator hints[2] = { chain_intervs.begin(), chain_intervs.begin() };

			for (GIntervals2D::const_iterator isrc_interv = src_intervs2d.begin(); isrc_interv != src_intervs2d.end(); ++isrc_interv) {
				src_intervs[0].chromid = isrc_interv->chromid1();
				src_intervs[0].start = isrc_interv->start1();
				src_intervs[0].end = isrc_interv->end1();
				src_intervs[1].chromid = isrc_interv->chromid2();
				src_intervs[1].start = isrc_interv->start2();
				src_intervs[1].end = isrc_interv->end2();

				hints[0] = chain_intervs.map_interval(src_intervs[0], tmp_tgt_intervs[0], hints[0]);
				hints[1] = chain_intervs.map_interval(src_intervs[1], tmp_tgt_intervs[1], hints[1]);

				for (GIntervals::const_iterator iinterv1 = tmp_tgt_intervs[0].begin(); iinterv1 != tmp_tgt_intervs[0].end(); ++iinterv1) {
					for (GIntervals::const_iterator iinterv2 = tmp_tgt_intervs[1].begin(); iinterv2 != tmp_tgt_intervs[1].end(); ++iinterv2) {
						tgt_intervs2d.push_back(GInterval2D(iinterv1->chromid, iinterv1->start, iinterv1->end, iinterv2->chromid, iinterv2->start, iinterv2->end));
						src_indices.push_back(iu.get_orig_interv_idx(*isrc_interv) + 1);
						iu.verify_max_data_size(tgt_intervs2d.size(), "Result");
					}
				}
			}
		}

		// If aggregation is requested, combine overlapping target intervals (per chrom) using agg_cfg
		if (use_aggregation && !tgt_intervs1d.empty()) {
			AggregationConfig agg_cfg_local = agg_cfg; // copy
			struct IntervalEntry {
				int64_t start;
				int64_t end;
				double  value;
				int     interval_id;
				int64_t chain_id;
				double  score;
			};

			// Group by chromid only (aggregate across all chain_ids)
			std::map<int, std::vector<IntervalEntry> > groups;
			for (size_t i = 0; i < tgt_intervs1d.size(); ++i) {
				IntervalEntry entry;
				entry.start = tgt_intervs1d[i].start;
				entry.end = tgt_intervs1d[i].end;
				entry.value = values[i];
				entry.interval_id = src_indices[i];
				entry.chain_id = chain_ids[i];
				entry.score = scores.empty() ? numeric_limits<double>::quiet_NaN() : scores[i];
				groups[tgt_intervs1d[i].chromid].push_back(entry);
			}

			GIntervals aggregated_intervs;
			vector<int> aggregated_src_indices;
			vector<int64_t> aggregated_chain_ids;
			vector<double> aggregated_scores;
			vector<double> aggregated_values;

			for (std::map<int, std::vector<IntervalEntry> >::iterator g = groups.begin(); g != groups.end(); ++g) {
				const int chromid = g->first;
				std::vector<IntervalEntry> &entries = g->second;

				// Collect breakpoints
				std::vector<int64_t> breaks;
				breaks.reserve(entries.size() * 2);
				for (size_t i = 0; i < entries.size(); ++i) {
					breaks.push_back(entries[i].start);
					breaks.push_back(entries[i].end);
				}
				std::sort(breaks.begin(), breaks.end());
				breaks.erase(std::unique(breaks.begin(), breaks.end()), breaks.end());

				AggregationState agg_state;
				agg_state.contributions.reserve(entries.size());

				// Sweep adjacent breakpoints
				for (size_t b = 0; b + 1 < breaks.size(); ++b) {
					int64_t seg_start = breaks[b];
					int64_t seg_end = breaks[b + 1];
					if (seg_start >= seg_end)
						continue;

					agg_state.reset();
					bool any_contrib = false;
					int first_interval_id = -1;
					bool same_interval_id = true;
					int64_t first_chain_id = -1;
					bool same_chain_id = true;
					double seg_score = numeric_limits<double>::quiet_NaN();
					bool same_score = true;

					for (size_t i = 0; i < entries.size(); ++i) {
						int64_t overlap_start = std::max<int64_t>(seg_start, entries[i].start);
						int64_t overlap_end = std::min<int64_t>(seg_end, entries[i].end);
						if (overlap_start < overlap_end) {
							any_contrib = true;
							double overlap_len = static_cast<double>(overlap_end - overlap_start);
							double locus_len = static_cast<double>(seg_end - seg_start);
							// Use unique contributor id (chain + interval) to avoid coalescing distinct source intervals
							int64_t contrib_chain_id = (entries[i].chain_id << 32) ^ static_cast<int64_t>(entries[i].interval_id);
							// first, last and nth order by where the lifted piece lies: clipped to the
							// segment, every piece covering it would tie and they would order by value
							aggregation_state_add(
								agg_state,
								entries[i].value,
								overlap_len,
								locus_len,
								entries[i].start,
								entries[i].end,
								contrib_chain_id
							);

							if (first_interval_id < 0)
								first_interval_id = entries[i].interval_id;
							else if (first_interval_id != entries[i].interval_id)
								same_interval_id = false;

							if (first_chain_id < 0)
								first_chain_id = entries[i].chain_id;
							else if (first_chain_id != entries[i].chain_id)
								same_chain_id = false;

							if (std::isnan(seg_score))
								seg_score = entries[i].score;
							else if (seg_score != entries[i].score)
								same_score = false;
						}
					}

					if (!any_contrib)
						continue;

					double aggregated = aggregate_values(agg_cfg_local, agg_state);
					float out_val = numeric_limits<float>::quiet_NaN();
					if (!std::isnan(aggregated))
						out_val = static_cast<float>(aggregated);

					// When aggregating across multiple sources/chains, use NA to indicate aggregated result
					int out_interval_id = same_interval_id ? first_interval_id : NA_INTEGER;
					int64_t out_chain_id = same_chain_id ? first_chain_id : NA_INTEGER;
					double out_score = numeric_limits<double>::quiet_NaN();
					if (include_metadata && same_score)
						out_score = seg_score;

					GInterval out_interv(chromid, seg_start, seg_end, 0);
					if (!aggregated_intervs.empty()) {
						// Merge with previous if contiguous and identical metadata/value
						size_t last = aggregated_intervs.size() - 1;
						bool same_meta = aggregated_src_indices[last] == out_interval_id &&
						                 aggregated_chain_ids[last] == out_chain_id &&
						                 ((!include_metadata) || (aggregated_scores[last] == out_score || (std::isnan(aggregated_scores[last]) && std::isnan(out_score))));
						bool same_val = aggregated_values[last] == out_val || (std::isnan(aggregated_values[last]) && std::isnan(out_val));
						if (same_meta && same_val && aggregated_intervs[last].chromid == chromid && aggregated_intervs[last].end == seg_start) {
							aggregated_intervs[last].end = seg_end;
							continue;
						}
					}

					aggregated_intervs.push_back(out_interv);
					aggregated_src_indices.push_back(out_interval_id);
					aggregated_chain_ids.push_back(out_chain_id);
					if (include_metadata)
						aggregated_scores.push_back(out_score);
					aggregated_values.push_back(out_val);
				}
			}

			// Replace original vectors with aggregated results
			tgt_intervs1d.swap(aggregated_intervs);
			src_indices.swap(aggregated_src_indices);
			chain_ids.swap(aggregated_chain_ids);
			scores.swap(aggregated_scores);
			values.swap(aggregated_values);
			// aggregated_scores is only populated when include_metadata; otherwise
			// it is empty. Size `scores` to the aggregated interval count (NaN-filled)
			// so the canonic loop's scores[idx] (idx over [0, M)) never reads out of
			// bounds when aggregation produced more segments than raw mappings.
			if (scores.size() != tgt_intervs1d.size())
				scores.assign(tgt_intervs1d.size(), numeric_limits<double>::quiet_NaN());
		}

		// Canonicalization: merge adjacent intervals within the same intervalID and chain_id
		if (canonic && !tgt_intervs1d.empty()) {
			// Create index pairs for sorting: (index, intervalID, chain_id, chromid, start)
			vector<size_t> order(tgt_intervs1d.size());
			for (size_t i = 0; i < order.size(); ++i)
				order[i] = i;

			// Sort by intervalID, then chain_id, then chromid, then start
			sort(order.begin(), order.end(), [&](size_t a, size_t b) {
				if (src_indices[a] != src_indices[b])
					return src_indices[a] < src_indices[b];
				if (chain_ids[a] != chain_ids[b])
					return chain_ids[a] < chain_ids[b];
				if (tgt_intervs1d[a].chromid != tgt_intervs1d[b].chromid)
					return tgt_intervs1d[a].chromid < tgt_intervs1d[b].chromid;
				return tgt_intervs1d[a].start < tgt_intervs1d[b].start;
			});

			// Merge adjacent intervals within same intervalID and chain_id. A missing one (several
			// contributors) is not known to be the same as the next, and pieces of different values
			// stay apart.
			GIntervals merged_intervs;
			vector<int> merged_indices;
			vector<int64_t> merged_chain_ids;
			vector<double> merged_scores;
			vector<double> merged_values;

			for (size_t i = 0; i < order.size(); ++i) {
				size_t idx = order[i];
				const GInterval &interval = tgt_intervs1d[idx];
				int intervalID = src_indices[idx];
				int64_t chainID = chain_ids[idx];
				double score = scores[idx];
				double val = use_aggregation ? values[idx] : 0.0;

				if (merged_intervs.empty() ||
				    intervalID == NA_INTEGER ||
				    chainID == static_cast<int64_t>(NA_INTEGER) ||
				    merged_indices.back() != intervalID ||
				    merged_chain_ids.back() != chainID ||
				    merged_intervs.back().chromid != interval.chromid ||
				    merged_intervs.back().end != interval.start ||
				    (use_aggregation && merged_values.back() != val && !(std::isnan(merged_values.back()) && std::isnan(val)))) {
					// Start new interval
					merged_intervs.push_back(interval);
					merged_indices.push_back(intervalID);
					merged_chain_ids.push_back(chainID);
					merged_scores.push_back(score);
					if (use_aggregation)
						merged_values.push_back(val);
				} else {
					// Merge with previous (extend end)
					merged_intervs.back().end = interval.end;
				}
			}

			tgt_intervs1d = merged_intervs;
			src_indices = merged_indices;
			chain_ids = merged_chain_ids;
			scores = merged_scores;
			if (use_aggregation)
				values = merged_values;
		}

		// assemble the answer
		SEXP answer;
		unsigned num_interv_cols;

		// Check if intervalID and chain_id are all NA (aggregated across multiple sources/chains)
		// When using agg policy with aggregation, always exclude these columns
		bool has_valid_interval_ids = false;
		bool has_valid_chain_ids = false;
		if (!tgt_intervs1d.empty() && !(is_agg_policy && use_aggregation)) {
			for (size_t i = 0; i < src_indices.size(); ++i) {
				if (src_indices[i] != NA_INTEGER) {
					has_valid_interval_ids = true;
					break;
				}
			}
			for (size_t i = 0; i < chain_ids.size(); ++i) {
				// For int64_t, check against NA_INTEGER cast to int64_t
				if (chain_ids[i] != static_cast<int64_t>(NA_INTEGER)) {
					has_valid_chain_ids = true;
					break;
				}
			}
		}

		unsigned protect_mark = protect_depth();

		if (!tgt_intervs1d.empty()) {
			// Count columns: intervalID and chain_id only if they contain non-NA values
			int extra_cols = 0;
			if (has_valid_interval_ids) extra_cols++;  // intervalID
			if (has_valid_chain_ids) extra_cols++;     // chain_id
			if (include_metadata) extra_cols++;        // score
			if (use_aggregation) extra_cols++;         // value
			answer = iu.convert_intervs(&tgt_intervs1d, GInterval::NUM_COLS + extra_cols);
			num_interv_cols = GInterval::NUM_COLS;
		} else if (!tgt_intervs2d.empty()) {
			answer = iu.convert_intervs(&tgt_intervs2d, GInterval2D::NUM_COLS + 1);
			num_interv_cols = GInterval2D::NUM_COLS;
		} else
			return R_NilValue;

		// Add intervalID, chain_id, and optionally score and value columns for 1D intervals
		if (!tgt_intervs1d.empty()) {
			SEXP rsrc_indices = R_NilValue;
			SEXP rchain_ids = R_NilValue;
			SEXP rscores = R_NilValue;
			SEXP rvalues = R_NilValue;
			SEXP col_names = Rf_getAttrib(answer, R_NamesSymbol);
			rprotect(col_names);

			int col_idx = num_interv_cols;

			// Only add intervalID if it contains non-NA values
			if (has_valid_interval_ids) {
				rprotect(rsrc_indices = RSaneAllocVector(INTSXP, src_indices.size()));
				for (size_t i = 0; i < src_indices.size(); ++i)
					INTEGER(rsrc_indices)[i] = src_indices[i];
				SET_STRING_ELT(col_names, col_idx, Rf_mkChar("intervalID"));
				SET_VECTOR_ELT(answer, col_idx, rsrc_indices);
				col_idx++;
			}

			// Only add chain_id if it contains non-NA values
			if (has_valid_chain_ids) {
				rprotect(rchain_ids = RSaneAllocVector(REALSXP, chain_ids.size()));
				for (size_t i = 0; i < chain_ids.size(); ++i)
					REAL(rchain_ids)[i] = chain_ids[i] == static_cast<int64_t>(NA_INTEGER) ? NA_REAL : (double)chain_ids[i];
				SET_STRING_ELT(col_names, col_idx, Rf_mkChar("chain_id"));
				SET_VECTOR_ELT(answer, col_idx, rchain_ids);
				col_idx++;
			}

			if (include_metadata) {
				rprotect(rscores = RSaneAllocVector(REALSXP, scores.size()));
				for (size_t i = 0; i < scores.size(); ++i)
					REAL(rscores)[i] = scores[i];
				SET_STRING_ELT(col_names, col_idx, Rf_mkChar("score"));
				SET_VECTOR_ELT(answer, col_idx, rscores);
				col_idx++;
			}

			if (use_aggregation) {
				rprotect(rvalues = RSaneAllocVector(REALSXP, values.size()));
				for (size_t i = 0; i < values.size(); ++i)
					REAL(rvalues)[i] = values[i];
				SET_STRING_ELT(col_names, col_idx, Rf_mkChar(value_col_name));
				SET_VECTOR_ELT(answer, col_idx, rvalues);
			}

			// Keep "answer" (protected first by convert_intervs); col_names and every
			// optional column above it are reachable from it now. A hand-maintained
			// count would have to track which of the four optional columns exist.
			runprotect_to(protect_mark + 1);
			return answer;
		}

		// Add intervalID column for 2D intervals
        SEXP rsrc_indices;
        SEXP col_names = Rf_getAttrib(answer, R_NamesSymbol);
        rprotect(col_names);

        rprotect(rsrc_indices = RSaneAllocVector(INTSXP, src_indices.size()));

		for (vector<int>::const_iterator iindex = src_indices.begin(); iindex != src_indices.end(); ++iindex)
			INTEGER(rsrc_indices)[iindex - src_indices.begin()] = *iindex;

        SET_STRING_ELT(col_names, num_interv_cols, Rf_mkChar("intervalID"));
        SET_VECTOR_ELT(answer, num_interv_cols, rsrc_indices);

        // Keep "answer"; col_names and rsrc_indices are reachable from it. (The old
        // runprotect(1) popped rsrc_indices, not col_names as its comment claimed.)
        runprotect_to(protect_mark + 1);
        return answer;

	} catch (TGLException &e) {
		rerror("%s", e.msg());
    } catch (const bad_alloc &e) {
        rerror("Out of memory");
    }

	return R_NilValue;
}

}
