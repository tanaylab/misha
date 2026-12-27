#ifndef R_NO_REMAP
#  define R_NO_REMAP
#endif
#include <R.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <Rinternals.h>
#include <stdlib.h>  // for NULL

extern "C" {
    extern SEXP garrayextract(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP garrays_import(SEXP, SEXP, SEXP, SEXP);
    extern SEXP garrays_create(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gbins_quantiles(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gbins_summary(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gbintransform(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gchain2interv(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gcheck_iterator(SEXP, SEXP);
    extern SEXP gcheck_vtrack(SEXP, SEXP);
    extern SEXP C_gcis_decay(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gcompute_strands_autocorr(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    // extern SEXP gcreate_arrays_track(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gcreate_pwm_energy_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gcreate_pwm_energy(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gcreate_test_computer2d_track(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gextract(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gextract_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gfind_neighbors(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gfind_tracks_n_intervals(SEXP, SEXP);
    extern SEXP gget_tracks_attrs(SEXP, SEXP, SEXP);
    extern SEXP gintervals_chrom_sizes(SEXP, SEXP);
    extern SEXP gintervals_import_genes(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gintervals_normalize(SEXP, SEXP, SEXP);
    extern SEXP gintervals_quantiles(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gintervals_quantiles_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gintervals_stats(SEXP, SEXP);
    extern SEXP gintervals_summary(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gintervcanonic(SEXP, SEXP, SEXP);
    extern SEXP gintervdiff(SEXP, SEXP, SEXP);
    extern SEXP ginterv_intersectband(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gintervintersect(SEXP, SEXP, SEXP);
    extern SEXP gintervs_liftover(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gintervsort(SEXP, SEXP);
    extern SEXP gintervunion(SEXP, SEXP, SEXP);
    extern SEXP giterator_intervals(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gmapply(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gmapply_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gpartition(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gquantiles(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gquantiles_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP grbind(SEXP, SEXP);
    extern SEXP C_gsample(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gscreen(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gscreen_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gsegment(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gseqimport(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gseq_multifasta_import(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gseqread(SEXP, SEXP);
    extern SEXP C_gseq_onehot(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_onehot_strings(SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_mask_strings(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gseq_validate_index(SEXP, SEXP);
    extern SEXP gset_tracks_attrs(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gsmooth(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_2d_import(SEXP, SEXP, SEXP);
    extern SEXP gtrack_bintransform(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackconvert(SEXP, SEXP, SEXP);
    extern SEXP gtrack_create_meta(SEXP, SEXP);
    extern SEXP gtrackcreate_multitask(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_create_dense(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_create_dense_chroms(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_create_sparse(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_create_track2d(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackcreate(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_convert_to_indexed_format(SEXP, SEXP, SEXP);
    extern SEXP gtrack_split_indexed_to_per_chrom(SEXP, SEXP, SEXP);
    extern SEXP gtrack_pack_per_chrom_to_indexed(SEXP, SEXP, SEXP);
    extern SEXP gtrack2d_convert_to_indexed(SEXP, SEXP, SEXP);
    extern SEXP gtrack_create_empty_indexed(SEXP, SEXP);
    extern SEXP ginterv_convert(SEXP, SEXP, SEXP);
    extern SEXP ginterv2d_convert(SEXP, SEXP, SEXP);
    extern SEXP gdb_invalidate_dir_cache(SEXP, SEXP);
    extern SEXP gdb_clear_all_dir_caches(SEXP);
    extern SEXP gdb_fsync(SEXP, SEXP, SEXP);
    extern SEXP gdb_copy_files(SEXP, SEXP, SEXP);
    extern SEXP gtrackcor(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gcor_implicit_iterator(SEXP, SEXP, SEXP);
    extern SEXP gcor_is_2d(SEXP, SEXP, SEXP);
    extern SEXP gtrackcor_multitask(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackcor_spearman(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackcor_spearman_multitask(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackcor_spearman_exact(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackcor_spearman_exact_multitask(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackdist(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackdist_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_import_contacts(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackimport_mappedseq(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackimport(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gimport_check_chroms(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gintervals_import_bigwig(SEXP, SEXP, SEXP);
    extern SEXP gintervals_import_bigbed(SEXP, SEXP);
    extern SEXP gtrackimportparquet(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackimportfigwig(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP figwig_info(SEXP, SEXP);
    extern SEXP gtrack_bedgraph_lines(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_bigwig_create(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_bigwig_append(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_bigwig_finish(SEXP, SEXP, SEXP);
    extern SEXP parquet_columns(SEXP, SEXP, SEXP);
    extern SEXP parquet_field_metadata(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrackinfo(SEXP, SEXP, SEXP);
    extern SEXP gprocess_cpu_count(SEXP, SEXP);
    extern SEXP gprocess_memory_limit(SEXP, SEXP);
    extern SEXP gverify_memory(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gmax_rows(SEXP, SEXP);
    extern SEXP gtrack_prefetch(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gredb_write_frags(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gredb_write_map(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_cool_num_points(SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_cool_read(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_cool_coarsen(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_cool_chroms(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_cool_split(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_cool_import(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_intervals_load(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gchrom_files(SEXP, SEXP, SEXP);
    extern SEXP gbigintervs_load_chrom(SEXP, SEXP, SEXP);
    extern SEXP gbigintervs_load_chrom2d(SEXP, SEXP, SEXP, SEXP);
    extern SEXP gbigintervs_load_all(SEXP, SEXP);
    extern SEXP gbigintervs_load_all_2d(SEXP, SEXP);
    extern SEXP gbigintervs_is_indexed(SEXP, SEXP);
    extern SEXP gbigintervs_indexed_create(SEXP, SEXP, SEXP);
    extern SEXP gbigintervs_indexed_write_chrom(SEXP, SEXP, SEXP);
    extern SEXP gbigintervs_indexed_finalize(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gbigintervs_2d_indexed_create(SEXP, SEXP, SEXP);
    extern SEXP gbigintervs_2d_indexed_finalize(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_liftover(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtrack_modify(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtracksummary(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP gtracksummary_multitask(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gwilcox(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);    
    extern SEXP C_revcomp(SEXP);
    extern SEXP C_rev(SEXP);
    extern SEXP C_comp(SEXP);
    extern SEXP C_grandom_genome(SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_pwm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_pwm_multitask(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_pwm_edits(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_pwm_hits(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gintervals_pwm_hits(SEXP, SEXP, SEXP);
    extern SEXP C_gseq_potts(SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gvariants_reach(SEXP, SEXP);
    extern SEXP C_gextract_variants(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gpileup(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gen_insu_track(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_edited(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_potts_score_codes_cmp(SEXP, SEXP);
    extern SEXP C_split_by_range_shares(SEXP, SEXP, SEXP);
    extern SEXP C_gseq_kmer(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_shuffle(SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gsynth_train(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gsynth_train_from_counts(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gsynth_sample(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gsynth_implicit_binsize(SEXP, SEXP, SEXP);
    extern SEXP C_gsynth_replace_kmer(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gsynth_score(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                                SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_gseq_kmer_dist(SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_ggenome_implant(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
    extern SEXP C_intervals_coord_strings(SEXP, SEXP, SEXP);
    extern SEXP C_register_filter(SEXP, SEXP, SEXP);
    extern SEXP C_get_filter_info(SEXP);
    extern SEXP C_lifetime_counters(void);
    extern SEXP C_lifetime_repair(void);
    extern SEXP C_test_leak_scope(void);
    extern SEXP C_test_file_size_limit(SEXP);
    extern SEXP C_test_address_space_limit(SEXP);
    extern SEXP C_test_readahead_stats(SEXP, SEXP);
    extern SEXP C_test_import_sort_records(SEXP);
    extern SEXP C_test_2d_whole_pair(SEXP);
    extern SEXP C_take_write_error(SEXP);
    extern SEXP C_gfile_ids(SEXP);
    extern SEXP C_gfile_is_regular(SEXP);
    extern SEXP C_gtrack_listed(SEXP, SEXP);
    extern SEXP C_gfile_nlinks(SEXP);
    extern SEXP C_gexpr_vtracks(SEXP, SEXP);
    extern SEXP C_greplace_file(SEXP, SEXP);
    extern SEXP C_gattributes_lock_path(SEXP);
    extern SEXP C_gread_file(SEXP);
    extern SEXP C_gtext_open(SEXP, SEXP);
    extern SEXP C_gtext_write(SEXP, SEXP);
    extern SEXP C_gtext_close(SEXP);
    extern SEXP C_gpublish_trylock(SEXP, SEXP);
    extern SEXP C_gpublish_unlock(SEXP, SEXP);
    extern SEXP C_check_user_interrupt();
    extern SEXP C_save_rng_state();
}

static const R_CallMethodDef CallEntries[] = {
    {"garrayextract", (DL_FUNC)&garrayextract, 7},
    {"garrays_import", (DL_FUNC)&garrays_import, 4},
    {"garrays_create", (DL_FUNC)&garrays_create, 4},
    {"gbins_quantiles", (DL_FUNC)&gbins_quantiles, 8},
    {"gbins_summary", (DL_FUNC)&gbins_summary, 7},
    {"gbintransform", (DL_FUNC)&gbintransform, 10},
    {"gchain2interv", (DL_FUNC)&gchain2interv, 5},
    {"gcheck_iterator", (DL_FUNC)&gcheck_iterator, 2},
    {"gcheck_vtrack", (DL_FUNC)&gcheck_vtrack, 2},
    {"C_gcis_decay", (DL_FUNC)&C_gcis_decay, 9},
    {"C_gcompute_strands_autocorr", (DL_FUNC)&C_gcompute_strands_autocorr, 8},
    // {"gcreate_arrays_track", (DL_FUNC)&gcreate_arrays_track, 7},
    {"gcreate_pwm_energy_multitask", (DL_FUNC)&gcreate_pwm_energy_multitask, 6},
    {"gcreate_pwm_energy", (DL_FUNC)&gcreate_pwm_energy, 6},
    {"gcreate_test_computer2d_track", (DL_FUNC)&gcreate_test_computer2d_track, 5},
    {"C_gextract", (DL_FUNC)&C_gextract, 9},
    {"gextract_multitask", (DL_FUNC)&gextract_multitask, 9},
    {"gfind_neighbors", (DL_FUNC)&gfind_neighbors, 13},
    {"gfind_tracks_n_intervals", (DL_FUNC)&gfind_tracks_n_intervals, 2},
    {"gget_tracks_attrs", (DL_FUNC)&gget_tracks_attrs, 3},
    {"gintervals_chrom_sizes", (DL_FUNC)&gintervals_chrom_sizes, 2},
    {"gintervals_import_genes", (DL_FUNC)&gintervals_import_genes, 4},
    {"gintervals_normalize", (DL_FUNC)&gintervals_normalize, 3},
    {"gintervals_quantiles", (DL_FUNC)&gintervals_quantiles, 7},
    {"gintervals_quantiles_multitask", (DL_FUNC)&gintervals_quantiles_multitask, 7},
    {"gintervals_stats", (DL_FUNC)&gintervals_stats, 2},
    {"gintervals_summary", (DL_FUNC)&gintervals_summary, 6},
    {"gintervcanonic", (DL_FUNC)&gintervcanonic, 3},
    {"gintervdiff", (DL_FUNC)&gintervdiff, 3},
    {"ginterv_intersectband", (DL_FUNC)&ginterv_intersectband, 4},
    {"gintervintersect", (DL_FUNC)&gintervintersect, 3},
    {"gintervs_liftover", (DL_FUNC)&gintervs_liftover, 12},
    {"gintervsort", (DL_FUNC)&gintervsort, 2},
    {"gintervunion", (DL_FUNC)&gintervunion, 3},
    {"giterator_intervals", (DL_FUNC)&giterator_intervals, 8},
    {"gmapply", (DL_FUNC)&gmapply, 9},
    {"gmapply_multitask", (DL_FUNC)&gmapply_multitask, 9},
    {"C_gpartition", (DL_FUNC)&C_gpartition, 8},
    {"C_gquantiles", (DL_FUNC)&C_gquantiles, 6},
    {"gquantiles_multitask", (DL_FUNC)&gquantiles_multitask, 6},
    {"grbind", (DL_FUNC)&grbind, 2},
    {"C_gsample", (DL_FUNC)&C_gsample, 6},
    {"C_gscreen", (DL_FUNC)&C_gscreen, 6},
    {"gscreen_multitask", (DL_FUNC)&gscreen_multitask, 6},
    {"C_gsegment", (DL_FUNC)&C_gsegment, 8},
    {"gseqimport", (DL_FUNC)&gseqimport, 4},
    {"gseq_multifasta_import", (DL_FUNC)&gseq_multifasta_import, 5},
    {"gseqread", (DL_FUNC)&gseqread, 2},
    {"C_gseq_onehot", (DL_FUNC)&C_gseq_onehot, 11},
    {"C_gseq_onehot_strings", (DL_FUNC)&C_gseq_onehot_strings, 4},
    {"C_gseq_mask_strings", (DL_FUNC)&C_gseq_mask_strings, 4},
    {"gseq_validate_index", (DL_FUNC)&gseq_validate_index, 2},
    {"gset_tracks_attrs", (DL_FUNC)&gset_tracks_attrs, 5},
    {"gsmooth", (DL_FUNC)&gsmooth, 8},
    {"gtrack_2d_import", (DL_FUNC)&gtrack_2d_import, 3},
    {"gtrack_bintransform", (DL_FUNC)&gtrack_bintransform, 9},
    {"gtrackconvert", (DL_FUNC)&gtrackconvert, 3},
    {"gtrack_create_meta", (DL_FUNC)&gtrack_create_meta, 2},
    {"gtrackcreate_multitask", (DL_FUNC)&gtrackcreate_multitask, 5},
    {"gtrack_create_dense", (DL_FUNC)&gtrack_create_dense, 6},
    {"gtrack_create_dense_chroms", (DL_FUNC)&gtrack_create_dense_chroms, 8},
    {"gtrack_create_sparse", (DL_FUNC)&gtrack_create_sparse, 4},
    {"gtrack_create_track2d", (DL_FUNC)&gtrack_create_track2d, 4},
    {"gtrackcreate", (DL_FUNC)&gtrackcreate, 5},
    {"gtrack_convert_to_indexed_format", (DL_FUNC)&gtrack_convert_to_indexed_format, 3},
    {"gtrack_split_indexed_to_per_chrom", (DL_FUNC)&gtrack_split_indexed_to_per_chrom, 3},
    {"gtrack_pack_per_chrom_to_indexed", (DL_FUNC)&gtrack_pack_per_chrom_to_indexed, 3},
    {"gtrack2d_convert_to_indexed", (DL_FUNC)&gtrack2d_convert_to_indexed, 3},
    {"gtrack_create_empty_indexed", (DL_FUNC)&gtrack_create_empty_indexed, 2},
    {"ginterv_convert", (DL_FUNC)&ginterv_convert, 3},
    {"ginterv2d_convert", (DL_FUNC)&ginterv2d_convert, 3},
    {"gdb_invalidate_dir_cache", (DL_FUNC)&gdb_invalidate_dir_cache, 2},
    {"gdb_clear_all_dir_caches", (DL_FUNC)&gdb_clear_all_dir_caches, 1},
    {"gdb_fsync", (DL_FUNC)&gdb_fsync, 3},
    {"gdb_copy_files", (DL_FUNC)&gdb_copy_files, 3},
    {"gtrackcor", (DL_FUNC)&gtrackcor, 5},
    {"gcor_implicit_iterator", (DL_FUNC)&gcor_implicit_iterator, 3},
    {"gcor_is_2d", (DL_FUNC)&gcor_is_2d, 3},
    {"gtrackcor_multitask", (DL_FUNC)&gtrackcor_multitask, 5},
    {"gtrackcor_spearman", (DL_FUNC)&gtrackcor_spearman, 5},
    {"gtrackcor_spearman_multitask", (DL_FUNC)&gtrackcor_spearman_multitask, 5},
    {"gtrackcor_spearman_exact", (DL_FUNC)&gtrackcor_spearman_exact, 5},
    {"gtrackcor_spearman_exact_multitask", (DL_FUNC)&gtrackcor_spearman_exact_multitask, 5},
    {"gtrackdist", (DL_FUNC)&gtrackdist, 7},
    {"gtrackdist_multitask", (DL_FUNC)&gtrackdist_multitask, 7},
    {"gtrack_import_contacts", (DL_FUNC)&gtrack_import_contacts, 7},
    {"gtrackimport_mappedseq", (DL_FUNC)&gtrackimport_mappedseq, 11},
    {"gtrackimport", (DL_FUNC)&gtrackimport, 10},
    {"gimport_check_chroms", (DL_FUNC)&gimport_check_chroms, 4},
    {"gintervals_import_bigwig", (DL_FUNC)&gintervals_import_bigwig, 3},
    {"gintervals_import_bigbed", (DL_FUNC)&gintervals_import_bigbed, 2},
    {"gtrackimportparquet", (DL_FUNC)&gtrackimportparquet, 7},
    {"gtrackimportfigwig", (DL_FUNC)&gtrackimportfigwig, 7},
    {"figwig_info", (DL_FUNC)&figwig_info, 2},
    {"gtrack_bedgraph_lines", (DL_FUNC)&gtrack_bedgraph_lines, 10},
    {"gtrack_bigwig_create", (DL_FUNC)&gtrack_bigwig_create, 4},
    {"gtrack_bigwig_append", (DL_FUNC)&gtrack_bigwig_append, 7},
    {"gtrack_bigwig_finish", (DL_FUNC)&gtrack_bigwig_finish, 3},
    {"parquet_columns", (DL_FUNC)&parquet_columns, 3},
    {"parquet_field_metadata", (DL_FUNC)&parquet_field_metadata, 4},
    {"gtrackinfo", (DL_FUNC)&gtrackinfo, 3},
    {"gprocess_cpu_count", (DL_FUNC)&gprocess_cpu_count, 2},
    {"gprocess_memory_limit", (DL_FUNC)&gprocess_memory_limit, 2},
    {"gverify_memory", (DL_FUNC)&gverify_memory, 4},
    {"gmax_rows", (DL_FUNC)&gmax_rows, 2},
    {"gtrack_prefetch", (DL_FUNC)&gtrack_prefetch, 4},
    {"gredb_write_frags", (DL_FUNC)&gredb_write_frags, 8},
    {"gredb_write_map", (DL_FUNC)&gredb_write_map, 9},
    {"C_cool_num_points", (DL_FUNC)&C_cool_num_points, 4},
    {"C_cool_read", (DL_FUNC)&C_cool_read, 9},
    {"C_cool_coarsen", (DL_FUNC)&C_cool_coarsen, 8},
    {"C_cool_chroms", (DL_FUNC)&C_cool_chroms, 5},
    {"C_cool_split", (DL_FUNC)&C_cool_split, 8},
    {"C_cool_import", (DL_FUNC)&C_cool_import, 5},
    {"gtrack_intervals_load", (DL_FUNC)&gtrack_intervals_load, 5},
    {"gchrom_files", (DL_FUNC)&gchrom_files, 3},
    {"gbigintervs_load_chrom", (DL_FUNC)&gbigintervs_load_chrom, 3},
    {"gbigintervs_load_chrom2d", (DL_FUNC)&gbigintervs_load_chrom2d, 4},
    {"gbigintervs_load_all", (DL_FUNC)&gbigintervs_load_all, 2},
    {"gbigintervs_load_all_2d", (DL_FUNC)&gbigintervs_load_all_2d, 2},
    {"gbigintervs_is_indexed", (DL_FUNC)&gbigintervs_is_indexed, 2},
    {"gbigintervs_indexed_create", (DL_FUNC)&gbigintervs_indexed_create, 3},
    {"gbigintervs_indexed_write_chrom", (DL_FUNC)&gbigintervs_indexed_write_chrom, 3},
    {"gbigintervs_indexed_finalize", (DL_FUNC)&gbigintervs_indexed_finalize, 5},
    {"gbigintervs_2d_indexed_create", (DL_FUNC)&gbigintervs_2d_indexed_create, 3},
    {"gbigintervs_2d_indexed_finalize", (DL_FUNC)&gbigintervs_2d_indexed_finalize, 5},
    {"gtrack_liftover", (DL_FUNC)&gtrack_liftover, 12},
    {"gtrack_modify", (DL_FUNC)&gtrack_modify, 6},
    {"gtracksummary", (DL_FUNC)&gtracksummary, 5},
    {"gtracksummary_multitask", (DL_FUNC)&gtracksummary_multitask, 5},
    {"C_gwilcox", (DL_FUNC)&C_gwilcox, 10},    
    {"C_revcomp", (DL_FUNC)&C_revcomp, 1},
    {"C_rev", (DL_FUNC)&C_rev, 1},
    {"C_comp", (DL_FUNC)&C_comp, 1},
    {"C_grandom_genome", (DL_FUNC)&C_grandom_genome, 5},
    {"C_gseq_pwm", (DL_FUNC)&C_gseq_pwm, 16},
    {"C_gseq_pwm_multitask", (DL_FUNC)&C_gseq_pwm_multitask, 17},
    {"C_gseq_pwm_edits", (DL_FUNC)&C_gseq_pwm_edits, 14},
    {"C_gseq_pwm_hits", (DL_FUNC)&C_gseq_pwm_hits, 9},
    {"C_gintervals_pwm_hits", (DL_FUNC)&C_gintervals_pwm_hits, 3},
    {"C_gseq_potts", (DL_FUNC)&C_gseq_potts, 4},
    {"C_gvariants_reach", (DL_FUNC)&C_gvariants_reach, 2},
    {"C_gextract_variants", (DL_FUNC)&C_gextract_variants, 7},
    {"C_gpileup", (DL_FUNC)&C_gpileup, 8},
    {"C_gen_insu_track", (DL_FUNC)&C_gen_insu_track, 9},
    {"C_gseq_edited", (DL_FUNC)&C_gseq_edited, 9},
    {"C_potts_score_codes_cmp", (DL_FUNC)&C_potts_score_codes_cmp, 2},
    {"C_split_by_range_shares", (DL_FUNC)&C_split_by_range_shares, 3},
    {"C_gseq_kmer", (DL_FUNC)&C_gseq_kmer, 9},
    {"C_gseq_shuffle", (DL_FUNC)&C_gseq_shuffle, 4},
    {"C_gsynth_train", (DL_FUNC)&C_gsynth_train, 15},
    {"C_gsynth_train_from_counts", (DL_FUNC)&C_gsynth_train_from_counts, 9},
    {"C_gsynth_sample", (DL_FUNC)&C_gsynth_sample, 15},
    {"C_gsynth_implicit_binsize", (DL_FUNC)&C_gsynth_implicit_binsize, 3},
    {"C_gsynth_replace_kmer", (DL_FUNC)&C_gsynth_replace_kmer, 7},
    {"C_gsynth_score", (DL_FUNC)&C_gsynth_score, 14},
    {"C_gseq_kmer_dist", (DL_FUNC)&C_gseq_kmer_dist, 4},
    {"C_ggenome_implant", (DL_FUNC)&C_ggenome_implant, 8},
    {"C_intervals_coord_strings", (DL_FUNC)&C_intervals_coord_strings, 3},
    {"C_register_filter", (DL_FUNC)&C_register_filter, 3},
    {"C_get_filter_info", (DL_FUNC)&C_get_filter_info, 1},
    {"C_lifetime_counters", (DL_FUNC)&C_lifetime_counters, 0},
    {"C_lifetime_repair", (DL_FUNC)&C_lifetime_repair, 0},
    {"C_test_leak_scope", (DL_FUNC)&C_test_leak_scope, 0},
    {"C_test_file_size_limit", (DL_FUNC)&C_test_file_size_limit, 1},
    {"C_test_address_space_limit", (DL_FUNC)&C_test_address_space_limit, 1},
    {"C_test_readahead_stats", (DL_FUNC)&C_test_readahead_stats, 2},
    {"C_test_import_sort_records", (DL_FUNC)&C_test_import_sort_records, 1},
    {"C_test_2d_whole_pair", (DL_FUNC)&C_test_2d_whole_pair, 1},
    {"C_take_write_error", (DL_FUNC)&C_take_write_error, 1},
    {"C_gfile_ids", (DL_FUNC)&C_gfile_ids, 1},
    {"C_gfile_is_regular", (DL_FUNC)&C_gfile_is_regular, 1},
    {"C_gtrack_listed", (DL_FUNC)&C_gtrack_listed, 2},
    {"C_gexpr_vtracks", (DL_FUNC)&C_gexpr_vtracks, 2},
    {"C_greplace_file", (DL_FUNC)&C_greplace_file, 2},
    {"C_gattributes_lock_path", (DL_FUNC)&C_gattributes_lock_path, 1},
    {"C_gread_file", (DL_FUNC)&C_gread_file, 1},
    {"C_gtext_open", (DL_FUNC)&C_gtext_open, 2},
    {"C_gtext_write", (DL_FUNC)&C_gtext_write, 2},
    {"C_gtext_close", (DL_FUNC)&C_gtext_close, 1},
    {"C_gpublish_trylock", (DL_FUNC)&C_gpublish_trylock, 2},
    {"C_gpublish_unlock", (DL_FUNC)&C_gpublish_unlock, 2},
    {"C_gfile_nlinks", (DL_FUNC)&C_gfile_nlinks, 1},
    {"C_check_user_interrupt", (DL_FUNC)&C_check_user_interrupt, 0},
    {"C_save_rng_state", (DL_FUNC)&C_save_rng_state, 0},
    {NULL, NULL, 0}
};

// R looks up the initialiser by the literal name "R_init_misha", so the definition
// must have C linkage - a C++-mangled one is never found and registration silently
// never happens.
extern "C" void attribute_visible R_init_misha(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    // R code reaches the routines of the table above, and only them, by the symbols that
    // useDynLib(misha, .registration = TRUE) defines in the namespace: .Call("gextract", ...)
    // is an error, .gcall("C_gextract", ...) looks the symbol up. CRAN's checks ask for both settings.
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
