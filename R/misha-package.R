#' Toolkit for analysis of genomic data
#'
#' 'misha' package is intended to help users to efficiently analyze genomic
#' data achieved from various experiments.
#'
#' For a complete list of help resources, use \code{library(help = "misha")}.
#'
#' The following options are available for the package. Use 'options' function
#' to alter the value of the options.
#'
#' \tabular{lll}{ NAME \tab DEFAULT \tab DESCRIPTION \cr gmax.data.size \tab
#' AUTO \tab Maximal number of records (rows of a result, values, bases) \cr \tab \tab
#' a call holds in memory: gextract, gscreen and the like fail above it, \cr \tab \tab
#' and gquantiles samples. A count, not a size in bytes. \cr \tab \tab
#' Auto-configured from system RAM and cores to the number \cr \tab \tab
#' min(RAM in bytes * 0.7 / (70\% of the cores), 1e10); under a memory \cr \tab \tab
#' limit of the session's cgroup (a batch job, a container) at most \cr \tab \tab
#' limit * 0.7 / (the processes of a call). \cr \tab \tab
#' Inf or unset means no limit; NA or a negative value is an error; \cr \tab \tab
#' a value below 1 counts as 1. \cr gbig.intervals.size
#' \tab 1000000 \tab Threshold for converting interval sets to disk-based \cr \tab \tab
#' "big" format. When interval count exceeds this, intervals \cr \tab \tab
#' are stored per-chromosome instead of all in memory. \cr \tab \tab
#' Note: Independent of gmax.data.size (different purposes). \cr gmax.mem.usage
#' \tab AUTO \tab Auto-configured to max(10000000, 80\% of RAM in KB), or to 80\% \cr \tab \tab
#' of the memory limit of the session's cgroup. \cr \tab \tab
#' Maximal memory consumption of all child \cr \tab \tab
#' processes in KB before the limiting algorithm is invoked. \cr \tab \tab
#' 0 runs the child processes one at a time; Inf means no limit; \cr \tab \tab
#' NA or a negative value is an error. When gmax.data.size sets no \cr \tab \tab
#' limit, it also bounds the shared memory for the results of \cr \tab \tab
#' child processes (half the RAM or the memory limit at most) and gquantiles' samples. \cr \tab \tab
#' Under a memory limit of the session's cgroup it is also what the session and \cr \tab \tab
#' the call may hold together: a call whose result needs more is an error \cr \tab \tab
#' (gquantiles samples). Inf switches this check off. \cr
#' gmax.processes \tab AUTO \tab Auto-configured to 70\% of the CPU cores, or to all the \cr \tab \tab
#' cores the R session may use (its affinity mask and cgroup limit) \cr \tab \tab
#' when they are fewer than the machine's; at most 32. \cr \tab
#' \tab Maximal number of processes for multitasking. Each is a fork of \cr
#' \tab \tab the R session; from a session holding 20 GB in 4 KB pages \cr
#' \tab \tab a fork took 0.7 s (see the user manual). \cr gmax.processes2core
#' \tab 2 \tab Maximal number of processes per CPU core for multitasking \cr
#' gseq.extract.probe.usec \tab 100 \tab gseq.extract times its first reads \cr
#' \tab \tab and distributes across processes when the measured cost per \cr
#' \tab \tab interval reaches this many microseconds. 0 always distributes, \cr
#' \tab \tab a large value never does. \cr
#' gmin.scope4process \tab 10000 \tab Minimal scope range (for 2D: surface)
#' assigned to a process \cr \tab \tab in multitasking mode. \cr gbuf.size \tab
#' 1000 \tab Size of track expression values buffer. \cr
#' gmultitask.max.records.factor \tab 64 \tab Multiplier to inflate multitask
#' \cr \tab \tab max_records estimates to avoid under-allocation. \cr
#' gtrack.chunk.size \tab
#' 100000 \tab Chunk size in bytes of a 2D track. If '0' chunk size \cr \tab \tab
#' is unlimited. \cr gtrack.num.chunks \tab 1000 \tab Maximal number of
#' chunks of each open 2D track \cr \tab \tab simultaneously stored in memory. If '0'
#' the number of \cr \tab \tab chunks is unlimited. \cr gmultitasking \tab
#' TRUE \tab Enable/disable automatic parallelization. Some functions \cr \tab
#' \tab may choose single-threaded mode for very small workloads. \cr
#' gpermissions.umask \tab "0007" \tab umask applied around misha's own writes \cr
#' \tab \tab into a database: 660 files, 770 directories - group-writable, \cr
#' \tab \tab no world access - matching what the C++ layer enforces. Set to \cr
#' \tab \tab "0002" for the world-readable 664/775 that misha produced before \cr
#' \tab \tab 5.11.21, or to NULL to leave the process umask untouched. The \cr
#' \tab \tab umask is restored as soon as the write returns. \cr }
#'
#' More information about the options can be found in 'User manual' of the
#' package.
#'
#'
#' @name misha-package
#' @importFrom utils read.csv head read.table write.table file_test
#' @importFrom stats qnorm setNames
#' @importFrom tools pskill SIGKILL
#' @useDynLib misha garrays_import gbins_quantiles gbins_summary gbintransform gchain2interv gcheck_iterator gcheck_vtrack C_gcis_decay C_gcompute_strands_autocorr gcreate_pwm_energy_multitask gcreate_pwm_energy gcreate_test_computer2d_track C_gextract gextract_multitask gfind_neighbors gfind_neighbors gfind_tracks_n_intervals gget_tracks_attrs gintervals_chrom_sizes gintervals_import_genes gintervals_quantiles gintervals_quantiles_multitask gintervals_stats gintervals_stats gintervals_summary gintervcanonic gintervdiff ginterv_intersectband gintervintersect gintervs_liftover gintervsort gintervunion giterator_intervals gmapply gmapply gmapply_multitask C_gpartition C_gquantiles gquantiles_multitask grbind C_gsample C_gscreen gscreen_multitask C_gsegment gseqimport gseqread C_gseq_potts C_gvariants_reach C_gextract_variants C_potts_score_codes_cmp gset_tracks_attrs gsmooth gtrack_2d_import gtrack_bintransform gtrackconvert gtrack_create_meta gtrackcreate_multitask gtrack_create_sparse gtrack_create_track2d gtrackcreate gtrackcor gtrackcor_multitask gtrackdist gtrackdist_multitask gtrack_import_contacts gtrackimport_mappedseq gprocess_cpu_count gprocess_memory_limit gverify_memory gmax_rows gtrackimportwig gtrackinfo gtrack_intervals_load gtrack_liftover gtrack_modify gtracksummary gtracksummary_multitask C_gwilcox
#' @aliases misha-package misha
#' @keywords package
"_PACKAGE"
