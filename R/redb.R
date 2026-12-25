# Restriction fragments of a genome ("redb"): the text files and tracks of the lab's TG3C scripts.
# What the files hold is written by src/GenomeRedb.cpp.

# Fragments of this length or more are left out of all files and tracks
.redb_max_frag <- function() 1e7

# Chromosomes are read this many bases at a time (at least one chromosome)
.redb_batch_bases <- function() 2^28

# The text files of an enzyme (named by their header lines, NA for none) and its tracks (named by their
# descriptions), with or without the mappability ones
.redb_outputs <- function(re_seq, with_map) {
    fe <- paste0("fe", re_seq)
    header <- function(column) paste0("chrom\tstart\tend\t", column)
    files <- c(paste0(re_seq, c(".frags", ".fends", ".frags_cont", "_flen", "_gc")), paste0(fe, c("_flen", "_gc")))
    names(files) <- c(NA, "fend\tchr\tcoord", NA, header("flen"), header("gc"), NA, header("gc"))
    tracks <- paste0("redb.", c(paste0(re_seq, c("_flen", "_gc")), paste0(fe, c("_flen", "_gc"))))
    names(tracks) <- paste(re_seq, c("fragment length", "gc content", "fragment end length", "fragment end gc"))
    if (with_map) {
        map_files <- paste0(c(re_seq, fe), "_map")
        files <- c(files, stats::setNames(map_files, rep(header(sprintf("redb.%s_map", re_seq)), 2)))
        tracks <- c(tracks, stats::setNames(paste0("redb.", map_files), paste(re_seq, c("fragment mapability", "fragment end mapability"))))
    }
    list(files = files, tracks = tracks)
}

# The checked recognition sequence, in upper case
.redb_check_re_seq <- function(re_seq) {
    if (!is.character(re_seq) || length(re_seq) != 1L || is.na(re_seq)) {
        stop("`re_seq` must be a single recognition sequence, such as \"GATC\"; several enzymes at once are not supported.", call. = FALSE)
    }
    re_seq <- toupper(re_seq)
    if (!grepl("^[ACGT]{4,}$", re_seq)) {
        stop(sprintf(
            "`re_seq` must be a recognition sequence of 4 or more of the bases A, C, G and T, such as \"GATC\" (got \"%s\"); IUPAC codes, as in GANTC, and several enzymes at once are not supported.",
            re_seq
        ), call. = FALSE)
    }
    if (grevcomp(re_seq) != re_seq) {
        stop(sprintf(
            "`re_seq` must be its own reverse complement, as GATC and AAGCTT are: %s is %s on the other strand, whose sites would be missed.",
            re_seq, grevcomp(re_seq)
        ), call. = FALSE)
    }
    re_seq
}

# <groot>/seq/redb, refused when seq (or redb) is a link into another database
.redb_default_dir <- function(groot) {
    root <- normalizePath(groot)
    dir <- file.path(root, "seq", "redb")
    path <- normalizePath(if (file.exists(dir)) dir else dirname(dir), mustWork = FALSE)
    owner <- path
    while (owner != dirname(owner) && !file.exists(file.path(owner, "chrom_sizes.txt"))) owner <- dirname(owner)
    if (owner != root && owner != dirname(owner)) {
        stop(sprintf(
            "The directory for the files, %s, is in another database, %s: give a directory of your own in `redb_dir`.",
            dir, owner
        ), call. = FALSE)
    }
    dir
}

# dir.create() of a directory and its parents. Returns the topmost one it made, NULL if it was there.
.redb_make_dir <- function(dir) {
    if (dir.exists(dir)) {
        return(NULL)
    }
    top <- dir
    while (!file.exists(dirname(top))) top <- dirname(top)
    .gwith_umask(dir.create(dir, recursive = TRUE, showWarnings = FALSE))
    if (!dir.exists(dir)) {
        stop(sprintf("Failed to create the directory %s", dir), call. = FALSE)
    }
    top
}

# Removes the directories from dir up to top, which .redb_make_dir() made, that are empty
.redb_remove_dir <- function(dir, top) {
    repeat {
        if (length(list.files(dir, all.files = TRUE, no.. = TRUE)) || !suppressWarnings(file.remove(dir))) break
        if (dir == top) break
        dir <- dirname(dir)
    }
}

.redb_rename <- function(from, to) {
    if (!suppressWarnings(file.rename(from, to))) {
        stop(sprintf("Failed to rename %s to %s", from, to), call. = FALSE)
    }
}

# Adds a track that was moved into place to the session, with its attributes
.redb_register_track <- function(track, dir, description, created_by) {
    .gdb.invalidate_dir_cache(dir)
    .gdb.add_track(track)
    .gtrack.attr.set(track, "created.by", created_by, TRUE)
    .gtrack.attr.set(track, "created.date", date(), TRUE)
    .gtrack.attr.set(track, "created.user", Sys.getenv("USER"), TRUE)
    .gtrack.attr.set(track, "description", description, TRUE)
}

#' Create the restriction fragment files and tracks of a genome
#'
#' Finds the sites of a restriction enzyme in the genome of a database and
#' writes its fragments and fragment ends ("fends") as the text files and
#' tracks that \pkg{umi4cPackage}, \pkg{schic2}, the map3c pipeline and the
#' \code{fends} argument of \code{\link{gtrack.2d.import_contacts}} read. It
#' replaces \code{gtrack.create_redb_tracks} of \pkg{umi4cPackage} and its Perl
#' scripts, and needs no FASTA files, chromosome key or configuration file. The
#' files are the same, byte for byte, as those the scripts write for the same
#' chromosomes in the same order.
#'
#' @section Fragments:
#' The sites on a chromosome cut it into fragments. With \code{p} and \code{q}
#' the positions (from 0) of two consecutive sites, the fragment is \code{[p +
#' 2, q + 2)}; the first fragment of a chromosome starts at 2. The files keep
#' the conventions of the old scripts, which programs that read them expect:
#' \itemize{
#'   \item The cut is always taken 2 bases into the site, whatever the enzyme.
#'   \item The length and the GC content of a fragment are those of the bases
#'     from site to site, \code{[p, q)}.
#'   \item Ids count from 0 over the whole genome, in the order of the
#'     chromosomes in the database, and every site uses one. A fragment of 10 Mb
#'     or more (such as one that spans a centromere) is left out, and its id is
#'     not used again.
#'   \item The bases after the last site of a chromosome are not in any fragment.
#' }
#'
#' Fend ids have a meaning only together with the \code{.fends} file of the same
#' run: contacts that name fends by the ids of another file, made from another
#' chromosome order for example, must be imported with that file.
#'
#' @section Files:
#' For the enzyme GATC, tab-separated, in \code{redb_dir}:
#' \tabular{lll}{
#'   \bold{File} \tab \bold{Header} \tab \bold{Columns} \cr
#'   \code{GATC.frags} \tab no \tab fragment id, chromosome, start, end \cr
#'   \code{GATC.fends} \tab yes \tab fend, chr, coord: the fends \code{2 * id}, at the start of the
#'     fragment, and \code{2 * id + 1}, at its last base \cr
#'   \code{GATC.frags_cont} \tab no \tab as \code{GATC.frags}, and the number of A, C, G and T bases \cr
#'   \code{GATC_flen} \tab yes \tab chrom, start, end, length \cr
#'   \code{GATC_gc} \tab yes \tab chrom, start, end, GC content (three digits, rounded down) \cr
#'   \code{GATC_map} \tab yes \tab chrom, start, end, mappability \cr
#'   \code{feGATC_flen} \tab \bold{no} \tab as \code{GATC_flen}, for the first and the last base of each fragment \cr
#'   \code{feGATC_gc}, \code{feGATC_map} \tab yes \tab the same for \code{GATC_gc} and \code{GATC_map}
#' }
#' The chromosomes are written without a leading \code{chr} in \code{GATC.frags},
#' \code{GATC.fends} and \code{GATC.frags_cont}, and as the database names them
#' in the others.
#'
#' The Sparse tracks \code{redb.GATC_flen}, \code{redb.GATC_gc},
#' \code{redb.GATC_map}, \code{redb.feGATC_flen}, \code{redb.feGATC_gc} and
#' \code{redb.feGATC_map} hold the values of the files of these names.
#'
#' A fragment without a mappability value has \code{nan} in the \code{_map}
#' files and NaN in the \code{_map} tracks.
#'
#' All files and tracks are put in place together at the end: if the function
#' fails or is interrupted, the database is as it was before.
#'
#' A FASTA file as \code{groot} (see \code{\link{gdb.init}}) has no tracks
#' directory and is not written to: \code{redb_dir} is required, only the text
#' files are written, and a warning says that there are no tracks. When the
#' sequence of a chromosome is shorter than \code{chrom_sizes.txt} says, a
#' warning says so and the fragments are those of the sequence.
#'
#' @param groot Path to an existing misha database, or a FASTA file; it becomes
#'   the current database.
#' @param re_seq Recognition sequence of the enzyme, such as \code{"GATC"} (DpnII, MboI),
#'   \code{"AAGCTT"} (HindIII) or \code{"CATG"} (NlaIII): 4 or more of the bases A, C, G and
#'   T, in any case, that are their own reverse complement. IUPAC codes and
#'   several enzymes at once are not supported.
#' @param mapab_track Mappability track, or a track expression, whose value for
#'   a fragment (the average, for a track) is the mappability of the fragment; or
#'   a number to give to all fragments. With \code{NULL} the \code{_map} files
#'   and tracks are not created; \pkg{umi4cPackage} needs them.
#' @param redb_dir Directory for the text files, created if it does not exist.
#'   \code{NULL} is \code{seq/redb} in the database, which is an error when
#'   \code{seq} is a link into another database (\code{\link{gdb.create_linked}}).
#' @param overwrite If \code{TRUE}, existing files and tracks of the enzyme are
#'   replaced; otherwise they are an error. Without \code{mapab_track}, existing
#'   \code{_map} files and tracks stay as they are.
#' @return The number of fragments (invisibly).
#'
#' @seealso \code{\link{gtrack.2d.import_contacts}}, \code{\link{gdb.install_gc_track}},
#'   \code{\link{gdb.build_genome}}
#'
#' @examples
#' \dontrun{
#' gdb.install_redb("/data/mm39", "GATC", mapab_track = "mapab.umap_k50")
#' gextract("redb.GATC_flen", gintervals("chr1", 0, 1e7))
#' }
#'
#' @export
gdb.install_redb <- function(groot, re_seq, mapab_track = NULL, redb_dir = NULL, overwrite = FALSE) {
    if (missing(groot) || is.null(groot) || missing(re_seq)) {
        stop("Usage: gdb.install_redb(groot, re_seq, mapab_track = NULL, redb_dir = NULL, overwrite = FALSE)", call. = FALSE)
    }
    re_seq <- .redb_check_re_seq(re_seq)
    if (!is.null(mapab_track) && (length(mapab_track) != 1L || is.na(mapab_track) || !(is.character(mapab_track) || is.numeric(mapab_track)))) {
        stop("`mapab_track` must be a single track name, track expression or number, or NULL.", call. = FALSE)
    }
    if (!is.null(redb_dir) && (!is.character(redb_dir) || length(redb_dir) != 1L || is.na(redb_dir) || !nzchar(redb_dir))) {
        stop("`redb_dir` must be a single directory, or NULL.", call. = FALSE)
    }
    fasta <- if (file.exists(groot)) .gdb.fasta_of(groot)
    if (!is.null(fasta) && is.null(redb_dir)) {
        stop(sprintf(
            "The genome is the FASTA %s, which has no directory to write to: give the directory for the text files in `redb_dir` (no tracks are made).",
            fasta
        ), call. = FALSE)
    }
    gdb.init(groot)
    groot <- get("GROOT", envir = .misha)
    if (is.null(redb_dir)) {
        redb_dir <- .redb_default_dir(groot)
    } else {
        redb_dir <- normalizePath(redb_dir, mustWork = FALSE)
        if (!startsWith(redb_dir, "/")) redb_dir <- file.path(getwd(), redb_dir)
    }

    with_map <- !is.null(mapab_track)
    out <- .redb_outputs(re_seq, with_map)
    files <- unname(out$files)
    # a FASTA genome has no tracks directory
    tracks <- if (is.null(fasta)) unname(out$tracks) else character(0)
    track_dirs <- if (length(tracks)) .track_dir(tracks, groot) else character(0)
    track_parent <- unique(dirname(track_dirs))

    old_files <- files[file.exists(file.path(redb_dir, files))]
    old_tracks <- tracks[file.exists(track_dirs)]
    if (!overwrite && length(c(old_files, old_tracks))) {
        stop(sprintf(
            "The files and tracks of %s would replace existing ones (%s); overwrite = TRUE replaces them",
            re_seq,
            paste(c(
                if (length(old_files)) sprintf("%s in %s", paste(old_files, collapse = ", "), redb_dir),
                if (length(old_tracks)) paste("tracks", paste(old_tracks, collapse = ", "))
            ), collapse = "; ")
        ), call. = FALSE)
    }

    done <- FALSE
    # what to undo, last first, if the function does not reach its end
    undo <- list()
    add_undo <- function(f) undo[[length(undo) + 1L]] <<- f
    on.exit(if (!done) for (f in rev(undo)) try(f()), add = TRUE)

    for (dir in c(redb_dir, track_parent)) {
        made <- .redb_make_dir(dir)
        if (!is.null(made)) {
            add_undo(local({
                dir <- dir
                made <- made
                function() .redb_remove_dir(dir, made)
            }))
        }
        try(.gdb.trash_sweep_old(dir), silent = TRUE)
    }
    for (track in setdiff(tracks, old_tracks)) .gconfirmtrackcreate(track)

    # Staged in hidden directories beside the final places
    stage_dir <- file.path(redb_dir, .gdb.staging_name(re_seq))
    stage_tracks <- file.path(dirname(track_dirs), vapply(basename(track_dirs), .gdb.staging_name, "", USE.NAMES = FALSE))
    remove_staged <- function() unlink(c(stage_dir, stage_tracks), recursive = TRUE)
    add_undo(remove_staged)
    .gwith_umask({
        for (dir in c(stage_dir, stage_tracks)) {
            if (!dir.create(dir)) stop(sprintf("Failed to create the directory %s", dir), call. = FALSE)
        }
        for (i in seq_along(files)) {
            header <- names(out$files)[i]
            cat(if (!is.na(header)) c(header, "\n"), file = file.path(stage_dir, files[i]), sep = "")
        }
    })

    chroms <- gintervals.all()
    chrom_names <- as.character(chroms$chrom)
    # consecutive chromosomes that are read together
    batch <- cumsum(as.numeric(chroms$end)) %/% .redb_batch_bases()
    is_map <- grepl("_map$", tracks)
    fid <- 0
    total <- 0
    for (batch_chroms in split(chrom_names, batch)) {
        res <- .gcall("gredb_write_frags", re_seq, batch_chroms, stage_dir, stage_tracks[!is_map], fid, .redb_max_frag(), with_map, .misha_env())
        fid <- res[[1]]
        total <- total + res[[2]]
        if (with_map) {
            vals <- numeric(0)
            if (res[[2]] > 0) {
                frags <- data.frame(chrom = factor(batch_chroms[res[[3]]], levels = chrom_names), start = res[[4]], end = res[[5]])
                vals <- as.numeric(gextract(as.character(mapab_track), frags, iterator = frags, colnames = "map")$map)
            }
            .gcall("gredb_write_map", re_seq, batch_chroms, stage_dir, stage_tracks[is_map], res[[3]], res[[4]], res[[5]], vals, .misha_env())
        }
    }
    if (total == 0) {
        stop(sprintf("The genome of %s has no fragments between sites of %s", groot, re_seq), call. = FALSE)
    }
    if (.gdb.is_indexed()) {
        for (dir in stage_tracks) .gtrack.pack_per_chrom_to_indexed(dir, chrom_names, "sparse")
    }
    for (dir in c(stage_dir, stage_tracks)) .gdb.fsync(dir, recursive = TRUE)

    # Everything is written: move the old files and tracks aside and the new ones into place
    created_by <- sprintf("gdb.install_redb(groot, \"%s\"%s)", re_seq, if (with_map) sprintf(", mapab_track = %s", deparse(mapab_track)) else "")
    suspendInterrupts({
        old_paths <- c(file.path(redb_dir, old_files), track_dirs[tracks %in% old_tracks])
        aside <- file.path(dirname(old_paths), vapply(basename(old_paths), .gdb.staging_name, ""))
        new_paths <- c(file.path(redb_dir, files), track_dirs)
        staged <- c(file.path(stage_dir, files), stage_tracks)
        add_undo(function() {
            for (i in seq_along(tracks)) {
                .gdb.invalidate_dir_cache(track_dirs[i])
                if (tracks[i] %in% old_tracks) .gdb.add_track(tracks[i]) else .gdb.rm_track(tracks[i], trackdir = track_dirs[i], db = groot)
            }
        })
        move <- function(from, to) {
            if (file.exists(to)) stop(sprintf("%s was created meanwhile", to), call. = FALSE)
            .redb_rename(from, to)
            add_undo(function() .redb_rename(to, from))
        }
        for (i in seq_along(old_paths)) move(old_paths[i], aside[i])
        for (i in seq_along(new_paths)) move(staged[i], new_paths[i])
        for (dir in c(redb_dir, track_parent)) .gdb.fsync(dir)
        for (i in seq_along(tracks)) .redb_register_track(tracks[i], track_dirs[i], names(out$tracks)[i], created_by)
        done <- TRUE
    })
    remove_staged()
    unlink(aside, recursive = TRUE)
    if (!is.null(fasta)) {
        warning(sprintf(
            "The genome is the FASTA %s, which has no tracks directory: the files are in %s and no redb tracks were created",
            fasta, redb_dir
        ), call. = FALSE)
    }
    invisible(total)
}
