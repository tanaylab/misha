# Big intervals set handling

.gintervals.is_bigset <- function(intervals.set, err_if_non_exist = TRUE) {
    if (is.character(intervals.set) && length(intervals.set) == 1) {
        if (.gtrack_listed(intervals.set)) {
            intervfname <- .track_dir(intervals.set)
        } else {
            intervfname <- .intervals_dir(intervals.set)
        }
        if (file.exists(intervfname)) {
            # (extra_cols = FALSE: the names of the owner and the group of the file are not looked up,
            # which on a machine that takes its users from the network is a request to a server)
            if (file.info(intervfname, extra_cols = FALSE)$isdir) {
                return(TRUE)
            }
        } else if (err_if_non_exist) {
            stop(.with_unlisted_hint(sprintf("Intervals set %s does not exist", intervals.set), intervals.set), call. = FALSE)
        }
    }
    FALSE
}

# Check if a bigset is in indexed format (has intervals.idx or intervals2d.idx)
# AND has no per-chromosome update files (which would override indexed data)
.gintervals.is_indexed_bigset <- function(intervals.set) {
    if (!is.character(intervals.set) || length(intervals.set) != 1) {
        return(FALSE)
    }

    # First check if indexed files exist
    if (!.gcall("gbigintervs_is_indexed", intervals.set, .misha_env())) {
        return(FALSE)
    }

    # Check if there are per-chromosome files (from updates) that override the indexed data
    # If per-chromosome files exist, we can't use the fast indexed path
    files <- list.files(.intervals_dir(intervals.set))
    # Filter out index files and .meta
    chrom_files <- files[!files %in% c("intervals.idx", "intervals.dat", "intervals2d.idx", "intervals2d.dat", ".meta")]
    if (length(chrom_files) > 0) {
        # Per-chromosome update files exist - can't use fast indexed path
        return(FALSE)
    }

    TRUE
}

.gintervals.needs_bigset <- function(intervals = NULL, size = NULL) {
    if (!is.null(intervals)) {
        chromsizes <- gintervals.chrom_sizes(intervals)
        nrow(chromsizes) && sum(chromsizes$size) > min(.gmax_data_size(), .ggetOption("gbig.intervals.size"))
    } else {
        size > min(.gmax_data_size(), .ggetOption("gbig.intervals.size"))
    }
}

.gintervals.loadable <- function(intervals = NULL, size = NULL, chrom = NULL, chrom1 = NULL, chrom2 = NULL) {
    if (!is.null(intervals)) {
        chromsizes <- gintervals.chrom_sizes(intervals)
        if (nrow(chromsizes)) {
            if (!is.null(chrom)) {
                chromsizes <- chromsizes[as.character(chromsizes$chrom) == as.character(chrom), ]
            }
            if (!is.null(chrom1)) {
                chromsizes <- chromsizes[as.character(chromsizes$chrom1) == as.character(chrom1), ]
            }
            if (!is.null(chrom2)) {
                chromsizes <- chromsizes[as.character(chromsizes$chrom2) == as.character(chrom2), ]
            }
        }
        !nrow(chromsizes) || sum(chromsizes$size) <= .gmax_data_size()
    } else {
        size <= .gmax_data_size()
    }
}

.gintervals.big.is1d <- function(intervals.set) {
    "chrom" %in% colnames(.gintervals.big.meta(intervals.set)$stats)
}

.gintervals.big.is2d <- function(intervals.set) {
    "chrom1" %in% colnames(.gintervals.big.meta(intervals.set)$stats)
}

# Puts the big set that .gintervals.big2small() or .gintervals.small2big() moved aside back at path. When that
# fails too the set stays where it is, and the error says where.
.gintervals.put_back <- function(intervals.set, aside, path) {
    unlink(path, recursive = TRUE)
    if (!.gtrack.writer.rename(aside, path)) {
        stop(sprintf("Failed to put intervals set %s back in place: it is kept at %s", intervals.set, aside), call. = FALSE)
    }
}

.gintervals.big2small <- function(intervals.set) {
    # The new file is written in full next to the set, which is moved aside, replaced and only then removed. Any
    # failure on the way leaves the big set in place.
    path <- gsub(".", "/", intervals.set, fixed = TRUE)
    path <- paste(get("GWD", envir = .misha), path, sep = "/")
    path <- paste(path, ".interv", sep = "")

    intervals <- .gintervals.load(intervals.set)
    # the attributes, kept inside a big set's directory and next to a small set's file (.gintervals.attr_path)
    attrs <- .gintervals.attr_read(file.path(path, ".iattr"))
    attr_file <- sub("\\.interv$", ".iattr", path)
    # in the parent directory of the set: a rename does not cross file systems
    tmpfilename <- tempfile(".", dirname(path))
    staged <- tempfile(".", dirname(path))
    moved <- FALSE
    # Whatever lives at `path` now (a flat file on success, the
    # restored big set on failure) is not what a cached per-set
    # index describes. Drop it. Invalidate both the GWD-derived
    # path used above and the canonical, dataset-aware key that
    # the C++ readers build.
    on.exit(.gdb.invalidate_dir_cache(unique(c(path, .intervals_dir(intervals.set)))))
    success <- FALSE
    tryCatch(
        {
            .gintervals.save_file(staged, intervals)
            .gintervals.attr_write(attr_file, attrs)
            moved <- .gtrack.writer.rename(path, tmpfilename)
            if (!moved || !.gtrack.writer.rename(staged, path)) {
                stop(sprintf("Failed to replace intervals set %s: cannot rename files in %s", intervals.set, dirname(path)), call. = FALSE)
            }
            success <- TRUE
        },
        finally = {
            if (success) {
                unlink(tmpfilename, recursive = TRUE)
            } else {
                unlink(c(staged, attr_file))
                if (moved) {
                    .gintervals.put_back(intervals.set, tmpfilename, path)
                }
            }
        }
    )
}

.gintervals.small2big <- function(intervals.set, intervals = NULL) {
    # The set, if it exists, is moved aside and removed only once the big one is in place. Any failure on the way
    # puts it back.
    if (is.null(intervals)) {
        intervals <- .gintervals.load(intervals.set)
    }

    path <- gsub(".", "/", intervals.set, fixed = TRUE)
    path <- paste(get("GWD", envir = .misha), path, sep = "/")
    path <- paste(path, ".interv", sep = "")

    # the attributes, next to a small set's file and inside a big set's directory (.gintervals.attr_path)
    attr_file <- sub("\\.interv$", ".iattr", path)
    attrs <- .gintervals.attr_read(attr_file)
    # in the parent directory of the set: a rename does not cross file systems
    tmpfilename <- tempfile(".", dirname(path))
    replaced <- file.exists(path)
    if (replaced && !.gtrack.writer.rename(path, tmpfilename)) {
        stop(sprintf("Failed to replace intervals set %s: cannot rename files in %s", intervals.set, dirname(path)), call. = FALSE)
    }
    gintervs <- get("GINTERVS", envir = .misha)
    assign("GINTERVS", gintervs[gintervs != intervals.set], envir = .misha)
    # A freshly written big set (indexed or per-chromosome) now sits
    # at `path`; any index cached from a previous incarnation of this
    # set describes different offsets. Drop it.
    on.exit(.gdb.invalidate_dir_cache(unique(c(path, .intervals_dir(intervals.set)))))
    success <- FALSE
    tryCatch(
        {
            .gcall_noninteractive(gintervals.save, intervals.set, intervals)
            if (dir.exists(path)) {
                .gintervals.attr_write(file.path(path, ".iattr"), attrs)
                unlink(attr_file)
            }
            success <- TRUE
        },
        finally = {
            if (success) {
                unlink(tmpfilename, recursive = TRUE)
            } else {
                assign("GINTERVS", gintervs, envir = .misha)
                if (replaced) {
                    .gintervals.put_back(intervals.set, tmpfilename, path)
                } else {
                    unlink(path, recursive = TRUE)
                }
            }
        }
    )
}

.gintervals.big.meta <- function(intervals.set) {
    metafname <- ""
    if (.gtrack_listed(intervals.set)) {
        metafname <- file.path(.track_dir(intervals.set), ".meta")
        if (!file.exists(metafname)) {
            .gcall("gtrack_create_meta", intervals.set, .misha_env())
        }
    } else {
        metafname <- file.path(.intervals_dir(intervals.set), ".meta")
    }
    f <- file(metafname, "rb")
    res <- unserialize(f)
    close(f)
    res
}

# The files of the given chromosomes (pairs) of a big intervals set, as the readers find them
# (.gchrom_files), NA where there is none (e.g. in an indexed set). NA for a track used as a set.
.gintervals.big.chrom_files <- function(intervals.set, chrom = NULL, chrom1 = NULL, chrom2 = NULL) {
    if (.gtrack_listed(intervals.set)) {
        return(rep(NA_character_, length(c(chrom, chrom1))))
    }
    dir <- .intervals_dir(intervals.set)
    # The canonically named files win: a load of chromosomes (pairs) that all have one does not list the
    # directory, which loops over the chromosomes of a set would otherwise list once per chromosome
    canonical <- if (!is.null(chrom)) as.character(chrom) else paste(chrom1, chrom2, sep = "-")
    if (length(canonical) && all(file_test("-f", file.path(dir, canonical)))) {
        return(canonical)
    }
    # without it, next to the set's index only the canonical file would count (GenomeTrack::ChromFiles)
    if (length(canonical) == 1 && !file.exists(file.path(dir, canonical)) &&
        file.exists(file.path(dir, if (is.null(chrom)) "intervals2d.idx" else "intervals.idx"))) {
        return(NA_character_)
    }
    files <- .gchrom_files(dir, is.null(chrom))
    files <- files[files$used, ]
    if (!is.null(chrom)) {
        files$file[match(as.character(chrom), files$chrom)]
    } else {
        files$file[match(paste(chrom1, chrom2), paste(files$chrom1, files$chrom2))]
    }
}

# replace: as in .gintervals.save_file
.gintervals.big.save_meta <- function(path, stats, zeroline, replace = FALSE) {
    meta <- list(stats = stats, zeroline = zeroline)
    filename <- sprintf("%s/.meta", path)
    if (replace) {
        .greplace_file(filename, serialize(meta, NULL))
    } else {
        .gwith_umask(.gserialize_file(meta, filename))
    }
}

.gintervals.big.save <- function(path, intervs, chrom = NULL, chrom1 = NULL, chrom2 = NULL, replace = FALSE) {
    if (!is.null(chrom)) {
        filename <- sprintf("%s/%s", path, chrom)
    } else {
        filename <- sprintf("%s/%s-%s", path, chrom1, chrom2)
    }

    if (is.null(intervs) || nrow(intervs) == 0) {
        unlink(filename, recursive = TRUE)
        if (file.exists(filename)) {
            stop(sprintf("Failed to remove %s", filename), call. = FALSE)
        }
    } else {
        if (!is.null(chrom)) {
            intervs <- intervs[as.character(intervs$chrom) == as.character(chrom), ]
        } else {
            intervs <- intervs[as.character(intervs$chrom1) == as.character(chrom1) & as.character(intervs$chrom2) == as.character(chrom2), ]
        }
        .gintervals.save_file(filename, intervs, replace)
    }
}
