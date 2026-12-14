# Interval set management (ls, load, save, rm, update)

#' Returns a list of named intervals sets
#'
#' Returns a list of named intervals sets in Genomic Database.
#'
#' This function returns a list of named intervals sets that match the pattern
#' (see 'grep'). If called without any arguments all named intervals sets are
#' returned.
#'
#' When multiple databases are connected, the 'db' parameter can be used to
#' filter intervals to only those from a specific database.
#'
#' @param pattern,ignore.case,perl,fixed,useBytes see 'grep'
#' @param db optional database path to filter intervals. If specified, only
#' interval sets from that database are returned.
#' @return An array that contains the names of intervals sets.
#' @seealso \code{\link{grep}}, \code{\link{gintervals.exists}},
#' \code{\link{gintervals.load}}, \code{\link{gintervals.save}},
#' \code{\link{gintervals.rm}}, \code{\link{gintervals}},
#' \code{\link{gintervals.2d}}, \code{\link{gintervals.dataset}}
#' @keywords ~intervals ~ls
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.ls()
#' gintervals.ls(pattern = "annot*")
#'
#' @export gintervals.ls
gintervals.ls <- function(pattern = "", db = NULL, ignore.case = FALSE, perl = FALSE, fixed = FALSE, useBytes = FALSE) {
    .gcheckroot()

    intervals <- get("GINTERVS", envir = .misha)

    # Filter by database if specified
    if (!is.null(db)) {
        db <- normalizePath(db, mustWork = FALSE)
        intervals_db <- get("GINTERVALS_DATASET", envir = .misha)
        if (is.null(intervals_db) || length(intervals) == 0) {
            if (!identical(db, get("GROOT", envir = .misha))) {
                return(character(0))
            }
        }
        db_by_intervals <- intervals_db[intervals]
        intervals <- intervals[!is.na(db_by_intervals) & db_by_intervals == db]
        if (length(intervals) == 0) {
            return(character(0))
        }
    }

    grep(pattern, intervals, value = TRUE, ignore.case = ignore.case, perl = perl, fixed = fixed, useBytes = useBytes)
}

#' Returns the database/dataset path for interval sets
#'
#' Returns the path of the database or dataset containing an interval set.
#'
#' When datasets are loaded, interval sets can come from either the working database
#' or from loaded datasets. This function returns the source path for each interval set.
#'
#' @param intervals interval set name or a vector of interval set names
#' @return A character vector containing the database paths for each interval set.
#' Returns NA for interval sets that don't exist in any connected database.
#' @seealso \code{\link{gintervals.dbs}}, \code{\link{gintervals.exists}},
#' \code{\link{gintervals.ls}}, \code{\link{gdataset.ls}}
#' @keywords ~intervals ~path ~database
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.dataset("annotations1")
#'
#' @export gintervals.dataset
gintervals.dataset <- function(intervals = NULL) {
    if (is.null(substitute(intervals))) {
        stop("Usage: gintervals.dataset(intervals)", call. = FALSE)
    }
    .gcheckroot()

    intervalsstr <- do.call(.gexpr2str, list(substitute(intervals)), envir = parent.frame())
    if (length(intervalsstr) == 0) {
        return(character(0))
    }

    intervals_db <- get("GINTERVALS_DATASET", envir = .misha)
    if (is.null(intervals_db) || length(intervals_db) == 0) {
        intervals_all <- get("GINTERVS", envir = .misha)
        groot <- get("GROOT", envir = .misha)
        return(ifelse(intervalsstr %in% intervals_all, groot, NA_character_))
    }

    unname(intervals_db[intervalsstr])
}

#' Returns all database paths containing an interval set
#'
#' Returns all database paths that contain a version of an interval set.
#'
#' When datasets are loaded, an interval set may exist in multiple locations.
#' This function computes on-demand and returns all such paths.
#'
#' @param intervals interval set name
#' @param dataframe return a data frame with columns \code{intervals} and \code{db}
#' @return A named character vector of database paths. If \code{dataframe} is TRUE,
#' returns a data frame with columns \code{intervals} and \code{db}.
#' @seealso \code{\link{gintervals.dataset}}, \code{\link{gintervals.ls}},
#' \code{\link{gdataset.ls}}
#' @keywords ~intervals ~path ~database
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gintervals.dbs("annotations1")
#'
#' @export gintervals.dbs
gintervals.dbs <- function(intervals = NULL, dataframe = FALSE) {
    if (is.null(substitute(intervals))) {
        stop("Usage: gintervals.dbs(intervals)", call. = FALSE)
    }
    .gcheckroot()

    intervalsstr <- do.call(.gexpr2str, list(substitute(intervals)), envir = parent.frame())
    .gdb.resource_dbs_impl(intervalsstr, ".interv", "intervals", dataframe, gintervals.dbs)
}


#' Combines several sets of intervals
#'
#' Combines several sets of intervals into one set.
#'
#' This function combines several intervals sets into one set. It works in a
#' similar manner as 'rbind' yet it is faster. Also it supports intervals sets
#' that are stored in files including the big intervals sets.
#'
#' If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
#' set. If the format of the output intervals is set to be "big" (determined
#' implicitly based on the result size and options), the order of the resulted
#' intervals is altered as they are sorted by chromosome (or chromosomes pair -
#' for 2D).
#'
#' @param ... intervals sets to combine
#' @param intervals intervals set
#' @param intervals.set.out intervals set name where the function result is
#' optionally outputted
#' @return If 'intervals.set.out' is 'NULL' a data frame combining intervals
#' sets.
#' @seealso \code{\link{gintervals}}, \code{\link{gintervals.2d}},
#' \code{\link{gintervals.canonic}}
#' @keywords ~rbind
#' @examples
#' \dontshow{
#' options(gmultitasking = FALSE)
#' }
#'
#' gdb.init_examples()
#'
#' intervs1 <- gextract("sparse_track", gintervals(c(1, 2), 1000, 4000))
#' intervs2 <- gextract("sparse_track", gintervals(c(2, "X"), 2000, 5000))
#' gintervals.save("testintervs", intervs2)
#' gintervals.rbind(intervs1, "testintervs")
#' gintervals.rm("testintervs", force = TRUE)
#'
#' @export gintervals.rbind
gintervals.rbind <- function(..., intervals.set.out = NULL) {
    intervals <- list(...)
    if (!length(intervals)) {
        stop("Usage: gintervals.rbind([intervals]+, intervals.set.out = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    res <- NULL
    res_nrows <- 0L
    if (any(unlist(lapply(intervals, function(intervals) {
        .gintervals.is_bigset(intervals)
    }))) || !is.null(intervals.set.out)) {
        if (is.null(intervals.set.out)) {
            FUN <- function(intervals, intervals.set.out, envir) {
                for (chrom_res in intervals) {
                    envir$res[[length(envir$res) + 1L]] <- chrom_res
                    if (!is.null(chrom_res)) {
                        envir$res_nrows <- envir$res_nrows + nrow(chrom_res)
                    }
                }
                .gverify_max_data_size(envir$res_nrows, arguments = "intervals.set.out")
                intervals[[1]]
            }

            # preserve the order of intervals inside the answer
            lapply(intervals, f <- function(intervals) {
                .gintervals.apply(gintervals.chrom_sizes(intervals), intervals, NULL, FUN, NULL, parent.frame(2))
            })
            if (!is.null(res)) {
                res <- do.call(.grbind, res)
            } # much faster than calling rbind incrementally in FUN
        } else {
            FUN <- function(intervals, intervals.set.out, envir) {
                intervals <- do.call(.grbind, intervals)
                intervals
            }

            # use for .gintervals.apply chromosomes from all intervals
            chroms <- NULL
            chroms <- lapply(intervals, gintervals.chrom_sizes)
            chroms <- do.call(rbind, chroms)
            if (.gintervals.is1d(intervals[[1]])) {
                chroms <- factor(chroms$chrom, levels(chroms$chrom))
                chroms <- unique(chroms)
                chroms <- sort(chroms)
                chroms <- data.frame(chrom = chroms)
            } else {
                chroms <- data.frame(chrom1 = chroms$chrom1, chrom2 = chroms$chrom2)
                chroms <- unique(chroms)
                chroms <- chroms[with(chroms, order(chrom1, chrom2)), ]
            }

            .gintervals.apply(chroms, intervals, intervals.set.out, FUN, intervals.set.out, environment())
        }
    } else {
        intervals <- lapply(intervals, .gintervals.load_ext)
        res <- do.call(.grbind, intervals) # much faster than calling rbind incrementally in FUN
    }

    if (is.null(intervals.set.out)) {
        if (!is.null(res) && nrow(res)) {
            res
        } else {
            NULL
        }
    } else {
        retv <- 0
    } # suppress return value
}


#' Deletes a named intervals set
#'
#' Deletes a named intervals set.
#'
#' This function deletes a named intervals set from the Genomic Database. By
#' default 'gintervals.rm' requires the user to interactively confirm the
#' deletion. Set 'force' to 'TRUE' to suppress the user prompt.
#'
#' @param intervals.set name of an intervals set
#' @param force if 'TRUE', suppresses user confirmation of a named intervals set
#' removal
#' @param db optional database path. When multiple databases are connected,
#' this specifies which database to delete the intervals set from. If NULL (the
#' default), the intervals set is deleted from the working database (GROOT).
#' @return None.
#' @seealso \code{\link{gintervals.save}}, \code{\link{gintervals.exists}},
#' \code{\link{gintervals.ls}}, \code{\link{gintervals}},
#' \code{\link{gintervals.2d}}, \code{\link{gtrack.rm}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gintervals(c(1, 2))
#' gintervals.save("testintervs", intervs)
#' gintervals.ls()
#' gintervals.rm("testintervs", force = TRUE)
#' gintervals.ls()
#'
#' @export gintervals.rm
gintervals.rm <- function(intervals.set = NULL, force = FALSE, db = NULL) {
    if (is.null(substitute(intervals.set))) {
        stop("Usage: gintervals.rm(intervals.set, force = FALSE, db = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals.set <- do.call(.gexpr2str, list(substitute(intervals.set)), envir = parent.frame())

    # Determine the file path based on db parameter
    if (!is.null(db)) {
        db <- normalizePath(db, mustWork = FALSE)
        groot <- get("GROOT", envir = .misha)
        gdatasets <- get("GDATASETS", envir = .misha)
        if (is.null(gdatasets)) gdatasets <- character(0)
        groots <- c(groot, gdatasets)
        if (!(db %in% groots)) {
            stop(sprintf("Database %s is not connected", db), call. = FALSE)
        }
        fname <- .intervals_dir(intervals.set, db)
    } else {
        fname <- sprintf("%s.interv", paste(get("GWD", envir = .misha), gsub("\\.", "/", intervals.set), sep = "/"))
    }

    # check whether intervals.set appears among GINTERVS
    if (!(intervals.set %in% get("GINTERVS", envir = .misha))) {
        if (force) {
            existed <- file.exists(fname)
            trashed <- .gdb.trash(fname)
            if (existed && !trashed) {
                message(sprintf("Failed to delete intervals set %s", intervals.set))
                return(invisible())
            }
            # a FASTA genome has no interval sets and a private root that is not written
            if (!existed && .gdb.is_fasta_root(if (is.null(db)) get("GROOT", envir = .misha) else db)) {
                return(invisible())
            }
            # Also remove companion .iattr file for small interval sets
            iattr_path <- sub("\\.interv$", ".iattr", fname)
            if (file.exists(iattr_path)) unlink(iattr_path)
            .gdb.rm_intervals.set(intervals.set, db = db)
            return(invisible())
        }
        stop(sprintf("Intervals set %s does not exist", intervals.set), call. = FALSE)
    }

    if (!is.null(db) && !file.exists(fname)) {
        if (force) {
            return(invisible())
        }
        stop(sprintf("Intervals set %s does not exist in database %s", intervals.set, db), call. = FALSE)
    }

    answer <- "N"
    if (force) {
        answer <- "Y"
    } else {
        if (!interactive()) {
            stop(sprintf("Refusing to delete intervals set %s in non-interactive session without force = TRUE", intervals.set), call. = FALSE)
        }
        str <- sprintf("Are you sure you want to delete intervals set %s (Y/N)? ", intervals.set)
        message(str)
        answer <- toupper(readLines(n = 1))
        if (!length(answer)) answer <- "N"
    }

    if (answer == "Y" || answer == "YES") {
        trashed <- .gdb.trash(fname)
        # Also remove companion .iattr file for small interval sets
        iattr_path <- sub("\\.interv$", ".iattr", fname)
        if (file.exists(iattr_path)) unlink(iattr_path)

        if (!trashed) {
            message(sprintf("Failed to delete intervals set %s", intervals.set))
        } else {
            # refresh the list of GINTERVS, etc.
            .gdb.rm_intervals.set(intervals.set, db = db)
        }
    }
}


#' Creates a named intervals set
#'
#' Saves intervals to a named intervals set.
#'
#' This function saves 'intervals' as a named intervals set.
#'
#' The name is checked and the set written under the lock that
#' \code{\link{gtrack.writer}} takes on the tracks directory: a save of the
#' same name, or a track of that name, from another process waits for this one
#' and then finds the name taken.
#'
#' @param intervals.set.out name of the new intervals set
#' @param intervals intervals to save
#' @return None.
#' @seealso \code{\link{gintervals.rm}}, \code{\link{gintervals.load}},
#' \code{\link{gintervals.exists}}, \code{\link{gintervals.ls}},
#' \code{\link{gintervals}}, \code{\link{gintervals.2d}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gintervals(c(1, 2))
#' gintervals.save("testintervs", intervs)
#' gintervals.ls()
#' gintervals.rm("testintervs", force = TRUE)
#'
#' @export gintervals.save
gintervals.save <- function(intervals.set.out = NULL, intervals = NULL) {
    if (is.null(substitute(intervals.set.out)) || is.null(intervals)) {
        stop("Usage: gintervals.save(intervals.set.out, intervals)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- .gscope_expand_2d(rescue_ALLGENOME(intervals, substitute(intervals)))

    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    # the name is checked and the set written under the publication lock (see gtrack.writer)
    if (is.character(intervals.set.out) && length(intervals.set.out) == 1 && !is.na(intervals.set.out)) {
        lock <- .gdb.publish_lock(paste0(get("GWD", envir = .misha), "/", gsub(".", "/", intervals.set.out, fixed = TRUE), ".interv"))
        on.exit(.gdb.publish_unlock(lock), add = TRUE)
    }

    # aliases ("1", "MT") by their canonical names: the big-set path below takes each chromosome's
    # rows by the canonical name, and would drop the others
    if (is.data.frame(intervals)) {
        intervals <- .gintervals.canonical_chroms(intervals)
    }

    # Fast path: for plain data frames that don't need bigset format, save directly
    # This avoids per-chromosome iteration which is O(n*m) for n rows and m chromosomes
    # We skip this fast path if the data needs bigset format (per-chromosome files)
    if (is.data.frame(intervals) && !.gintervals.is_bigset(intervals) && !.gintervals.needs_bigset(intervals)) {
        fullpath <- .gintervals.check_new_set(intervals.set.out)

        # Sort by chromosome
        if (.gintervals.is1d(intervals)) {
            intervals <- intervals[order(intervals$chrom), ]
        } else {
            intervals <- intervals[order(intervals$chrom1, intervals$chrom2), ]
        }

        .gintervals.save_file(fullpath, intervals)
        .gdb.add_intervals.set(intervals.set.out)
        return(invisible(NULL))
    }

    # Original path: for bigsets, use per-chromosome iteration
    .gintervals.apply(gintervals.chrom_sizes(intervals), intervals, intervals.set.out, function(intervs, ...) {
        intervs[[1]]
    })
    retv <- NULL
}


#' Updates a named intervals set
#'
#' Updates a named intervals set.
#'
#' This function replaces all intervals of given chromosome (or chromosome
#' pair) within 'intervals.set' with 'intervals'. Chromosome is specified by
#' 'chrom' for 1D intervals set or 'chrom1', 'chrom2' for 2D intervals set.
#'
#' If 'intervals' is 'NULL' all intervals of given chromosome are removed from
#' 'intervals.set'.
#'
#' @param intervals.set name of an intervals set
#' @param intervals intervals or 'NULL'
#' @param chrom chromosome for 1D intervals set
#' @param chrom1 first chromosome for 2D intervals set
#' @param chrom2 second chromosome for 2D intervals set
#' @return None.
#' @seealso \code{\link{gintervals.save}}, \code{\link{gintervals.load}},
#' \code{\link{gintervals.exists}}, \code{\link{gintervals.ls}}
#' @keywords ~intervals
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs <- gscreen(
#'     "sparse_track > 0.2",
#'     gintervals(c(1, 2), 0, 10000)
#' )
#' gintervals.save("testintervs", intervs)
#' gintervals.load("testintervs")
#' gintervals.update("testintervs", intervs[intervs$chrom == "chr2", ][1:5, ], chrom = 2)
#' gintervals.load("testintervs")
#' gintervals.update("testintervs", NULL, chrom = 2)
#' gintervals.load("testintervs")
#' gintervals.rm("testintervs", force = TRUE)
#'
#' @export gintervals.update
gintervals.update <- function(intervals.set = NULL, intervals = "", chrom = NULL, chrom1 = NULL, chrom2 = NULL) {
    if (is.null(substitute(intervals.set)) || identical(intervals, "")) {
        stop("Usage: gintervals.update(intervals.set, intervals, chrom = NULL, chrom1 = NULL, chrom2 = NULL)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))

    if (identical(intervals.set, intervals)) {
        return(retv <- NULL)
    }

    if (is.null(chrom) && is.null(chrom1) && is.null(chrom2)) {
        stop("Chromosome must be specified in chrom (for 2D intervals: chrom1, chrom2) parameter", call. = FALSE)
    }

    if (!is.null(chrom)) {
        chrom <- .gchroms(chrom)
        if (length(chrom) > 1) {
            stop("chrom parameter should mark only one chromosome")
        }
    }

    if (!is.null(chrom1)) {
        chrom1 <- .gchroms(chrom1)
        if (length(chrom1) > 1) {
            stop("chrom1 parameter should mark only one chromosome")
        }
    }

    if (!is.null(chrom2)) {
        chrom2 <- .gchroms(chrom2)
        if (length(chrom2) > 1) {
            stop("chrom2 parameter should mark only one chromosome")
        }
    }

    if (!is.null(chrom) && !is.null(chrom1)) {
        stop("Cannot use chrom and chrom1 parameters in the same call", call. = FALSE)
    }

    if (!is.null(chrom) && !is.null(chrom2)) {
        stop("Cannot use chrom and chrom2 parameters in the same call", call. = FALSE)
    }

    if (!is.character(intervals.set) || length(intervals.set) != 1) {
        stop("Invalid format of intervals.set parameter", call. = FALSE)
    }

    if (is.na(match(intervals.set, get("GINTERVS", envir = .misha)))) {
        stop(sprintf("Intervals set %s does not exist", intervals.set), call. = FALSE)
    }
    # written below under GWD, so only a set of the working database (as gintervals.attr.set())
    .gintervals.attr_check_writable(intervals.set)

    path <- gsub(".", "/", intervals.set, fixed = TRUE)
    path <- paste(path, ".interv", sep = "")
    fullpath <- paste(get("GWD", envir = .misha), path, sep = "/")

    if (!is.null(intervals)) {
        # a data frame in the shape the set is stored in (.gintervals.normalize_for_save), its aliases
        # by their canonical names, which the chromosome's rows are taken by
        if (is.data.frame(intervals)) {
            intervals <- .gintervals.canonical_chroms(intervals)
        }
        if (!is.null(chrom)) {
            intervals <- .gintervals.load_ext(intervals, chrom = chrom)
        } else {
            intervals <- .gintervals.load_ext(intervals, chrom1 = chrom1, chrom2 = chrom2)
        }
        if (is.data.frame(intervals)) {
            intervals <- .gintervals.normalize_for_save(intervals)
        }
    }

    # big: update stats (including delete), save chrom (or delete), convert to small if needed
    if (.gintervals.is_bigset(intervals.set)) {
        # The names GenomeTrack::ChromFiles maps to a chromosome: its own, its aliases (CHROM_ALIAS), and
        # these with "chr" added or removed. Its files under them other than the canonical one are removed
        # with the update: they would be read in place of a deleted one, and earlier pymisha reads them
        # before the canonical one. Checked by name, not by listing the directory, which a loop of updates
        # would do once per chromosome.
        alias <- get0("CHROM_ALIAS", envir = .misha, inherits = FALSE, ifnotfound = character(0))
        chroms <- as.character(get("ALLGENOME", envir = .misha)[[1]]$chrom)
        toggled <- function(names) ifelse(startsWith(names, "chr"), substring(names, 4), paste0("chr", names))
        names_of <- function(chrom) {
            chrom <- as.character(chrom)
            names <- unique(c(chrom, names(alias)[alias == chrom]))
            names <- unique(c(names, toggled(names)))
            names[nzchar(names)]
        }
        # the chromosome ChromFiles maps a name to (GenomeChromKey::find_chromid, then the toggle), NA if none:
        # a toggled name may be another chromosome's ("1" and "chr1")
        chrom_of <- function(names) {
            by_name <- function(names) {
                id <- ifelse(names %in% chroms, names, unname(alias[names]))
                ifelse(id %in% chroms, id, NA)
            }
            id <- by_name(names)
            ifelse(is.na(id), by_name(toggled(names)), id)
        }
        # of the names, those with a file (not a directory: the listing skips those) or a symlink that cannot be
        # followed, other than the file the canonical name was written through (a symlink to an alias-named
        # file, as made for earlier pymisha); removed by file.remove(), which takes no wildcards
        remove_aliases <- function(names, canonical) {
            paths <- file.path(fullpath, names)
            canonical <- file.path(fullpath, canonical)
            if (file.exists(canonical)) {
                paths <- paths[normalizePath(paths, mustWork = FALSE) != normalizePath(canonical)]
            }
            if (length(paths)) {
                file.remove(paths)
            }
        }
        exists_or_link <- function(names) {
            paths <- file.path(fullpath, names)
            links <- Sys.readlink(paths)
            names[file_test("-f", paths) | (!is.na(links) & nzchar(links) & !file.exists(paths))]
        }
        is1d <- .gintervals.big.is1d(intervals.set)
        meta <- .gintervals.big.meta(intervals.set)
        stats <- meta$stats
        zeroline <- meta$zeroline

        if (!is.null(intervals) && !identical(sapply(intervals, "class"), sapply(zeroline, "class"))) {
            stop(sprintf("Cannot update intervals set %s: columns differ", intervals.set), call. = FALSE)
        }

        if (is1d) {
            if (is.null(chrom)) {
                stop("chrom parameter is not specified", call. = FALSE)
            }
            idx <- which(as.character(stats$chrom) == as.character(chrom))
            if (length(idx) > 0) {
                stats <- stats[-idx, ]
            }
            if (!is.null(intervals) && nrow(intervals)) {
                stat <- .gcall("gintervals_stats", intervals, .misha_env())
                stats <- rbind(stats, data.frame(chrom = chrom, stat))
                stats <- stats[order(stats$chrom), ]
            }
            aliases <- setdiff(names_of(chrom), chrom)
            aliases <- exists_or_link(aliases[chrom_of(aliases) %in% chrom])
            # removed once the write succeeded: they may hold the chromosome's only data
            .gintervals.big.save(fullpath, intervals, chrom = chrom)
            remove_aliases(aliases, chrom)
        } else {
            if (is.null(chrom1) || is.null(chrom2)) {
                stop("chrom1 and chrom2 parameters must be specified", call. = FALSE)
            }
            idx <- which(as.character(stats$chrom1) == as.character(chrom1) & as.character(stats$chrom2) == as.character(chrom2))
            if (length(idx) > 0) {
                stats <- stats[-idx, ]
            }
            if (!is.null(intervals) && nrow(intervals)) {
                stat <- .gcall("gintervals_stats", intervals, .misha_env())
                stats <- rbind(stats, data.frame(chrom1 = chrom1, chrom2 = chrom2, stat))
                stats <- stats[order(stats$chrom1, stats$chrom2), ]
            }
            aliases <- setdiff(as.vector(outer(names_of(chrom1), names_of(chrom2), paste, sep = "-")), paste(chrom1, chrom2, sep = "-"))
            # the pair ChromFiles maps a name to: split at the first dash where both parts map
            dash <- gregexpr("-", aliases, fixed = TRUE)
            k <- rep(seq_along(aliases), lengths(dash))
            pos <- unlist(dash)
            id1 <- chrom_of(substr(aliases[k], 1, pos - 1))
            id2 <- chrom_of(substring(aliases[k], pos + 1))
            both <- which(!is.na(id1) & !is.na(id2))
            both <- both[!duplicated(k[both])]
            aliases <- exists_or_link(aliases[k[both][id1[both] == chrom1 & id2[both] == chrom2]])
            # removed once the write succeeded: they may hold the pair's only data
            .gintervals.big.save(fullpath, intervals, chrom1 = chrom1, chrom2 = chrom2)
            remove_aliases(aliases, paste(chrom1, chrom2, sep = "-"))
        }

        if (nrow(stats) > 1) {
            rownames(stats) <- 1:nrow(stats)
        }
        .gintervals.big.save_meta(fullpath, stats, zeroline)

        if (!.gintervals.needs_bigset(intervals.set)) {
            .gintervals.big2small(intervals.set)
        }
    }

    # small: load all, update in place (including delete), save back, convert to big if needed
    else {
        # as it is written back (.gintervals.save_file), so that a set saved before chrom was stored as
        # a factor compares with a normalized data frame
        tgt.intervals <- .gintervals.normalize_for_save(.gintervals.load_ext(intervals.set))
        is1d <- .gintervals.is1d(intervals.set)

        if (!is.null(intervals) && !identical(sapply(intervals, "class"), sapply(tgt.intervals, "class"))) {
            stop(sprintf("Cannot update intervals set %s: columns differ", intervals.set), call. = FALSE)
        }

        if (is1d) {
            if (is.null(chrom)) {
                stop("chrom parameter is not specified", call. = FALSE)
            }
            idx <- which(as.character(tgt.intervals$chrom) == as.character(chrom))
            if (length(idx) > 0) {
                tgt.intervals <- tgt.intervals[-idx, ]
            }
            if (!is.null(intervals) && nrow(intervals)) {
                tgt.intervals <- .grbind(tgt.intervals, intervals)
                tgt.intervals <- tgt.intervals[order(tgt.intervals$chrom), ]
            }
        } else {
            if (is.null(chrom1) || is.null(chrom2)) {
                stop("chrom1 and chrom2 parameters must be specified", call. = FALSE)
            }
            idx <- which(as.character(tgt.intervals$chrom1) == as.character(chrom1) & as.character(tgt.intervals$chrom2) == as.character(chrom2))
            if (length(idx) > 0) {
                tgt.intervals <- tgt.intervals[-idx, ]
            }
            if (!is.null(intervals) && nrow(intervals)) {
                tgt.intervals <- .grbind(tgt.intervals, intervals)
                tgt.intervals <- tgt.intervals[order(tgt.intervals$chrom1, tgt.intervals$chrom2), ]
            }
        }
        if (.gintervals.needs_bigset(tgt.intervals)) {
            .gintervals.small2big(intervals.set, tgt.intervals)
        } else {
            tryCatch(.gintervals.save_file(fullpath, tgt.intervals), error = function(e) {
                # the failed write removed the set's file ("wb" had already truncated the old one)
                .gdb.rm_intervals.set(intervals.set)
                stop(e)
            })
        }
    }

    retv <- 0 # suppress return value
}
