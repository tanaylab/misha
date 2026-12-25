# Interval loading and saving infrastructure

.gintervals.apply <- function(chroms, intervals, intervals.set.out, FUN, ...) {
    if (!is.null(intervals.set.out)) {
        fullpath <- .gintervals.check_new_set(intervals.set.out)
    }

    if (is.data.frame(intervals)) {
        intervals <- list(intervals)
    }

    # sort chroms
    chroms$size <- NULL
    if ("chrom" %in% colnames(chroms)) {
        chroms <- data.frame(chrom = chroms[with(chroms, order(chrom)), ])
    } else {
        chroms <- chroms[with(chroms, order(chrom1, chrom2)), ]
    }


    # let's assume that if any of the input intervals sets is big then intervals.set.out should be big as well
    if (any(unlist(lapply(intervals, function(intervals) {
        .gintervals.is_bigset(intervals) || .gintervals.needs_bigset(intervals)
    })))) {
        stats <- NULL
        zeroline <- NULL
        success <- FALSE
        t <- Sys.time()
        progress.percentage <- -1

        # Check if we should write directly to indexed format
        use_indexed_format <- !is.null(intervals.set.out) && getOption("gmulticontig.indexed_format", FALSE)
        indexed_state <- NULL
        index_entries <- NULL

        # Per-chrom accumulators (list-of-row-data.frames). We bind once at
        # the end instead of rbind'ing in the loop, which would be O(N^2)
        # on genomes with many contigs.
        n_chroms <- nrow(chroms)
        stats_acc <- vector("list", n_chroms)
        entries_acc <- vector("list", n_chroms)

        tryCatch(
            {
                # if any of the source intervals sets is big then create the output intervals set big too
                if (!is.null(intervals.set.out)) {
                    .gwith_umask(dir.create(fullpath, recursive = TRUE, mode = "0777"))

                    # Initialize indexed format writing if enabled
                    if (use_indexed_format) {
                        if (.gintervals.is1d(intervals[[1]])) {
                            indexed_state <- .gcall("gbigintervs_indexed_create", fullpath, n_chroms, .misha_env())
                        } else {
                            indexed_state <- .gcall("gbigintervs_2d_indexed_create", fullpath, n_chroms, .misha_env())
                        }
                    }
                }

                if (.gintervals.is1d(intervals[[1]])) {
                    # Get chromosome ID mapping
                    all_chroms <- get("ALLGENOME", envir = .misha)[[1]]$chrom
                    chrom_to_id <- setNames(seq_along(all_chroms) - 1L, as.character(all_chroms))

                    mapply(function(chrom, i) {
                        loaded_intervals <- lapply(intervals, function(intervals) {
                            .gintervals.load_ext(intervals, chrom = chrom)
                        })
                        res <- do.call(FUN, list(loaded_intervals, ...))
                        if (!is.null(intervals.set.out) && !is.null(res) && nrow(res) > 0) {
                            zeroline <<- res[0, ]

                            if (use_indexed_format) {
                                # Write directly to indexed format, in the shape the per-chromosome
                                # files have (.gintervals.save_file): the zeroline written below is
                                # normalized, and a chromosome is read back against it
                                write_result <- .gcall(
                                    "gbigintervs_indexed_write_chrom",
                                    indexed_state$dat_path, .gintervals.normalize_for_save(res), .misha_env()
                                )
                                chrom_id <- chrom_to_id[as.character(chrom)]
                                entries_acc[[i]] <<- data.frame(
                                    chrom_id = chrom_id,
                                    offset = write_result["offset"],
                                    length = write_result["length"]
                                )
                            } else {
                                .gintervals.big.save(fullpath, res, chrom = chrom)
                            }

                            stat <- .gcall("gintervals_stats", res, .misha_env())
                            stats_acc[[i]] <<- data.frame(chrom = chrom, stat)
                        } else if (use_indexed_format && !is.null(intervals.set.out)) {
                            # Record empty entry for this chromosome
                            chrom_id <- chrom_to_id[as.character(chrom)]
                            entries_acc[[i]] <<- data.frame(
                                chrom_id = chrom_id,
                                offset = 0,
                                length = 0
                            )
                        }
                        if (as.integer(difftime(Sys.time(), t, units = "secs")) > 3) {
                            t <<- Sys.time()
                            percentage <- as.integer(100 * i / n_chroms)
                            if (percentage < 100 && progress.percentage != percentage) {
                                message(sprintf("%d%%...", percentage), appendLF = FALSE)
                                progress.percentage <<- percentage
                            }
                        }
                    }, chroms$chrom, seq_len(n_chroms))
                } else {
                    # Get chromosome ID mapping for 2D
                    all_chroms <- get("ALLGENOME", envir = .misha)[[1]]$chrom
                    chrom_to_id <- setNames(seq_along(all_chroms) - 1L, as.character(all_chroms))

                    mapply(function(chrom1, chrom2, i) {
                        loaded_intervals <- lapply(intervals, function(intervals) {
                            .gintervals.load_ext(intervals, chrom1 = chrom1, chrom2 = chrom2)
                        })
                        res <- do.call(FUN, list(loaded_intervals, ...))
                        if (!is.null(intervals.set.out) && !is.null(res) && nrow(res) > 0) {
                            zeroline <<- res[0, ]

                            if (use_indexed_format) {
                                # Write directly to indexed format (normalized, as the 1D case)
                                write_result <- .gcall(
                                    "gbigintervs_indexed_write_chrom",
                                    indexed_state$dat_path, .gintervals.normalize_for_save(res), .misha_env()
                                )
                                chrom_id1 <- chrom_to_id[as.character(chrom1)]
                                chrom_id2 <- chrom_to_id[as.character(chrom2)]
                                entries_acc[[i]] <<- data.frame(
                                    chrom_id1 = chrom_id1,
                                    chrom_id2 = chrom_id2,
                                    offset = write_result["offset"],
                                    length = write_result["length"]
                                )
                            } else {
                                .gintervals.big.save(fullpath, res, chrom1 = chrom1, chrom2 = chrom2)
                            }

                            stat <- .gcall("gintervals_stats", res, .misha_env())
                            stats_acc[[i]] <<- data.frame(chrom1 = chrom1, chrom2 = chrom2, stat)
                        } else if (use_indexed_format && !is.null(intervals.set.out)) {
                            # Record empty entry for this chromosome pair
                            chrom_id1 <- chrom_to_id[as.character(chrom1)]
                            chrom_id2 <- chrom_to_id[as.character(chrom2)]
                            entries_acc[[i]] <<- data.frame(
                                chrom_id1 = chrom_id1,
                                chrom_id2 = chrom_id2,
                                offset = 0,
                                length = 0
                            )
                        }
                        if (as.integer(difftime(Sys.time(), t, units = "secs")) > 3) {
                            t <<- Sys.time()
                            percentage <- as.integer(100 * i / n_chroms)
                            if (percentage < 100 && progress.percentage != percentage) {
                                message(sprintf("%d%%...", percentage), appendLF = FALSE)
                                progress.percentage <<- percentage
                            }
                        }
                    }, chroms$chrom1, chroms$chrom2, seq_len(n_chroms))
                }

                # Single rbind after the loop is O(N) total
                stats_acc <- stats_acc[!vapply(stats_acc, is.null, logical(1))]
                if (length(stats_acc) > 0) {
                    stats <- do.call(rbind, stats_acc)
                }
                entries_acc <- entries_acc[!vapply(entries_acc, is.null, logical(1))]
                if (length(entries_acc) > 0) {
                    index_entries <- do.call(rbind, entries_acc)
                }

                if (!is.null(intervals.set.out)) {
                    if (is.null(stats)) {
                        # Clean up indexed format temp files if no data was written
                        if (use_indexed_format) {
                            unlink(indexed_state$dat_path)
                            unlink(indexed_state$idx_path)
                        }
                        return(retv <- NULL)
                    }
                    # Mirror .gintervals.save_file's normalization on disk: chrom
                    # columns become factors with full ALLGENOME levels and the
                    # frame becomes a plain data.frame. Without this, inputs with
                    # character chrom (e.g. a tibble) leave zeroline mismatched
                    # with the saved per-chromosome files and gintervals.load
                    # fails with "invalid columns definition".
                    zeroline <- .gintervals.normalize_for_save(zeroline)
                    .gintervals.big.save_meta(fullpath, stats, zeroline)

                    # Finalize indexed format
                    if (use_indexed_format) {
                        if (.gintervals.is1d(intervals[[1]])) {
                            .gcall(
                                "gbigintervs_indexed_finalize",
                                indexed_state$idx_path, indexed_state$dat_path,
                                indexed_state$intervset_path, index_entries, .misha_env()
                            )
                        } else {
                            .gcall(
                                "gbigintervs_2d_indexed_finalize",
                                indexed_state$idx_path, indexed_state$dat_path,
                                indexed_state$intervset_path, index_entries, .misha_env()
                            )
                        }
                    }
                }

                if (progress.percentage >= 0) {
                    message("100%")
                }

                success <- TRUE

                # check whether the output intervals set needs to remain in big format
                if (!is.null(intervals.set.out) && !.gintervals.needs_bigset(intervals.set.out)) {
                    .gintervals.big2small(intervals.set.out)
                }

                # If not using direct indexed format writing, convert after the fact
                if (!is.null(intervals.set.out) && !use_indexed_format &&
                    getOption("gmulticontig.indexed_format", FALSE) && .gintervals.is_bigset(intervals.set.out)) {
                    if (.gintervals.is1d(intervals.set.out)) {
                        gintervals.convert_to_indexed(intervals.set.out, remove.old = TRUE)
                    } else {
                        gintervals.2d.convert_to_indexed(intervals.set.out, remove.old = TRUE)
                    }
                }
            },
            finally = {
                if (!success && !is.null(intervals.set.out)) {
                    unlink(fullpath, recursive = TRUE)
                    # Clean up indexed format temp files on error
                    if (use_indexed_format && !is.null(indexed_state)) {
                        unlink(indexed_state$dat_path)
                        unlink(indexed_state$idx_path)
                    }
                }
            }
        )
    } else {
        loaded_intervals <- lapply(intervals, .gintervals.load_ext)
        res <- do.call(FUN, list(loaded_intervals, ...))
        if (!is.null(intervals.set.out) && !is.null(res) && nrow(res) > 0) {
            if (.gintervals.is1d(res)) {
                res <- res[order(res$chrom), ]
            } else {
                res <- res[order(res$chrom1, res$chrom2), ]
            }
            if (.gintervals.needs_bigset(res)) {
                .gintervals.small2big(intervals.set.out, res)

                # If indexed format is enabled, convert to indexed format
                if (getOption("gmulticontig.indexed_format", FALSE)) {
                    if (.gintervals.is1d(res)) {
                        gintervals.convert_to_indexed(intervals.set.out, remove.old = TRUE)
                    } else {
                        gintervals.2d.convert_to_indexed(intervals.set.out, remove.old = TRUE)
                    }
                }
            } else {
                .gintervals.save_file(fullpath, res)
            }
        } else {
            return(NULL)
        }
    }

    # refresh the list of GINTERVS, etc.
    if (!is.null(intervals.set.out)) {
        .gdb.add_intervals.set(intervals.set.out)
    }
}

.gintervals.check_new_set <- function(intervals.set) {
    # The name of a new intervals set must be a single string. Without this
    # guard, passing a data frame here (the classic mistake of calling
    # gintervals.save(intervs, "name") with the arguments swapped) reaches
    # match() with a multi-column object and dies with the opaque
    # "the condition has length > 1".
    if (!is.character(intervals.set) || length(intervals.set) != 1 || is.na(intervals.set)) {
        stop(sprintf(
            "Invalid intervals set name: expected a single character string, got %s of length %d.\nNote that the name of the new intervals set comes first, e.g. gintervals.save(\"my_set\", intervs).",
            paste(class(intervals.set), collapse = "/"), length(intervals.set)
        ), call. = FALSE)
    }

    if (!is.na(match(intervals.set, get("GINTERVS", envir = .misha)))) {
        stop(sprintf("Intervals set %s already exists", intervals.set), call. = FALSE)
    }
    .gcheck_writable("save interval sets")

    if (!length(grep("^[A-Za-z][\\w.]*$", intervals.set, perl = TRUE))) {
        stop(sprintf("Invalid interval name %s. Only alphanumeric characters and _ are allowed in the name.", intervals.set), call. = FALSE)
    }

    path <- gsub(".", "/", intervals.set, fixed = TRUE)
    path <- paste(path, ".interv", sep = "")
    fullpath <- paste(get("GWD", envir = .misha), path, sep = "/")
    dir <- dirname(path)
    fulldir <- paste(get("GWD", envir = .misha), dir, sep = "/")

    if (!file.exists(fulldir)) {
        stop(sprintf("Directory %s does not exist", dir), call. = FALSE)
    }

    if (file.exists(fullpath)) {
        stop(sprintf("File %s already exists", path), call. = FALSE)
    }

    # on disk too: a track that another process created is not listed in this session
    if (.gtrack_listed(intervals.set) || file.exists(sub("\\.interv$", ".track", fullpath))) {
        stop(sprintf("Track %s already exists", intervals.set), call. = FALSE)
    }

    if (!is.na(match(intervals.set, gvtrack.ls()))) {
        stop(sprintf("Virtual track %s already exists", intervals.set), call. = FALSE)
    }

    if (.ggetOption(".gautocompletion", FALSE) && exists(intervals.set, envir = .misha)) {
        stop(sprintf("Variable \"%s\" shadows the name of the new intervals set.\nPlease remove this variable from the environment or switch off autocompletion mode.", intervals.set), call. = FALSE)
    }

    fullpath
}

.gintervals.load_ext <- function(intervals.set = NULL, chrom = NULL, chrom1 = NULL, chrom2 = NULL, progress = FALSE) {
    if (is.null(intervals.set)) {
        stop("Usage: gintervals.load(intervals.set, chrom = NULL, chrom1 = NULL, chrom2 = NULL)", call. = FALSE)
    }
    .gcheckroot()

    if (is.character(intervals.set) && length(intervals.set) == 1 && is.na(match(intervals.set, get("GINTERVS", envir = .misha))) && !.gtrack_listed(intervals.set)) {
        stop(.with_unlisted_hint(sprintf("Intervals set %s does not exist", intervals.set), intervals.set), call. = FALSE)
    }

    .gintervals.load(intervals.set, chrom, chrom1, chrom2, progress)
}

# .gverify_memory() for the chromosomes of a big intervals set in meta$stats: their data frames, and the one
# they are put together in
.gverify_big_load <- function(meta) {
    columns <- meta$zeroline
    row_bytes <- 4 + sum(ifelse(vapply(columns, is.integer, logical(1)) | vapply(columns, is.factor, logical(1)), 4, 8))
    .gverify_memory("gintervals.load", sum(meta$stats$size), row_bytes * min(nrow(meta$stats), 2))
}

.gintervals.load <- function(intervals.set = NULL, chrom = NULL, chrom1 = NULL, chrom2 = NULL, progress = FALSE) {
    # A list of interval sets passes the 1D test below (no column names), and failed later with
    # "argument is of length zero". The usual one is the whole-genome scope, .misha$ALLGENOME (also what
    # the deprecated ALLGENOME name gives), which holds the 1D and the 2D genome together.
    if (is.list(intervals.set) && !is.data.frame(intervals.set)) {
        stop("A list of intervals, such as the whole-genome scope .misha$ALLGENOME (1D and 2D together), is not an intervals set: use gintervals.all() for the 1D genome or gintervals.2d.all() for the 2D one", call. = FALSE)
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

    if (is.character(intervals.set) && length(intervals.set) != 1 || !is.character(intervals.set) && !.gintervals.is1d(intervals.set) && !.gintervals.is2d(intervals.set)) {
        stop("Invalid format of intervals", call. = FALSE)
    }

    res <- NULL
    if (.gintervals.is_bigset(intervals.set)) {
        meta <- .gintervals.big.meta(intervals.set)
        zeroline <- meta$zeroline
        t <- Sys.time()
        progress.percentage <- -1
        if (.gintervals.big.is1d(intervals.set)) {
            if (!is.null(chrom1) || !is.null(chrom2)) {
                stop(sprintf("%s is a 1D big intervals set.\nchrom1 or chrom2 parameters can be applied only to 2D intervals.", intervals.set), call. = FALSE)
            }

            if (!is.null(chrom)) {
                # Convert to character for comparison to handle different factor levels
                meta$stats <- meta$stats[as.character(meta$stats$chrom) == as.character(chrom), ]
            }

            if (!.gintervals.loadable(intervals.set, chrom = chrom)) {
                if (is.null(chrom)) {
                    stop(sprintf(
                        "Cannot load a big intervals set %s: its size (%s) exceeds the limit (%s) controlled by gmax.data.size option.\nFor big intervals sets only one chromosome pair can be loaded at a time.",
                        intervals.set, .gformat_num(sum(meta$stats$size)), .gformat_num(.gmax_data_size())
                    ), call. = FALSE)
                } else {
                    stop(sprintf(
                        "Cannot load chromosome %s of an intervals set %s: its size (%s) exceeds the limit (%s) controlled by gmax.data.size option.",
                        chrom, intervals.set, .gformat_num(sum(meta$stats$size)), .gformat_num(.gmax_data_size())
                    ), call. = FALSE)
                }
            }

            .gverify_big_load(meta)

            # Fast path: for indexed bigsets loading all chromosomes, use single C++ call
            # This avoids O(m) R-to-C++ calls where m = number of chromosomes
            # C++ returns a list of dataframes; we use R's rbind to combine them
            # (which correctly merges factor levels, unlike C++ grbind)
            if (is.null(chrom) && .gintervals.is_indexed_bigset(intervals.set)) {
                df_list <- .gcall("gbigintervs_load_all", intervals.set, .misha_env())
                if (is.data.frame(df_list)) {
                    df_list <- list(df_list) # no entry with data
                }
                # the index keeps the entries of chromosomes deleted since (gintervals.update(NULL)), .meta not
                df_list <- df_list[vapply(df_list, function(d) as.character(d$chrom[1]), "") %in% meta$stats$chrom]
                res <- if (length(df_list)) do.call(rbind, df_list) else meta$zeroline
            } else if (nrow(meta$stats) > 1) {
                # Slow path: per-chromosome iteration (for per-chromosome format or single-chrom load)
                res <- list(zeroline)
                files <- .gintervals.big.chrom_files(intervals.set, chrom = meta$stats$chrom)
                mapply(
                    function(chrom, file) {
                        loaded_intervs <- .gintervals.load_file(intervals.set, chrom = chrom, file = file)
                        if (!identical(sapply(loaded_intervs, "class"), sapply(zeroline, "class"))) {
                            stop(sprintf("Intervals set %s, chrom %s: invalid columns definition", intervals.set, chrom), call. = FALSE)
                        }
                        res <<- c(res, list(loaded_intervs))
                        if (as.integer(difftime(Sys.time(), t, units = "secs")) > 3) {
                            t <<- Sys.time()
                            percentage <- as.integer(100 * match(chrom, meta$stats$chrom) / length(meta$stats$chrom))
                            if (progress && percentage < 100 && progress.percentage != percentage) {
                                message(sprintf("%d%%...", percentage), appendLF = FALSE)
                                progress.percentage <<- percentage
                            }
                        }
                    },
                    meta$stats$chrom, files
                )
                res <- do.call(.grbind, res) # much faster than calling rbind incrementally in mapply
            } else if (nrow(meta$stats) == 1) {
                res <- .gintervals.load_file(intervals.set, chrom = meta$stats$chrom[1], file = .gintervals.big.chrom_files(intervals.set, chrom = meta$stats$chrom[1]))
                if (!identical(sapply(res, "class"), sapply(zeroline, "class"))) {
                    stop(sprintf("Intervals set %s, chrom %s: invalid columns definition", intervals.set, meta$stats$chrom[1]), call. = FALSE)
                }
            } else {
                res <- meta$zeroline
            }
        } else {
            if (!is.null(chrom)) {
                stop(sprintf("%s is a 2D big intervals set.\nchrom parameter can be applied only to 1D intervals.", intervals.set), call. = FALSE)
            }

            if (!is.null(chrom1)) {
                # Convert to character for comparison to handle different factor levels
                meta$stats <- meta$stats[as.character(meta$stats$chrom1) == as.character(chrom1), ]
            }
            if (!is.null(chrom2)) {
                # Convert to character for comparison to handle different factor levels
                meta$stats <- meta$stats[as.character(meta$stats$chrom2) == as.character(chrom2), ]
            }

            if (!.gintervals.loadable(intervals.set, chrom1 = chrom1, chrom2 = chrom2)) {
                if (!is.null(chrom1) && !is.null(chrom2)) {
                    stop(sprintf(
                        "Cannot load chromosome pair (%s, %s) of an intervals set %s: its size (%s) exceeds the limit (%s) controlled by gmax.data.size option.",
                        chrom1, chrom2, intervals.set, .gformat_num(sum(meta$stats$size)), .gformat_num(.gmax_data_size())
                    ), call. = FALSE)
                } else if (!is.null(chrom1)) {
                    stop(sprintf(
                        "Cannot load chromosome %s of an intervals set %s: its size (%s) exceeds the limit (%s) controlled by gmax.data.size option.",
                        chrom1, intervals.set, .gformat_num(sum(meta$stats$size)), .gformat_num(.gmax_data_size())
                    ), call. = FALSE)
                } else if (!is.null(chrom2)) {
                    stop(sprintf(
                        "Cannot load chromosome %s of an intervals set %s: its size (%s) exceeds the limit (%s) controlled by gmax.data.size option.",
                        chrom2, intervals.set, .gformat_num(sum(meta$stats$size)), .gformat_num(.gmax_data_size())
                    ), call. = FALSE)
                } else {
                    stop(sprintf(
                        "Cannot load a big intervals set %s: its size (%s) exceeds the limit (%s) controlled by gmax.data.size option.\nFor big intervals sets only one chromosome pair can be loaded at a time.",
                        intervals.set, .gformat_num(sum(meta$stats$size)), .gformat_num(.gmax_data_size())
                    ), call. = FALSE)
                }
            }

            .gverify_big_load(meta)

            # Fast path: for indexed bigsets loading all chromosome pairs, use single C++ call
            # This avoids O(m^2) R-to-C++ calls where m = number of chromosomes
            # C++ returns a list of dataframes; we use R's rbind to combine them
            # (which correctly merges factor levels, unlike C++ grbind)
            if (is.null(chrom1) && is.null(chrom2) && .gintervals.is_indexed_bigset(intervals.set)) {
                df_list <- .gcall("gbigintervs_load_all_2d", intervals.set, .misha_env())
                if (is.data.frame(df_list)) {
                    df_list <- list(df_list) # no entry with data
                }
                # the index keeps the entries of pairs deleted since (gintervals.update(NULL)), .meta not
                pairs <- paste(meta$stats$chrom1, meta$stats$chrom2)
                df_list <- df_list[vapply(df_list, function(d) paste(d$chrom1[1], d$chrom2[1]), "") %in% pairs]
                res <- if (length(df_list)) do.call(rbind, df_list) else meta$zeroline
            } else if (nrow(meta$stats) > 1) {
                # Slow path: per-chromosome-pair iteration (for per-chromosome format or filtered load)
                res <- list(zeroline)
                files <- .gintervals.big.chrom_files(intervals.set, chrom1 = meta$stats$chrom1, chrom2 = meta$stats$chrom2)
                mapply(
                    function(chrom1, chrom2, file) {
                        loaded_intervs <- .gintervals.load_file(intervals.set, chrom1 = chrom1, chrom2 = chrom2, file = file)
                        if (!identical(sapply(loaded_intervs, "class"), sapply(zeroline, "class"))) {
                            stop(sprintf("Interval set %s, chrom1 %s, chrom2 %s: invalid columns definition", intervals.set, chrom1, chrom2), call. = FALSE)
                        }
                        res <<- c(res, list(loaded_intervs))
                        if (as.integer(difftime(Sys.time(), t, units = "secs")) > 3) {
                            t <<- Sys.time()
                            percentage <- as.integer(100 * which(meta$stats$chrom1 == chrom1 & meta$stats$chrom2 == chrom2) / nrow(meta$stats))
                            if (progress && percentage < 100 && progress.percentage != percentage) {
                                message(sprintf("%d%%...", percentage), appendLF = FALSE)
                                progress.percentage <<- percentage
                            }
                        }
                    },
                    meta$stats$chrom1, meta$stats$chrom2, files
                )
                res <- do.call(.grbind, res) # much faster than calling rbind incrementally in mapply
            } else if (nrow(meta$stats) == 1) {
                res <- .gintervals.load_file(
                    intervals.set,
                    chrom1 = meta$stats$chrom1[1], chrom2 = meta$stats$chrom2[1],
                    file = .gintervals.big.chrom_files(intervals.set, chrom1 = meta$stats$chrom1[1], chrom2 = meta$stats$chrom2[1])
                )
                if (!identical(sapply(res, "class"), sapply(zeroline, "class"))) {
                    stop(sprintf("Interval set %s, chrom1 %s, chrom2 %s: invalid columns definition", intervals.set, meta$stats$chrom1[1], meta$stats$chrom2[1]), call. = FALSE)
                }
            } else {
                res <- meta$zeroline
            }
        }

        if (progress.percentage >= 0) {
            message("100%")
        }
    } else {
        if (is.character(intervals.set) && length(intervals.set) == 1) {
            res <- .gintervals.load_file(intervals.set)
        } else {
            res <- intervals.set
        }
        if (!is.null(res)) {
            if (!.gintervals.is1d(res) && !is.null(chrom)) {
                stop("chrom parameter can be applied only to 1D intervals", call. = FALSE)
            }

            if (!.gintervals.is2d(res) && (!is.null(chrom1) || !is.null(chrom2))) {
                stop("chrom1 or chrom2 parameters can be applied only to 2D intervals", call. = FALSE)
            }

            if (nrow(res) > 0) {
                # chrom is a canonical name: rows named by an alias are of it too
                if (!is.null(chrom) || !is.null(chrom1) || !is.null(chrom2)) {
                    res <- .gintervals.canonical_chroms(res)
                }
                if (!is.null(chrom)) {
                    res <- res[as.character(res$chrom) == as.character(chrom), ]
                    if (nrow(res)) {
                        rownames(res) <- seq_len(nrow(res))
                    }
                }
                if (!is.null(chrom1)) {
                    res <- res[as.character(res$chrom1) == as.character(chrom1), ]
                    if (nrow(res)) {
                        rownames(res) <- seq_len(nrow(res))
                    }
                }
                if (!is.null(chrom2)) {
                    res <- res[as.character(res$chrom2) == as.character(chrom2), ]
                    if (nrow(res)) {
                        rownames(res) <- seq_len(nrow(res))
                    }
                }
            }
        }
    }
    res
}

# file: the file of the chromosome (pair) in a big intervals set (.gintervals.big.chrom_files)
.gintervals.load_file <- function(intervals.set, chrom = NULL, chrom1 = NULL, chrom2 = NULL, file = NA) {
    intervfname <- .intervals_dir(intervals.set)
    if (!is.na(file)) {
        intervfname <- file.path(intervfname, file)
    } else if (!is.null(chrom)) {
        chrom <- .gchroms(chrom)
        intervfname <- sprintf("%s/%s", intervfname, chrom)
    } else if (!is.null(chrom1) && !is.null(chrom2)) {
        chrom1 <- .gchroms(chrom1)
        chrom2 <- .gchroms(chrom2)
        intervfname <- sprintf("%s/%s-%s", intervfname, chrom1, chrom2)
    }

    if (.gtrack_listed(intervals.set)) {
        .gcall("gtrack_intervals_load", intervals.set, chrom, chrom1, chrom2, .misha_env())
    } else {
        if (file.exists(intervfname) || (is.null(chrom) && is.null(chrom1) && is.null(chrom2))) {
            # (the set is as large in memory as in the file, which is not compressed)
            .gverify_memory("gintervals.load", file.size(intervfname), 1, "bytes")
            f <- file(intervfname, "rb")
            intervals.set <- unserialize(f)
            close(f)
            intervals.set
        } else {
            if (.gintervals.is_bigset(intervals.set)) {
                # For big intervals sets, check if we're loading a specific chromosome
                # and use the C++ function that handles both per-chromosome and indexed formats
                if (!is.null(chrom)) {
                    return(.gcall("gbigintervs_load_chrom", intervals.set, chrom, .misha_env()))
                } else if (!is.null(chrom1) && !is.null(chrom2)) {
                    return(.gcall("gbigintervs_load_chrom2d", intervals.set, chrom1, chrom2, .misha_env()))
                } else {
                    .gintervals.big.meta(intervals.set)$zeroline
                }
            } else {
                stop(sprintf("File %s does not exist", intervfname), call. = FALSE)
            }
        }
    }
}

# The chrom (chrom1, chrom2) columns of an intervals frame with aliases ("1", "MT") replaced by the
# canonical names (a factor in the genome's order); columns of canonical names only are kept as they are
.gintervals.canonical_chroms <- function(intervs) {
    allchroms <- as.character(get("ALLGENOME", envir = .misha)[[1]]$chrom)
    for (col in intersect(c("chrom", "chrom1", "chrom2"), colnames(intervs))) {
        chroms <- intervs[[col]]
        if (!all((if (is.factor(chroms)) levels(chroms) else unique(chroms)) %in% allchroms)) {
            intervs[[col]] <- .gchroms(as.character(chroms))
        }
    }
    intervs
}

# Normalize an intervals frame to the canonical on-disk shape:
#   - plain data.frame (so C++ grbind on round-trip accepts it),
#   - chrom (or chrom1/chrom2) as factor with the full ALLGENOME level set
#     (so per-chromosome files share levels and grbind merges cleanly).
.gintervals.normalize_for_save <- function(intervs) {
    if (is.null(intervs)) {
        return(intervs)
    }
    if (!identical(class(intervs), "data.frame")) {
        intervs <- as.data.frame(intervs, stringsAsFactors = FALSE)
    }
    all_levels <- as.character(get("ALLGENOME", envir = .misha)[[1]]$chrom)
    # an alias ("1", "MT") is stored by its canonical name; a name that is neither is an error, not NA
    as_levels <- function(chroms) {
        chroms <- as.character(chroms)
        res <- factor(chroms, levels = all_levels)
        if (anyNA(res)) {
            res <- factor(as.character(.gchroms(chroms)), levels = all_levels)
        }
        res
    }
    if (.gintervals.is1d(intervs)) {
        intervs$chrom <- as_levels(intervs$chrom)
    } else if (.gintervals.is2d(intervs)) {
        intervs$chrom1 <- as_levels(intervs$chrom1)
        intervs$chrom2 <- as_levels(intervs$chrom2)
    }
    intervs
}

# replace: the file is that of a set in the database, which a failed write leaves as it was
.gintervals.save_file <- function(filename, intervs, replace = FALSE) {
    intervs <- .gintervals.normalize_for_save(intervs)
    if (nrow(intervs)) {
        if (.gintervals.is1d(intervs)) {
            point.intervs <- intervs$start == intervs$end
            intervs[point.intervs, ]$end <- intervs[point.intervs, ]$end + 1
        } else {
            point.intervs <- intervs$start1 == intervs$end1
            intervs[point.intervs, ]$end1 <- intervs[point.intervs, ]$end1 + 1
            point.intervs <- intervs$start2 == intervs$end2
            intervs[point.intervs, ]$end2 <- intervs[point.intervs, ]$end2 + 1
        }
    }

    if (replace) {
        .greplace_file(filename, serialize(intervs, NULL))
    } else {
        # a failed write must not leave a truncated set to be found on the next scan
        .gwith_umask(.gserialize_file(intervs, filename))
    }
    nrow(intervs)
}

# Internal helper: save a computed intervals data.frame to a new intervals set, or return it
.gintervals.save_set_or_return <- function(result, intervals.set.out) {
    intervals.set.out <- do.call(.gexpr2str, list(substitute(intervals.set.out)), envir = parent.frame())

    if (is.null(intervals.set.out)) {
        return(result)
    }

    fullpath <- .gintervals.check_new_set(intervals.set.out)

    # Nothing to save
    if (is.null(result) || nrow(result) == 0) {
        return(NULL)
    }

    success <- FALSE
    tryCatch(
        {
            # Ensure deterministic ordering
            if (.gintervals.is1d(result)) {
                result <- result[order(result$chrom), ]
            } else {
                result <- result[order(result$chrom1, result$chrom2), ]
            }

            # Save as big or small set
            if (.gintervals.needs_bigset(result)) {
                .gintervals.small2big(intervals.set.out, result)
            } else {
                .gintervals.save_file(fullpath, result)
            }
            success <- TRUE
        },
        finally = {
            if (!success) {
                unlink(fullpath, recursive = TRUE)
            }
        }
    )

    # Register the new set and suppress return value
    .gdb.add_intervals.set(intervals.set.out)
    retv <- 0
}
