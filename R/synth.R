# Genome Synthesis: Generate synthetic genomes from stratified Markov models

# Helper function to compute flat bin indices from per-dimension indices
# Uses vectorized matrix multiplication instead of loop-based stride computation
.compute_flat_indices <- function(per_dim_indices, dim_sizes) {
    n_dims <- length(dim_sizes)
    n_positions <- nrow(per_dim_indices)

    flat_indices <- rep(NA_integer_, n_positions)

    # Check which positions have valid indices in all dimensions
    valid_positions <- rowSums(is.na(per_dim_indices)) == 0L

    if (any(valid_positions)) {
        # Precompute strides: c(1, s1, s1*s2, ...)
        strides <- c(1L, cumprod(dim_sizes[-n_dims]))

        # Get valid indices matrix (already 1-based)
        valid_per_dim <- per_dim_indices[valid_positions, , drop = FALSE]

        # Convert to 0-based for flat index computation: (idx - 1) * stride
        # Then sum across dimensions and convert back to 1-based
        # flat_idx = sum((idx_d - 1) * stride_d) + 1
        #          = sum(idx_d * stride_d) - sum(stride_d) + 1
        flat_idx <- as.integer(valid_per_dim %*% strides - sum(strides) + 1L)

        flat_indices[valid_positions] <- flat_idx
    }

    flat_indices
}

# What gsynth.save passes write_yaml as the precision of the numbers of metadata.yaml: enough for
# every double to read back as the number that was written (yaml writes fewer digits than the
# precision asks for), so that breaks taken from track values (quantiles) keep the bins they had
.GSYNTH_YAML_PRECISION <- 20L

# Default chunk size threshold for parallel processing (1 billion bases)
.GSYNTH_MAX_CHUNK_SIZE <- 1e9

# TRUE when .gsynth_process_parallel processes the intervals: more than max_chunk_size bases
# in more than one row. A single row is processed in one call whatever its size (a chunk is a
# row, so a large row would only reach this function again).
.gsynth_use_parallel <- function(intervals, max_chunk_size = .GSYNTH_MAX_CHUNK_SIZE) {
    nrow(intervals) > 1 && sum(intervals$end - intervals$start) > max_chunk_size
}

# Intervals as a data frame (an intervals set name is loaded)
.gsynth_intervals_df <- function(intervals) {
    if (is.character(intervals)) {
        intervals <- gintervals.load(intervals)
    }
    intervals
}

# The iterator of a model, for gsynth.sample and gsynth.score
.gsynth_model_iterator <- function(model, hint = NULL) {
    if (is.null(model$iterator)) {
        stop(paste0(
            "The model has no iterator: it was trained without an explicit iterator, or saved by ",
            "a version of gsynth.save that did not store it. Set it to the iterator used in ",
            "gsynth.train (e.g. model$iterator <- 200)", hint, "."
        ), call. = FALSE)
    }
    model$iterator
}

# The bases of each row of intervals, for cutting them into chunks: the bins of size binsize the row
# spans times binsize, or the row's length when binsize is NULL
.gsynth_row_bases <- function(intervals, binsize = NULL) {
    s <- as.numeric(intervals$start)
    e <- as.numeric(intervals$end)
    if (is.null(binsize)) {
        return(pmax(e - s, 0))
    }
    ifelse(e > s, ((e - 1) %/% binsize - s %/% binsize + 1) * binsize, 0)
}

# Consecutive whole rows, in order, in chunks of at most max_bases bases (row_bases: the bases of
# each row); a row of more is a chunk of its own. A list of row indices, one element per chunk.
.gsynth_chunk_rows <- function(row_bases, max_bases) {
    n <- length(row_bases)
    if (n == 0 || sum(row_bases) <= max_bases) {
        return(list(seq_len(n)))
    }
    chunk <- integer(n)
    id <- 1L
    total <- 0
    for (i in seq_len(n)) {
        if (total > 0 && total + row_bases[i] > max_bases) {
            id <- id + 1L
            total <- 0
        }
        total <- total + row_bases[i]
        chunk[i] <- id
    }
    unname(split(seq_len(n), chunk))
}

# The fixed bin size of an iterator, or NULL when it is not a bin size
.gsynth_binsize <- function(iterator) {
    if (is.numeric(iterator) && length(iterator) == 1 && !is.na(iterator) && iterator > 0) iterator else NULL
}

# The most bases a chunk of gsynth.train / gsynth.sample holds: max_chunk_size, by default
# gmax.data.size times the bin size of the iterator, so that the bins of a chunk fit in one
# gextract. Without a fixed bin size the default is one chunk. Under a memory limit of the job the
# bins of total_bases that do not fit together are cut into chunks that num_cores processes hold at
# once.
.gsynth_max_chunk_bases <- function(max_chunk_size, binsize, total_bases = 0, num_cores = NULL) {
    if (!is.null(max_chunk_size)) {
        if (!is.numeric(max_chunk_size) || length(max_chunk_size) != 1 || is.na(max_chunk_size) || max_chunk_size < 1) {
            stop("max_chunk_size must be a positive number of bases", call. = FALSE)
        }
        return(max_chunk_size)
    }
    if (is.null(binsize)) {
        return(Inf)
    }
    max_bases <- .gsynth_max_bins() * binsize
    if (total_bases > max_bases) .gsynth_max_bins(1 / .gsynth_process_budget(num_cores)) * binsize else max_bases
}

# The bins of a chunk whose values gextract holds, with those it was already made of: gmax.data.size, or
# as many as fit under a memory limit of the job, at about 150 bytes each
.gsynth_max_bins <- function(share = 1) {
    if (.process_memory_limit() > 0) .gmax_rows(150, share) else .gmax_data_size()
}

# The processes that gsynth.train / gsynth.sample in chunks run at once: num_cores, by default
# gmax.processes
.gsynth_process_budget <- function(num_cores) {
    if (is.null(num_cores)) {
        num_cores <- getOption("gmax.processes", 1L)
    }
    if (!is.numeric(num_cores) || length(num_cores) != 1 || is.na(num_cores) || num_cores < 1) {
        stop("num_cores must be a positive integer", call. = FALSE)
    }
    as.integer(num_cores)
}

# The number of processes that run n_chunks chunks: one when multitasking is off
.gsynth_num_workers <- function(allow_parallel, num_cores, n_chunks) {
    if (!isTRUE(allow_parallel) || n_chunks <= 1 || !isTRUE(.ggetOption("gmultitasking", TRUE))) {
        return(1L)
    }
    as.integer(max(1, min(.gsynth_process_budget(num_cores), n_chunks)))
}

# The gmax.processes of each of n_workers chunk processes: the budget of .gsynth_process_budget
# shared among them, and at most gmax.processes
.gsynth_worker_processes <- function(num_cores, n_workers) {
    share <- floor(.gsynth_process_budget(num_cores) / n_workers)
    max_processes <- getOption("gmax.processes")
    if (is.numeric(max_processes) && length(max_processes) == 1 && !is.na(max_processes) && max_processes >= 1) {
        share <- min(share, max_processes)
    }
    as.integer(max(1, share))
}

# Whether e is the error misha raises for an interrupt (.gcall turns an interrupt into it)
.gsynth_is_interrupt <- function(e) {
    identical(conditionMessage(e), "Command interrupted!")
}

# The error of chunk `chunk` of gsynth.train: it carries the number of the chunk, so that the
# lowest-numbered failing chunk is reported whichever process ran it
.gsynth_chunk_error <- function(chunk, why) {
    structure(
        class = c("gsynth_chunk_error", "error", "condition"),
        list(message = sprintf("Failed to process chunk %d: %s", chunk, why), call = NULL, chunk = chunk)
    )
}

# fn(item) for each of items, in order: one after the other in this process, or in at most
# n_workers forked processes, each with gmax.processes = worker_processes (multitasking off when
# it is 1), so that their extractions together run at most n_workers * worker_processes
# processes. An error of item i is reported as chunk i either way; with several failures, the
# lowest-numbered chunk. With chunks_of, fn names the chunk of its errors itself (an error of class
# gsynth_chunk_error gives its number), and a process that returned no result is reported by the
# chunks of its item, chunks_of(i). An interrupt is passed on as it is. The random state is the one
# fn found: a chunk that sets its seed does not move the caller's stream, whether it runs here or
# in a forked process.
.gsynth_map_chunks <- function(items, fn, n_workers, chunks_of = NULL, worker_processes = 1L) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) {
        seed_state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    }
    on.exit(
        if (had_seed) {
            assign(".Random.seed", seed_state, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
            rm(".Random.seed", envir = globalenv())
        },
        add = TRUE
    )
    failed <- function(i, why) {
        chunks <- if (is.null(chunks_of)) i else chunks_of(i)
        sprintf("Failed to process chunk%s %s: %s", if (length(chunks) > 1) "s" else "", paste(chunks, collapse = ", "), why)
    }
    if (n_workers <= 1) {
        return(lapply(seq_along(items), function(i) {
            if (!is.null(chunks_of)) {
                return(fn(items[[i]]))
            }
            tryCatch(fn(items[[i]]), error = function(e) {
                if (.gsynth_is_interrupt(e)) {
                    stop(e)
                }
                stop(failed(i, conditionMessage(e)), call. = FALSE)
            })
        }))
    }
    res <- parallel::mclapply(items, function(item) {
        # the options of the forked process, gone with it
        options(gmax.processes = worker_processes)
        if (worker_processes <= 1) {
            options(gmultitasking = FALSE)
        }
        fn(item)
    }, mc.cores = n_workers, mc.preschedule = FALSE)
    # every process has finished: report the lowest-numbered failing chunk
    first_chunk <- Inf
    first_error <- NULL
    for (i in seq_along(res)) {
        if (inherits(res[[i]], "try-error")) {
            cond <- attr(res[[i]], "condition")
            chunk <- if (inherits(cond, "gsynth_chunk_error")) cond$chunk else if (is.null(chunks_of)) i else min(chunks_of(i))
            why <- if (is.null(chunks_of)) failed(i, conditionMessage(cond)) else conditionMessage(cond)
        } else if (is.null(res[[i]])) {
            chunk <- if (is.null(chunks_of)) i else min(chunks_of(i))
            why <- failed(i, "the process returned no result")
        } else {
            next
        }
        if (chunk < first_chunk) {
            first_chunk <- chunk
            first_error <- why
        }
    }
    if (!is.null(first_error)) {
        stop(first_error, call. = FALSE)
    }
    res
}

# output_path as the C++ sampler opens it: R's file functions expand a leading "~" (and file()
# reads "stdin" as the standard input), which the sampler does not, so a relative path is given
# as "./path"
.gsynth_literal_path <- function(output_path) {
    if (startsWith(output_path, "/")) output_path else file.path(".", output_path)
}

# Stops, with the error of the sampler, unless output_path can be written: an existing file (a
# FIFO, a device, or what a symbolic link points to) that is writable, or a new file that can be
# created. Nothing that existed is changed: an existing file is only checked for write
# permission, and a new file (for a dangling symbolic link, its target) is created to find out
# and removed.
.gsynth_check_output_path <- function(output_path) {
    path <- .gsynth_literal_path(output_path)
    ok <- if (file.exists(path)) {
        !dir.exists(path) && file.access(path, 2) == 0
    } else {
        created <- suppressWarnings(file.create(path))
        if (created) {
            # the file the creation made: the target of a symbolic link, not the link
            unlink(normalizePath(path, mustWork = FALSE))
        }
        created
    }
    if (!ok) {
        stop(sprintf("Failed to open output file: %s", output_path), call. = FALSE)
    }
    invisible()
}

# Stops when output_path, or the .fai the FASTA writer puts next to it, is a file of the current
# database: one of its sequence files (for a FASTA genome, the FASTA and its .fai) or its
# chrom_sizes.txt. Files are compared by device and inode, so a link or another spelling of the
# path is caught too. Nothing is opened or changed.
.gsynth_check_not_db_file <- function(output_path, output_format) {
    if (!is.character(output_path) || length(output_path) != 1 || is.na(output_path)) {
        return(invisible())
    }
    path <- .gsynth_literal_path(output_path)
    if (output_format == "fasta") {
        path <- c(path, paste0(path, ".fai"))
    }
    out_ids <- .Call("C_gfile_ids", path, PACKAGE = "misha")
    if (all(is.na(out_ids))) {
        return(invisible())
    }
    groot <- get("GROOT", envir = .misha)
    seq_dir <- file.path(groot, "seq")
    path <- path[!is.na(out_ids)]
    out_ids <- out_ids[!is.na(out_ids)]
    targets <- normalizePath(path, mustWork = FALSE)
    # Outside the sequence directory an output can only be chrom_sizes.txt, the FASTA or index of a
    # FASTA genome, or the target of a sequence file that is a link of the same name. Every file
    # of the sequence directory is compared only for an output in it or with other hard links.
    db_files <- c(file.path(groot, "chrom_sizes.txt"), file.path(seq_dir, unique(c("genome.fa", "genome.fa.fai", basename(path), basename(targets)))))
    in_seq <- startsWith(targets, paste0(normalizePath(seq_dir, mustWork = FALSE), "/"))
    if (any(in_seq) || any(.Call("C_gfile_nlinks", path, PACKAGE = "misha") > 1, na.rm = TRUE)) {
        db_files <- c(file.path(groot, "chrom_sizes.txt"), list.files(seq_dir, recursive = TRUE, full.names = TRUE, all.files = TRUE))
    }
    hit <- match(out_ids, .Call("C_gfile_ids", db_files, PACKAGE = "misha"))
    hit <- hit[!is.na(hit)]
    if (length(hit)) {
        db_file <- db_files[hit[1]]
        if (nzchar(Sys.readlink(db_file))) {
            db_file <- normalizePath(db_file)
        }
        stop(sprintf("Cannot write the output to %s: it would overwrite %s, a file of the current database", output_path, db_file), call. = FALSE)
    }
    invisible()
}

# The bins of .gsynth_extract_bins for rows without iterator intervals
.gsynth_no_bins <- function() {
    list(flat = integer(0), chromid = integer(0), start = integer(0), end = integer(0), ivid = integer(0))
}

# The flat bin of each iterator bin of the rows of intervals: gextract of exprs, in calls of at most
# gmax.data.size bins when the iterator has a fixed bin size (a row of more bins is cut at
# multiples of the bin size, which leaves its bins as they are). to_flat turns the values of a call
# into flat bin indices (1-based, NA outside the bins). A list of flat, chromid (0-based, in
# chrom_key), start, end and ivid (the row of intervals, 0-based) of the bins; NULL without bins.
.gsynth_extract_bins <- function(exprs, intervals, iterator, binsize, to_flat, chrom_key = NULL) {
    bins_of <- function(data, row) {
        if (is.null(data) || !nrow(data)) {
            return(NULL)
        }
        list(
            flat = to_flat(data),
            chromid = if (!is.null(chrom_key)) match(as.character(data$chrom), chrom_key) - 1L,
            start = as.integer(data$start),
            end = as.integer(data$end),
            ivid = as.integer(row[data$intervalID]) - 1L
        )
    }

    max_bins <- .gsynth_max_bins()
    if (is.null(binsize) || !is.finite(max_bins) || !nrow(intervals) ||
        sum(.gsynth_row_bases(intervals, binsize)) / binsize <= max_bins) {
        data <- gextract(exprs, intervals = intervals, iterator = iterator)
        return(bins_of(data, seq_len(nrow(intervals))))
    }

    # rows cut into parts of at most max_bins bins, at multiples of the bin size
    step <- max(1, floor(max_bins)) * binsize
    cuts <- lapply(seq_len(nrow(intervals)), function(i) {
        s <- intervals$start[i]
        e <- intervals$end[i]
        first <- (s %/% binsize) * binsize + step
        inner <- if (first < e) seq(first, e, by = step) else numeric(0)
        inner <- inner[inner > s & inner < e]
        data.frame(start = c(s, inner), end = c(inner, e))
    })
    parent <- rep(seq_len(nrow(intervals)), vapply(cuts, nrow, integer(1)))
    rows <- data.frame(chrom = intervals$chrom[parent], do.call(rbind, cuts))
    parts <- lapply(.gsynth_chunk_rows(.gsynth_row_bases(rows, binsize), step), function(idx) {
        bins_of(gextract(exprs, intervals = rows[idx, , drop = FALSE], iterator = iterator), parent[idx])
    })
    parts <- parts[!vapply(parts, is.null, logical(1))]
    if (!length(parts)) {
        return(NULL)
    }
    fields <- c("flat", "chromid", "start", "end", "ivid")
    stats::setNames(lapply(fields, function(f) unlist(lapply(parts, `[[`, f), use.names = FALSE)), fields)
}

# A connection to path opened for writing with the umask of the C++ sampler (07), so that a new file
# gets the mode it would get from the sampler; NULL when it cannot be opened
.gsynth_open_output <- function(path, mode) {
    old <- Sys.umask("007")
    on.exit(Sys.umask(old), add = TRUE)
    suppressWarnings(tryCatch(file(path, mode), error = function(e) NULL))
}

# Closes a connection that this process wrote, and stops naming path if the last write failed
.gsynth_close_written <- function(con, path) {
    why <- ""
    status <- withCallingHandlers(close(con), warning = function(w) {
        why <<- conditionMessage(w)
        invokeRestart("muffleWarning")
    })
    if (nzchar(why) || (!is.null(status) && status != 0)) {
        stop(sprintf("Failed to write %s: %s", path, why), call. = FALSE)
    }
    invisible()
}

# Writes the chunk files of a gsynth output to output_path one after the other, byte for byte, through
# one connection opened once (a FIFO or a device included; a symbolic link is written through), and
# for FASTA its .fai index, when every chunk wrote one; removes the chunk files. temp_files: the
# result of each chunk, the path of its file or a try-error.
.gsynth_combine_chunk_files <- function(temp_files, output_path, output_format) {
    # Remove the chunk files, and the .fai index the FASTA writer puts next to each, however
    # this ends
    chunk_files <- unlist(temp_files[vapply(temp_files, function(f) is.character(f) && !inherits(f, "try-error"), logical(1))])
    on.exit(unlink(c(chunk_files, paste0(chunk_files, ".fai"))), add = TRUE)

    for (i in seq_along(temp_files)) {
        temp_file <- temp_files[[i]]
        if (inherits(temp_file, "try-error") || !is.character(temp_file) || length(temp_file) != 1 || !file.exists(temp_file)) {
            why <- if (inherits(temp_file, "try-error")) paste(":", conditionMessage(attr(temp_file, "condition"))) else ""
            stop(sprintf("Failed to generate chunk %d%s", i, why), call. = FALSE)
        }
    }

    # Combine results in order, byte for byte
    message("Combining results...")
    path <- .gsynth_literal_path(output_path)
    out <- .gsynth_open_output(path, "wb")
    if (is.null(out)) {
        stop(sprintf("Failed to open output file: %s", output_path), call. = FALSE)
    }
    out_open <- TRUE
    on.exit(if (out_open) close(out), add = TRUE)
    # opening truncated the output, so unless the combine finishes, the .fai of an earlier file
    # is removed (as in one chunk, not a .fai that could not be opened for writing)
    keep_fai <- FALSE
    on.exit(if (!keep_fai && output_format == "fasta") unlink(paste0(path, ".fai")), add = TRUE)
    fai_lines <- character(0)
    has_fai <- output_format == "fasta"
    offset <- 0
    for (temp_file in chunk_files) {
        if (has_fai) {
            chunk_fai <- paste0(temp_file, ".fai")
            if (file.exists(chunk_fai)) {
                # the offset of each record moves by the bytes written before its chunk
                fields <- strsplit(readLines(chunk_fai), "\t", fixed = TRUE)
                fai_lines <- c(fai_lines, vapply(fields, function(f) {
                    paste(c(f[1], f[2], sprintf("%.0f", as.numeric(f[3]) + offset), f[4:5]), collapse = "\t")
                }, character(1)))
            } else {
                has_fai <- FALSE
            }
        }
        input <- file(temp_file, "rb")
        tryCatch(
            repeat {
                bytes <- readBin(input, "raw", 1048576L)
                if (!length(bytes)) {
                    break
                }
                # a short write is only a warning of writeBin
                withCallingHandlers(writeBin(bytes, out), warning = function(w) {
                    stop(sprintf("Failed to write %s: %s", output_path, conditionMessage(w)), call. = FALSE)
                })
            },
            finally = close(input)
        )
        offset <- offset + file.size(temp_file)
    }
    out_open <- FALSE
    .gsynth_close_written(out, output_path)

    if (output_format == "fasta") {
        fai_path <- paste0(path, ".fai")
        if (has_fai) {
            fai <- .gsynth_open_output(fai_path, "w")
            if (is.null(fai)) {
                keep_fai <- TRUE
                stop(sprintf("Failed to open .fai file for writing: %s.fai", output_path), call. = FALSE)
            }
            writeLines(fai_lines, fai)
            .gsynth_close_written(fai, paste0(output_path, ".fai"))
        } else {
            # an index of an earlier file would not match this one
            unlink(fai_path)
        }
    }
    keep_fai <- TRUE

    invisible(NULL)
}

#' Process large genomes in parallel chunks
#'
#' Internal helper function that extracts the common parallel processing pattern
#' from gsynth functions. Handles both file and vector output modes.
#'
#' @param intervals Genomic intervals to process
#' @param output_format Output format: "misha" (binary), "fasta" (text), or "vector"
#' @param output_path Path to output file (ignored for vector mode)
#' @param process_chunk_fn Function to process each chunk. Should accept:
#'   \itemize{
#'     \item chunk_interval: Single-row intervals data frame
#'     \item chunk_index: Integer index of the chunk (1-based)
#'     \item chunk_seed: Optional seed for this chunk (if seed provided)
#'     \item ...: Additional arguments passed through
#'   }
#'   For file output, should return path to temp file.
#'   For vector output, should return character vector.
#' @param max_chunk_size Maximum total bases before triggering parallel processing
#' @param seed Optional seed for reproducible chunk seeds
#' @param ... Additional arguments passed to process_chunk_fn
#'
#' @return NULL if parallel processing not needed (see .gsynth_use_parallel).
#'         For file output: invisible(NULL) after writing combined file (and, for
#'         FASTA, its .fai index when every chunk wrote one).
#'         For vector output: Character vector of combined results.
#'
#' @noRd
.gsynth_process_parallel <- function(intervals,
                                     output_format,
                                     output_path,
                                     process_chunk_fn,
                                     max_chunk_size = .GSYNTH_MAX_CHUNK_SIZE,
                                     seed = NULL,
                                     ...) {
    # Return NULL if genome is small enough to process normally
    if (!.gsynth_use_parallel(intervals, max_chunk_size)) {
        return(NULL)
    }
    total_bases <- sum(intervals$end - intervals$start)

    # Number of chunks = number of intervals (one per row)
    n_chunks <- nrow(intervals)

    message(sprintf(
        "Large genome detected (%s bases). Processing %d chunks in parallel...",
        format(total_bases, big.mark = ","), n_chunks
    ))

    # Determine number of cores to use
    n_cores <- min(getOption("gmax.processes", 1L), n_chunks)
    message(sprintf("Using %d cores for parallel processing", n_cores))

    # Generate reproducible seeds for each chunk if seed is provided
    chunk_seeds <- if (!is.null(seed)) {
        set.seed(seed)
        sample.int(.Machine$integer.max, n_chunks)
    } else {
        rep(NA, n_chunks)
    }

    # Capture extra arguments
    extra_args <- list(...)

    if (output_format == "vector") {
        # Vector output mode: process chunks and combine results
        all_results <- parallel::mclapply(seq_len(n_chunks), function(i) {
            chunk_interval <- intervals[i, , drop = FALSE]
            chunk_seed <- if (!is.na(chunk_seeds[i])) chunk_seeds[i] else NULL

            # Call process function with all arguments
            do.call(process_chunk_fn, c(
                list(
                    chunk_interval = chunk_interval,
                    chunk_index = i,
                    chunk_seed = chunk_seed
                ),
                extra_args
            ))
        }, mc.cores = n_cores, mc.preschedule = FALSE)

        for (i in seq_along(all_results)) {
            res <- all_results[[i]]
            if (inherits(res, "try-error")) {
                stop(sprintf("Failed to generate chunk %d: %s", i, conditionMessage(attr(res, "condition"))), call. = FALSE)
            } else if (is.null(res)) {
                stop(sprintf("Failed to generate chunk %d: the process returned no result", i), call. = FALSE)
            }
        }

        # Combine vector results
        result <- unlist(all_results)
        return(result)
    }

    # File output mode: process to temp files and combine
    temp_files <- parallel::mclapply(seq_len(n_chunks), function(i) {
        chunk_interval <- intervals[i, , drop = FALSE]
        chunk_seed <- if (!is.na(chunk_seeds[i])) chunk_seeds[i] else NULL

        # Call process function with all arguments
        do.call(process_chunk_fn, c(
            list(
                chunk_interval = chunk_interval,
                chunk_index = i,
                chunk_seed = chunk_seed
            ),
            extra_args
        ))
    }, mc.cores = n_cores, mc.preschedule = FALSE)

    .gsynth_combine_chunk_files(temp_files, output_path, output_format)
}

#' Create a bin mapping from value-based merge specifications
#'
#' Converts value-based bin merge specifications into a bin_map named vector
#' that can be used with \code{\link{gsynth.train}}. This allows you to
#' specify merges using actual track values rather than bin indices.
#'
#' @param breaks Numeric vector of bin boundaries (same as used in
#'        \code{\link{gsynth.train}})
#' @param merge_ranges List of merge specifications. Each specification is a
#'        named list with:
#'   \describe{
#'     \item{from}{Numeric vector of length 2 \code{c(min, max)} defining the
#'           source value range to merge. Use \code{-Inf} or \code{Inf} for
#'           open-ended ranges. Can also be a single number (shorthand for
#'           \code{c(value, Inf)}).}
#'     \item{to}{Numeric vector of length 2 \code{c(min, max)} defining the
#'           target bin that source bins should map to. Must match an existing
#'           bin defined by \code{breaks}.}
#'   }
#'
#' @return A named vector (bin_map) compatible with \code{bin_map} parameter
#'         in \code{\link{gsynth.train}}. The names are source bin indices
#'         (1-based), and values are target bin indices (1-based).
#'
#' @examples
#' # Define breaks for GC content [0, 1] in 0.025 increments
#' breaks <- seq(0, 1, 0.025)
#'
#' # Merge all GC content above 70% (0.7) into the bin (0.675, 0.7]
#' bin_map <- gsynth.bin_map(
#'     breaks = breaks,
#'     merge_ranges = list(
#'         list(from = 0.7, to = c(0.675, 0.7))
#'     )
#' )
#'
#' # Multiple merges: merge low GC (< 0.3) and high GC (> 0.7) into middle bins
#' bin_map2 <- gsynth.bin_map(
#'     breaks = breaks,
#'     merge_ranges = list(
#'         list(from = c(-Inf, 0.3), to = c(0.4, 0.425)), # low GC -> (0.4, 0.425]
#'         list(from = 0.7, to = c(0.675, 0.7)) # high GC -> (0.675, 0.7]
#'     )
#' )
#'
#' @seealso \code{\link{gsynth.train}}, \code{\link{gsynth.cell_merge}},
#'          \code{\link{gsynth.sample}}
#' @export
gsynth.bin_map <- function(breaks, merge_ranges = NULL) {
    if (!is.numeric(breaks) || length(breaks) < 2) {
        stop("breaks must be a numeric vector with at least 2 elements", call. = FALSE)
    }
    breaks <- sort(breaks)
    num_bins <- length(breaks) - 1

    # Start with identity mapping
    bin_map_vec <- seq_len(num_bins)
    names(bin_map_vec) <- as.character(bin_map_vec)

    if (is.null(merge_ranges) || length(merge_ranges) == 0) {
        return(bin_map_vec)
    }

    # Find target bin indices for each target range
    find_bin_for_range <- function(range) {
        # range should be c(min, max)
        if (length(range) != 2) {
            stop("'to' range must be a vector of length 2: c(min, max)", call. = FALSE)
        }
        min_val <- range[1]
        max_val <- range[2]

        # Find which bin this range corresponds to
        # Bins are [breaks[i], breaks[i+1]) for i=1..num_bins, except last is closed
        for (i in seq_len(num_bins)) {
            bin_min <- breaks[i]
            bin_max <- breaks[i + 1]
            # Check if the range matches this bin (within tolerance)
            if (abs(min_val - bin_min) < 1e-10 && abs(max_val - bin_max) < 1e-10) {
                return(i)
            }
        }
        stop(sprintf(
            "Target range [%.6f, %.6f] does not match any bin defined by breaks",
            min_val, max_val
        ), call. = FALSE)
    }

    # Process each merge specification
    for (spec in merge_ranges) {
        if (!is.list(spec) || !("from" %in% names(spec)) || !("to" %in% names(spec))) {
            stop("Each merge specification must be a list with 'from' and 'to' elements", call. = FALSE)
        }

        from_range <- spec$from
        to_range <- spec$to

        # Handle shorthand: single number means [value, Inf)
        if (length(from_range) == 1 && is.numeric(from_range)) {
            from_range <- c(from_range, Inf)
        }

        if (length(from_range) != 2) {
            stop("'from' must be a vector of length 1 or 2", call. = FALSE)
        }

        from_min <- from_range[1]
        from_max <- from_range[2]

        # Find target bin index
        target_bin <- find_bin_for_range(to_range)

        # Find all source bins whose center is in from_range and map them to target_bin
        for (i in seq_len(num_bins)) {
            bin_min <- breaks[i]
            bin_max <- breaks[i + 1]
            bin_center <- (bin_min + bin_max) / 2

            # Check if bin center is within from_range
            # Handle Inf/-Inf by treating them as always true for that bound
            in_range <- TRUE
            if (is.finite(from_min)) {
                in_range <- in_range && (bin_center >= from_min)
            }
            if (is.finite(from_max)) {
                in_range <- in_range && (bin_center <= from_max)
            }

            if (in_range) {
                bin_map_vec[i] <- target_bin
            }
        }
    }

    # Return as named vector (source -> target)
    result <- as.integer(bin_map_vec)
    names(result) <- as.character(seq_len(num_bins))
    result
}

#' Resolve a cell-level merge specification into flat bin indices
#'
#' Unlike \code{\link{gsynth.bin_map}}, which merges bins independently along
#' each dimension, \code{gsynth.cell_merge} resolves per-\emph{joint-cell}
#' redirects: each entry redirects one specific training cell (identified by
#' its per-dimension values) to another specific training cell. This lets
#' callers redirect arbitrary cells whose Cartesian position cannot be
#' expressed via per-axis merges (e.g., \dQuote{cell (GC=0.725, CG=0.05) -->
#' cell (GC=0.70, CG=0.08)}).
#'
#' This function is primarily a utility for inspecting / debugging what
#' \code{\link{gsynth.sample}} will do when invoked with the \code{cell_merge}
#' argument. It returns a data frame describing, for every entry, the resolved
#' source and target cells in both per-dimension-bin and flat-bin space.
#'
#' @param model A \code{gsynth.model} object from \code{\link{gsynth.train}}.
#' @param cell_merge A list of redirect specifications. Each entry is a named
#'        list with:
#'   \describe{
#'     \item{from}{Numeric vector of length \code{n_dims}; one representative
#'           value per dimension that identifies the \emph{source} cell.}
#'     \item{to}{Numeric vector of length \code{n_dims}; one representative
#'           value per dimension that identifies the \emph{target} cell.}
#'   }
#'   A single data frame with columns \code{from_1, from_2, ..., to_1, to_2,
#'   ...} is also accepted and converted internally.
#' @param bin_merge Optional sampling-time bin merge specification (same format
#'        as in \code{\link{gsynth.sample}}). When supplied, source and target
#'        per-dimension bin indices are remapped through the resulting
#'        per-axis maps before being combined into flat indices, so that cell
#'        values reference post-bin_merge cells.
#'
#' @return A data frame with one row per \code{cell_merge} entry and columns:
#'   \itemize{
#'     \item \code{from_<d>}, \code{to_<d>} for each dimension \code{d}:
#'           1-based bin index after any bin_merge remapping.
#'     \item \code{source_flat}, \code{target_flat}: 1-based flat bin index
#'           into \code{model$model_data$cdf}.
#'   }
#'
#' @examples
#' \dontrun{
#' # Resolve a redirect table before handing it to gsynth.sample:
#' redirects <- list(
#'     list(from = c(0.725, 0.05), to = c(0.70, 0.08)),
#'     list(from = c(0.75, 0.06), to = c(0.70, 0.08))
#' )
#' resolved <- gsynth.cell_merge(model, redirects)
#' print(resolved)
#'
#' gsynth.sample(model, "out.fa",
#'     output_format = "fasta",
#'     cell_merge = redirects
#' )
#' }
#'
#' @seealso \code{\link{gsynth.bin_map}}, \code{\link{gsynth.sample}}
#' @export
gsynth.cell_merge <- function(model, cell_merge, bin_merge = NULL) {
    if (!inherits(model, "gsynth.model")) {
        stop("model must be a gsynth.model object", call. = FALSE)
    }
    n_dims <- model$n_dims
    if (is.null(n_dims) || n_dims < 1) {
        stop("cell_merge requires a stratified model (n_dims >= 1)", call. = FALSE)
    }

    cell_merge <- .cell_merge_normalize(cell_merge, n_dims)
    n_entries <- length(cell_merge)
    if (n_entries == 0) {
        return(.cell_merge_empty_result(n_dims))
    }

    sample_bin_maps <- .cell_merge_sample_bin_maps(model, bin_merge)
    dim_sizes <- model$dim_sizes

    source_dims <- matrix(NA_integer_, nrow = n_entries, ncol = n_dims)
    target_dims <- matrix(NA_integer_, nrow = n_entries, ncol = n_dims)

    for (d in seq_len(n_dims)) {
        spec <- model$dim_specs[[d]]
        breaks <- spec$breaks
        num_bins <- spec$num_bins

        from_vals <- vapply(cell_merge, function(e) as.numeric(e$from[d]), numeric(1))
        to_vals <- vapply(cell_merge, function(e) as.numeric(e$to[d]), numeric(1))

        from_bins <- findInterval(from_vals, breaks, rightmost.closed = TRUE)
        to_bins <- findInterval(to_vals, breaks, rightmost.closed = TRUE)

        bad_from <- from_bins < 1 | from_bins > num_bins | is.na(from_bins)
        bad_to <- to_bins < 1 | to_bins > num_bins | is.na(to_bins)
        if (any(bad_from)) {
            stop(sprintf(
                "cell_merge: 'from' values out of range in dimension %d (entries %s)",
                d, paste(which(bad_from), collapse = ", ")
            ), call. = FALSE)
        }
        if (any(bad_to)) {
            stop(sprintf(
                "cell_merge: 'to' values out of range in dimension %d (entries %s)",
                d, paste(which(bad_to), collapse = ", ")
            ), call. = FALSE)
        }

        # Remap through sample-time bin_map so cell coordinates reference
        # post-bin_merge training cells (the cells whose CDFs actually exist).
        source_dims[, d] <- sample_bin_maps[[d]][from_bins]
        target_dims[, d] <- sample_bin_maps[[d]][to_bins]
    }

    source_flat <- .compute_flat_indices(source_dims, dim_sizes)
    target_flat <- .compute_flat_indices(target_dims, dim_sizes)

    resolved <- data.frame(
        source_flat = as.integer(source_flat),
        target_flat = as.integer(target_flat),
        stringsAsFactors = FALSE
    )
    for (d in seq_len(n_dims)) {
        resolved[[paste0("from_", d)]] <- as.integer(source_dims[, d])
        resolved[[paste0("to_", d)]] <- as.integer(target_dims[, d])
    }
    attr(resolved, "n_dims") <- n_dims
    resolved
}

# --- cell_merge helpers ------------------------------------------------------

# Normalize user input into a list-of-lists with $from and $to numeric vectors
# of length n_dims.
.cell_merge_normalize <- function(cell_merge, n_dims) {
    if (is.null(cell_merge) || (is.list(cell_merge) && length(cell_merge) == 0)) {
        return(list())
    }

    if (is.data.frame(cell_merge)) {
        from_cols <- paste0("from_", seq_len(n_dims))
        to_cols <- paste0("to_", seq_len(n_dims))
        missing_cols <- setdiff(c(from_cols, to_cols), colnames(cell_merge))
        if (length(missing_cols) > 0) {
            stop(sprintf(
                "cell_merge data frame missing required columns: %s",
                paste(missing_cols, collapse = ", ")
            ), call. = FALSE)
        }
        cell_merge <- lapply(seq_len(nrow(cell_merge)), function(i) {
            list(
                from = as.numeric(unlist(cell_merge[i, from_cols])),
                to   = as.numeric(unlist(cell_merge[i, to_cols]))
            )
        })
    }

    if (!is.list(cell_merge)) {
        stop("cell_merge must be a list of entries or a data frame", call. = FALSE)
    }

    for (i in seq_along(cell_merge)) {
        entry <- cell_merge[[i]]
        if (!is.list(entry) || !all(c("from", "to") %in% names(entry))) {
            stop(sprintf(
                "cell_merge entry %d must be a list with 'from' and 'to' elements",
                i
            ), call. = FALSE)
        }
        if (length(entry$from) != n_dims || length(entry$to) != n_dims) {
            stop(sprintf(
                "cell_merge entry %d: 'from' and 'to' must each have length %d (n_dims)",
                i, n_dims
            ), call. = FALSE)
        }
    }
    cell_merge
}

# Empty resolved result with the right columns (for zero-entry input).
.cell_merge_empty_result <- function(n_dims) {
    resolved <- data.frame(
        source_flat = integer(0),
        target_flat = integer(0),
        stringsAsFactors = FALSE
    )
    for (d in seq_len(n_dims)) {
        resolved[[paste0("from_", d)]] <- integer(0)
        resolved[[paste0("to_", d)]] <- integer(0)
    }
    attr(resolved, "n_dims") <- n_dims
    resolved
}

# Compute sample-time per-dim bin_maps from a (possibly NULL) bin_merge spec.
# Falls back to training-time bin_map for dimensions not overridden. This
# duplicates the logic inside gsynth.sample() so gsynth.cell_merge() can be
# called standalone and still see the same remapping.
.cell_merge_sample_bin_maps <- function(model, bin_merge) {
    n_dims <- model$n_dims
    out <- vector("list", n_dims)
    if (!is.null(bin_merge)) {
        if (!is.list(bin_merge) || length(bin_merge) != n_dims) {
            stop(sprintf(
                "bin_merge must be a list with %d elements (one per dimension)",
                n_dims
            ), call. = FALSE)
        }
    }
    for (d in seq_len(n_dims)) {
        spec <- model$dim_specs[[d]]
        dim_merge <- if (is.null(bin_merge)) NULL else bin_merge[[d]]
        if (is.null(dim_merge)) {
            out[[d]] <- spec$bin_map
        } else {
            bin_map_result <- gsynth.bin_map(spec$breaks, dim_merge)
            new_bin_map <- seq_len(spec$num_bins)
            for (j in seq_along(bin_map_result)) {
                src_bin <- as.integer(names(bin_map_result)[j])
                tgt_bin <- as.integer(bin_map_result[j])
                if (!is.na(src_bin) && !is.na(tgt_bin) &&
                    src_bin >= 1 && src_bin <= spec$num_bins &&
                    tgt_bin >= 1 && tgt_bin <= spec$num_bins) {
                    new_bin_map[src_bin] <- tgt_bin
                }
            }
            out[[d]] <- as.integer(new_bin_map)
        }
    }
    out
}

#' Forbid a k-mer pattern in a trained gsynth model
#'
#' Returns a new \code{gsynth.model} whose samples are guaranteed not to contain
#' \code{pattern} as a substring (subject to the seeding caveat below).
#' Analytically equivalent to rejection sampling the output, implemented by
#' zeroing every transition that would produce the pattern and renormalizing
#' per state-row.
#'
#' Useful for building CpG-null, motif-null, or repeat-class-null synthetic
#' backgrounds from a standard \code{gsynth.train()} model without retraining.
#'
#' @param model A \code{gsynth.model} from \code{\link{gsynth.train}}.
#' @param pattern Character scalar, uppercase DNA (\code{ACGT} only), with
#'        \code{nchar(pattern) <= model$k + 1}. Patterns longer than one
#'        transition cannot be forbidden locally and error.
#' @param check Logical. If \code{TRUE} (default), print a short summary of how
#'        many transitions and how many bins were affected.
#'
#' @details
#' \strong{Seeding caveat.} \code{\link{gsynth.sample}} initializes the first
#' \code{k} bases of each sampling interval without a context, so those
#' seed bases may themselves contain \code{pattern}. If the seed lands on a
#' state k-mer that already contains \code{pattern} as a substring, every
#' possible next base would extend that occurrence and thus be forbidden; such
#' "trapped" states fall back to uniform sampling (not the forbid'd CDF) until
#' the pattern slides out of the state window. The guarantee applies to the
#' Markov-sampled bases downstream of the trap-escape window, not to the first
#' few bases of the interval. Expected residual per interval is small but
#' nonzero; for strict pattern-free output, pass \code{mask_copy} to
#' \code{\link{gsynth.sample}} to seed from a known pattern-free reference, or
#' scrub residuals after sampling.
#'
#' @return A new \code{gsynth.model} with modified \code{model_data$counts} and
#'         \code{model_data$cdf}. The original model is not mutated.
#'
#' @examples
#' \dontrun{
#' # CpG-null synthetic background: train on the genome, then forbid CG.
#' model <- gsynth.train(
#'     list(expr = "gc_vt", breaks = seq(0, 1, 0.05)),
#'     intervals = gintervals.all(),
#'     iterator = 200
#' )
#' model_no_cg <- gsynth.forbid_kmer(model, "CG")
#' seqs <- gsynth.sample(model_no_cg,
#'     output_format = "vector",
#'     intervals = some_regions, seed = 42
#' )
#'
#' # Motif-null background: forbid a 4-mer TF consensus substring.
#' model_no_ebox <- gsynth.forbid_kmer(model, "CACG")
#' }
#'
#' @seealso \code{\link{gsynth.sample}}, \code{\link{gsynth.train}}
#' @export
gsynth.forbid_kmer <- function(model, pattern, check = TRUE) {
    if (!inherits(model, "gsynth.model")) {
        stop("model must be a gsynth.model object", call. = FALSE)
    }
    if (!is.character(pattern) || length(pattern) != 1L || is.na(pattern)) {
        stop("pattern must be a single non-NA character string", call. = FALSE)
    }
    pattern <- toupper(pattern)
    if (!grepl("^[ACGT]+$", pattern)) {
        stop("pattern must be non-empty DNA over ACGT (got: '", pattern, "')",
            call. = FALSE
        )
    }
    L <- nchar(pattern)
    k <- if (is.null(model$k)) 5L else as.integer(model$k)
    if (L > k + 1L) {
        stop(sprintf(
            "pattern length %d exceeds model$k + 1 = %d; cannot forbid a pattern longer than a single transition",
            L, k + 1L
        ), call. = FALSE)
    }

    base_map <- c(A = 0L, C = 1L, G = 2L, T = 3L)
    pat_vec <- unname(base_map[strsplit(pattern, "")[[1]]])
    n_states <- 4L^k

    # flag_mat[state + 1, next + 1] = TRUE iff the (k+1)-mer formed by
    # concatenating the k-mer state with `next` contains `pattern` as any
    # L-length substring. Layout matches the counts/cdf matrices (row=state,
    # col=next).
    flag_mat <- matrix(FALSE, nrow = n_states, ncol = 4L)
    n_windows <- k + 2L - L # number of L-length windows inside a (k+1)-mer
    for (state in 0L:(n_states - 1L)) {
        state_bases <- integer(k)
        tmp <- state
        for (i in k:1L) {
            state_bases[i] <- tmp %% 4L
            tmp <- tmp %/% 4L
        }
        for (next_base in 0L:3L) {
            bases <- c(state_bases, next_base)
            hit <- FALSE
            for (start in seq_len(n_windows)) {
                if (all(bases[start:(start + L - 1L)] == pat_vec)) {
                    hit <- TRUE
                    break
                }
            }
            flag_mat[state + 1L, next_base + 1L] <- hit
        }
    }

    # Precompute per-state legal-next masks for empty-row fallback.
    legal_next <- !flag_mat

    # Any state whose k-mer already contains `pattern` as a substring has no
    # legal next base (every extension still contains the pattern). Such a
    # state is unreachable from a pattern-free Markov walk but IS reachable
    # via the seeding step in gsynth.sample (see seeding caveat
    # above). Fall back to uniform over all 4 bases so the chain can eventually
    # slide the pattern out of the k-mer state window.
    trapped_state <- rowSums(legal_next) == 0L

    out <- model
    out_counts <- model$model_data$counts
    out_cdf <- model$model_data$cdf

    n_zeroed_cells <- 0L
    n_affected_bins <- 0L
    n_empty_rows <- 0L

    for (b in seq_along(out_counts)) {
        co <- out_counts[[b]]
        if (is.null(co) || all(is.na(co))) next
        zeroed_here <- sum(flag_mat & co != 0)
        if (zeroed_here > 0L) {
            n_affected_bins <- n_affected_bins + 1L
            n_zeroed_cells <- n_zeroed_cells + zeroed_here
        }
        co[flag_mat] <- 0

        rs <- rowSums(co)
        probs <- co
        nz <- rs > 0
        probs[nz, ] <- co[nz, ] / rs[nz]
        zr <- which(!nz)
        if (length(zr) > 0L) {
            n_empty_rows <- n_empty_rows + length(zr)
            for (r in zr) {
                if (trapped_state[r]) {
                    # State already contains pattern (seeding residual). Use
                    # uniform to let the chain escape the pattern window.
                    probs[r, ] <- 0.25
                } else {
                    legal <- legal_next[r, ]
                    probs[r, legal] <- 1 / sum(legal)
                    probs[r, !legal] <- 0
                }
            }
        }

        new_cdf <- t(apply(probs, 1L, cumsum))
        new_cdf[, 4L] <- 1

        out_counts[[b]] <- co
        out_cdf[[b]] <- new_cdf
    }

    out$model_data$counts <- out_counts
    out$model_data$cdf <- out_cdf

    if (isTRUE(check)) {
        message(sprintf(
            "gsynth.forbid_kmer('%s'): zeroed %s transitions across %d bins; %d empty rows used uniform fallback.",
            pattern, format(n_zeroed_cells, big.mark = ","),
            n_affected_bins, n_empty_rows
        ))
    }
    out
}

# Internal: validate the `prior` argument and split into (mode, matrix) for the C kernel.
# Returns a list(mode = <"uniform"|"marginal"|"global"|"explicit">, matrix = NULL or n_bins x 4 numeric).
.gsynth_resolve_prior_arg <- function(prior, total_bins) {
    if (is.null(prior)) {
        return(list(mode = "uniform", matrix = NULL))
    }
    if (is.character(prior) && length(prior) == 1L) {
        if (prior == "marginal") {
            return(list(mode = "marginal", matrix = NULL))
        }
        if (prior == "global") {
            return(list(mode = "global", matrix = NULL))
        }
        if (prior == "uniform") {
            return(list(mode = "uniform", matrix = NULL))
        }
        stop(sprintf(
            "Unknown prior '%s'. Use NULL, 'uniform', 'marginal', 'global', a length-4 numeric, or an n_bins x 4 matrix.",
            prior
        ), call. = FALSE)
    }
    if (is.numeric(prior) && is.null(dim(prior)) && length(prior) == 4L) {
        if (!is.null(names(prior))) {
            ord <- match(c("A", "C", "G", "T"), toupper(names(prior)))
            if (anyNA(ord)) {
                stop("Named numeric prior must have names A, C, G, T", call. = FALSE)
            }
            prior <- prior[ord]
        }
        if (anyNA(prior) || any(prior < 0)) {
            stop("prior must be non-negative and finite", call. = FALSE)
        }
        s <- sum(prior)
        if (s <= 0) stop("prior must sum to > 0", call. = FALSE)
        prior <- prior / s
        mat <- matrix(as.numeric(prior), nrow = total_bins, ncol = 4L, byrow = TRUE)
        return(list(mode = "explicit", matrix = mat))
    }
    if (is.numeric(prior) && length(dim(prior)) == 2L) {
        if (nrow(prior) != total_bins || ncol(prior) != 4L) {
            stop(sprintf(
                "prior matrix must be %d x 4 (got %d x %d)",
                total_bins, nrow(prior), ncol(prior)
            ), call. = FALSE)
        }
        if (anyNA(prior) || any(prior < 0)) {
            stop("prior matrix must be non-negative and contain no NAs", call. = FALSE)
        }
        rs <- rowSums(prior)
        if (any(rs <= 0)) {
            stop("Every row of prior matrix must sum to > 0", call. = FALSE)
        }
        prior <- prior / rs
        return(list(mode = "explicit", matrix = prior))
    }
    stop(
        "prior must be NULL, 'uniform'/'marginal'/'global', a length-4 numeric (optionally named A/C/G/T), or an n_bins x 4 matrix.",
        call. = FALSE
    )
}

#' Train a stratified Markov model from genome sequences
#'
#' Computes a Markov model of order \code{k} (default 5) optionally stratified by
#' bins of one or more track expressions (e.g., GC content and CG dinucleotide
#' frequency). This model can be used to generate synthetic genomes that preserve
#' the k-mer statistics of the original genome within each stratification bin.
#' When called with no dimension specifications, trains a single unstratified model.
#'
#' @param ... Zero or more dimension specifications. Each specification is a list
#'        containing:
#'   \describe{
#'     \item{expr}{Track expression for this dimension (required)}
#'     \item{breaks}{Numeric vector of bin boundaries for this dimension (required)}
#'     \item{bin_merge}{Optional list of merge specifications for merging sparse bins.
#'           Each specification is a named list with 'from' and 'to' elements.}
#'   }
#'   If no dimensions are provided, trains an unstratified model with a single bin.
#' @param mask Optional intervals to exclude from training. A (k+1)-mer that
#'        overlaps the mask does not contribute to k-mer counts, as in
#'        \code{\link{gseq.kmer.dist}}. Can be computed using \code{gscreen()}.
#' @param intervals Genomic intervals to process. If NULL, uses all chromosomes.
#'        Overlapping intervals are unified first, so each position is counted
#'        once; a (k+1)-mer that crosses from an interval into an adjacent one
#'        is not counted.
#' @param iterator Iterator for track evaluation, determines the resolution at which
#'        track values are computed. It is stored in the model
#'        (\code{model$iterator}) and used by \code{\link{gsynth.sample}} and
#'        \code{\link{gsynth.score}}. If NULL, the iterator the dimension
#'        expressions imply is used, and its bin size (that of their dense
#'        tracks) is stored.
#' @param pseudocount Total Dirichlet concentration alpha used in the
#'        smoothed posterior \code{P(a|c,b) = (N + alpha * pi_a(b)) /
#'        (sum_a N + alpha)}. Default is 1.
#' @param min_obs Minimum number of observations ((k+1)-mers) required per bin. Bins
#'        with fewer observations will be marked as NA (not learned) and a warning will
#'        be issued. Default is 0 (no minimum). During sampling, NA bins will fall back
#'        to uniform sampling unless merged via \code{bin_merge}.
#' @param k Integer Markov order (1--10). Default is 5, which models 6-mer
#'        (context of length 5 plus the emitted base) transition probabilities.
#'        Higher values capture longer-range sequence dependencies but require
#'        exponentially more memory (\eqn{4^k} context states).
#' @param prior Per-base Dirichlet prior \eqn{\pi_a(b)}. One of:
#'        \itemize{
#'          \item \code{"marginal"} (default): per-bin empirical base
#'                composition learned from the trainer's own counts
#'                (post bin-merge). Bins with zero observations fall back to
#'                uniform with a warning.
#'          \item \code{"global"}: a single base composition pooled over
#'                all bins, broadcast to every bin.
#'          \item \code{NULL} or \code{"uniform"}: uniform prior
#'                (1/4 per base) -- the pre-5.6.21 fallback.
#'          \item Length-4 numeric (optionally named A, C, G, T):
#'                user-supplied global \eqn{\pi}, broadcast.
#'          \item \code{n_bins x 4} numeric matrix: user-supplied per-bin
#'                \eqn{\pi}.
#'        }
#'        Together with \code{pseudocount}, this defines the Dirichlet
#'        posterior. To reproduce the pre-5.6.21 Laplace-add-one behavior,
#'        pass \code{prior = NULL, pseudocount = 4}.
#' @param allow_parallel Whether several chunks (see \code{max_chunk_size})
#'        are trained in parallel processes. When \code{FALSE} they are trained
#'        one after the other in this process. The model is the same either way.
#'        Parallel processes share \code{num_cores}: each extracts its chunks
#'        with \code{gmax.processes} set to \code{num_cores} divided by the
#'        number of processes (at most \code{gmax.processes}), and with
#'        multitasking off when that is 1. With
#'        \code{options(gmultitasking = FALSE)}, \code{num_cores = 1} or one
#'        chunk, the chunks are also trained one after the other in this process.
#'        Chunks trained in this process are extracted with the session's
#'        \code{gmax.processes} and \code{gmultitasking}, whatever
#'        \code{num_cores} is.
#' @param num_cores The most parallel processes that train chunks at once
#'        (and the most chunks trained at once). Defaults to
#'        \code{getOption("gmax.processes")}. With 1, the chunks are trained in
#'        this process (see \code{allow_parallel}), so their extraction can run
#'        more processes than \code{num_cores}.
#' @param max_chunk_size The most bases a chunk holds. The intervals (after
#'        overlapping ones are unified) are cut, in order, into chunks of
#'        consecutive whole rows of at most \code{max_chunk_size} bases, a row
#'        counting the iterator bins it spans times the bin size (its length
#'        when the iterator is not a bin size); a row of more bases is a chunk
#'        of its own. The counts of the chunks are summed before the model is
#'        computed, so the model does not depend on the chunks. Defaults to
#'        \code{gmax.data.size} times the bin size of the iterator, so that the
#'        track values of a chunk fit in one extraction (a row of more bins is
#'        extracted in parts); without a fixed bin size, one chunk.
#'
#' @details
#' \strong{Strand symmetry:} The training process counts both the forward strand
#' (k+1)-mer and its reverse complement for each position, ensuring strand-symmetric
#' transition probabilities. This means the reported total_kmers is approximately
#' double the number of genomic positions processed.
#'
#' \strong{N bases:} Positions where the (k+1)-mer contains any N (unknown) bases
#' are skipped during training and counted in \code{total_n}. The model only learns
#' from valid A/C/G/T sequences.
#'
#' @return A \code{gsynth.model} object containing:
#'   \describe{
#'     \item{k}{Markov order used for training}
#'     \item{num_kmers}{Number of context states (\eqn{4^k})}
#'     \item{n_dims}{Number of stratification dimensions}
#'     \item{dim_specs}{List of dimension specifications (expr, breaks, num_bins, bin_map)}
#'     \item{dim_sizes}{Vector of bin counts per dimension}
#'     \item{total_bins}{Total number of bins (product of dim_sizes)}
#'     \item{total_kmers}{Total number of valid (k+1)-mers counted}
#'     \item{per_bin_kmers}{Number of (k+1)-mers counted per bin}
#'     \item{total_masked}{Number of positions skipped due to mask}
#'     \item{total_n}{Number of positions skipped due to N bases}
#'     \item{model_data}{Internal model data (counts and CDFs)}
#'   }
#'
#' @examples
#' gdb.init_examples()
#'
#' # Create virtual tracks for stratification
#' gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
#' gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
#' gvtrack.create("cg_frac", NULL, "kmer.frac", kmer = "CG")
#' gvtrack.create("masked_frac", NULL, "masked.frac")
#'
#' # Define repeat mask
#' repeats <- gscreen("masked_frac > 0.5",
#'     intervals = gintervals.all(),
#'     iterator = 100
#' )
#'
#' # Train unstratified model (no stratification)
#' model_0d <- gsynth.train(
#'     mask = repeats,
#'     intervals = gintervals.all(),
#'     iterator = 200
#' )
#'
#' # Train model with 2D stratification (GC content and CG dinucleotide)
#' model <- gsynth.train(
#'     list(
#'         expr = "g_frac + c_frac",
#'         breaks = seq(0, 1, 0.025),
#'         bin_merge = list(list(from = 0.7, to = c(0.675, 0.7)))
#'     ),
#'     list(
#'         expr = "cg_frac",
#'         breaks = c(0, 0.01, 0.02, 0.03, 0.04, 0.2),
#'         bin_merge = list(list(from = 0.04, to = c(0.03, 0.04)))
#'     ),
#'     mask = repeats,
#'     intervals = gintervals.all(),
#'     iterator = 200
#' )
#'
#' @seealso \code{\link{gsynth.sample}}, \code{\link{gsynth.save}},
#'          \code{\link{gsynth.load}}, \code{\link{gsynth.bin_map}}
#' @export
gsynth.train <- function(...,
                         mask = NULL,
                         intervals = NULL,
                         iterator = NULL,
                         pseudocount = 1,
                         min_obs = 0,
                         k = 5L,
                         prior = "marginal",
                         allow_parallel = TRUE,
                         num_cores = NULL,
                         max_chunk_size = NULL) {
    .gcheckroot()

    # Validate k (Markov order)
    if (!is.numeric(k) || length(k) != 1L || is.na(k) || k != as.integer(k) || k < 1L || k > 10L) {
        stop("k must be a single integer between 1 and 10", call. = FALSE)
    }
    k <- as.integer(k)
    num_kmers <- as.integer(4L^k)

    # Capture all dimension specs from ...
    args <- list(...)

    # Allow zero dimensions for unstratified model
    zero_dim_model <- (length(args) == 0)

    # Validate and process each dimension spec
    dim_specs <- list()
    for (i in seq_along(args)) {
        spec <- args[[i]]

        if (!is.list(spec)) {
            stop(sprintf("Dimension %d must be a list", i), call. = FALSE)
        }

        if (!("expr" %in% names(spec))) {
            stop(sprintf("Dimension %d must have an 'expr' element", i), call. = FALSE)
        }

        if (!("breaks" %in% names(spec))) {
            stop(sprintf("Dimension %d must have a 'breaks' element", i), call. = FALSE)
        }

        # Validate breaks
        breaks <- sort(spec$breaks)
        if (!is.numeric(breaks) || length(breaks) < 2) {
            stop(sprintf("Dimension %d breaks must be numeric with at least 2 elements", i),
                call. = FALSE
            )
        }

        num_bins <- length(breaks) - 1

        # Process bin_merge -> bin_map for this dimension
        bin_map <- seq_len(num_bins) # Identity mapping
        if (!is.null(spec$bin_merge)) {
            bin_map_result <- gsynth.bin_map(breaks, spec$bin_merge)
            # Convert from named vector format to integer vector
            for (j in seq_along(bin_map_result)) {
                src_bin <- as.integer(names(bin_map_result)[j])
                tgt_bin <- as.integer(bin_map_result[j])
                if (!is.na(src_bin) && !is.na(tgt_bin) &&
                    src_bin >= 1 && src_bin <= num_bins &&
                    tgt_bin >= 1 && tgt_bin <= num_bins) {
                    bin_map[src_bin] <- tgt_bin
                }
            }
        }

        dim_specs[[i]] <- list(
            expr = spec$expr,
            breaks = breaks,
            num_bins = num_bins,
            bin_map = as.integer(bin_map) # 1-based for R
        )
    }

    # Set up iterator (needed for both 0D and multi-D models)
    .iterator <- do.call(.giterator, list(substitute(iterator)), envir = parent.frame())

    # Get intervals (default to all chromosomes)
    if (is.null(intervals)) {
        intervals <- gintervals.all()
    }
    # A position covered by several intervals is counted once. Touching intervals stay apart:
    # a (k+1)-mer that crosses from one into the next is not counted, as before.
    intervals <- gintervals.canonic(intervals, unify_touching_intervals = FALSE)

    if (zero_dim_model) {
        # Zero-dimensional model: single bin, no stratification. The iterator positions come
        # from a minimal extraction; all of them map to bin 1.
        n_dims <- 0L
        dim_sizes <- integer(0)
        total_bins <- 1L
        exprs <- "1"
        to_flat <- function(track_data) rep(1L, nrow(track_data))
        message("Setting up iterator positions...")
    } else {
        n_dims <- length(dim_specs)
        dim_sizes <- sapply(dim_specs, function(d) d$num_bins)
        total_bins <- prod(dim_sizes)
        exprs <- sapply(dim_specs, function(d) d$expr)
        to_flat <- function(track_data) {
            # per-dimension bin indices (1-based), after the bin mapping of the dimension
            per_dim_indices <- matrix(NA_integer_, nrow = nrow(track_data), ncol = n_dims)
            for (d in seq_len(n_dims)) {
                spec <- dim_specs[[d]]
                track_values <- track_data[[spec$expr]]
                bin_idx <- findInterval(track_values, spec$breaks, rightmost.closed = TRUE)
                bin_idx[bin_idx == 0] <- NA # Values below first break
                bin_idx[bin_idx > spec$num_bins] <- NA # Values above last break

                valid_mask <- !is.na(bin_idx) & bin_idx >= 1 & bin_idx <= spec$num_bins
                if (any(valid_mask)) {
                    bin_idx[valid_mask] <- spec$bin_map[bin_idx[valid_mask]]
                }
                per_dim_indices[, d] <- bin_idx
            }
            .compute_flat_indices(per_dim_indices, dim_sizes)
        }
        message("Extracting track values...")
    }

    # Without an iterator the bins are those the expressions imply (the bin size of their
    # dense tracks): the model keeps that bin size, which gsynth.sample and gsynth.score need
    model_iterator <- .iterator
    if (is.null(.iterator) && !zero_dim_model) {
        model_iterator <- .gcall("C_gsynth_implicit_binsize", exprs, intervals, .misha_env())
    }
    binsize <- .gsynth_binsize(model_iterator)

    # Resolve prior into (mode, matrix) for the C kernel
    prior_resolved <- .gsynth_resolve_prior_arg(prior, total_bins)

    # The C++ code computes num_bins = length(breaks) - 1: breaks that give total_bins bins
    dummy_breaks <- seq(0, total_bins, length.out = total_bins + 1)
    # The bin mapping is applied in R (to_flat): an identity mapping, 0-based, for C++
    bin_map_vec <- seq_len(total_bins) - 1L

    # Use levels() (full chromkey order from gintervals.chrom_sizes) rather than the chroms of the
    # input, so chromids match misha's internal chromkey even when the input is missing chroms
    # that sort earlier in the chromkey
    chrom_key <- levels(gintervals.chrom_sizes(intervals)$chrom)

    no_bins_error <- if (zero_dim_model) {
        "No positions extracted. Check that intervals and iterator are valid."
    } else {
        "No track data extracted. Check that intervals and iterator are valid."
    }
    # The counts of the rows of chunk_intervals, and their model with the given prior. Rows without
    # iterator intervals add nothing; a chunk without any is an error when it is the whole scope.
    train_chunk <- function(chunk_intervals, prior_mode, prior_matrix, whole_scope = FALSE) {
        bins <- .gsynth_extract_bins(exprs, chunk_intervals, .iterator, binsize, to_flat, chrom_key)
        if (is.null(bins)) {
            if (whole_scope) {
                stop(no_bins_error, call. = FALSE)
            }
            bins <- .gsynth_no_bins()
        }
        flat_indices <- bins$flat
        # Handle NA flat indices (convert to -1 for C++)
        flat_indices[is.na(flat_indices)] <- 0L
        flat_indices <- as.integer(flat_indices) - 1L

        res <- .gcall(
            "C_gsynth_train",
            as.integer(match(as.character(chunk_intervals$chrom), chrom_key) - 1L),
            as.integer(chunk_intervals$start),
            as.integer(chunk_intervals$end),
            flat_indices,
            bins$start,
            bins$end,
            bins$chromid,
            as.numeric(dummy_breaks),
            bin_map_vec,
            mask,
            as.numeric(pseudocount),
            as.integer(k),
            as.character(prior_mode),
            prior_matrix,
            .misha_env()
        )
        res$n_bins <- length(flat_indices)
        res
    }

    # Chunks of whole rows: a (k+1)-mer never crosses from one interval into the next, so the
    # summed counts of the chunks are those of all the intervals at once
    chunks <- .gsynth_chunk_rows(
        .gsynth_row_bases(intervals, binsize),
        .gsynth_max_chunk_bases(max_chunk_size, binsize, sum(.gsynth_row_bases(intervals, binsize)), num_cores)
    )
    n_workers <- .gsynth_num_workers(allow_parallel, num_cores, length(chunks))

    if (length(chunks) == 1) {
        message("Training Markov model...")
        result <- train_chunk(intervals, prior_resolved$mode, prior_resolved$matrix, whole_scope = TRUE)
        result$n_bins <- NULL
    } else {
        message(sprintf(
            "Training Markov model on %s bases in %d chunks, %d at a time...",
            format(sum(intervals$end - intervals$start), big.mark = ",", scientific = FALSE), length(chunks), n_workers
        ))
        # each process sums the counts of its chunks as it goes
        groups <- unname(split(seq_along(chunks), (seq_along(chunks) - 1L) %% n_workers))
        sums <- .gsynth_map_chunks(groups, function(group) {
            total <- NULL
            for (ci in group) {
                res <- tryCatch(
                    train_chunk(intervals[chunks[[ci]], , drop = FALSE], "uniform", NULL),
                    error = function(e) {
                        if (.gsynth_is_interrupt(e)) {
                            stop(e)
                        }
                        stop(.gsynth_chunk_error(ci, conditionMessage(e)))
                    }
                )
                part <- list(counts = res$model_data$counts, total_masked = res$total_masked, total_n = res$total_n, n_bins = res$n_bins)
                total <- if (is.null(total)) {
                    part
                } else {
                    list(
                        counts = Map(`+`, total$counts, part$counts),
                        total_masked = total$total_masked + part$total_masked,
                        total_n = total$total_n + part$total_n,
                        n_bins = total$n_bins + part$n_bins
                    )
                }
            }
            total
        }, n_workers, chunks_of = function(i) groups[[i]], worker_processes = .gsynth_worker_processes(num_cores, n_workers))
        if (sum(vapply(sums, `[[`, numeric(1), "n_bins")) == 0) {
            stop(no_bins_error, call. = FALSE)
        }
        counts <- Reduce(function(x, y) Map(`+`, x, y), lapply(sums, `[[`, "counts"))
        result <- .gcall(
            "C_gsynth_train_from_counts",
            counts,
            sum(vapply(sums, `[[`, numeric(1), "total_masked")),
            sum(vapply(sums, `[[`, numeric(1), "total_n")),
            as.numeric(dummy_breaks),
            as.numeric(pseudocount),
            as.integer(k),
            as.character(prior_resolved$mode),
            prior_resolved$matrix,
            .misha_env()
        )
    }
    .iterator <- model_iterator

    # Override C++ result with our multi-dimensional metadata
    result$k <- k
    result$num_kmers <- num_kmers
    result$n_dims <- n_dims
    result$dim_specs <- dim_specs
    result$dim_sizes <- dim_sizes
    result$total_bins <- total_bins
    result$num_bins <- total_bins # For compatibility
    result$iterator <- .iterator

    # Store all breaks for reference
    result$breaks <- NULL # Remove single breaks

    # Store prior on the model (resolved matrix arrives as result$prior from C++)
    result$prior_mode <- prior_resolved$mode
    result$pseudocount <- as.numeric(pseudocount)
    if (!is.null(result$marginal_fallbacks) &&
        result$marginal_fallbacks > 0L) {
        warning(sprintf(
            "%d bin(s) had zero observations; their prior fell back to uniform 1/4.",
            result$marginal_fallbacks
        ), call. = FALSE)
    }

    # Check for sparse bins (fewer than min_obs observations)
    result$min_obs <- min_obs
    sparse_bins <- which(result$per_bin_kmers < min_obs)
    result$sparse_bins <- sparse_bins

    if (length(sparse_bins) > 0) {
        # Mark CDFs for sparse bins as NA
        for (bin_idx in sparse_bins) {
            result$model_data$cdf[[bin_idx]][] <- NA_real_
        }

        # Notify user about sparse bins
        n_sparse <- length(sparse_bins)
        warning(sprintf(
            "%d out of %d bins have fewer than %d observations and are marked as NA.\n%s",
            n_sparse,
            total_bins,
            min_obs,
            "Use bin_merge to merge sparse bins before sampling, or they will use uniform sampling."
        ), call. = FALSE)

        # If we have dimension info, try to identify which dimensions have issues
        if (n_dims > 1 && n_sparse <= 50) {
            # Convert flat indices to per-dimension indices for user reference
            sparse_coords <- matrix(NA_integer_, nrow = n_sparse, ncol = n_dims)
            for (i in seq_along(sparse_bins)) {
                flat_idx <- sparse_bins[i] - 1L # 0-based
                for (d in seq_len(n_dims)) {
                    sparse_coords[i, d] <- (flat_idx %% dim_sizes[d]) + 1L
                    flat_idx <- flat_idx %/% dim_sizes[d]
                }
            }
            colnames(sparse_coords) <- sapply(dim_specs, function(s) s$expr)
            result$sparse_coords <- sparse_coords
        }
    }

    class(result) <- "gsynth.model"

    if (n_dims == 0) {
        message(sprintf(
            "Trained unstratified Markov-%d model: %s %d-mers (no stratification)",
            k, format(result$total_kmers, big.mark = ","), k + 1L
        ))
    } else {
        message(sprintf(
            "Trained Markov-%d model: %s %d-mers across %d bins (%d dimensions)",
            k, format(result$total_kmers, big.mark = ","), k + 1L,
            result$total_bins,
            result$n_dims
        ))
    }

    if (length(sparse_bins) > 0) {
        message(sprintf(
            "  Note: %d bins have < %d observations (marked as NA)",
            length(sparse_bins), min_obs
        ))
    }

    result
}

#' Print summary of a gsynth.model
#'
#' @param x A gsynth.model object
#' @param ... Additional arguments (ignored)
#'
#' @export
print.gsynth.model <- function(x, ...) {
    k <- if (is.null(x$k)) 5L else x$k
    cat(sprintf("Synthetic Genome Markov-%d Model\n", k))
    cat("----------------------------\n")
    cat(sprintf("Markov order (k): %d  [context states: %d]\n", k, 4L^k))

    if (!is.null(x$n_dims) && x$n_dims == 0) {
        # Zero-dimensional (unstratified) model
        cat("Stratification: None (single global model)\n")
        cat(sprintf("Total bins: 1\n"))
    } else if (!is.null(x$n_dims)) {
        # Multi-dimensional model
        cat(sprintf("Dimensions: %d\n", x$n_dims))

        for (d in seq_len(x$n_dims)) {
            spec <- x$dim_specs[[d]]
            cat(sprintf("\n  Dimension %d:\n", d))
            cat(sprintf("    Expression: %s\n", spec$expr))
            cat(sprintf("    Bins: %d\n", spec$num_bins))
            cat(sprintf("    Range: [%.4f, %.4f]\n", min(spec$breaks), max(spec$breaks)))
        }

        cat(sprintf("\nTotal bins: %d (", x$total_bins))
        cat(paste(x$dim_sizes, collapse = " x "))
        cat(")\n")
    } else {
        # Legacy single-dimension model
        cat(sprintf("Expression: %s\n", x$expr))
        cat(sprintf("Number of bins: %d\n", x$num_bins))
    }

    cat(sprintf("Total k-mers: %s\n", format(x$total_kmers, big.mark = ",")))
    cat(sprintf("Masked positions: %s\n", format(x$total_masked, big.mark = ",")))
    cat(sprintf("N positions: %s\n", format(x$total_n, big.mark = ",")))

    if (!is.null(x$prior_mode)) {
        cat(sprintf("Prior: %s", x$prior_mode))
        if (!is.null(x[["prior"]]) && x$prior_mode != "uniform") {
            avg_pi <- colMeans(x[["prior"]])
            cat(sprintf(
                "  (mean pi: A=%.3f C=%.3f G=%.3f T=%.3f)",
                avg_pi[1], avg_pi[2], avg_pi[3], avg_pi[4]
            ))
        }
        cat("\n")
    }
    if (!is.null(x$pseudocount)) {
        cat(sprintf("Pseudocount: %g\n", x$pseudocount))
    }

    # Show per-bin k-mer counts (abbreviated for multi-dimensional)
    if (x$total_bins <= 20) {
        cat("\nPer-bin k-mer counts:\n")
        for (i in seq_along(x$per_bin_kmers)) {
            if (x$per_bin_kmers[i] > 0) {
                sparse_marker <- if (i %in% x$sparse_bins) " (NA - sparse)" else ""
                cat(sprintf(
                    "  Bin %d: %s%s\n",
                    i,
                    format(x$per_bin_kmers[i], big.mark = ","),
                    sparse_marker
                ))
            }
        }
    } else {
        non_empty <- sum(x$per_bin_kmers > 0)
        cat(sprintf("\nNon-empty bins: %d / %d\n", non_empty, x$total_bins))
    }

    # Show sparse bins info
    if (!is.null(x$sparse_bins) && length(x$sparse_bins) > 0) {
        cat(sprintf(
            "\nSparse bins (< %d obs): %d bins marked as NA\n",
            x$min_obs,
            length(x$sparse_bins)
        ))
        if (length(x$sparse_bins) <= 10) {
            cat(sprintf("  Bin indices: %s\n", paste(x$sparse_bins, collapse = ", ")))
        }
    }

    invisible(x)
}

#' Save a gsynth.model to disk in .gsm format
#'
#' Saves a trained Markov model in the cross-platform .gsm format, which
#' consists of a metadata YAML file and raw binary arrays for counts and CDFs.
#' The .gsm format can be stored as a directory (default) or a ZIP archive.
#' The model's iterator (\code{model$iterator}), which \code{\link{gsynth.sample}}
#' and \code{\link{gsynth.score}} use, is saved when it is a bin size.
#' A write that fails is an error and leaves what was at \code{file} as it was.
#'
#' @param model A gsynth.model object from \code{\link{gsynth.train}}
#' @param file Path to save the model (directory or .zip file)
#' @param compress Logical. If \code{TRUE}, save as a ZIP archive. If
#'        \code{FALSE} (default), save as a directory.
#'
#' @return Invisibly returns the file path.
#'
#' @seealso \code{\link{gsynth.load}}, \code{\link{gsynth.train}},
#'          \code{\link{gsynth.convert}}
#' @export
gsynth.save <- function(model, file, compress = FALSE) {
    if (!inherits(model, "gsynth.model")) {
        stop("model must be a gsynth.model object", call. = FALSE)
    }

    total_bins <- model$total_bins
    n_dims <- if (is.null(model$n_dims)) 0L else model$n_dims
    k <- if (is.null(model$k)) 5L else model$k
    num_kmers <- if (is.null(model$num_kmers)) as.integer(4L^k) else model$num_kmers

    # Build dim_specs for YAML
    yaml_dim_specs <- list()
    if (n_dims > 0) {
        for (d in seq_len(n_dims)) {
            spec <- model$dim_specs[[d]]
            bin_map_val <- spec$bin_map
            # Check if bin_map is identity (1:num_bins) — store as null
            if (!is.null(bin_map_val) && length(bin_map_val) == spec$num_bins &&
                all(bin_map_val == seq_len(spec$num_bins))) {
                bin_map_val <- NULL
            }
            yaml_dim_specs[[d]] <- list(
                expr = spec$expr,
                breaks = as.numeric(spec$breaks),
                num_bins = as.integer(spec$num_bins),
                bin_map = if (is.null(bin_map_val)) NULL else as.integer(bin_map_val)
            )
        }
    }

    # Build metadata
    metadata <- list(
        format = "gsynth_model",
        version = if (is.null(model$k) || model$k == 5L) 1L else 2L,
        markov_order = as.integer(if (is.null(model$k)) 5L else model$k),
        n_dims = as.integer(n_dims),
        dim_sizes = if (n_dims > 0) as.integer(model$dim_sizes) else list(),
        total_bins = as.integer(total_bins),
        pseudocount = if (!is.null(model$pseudocount)) as.numeric(model$pseudocount) else 1.0,
        prior_mode = if (!is.null(model[["prior_mode"]])) as.character(model[["prior_mode"]]) else "uniform",
        prior = if (!is.null(model[["prior"]])) {
            apply(model[["prior"]], 1, function(row) as.numeric(row), simplify = FALSE)
        } else {
            NULL
        },
        min_obs = as.integer(if (!is.null(model$min_obs)) model$min_obs else 0L),
        total_kmers = as.numeric(model$total_kmers),
        total_masked = as.numeric(model$total_masked),
        total_n = as.numeric(model$total_n),
        per_bin_kmers = as.numeric(model$per_bin_kmers),
        dim_specs = if (n_dims > 0) yaml_dim_specs else list(),
        data = list(
            counts = list(
                dtype = "float64",
                shape = list(as.integer(total_bins), as.integer(num_kmers), 4L),
                order = "C",
                file = "counts.bin"
            ),
            cdf = list(
                dtype = "float64",
                shape = list(as.integer(total_bins), as.integer(num_kmers), 4L),
                order = "C",
                file = "cdf.bin"
            )
        )
    )

    # The iterator sets the stratification windows of gsynth.sample and gsynth.score. Only a
    # bin size can be stored (the format, shared with pymisha, holds a number).
    iterator <- model$iterator
    if (is.numeric(iterator) && length(iterator) == 1L && !is.na(iterator) && iterator > 0) {
        metadata$iterator <- if (iterator == round(iterator) && iterator <= .Machine$integer.max) {
            as.integer(iterator)
        } else {
            as.numeric(iterator)
        }
    } else if (!is.null(iterator)) {
        warning("The model's iterator is not a bin size and is not saved; set model$iterator after gsynth.load", call. = FALSE)
    }

    # Helper to write binary data for a list of num_kmers x 4 matrices in row-major order
    .write_bin_matrices <- function(mat_list, filepath) {
        con <- file(filepath, "wb")
        on.exit(try(suppressWarnings(close(con)), silent = TRUE))
        for (i in seq_along(mat_list)) {
            mat <- mat_list[[i]]
            # mat is num_kmers x 4 column-major in R
            # Writing t(mat) column-major = writing mat row-major (C order)
            # (a failed write is only a warning)
            withCallingHandlers(
                writeBin(as.double(t(mat)), con, size = 8L, endian = "little"),
                warning = function(w) failed(conditionMessage(w))
            )
        }
        on.exit()
        .gclose_written(con, filepath)
    }

    # The model is built under a temporary name next to `target` and renamed into place once it is complete:
    # a write that fails is an error and leaves no partial model, and what was there as it was
    target_given <- file
    target <- normalizePath(file, mustWork = FALSE)
    failed <- function(why) stop(sprintf("Failed to write %s: %s", target, why), call. = FALSE)
    # (write_yaml does not report a failed write)
    check_metadata <- function(dir) {
        path <- file.path(dir, "metadata.yaml")
        bytes <- readBin(path, "raw", file.size(path))
        written <- tryCatch(yaml::yaml.load(rawToChar(bytes)), error = function(e) NULL)
        needed <- names(metadata)[!vapply(metadata, is.null, logical(1))]
        if (!all(needed %in% names(written)) || is.null(written$data$cdf$file) || utils::tail(bytes, 1) != 0x0a) {
            failed("metadata.yaml is not complete")
        }
    }
    staged <- file.path(if (dir.exists(target)) target else dirname(target), .gdb.staging_name(basename(target)))

    if (compress) {
        # Write to temp dir, then zip
        tmp_dir <- tempfile("gsm_")
        dir.create(tmp_dir, recursive = TRUE)
        on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

        yaml::write_yaml(metadata, file.path(tmp_dir, "metadata.yaml"), precision = .GSYNTH_YAML_PRECISION)
        .write_bin_matrices(model$model_data$counts, file.path(tmp_dir, "counts.bin"))
        .write_bin_matrices(model$model_data$cdf, file.path(tmp_dir, "cdf.bin"))

        check_metadata(tmp_dir)

        # Create zip — use setwd to avoid directory hierarchy in archive
        if (dir.exists(target)) failed("it is a directory")
        staged <- paste0(staged, ".zip") # (zip adds the extension to a name without one)
        on.exit(unlink(staged), add = TRUE)
        old_wd <- setwd(tmp_dir)
        on.exit(setwd(old_wd), add = TRUE)
        status <- utils::zip(staged,
            files = c("metadata.yaml", "counts.bin", "cdf.bin"),
            flags = "-q"
        )
        if (status != 0) failed(sprintf("zip failed with status %d", status))
        .gkeep_file_mode(target, staged)
        if (!suppressWarnings(file.rename(staged, target))) failed("renaming the finished file into place failed")
    } else {
        # Write directly to directory
        if (file.exists(file) && !dir.exists(file)) {
            stop(sprintf("'%s' exists and is not a directory", file), call. = FALSE)
        }
        on.exit(unlink(staged, recursive = TRUE), add = TRUE)
        file <- staged
        dir.create(file, recursive = TRUE, showWarnings = FALSE)

        yaml::write_yaml(metadata, file.path(file, "metadata.yaml"), precision = .GSYNTH_YAML_PRECISION)
        .write_bin_matrices(model$model_data$counts, file.path(file, "counts.bin"))
        .write_bin_matrices(model$model_data$cdf, file.path(file, "cdf.bin"))
        check_metadata(file)

        files <- c("counts.bin", "cdf.bin", "metadata.yaml")
        moved <- if (dir.exists(target)) {
            all(file.rename(file.path(file, files), file.path(target, files)))
        } else {
            file.rename(file, target)
        }
        if (!moved) failed("renaming the finished files into place failed")
    }

    invisible(target_given)
}

#' Load a gsynth.model from disk
#'
#' Loads a previously saved Markov model. Auto-detects the format:
#' \itemize{
#'   \item If \code{file} is a directory, reads the .gsm directory format
#'   \item If \code{file} is a file, tries ZIP .gsm format first, then
#'         falls back to legacy RDS format
#' }
#'
#' A .gsm model saved by a misha version whose \code{gsynth.save} did not
#' store the iterator has none: before \code{\link{gsynth.sample}} or
#' \code{\link{gsynth.score}} can use a stratified model, set
#' \code{model$iterator} to the iterator used in \code{\link{gsynth.train}}.
#' An unstratified model samples without it.
#'
#' @param file Path to the saved model (directory, .gsm zip, or legacy .rds)
#'
#' @return A gsynth.model object
#'
#' @seealso \code{\link{gsynth.save}}, \code{\link{gsynth.train}},
#'          \code{\link{gsynth.convert}}
#' @export
gsynth.load <- function(file) {
    if (!file.exists(file)) {
        stop(sprintf("File not found: %s", file), call. = FALSE)
    }

    if (dir.exists(file)) {
        # Directory .gsm format
        return(.load_gsm_dir(file))
    }

    # File: try ZIP first, then legacy RDS
    result <- tryCatch(.load_gsm_zip(file), error = function(e) NULL)
    if (!is.null(result)) {
        return(result)
    }

    # Legacy RDS fallback
    model <- readRDS(file)
    if (!inherits(model, "gsynth.model")) {
        stop("File does not contain a valid gsynth.model", call. = FALSE)
    }
    # Backfill prior fields for old RDS models trained before 5.6.21
    if (is.null(model[["prior_mode"]])) model$prior_mode <- "uniform"
    if (is.null(model[["prior"]])) {
        tb <- if (!is.null(model$total_bins)) model$total_bins else model$num_bins
        model$prior <- matrix(0.25, nrow = tb, ncol = 4L)
    }
    model
}

#' Convert a legacy RDS gsynth model to .gsm format
#'
#' Reads a gsynth.model from a legacy RDS file and saves it in the
#' cross-platform .gsm format.
#'
#' @param input_file Path to the legacy RDS model file
#' @param output_file Path for the output .gsm model (directory or zip)
#' @param compress Logical. If \code{TRUE}, save as a ZIP archive. If
#'        \code{FALSE} (default), save as a directory.
#'
#' @return Invisibly returns the output file path.
#'
#' @seealso \code{\link{gsynth.save}}, \code{\link{gsynth.load}}
#' @export
gsynth.convert <- function(input_file, output_file, compress = FALSE) {
    model <- readRDS(input_file)
    if (!inherits(model, "gsynth.model")) {
        stop("Input file does not contain a valid gsynth.model", call. = FALSE)
    }
    gsynth.save(model, output_file, compress = compress)
}

# Internal: load .gsm from a directory
.load_gsm_dir <- function(dir_path) {
    meta_path <- file.path(dir_path, "metadata.yaml")
    if (!file.exists(meta_path)) {
        stop(sprintf("metadata.yaml not found in '%s'", dir_path), call. = FALSE)
    }
    metadata <- yaml::read_yaml(meta_path)
    .build_model_from_gsm(metadata, dir_path)
}

# Internal: load .gsm from a ZIP file
.load_gsm_zip <- function(zip_path) {
    # Quick check: ZIP files start with PK (0x50 0x4B)
    sig <- readBin(zip_path, "raw", n = 2L)
    if (length(sig) < 2L || sig[1] != as.raw(0x50) || sig[2] != as.raw(0x4B)) {
        stop("Not a ZIP file", call. = FALSE)
    }

    tmp_dir <- tempfile("gsm_unzip_")
    dir.create(tmp_dir, recursive = TRUE)
    on.exit(unlink(tmp_dir, recursive = TRUE))

    utils::unzip(zip_path, exdir = tmp_dir)

    meta_path <- file.path(tmp_dir, "metadata.yaml")
    if (!file.exists(meta_path)) {
        stop("Not a valid .gsm ZIP file (no metadata.yaml)", call. = FALSE)
    }
    metadata <- yaml::read_yaml(meta_path)
    .build_model_from_gsm(metadata, tmp_dir)
}

# Internal: reconstruct gsynth.model from metadata + binary files
.build_model_from_gsm <- function(metadata, dir_path) {
    if (is.null(metadata[["format"]]) || metadata[["format"]] != "gsynth_model") {
        stop("Invalid .gsm metadata: missing or wrong format field", call. = FALSE)
    }

    total_bins <- as.integer(metadata[["total_bins"]])
    n_dims <- as.integer(metadata[["n_dims"]])

    # Read Markov order (default to 5 for backward compatibility)
    k <- as.integer(if (is.null(metadata[["markov_order"]])) 5L else metadata[["markov_order"]])
    num_kmers <- as.integer(4L^k)

    # Read binary data
    counts_path <- file.path(dir_path, "counts.bin")
    cdf_path <- file.path(dir_path, "cdf.bin")

    if (!file.exists(counts_path) || !file.exists(cdf_path)) {
        stop("Binary data files (counts.bin, cdf.bin) not found", call. = FALSE)
    }

    expected_n <- as.double(total_bins) * as.double(num_kmers) * 4

    counts_flat <- readBin(counts_path, "double", n = expected_n, size = 8L, endian = "little")
    cdf_flat <- readBin(cdf_path, "double", n = expected_n, size = 8L, endian = "little")

    if (length(counts_flat) != expected_n || length(cdf_flat) != expected_n) {
        stop(sprintf(
            "Binary data size mismatch: expected %d doubles, got counts=%d, cdf=%d",
            expected_n, length(counts_flat), length(cdf_flat)
        ), call. = FALSE)
    }

    # Reshape: row-major flat -> list of num_kmers x 4 column-major R matrices
    chunk <- num_kmers * 4L
    counts_list <- vector("list", total_bins)
    cdf_list <- vector("list", total_bins)

    for (i in seq_len(total_bins)) {
        offset <- (i - 1L) * chunk
        # Data was written as t(mat) in column-major = row-major
        # Read as 4 x num_kmers matrix (column-major), then transpose to num_kmers x 4
        counts_list[[i]] <- t(matrix(counts_flat[(offset + 1L):(offset + chunk)],
            nrow = 4L, ncol = num_kmers
        ))
        cdf_list[[i]] <- t(matrix(cdf_flat[(offset + 1L):(offset + chunk)],
            nrow = 4L, ncol = num_kmers
        ))
    }

    model_data <- list(counts = counts_list, cdf = cdf_list)

    # Reconstruct dim_specs
    dim_specs <- list()
    if (n_dims > 0 && length(metadata[["dim_specs"]]) > 0) {
        for (d in seq_len(n_dims)) {
            raw_spec <- metadata[["dim_specs"]][[d]]
            bm <- raw_spec$bin_map
            if (is.null(bm)) {
                bm <- seq_len(as.integer(raw_spec$num_bins))
            } else {
                bm <- as.integer(unlist(bm))
            }
            dim_specs[[d]] <- list(
                expr = raw_spec$expr,
                breaks = as.numeric(unlist(raw_spec$breaks)),
                num_bins = as.integer(raw_spec$num_bins),
                bin_map = bm
            )
        }
    }

    dim_sizes <- if (n_dims > 0) as.integer(unlist(metadata[["dim_sizes"]])) else integer(0)

    # Reconstruct sparse_bins from CDF data
    min_obs <- as.integer(if (!is.null(metadata[["min_obs"]])) metadata[["min_obs"]] else 0L)
    per_bin_kmers <- as.numeric(unlist(metadata[["per_bin_kmers"]]))
    sparse_bins <- which(per_bin_kmers < min_obs)

    # Build the model object
    pseudocount <- if (!is.null(metadata[["pseudocount"]])) as.numeric(metadata[["pseudocount"]]) else 1.0

    # Reconstruct prior; defaults to uniform 1/4 for old .gsm files without it.
    prior_mode <- if (!is.null(metadata[["prior_mode"]])) as.character(metadata[["prior_mode"]]) else "uniform"
    if (!is.null(metadata[["prior"]])) {
        prior_rows <- lapply(metadata[["prior"]], function(row) as.numeric(unlist(row)))
        prior_mat <- do.call(rbind, prior_rows)
        if (nrow(prior_mat) != total_bins || ncol(prior_mat) != 4L) {
            stop(sprintf(
                "Invalid prior in .gsm: got %d x %d, expected %d x 4",
                nrow(prior_mat), ncol(prior_mat), total_bins
            ), call. = FALSE)
        }
    } else {
        prior_mat <- matrix(0.25, nrow = total_bins, ncol = 4L)
    }

    model <- list(
        k = k,
        num_kmers = num_kmers,
        num_bins = total_bins,
        breaks = NULL,
        total_kmers = as.numeric(metadata[["total_kmers"]]),
        per_bin_kmers = per_bin_kmers,
        total_masked = as.numeric(metadata[["total_masked"]]),
        total_n = as.numeric(metadata[["total_n"]]),
        model_data = model_data,
        n_dims = n_dims,
        dim_specs = dim_specs,
        dim_sizes = dim_sizes,
        total_bins = total_bins,
        pseudocount = pseudocount,
        prior_mode = prior_mode,
        prior = prior_mat,
        # NULL in a model saved before gsynth.save stored the iterator
        iterator = if (!is.null(metadata[["iterator"]])) as.numeric(metadata[["iterator"]]) else NULL,
        min_obs = min_obs,
        sparse_bins = sparse_bins
    )

    class(model) <- "gsynth.model"
    model
}

#' Internal: build a per-bin log-probability table from a gsynth.model.
#'
#' Differences each bin's cdf to recover P(base|context), then takes log.
#' Sparse bins (cdf rows are NA from training-time min_obs filter) yield
#' NaN log_p rows, which the C++ kernel uses as the "is sparse" signal.
#'
#' @param model A gsynth.model object.
#' @return list of length total_bins; each element is a num_kmers x 4
#'         numeric matrix of natural-log conditional probabilities.
#' @noRd
.gsynth_build_log_p <- function(model) {
    stopifnot(inherits(model, "gsynth.model"))
    cdf_list <- model$model_data$cdf
    lapply(cdf_list, function(cdf) {
        # cdf is num_kmers x 4 (cumulative across the 4 bases).
        # p[, 1] = cdf[, 1]; p[, j] = cdf[, j] - cdf[, j-1] for j>1.
        p <- cbind(
            cdf[, 1],
            cdf[, 2] - cdf[, 1],
            cdf[, 3] - cdf[, 2],
            cdf[, 4] - cdf[, 3]
        )
        log(p) # NA in cdf -> NaN here
    })
}

# The CDF of the model's marginal base distribution: the k-mer counts of all bins and contexts, summed
# per base. The bases gsynth.sample() has no context or bin for are drawn from it. NULL (uniform) for a
# model without counts.
.gsynth_marginal_cdf <- function(model) {
    counts <- model$model_data$counts
    if (!length(counts)) {
        return(NULL)
    }
    total <- numeric(4)
    for (bin in counts) {
        if (is.matrix(bin) && ncol(bin) == 4) {
            total <- total + unname(colSums(bin))
        }
    }
    if (!all(is.finite(total)) || sum(total) <= 0) {
        return(NULL)
    }
    cdf <- cumsum(total / sum(total))
    cdf[4] <- 1
    cdf
}

#' Sample a synthetic genome from a trained Markov model
#'
#' Generates a synthetic genome by sampling from a trained stratified Markov
#' model. The generated genome preserves the k-mer statistics of the original
#' genome within each stratification bin.
#'
#' @param model A gsynth.model object from \code{\link{gsynth.train}}
#' @param output_path Path to the output file (ignored when output_format = "vector")
#' @param output_format Output format:
#'   \itemize{
#'     \item "misha": .seq binary format (default)
#'     \item "fasta": FASTA text format
#'     \item "vector": Return sequences as a character vector (does not write to file)
#'   }
#' @param mask_copy Optional intervals to copy from the original genome instead of
#'        sampling. Use this to preserve specific regions (e.g., repeats, regulatory
#'        elements) exactly as they appear in the reference. Regions not in mask_copy
#'        will be sampled using the Markov model.
#'        Note: mask_copy intervals should be non-overlapping and sorted by start
#'        position within each chromosome. Overlapping intervals may result in
#'        only the first overlapping region being copied, with subsequent overlaps
#'        skipped due to cursor advancement during sequential processing.
#' @param preserve_n Logical; default \code{TRUE}. When \code{TRUE}, positions
#'        whose original reference is \code{N} (or \code{n}) are written to the
#'        output verbatim instead of being filled in with a sampled ACGT base.
#'        Case is preserved (so soft-masked \code{n} round-trips). \code{mask_copy}
#'        regions take precedence: inside a \code{mask_copy} interval the original
#'        byte is copied regardless. Set to \code{FALSE} to restore the
#'        pre-5.6.22 behavior of treating every position as something to sample.
#' @param seed Random seed for reproducibility. If NULL, uses current random state.
#' @param intervals Genomic intervals to sample. If NULL, uses all chromosomes.
#' @param n_samples Number of samples to generate per interval. Default is 1.
#'        When n_samples > 1 and output_format = "fasta", headers include "_sampleN".
#'        When output_format = "vector", returns n_samples * n_intervals sequences.
#' @param bin_merge Optional list of bin merge specifications to apply during sampling,
#'        one per dimension (length must equal model$n_dims). Each element should be:
#'        \itemize{
#'          \item A list of merge specifications (same format as in
#'                \code{\link{gsynth.train}}: each spec is \code{list(from = ..., to = ...)})
#'          \item Or NULL to use the bin mapping from training for that dimension
#'        }
#'        This allows merging sparse bins at sampling time without re-training.
#'        Example for a 2D model:
#'        \preformatted{
#' bin_merge = list(
#'   # Dimension 1: merge bins with values >= 0.8 to bin [0.7, 0.8)
#'   list(list(from = c(0.8, Inf), to = c(0.7, 0.8))),
#'   # Dimension 2: use training-time bin_map (no override)
#'   NULL
#' )
#'        }
#' @param cell_merge Optional per-\emph{joint-cell} redirect table, applied
#'        after \code{bin_merge} and after any sparse-bin uniform fallback.
#'        Each entry redirects one specific training cell to another specific
#'        training cell whose Cartesian position cannot be expressed as a
#'        per-axis merge. Format: a list where each element is
#'        \code{list(from = c(v1, v2, ...), to = c(v1, v2, ...))}, with one
#'        representative value per dimension; or a data frame with columns
#'        \code{from_1, from_2, ..., to_1, to_2, ...}. Internally resolved via
#'        \code{\link{gsynth.cell_merge}}; at sampling time each source cell's
#'        CDF is replaced with the target cell's CDF (a pointer-level copy
#'        inside \code{cdf_list} --- no matrix duplication and no change to
#'        the C++ hot path).
#' @param allow_parallel Whether several chunks (see \code{max_chunk_size})
#'        are sampled in parallel processes. When \code{FALSE} they are sampled
#'        one after the other in this process. The sequences are the same
#'        either way. Parallel processes share \code{num_cores}: each extracts
#'        its chunks with \code{gmax.processes} set to \code{num_cores} divided
#'        by the number of processes (at most \code{gmax.processes}), and with
#'        multitasking off when that is 1. With
#'        \code{options(gmultitasking = FALSE)}, \code{num_cores = 1} or one
#'        chunk, the chunks are also sampled one after the other in this
#'        process. Chunks sampled in this process are extracted with the
#'        session's \code{gmax.processes} and \code{gmultitasking}, whatever
#'        \code{num_cores} is.
#' @param num_cores The most parallel processes that sample chunks at once
#'        (and the most chunks sampled at once). Defaults to
#'        \code{getOption("gmax.processes")}. With 1, the chunks are sampled in
#'        this process (see \code{allow_parallel}), so their extraction can run
#'        more processes than \code{num_cores}. It does not change the
#'        sequences.
#' @param max_chunk_size The most bases a chunk holds. The intervals, in
#'        genome order, are cut into chunks of consecutive whole rows of at most
#'        \code{max_chunk_size} bases, a row counting the iterator bins it spans
#'        times the bin size (its length for an unstratified model or an
#'        iterator that is not a bin size); a row of more bases is a chunk of
#'        its own. Defaults to \code{gmax.data.size} times the bin size of the
#'        model's iterator, so that the track values of a chunk fit in one
#'        extraction (a row of more bins is extracted in parts); for an
#'        unstratified model or an iterator that is not a bin size, one chunk.
#'        A call of one chunk draws from \code{seed} as is. With several chunks
#'        each chunk draws from a seed of its own, drawn from \code{seed} (or
#'        from the current random state when \code{seed} is \code{NULL}): the
#'        sequences do not depend on \code{allow_parallel} and
#'        \code{num_cores}, but differ from those of one chunk. Nor does the
#'        random state the call leaves: it is the state right after the seeds
#'        of the chunks are drawn.
#'
#' @details
#' \strong{FASTA index (.fai):} When \code{output_format = "fasta"}, the
#' function also writes a samtools-compatible \code{.fai} file alongside the
#' FASTA (byte offsets are tracked during the write loop, so this is
#' effectively free). The index is suitable for any downstream tool that
#' expects a samtools-indexed reference.
#'
#' \strong{N bases during sampling:} By default (\code{preserve_n = TRUE})
#' positions whose original reference is N are copied verbatim into the
#' output, so gaps and centromeres remain N rather than being fabricated as
#' ACGT. Where the sampler still has to fill an N-adjacent k-mer context
#' (the first k bp inside an interval, or any k-mer window containing a
#' preserved N), it draws bases from the model's marginal base distribution
#' (its k-mer counts summed over all bins and contexts; uniform for a model
#' without counts) until a valid context is re-established. Similarly, if a bin has no learned
#' statistics (sparse bin with NA CDF), uniform sampling is used for that
#' position. Pass \code{preserve_n = FALSE} to recover the pre-5.6.22
#' behavior of sampling every position regardless of the reference.
#'
#' \strong{Positions without a bin:} A position without a bin (in a row
#' without iterator intervals, or where a track value is \code{NaN} or outside
#' the breaks) is drawn from the model's marginal base distribution; with
#' \code{preserve_n = TRUE} an N in the reference is still kept as N.
#'
#' \strong{Sparse bins:} If the model has sparse bins (from \code{min_obs} during
#' training), a warning is issued when sampling regions that fall into these bins.
#' Consider using \code{bin_merge} to redirect sparse bins to well-populated ones.
#'
#' @return When output_format is "misha" or "fasta", returns invisible NULL and
#'         writes the synthetic genome to output_path. When output_format is "vector",
#'         returns a character vector of sequences (length = n_intervals * n_samples):
#'         the n_samples sequences of the first row of \code{intervals}, then those of
#'         the second row and so on, in the order of the rows. The files are in genome
#'         order.
#'
#' @examples
#' gdb.init_examples()
#'
#' # Create virtual tracks
#' gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
#' gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
#' gvtrack.create("cg_frac", NULL, "kmer.frac", kmer = "CG")
#' gvtrack.create("masked_frac", NULL, "masked.frac")
#'
#' # Define repeat mask (regions to preserve from original)
#' repeats <- gscreen("masked_frac > 0.5",
#'     intervals = gintervals.all(),
#'     iterator = 100
#' )
#'
#' # Train model (excluding repeats from training)
#' model <- gsynth.train(
#'     list(expr = "g_frac + c_frac", breaks = seq(0, 1, 0.025)),
#'     list(expr = "cg_frac", breaks = c(0, 0.01, 0.02, 0.03, 0.04, 0.2)),
#'     mask = repeats,
#'     iterator = 200,
#'     min_obs = 1000
#' )
#'
#' # Sample with mask_copy to preserve repeats from original genome
#' temp_dir <- tempdir()
#' synthetic_genome_file <- file.path(temp_dir, "synthetic_genome.fa")
#' gsynth.sample(model, synthetic_genome_file,
#'     output_format = "fasta",
#'     mask_copy = repeats,
#'     seed = 60427,
#'     bin_merge = list(
#'         list(list(from = 0.7, to = c(0.675, 0.7))),
#'         list(list(from = 0.04, to = c(0.03, 0.04)))
#'     )
#' )
#'
#' @seealso \code{\link{gsynth.train}}, \code{\link{gsynth.save}}
#' @export
gsynth.sample <- function(model,
                          output_path = NULL,
                          output_format = c("misha", "fasta", "vector"),
                          mask_copy = NULL,
                          preserve_n = TRUE,
                          seed = NULL,
                          intervals = NULL,
                          n_samples = 1,
                          bin_merge = NULL,
                          cell_merge = NULL,
                          allow_parallel = TRUE,
                          num_cores = NULL,
                          max_chunk_size = NULL) {
    .gcheckroot()

    if (!is.logical(preserve_n) || length(preserve_n) != 1L || is.na(preserve_n)) {
        stop("preserve_n must be a single non-NA logical (TRUE or FALSE)", call. = FALSE)
    }

    if (!inherits(model, "gsynth.model")) {
        stop("model must be a gsynth.model object", call. = FALSE)
    }

    # Extract Markov order from model (default k=5 for backward compatibility)
    k <- if (is.null(model$k)) 5L else model$k
    num_kmers <- if (is.null(model$num_kmers)) as.integer(4L^k) else model$num_kmers

    output_format <- match.arg(output_format)

    # Validate output_path requirement
    if (output_format != "vector" && is.null(output_path)) {
        stop("output_path is required when output_format is not 'vector'", call. = FALSE)
    }
    if (output_format != "vector") {
        .gsynth_check_not_db_file(output_path, output_format)
    }

    # Validate n_samples
    n_samples <- as.integer(n_samples)
    if (is.na(n_samples) || n_samples < 1) {
        stop("n_samples must be a positive integer", call. = FALSE)
    }

    # Get intervals (default to all chromosomes)
    if (is.null(intervals)) {
        intervals <- gintervals.all()
    }
    intervals <- .gsynth_intervals_df(intervals)

    n_dims <- model$n_dims
    dim_sizes <- model$dim_sizes

    if (n_dims == 0) {
        .iterator <- NULL
    } else {
        .iterator <- .gsynth_model_iterator(model)

        # Process sampling-time bin_merge if provided
        sample_bin_maps <- vector("list", n_dims)
        if (!is.null(bin_merge)) {
            if (!is.list(bin_merge) || length(bin_merge) != n_dims) {
                stop(sprintf(
                    "bin_merge must be a list with %d elements (one per dimension)",
                    n_dims
                ), call. = FALSE)
            }

            for (d in seq_len(n_dims)) {
                spec <- model$dim_specs[[d]]
                dim_merge <- bin_merge[[d]]

                if (is.null(dim_merge)) {
                    # Use training-time bin_map for this dimension
                    sample_bin_maps[[d]] <- spec$bin_map
                } else {
                    # Compute new bin_map from sampling-time bin_merge
                    bin_map_result <- gsynth.bin_map(spec$breaks, dim_merge)
                    new_bin_map <- seq_len(spec$num_bins)
                    for (j in seq_along(bin_map_result)) {
                        src_bin <- as.integer(names(bin_map_result)[j])
                        tgt_bin <- as.integer(bin_map_result[j])
                        if (!is.na(src_bin) && !is.na(tgt_bin) &&
                            src_bin >= 1 && src_bin <= spec$num_bins &&
                            tgt_bin >= 1 && tgt_bin <= spec$num_bins) {
                            new_bin_map[src_bin] <- tgt_bin
                        }
                    }
                    sample_bin_maps[[d]] <- as.integer(new_bin_map)
                }
            }
        } else {
            # Use training-time bin_maps for all dimensions
            for (d in seq_len(n_dims)) {
                sample_bin_maps[[d]] <- model$dim_specs[[d]]$bin_map
            }
        }
    }

    # The flat bins (0-based, -1 outside the bins) and the iterator intervals of the rows of
    # chunk_intervals, each with the row it belongs to (0-based): a position takes its bin from
    # its own interval's iterator intervals only. Rows without iterator intervals have no bins; a
    # chunk without any is an error when it is the whole scope.
    no_bins_error <- "No track data extracted. Check that intervals are valid."
    chunk_bins <- function(chunk_intervals, whole_scope = FALSE) {
        if (n_dims == 0) {
            # Zero-dimensional model: every position is in the single bin, whatever the
            # iterator, so each interval is one bin (index 1 in R, 0-based for C++)
            return(list(
                flat = rep(0L, nrow(chunk_intervals)),
                start = as.integer(chunk_intervals$start),
                end = as.integer(chunk_intervals$end),
                ivid = seq_len(nrow(chunk_intervals)) - 1L
            ))
        }
        exprs <- sapply(model$dim_specs, function(d) d$expr)
        bins <- .gsynth_extract_bins(exprs, chunk_intervals, .iterator, .gsynth_binsize(.iterator), function(track_data) {
            per_dim_indices <- matrix(NA_integer_, nrow = nrow(track_data), ncol = n_dims)
            for (d in seq_len(n_dims)) {
                spec <- model$dim_specs[[d]]
                track_values <- track_data[[spec$expr]]
                bin_idx <- findInterval(track_values, spec$breaks, rightmost.closed = TRUE)
                bin_idx[bin_idx == 0] <- NA
                bin_idx[bin_idx > spec$num_bins] <- NA

                # Apply bin mapping for this dimension (use sample-time bin_map)
                valid_mask <- !is.na(bin_idx) & bin_idx >= 1 & bin_idx <= spec$num_bins
                if (any(valid_mask)) {
                    bin_idx[valid_mask] <- sample_bin_maps[[d]][bin_idx[valid_mask]]
                }
                per_dim_indices[, d] <- bin_idx
            }
            .compute_flat_indices(per_dim_indices, dim_sizes)
        })
        if (is.null(bins)) {
            if (whole_scope) {
                stop(no_bins_error, call. = FALSE)
            }
            bins <- .gsynth_no_bins()
        }
        # Handle NA flat indices (convert to -1 for C++)
        flat_indices <- bins$flat
        flat_indices[is.na(flat_indices)] <- 0L
        bins$flat <- as.integer(flat_indices) - 1L
        bins
    }

    # Get CDF data from model (make a copy to avoid modifying the original)
    cdf_list <- model$model_data$cdf

    # Sparse bins (fewer than min_obs k-mers) have an NA CDF, and are sampled uniformly. A sparse
    # bin whose CDF was rebuilt since (gsynth.forbid_kmer) keeps it, so the forbidden k-mer stays
    # out. All of them are made uniform, not only those the scope hits, so that a sparse
    # cell_merge target is uniform too.
    sparse_bins <- model$sparse_bins
    sparse_bins <- sparse_bins[vapply(cdf_list[sparse_bins], function(cdf) all(is.na(cdf)), logical(1))]
    if (length(sparse_bins) > 0) {
        # Uniform CDF: [0.25, 0.5, 0.75, 1.0]
        uniform_cdf <- matrix(
            rep(c(0.25, 0.5, 0.75, 1.0), each = num_kmers),
            nrow = num_kmers, ncol = 4
        )
        for (bin_idx in sparse_bins) {
            cdf_list[[bin_idx]] <- uniform_cdf
        }
    }
    # A context a bin does not have (an NA row, with pseudocount = 0) is reached from the bases
    # drawn without one: the base after it is drawn from the model's base composition too, else
    # it would always be T
    marginal <- .gsynth_marginal_cdf(model)
    if (is.null(marginal)) {
        marginal <- c(0.25, 0.5, 0.75, 1)
    }
    cdf_list <- lapply(cdf_list, function(cdf) {
        unseen <- rowSums(is.na(cdf)) > 0
        if (any(unseen)) {
            cdf[unseen, ] <- matrix(marginal, nrow = sum(unseen), ncol = 4, byrow = TRUE)
        }
        cdf
    })
    warn_sparse_used <- function(flat_indices) {
        unique_flat <- unique(flat_indices[flat_indices >= 0]) + 1L # 1-based
        sparse_used <- intersect(unique_flat, sparse_bins)
        if (length(sparse_used) > 0) {
            warning(sprintf(
                "%d sparse bins (with < %d observations) will be used during sampling.\n%s",
                length(sparse_used),
                model$min_obs,
                "These bins will use uniform base distribution. Consider using bin_merge to merge them."
            ), call. = FALSE)
        }
    }
    # Apply cell_merge: per-joint-cell CDF redirects. Runs AFTER bin_merge and
    # the sparse-bin uniform fallback, so callers can layer the mechanisms
    # (cell_merge wins). Each redirect is a pointer-level list-element copy;
    # the underlying CDF matrix is shared, no duplication, and the C++ hot
    # path sees identical SEXPs for source and target flat bins.
    if (!is.null(cell_merge) && model$n_dims >= 1) {
        resolved <- gsynth.cell_merge(model, cell_merge, bin_merge = bin_merge)

        if (nrow(resolved) > 0) {
            self <- resolved$source_flat == resolved$target_flat
            if (any(self)) {
                warning(sprintf(
                    "cell_merge: %d %s a self-redirect and %s ignored.",
                    sum(self),
                    if (sum(self) == 1L) "entry is" else "entries are",
                    if (sum(self) == 1L) "was" else "were"
                ), call. = FALSE)
                resolved <- resolved[!self, , drop = FALSE]
            }
        }

        if (nrow(resolved) > 0) {
            dup <- duplicated(resolved$source_flat)
            if (any(dup)) {
                warning(sprintf(
                    "cell_merge: %d duplicate source cell(s); later entries override earlier.",
                    sum(dup)
                ), call. = FALSE)
            }

            if (!is.null(sparse_bins) && length(sparse_bins) > 0 &&
                any(resolved$target_flat %in% sparse_bins)) {
                warning("cell_merge: at least one target cell is itself a sparse bin (uniform fallback).",
                    call. = FALSE
                )
            }

            message(sprintf(
                "cell_merge: redirecting %d source cell(s).",
                nrow(resolved)
            ))

            for (i in seq_len(nrow(resolved))) {
                cdf_list[[resolved$source_flat[i]]] <-
                    cdf_list[[resolved$target_flat[i]]]
            }
        }
    } else if (!is.null(cell_merge) && model$n_dims < 1) {
        stop("cell_merge requires a stratified model (n_dims >= 1)", call. = FALSE)
    }

    # Output format: 0 = misha, 1 = fasta, 2 = vector
    output_format_int <- switch(output_format,
        misha = 0L,
        fasta = 1L,
        vector = 2L
    )

    # Create dummy breaks that give total_bins bins (length = total_bins + 1)
    dummy_breaks <- seq(0, model$total_bins, length.out = model$total_bins + 1)

    fallback_cdf <- .gsynth_marginal_cdf(model)
    sample_chunk <- function(chunk_intervals, bins, path, format_int) {
        .gcall(
            "C_gsynth_sample",
            cdf_list,
            as.numeric(dummy_breaks),
            bins$flat,
            bins$start,
            bins$end,
            bins$ivid,
            chunk_intervals,
            mask_copy,
            path,
            format_int,
            n_samples,
            as.integer(k),
            as.logical(preserve_n),
            fallback_cdf, # bases without a valid context or bin
            .misha_env()
        )
    }

    # Chunks of whole rows, in genome order, as the C++ sampler outputs them: the chunks then
    # join in its order. A call of one chunk draws from seed as is.
    binsize <- if (n_dims == 0) NULL else .gsynth_binsize(.iterator)
    max_bases <- .gsynth_max_chunk_bases(max_chunk_size, binsize, sum(.gsynth_row_bases(intervals, binsize)), num_cores)
    chunks <- list(seq_len(nrow(intervals)))
    if (sum(.gsynth_row_bases(intervals, binsize)) > max_bases) {
        chrom_order <- match(as.character(.gnormalize_chrom_names(intervals)$chrom), as.character(gintervals.all()$chrom))
        row_order <- order(chrom_order, intervals$start, method = "radix")
        intervals <- intervals[row_order, , drop = FALSE]
        chunks <- .gsynth_chunk_rows(.gsynth_row_bases(intervals, binsize), max_bases)
    }

    if (n_samples > 1 || output_format == "vector") {
        message(sprintf("Sampling synthetic genome (%d samples per interval)...", n_samples))
    } else {
        message("Sampling synthetic genome...")
    }

    if (length(chunks) == 1) {
        # Set random seed if provided
        if (!is.null(seed)) {
            set.seed(seed)
        }
        message("Extracting track values for sampling...")
        bins <- chunk_bins(intervals, whole_scope = TRUE)
        warn_sparse_used(bins$flat)

        # Use empty string for output_path if vector mode
        output_path_str <- if (is.null(output_path)) "" else as.character(output_path)
        result <- sample_chunk(intervals, bins, output_path_str, output_format_int)
    } else {
        # Each chunk draws from a seed of its own, drawn from seed: the sequences do not depend on
        # allow_parallel and num_cores
        if (output_format != "vector") {
            .gsynth_check_output_path(output_path)
        }
        n_workers <- .gsynth_num_workers(allow_parallel, num_cores, length(chunks))
        message(sprintf(
            "Sampling %s bases in %d chunks, %d at a time...",
            format(sum(intervals$end - intervals$start), big.mark = ",", scientific = FALSE), length(chunks), n_workers
        ))
        if (!is.null(seed)) {
            set.seed(seed)
        }
        chunk_seeds <- sample.int(.Machine$integer.max, length(chunks))
        # the chunk files (and the .fai index the FASTA writer puts next to each) are removed
        # however this ends
        chunk_paths <- character(0)
        if (output_format != "vector") {
            chunk_paths <- vapply(seq_along(chunks), function(ci) {
                tempfile(sprintf("gsynth_chunk%d_", ci), fileext = if (output_format == "fasta") ".fa" else ".seq")
            }, character(1))
            on.exit(unlink(c(chunk_paths, paste0(chunk_paths, ".fai"))), add = TRUE)
        }
        chunk_results <- .gsynth_map_chunks(seq_along(chunks), function(ci) {
            chunk_intervals <- intervals[chunks[[ci]], , drop = FALSE]
            set.seed(chunk_seeds[ci])
            bins <- chunk_bins(chunk_intervals)
            out <- if (output_format == "vector") {
                sample_chunk(chunk_intervals, bins, "", output_format_int)
            } else {
                sample_chunk(chunk_intervals, bins, chunk_paths[ci], output_format_int)
                chunk_paths[ci]
            }
            list(out = out, used = unique(bins$flat), n_bins = length(bins$flat))
        }, n_workers, worker_processes = .gsynth_worker_processes(num_cores, n_workers))
        if (sum(vapply(chunk_results, `[[`, numeric(1), "n_bins")) == 0) {
            stop(no_bins_error, call. = FALSE)
        }
        warn_sparse_used(unique(unlist(lapply(chunk_results, `[[`, "used"))))

        if (output_format == "vector") {
            # back to the order of the rows given, n_samples sequences of each
            result <- matrix(unlist(lapply(chunk_results, `[[`, "out")), nrow = n_samples)
            result <- as.vector(result[, order(row_order)])
        } else {
            .gsynth_combine_chunk_files(lapply(chunk_results, `[[`, "out"), output_path, output_format)
        }
    }

    if (output_format == "vector") {
        message(sprintf("Generated %d sequence(s)", length(result)))
        return(result)
    }

    message(sprintf("Synthetic genome written to: %s", output_path))

    invisible(NULL)
}

#' Score the genome under a trained gsynth model
#'
#' Writes a misha fixed-bin dense track whose value at each output bin
#' is the summed natural-log conditional probability of the reference
#' sequence under the trained Markov model:
#' \deqn{T(a) = \sum_{i=a}^{a+r-1} \log P_M(\mathrm{seq}[i] \mid
#'             \mathrm{seq}[i-k..i-1], b(i))}
#' where \eqn{b(i)} is the model's stratum bin (constant within each
#' \code{model$iterator}-bp window). The first \eqn{k} bp of every
#' chromosome are NA (no upstream context available); under default
#' policies, any output bin containing an NA per-bp contribution is NA.
#'
#' Two models scored against the same reference give a windowed log
#' Bayes factor as a track expression:
#' \preformatted{
#'     gsynth.score(genome_model, "genome_score")
#'     gsynth.score(cre_model,    "cre_score")
#'     gextract("cre_score - genome_score", iterator=1000, ...)
#' }
#'
#' @param model       A \code{gsynth.model} object (from
#'                    \code{\link{gsynth.train}}).
#' @param track       Name of the misha track to create.
#' @param description Optional track description.
#' @param intervals   Intervals to score. Defaults to
#'                    \code{gintervals.all()}. Overlapping intervals are
#'                    unified first, so each position is scored once. The
#'                    stratum of a position comes from the iterator windows
#'                    of its own interval, extended upstream by one
#'                    \code{model$iterator}: a window cut by the interval
#'                    end (or by the start of the extension) is evaluated on
#'                    its part inside, so its bin may differ from the one
#'                    training saw on the whole window. Intervals aligned to
#'                    multiples of \code{model$iterator} avoid this.
#' @param mask        Optional intervals to NA-out in the output (e.g.
#'                    repeats). Intersects with \code{intervals} per bp;
#'                    every output bin containing a masked bp becomes
#'                    \code{NaN}.
#' @param resolution  Output bin size in bp. Defaults to
#'                    \code{model$iterator}. \code{1} produces a per-bp
#'                    track; any positive integer is allowed.
#' @param sparse_policy How to score positions whose stratum bin is
#'                    sparse in the model:
#'                    \code{"NA"} (default) propagates NA;
#'                    \code{"uniform"} contributes \code{log(1/4)} per
#'                    bp.
#' @param n_policy    How to score positions whose k-mer \emph{context}
#'                    contains an N: \code{"NA"} (default) or
#'                    \code{"uniform"} (\code{log(1/4)} per bp). The
#'                    predicted base itself is always NA when N — the
#'                    model has no \eqn{\log P} for non-ACGT bases.
#' @param overwrite   If \code{TRUE}, replace an existing track of the
#'                    same name.
#'
#' @return Invisibly \code{NULL}. Side effect: creates the named misha
#'         track. Output bins are written as \code{NaN} where the sum
#'         is undefined (out of intervals, or any per-bp NA).
#'
#' @seealso \code{\link{gsynth.train}}, \code{\link{gsynth.sample}}
#' @export
gsynth.score <- function(model,
                         track,
                         description = NULL,
                         intervals = NULL,
                         mask = NULL,
                         resolution = NULL,
                         sparse_policy = c("NA", "uniform"),
                         n_policy = c("NA", "uniform"),
                         overwrite = FALSE) {
    .gcheckroot()

    if (!inherits(model, "gsynth.model")) {
        stop("model must be a gsynth.model object", call. = FALSE)
    }
    if (missing(track) || !is.character(track) || length(track) != 1L ||
        is.na(track) || nchar(track) == 0L) {
        stop("track is required (single non-empty string)", call. = FALSE)
    }
    if (is.null(resolution)) {
        # an unstratified model needs no iterator otherwise
        resolution <- as.integer(.gsynth_model_iterator(model, hint = if (identical(as.integer(model$n_dims), 0L)) ", or pass resolution"))
    }
    if (!is.numeric(resolution) || length(resolution) != 1L ||
        is.na(resolution) || resolution != as.integer(resolution) ||
        resolution < 1L) {
        stop("resolution must be a positive integer (>= 1)", call. = FALSE)
    }
    resolution <- as.integer(resolution)

    sparse_policy <- match.arg(sparse_policy)
    n_policy <- match.arg(n_policy)

    if (gtrack.exists(track)) {
        if (!overwrite) {
            stop(sprintf(
                "Track '%s' already exists; pass overwrite=TRUE to replace.",
                track
            ), call. = FALSE)
        }
        # the replacement is scored under another name first, so that a call that fails keeps the
        # track, and the old track is set aside until the new one is in its place
        tmp <- paste0(track, "_gsynth_", Sys.getpid())
        old <- paste0(track, "_gsynth_old_", Sys.getpid())
        on.exit(if (gtrack.exists(tmp)) gtrack.rm(tmp, force = TRUE), add = TRUE)
        gsynth.score(model, tmp,
            description = description, intervals = intervals, mask = mask,
            resolution = resolution, sparse_policy = sparse_policy, n_policy = n_policy
        )
        gtrack.mv(track, old)
        tryCatch(gtrack.mv(tmp, track), error = function(e) {
            gtrack.mv(old, track)
            stop(e)
        })
        gtrack.rm(old, force = TRUE)
        .gtrack.attr.set(track, "created.by", sprintf("gsynth.score(model, '%s', resolution=%d)", track, resolution), TRUE)
        return(invisible(NULL))
    }

    if (is.null(intervals)) {
        intervals <- gintervals.all()
    }
    # A position covered by several intervals is scored once
    intervals <- gintervals.canonic(intervals, unify_touching_intervals = FALSE)

    # ---- stratum extraction (mirrors gsynth.sample) ----
    n_dims <- model$n_dims
    dim_sizes <- model$dim_sizes
    .k <- as.integer(model$k)

    # chrom_key: levels() (full chromkey order) so chromids match misha's chromkey
    chrom_key <- levels(gintervals.chrom_sizes(intervals)$chrom)

    if (n_dims == 0) {
        # Every position is in the single stratum, whatever the iterator: each interval,
        # from k bp upstream (bin lookup is at pos - k), is one bin
        flat_indices <- rep(1L, nrow(intervals))
        iter_starts <- as.integer(pmax(0, intervals$start - .k))
        iter_ends <- as.integer(intervals$end)
        iter_ivids <- seq_len(nrow(intervals)) - 1L
    } else {
        .iterator <- .gsynth_model_iterator(model)

        # Bin lookup queries pos - k (the leftmost base of the (k+1)-mer
        # context) to match training. Extend gextract upstream by one
        # iter_size (at least k) so the first k bp of every interval get bin info
        # from the prior iter window — matching what training saw on the same
        # genome. Clamped to chromosome start.
        strata_intervals <- intervals
        if (is.numeric(.iterator) && length(.iterator) == 1L && .iterator > 0L) {
            strata_intervals$start <- pmax(0, strata_intervals$start - max(as.integer(.iterator), .k))
        }

        exprs <- sapply(model$dim_specs, function(d) d$expr)
        track_data <- gextract(exprs,
            intervals = strata_intervals, iterator = .iterator
        )
        if (is.null(track_data) || nrow(track_data) == 0) {
            stop("No track data extracted. Check intervals.", call. = FALSE)
        }
        n_positions <- nrow(track_data)
        per_dim_indices <- matrix(NA_integer_, nrow = n_positions, ncol = n_dims)
        for (d in seq_len(n_dims)) {
            spec <- model$dim_specs[[d]]
            tv <- track_data[[spec$expr]]
            bi <- findInterval(tv, spec$breaks, rightmost.closed = TRUE)
            bi[bi == 0] <- NA
            bi[bi > spec$num_bins] <- NA
            valid <- !is.na(bi) & bi >= 1 & bi <= spec$num_bins
            if (any(valid)) bi[valid] <- spec$bin_map[bi[valid]]
            per_dim_indices[, d] <- bi
        }
        flat_indices <- .compute_flat_indices(per_dim_indices, dim_sizes)
        # each strata interval is the interval of the same row, extended upstream
        iter_starts <- as.integer(track_data$start)
        iter_ends <- as.integer(track_data$end)
        iter_ivids <- as.integer(track_data$intervalID) - 1L
    }

    flat_indices[is.na(flat_indices)] <- 0L
    flat_indices <- as.integer(flat_indices) - 1L # 0-based for C++

    log_p_list <- .gsynth_build_log_p(model)

    # Encode policies for C++: 0 = NA, 1 = uniform.
    n_policy_int <- if (n_policy == "uniform") 1L else 0L
    sparse_policy_int <- if (sparse_policy == "uniform") 1L else 0L

    # ---- Track-creation flow: parent creates the dir once (idempotent
    # across forked workers in parallel mode), kernel writes per-chrom
    # files into it, parent registers the track on success.
    track_path <- .track_dir(track)
    if (!dir.exists(track_path)) {
        .gwith_umask(dir.create(track_path, recursive = TRUE, mode = "0777"))
    }

    # ---- Decide serial vs parallel chrom dispatch.
    # Mirrors misha's general convention: gmultitasking + gmax.processes.
    # Each chrom is independent (own state, own output file), so chrom-
    # parallelism scales near-linearly until n_workers ~ #chroms.
    all_chromids <- seq_along(chrom_key) - 1L # 0-based
    use_mt <- isTRUE(.ggetOption("gmultitasking", TRUE)) &&
        length(all_chromids) > 1L
    n_workers <- if (use_mt) {
        as.integer(min(.ggetOption("gmax.processes", 1L), length(all_chromids)))
    } else {
        1L
    }

    success <- FALSE
    tryCatch(
        {
            if (n_workers <= 1L) {
                # Serial path — single .gcall covering all chroms.
                .gcall(
                    "C_gsynth_score",
                    log_p_list,
                    flat_indices,
                    iter_starts,
                    iter_ends,
                    iter_ivids,
                    intervals,
                    track,
                    all_chromids,
                    as.integer(resolution),
                    as.integer(model$k),
                    n_policy_int,
                    sparse_policy_int,
                    mask,
                    .misha_env()
                )
            } else {
                # Parallel path — split chroms across workers, each worker
                # writes its assigned chrom files into the shared track dir.
                # Round-robin split keeps the largest chroms spread across
                # workers (chromkey is roughly size-sorted).
                groups <- split(all_chromids, seq_along(all_chromids) %% n_workers)
                results <- parallel::mclapply(groups, function(cids) {
                    tryCatch(
                        {
                            .gcall(
                                "C_gsynth_score",
                                log_p_list,
                                flat_indices,
                                iter_starts,
                                iter_ends,
                                iter_ivids,
                                intervals,
                                track,
                                as.integer(cids),
                                as.integer(resolution),
                                as.integer(model$k),
                                n_policy_int,
                                sparse_policy_int,
                                mask,
                                .misha_env()
                            )
                            list(ok = TRUE)
                        },
                        error = function(e) list(ok = FALSE, msg = conditionMessage(e))
                    )
                }, mc.cores = n_workers, mc.preschedule = FALSE)

                fails <- vapply(results, function(r) {
                    if (inherits(r, "try-error")) {
                        return(TRUE)
                    }
                    if (is.null(r) || !isTRUE(r$ok)) {
                        return(TRUE)
                    }
                    FALSE
                }, logical(1))
                if (any(fails)) {
                    msgs <- vapply(results[fails], function(r) {
                        if (is.list(r) && !is.null(r$msg)) r$msg else "<unknown>"
                    }, character(1))
                    stop(sprintf(
                        "gsynth.score parallel kernel failed in %d/%d worker(s): %s",
                        sum(fails), length(results),
                        paste(unique(msgs), collapse = "; ")
                    ), call. = FALSE)
                }
            }

            .gdb.add_track(track)

            .gtrack.attr.set(
                track, "created.by",
                sprintf(
                    "gsynth.score(model, '%s', resolution=%d)",
                    track, resolution
                ),
                TRUE
            )
            .gtrack.attr.set(track, "created.date", date(), TRUE)
            .gtrack.attr.set(track, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(
                track, "description",
                if (is.null(description)) "" else as.character(description),
                TRUE
            )
            .gtrack.attr.set(track, "type", "dense", TRUE)
            .gtrack.attr.set(track, "binsize", as.integer(resolution), TRUE)

            success <- TRUE
        },
        finally = {
            if (!success) {
                # Best-effort cleanup if kernel or registration failed.
                track_path <- tryCatch(.track_dir(track),
                    error = function(e) NULL
                )
                if (!is.null(track_path) && dir.exists(track_path)) {
                    unlink(track_path, recursive = TRUE, force = TRUE)
                }
            }
        }
    )

    invisible(NULL)
}

#' Generate random genome sequences
#'
#' Generates random DNA sequences based on nucleotide probabilities without
#' using a trained Markov model. Each nucleotide is sampled independently
#' according to the specified probabilities.
#'
#' @param intervals Genomic intervals to sample. If NULL, uses all chromosomes.
#' @param output_path Path to the output file (ignored when output_format = "vector")
#' @param output_format Output format:
#'   \itemize{
#'     \item "misha": .seq binary format (default)
#'     \item "fasta": FASTA text format
#'     \item "vector": Return sequences as a character vector (does not write to file)
#'   }
#' @param nuc_probs Nucleotide probabilities. Can be specified as:
#'   \itemize{
#'     \item A named vector: \code{c(A = 0.3, C = 0.2, G = 0.2, T = 0.3)}
#'     \item An unnamed vector in A, C, G, T order: \code{c(0.3, 0.2, 0.2, 0.3)}
#'   }
#'   Probabilities are automatically normalized to sum to 1. Default is uniform
#'   (0.25 each).
#' @param mask_copy Optional intervals to copy from the original genome instead of
#'        random sampling. Use this to preserve specific regions exactly as they
#'        appear in the reference.
#' @param preserve_n Logical; default \code{TRUE}. When \code{TRUE}, positions
#'        whose original reference is \code{N} (or \code{n}) are written to the
#'        output verbatim rather than filled with a random ACGT base. Same
#'        semantics as in \code{\link{gsynth.sample}}; \code{mask_copy}
#'        intervals take precedence.
#' @param seed Random seed for reproducibility. If NULL, uses current random state.
#' @param n_samples Number of samples to generate per interval. Default is 1.
#' @param iterator Not used: every base is drawn independently of its position.
#'        Kept for compatibility.
#'
#' @details
#' Unlike \code{\link{gsynth.sample}} which uses a trained Markov model to generate
#' sequences that preserve k-mer statistics, \code{gsynth.random} generates purely
#' random sequences where each nucleotide is sampled independently. This is useful
#' for generating baseline random sequences or sequences with specific GC content.
#'
#' \strong{Nucleotide ordering:} When using an unnamed vector for \code{nuc_probs},
#' the order is A, C, G, T. Named vectors can be in any order.
#'
#' @return When output_format is "misha" or "fasta", returns invisible NULL and
#'         writes the random sequences to output_path. When output_format is "vector",
#'         returns a character vector of sequences (length = n_intervals * n_samples):
#'         the n_samples sequences of the first row of \code{intervals}, then those of
#'         the second row and so on, in the order of the rows.
#'
#' @examples
#' gdb.init_examples()
#'
#' # Generate random sequences with uniform nucleotide probabilities
#' seqs <- gsynth.random(
#'     intervals = gintervals(1, 0, 1000),
#'     output_format = "vector",
#'     seed = 42
#' )
#'
#' # Generate GC-rich sequences (60% GC)
#' gc_rich <- gsynth.random(
#'     intervals = gintervals(1, 0, 1000),
#'     output_format = "vector",
#'     nuc_probs = c(A = 0.2, C = 0.3, G = 0.3, T = 0.2),
#'     seed = 42
#' )
#'
#' # Generate AT-rich sequences
#' at_rich <- gsynth.random(
#'     intervals = gintervals(1, 0, 1000),
#'     output_format = "vector",
#'     nuc_probs = c(A = 0.35, C = 0.15, G = 0.15, T = 0.35),
#'     seed = 42
#' )
#'
#' @seealso \code{\link{gsynth.sample}}, \code{\link{gsynth.train}}
#' @export
gsynth.random <- function(intervals = NULL,
                          output_path = NULL,
                          output_format = c("misha", "fasta", "vector"),
                          nuc_probs = c(A = 0.25, C = 0.25, G = 0.25, T = 0.25),
                          mask_copy = NULL,
                          preserve_n = TRUE,
                          seed = NULL,
                          n_samples = 1,
                          iterator = 1) {
    .gcheckroot()

    if (!is.logical(preserve_n) || length(preserve_n) != 1L || is.na(preserve_n)) {
        stop("preserve_n must be a single non-NA logical (TRUE or FALSE)", call. = FALSE)
    }

    output_format <- match.arg(output_format)

    # Validate output_path requirement
    if (output_format != "vector" && is.null(output_path)) {
        stop("output_path is required when output_format is not 'vector'", call. = FALSE)
    }
    if (output_format != "vector") {
        .gsynth_check_not_db_file(output_path, output_format)
    }

    # Validate n_samples
    n_samples <- as.integer(n_samples)
    if (is.na(n_samples) || n_samples < 1) {
        stop("n_samples must be a positive integer", call. = FALSE)
    }

    # Validate and normalize nuc_probs
    if (!is.numeric(nuc_probs) || length(nuc_probs) != 4) {
        stop("nuc_probs must be a numeric vector of length 4 (A, C, G, T)", call. = FALSE)
    }
    if (any(nuc_probs < 0)) {
        stop("nuc_probs values must be non-negative", call. = FALSE)
    }
    if (sum(nuc_probs) == 0) {
        stop("nuc_probs must have at least one positive value", call. = FALSE)
    }

    # Handle named vector - reorder to A, C, G, T
    if (!is.null(names(nuc_probs))) {
        expected_names <- c("A", "C", "G", "T")
        up_names <- toupper(names(nuc_probs))
        # Require exactly one of each of A, C, G, T (in any order, any case).
        # Loose "%in% expected_names" alone would silently accept duplicated
        # or missing names and produce NA after the match() reorder below.
        if (!setequal(up_names, expected_names) || anyDuplicated(up_names)) {
            stop("nuc_probs must be a length-4 vector named with exactly one each of A, C, G, T", call. = FALSE)
        }
        # Reorder to A, C, G, T
        nuc_probs <- nuc_probs[match(expected_names, up_names)]
    }

    # Normalize to sum to 1
    nuc_probs <- nuc_probs / sum(nuc_probs)

    # Set random seed if provided
    if (!is.null(seed)) {
        set.seed(seed)
    }

    # Get intervals (default to all chromosomes)
    if (is.null(intervals)) {
        intervals <- gintervals.all()
    }
    intervals <- .gsynth_intervals_df(intervals)

    # Check if we need to process in chunks for large genomes
    # Define chunk processor for parallel execution
    # Captures output_format, nuc_probs, mask_copy, n_samples, iterator from enclosing scope
    .process_random_chunk <- function(chunk_interval, chunk_index, chunk_seed = NULL, ...) {
        # Filter mask to this chunk's chromosome
        chunk_mask <- if (!is.null(mask_copy)) {
            mask_copy[mask_copy$chrom == chunk_interval$chrom[1], ]
        } else {
            NULL
        }

        if (output_format == "vector") {
            # Vector mode: return sequences directly
            gsynth.random(
                intervals = chunk_interval,
                output_path = NULL,
                output_format = "vector",
                nuc_probs = nuc_probs,
                mask_copy = chunk_mask,
                preserve_n = preserve_n,
                seed = chunk_seed,
                n_samples = n_samples,
                iterator = iterator
            )
        } else {
            # File mode: write to temp file and return path
            temp_file <- tempfile(fileext = if (output_format == "fasta") ".fa" else ".seq")
            gsynth.random(
                intervals = chunk_interval,
                output_path = temp_file,
                output_format = output_format,
                nuc_probs = nuc_probs,
                mask_copy = chunk_mask,
                preserve_n = preserve_n,
                seed = chunk_seed,
                n_samples = n_samples,
                iterator = iterator
            )
            temp_file
        }
    }

    # Try parallel processing for large genomes
    if (.gsynth_use_parallel(intervals)) {
        parallel_result <- .gsynth_process_parallel(
            intervals = intervals,
            output_format = output_format,
            output_path = output_path,
            process_chunk_fn = .process_random_chunk,
            max_chunk_size = .GSYNTH_MAX_CHUNK_SIZE,
            seed = seed
        )
        if (output_format == "vector") {
            message(sprintf("Generated %d random sequence(s)", length(parallel_result)))
            return(parallel_result)
        }
        message(sprintf("Random sequences written to: %s", output_path))
        return(invisible(NULL))
    }

    # Every position is in the single bin: each interval is one bin (0-based)
    flat_indices <- rep(0L, nrow(intervals))
    iter_starts <- as.integer(intervals$start)
    iter_ends <- as.integer(intervals$end)
    iter_ivids <- seq_len(nrow(intervals)) - 1L

    # Create CDF from probabilities: [P(A), P(A)+P(C), P(A)+P(C)+P(G), 1]
    # Order is A=0, C=1, G=2, T=3 (same as C++ code)
    cdf_row <- cumsum(as.numeric(nuc_probs))

    # Use k=5 for context-independent random sampling (all rows identical)
    random_k <- 5L
    random_num_kmers <- as.integer(4L^random_k)

    # Create CDF matrix: same for all contexts (no context dependency)
    # Each row is the same CDF - pure random, context-independent sampling
    cdf_matrix <- matrix(rep(cdf_row, random_num_kmers), nrow = random_num_kmers, ncol = 4, byrow = TRUE)
    cdf_list <- list(cdf_matrix)

    # Output format: 0 = misha, 1 = fasta, 2 = vector
    output_format_int <- switch(output_format,
        misha = 0L,
        fasta = 1L,
        vector = 2L
    )

    if (n_samples > 1 || output_format == "vector") {
        message(sprintf("Generating random sequences (%d samples per interval)...", n_samples))
    } else {
        message("Generating random sequences...")
    }

    # Use empty string for output_path if vector mode
    output_path_str <- if (is.null(output_path)) "" else as.character(output_path)

    # Create dummy breaks for single bin
    dummy_breaks <- c(0, 1)

    # The bases the Markov sampler fills without a context (the first k of an interval,
    # those after an N) are drawn from nuc_probs too
    result <- .gcall(
        "C_gsynth_sample",
        cdf_list,
        as.numeric(dummy_breaks),
        flat_indices,
        iter_starts,
        iter_ends,
        iter_ivids,
        intervals,
        mask_copy,
        output_path_str,
        output_format_int,
        n_samples,
        as.integer(random_k),
        as.logical(preserve_n),
        cdf_row,
        .misha_env()
    )

    if (output_format == "vector") {
        message(sprintf("Generated %d random sequence(s)", length(result)))
        return(result)
    }

    message(sprintf("Random sequences written to: %s", output_path))

    invisible(NULL)
}

#' Iteratively replace a k-mer in the genome
#'
#' Performs an iterative replacement of a \code{target} k-mer with a
#' \code{replacement} sequence. This is useful for creating synthetic genomes
#' with specific motifs removed (e.g., creating a CpG-null genome by iteratively
#' swapping CG to GC).
#'
#' @param target The k-mer sequence to remove (e.g., "CG"). Case is ignored.
#' @param replacement The replacement sequence (e.g., "GC"), of the same length
#'        as \code{target} and different from it (ignoring case). It is
#'        written in upper case.
#' @param output_path Path to the output file (ignored when output_format = "vector").
#' @param output_format Output format:
#'   \itemize{
#'     \item "misha": .seq binary format (default)
#'     \item "fasta": FASTA text format
#'     \item "vector": Return sequences as a character vector (does not write to file)
#'   }
#' @param intervals Genomic intervals to process. If NULL, uses all chromosomes.
#' @param check_composition Logical. If TRUE (default), ensures target and
#'        replacement have the same nucleotide composition (preserving exact
#'        base counts).
#'
#' @details
#' \strong{Bubble Sort / Iterative Logic:} The function scans the sequence and
#' replaces occurrences of \code{target} with \code{replacement}. If a replacement
#' creates a new instance of \code{target} (e.g., removing "CG" with "GC" in
#' the sequence "CCG" -> "CGC"), the new instance is also replaced. This continues
#' until the sequence is free of the \code{target} k-mer.
#'
#' When \code{target} and \code{replacement} are permutations of each other
#' (e.g., "CG" and "GC"), this acts as a "bubble sort" of nucleotides, moving
#' bases locally without altering the total GC content or base counts of the genome.
#'
#' @return When output_format is "misha" or "fasta", returns invisible NULL and
#'         writes to output_path. When output_format is "vector", returns a
#'         character vector of modified sequences, one for each row of
#'         \code{intervals}, in the order of the rows.
#'
#' @examples
#' \dontrun{
#' # Robust removal of all CpG dinucleotides (preserving GC%)
#' gsynth.replace_kmer(
#'     target = "CG",
#'     replacement = "GC",
#'     output_path = "genome_no_cpg.seq",
#'     output_format = "misha"
#' )
#' }
#' @export
gsynth.replace_kmer <- function(target,
                                replacement,
                                output_path = NULL,
                                output_format = c("misha", "fasta", "vector"),
                                intervals = NULL,
                                check_composition = TRUE) {
    .gcheckroot()
    output_format <- match.arg(output_format)

    # Validate inputs
    if (!is.character(target) || length(target) != 1 || nchar(target) == 0) {
        stop("target must be a non-empty string", call. = FALSE)
    }
    if (!is.character(replacement) || length(replacement) != 1 || nchar(replacement) == 0) {
        stop("replacement must be a non-empty string", call. = FALSE)
    }
    # The sequence is matched and rewritten in upper case
    target <- toupper(target)
    replacement <- toupper(replacement)
    if (target == replacement) {
        stop("target and replacement cannot be identical (the comparison ignores case)", call. = FALSE)
    }

    # Composition check for robustness
    if (check_composition) {
        t_counts <- table(strsplit(target, "")[[1]])
        r_counts <- table(strsplit(replacement, "")[[1]])
        if (!identical(t_counts, r_counts)) {
            stop(sprintf(
                "Composition mismatch between '%s' and '%s'. Set check_composition=FALSE to override.",
                target, replacement
            ), call. = FALSE)
        }
    }

    # Validate output path
    if (output_format != "vector" && is.null(output_path)) {
        stop("output_path is required when output_format is not 'vector'", call. = FALSE)
    }
    if (output_format != "vector") {
        .gsynth_check_not_db_file(output_path, output_format)
    }

    if (is.null(intervals)) {
        intervals <- gintervals.all()
    }
    intervals <- .gsynth_intervals_df(intervals)

    # Check if we need to process in chunks for large genomes
    # Define chunk processor for parallel execution
    # Captures target, replacement, output_format from enclosing scope
    .process_replace_chunk <- function(chunk_interval, chunk_index, chunk_seed = NULL, ...) {
        # a FASTA header has the interval coordinates when its chromosome has more than one
        # interval in the whole call, not in the chunk
        coords_in_headers <- sum(as.character(intervals$chrom) == as.character(chunk_interval$chrom[1])) > 1
        if (output_format == "vector") {
            # Vector mode: return sequences directly
            .gsynth_replace_kmer_run(target, replacement, chunk_interval, NULL, "vector", coords_in_headers)
        } else {
            # File mode: write to temp file and return path
            temp_file <- tempfile(fileext = if (output_format == "fasta") ".fa" else ".seq")
            .gsynth_replace_kmer_run(target, replacement, chunk_interval, temp_file, output_format, coords_in_headers)
            temp_file
        }
    }

    # Try parallel processing for large genomes
    if (.gsynth_use_parallel(intervals)) {
        parallel_result <- .gsynth_process_parallel(
            intervals = intervals,
            output_format = output_format,
            output_path = output_path,
            process_chunk_fn = .process_replace_chunk,
            max_chunk_size = .GSYNTH_MAX_CHUNK_SIZE
        )
        if (output_format == "vector") {
            return(parallel_result)
        }
        message(sprintf("Modified genome written to: %s", output_path))
        return(invisible(NULL))
    }

    message(sprintf("Iteratively replacing '%s' with '%s'...", target, replacement))

    res <- .gsynth_replace_kmer_run(target, replacement, intervals, output_path, output_format)

    if (output_format == "vector") {
        return(res)
    }

    message(sprintf("Modified genome written to: %s", output_path))
    invisible(NULL)
}

# Runs C_gsynth_replace_kmer on the intervals. coords_in_headers: whether FASTA headers name
# the interval (chrom_start_end) or only the chromosome; NA = when the chromosome has more than
# one interval among `intervals`.
.gsynth_replace_kmer_run <- function(target, replacement, intervals, output_path, output_format, coords_in_headers = NA) {
    fmt_int <- switch(output_format,
        misha = 0L,
        fasta = 1L,
        vector = 2L
    )
    # Handle NULL path for vector output
    path_str <- if (is.null(output_path)) "" else as.character(output_path)

    .gcall(
        "C_gsynth_replace_kmer",
        as.character(target),
        as.character(replacement),
        intervals,
        path_str,
        fmt_int,
        as.logical(coords_in_headers),
        .misha_env()
    )
}
