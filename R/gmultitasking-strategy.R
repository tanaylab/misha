#' Choose the multitasking strategy for gextract
#'
#' Read \code{getOption("gmultitasking.strategy", "auto")} and resolve "auto"
#' to either "tiles" (the historical misha multitask: each kid handles a tile
#' range across all tracks) or "tracks" (R-side mclapply: each worker handles
#' a track subset across all tiles). Track-parallel is a major win on
#' cold-NFS many-track gextract workloads (~5× measured on Tamar's 30-track
#' × 2.19M-bin bench) because each worker only mmap-faults its own files,
#' avoiding the working-set thrashing that 24 kids × 500 tracks creates on
#' the kernel page cache.
#'
#' Falls back to "tiles" when track-parallel doesn't apply (single track,
#' file/bigset output, no iterator, 2D band iteration, or workload too small to
#' amortize fork overhead).
#'
#' @param tracks character vector of track expressions
#' @param intervals data.frame of intervals (or NULL for big intervals sets)
#' @param file optional output file path (NULL = data.frame return)
#' @param intervals.set.out optional bigset output name
#' @param band optional 2D band parameter
#' @return one of "tiles" or "tracks"
#' @keywords internal
.gmultitasking_strategy <- function(tracks, intervals, iterator = NULL,
                                    file = NULL, intervals.set.out = NULL,
                                    band = NULL) {
    strategy <- getOption("gmultitasking.strategy", "auto")

    # File / bigset output is only written by the tile path, whatever the
    # option says: track-parallel workers would drop it and return a data.frame.
    if (!is.null(file) || !is.null(intervals.set.out)) {
        return("tiles")
    }

    # Without an iterator each track-parallel worker would take one from its own
    # expressions, not from all of them, and the columns would not match.
    if (is.null(iterator)) {
        return("tiles")
    }

    # Explicit override wins for everything else.
    if (identical(strategy, "tiles") || identical(strategy, "tracks")) {
        return(strategy)
    }
    if (!identical(strategy, "auto")) {
        warning(
            sprintf(
                "Unknown gmultitasking.strategy '%s'; falling back to 'auto'.",
                as.character(strategy)
            ),
            call. = FALSE
        )
    }

    if (!is.null(band)) {
        return("tiles")
    }

    # Track-parallel only pays off for INTERVAL-BASED iterators — those that
    # produce one row per (caller-defined) interval rather than streaming a
    # bin scan over a chrom range. For streaming iterators (numeric bin size,
    # numeric 2D rect, or NULL → implicit dense scan) tile-parallel can
    # split the bin range across `gmax.processes` workers while
    # track-parallel is capped at `length(tracks)` workers (each scanning
    # the FULL bin range on its track subset). On a 10.7M-bin streaming
    # scan this measured 6–17× SLOWER for track-parallel — never auto-trigger.
    #
    # Accepted as interval-based:
    #   - a data.frame (intervals literal)
    #   - a length-1 character that names a saved intervals set
    #     (gextract resolves this to the same row-geometry as a data.frame)
    # Rejected as streaming (or unknown — stay safe):
    #   - numeric / numeric vector
    #   - NULL (implicit iterator, depends on track types)
    #   - character that names a TRACK (dense → streaming; sparse untested
    #     in this branch — opt in explicitly via options(strategy="tracks"))
    is_interval_iter <- FALSE
    if (is.data.frame(iterator)) {
        is_interval_iter <- TRUE
    } else if (is.character(iterator) && length(iterator) == 1L) {
        is_interval_iter <- tryCatch(gintervals.exists(iterator),
            error = function(e) FALSE
        )
    }
    if (!is_interval_iter) {
        return("tiles")
    }

    # Want enough tracks AND enough intervals to amortize fork+merge cost.
    # Empirical (n106 strategy-matrix bench, 3 chroms, cold + warm cache):
    #   - 8 tracks × 90K intervals: tracks 1.4× faster cold, neutral warm
    #   - 15 tracks × 90K intervals: 1.4× cold, 1.0× warm
    #   - 30 tracks × 90K intervals: 1.3× cold, 1.0× warm
    #   - dense_iv (105K rows): 1.9-2.1× cold across all sizes
    # Below 8 tracks the track-parallel parallelism is too capped and the
    # warm-cache penalty starts to bite.
    if (length(tracks) < 8) {
        return("tiles")
    }

    n_intervals <- tryCatch(
        if (is.data.frame(intervals)) nrow(intervals) else NA_integer_,
        error = function(e) NA_integer_
    )
    if (is.na(n_intervals)) {
        # Couldn't size the intervals (big-set on disk) — stay conservative.
        return("tiles")
    }
    # Even tiny iterators on many tracks aren't worth the fork overhead.
    if (n_intervals < 1000L) {
        return("tiles")
    }

    "tracks"
}

# The most rows that gextract gives over 1D intervals: for a bin size, the bins that each interval overlaps; for
# iterator intervals (a data frame or the name of a set), one for each of them and of the intervals, whose
# intersections cannot be more when the intervals do not overlap. Inf when it is not known in advance.
.gextract_most_rows <- function(intervals, iterator) {
    if (!is.data.frame(intervals) || !isTRUE(.gintervals.is1d(intervals))) {
        return(Inf)
    }
    if (is.numeric(iterator) && length(iterator) == 1 && isTRUE(iterator >= 1)) {
        binsize <- floor(iterator)
        return(sum(pmax(ceiling(intervals$end / binsize) - floor(intervals$start / binsize), 1)))
    }
    if (is.character(iterator) && length(iterator) == 1 && iterator %in% get("GINTERVS", envir = .misha)) {
        sizes <- gintervals.chrom_sizes(iterator)
        num_iterator <- if ("chrom" %in% names(sizes)) sum(sizes$size) else Inf
    } else if (is.data.frame(iterator) && isTRUE(.gintervals.is1d(iterator))) {
        num_iterator <- nrow(iterator)
    } else {
        return(Inf)
    }

    n <- nrow(intervals)
    if (n > 1) {
        chroms <- as.character(.gnormalize_chrom_names(intervals)$chrom)
        ord <- order(chroms, intervals$start)
        prev <- ord[-n]
        nxt <- ord[-1]
        if (any(chroms[prev] == chroms[nxt] & intervals$start[nxt] < intervals$end[prev])) {
            return(Inf)
        }
    }
    num_iterator + n
}

#' Track-parallel gextract via mclapply
#'
#' Splits \code{tracks} into chunks across at most \code{getOption("gmax.processes")}
#' worker processes. Each worker runs gextract on its track subset with
#' \code{gmultitasking=FALSE} so misha's tile-parallel multitask doesn't nest.
#' Results are merged column-wise: interval/intervalID columns come from the
#' first worker, value columns are cbind'd from each.
#'
#' @keywords internal
.gextract_track_parallel <- function(intervals, tracks, colnames, iterator,
                                     band, file, intervals.set.out, envir) {
    if (.Platform$OS.type != "unix") {
        # mclapply forks; on Windows fall back to the regular tile-parallel path.
        return(.gcall(
            "gextract_multitask", intervals, tracks, colnames,
            iterator, band, file, intervals.set.out, "id", envir
        ))
    }

    n_workers <- as.integer(.ggetOption("gmax.processes"))
    if (is.na(n_workers) || n_workers < 1) n_workers <- 1L
    n_workers <- min(n_workers, length(tracks))

    # Split track expressions across workers. Round-robin assignment helps
    # balance per-track cost when tracks have similar sizes; `assignment` records
    # which worker each original track position went to, so the merge below can
    # restore the requested column order (the round-robin split scrambles it).
    assignment <- rep(seq_len(n_workers), length.out = length(tracks))
    chunks <- split(tracks, assignment)
    if (!is.null(colnames)) {
        chunks_names <- split(colnames, assignment)
    } else {
        chunks_names <- replicate(n_workers, NULL, simplify = FALSE)
    }

    # Disable the C++ multitask inside each worker — we already forked here.
    # A warning raised inside a forked worker never reaches the user: mclapply's
    # child exits without returning its warning list. Each worker therefore
    # collects its warnings and hands them back with the result.
    worker <- function(idx) {
        old_mt <- options(gmultitasking = FALSE)
        on.exit(options(old_mt), add = TRUE)
        warnings <- character(0)
        res <- withCallingHandlers(
            .gcall(
                "C_gextract", intervals, chunks[[idx]], chunks_names[[idx]],
                iterator, band, NULL, NULL, "id", envir
            ),
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        list(res = res, warnings = warnings)
    }

    worker_out <- parallel::mclapply(seq_len(n_workers), worker,
        mc.cores = n_workers, mc.preschedule = FALSE
    )

    # A worker that died (killed by the OOM killer, a segfault) comes back from
    # mclapply as NULL, with only a warning from mccollect. Its columns would be
    # missing from the result, so fail as the tile strategy does.
    dead <- vapply(worker_out, function(w) {
        !inherits(w, "try-error") && !(is.list(w) && "res" %in% names(w))
    }, logical(1))
    n_dead <- sum(dead) + max(0L, n_workers - length(worker_out))
    if (n_dead > 0) {
        stop(sprintf(
            "track-parallel gextract: %d of %d worker processes ended without returning a result (killed, e.g. by the out-of-memory killer, or crashed)",
            n_dead, n_workers
        ), call. = FALSE)
    }

    # Surface any worker errors.
    errs <- vapply(worker_out, inherits, logical(1), what = "try-error")
    if (any(errs)) {
        first_err <- attr(worker_out[[which(errs)[1]]], "condition")
        stop(if (!is.null(first_err)) {
            conditionMessage(first_err)
        } else {
            "track-parallel gextract worker failed"
        }, call. = FALSE)
    }

    # Every worker sees the same scope and iterator, so the same message comes
    # back from each of them; raise each distinct one once.
    for (msg in unique(unlist(lapply(worker_out, `[[`, "warnings")))) {
        warning(msg, call. = FALSE)
    }
    results <- lapply(worker_out, `[[`, "res")
    nullish <- vapply(results, is.null, logical(1))
    if (all(nullish)) {
        return(NULL)
    }

    # Pick the first non-null result as the row scaffold; cbind value columns
    # from every worker.
    first_idx <- which(!nullish)[1]
    base <- results[[first_idx]]
    n_track_cols <- length(chunks[[first_idx]])

    # Identify which columns are intervals/intervalID vs value columns. The
    # final column is intervalID for 1D output (per gextract.cpp); intervals
    # cols are the leading 3 (chrom/start/end) or 6 (2D).
    n_total <- ncol(base)
    iv_n <- if ("chrom2" %in% names(base)) 6L else 3L
    has_id <- isTRUE(names(base)[n_total] == "intervalID")
    val_cols_first <- seq.int(iv_n + 1L, n_total - as.integer(has_id))

    out_value_cols <- list()
    out_value_names <- character(0)
    orig_pos <- integer(0)
    for (i in seq_len(n_workers)) {
        if (nullish[i]) next
        n_chunk <- length(chunks[[i]])
        # value columns occupy positions [iv_n+1 .. iv_n+n_chunk]
        idx <- seq.int(iv_n + 1L, iv_n + n_chunk)
        out_value_cols[[length(out_value_cols) + 1L]] <- results[[i]][, idx, drop = FALSE]
        out_value_names <- c(out_value_names, names(results[[i]])[idx])
        # original track positions handled by worker i, in chunk order
        orig_pos <- c(orig_pos, which(assignment == i))
    }
    # Restore the requested track order: the round-robin split emits columns as
    # worker1's tracks, worker2's, ... which is not the caller's track order.
    ord <- order(orig_pos)

    # cbind() of data frames goes through data.frame(), which expands each
    # argument's row names and checks them: O(rows) per worker, seconds for a
    # million rows over 24 workers. When every result has the same number of
    # rows and automatic row names, and no column name is empty, NA or a
    # duplicated interval column, the columns are joined as lists into the
    # object the two cbind() calls below return.
    n_rows <- .row_names_info(base, 2L)
    iv_names <- names(base)[seq_len(iv_n)]
    col_names <- c(iv_names, out_value_names)
    plain <- n_rows > 0L && !anyNA(col_names) && all(nzchar(col_names)) &&
        !anyDuplicated(iv_names) &&
        all(vapply(results[!nullish], function(r) {
            rn <- .row_names_info(r, 0L)
            is.data.frame(r) && is.integer(rn) && length(rn) == 2L && is.na(rn[1L]) && abs(rn[2L]) == n_rows
        }, logical(1)))
    if (plain) {
        value_names <- out_value_names[ord]
        if (anyDuplicated(value_names)) value_names <- make.unique(value_names)
        out <- c(.subset(base, seq_len(iv_n)), unlist(out_value_cols, recursive = FALSE, use.names = FALSE)[ord])
        names(out) <- c(iv_names, value_names)
        class(out) <- "data.frame"
        attr(out, "row.names") <- .set_row_names(n_rows)
    } else {
        value_df <- do.call(cbind, out_value_cols)
        names(value_df) <- out_value_names
        value_df <- value_df[, ord, drop = FALSE]
        iv_df <- base[, seq_len(iv_n), drop = FALSE]
        out <- cbind(iv_df, value_df)
    }
    if (has_id) {
        out[["intervalID"]] <- base[["intervalID"]]
    }
    rownames(out) <- NULL
    class(out) <- "data.frame"
    out
}
