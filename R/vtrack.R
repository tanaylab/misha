.gvtrack <- function(vtrack) {
    vtrackstr <- do.call(.gexpr2str, list(substitute(vtrack)), envir = parent.frame())
    if (!is.character(vtrackstr) || length(vtrackstr) != 1) {
        stop(sprintf("Virtual track must be specified as a character string"), call. = FALSE)
    }

    if (is.na(match(vtrackstr, gvtrack.ls()))) {
        stop(sprintf("Virtual track %s does not exist", vtrackstr), call. = FALSE)
    }
    vtrackstr
}

.gvtrack.get <- function(vtrackstr) {
    if (is.na(match(vtrackstr, gvtrack.ls()))) {
        stop(sprintf("Virtual track %s does not exist", vtrackstr), call. = FALSE)
    }

    gwd <- get("GWD", envir = .misha)
    get("GVTRACKS", envir = .misha)[[gwd]][[vtrackstr]]
}

.gvtrack.set <- function(vtrackstr, var) {
    if (exists("GVTRACKS", envir = .misha)) {
        gvtracks <- get("GVTRACKS", envir = .misha)
    } else {
        gvtracks <- list()
    }

    gwds <- names(gvtracks)
    if (!is.list(gvtracks) || (length(gvtracks) && !is.character(gwds)) || length(gvtracks) != length(gwds)) {
        stop("Invalid format of GVTRACKS variable.\nTo continue working with virtual tracks please remove this variable from the environment.", call. = FALSE)
    }

    gwd <- get("GWD", envir = .misha)
    idx1 <- match(gwd, gwds)
    if (is.na(idx1)) {
        gwds <- c(gwds, gwd)
        idx1 <- length(gwds)
        gvtracks[[idx1]] <- list()
    }

    vtracks <- gvtracks[[idx1]]
    names(gvtracks) <- gwds

    vtracknames <- names(vtracks)
    if (!is.list(vtracks) || (length(vtracks) && !is.character(vtracknames)) || length(vtracks) != length(vtracknames)) {
        stop("Invalid format of GVTRACKS variable.\nTo continue working with virtual tracks please remove this variable from the environment.", call. = FALSE)
    }

    idx2 <- match(vtrackstr, vtracknames)
    if (is.na(idx2)) {
        if (.gtrack_listed(vtrackstr)) {
            stop(sprintf("Track %s already exists", vtrackstr), call. = FALSE)
        }

        if (!is.na(match(vtrackstr, get("GINTERVS", envir = .misha)))) {
            stop(sprintf("Interval %s already exists", vtrackstr), call. = FALSE)
        }

        if (.ggetOption(".gautocompletion", FALSE) && exists(vtrackstr, envir = .misha)) {
            stop(sprintf("Variable \"%s\" shadows the name of identically named virtual track.\nPlease remove this variable from the environment or switch off autocompletion mode.", vtrackstr), call. = FALSE)
        }

        vtracknames <- c(vtracknames, vtrackstr)
        idx2 <- length(vtracknames)
    }

    gvtracks[[idx1]][[idx2]] <- var

    if (!is.null(var)) {
        names(gvtracks[[idx1]]) <- vtracknames

        envir <- .misha_env()
        assign("GVTRACKS", gvtracks, envir$.misha)

        # For multi-db support: switch to source track's database context
        # before calling gcheck_vtrack which needs to resolve the track path
        if (is.character(var$src)) {
            .with_track_context(var$src, function() {
                .gcall("gcheck_vtrack", vtrackstr, envir)
            })
        } else {
            .gcall("gcheck_vtrack", vtrackstr, envir)
        }
    }

    success <- FALSE
    old.gvtracks <- NULL
    if (exists("GVTRACKS", envir = .misha)) {
        old.gvtracks <- get("GVTRACKS", envir = .misha)
    }

    success <- FALSE
    tryCatch({
        assign("GVTRACKS", gvtracks, envir = .misha)
        success <- TRUE
    })
}

.set_vtrack_iterator_1d <- function(vtrackstr, dim = NULL, sshift = 0, eshift = 0) {
    var <- .gvtrack.get(vtrackstr)
    itr <- list()
    itr$type <- "1d"
    itr$dim <- dim
    itr$sshift <- sshift
    itr$eshift <- eshift
    var$itr <- itr
    .gvtrack.set(vtrackstr, var)
}

# =============================================================================
# Virtual Track Function Parameter Handlers
# =============================================================================
# Each handler validates and processes parameters for a specific function type.
# Handlers return the processed params list, or stop() on validation errors.

#' Stop with an informative error if 'dots' contains names outside 'accepted'
#'
#' Used by every '.vtrack_params_*' handler (and by gvtrack.create itself, for
#' functions with no handler) to reject misspelled/unknown parameter names
#' instead of silently ignoring them. Unnamed elements are also rejected.
#' @noRd
.vtrack_check_unknown_params <- function(func, dots, accepted) {
    if (length(dots) == 0) {
        return(invisible(NULL))
    }
    nm <- names(dots)
    if (is.null(nm)) {
        nm <- rep("", length(dots))
    }
    unknown <- unique(nm[!nzchar(nm) | !(nm %in% accepted)])
    if (length(unknown) == 0) {
        return(invisible(NULL))
    }
    unknown <- ifelse(nzchar(unknown), unknown, "<unnamed>")
    key_list <- paste(sprintf("'%s'", unknown), collapse = ", ")
    func_label <- if (is.null(func)) "NULL" else func
    plural <- if (length(unknown) > 1) "s" else ""
    if (length(accepted) == 0) {
        stop(sprintf(
            "function '%s' does not accept parameter%s %s; this function takes no additional named parameters",
            func_label, plural, key_list
        ), call. = FALSE)
    }
    stop(sprintf(
        "function '%s' does not accept parameter%s %s; accepted parameters are: %s",
        func_label, plural, key_list, paste(accepted, collapse = ", ")
    ), call. = FALSE)
}

#' Stop if the same call supplies parameters both via 'params' and via '...'
#'
#' 'params' and the named '...' arguments are two alternative spellings of the
#' same parameter set, and every '.vtrack_params_*' handler resolves the
#' ambiguity by ignoring '...' whenever 'params' is given (it does
#' 'dots <- params'). That silently drops the named arguments and returns the
#' default-valued result, so the combination is rejected instead. Called once
#' from gvtrack.create() for every function that has a handler.
#' @noRd
.vtrack_check_params_dots_collision <- function(func, params, dots) {
    if (is.null(params) || length(dots) == 0) {
        return(invisible(NULL))
    }
    nm <- names(dots)
    if (is.null(nm)) {
        nm <- rep("", length(dots))
    }
    nm <- ifelse(nzchar(nm), nm, "<unnamed>")
    key_list <- paste(sprintf("'%s'", unique(nm)), collapse = ", ")
    stop(sprintf(
        "function '%s': parameters supplied both via 'params' and as named argument%s %s. These are two alternative ways of passing the same parameters - the named arguments would be ignored, so supply either 'params = list(...)' or the named arguments, not both.",
        if (is.null(func)) "NULL" else func,
        if (length(unique(nm)) > 1) "s" else "", key_list
    ), call. = FALSE)
}

#' Validate and process PWM function parameters
#' @noRd
.vtrack_params_pwm <- function(func, params, dots) {
    if (!is.null(params)) {
        if (!is.list(params) || !("pssm" %in% names(params))) {
            stop("pwm function requires a list with at least 'pssm' matrix parameter")
        }
        dots <- params
    }

    .vtrack_check_unknown_params(func, dots, c(
        "pssm", "bidirect", "prior", "extend", "strand",
        "spat_factor", "spat_bin", "spat_min", "spat_max", "score.thresh"
    ))

    if (!("pssm" %in% names(dots))) {
        stop("pwm function requires a 'pssm' matrix parameter")
    }

    # 'score.thresh' decides what pwm.count counts, and no value is right for
    # every PSSM: a misha PWM score is a log-likelihood (a sum of log p over
    # the PSSM rows), so its usable range depends entirely on the matrix, the
    # prior and the spatial weights. The old default of 0 sat above the whole
    # range of any non-deterministic PSSM and silently counted nothing. Require
    # it, as the pwm.edit_distance family already does.
    if (identical(func, "pwm.count") && is.null(dots$score.thresh)) {
        stop("pwm.count requires a 'score.thresh' parameter. PWM scores are log-likelihoods, so there is no default that suits every PSSM - pick a threshold from the score distribution of your own matrix, e.g. with a 'pwm' or 'pwm.max' virtual track.", call. = FALSE)
    }

    pssm <- dots$pssm
    bidirect <- if (!is.null(dots$bidirect)) dots$bidirect else TRUE
    prior <- if (!is.null(dots$prior)) dots$prior else 0.01
    extend <- if (!is.null(dots$extend)) dots$extend else TRUE
    strand <- if (!is.null(dots$strand)) dots$strand else 1

    # Optional spatial parameters
    spat_factor <- dots$spat_factor
    spat_bin <- dots$spat_bin
    spat_min <- dots$spat_min
    spat_max <- dots$spat_max

    # Score threshold: required for pwm.count (checked above), ignored by the
    # other members of the family, which keep accepting it for compatibility.
    score.thresh <- if (!is.null(dots$score.thresh)) dots$score.thresh else 0

    if (identical(func, "pwm.count")) {
        score.thresh <- .coerce_score_thresh(score.thresh)
    }

    pssm <- .coerce_pssm_matrix(
        pssm,
        numeric_msg = "PSSM must be a numeric matrix or data frame with numeric columns",
        ncol_msg = "PSSM must have columns named A, C, G, T",
        colnames_msg = "PSSM must have columns named A, C, G, T"
    )

    if (!is.numeric(prior) || prior < 0 || prior > 1) {
        stop("prior must be a number between 0 and 1")
    }

    if (!is.logical(bidirect)) {
        stop("bidirect must be TRUE or FALSE")
    }

    if (!is.logical(extend)) {
        stop("extend must be TRUE or FALSE")
    }

    if (strand != 1 && strand != -1) {
        stop("strand must be 1 or -1")
    }

    # Validate spatial parameters if provided
    if (!is.null(spat_factor)) {
        if (!is.numeric(spat_factor) || any(spat_factor <= 0)) {
            stop("spat_factor must be a numeric vector with all positive values")
        }
        if (is.null(spat_bin)) {
            spat_bin <- 1L
        }
        if (!is.numeric(spat_bin) || spat_bin <= 0) {
            stop("spat_bin must be a positive integer")
        }
        spat_bin <- as.integer(spat_bin)
    }

    # 1-based positions: 0 used to become -1 below and start the scan one base
    # before the sequence
    for (nm in c("spat_min", "spat_max")) {
        v <- dots[[nm]]
        if (!is.null(v) && (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 1)) {
            stop(sprintf("%s must be a single 1-based position (>= 1)", nm), call. = FALSE)
        }
    }
    if (!is.null(spat_max) && spat_max - (if (is.null(spat_min)) 1 else spat_min) + 1 < nrow(pssm)) {
        stop(sprintf("the spat_min..spat_max window is shorter than the motif (%d bp), so no position can be scored", nrow(pssm)), call. = FALSE)
    }

    # Build params with processed values
    result <- list(
        pssm = pssm,
        bidirect = bidirect,
        prior = prior,
        extend = extend,
        strand = strand,
        score.thresh = score.thresh
    )

    # Handle spat_min/spat_max coordinate conversion
    if (!is.null(spat_min)) {
        result$spat_min <- as.integer(spat_min - 1)
    }
    if (!is.null(spat_max)) {
        motif_length <- nrow(pssm)
        adjusted_spat_max <- (spat_max - 1) - motif_length + 1
        result$spat_max <- as.integer(adjusted_spat_max)
    }

    # Add spatial weighting parameters if provided
    if (!is.null(spat_factor)) {
        result$spat_factor <- spat_factor
        result$spat_bin <- spat_bin
    }

    result
}

#' Validate and process potts function parameters
#'
#' A whole model object handed over as `params` may carry any number of fields
#' its fit happened to produce - far more than the eight this family reads - so
#' unknown names are IGNORED there rather than rejected. That is what lets a
#' fitted Potts model be passed verbatim, with no extra dependency here, no
#' subsetting at the call site, and no list of another package's field names
#' hardcoded here to go stale. Named arguments are typed by hand, where an
#' unknown name is a typo worth catching - a misspelled `bidirect` would
#' silently score one strand - so those stay checked against the allowlist.
#' `.coerce_potts_model()` cross-checks `width` against `nrow(e)` when present.
#' @noRd
.vtrack_params_potts <- function(func, params, dots) {
    # Every field is read with `[[`, never `$`. A model handed over as `params`
    # bypasses the allowlist below - that is the point, so a whole fitted model
    # needs no subsetting - and `$` partial-matches, so a model carrying
    # `bidirectional` or `strand_prior` had it silently read as `bidirect` or
    # `strand` and scored something the caller never asked for. The same class
    # of defect as the `J` reader in .coerce_potts_model().
    from_params <- !is.null(params)
    if (from_params) {
        if (!is.list(params) || !("e" %in% names(params))) {
            stop("potts functions require a list with at least an 'e' matrix parameter", call. = FALSE)
        }
        dots <- params
    }

    if (!from_params) {
        .vtrack_check_unknown_params(func, dots, c(
            "e", "J", "pairs", "intercept", "bidirect", "extend", "strand",
            "score.thresh", "width", "pair_strength", "attr", "link", "max_edits"
        ))
    }

    if (!("e" %in% names(dots))) {
        stop("potts functions require an 'e' matrix parameter", call. = FALSE)
    }

    # Same contract as pwm.count: a Potts score is an energy whose usable range
    # depends entirely on the model, so no default suits every one.
    if (identical(func, "potts.count") && is.null(dots[["score.thresh"]])) {
        stop("potts.count requires a 'score.thresh' parameter. A Potts score is an energy, so there is no default that suits every model - pick a threshold from the score distribution of your own model, e.g. with a 'potts' or 'potts.max' virtual track.", call. = FALSE)
    }

    score.thresh <- if (!is.null(dots[["score.thresh"]])) dots[["score.thresh"]] else 0
    if (identical(func, "potts.count")) {
        score.thresh <- .coerce_score_thresh(score.thresh)
    }

    # .potts_params() is the same builder gseq.potts() uses, so the two entry
    # points cannot drift on validation or on the list's shape.
    p <- .potts_params(dots,
        bidirect = if (!is.null(dots[["bidirect"]])) dots[["bidirect"]] else TRUE,
        extend = if (!is.null(dots[["extend"]])) dots[["extend"]] else TRUE,
        strand = if (!is.null(dots[["strand"]])) dots[["strand"]] else 1,
        score.thresh = score.thresh,
        what = sprintf("virtual track function '%s'", func)
    )
    # Only potts.max: for a log-sum-exp, a count or a position the best single
    # substitution does not decompose by anchor. Left out of the list at 0, so
    # existing potts vtracks keep their params unchanged.
    max_edits <- dots[["max_edits"]]
    if (!is.null(max_edits)) {
        if (!identical(func, "potts.max")) {
            stop(sprintf("max_edits is supported by potts.max only, not by '%s'", func), call. = FALSE)
        }
        if (!is.numeric(max_edits) || length(max_edits) != 1L ||
            is.na(max_edits) || !(max_edits %in% c(0, 1))) {
            stop(sprintf("virtual track function '%s': max_edits must be 0 or 1", func), call. = FALSE)
        }
        if (max_edits == 1) {
            p$max_edits <- 1L
        }
    }
    p
}

#' Validate and process kmer function parameters
#' @noRd
.vtrack_params_kmer <- function(func, params, dots) {
    kmer_params <- NULL

    if (!is.null(params)) {
        if (is.list(params)) {
            if (!("kmer" %in% names(params))) {
                stop("kmer function requires a list with at least 'kmer' parameter")
            }
            kmer_params <- params
        }
    } else if ("kmer" %in% names(dots)) {
        kmer_params <- dots
    } else {
        stop("kmer functions require a 'kmer' parameter")
    }

    .vtrack_check_unknown_params(func, kmer_params, c("kmer", "extend", "strand"))

    kmer_params$extend <- if (!is.null(kmer_params$extend)) kmer_params$extend else TRUE
    kmer_params$strand <- if (!is.null(kmer_params$strand)) kmer_params$strand else 0

    # Validate required kmer parameter
    if (!("kmer" %in% names(kmer_params)) || !is.character(kmer_params$kmer) || length(kmer_params$kmer) != 1) {
        stop("kmer parameter must be a single string")
    }

    if (nchar(kmer_params$kmer) == 0) {
        stop("kmer sequence cannot be empty")
    }

    if (kmer_params$kmer == grevcomp(kmer_params$kmer) && kmer_params$strand == 0) {
        warning(paste0("kmer sequence '", kmer_params$kmer, "' is palindromic, please set strand to 1 or -1 to avoid double counting"))
    }

    kmer_params
}

#' Validate and process PWM edit distance function parameters
#' @noRd
.vtrack_params_pwm_edit_distance <- function(func, params, dots) {
    if (!is.null(params)) {
        if (!is.list(params) || !("pssm" %in% names(params))) {
            stop("pwm edit distance functions require a list with at least 'pssm' matrix parameter")
        }
        dots <- params
    }

    .vtrack_check_unknown_params(func, dots, c(
        "pssm", "score.thresh", "max_edits", "max_indels", "score.min", "score.max",
        "bidirect", "prior", "extend", "strand", "direction"
    ))

    if (!("pssm" %in% names(dots))) {
        stop("pwm edit distance functions require a 'pssm' matrix parameter")
    }
    if (!("score.thresh" %in% names(dots))) {
        stop("pwm edit distance functions require a 'score.thresh' parameter")
    }

    pssm <- dots$pssm
    score.thresh <- dots$score.thresh
    max_edits <- dots$max_edits # Optional, can be NULL
    max_indels <- dots$max_indels # Optional, can be NULL
    score.min <- dots$score.min # Optional, can be NULL
    score.max <- dots$score.max # Optional, can be NULL
    bidirect <- if (!is.null(dots$bidirect)) dots$bidirect else TRUE
    prior <- if (!is.null(dots$prior)) dots$prior else 0.01
    extend <- if (!is.null(dots$extend)) dots$extend else TRUE
    strand <- if (!is.null(dots$strand)) dots$strand else 1
    direction <- if (!is.null(dots$direction)) dots$direction else "above"

    pssm <- .coerce_pssm_matrix(
        pssm,
        numeric_msg = "PSSM must be a numeric matrix or data frame with numeric columns",
        ncol_msg = "PSSM must have columns named A, C, G, T",
        colnames_msg = "PSSM must have columns named A, C, G, T"
    )

    if (!is.numeric(prior) || prior < 0 || prior > 1) {
        stop("prior must be a number between 0 and 1")
    }

    if (!is.logical(bidirect)) {
        stop("bidirect must be TRUE or FALSE")
    }

    if (!is.logical(extend) && !(is.numeric(extend) && length(extend) == 1 && extend == as.integer(extend) && extend >= 0)) {
        stop("extend must be TRUE, FALSE, or a non-negative integer")
    }

    if (strand != 1 && strand != -1) {
        stop("strand must be 1 or -1")
    }

    if (!direction %in% c("above", "below")) {
        stop("direction must be 'above' or 'below'")
    }

    # Same contract as pwm.count's threshold, and the same helper: one value,
    # numbers and character/factor spellings of numbers accepted, everything
    # else rejected by name. See .coerce_score_thresh().
    score.thresh <- .coerce_score_thresh(score.thresh)

    if (!is.null(max_edits)) {
        if (!is.numeric(max_edits) || length(max_edits) != 1 || max_edits < 1) {
            stop("max_edits must be NULL or a positive integer")
        }
        max_edits <- as.integer(max_edits)
    }

    if (!is.null(max_indels)) {
        if (!is.numeric(max_indels) || length(max_indels) != 1 || max_indels < 0) {
            stop("max_indels must be NULL or a non-negative integer")
        }
        max_indels <- as.integer(max_indels)
    }

    if (!is.null(score.min)) {
        if (!is.numeric(score.min) || length(score.min) != 1) {
            stop("score.min must be NULL or a single numeric value")
        }
    }

    if (!is.null(score.max)) {
        if (!is.numeric(score.max) || length(score.max) != 1) {
            stop("score.max must be NULL or a single numeric value")
        }
    }

    # Set params with processed values
    list(
        pssm = pssm,
        score.thresh = score.thresh,
        max_edits = max_edits,
        max_indels = max_indels,
        score.min = score.min,
        score.max = score.max,
        bidirect = bidirect,
        prior = prior,
        extend = extend,
        strand = strand,
        direction = direction
    )
}

#' Validate and process PWM n_mutations function parameters
#' @noRd
.vtrack_params_pwm_n_mutations <- function(func, params, dots) {
    if (!is.null(params)) {
        if (!is.list(params) || !("pssm" %in% names(params))) {
            stop("pwm.n_mutations requires a list with at least 'pssm' matrix parameter")
        }
        dots <- params
    }

    .vtrack_check_unknown_params(func, dots, c(
        "pssm", "score.thresh", "score.min", "score.max",
        "bidirect", "prior", "extend", "strand", "direction"
    ))

    if (!("pssm" %in% names(dots))) {
        stop("pwm.n_mutations requires a 'pssm' matrix parameter")
    }
    if (!("score.thresh" %in% names(dots))) {
        stop("pwm.n_mutations requires a 'score.thresh' parameter")
    }

    pssm <- dots$pssm
    score.thresh <- dots$score.thresh
    score.min <- dots$score.min
    score.max <- dots$score.max
    bidirect <- if (!is.null(dots$bidirect)) dots$bidirect else TRUE
    prior <- if (!is.null(dots$prior)) dots$prior else 0.01
    extend <- if (!is.null(dots$extend)) dots$extend else TRUE
    strand <- if (!is.null(dots$strand)) dots$strand else 1
    direction <- if (!is.null(dots$direction)) dots$direction else "above"

    pssm <- .coerce_pssm_matrix(
        pssm,
        numeric_msg = "PSSM must be a numeric matrix or data frame with numeric columns",
        ncol_msg = "PSSM must have columns named A, C, G, T",
        colnames_msg = "PSSM must have columns named A, C, G, T"
    )

    if (!is.numeric(prior) || prior < 0 || prior > 1) {
        stop("prior must be a number between 0 and 1")
    }

    if (!is.logical(bidirect)) {
        stop("bidirect must be TRUE or FALSE")
    }

    if (!is.logical(extend) && !(is.numeric(extend) && length(extend) == 1 && extend == as.integer(extend) && extend >= 0)) {
        stop("extend must be TRUE, FALSE, or a non-negative integer")
    }

    if (strand != 1 && strand != -1) {
        stop("strand must be 1 or -1")
    }

    if (!direction %in% c("above", "below")) {
        stop("direction must be 'above' or 'below'")
    }

    # Same contract as pwm.count's threshold, and the same helper: one value,
    # numbers and character/factor spellings of numbers accepted, everything
    # else rejected by name. See .coerce_score_thresh().
    score.thresh <- .coerce_score_thresh(score.thresh)

    if (!is.null(score.min)) {
        if (!is.numeric(score.min) || length(score.min) != 1) {
            stop("score.min must be NULL or a single numeric value")
        }
    }

    if (!is.null(score.max)) {
        if (!is.numeric(score.max) || length(score.max) != 1) {
            stop("score.max must be NULL or a single numeric value")
        }
    }

    list(
        pssm = pssm,
        score.thresh = score.thresh,
        score.min = score.min,
        score.max = score.max,
        bidirect = bidirect,
        prior = prior,
        extend = extend,
        strand = strand,
        direction = direction
    )
}

#' Validate and process PWM LSE edit distance function parameters
#' @noRd
.vtrack_params_pwm_edit_distance_lse <- function(func, params, dots) {
    if (!is.null(params)) {
        if (!is.list(params) || !("pssm" %in% names(params))) {
            stop("pwm LSE edit distance functions require a list with at least 'pssm' matrix parameter")
        }
        dots <- params
    }

    .vtrack_check_unknown_params(func, dots, c(
        "pssm", "score.thresh", "max_edits", "score.min", "score.max",
        "bidirect", "prior", "extend", "strand", "direction"
    ))

    if (!("pssm" %in% names(dots))) {
        stop("pwm LSE edit distance functions require a 'pssm' matrix parameter")
    }
    if (!("score.thresh" %in% names(dots))) {
        stop("pwm LSE edit distance functions require a 'score.thresh' parameter")
    }

    pssm <- dots$pssm
    score.thresh <- dots$score.thresh
    max_edits <- dots$max_edits # Optional, can be NULL
    score.min <- dots$score.min # Optional, can be NULL
    score.max <- dots$score.max # Optional, can be NULL
    bidirect <- if (!is.null(dots$bidirect)) dots$bidirect else TRUE
    prior <- if (!is.null(dots$prior)) dots$prior else 0.01
    extend <- if (!is.null(dots$extend)) dots$extend else TRUE
    strand <- if (!is.null(dots$strand)) dots$strand else 1
    direction <- if (!is.null(dots$direction)) dots$direction else "above"

    pssm <- .coerce_pssm_matrix(
        pssm,
        numeric_msg = "PSSM must be a numeric matrix or data frame with numeric columns",
        ncol_msg = "PSSM must have columns named A, C, G, T",
        colnames_msg = "PSSM must have columns named A, C, G, T"
    )

    if (!is.numeric(prior) || prior < 0 || prior > 1) {
        stop("prior must be a number between 0 and 1")
    }

    if (!is.logical(bidirect)) {
        stop("bidirect must be TRUE or FALSE")
    }

    if (!is.logical(extend) && !(is.numeric(extend) && length(extend) == 1 && extend == as.integer(extend) && extend >= 0)) {
        stop("extend must be TRUE, FALSE, or a non-negative integer")
    }

    if (strand != 1 && strand != -1) {
        stop("strand must be 1 or -1")
    }

    if (!direction %in% c("above", "below")) {
        stop("direction must be 'above' or 'below'")
    }

    # Same contract as pwm.count's threshold, and the same helper: one value,
    # numbers and character/factor spellings of numbers accepted, everything
    # else rejected by name. See .coerce_score_thresh().
    score.thresh <- .coerce_score_thresh(score.thresh)

    if (!is.null(max_edits)) {
        if (!is.numeric(max_edits) || length(max_edits) != 1 || max_edits < 1) {
            stop("max_edits must be NULL or a positive integer")
        }
        max_edits <- as.integer(max_edits)
    }

    if (!is.null(score.min)) {
        if (!is.numeric(score.min) || length(score.min) != 1) {
            stop("score.min must be NULL or a single numeric value")
        }
    }

    if (!is.null(score.max)) {
        if (!is.numeric(score.max) || length(score.max) != 1) {
            stop("score.max must be NULL or a single numeric value")
        }
    }

    # Set params with processed values
    list(
        pssm = pssm,
        score.thresh = score.thresh,
        max_edits = max_edits,
        score.min = score.min,
        score.max = score.max,
        bidirect = bidirect,
        prior = prior,
        extend = extend,
        strand = strand,
        direction = direction
    )
}

#' Validate and process masked function parameters
#' @noRd
.vtrack_params_masked <- function(func, params, dots) {
    if (length(dots) > 0) {
        warning("masked.count and masked.frac functions do not accept parameters; ignoring extra arguments")
    }
    list()
}

#' Validate and process neighbor.count function parameters
#' @noRd
.vtrack_params_neighbor_count <- function(func, params, dots) {
    .vtrack_check_unknown_params(func, dots, character(0))

    if (is.null(params)) {
        params <- 0
    }

    if (!is.numeric(params) || length(params) != 1 || is.na(params)) {
        stop("neighbor.count requires 'params' to be a single numeric value")
    }

    params <- as.numeric(params)

    if (params < 0) {
        stop("neighbor.count requires 'params' to be non-negative")
    }

    params
}

# Dispatch table mapping function names to their parameter handlers
# Functions not in this table use default parameter handling (pass-through)
.VTRACK_PARAM_HANDLERS <- list(
    pwm = .vtrack_params_pwm,
    pwm.max = .vtrack_params_pwm,
    pwm.max.pos = .vtrack_params_pwm,
    pwm.count = .vtrack_params_pwm,
    potts = .vtrack_params_potts,
    potts.max = .vtrack_params_potts,
    potts.max.pos = .vtrack_params_potts,
    potts.count = .vtrack_params_potts,
    kmer.count = .vtrack_params_kmer,
    kmer.frac = .vtrack_params_kmer,
    masked.count = .vtrack_params_masked,
    masked.frac = .vtrack_params_masked,
    pwm.edit_distance = .vtrack_params_pwm_edit_distance,
    pwm.edit_distance.pos = .vtrack_params_pwm_edit_distance,
    pwm.max.edit_distance = .vtrack_params_pwm_edit_distance,
    pwm.edit_distance.lse = .vtrack_params_pwm_edit_distance_lse,
    pwm.edit_distance.lse.pos = .vtrack_params_pwm_edit_distance_lse,
    pwm.n_mutations = .vtrack_params_pwm_n_mutations,
    neighbor.count = .vtrack_params_neighbor_count
)

# Functions that don't require a source track
.VTRACK_SOURCELESS_FUNCS <- c(
    "pwm", "pwm.max", "pwm.max.pos", "pwm.count",
    "potts", "potts.max", "potts.max.pos", "potts.count",
    "kmer.count", "kmer.frac",
    "masked.count", "masked.frac",
    "pwm.edit_distance", "pwm.edit_distance.pos", "pwm.max.edit_distance",
    "pwm.edit_distance.lse", "pwm.edit_distance.lse.pos",
    "pwm.n_mutations"
)

#' Creates a new virtual track
#'
#' Creates a new virtual track.
#'
#' This function creates a new virtual track named 'vtrack' with the given
#' source, function and parameters. 'src' can be either a track, intervals
#' (1D or 2D), or a data frame with intervals and a numeric value column
#' (value-based track). The tables below summarize the supported combinations.
#'
#' \strong{Value-based tracks}
#' Value-based tracks are data frames containing genomic intervals with associated
#' numeric values. They function as in-memory sparse tracks without requiring
#' track creation in the database. To create a value-based track, provide a data
#' frame with columns \code{chrom}, \code{start}, \code{end}, and one numeric
#' value column (any name is acceptable). Value-based tracks support all track-based
#' summarizer functions (e.g., \code{avg}, \code{min}, \code{max}, \code{sum},
#' \code{weighted.sum}, \code{lse}, \code{stddev}, \code{quantile}, \code{nearest}, \code{exists},
#' \code{size}, \code{first}, \code{last}, \code{sample}, and position functions), but do not
#' support overlapping intervals. They behave like sparse tracks in aggregation:
#' values are aggregated using count-based averaging (each interval contributes equally
#' regardless of length), not coverage-based averaging; \code{weighted.sum} weighs each
#' interval by its overlap with the iterator interval.
#'
#' \strong{Track-based summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab params \tab Description \cr
#'   Track \tab avg \tab NULL \tab Average track value in the iterator interval. \cr
#'   Track (1D) \tab exists \tab vals (optional) \tab Returns 1 if any value exists (or specific vals if provided), 0 otherwise. \cr
#'   Track (1D) \tab first \tab NULL \tab First value in the iterator interval. \cr
#'   Track (1D) \tab last \tab NULL \tab Last value in the iterator interval. \cr
#'   Track \tab max \tab NULL \tab Maximum track value in the iterator interval. \cr
#'   Track \tab min \tab NULL \tab Minimum track value in the iterator interval. \cr
#'   Dense / Sparse / Array track \tab nearest \tab NULL \tab Average value inside the iterator; for sparse tracks with no samples in the interval, falls back to the closest sample outside the interval (by genomic distance). \cr
#'   Track (1D) \tab sample \tab NULL \tab Uniformly sampled source value from the iterator interval. \cr
#'   Track (1D) \tab size \tab NULL \tab Number of non-NaN values in the iterator interval. \cr
#'   Dense / Sparse / Array track \tab stddev \tab NULL \tab Unbiased standard deviation of values in the iterator interval. \cr
#'   Dense / Sparse / Array track \tab sum \tab NULL \tab Sum of the values of the bins (dense) or intervals (sparse, array) that the iterator interval touches. Each counts in full, also when the interval covers only part of it: a 312 bp window (iterator 32, \code{sshift = -140}, \code{eshift = 140}) over a 20 bp track touches 16 or 17 bins depending on where it starts, so on a track that is 1 everywhere \code{sum} alternates between 16 and 17. Use \code{weighted.sum} to weigh each bin by its overlap. \cr
#'   Dense / Sparse / Array track \tab weighted.sum \tab NULL \tab Sum of value times overlap: each bin or interval adds its value times the number of its bp inside the iterator interval (after \code{sshift}/\code{eshift}, clipped to the chromosome), the definition \code{\link{gtrack.create_dense}} uses for \code{func = "weighted.sum"}. The 312 bp window above gives 312 on a track that is 1 everywhere; on an interval aligned with the bins it equals \code{sum} times the bin size. NaN values are skipped; \code{NaN} when no value overlaps the interval, as for \code{sum}. \cr
#'   Dense / Sparse / Array track \tab lse \tab NULL \tab Log-sum-exp of track values in the iterator interval: log(sum(exp(x))). Numerically stable. \cr
#'   Dense / Sparse / Array track \tab quantile \tab Percentile in [0, 1] \tab Quantile of values in the iterator interval. \cr
#'   Dense track \tab global.percentile \tab NULL \tab Percentile of the interval average relative to the full-track distribution. \cr
#'   Dense track \tab global.percentile.max \tab NULL \tab Percentile of the interval maximum relative to the full-track distribution. \cr
#'   Dense track \tab global.percentile.min \tab NULL \tab Percentile of the interval minimum relative to the full-track distribution. \cr
#' }
#'
#' \strong{Track position summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab params \tab Description \cr
#'   Track (1D) \tab first.pos.abs \tab NULL \tab Absolute genomic coordinate of the first value. \cr
#'   Track (1D) \tab first.pos.relative \tab NULL \tab Zero-based position (relative to interval start) of the first value. \cr
#'   Track (1D) \tab last.pos.abs \tab NULL \tab Absolute genomic coordinate of the last value. \cr
#'   Track (1D) \tab last.pos.relative \tab NULL \tab Zero-based position (relative to interval start) of the last value. \cr
#'   Track (1D) \tab max.pos.abs \tab NULL \tab Absolute genomic coordinate of the maximum value inside the iterator interval. \cr
#'   Track (1D) \tab max.pos.relative \tab NULL \tab Zero-based position (relative to interval start) of the maximum value. \cr
#'   Track (1D) \tab min.pos.abs \tab NULL \tab Absolute genomic coordinate of the minimum value inside the iterator interval. \cr
#'   Track (1D) \tab min.pos.relative \tab NULL \tab Zero-based position (relative to interval start) of the minimum value. \cr
#'   Track (1D) \tab sample.pos.abs \tab NULL \tab Absolute genomic coordinate of a uniformly sampled value. \cr
#'   Track (1D) \tab sample.pos.relative \tab NULL \tab Zero-based position (relative to interval start) of a uniformly sampled value. \cr
#' }
#'
#' For \code{max.pos.relative}, \code{min.pos.relative}, \code{first.pos.relative}, \code{last.pos.relative}, \code{sample.pos.relative},
#' iterator modifiers (including \code{sshift} /
#' \code{eshift} and 1D projections generated via \code{gvtrack.iterator}) are
#' applied before the position is reported. In other words, the returned
#' coordinate is always 0-based and measured from the start of the iterator
#' interval after all modifier adjustments.
#'
#' \strong{Interval-based summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab params \tab Description \cr
#'   1D intervals \tab distance \tab Minimal distance from center (default 0) \tab Signed distance using normalized formula when inside intervals, distance to edge when outside; see notes below for exact formula. \cr
#'   1D intervals \tab distance.center \tab NULL \tab Distance from iterator center to the closest interval center, \code{NA} if outside all intervals. \cr
#'   1D intervals \tab distance.edge \tab NULL \tab Edge-to-edge distance from iterator interval to closest source interval (like \code{gintervals.neighbors}); see notes below for strand handling. \cr
#'   1D intervals \tab coverage \tab NULL \tab Fraction of iterator length covered by source intervals (after unifying overlaps). \cr
#'   1D intervals \tab neighbor.count \tab Max distance (>= 0) \tab Number of source intervals whose edge-to-edge distance from the iterator interval is at most params, as \code{distance.edge} reports it: 0 for one that overlaps or touches (no unification). \cr
#' }
#'
#' \strong{2D track summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab params \tab Description \cr
#'   2D track \tab area \tab NULL \tab Area covered by intersections of track rectangles with the iterator interval, rectangles whose value is NaN included. \cr
#'   2D track \tab weighted.sum \tab NULL \tab Weighted sum of values where each weight equals the intersection area. NaN values are skipped; \code{NaN} when no value overlaps the interval. \cr
#'   2D track \tab exists \tab NULL \tab 1 if any object of the track (a rectangle or a point) intersects the iterator interval, 0 otherwise. \cr
#'   2D track \tab size \tab NULL \tab Number of objects that intersect the iterator interval. \cr
#'   2D track \tab first \tab NULL \tab Value of the first of these objects, in the order the track file stores them; \code{NaN} if there is none. \cr
#'   2D track \tab last \tab NULL \tab Value of the last of these objects, in the same order; \code{NaN} if there is none. \cr
#'   2D track \tab sample \tab NULL \tab Value of one of these objects, drawn uniformly; \code{NaN} if there is none. The draw follows \code{set.seed}. \cr
#'   2D track (rectangles or points) \tab quantile \tab Percentile in [0, 1] \tab Quantile of the values of these objects, NaN values skipped; \code{NaN} if there is no value. \cr
#' }
#'
#' \code{exists}, \code{size}, \code{first}, \code{last} and \code{sample} of a 2D track treat each object as one, however small its part inside the iterator interval, and unlike their 1D versions count objects whose value is NaN as well. With a \code{band} an object counts if a part of it lies both in the interval and in the band. These functions read every object of the interval; on a points track \code{area} gives the same number as \code{size}, to about 7 digits, and is much faster on large intervals.
#'
#' \code{quantile} of a 2D track also takes each object once, not weighted by its area: it is the \code{\link[stats]{quantile}} (type 7) of the values \code{gextract} of the track gives in the interval, so 0.5 is the median of the contacts that exist, not of all the cells of the map. It keeps the values of the interval in memory, up to 'getOption("gmax.data.size")' of them; beyond that it is estimated from a random sample of that size, as for 1D tracks. An interval of a whole chromosome pair reads all the pair's objects, which \code{avg}, \code{min} and \code{max} do not; the part of the track that is read stays in memory as well, unless 'options(gtrack.num.chunks)' limits it.
#'
#' On a 2D track \code{avg}, \code{min}, \code{max} and \code{weighted.sum} skip NaN values, as the 1D summarizers do, and give \code{NaN} when no value overlaps the interval; \code{avg} is the mean over the area that has a value. \code{area} counts every rectangle, so where a rectangle is NaN, \code{avg} differs from \code{weighted.sum} / \code{area}.
#'
#' \strong{Motif (PWM) summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab Key params \tab Description \cr
#'   NULL (sequence) \tab pwm \tab pssm, bidirect, prior, extend, spat_* \tab Log-sum-exp score of motif likelihoods across all anchors inside the iterator interval. \cr
#'   NULL (sequence) \tab pwm.max \tab pssm, bidirect, prior, extend, spat_* \tab Maximum log-likelihood score among all anchors (per-position union across strands). \cr
#'   NULL (sequence) \tab pwm.max.pos \tab pssm, bidirect, prior, extend, spat_* \tab 1-based position of the best-scoring anchor (signed by strand when \code{bidirect = TRUE}); coordinates are always relative to the iterator interval after any \code{gvtrack.iterator()} shifts/extensions. \cr
#'   NULL (sequence) \tab pwm.count \tab pssm, score.thresh (required), bidirect, prior, extend, strand, spat_* \tab Count of anchors scoring >= \code{score.thresh} (per-position union). \cr
#' }
#'
#' \strong{Potts (pairwise energy) summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab Key params \tab Description \cr
#'   NULL (sequence) \tab potts \tab e, J, pairs, intercept, bidirect, extend, strand \tab Log-sum-exp of the pairwise-energy score over all anchors inside the iterator interval. \cr
#'   NULL (sequence) \tab potts.max \tab e, J, pairs, intercept, bidirect, extend, strand, max_edits \tab Highest-scoring anchor; with \code{max_edits = 1}, the highest score reachable with at most one substitution. \cr
#'   NULL (sequence) \tab potts.max.pos \tab e, J, pairs, intercept, bidirect, extend, strand \tab 1-based position of the best anchor, signed by strand when \code{bidirect = TRUE}. \cr
#'   NULL (sequence) \tab potts.count \tab e, J, pairs, intercept, score.thresh (required), bidirect, extend, strand \tab Number of anchors scoring at least \code{score.thresh}. \cr
#' }
#'
#' \strong{Edit distance summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab Key params \tab Description \cr
#'   NULL (sequence) \tab pwm.edit_distance \tab pssm, score.thresh, max_edits, max_indels, score.min, score.max, direction, bidirect, prior, extend, strand \tab Minimum number of edits (substitutions + indels) needed to reach \code{score.thresh} across all windows. \cr
#'   NULL (sequence) \tab pwm.edit_distance.pos \tab pssm, score.thresh, max_edits, max_indels, score.min, score.max, direction, bidirect, prior, extend, strand \tab 1-based position of the window achieving minimum edit distance (signed by strand when bidirect). \cr
#'   NULL (sequence) \tab pwm.max.edit_distance \tab pssm, score.thresh, max_edits, max_indels, score.min, score.max, direction, bidirect, prior, extend, strand \tab Edit distance at the best-scoring PWM window (same location as pwm.max/pwm.max.pos). \cr
#' }
#'
#' \strong{Mutation count summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab Key params \tab Description \cr
#'   NULL (sequence) \tab pwm.n_mutations \tab pssm, score.thresh, score.min, score.max, direction, bidirect, prior, extend, strand \tab For each window, the number of single-base substitutions that each on its own bring the window to \code{score.thresh} (0 when the window already satisfies it, none counted when no single substitution does); the interval value is the largest of these over its windows (and strands), and NA when no window has a value. An interval that already holds a match therefore returns more than 0 when another of its windows is one substitution away. \cr
#' }
#'
#' \strong{LSE edit distance summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab Key params \tab Description \cr
#'   NULL (sequence) \tab pwm.edit_distance.lse \tab pssm, score.thresh, max_edits, score.min, score.max, direction, bidirect, prior, extend, strand \tab Minimum number of substitution edits needed to bring the LSE score (log-sum-exp of per-window PWM scores) to \code{score.thresh}. Exhaustive for k<=2; for k>=3 a heuristic (beam) search, whose count can exceed the true minimum and whose NA can mean that it found no solution rather than that none exists. \cr
#'   NULL (sequence) \tab pwm.edit_distance.lse.pos \tab pssm, score.thresh, max_edits, score.min, score.max, direction, bidirect, prior, extend, strand \tab 1-based position of an edit in the optimal edit set for raising the LSE score. Exactly "the most impactful single edit" only when one edit suffices; when the optimum needs two or more edits this is one member of that set, and which member is reported depends on scan orientation. \cr
#' }
#'
#' \strong{K-mer summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab Key params \tab Description \cr
#'   NULL (sequence) \tab kmer.count \tab kmer, extend, strand \tab Number of k-mer occurrences whose anchor lies inside the iterator interval. \cr
#'   NULL (sequence) \tab kmer.frac \tab kmer, extend, strand \tab Fraction of possible anchors within the interval that match the k-mer. \cr
#' }
#'
#' \strong{Masked sequence summarizers}
#' \tabular{llll}{
#'   Source \tab func \tab Key params \tab Description \cr
#'   NULL (sequence) \tab masked.count \tab NULL \tab Number of masked (lowercase) base pairs in the iterator interval. \cr
#'   NULL (sequence) \tab masked.frac \tab NULL \tab Fraction of base pairs in the iterator interval that are masked (lowercase). \cr
#' }
#'
#' The sections below provide additional notes for motif, potts, interval, k-mer, and masked sequence functions.
#'
#' \strong{Motif (PWM) notes}
#' \itemize{
#'   \item \code{pssm}: Position-specific scoring matrix (matrix or data frame) with columns \code{A}, \code{C}, \code{G}, \code{T}; extra columns are ignored. Each row holds the probabilities or counts of the four bases at one motif position (rows are normalized to sum to 1); log-odds or log-probability matrices are rejected, as are \code{NA} values and rows that sum to 0.
#'   \item \code{bidirect}: When TRUE (default), both strands are scanned and combined per genomic start (per-position union). The \code{strand} argument is ignored. When FALSE, only the strand specified by \code{strand} is scanned.
#'   \item \code{prior}: Pseudocount added to frequencies (default 0.01). Set to 0 to disable.
#'   \item \code{extend}: Extends the fetched sequence so boundary-anchored motifs retain full context (default TRUE). The END coordinate is padded by motif_length - 1 for all strand modes. Anchors must still start inside the iterator, so with \code{extend = FALSE} an iterator interval narrower than the model holds no anchor at all and every value comes back \code{NA}; under the default \code{extend = TRUE} the END padding supplies the missing context and such an interval is scored.
#'   \item A window containing \code{N} or any other character that is not A, C, G or T (in either case) is not scored, on either strand: it is left out, as an anchor outside the interval would be. An interval that has anchors but no scorable window gives \code{-Inf} for \code{pwm} and \code{pwm.max}, \code{NA} for \code{pwm.max.pos} and \code{0} for \code{pwm.count}: it counted, and found none. An interval with no anchor at all (narrower than the motif with \code{extend = FALSE}, or at a chromosome end that leaves no room for the motif) gives \code{NA} for all four, \code{pwm.count} included: there was nothing to count.
#'   \item \code{strand}: Used only when \code{bidirect = FALSE}; 1 scans the forward strand, -1 scans the reverse strand. The \code{*.pos} funcs report the same thing for both strands: the 1-based position of the first base of the match in forward-strand orientation.
#'   \item \code{score.thresh}: Threshold for \code{pwm.count}, and mandatory for it - there is no default, and it must be a single value.
#'     Anchors with log-likelihood >= \code{score.thresh} are counted; only one count per genomic start.
#'     PWM scores are log-likelihoods, so the usable range depends on the PSSM, the prior and any spatial
#'     weights; calibrate with a \code{pwm} or \code{pwm.max} virtual track over the same intervals before
#'     choosing one. \code{pwm}, \code{pwm.max} and \code{pwm.max.pos} accept \code{score.thresh} but ignore it.
#'   \item Spatial weighting (\code{spat_factor}, \code{spat_bin}, \code{spat_min}, \code{spat_max}): optional position-dependent weights applied in log-space. Provide a positive numeric vector \code{spat_factor}; \code{spat_bin} (integer > 0) defines bin width; \code{spat_min}/\code{spat_max} (1-based positions counted from the iterator interval start) restrict the scan to anchors at or after \code{spat_min} whose window ends at or before \code{spat_max}, and the spatial bins are counted from \code{spat_min}.
#'   \item \code{pwm.max.pos}: Positions are reported 1-based relative to the iterator interval start (after any \code{gvtrack.iterator()} shifts); \code{spat_min}/\code{spat_max} restrict which anchors are scanned but do not move this origin. Values are signed when \code{bidirect = TRUE} (positive for forward, negative for reverse). Ties are broken by scan order, which is strand-dependent: with \code{strand = 1} (and under \code{bidirect = TRUE}) the most 5' tied anchor wins and the forward strand wins a tie at the same coordinate, but \code{bidirect = FALSE, strand = -1} scans the reverse-complemented sequence and so keeps the most 3' tied anchor in forward coordinates.
#' }
#'
#' \strong{Potts (pairwise energy) notes}
#' \itemize{
#'   \item The score of one window is \code{intercept + sum_i e[i, x_i] + sum_k J_k[x_i, x_j]}: \code{e} is a \code{W x 4} matrix of per-position energies (columns \code{A}, \code{C}, \code{G}, \code{T}), and each row of \code{pairs} names a coupled pair of positions (1-based, lower position first) whose \code{4 x 4} coupling table is the matching entry of \code{J}, indexed with the lower position on the rows. The parameterisation is not unique: adding a constant to a position's four \code{e} entries, or a row or column shift to a \code{J} block, changes no score, so \code{e} is comparable across positions only in the zero-sum gauge, where \code{rowSums(e)} is 0 and every \code{J} block has zero row and column sums.
#'   \item \strong{No \code{prior} and no \code{spat_*}.} A Potts carries energies, not probabilities, so there is no pseudocount and no spatial weighting. A window containing any non-ACGT base is not scored and is left out of the reduction.
#'   \item \strong{"Counted nothing" and "nothing to count" are different answers.} An interval that has anchors but none of them scorable (for example, all \code{N}) gives \code{NaN} for \code{potts}, \code{potts.max} and \code{potts.max.pos}, and \code{0} for \code{potts.count}: it counted, and found none. An interval with no anchor at all gives \code{NaN} for all four, \code{potts.count} included - there was nothing to count, and a \code{0} would be indistinguishable from the line above. That covers an interval narrower than the model with \code{extend = FALSE}; a chromosome end with the default \code{extend = TRUE}, where the end padding is clipped at the contig boundary and the fetched sequence comes back shorter than the model; and a \code{\link{gvtrack.filter}} that leaves no unmasked part, or only parts narrower than the model.
#'   \item \code{strand}: Used only when \code{bidirect = FALSE}; it is clamped to 1 when \code{bidirect = TRUE}, as in the \code{pwm} family.
#'   \item \strong{The strand union, and the wart.} \code{potts}, \code{potts.max} and \code{potts.count} combine the two strands at each anchor by log-sum-exp; \code{potts.max.pos} takes the maximum, because it has to name a strand. So \code{potts.max} and \code{potts.max.pos} can select \strong{different anchors}. This matches the \code{pwm} family exactly (\code{pwm.max} combines by log-sum-exp, \code{pwm.max.pos} does not) and is inherited on purpose rather than fixed on one side.
#'   \item \strong{Reproducing a model fitted elsewhere.} Because the union is log-sum-exp, \code{bidirect = TRUE} does not reproduce a model whose own definition takes the \strong{maximum} over the two strands: the two differ by up to \code{log 2}, and by exactly \code{log 2} wherever the strands tie. For those, declare two virtual tracks over the same model with \code{bidirect = FALSE} and \code{strand = 1} / \code{strand = -1}, and combine them yourself with \code{pmax}. The same applies when several models have to share ONE strand decision - a core plus flanking windows, say. Give each window a strand-locked pair, place it with \code{\link{gvtrack.iterator}}, and settle the strand once with an \code{ifelse} on the pair that decides it; letting each window take its own maximum computes a different and strictly larger quantity.
#'   \item \code{e}/\code{J}/\code{pairs}/\code{intercept} can be supplied as a whole fitted model: a fitted Potts model has exactly the fields this family needs plus \code{width}, \code{pair_strength}, \code{attr} and \code{link}; those four are accepted and ignored, so the model can be passed verbatim as \code{params}, and \code{width} is cross-checked against \code{nrow(e)} when present.
#'   \item \code{score.thresh}: Mandatory for \code{potts.count} - there is no default, since a Potts score is an energy whose usable range depends on the model - and ignored by the rest of the family.
#'   \item \code{max_edits} (\code{potts.max} only): 0 (default) or 1. With 1, each anchor scores the best of its own window and every window one substitution away, and the vtrack returns the best anchor. It is exact, costs about 4 to 30 times a plain \code{potts.max} (more for wide models and with \code{bidirect = TRUE}), and is meant as a genome-wide bound before \code{\link{gextract.variants}}. A window with a non-ACGT base is still not scored.
#' }
#'
#' \strong{Edit distance notes}
#'
#' The edit distance functions answer "how many single-base changes are needed to reach a target
#' PWM score?" Each genomic window (same length as the PSSM) gets an edit distance: the minimum
#' number of substitutions (and optionally indels) required to bring its PWM log-likelihood score
#' to the target threshold. The virtual track returns the minimum edit distance across all windows
#' in the iterator interval.
#'
#' \strong{Direction.} The \code{direction} parameter controls which side of the threshold to target:
#' \itemize{
#'   \item \code{"above"} (default): minimum edits to make the score \strong{reach or exceed}
#'     \code{score.thresh}. Use this to ask "how close is this sequence to becoming a motif match?"
#'     A window already scoring above the threshold needs 0 edits.
#'   \item \code{"below"}: minimum edits to make the score \strong{fall below}
#'     \code{score.thresh}. Use this to ask "how fragile is this motif match — how many mutations
#'     would disrupt it?" A window already scoring below the threshold needs 0 edits.
#' }
#'
#' \strong{Strand handling differs by direction.} When \code{bidirect = TRUE}, both strands are
#' scanned at each genomic position. The way their edit distances are combined depends on
#' the direction:
#' \itemize{
#'   \item \code{direction = "above"}: takes the \strong{minimum} across both strands. A motif
#'     match on \emph{either} strand is sufficient (e.g., for TF binding), so the easier strand
#'     wins.
#'   \item \code{direction = "below"}: \strong{both} strands must end up below the threshold.
#'     A genomic substitution changes both strands simultaneously (the forward base and its reverse
#'     complement), so the substitutions are searched for over the two strands at once: the result
#'     is the fewest after which neither strand scores above the threshold, which can be more than
#'     either strand needs alone. With \code{max_indels > 0} the strands are aligned separately
#'     and the larger of their two counts is used. A window that cannot be brought
#'     below within \code{max_edits} makes the window NA; only a strand that \code{score.min} /
#'     \code{score.max} leave out (not a current match) is ignored. \code{pwm.n_mutations} likewise
#'     counts the substitutions that bring both strands below the threshold.
#' }
#' Then, across all windows in the iterator interval, the minimum is reported (the position
#' where it is easiest to create or disrupt a match).
#'
#' The LSE variants (\code{pwm.edit_distance.lse}, \code{pwm.edit_distance.lse.pos}) score the whole
#' interval rather than one window. With \code{bidirect = TRUE} their target is the strand-combined
#' log-sum-exp, the value the \code{pwm} virtual track returns, and each substitution changes both
#' strands at once, so the two strands are searched together in either direction.
#' \code{pwm.edit_distance.lse.pos} is then signed by the strand whose windows the reported edit
#' changes more.
#'
#' \strong{Parameters:}
#' \itemize{
#'   \item \code{score.thresh}: The target PWM log-likelihood score that the edit distance
#'     algorithm tries to reach; mandatory, and it must be a single value. For
#'     \code{direction = "above"}, this is the score to reach
#'     or exceed; for \code{direction = "below"}, this is the score to fall below.
#'   \item \code{score.min}, \code{score.max}: Optional numeric pre-filters on the \strong{current}
#'     (unedited) PWM score. Windows scoring outside the [\code{score.min}, \code{score.max}]
#'     range are skipped (edit distance returns NA). Default NULL (no filter). The score is the
#'     window's ungapped score (the PSSM-length window from its start), also with
#'     \code{max_indels > 0}; a window whose first PSSM-length bases are not all A, C, G or T has
#'     no such score and is skipped when a filter is set.
#'     These are independent of \code{score.thresh} — they control \emph{which windows to
#'     evaluate}, not the target score.
#'
#'     \strong{Typical usage with \code{direction = "below"}}: use \code{score.min} to restrict
#'     to windows that currently have a motif match. For example, with \code{score.thresh = -18}
#'     and \code{score.min = -14}, only windows scoring >= -14 are considered, and the edit
#'     distance tells you how many edits to push each one below -18. Without \code{score.min},
#'     windows already scoring below -18 will return 0 edits.
#'
#'     For LSE variants, the filters apply to the aggregate LSE score, not individual windows.
#'   \item \code{max_edits}: Optional positive integer. Cap the search depth: if reaching the
#'     threshold requires more than \code{max_edits} edits, NA is returned for that window.
#'     Default NULL (exact computation, no cap).
#'   \item \code{max_indels}: Optional non-negative integer (default 0). When > 0, allows
#'     insertions and deletions in addition to substitutions, using a banded Needleman-Wunsch DP.
#'     Each insertion or deletion counts as one edit. An inserted base scores the best its motif
#'     column allows (the column maximum for \code{"above"}, the minimum for \code{"below"}), and a
#'     deleted base scores nothing. A window may then hold fewer bases than the PSSM (down to
#'     PSSM length minus \code{max_indels}, the rest inserted): such windows are scanned where the
#'     A, C, G, T run they start in ends, before an \code{N} or other non-ACGT base, and at a
#'     chromosome end (with \code{extend = TRUE}). Typical values are 1-2. Only supported by the non-LSE variants
#'     (\code{pwm.edit_distance}, \code{pwm.edit_distance.pos}, \code{pwm.max.edit_distance}).
#'   \item \code{direction}: \code{"above"} (default) or \code{"below"}. See Direction above.
#' }
#'
#' \strong{Spatial weighting}
#' enables position-dependent weighting for modeling positional biases. Bins are 0-indexed from the
#' start of the scanned range: the iterator interval start, or position \code{spat_min} of it when
#' \code{spat_min} is set. When using \code{gvtrack.iterator()} shifts (e.g., \code{sshift = -50}, \code{eshift = 50}), the
#' interval is the shifted one, so bins index from the expanded scan window start, not the original interval. Both strands use the same bin at each
#' genomic position. Positions beyond the last bin reuse the final bin's weight. If the window size is
#' not divisible by \code{spat_bin}, the last bin is shorter (e.g., scanning 500 bp with 40 bp bins yields
#' bins 0-11 of 40 bp plus bin 12 of 20 bp). Use \code{spat_min} and \code{spat_max} to restrict scanning to a
#' range divisible by \code{spat_bin} if needed.
#'
#' PWM parameters can be supplied either as a single list (\code{params}) or via named arguments (see examples), but not both in the same call.
#'
#' \strong{Interval distance notes}
#'
#' \code{distance}: Given the center 'C' of the current iterator interval, returns 'DC * X/2' where 'DC' is the normalized distance to the center of the interval that contains 'C', and 'X' is the value of the parameter (default: 0). If no interval contains 'C', the result is 'D + X/2' where 'D' is the distance between 'C' and the edge of the closest interval.
#'
#' \code{distance.center}: Given the center 'C' of the current iterator interval, returns \code{NaN} if 'C' is outside of all intervals, otherwise returns the distance between 'C' and the center of the closest interval.
#'
#' \code{distance.edge}: Computes edge-to-edge distance from the iterator interval to the closest source interval, using the same calculation as \code{gintervals.neighbors}. Returns 0 for overlapping intervals. Distance sign depends on the strand column of source intervals; returns unsigned (absolute) distance if no strand column exists. Returns \code{NA} if no source intervals exist on the current chromosome.
#'
#' For \code{distance} and \code{distance.center}, distance can be positive or negative depending on the position of the coordinate relative to the interval and the strand (-1 or 1) of the interval. Distance is always positive if \code{strand = 0} or if the strand column is missing. The result is \code{NA} if no intervals exist for the current chromosome.
#'
#' \strong{Difference between distance functions:} The \code{distance} function measures from the \emph{center} of the iterator interval (a single coordinate point) to the closest \emph{edge} of source intervals when outside, or returns a normalized distance within the interval when inside. The \code{distance.center} function measures from the center of the iterator interval to the \emph{center} of source intervals. The \code{distance.edge} function measures \emph{edge-to-edge} distance between intervals, exactly like \code{gintervals.neighbors}. Use \code{distance.edge} when you need the same distance computation as \code{gintervals.neighbors} within a virtual track context.
#'
#' \strong{K-mer notes}
#' \itemize{
#'   \item \code{kmer}: DNA sequence (case-insensitive) to count.
#'   \item \code{extend}: If TRUE (default), counts kmers whose anchor lies in the interval even if the kmer extends beyond it; when FALSE, only kmers fully contained in the interval are considered.
#'   \item \code{strand}: 1 counts matches on the forward strand, -1 counts matches on the reverse-complement strand, 0 counts both strands and sums them (default). Unlike the PWM functions - where the both-strand mode is set by \code{bidirect} and \code{strand} must be 1 or -1 - the k-mer functions accept \code{strand = 0} directly. For palindromic kmers (equal to their own reverse complement) use 1 or -1 to avoid double counting; \code{strand = 0} issues a warning in that case.
#'   \item For \code{kmer.frac} the denominator is the number of possible anchor positions in the interval: every anchor with \code{extend = TRUE} (minus the last k-1 at a chromosome end), the first L-k+1 of an interval of length L with \code{extend = FALSE}; with \code{strand = 0} positions on both strands are counted, so the fraction stays in \code{[0, 1]} and remains comparable to the single-strand fraction.
#' }
#'
#' K-mer parameters can be supplied as a list or via named arguments (see examples), but not both in the same call.
#'
#' \strong{Function sources}
#'
#' \code{src} may be a function of the iterator intervals:
#' \code{gvtrack.create("x", function(intervals) ...)}. The function gets a
#' data frame with the columns \code{chrom}, \code{start} and \code{end}, the
#' iterator intervals after \code{sshift} and \code{eshift} cut to their
#' chromosome, and returns one number per row, in row order: a numeric vector
#' or a one-column data frame or matrix. The values are kept as single
#' precision floats, as the values of a data frame source are. An interval that
#' the shifts leave empty is not passed and gets \code{NaN}. A wrong number of
#' values, or values that are not numbers, is an error that names the virtual
#' track. \code{func} must be omitted or \code{"avg"}, and \code{params} and
#' \code{dim} are not accepted. With a filter (\code{\link{gvtrack.filter}})
#' an interval that the filter covers whole gets \code{NaN}.
#'
#' The function is called once per evaluation buffer (the \code{gbuf.size}
#' option, 1000 intervals by default), so several times per query, each time
#' on a subset of the rows: the value of an interval must not depend on the
#' other rows. With multitasking the calls run in the forked processes, so
#' what the function assigns outside itself (\code{<<-}) does not reach the
#' session. The function may call misha itself, and may handle the errors of
#' those calls (\code{tryCatch}), in a forked process as in the session. A function source needs a 1D iterator, given explicitly unless the
#' expression has a track that sets it. It works wherever a track expression
#' does (\code{gextract}, \code{gscreen}, \code{gsummary}, \code{gquantiles},
#' \code{gdist}, \code{gtrack.create}, \code{gtrack.smooth}, ...). In
#' \code{\link{gextract.variants}} the function must have a parameter named
#' \code{variants} with a default (see there).
#'
#' \strong{Function sources with edits}
#'
#' A function source takes \code{edits} too (see the section 'Edits' for the
#' table), but applies them itself: misha cannot know what a function reads.
#' The function must have a parameter named \code{edits} with a default and
#' is called as \code{f(intervals, edits = df)}. \code{df} holds, for each of
#' the intervals of that call, the edits whose span (an insertion: its
#' position) meets or touches it, and for an interval that meets a deletion
#' also the edits within reach of the bases removed (a deletion brings bases
#' from past the interval's far end into it), as bases: the columns
#' \code{row} (the 1-based position of the interval in \code{intervals}),
#' \code{chrom}, \code{start}, \code{end}, \code{op} (\code{"seq"}) and
#' \code{seq} (\code{seq} in place of \code{[start, end)}; an insertion has
#' \code{start == end} and a deletion an empty \code{seq}). An edit that
#' meets several intervals is there once for each. Transplants, reverse
#' complements and shuffles arrive as the bases they write. \code{anchor} is
#' passed as \code{anchor =} only to a function that has a parameter of that
#' name; with \code{anchor = NULL} every edit is converted to one that keeps
#' the length. Without \code{edits} the function is called as
#' \code{f(intervals)}. With a row table each interval of a call gets the
#' edits of its iterator row that meet or touch it (\code{row} in \code{df}
#' is still the position in that call).
#'
#' Modify iterator behavior with 'gvtrack.iterator' or 'gvtrack.iterator.2d'.
#'
#' @param vtrack virtual track name
#' @param src source (track/intervals). NULL for PWM functions. For value-based
#' tracks, provide a data frame with columns \code{chrom}, \code{start}, \code{end},
#' and one numeric value column. The data frame functions as an in-memory sparse
#' track and supports all track-based summarizer functions. Intervals must not overlap.
#' A function of the iterator intervals that returns one number per row is
#' also a source (see "Function sources").
#' @param func function name (see above). \code{"mean"} is accepted for
#' \code{"avg"} and \code{"std"} for \code{"stddev"}; the virtual track
#' stores the canonical name.
#' @param params function parameters (see above)
#' @param ... additional named parameters for functions that accept them this
#' way instead of \code{params} - currently the PWM, k-mer and edit-distance
#' families, and \code{neighbor.count}. Use one style or the other: supplying
#' \code{params} together with named \code{...} arguments in the same call is
#' ambiguous (the named arguments would be ignored) and raises an error.
#' Parameter names are validated against the accepted names for \code{func},
#' whether they arrive through \code{params} or through \code{...}; an
#' unrecognised name, or any name passed via \code{...} for a \code{func} that
#' takes no additional named parameters, raises an error naming the offending
#' argument and the accepted ones. \code{masked.count} / \code{masked.frac}
#' are the exception: they warn and ignore the extra arguments.
#' @param edits edits of the genome, applied to the sequence the virtual track
#' reads: a data frame with one edit per row, as the \code{\link{gseq.edit}}
#' functions make, or \code{NULL}. For a sequence virtual track (\code{src =
#' NULL} with a pwm, edit distance, kmer, masked or potts function) and for a
#' function source that has an \code{edits} parameter. With a \code{chrom}
#' column the table edits the genome; with a \code{row} column and no
#' \code{chrom} each edit belongs to one row of the iterator of the query.
#' See the section 'Edits' below.
#' @param anchor only with \code{edits}. For edits that change the length
#' (insertions, deletions, transplants of another length): the position of
#' each piece of sequence the virtual track reads that stays in place,
#' \code{"center"} (default), \code{"left"} or \code{"right"}. \code{NULL}
#' makes every edit keep the length instead. See the section 'Edits' below.
#' \code{edits} and \code{anchor} follow \code{...}, so they are matched by
#' their full names only.
#' @inheritParams gvtrack.iterator
#' @inheritParams gvtrack.filter
#'
#' @section Edits:
#' With \code{edits}, the virtual track reads the genome with the edits
#' applied, so one \code{gextract} puts a value next to the same value on an
#' edited genome. The \code{\link{gseq.edit}} functions make the table from
#' intervals. Each row of the table is one edit of the half-open span
#' \code{[start, end)} (chromosome coordinates on the plus strand; a
#' \code{strand} column is not interpreted). The \code{op} column names the
#' edit:
#' \itemize{
#'   \item \code{"seq"}: the span is replaced by the bases in the \code{seq}
#'   column (A, C, G, T or N, in either case). Bases of the length of the
#'   span are an implant, \code{start == end} is an insertion before
#'   \code{start}, and an empty \code{seq} is a deletion.
#'   \item \code{"copy"}: a transplant. The span is replaced by the
#'   reference sequence of \code{chrom_src}, \code{start_src},
#'   \code{end_src}, reverse complemented when the optional
#'   \code{strand_src} is -1.
#'   \item \code{"revcomp"}: the span is replaced by its reverse complement.
#'   \item \code{"shuffle"}: the bases of the span are shuffled by
#'   \code{\link{gseq.shuffle}}, keeping the counts of the k-mers of length
#'   \code{k} (optional column, 2 when missing or \code{NA}), with the seed in
#'   the optional \code{seed} column (\code{NA} or a negative number: no
#'   seed). \code{k} is 1 to 32 and a seed a whole number below 2^53, as in
#'   \code{\link{gseq.edit.shuffle}}.
#' }
#' Edits of one chromosome (or one row) must not overlap. An insertion at the
#' start of another edit is allowed and comes first, and insertions at one
#' position keep the order of the table.
#'
#' A \code{chrom} table is turned into the bases it writes when the virtual
#' track is created, against the genome of that moment: transplant sources
#' and reverse complements are read and shuffles are drawn once, so every
#' query of the virtual track sees the same bases. \code{gvtrack.info} returns
#' these bases (columns \code{chrom}, \code{start}, \code{end}, \code{seq}).
#' A shuffle without a seed is drawn anew by each \code{gvtrack.create}, so
#' two virtual tracks made from one such table read different bases; a
#' warning says so. Give a \code{seed} when several virtual tracks should
#' read the same edited genome.
#'
#' An edit that keeps the length (as many bases written as replaced) writes
#' each base in the case of the reference base it replaces, so
#' \code{masked.count} and \code{masked.frac} see the same mask. The bases of
#' an edit that changes the length are upper case.
#'
#' \strong{Edits that change the length.} The sequence a virtual track reads
#' keeps its length, so after an insertion or a deletion something has to
#' move. The piece of sequence a virtual track reads for an iterator interval
#' is the interval after \code{sshift} and \code{eshift}, plus what the
#' function reads past its ends (as a motif does with \code{extend = TRUE}).
#' With \code{anchor} \code{"left"}, \code{"right"} or \code{"center"} the
#' left end, the right end or the middle of each piece stays in place, and
#' the bases on the other side of an edit move by its length change. It
#' follows that:
#' \itemize{
#'   \item A piece that touches no edit reads the reference, wherever the
#'   edits are: an insertion upstream does not shift it.
#'   \item Values are reported by position in the piece. A
#'   \code{pwm.max.pos} or a filter is at the coordinates the same column of
#'   the piece has without edits.
#'   \item Neighbouring pieces each anchor on themselves. On a bin-size
#'   iterator the values near a length-changing edit therefore do not come
#'   from one coordinate system; for a single picture of the locus use one
#'   interval that holds it.
#' }
#' With \code{anchor = NULL} nothing moves: an edit that replaces
#' \code{[s, e)} by \code{m} bases writes over
#' \code{[s, s + max(e - s, m))}. An insertion of \code{k} bases overwrites
#' the \code{k} bases after it, and a deletion of \code{k} bases is filled by
#' the \code{k} bases that follow it (N past the chromosome end). These
#' widened spans must not overlap. What an edit would write past the end of
#' its chromosome is not written, so an insertion at the end of a chromosome
#' writes nothing; a warning says so.
#'
#' \strong{Row tables.} In a table with \code{row} and no \code{chrom},
#' \code{row} is the number of a row of the iterator intervals of the query,
#' counted from 1 as the \code{intervalID} of \code{gextract} is, and
#' positions are coordinates on the chromosome of that row. Each iterator row
#' is read with its own edits only, so an intervals table that repeats a
#' locus carries many edited versions of it: the values of row \code{r} are
#' in the rows of the result with \code{intervalID == r}.
#'
#' A row table is checked at each query. Only \code{gextract} applies it,
#' with an intervals data frame as the iterator and the same rows in the same
#' order as the intervals (\code{gextract(expr, lib, iterator = lib)});
#' every \code{row} must be one of them. Every other function raises an
#' error, among them \code{gsummary}, \code{gquantiles}, \code{gdist},
#' \code{gscreen}, \code{gtrack.create}, \code{gextract.matrix} and
#' \code{gextract.windows} (which make their own bins). The edits belong to
#' that one \code{gextract}: a query that R code of it starts (a function
#' source, a function in a track expression) is a query of its own, and
#' needs its own iterator. The chromosome of a row is known
#' only at the query, so the table is turned into bases then: bases that are
#' not A, C, G, T or N and overlapping edits of a row are reported at the
#' query. The seed of a shuffle without one is fixed when the virtual track
#' is created, so the same iterator always gives the same bases. Edits that
#' lie far from the row they address give a warning, as they usually mean
#' rows numbered wrongly.
#'
#' \code{\link{gextract.variants}} refuses an expression with a virtual track
#' that has edits.
#'
#' @return None.
#' @seealso \code{\link{gvtrack.info}}, \code{\link{gvtrack.iterator}},
#' \code{\link{gvtrack.iterator.2d}}, \code{\link{gvtrack.array.slice}},
#' \code{\link{gvtrack.ls}}, \code{\link{gvtrack.rm}}
#' @keywords ~virtual
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' gvtrack.create("vtrack1", "dense_track", "max")
#' gvtrack.create("vtrack2", "dense_track", "quantile", 0.5)
#' gextract("dense_track", "vtrack1", "vtrack2",
#'     gintervals(1, 0, 10000),
#'     iterator = 1000
#' )
#'
#' gvtrack.create("vtrack3", "dense_track", "global.percentile")
#' gvtrack.create("vtrack4", "annotations", "distance")
#' gdist(
#'     "vtrack3", seq(0, 1, l = 10), "vtrack4",
#'     seq(-500, 500, 200)
#' )
#'
#' gvtrack.create("cov", "annotations", "coverage")
#' gextract("cov", gintervals(1, 0, 1000), iterator = 100)
#'
#' pssm <- matrix(
#'     c(
#'         0.7, 0.1, 0.1, 0.1, # Example PSSM
#'         0.1, 0.7, 0.1, 0.1,
#'         0.1, 0.1, 0.7, 0.1,
#'         0.1, 0.1, 0.7, 0.1,
#'         0.1, 0.1, 0.7, 0.1,
#'         0.1, 0.1, 0.7, 0.1
#'     ),
#'     ncol = 4, byrow = TRUE
#' )
#' colnames(pssm) <- c("A", "C", "G", "T")
#' gvtrack.create(
#'     "motif_score", NULL, "pwm",
#'     list(pssm = pssm, bidirect = TRUE, prior = 0.01)
#' )
#' gvtrack.create("max_motif_score", NULL, "pwm.max",
#'     pssm = pssm, bidirect = TRUE, prior = 0.01
#' )
#' gvtrack.create("max_motif_pos", NULL, "pwm.max.pos",
#'     pssm = pssm
#' )
#' gextract(
#'     c(
#'         "dense_track", "motif_score", "max_motif_score",
#'         "max_motif_pos"
#'     ),
#'     gintervals(1, 0, 10000),
#'     iterator = 500
#' )
#'
#' # Potts (pairwise energy) examples - a small hand-written W=2 model whose
#' # coupling does the work: the per-position energies prefer "AC", the pair
#' # term prefers "GT". A zero J would make this a PWM.
#' potts_e <- matrix(c(
#'     1, 0, 0, 0,
#'     0, 1, 0, 0
#' ), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
#' potts_J <- list(matrix(c(
#'     0, -3, 0, 0,
#'     0, 0, 0, 0,
#'     0, 0, 0, 3,
#'     0, 0, 0, 0
#' ), 4, 4, byrow = TRUE))
#' potts_pairs <- matrix(c(1L, 2L), ncol = 2)
#' potts_model <- list(e = potts_e, J = potts_J, pairs = potts_pairs, intercept = 0)
#'
#' gvtrack.create("potts_max", NULL, "potts.max", params = potts_model)
#' gextract("potts_max", gintervals(1, 0, 1000), iterator = 200)
#'
#' gvtrack.create("potts_count", NULL, "potts.count",
#'     params = c(potts_model, list(score.thresh = 1.5))
#' )
#' gextract("potts_count", gintervals(1, 0, 1000), iterator = 200)
#'
#' # Reproducing a model that MAXIMISES over the two strands rather than
#' # log-sum-exping them: declare each strand on its own and combine with pmax.
#' gvtrack.create("potts_p", NULL, "potts.max",
#'     params = c(potts_model, list(bidirect = FALSE, strand = 1))
#' )
#' gvtrack.create("potts_m", NULL, "potts.max",
#'     params = c(potts_model, list(bidirect = FALSE, strand = -1))
#' )
#' gextract("pmax(potts_p, potts_m)", gintervals(1, 0, 1000), iterator = 200)
#'
#' # Kmer counting examples
#' gvtrack.create("cg_count", NULL, "kmer.count", kmer = "CG", strand = 1)
#' gvtrack.create("cg_frac", NULL, "kmer.frac", kmer = "CG", strand = 1)
#' gextract(c("cg_count", "cg_frac"), gintervals(1, 0, 10000), iterator = 1000)
#'
#' gvtrack.create("at_pos", NULL, "kmer.count", kmer = "AT", strand = 1)
#' gvtrack.create("at_neg", NULL, "kmer.count", kmer = "AT", strand = -1)
#' gvtrack.create("at_both", NULL, "kmer.count", kmer = "AT", strand = 0)
#' gextract(c("at_pos", "at_neg", "at_both"), gintervals(1, 0, 10000), iterator = 1000)
#'
#' # GC content
#' gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G")
#' gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C")
#' gextract("g_frac + c_frac", gintervals(1, 0, 10000),
#'     iterator = 1000,
#'     colnames = "gc_content"
#' )
#'
#' # Masked base pair counting
#' gvtrack.create("masked_count", NULL, "masked.count")
#' gvtrack.create("masked_frac", NULL, "masked.frac")
#' gextract(c("masked_count", "masked_frac"), gintervals(1, 0, 10000), iterator = 1000)
#'
#' # Combined with GC content (unmasked regions only)
#' gvtrack.create("gc", NULL, "kmer.frac", kmer = "G")
#' gextract("gc * (1 - masked_frac)",
#'     gintervals(1, 0, 10000),
#'     iterator = 1000,
#'     colnames = "gc_unmasked"
#' )
#'
#' # Value-based track examples
#' # Create a data frame with intervals and numeric values
#' intervals_with_values <- data.frame(
#'     chrom = "chr1",
#'     start = c(100, 300, 500),
#'     end = c(200, 400, 600),
#'     score = c(10, 20, 30)
#' )
#' # Use as value-based sparse track (functions like sparse track)
#' gvtrack.create("value_track", intervals_with_values, "avg")
#' gvtrack.create("value_track_max", intervals_with_values, "max")
#' gextract(c("value_track", "value_track_max"),
#'     gintervals(1, 0, 10000),
#'     iterator = 1000
#' )
#'
#' # Spatial PWM examples
#' # Create a PWM with higher weight in the center of intervals
#' pssm <- matrix(
#'     c(
#'         0.7, 0.1, 0.1, 0.1,
#'         0.1, 0.7, 0.1, 0.1,
#'         0.1, 0.1, 0.7, 0.1,
#'         0.1, 0.1, 0.1, 0.7
#'     ),
#'     ncol = 4, byrow = TRUE
#' )
#' colnames(pssm) <- c("A", "C", "G", "T")
#'
#' # Spatial factors: low weight at edges, high in center
#' # For 200bp intervals with 40bp bins: bins 0, 40, 80, 120, 160
#' spatial_weights <- c(0.5, 1.0, 2.0, 1.0, 0.5)
#'
#' gvtrack.create(
#'     "spatial_pwm", NULL, "pwm",
#'     list(
#'         pssm = pssm,
#'         bidirect = TRUE,
#'         spat_factor = spatial_weights,
#'         spat_bin = 40L
#'     )
#' )
#'
#' # Compare with non-spatial PWM
#' gvtrack.create(
#'     "regular_pwm", NULL, "pwm",
#'     list(pssm = pssm, bidirect = TRUE)
#' )
#'
#' gextract(c("spatial_pwm", "regular_pwm"),
#'     gintervals(1, 0, 10000),
#'     iterator = 200
#' )
#'
#' # Using spatial parameters with iterator shifts
#' gvtrack.create(
#'     "spatial_extended", NULL, "pwm.max",
#'     pssm = pssm,
#'     spat_factor = c(0.5, 1.0, 2.0, 2.5, 2.0, 1.0, 0.5),
#'     spat_bin = 40L
#' )
#' # Scan window will be 280bp (100bp + 2*90bp)
#' gvtrack.iterator("spatial_extended", sshift = -90, eshift = 90)
#' gextract("spatial_extended", gintervals(1, 0, 10000), iterator = 100)
#'
#' # Using spat_min/spat_max to restrict scanning to a window
#' # For 500bp intervals, scan only positions 30-470 (440bp window)
#' gvtrack.create(
#'     "window_pwm", NULL, "pwm",
#'     pssm = pssm,
#'     bidirect = TRUE,
#'     spat_min = 30, # 1-based position
#'     spat_max = 470 # 1-based position
#' )
#' gextract("window_pwm", gintervals(1, 0, 10000), iterator = 500)
#'
#' # Combining spatial weighting with window restriction
#' # Scan positions 50-450 with spatial weights favoring the center
#' gvtrack.create(
#'     "window_spatial_pwm", NULL, "pwm",
#'     pssm = pssm,
#'     bidirect = TRUE,
#'     spat_factor = c(0.5, 1.0, 2.0, 2.5, 2.0, 1.0, 0.5, 1.0, 0.5, 0.5),
#'     spat_bin = 40L,
#'     spat_min = 50,
#'     spat_max = 450
#' )
#' gextract("window_spatial_pwm", gintervals(1, 0, 10000), iterator = 500)
#'
#' # --- Edit distance examples ---
#' # (Using the same 4-position PSSM defined above)
#'
#' # First, check the PWM score distribution to pick sensible thresholds
#' gvtrack.create("pwm_score", NULL, "pwm.max", pssm = pssm)
#' head(gextract("pwm_score", gintervals(1, 500, 520), iterator = 1))
#' # Scores range from ~-8.3 (poor) to ~-0.8 (strong match)
#'
#' # --- direction = "above": how many edits to CREATE a motif match? ---
#' # "How many substitutions until this window scores >= -5?"
#' gvtrack.create("edist_above", NULL, "pwm.edit_distance",
#'     pssm = pssm, score.thresh = -5
#' )
#' # At 1bp: each position gets its own edit distance (0 if already matching)
#' head(gextract(c("pwm_score", "edist_above"),
#'     gintervals(1, 500, 520),
#'     iterator = 1
#' ))
#'
#' # --- direction = "below": how many edits to DISRUPT a motif match? ---
#' #
#' # score.thresh is the target: "push the score below this value"
#' # score.min is a pre-filter: "only consider windows currently scoring above this"
#' # These are independent — score.min controls WHICH windows to evaluate,
#' # score.thresh controls WHAT score to target.
#' #
#' # Example: among windows scoring >= -5 (strong matches),
#' # how many edits to push below -7 (disrupt the match)?
#' gvtrack.create("edist_below", NULL, "pwm.edit_distance",
#'     pssm = pssm, score.thresh = -7, score.min = -5,
#'     direction = "below"
#' )
#' head(gextract(c("pwm_score", "edist_above", "edist_below"),
#'     gintervals(1, 500, 520),
#'     iterator = 1
#' ))
#' # score >= -5 (e.g. -2.7): gets edit distance (2 edits to go below -7)
#' # score < -5 (e.g. -6.4): NA (filtered out by score.min)
#'
#' # Without score.min, ALL windows are evaluated — windows already
#' # below -7 return 0 edits:
#' gvtrack.create("edist_below_all", NULL, "pwm.edit_distance",
#'     pssm = pssm, score.thresh = -7, direction = "below"
#' )
#' head(gextract(c("pwm_score", "edist_below", "edist_below_all"),
#'     gintervals(1, 500, 520),
#'     iterator = 1
#' ))
#' # score >= -5: same result as edist_below (2 edits)
#' # score between -7 and -5 (e.g. -6.4): edist_below=NA, edist_below_all=0
#' # score < -7: both return 0 (already below threshold)
#'
#' # --- max_edits: cap the search depth ---
#' # Return NA if more than 2 substitutions are needed
#' gvtrack.create("edist_max2", NULL, "pwm.edit_distance",
#'     pssm = pssm, score.thresh = -5, max_edits = 2
#' )
#' # Positions needing 3+ edits now return NA instead of 3
#' head(gextract(c("pwm_score", "edist_above", "edist_max2"),
#'     gintervals(1, 500, 520),
#'     iterator = 1
#' ))
#'
#' # --- Aggregation over intervals ---
#' # With a larger iterator, the minimum edit distance across the
#' # interval is returned.
#' gextract(c("pwm_score", "edist_above", "edist_below_all"),
#'     gintervals(1, 0, 2000),
#'     iterator = 200
#' )
#'
#' # --- A function as the source ---
#' # The function gets the iterator intervals and returns one number per row.
#' gc_content <- function(intervals) {
#'     seqs <- toupper(gseq.extract(intervals))
#'     nchar(gsub("[^GC]", "", seqs)) / nchar(seqs)
#' }
#' gvtrack.create("gc", gc_content)
#' gextract("gc", "dense_track", gintervals(1, 0, 500), iterator = 100)
#' @seealso \code{\link{gvtrack.iterator}}, \code{\link{gvtrack.iterator.2d}}, \code{\link{gvtrack.filter}}
#' @export gvtrack.create
gvtrack.create <- function(vtrack = NULL, src = NULL, func = NULL, params = NULL, dim = NULL, sshift = NULL, eshift = NULL, filter = NULL, ..., edits = NULL, anchor = "center") {
    if (is.null(substitute(vtrack))) {
        stop("Usage: gvtrack.create(vtrack, src, func = NULL, params = NULL, dim = NULL, sshift = NULL, eshift = NULL, filter = NULL, ..., edits = NULL, anchor = \"center\")", call. = FALSE)
    }
    # aliases: "mean" for "avg", "std" for "stddev", in any case, as the function names are
    if (is.character(func) && length(func) == 1 && !is.na(func) && tolower(func) %in% c("mean", "std")) {
        func <- c(mean = "avg", std = "stddev")[[tolower(func)]]
    }
    if (is.null(substitute(src)) && !(func %in% .VTRACK_SOURCELESS_FUNCS)) {
        stop("Usage: gvtrack.create(vtrack, src, func = NULL, params = NULL, dim = NULL, sshift = NULL, eshift = NULL, filter = NULL, ..., edits = NULL, anchor = \"center\")", call. = FALSE)
    }

    .gcheckroot()

    # A function of the iterator intervals as the source: checked before the function-specific
    # parameters, as it takes none.
    function_fields <- NULL
    srcstr <- do.call(.gexpr2str, list(substitute(src)), envir = parent.frame())
    if (!(is.character(srcstr) && .gtrack_listed(srcstr)) &&
        tryCatch(is.function(src), error = function(e) FALSE)) {
        function_fields <- .gvtrack_function_create(
            do.call(.gexpr2str, list(substitute(vtrack)), envir = parent.frame()), src, func, params, dim, edits, anchor
        )
        func <- NULL
    }

    # Process function-specific parameters using dispatch table
    if (!is.null(func) && func %in% names(.VTRACK_PARAM_HANDLERS)) {
        dots <- list(...)
        # `e =` of a potts function partially matches `eshift`, which is never a matrix
        if (func %in% c("potts", "potts.max", "potts.max.pos", "potts.count") && length(dim(eshift)) == 2 && is.null(dots[["e"]])) {
            dots$e <- eshift
            eshift <- NULL
        }
        # The handlers drop '...' whenever 'params' is given, so mixing the
        # two styles in one call silently discards the named arguments.
        .vtrack_check_params_dots_collision(func, params, dots)
        handler <- .VTRACK_PARAM_HANDLERS[[func]]
        params <- handler(func, params, dots)
    } else {
        # Functions with no handler don't accept extra named arguments via
        # '...' at all; catch misspelled formals (e.g. sshfit vs sshift)
        # instead of silently dropping them.
        .vtrack_check_unknown_params(func, list(...), character(0))
    }

    vtrackstr <- do.call(.gexpr2str, list(substitute(vtrack)), envir = parent.frame())
    srcstr <- do.call(.gexpr2str, list(substitute(src)), envir = parent.frame())

    if (.gtrack_listed(vtrackstr)) {
        stop(sprintf("Cannot create virtual track: regular track named %s already exists", vtrackstr), call. = FALSE)
    }

    if (!is.na(match(vtrackstr, get("GINTERVS", envir = .misha)))) {
        stop(sprintf("Cannot create virtual track: intervals named %s already exists", vtrackstr), call. = FALSE)
    }

    if (vtrackstr != make.names(vtrackstr)) {
        stop(sprintf("\"%s\" is not a syntactically valid name for a variable", vtrackstr), call. = FALSE)
    }

    var <- list()
    if (is.character(srcstr) && .gtrack_listed(srcstr)) {
        var$src <- srcstr
    } else {
        var$src <- src
    }
    var$func <- func
    var$params <- params
    if (!is.null(function_fields)) {
        var[names(function_fields)] <- function_fields
    }

    # Edits of the sequence the virtual track reads (those of a function source are in its fields)
    if (is.null(function_fields)) {
        .gvtrack_edits_check_source(vtrackstr, var$src, func, edits, anchor)
        if (!is.null(edits)) {
            var <- c(var, .gvtrack_edits_prepare(edits, anchor, vtrackstr))
            .gvtrack_edits_warn_unseeded(edits, vtrackstr)
        }
    }

    .gvtrack.set(vtrackstr, var)

    # Apply iterator shifts if specified
    if (!is.null(dim) || !is.null(sshift) || !is.null(eshift)) {
        .set_vtrack_iterator_1d(
            vtrackstr,
            dim = dim,
            sshift = ifelse(is.null(sshift), 0, sshift),
            eshift = ifelse(is.null(eshift), 0, eshift)
        )
    }

    # Apply filter if specified
    if (!is.null(filter)) {
        gvtrack.filter(vtrackstr, filter)
    }

    invisible(vtrackstr)
}


#' Returns the definition of a virtual track
#'
#' Returns the definition of a virtual track.
#'
#' This function returns the internal representation of a virtual track.
#'
#' @param vtrack virtual track name
#' @return Internal representation of a virtual track.
#' @seealso \code{\link{gvtrack.create}}
#' @keywords ~virtual
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gvtrack.create("vtrack1", "dense_track", "max")
#' gvtrack.info("vtrack1")
#'
#' @export gvtrack.info
gvtrack.info <- function(vtrack = NULL) {
    if (is.null(substitute(vtrack))) {
        stop("Usage: gvtrack.info(vtrack)", call. = FALSE)
    }
    .gcheckroot()

    vtrackstr <- do.call(.gvtrack, list(substitute(vtrack)), envir = parent.frame())
    info <- .gvtrack.get(vtrackstr)
    info$edits.by <- NULL # internal: whether the edits table has chrom or row

    # If filter is present, add filter statistics
    if (!is.null(info$filter)) {
        filter_info <- tryCatch(
            {
                .gcall("C_get_filter_info", info$filter)
            },
            error = function(e) {
                NULL
            }
        )

        if (!is.null(filter_info)) {
            info$filter_stats <- filter_info
        }
    }

    info
}


#' Defines modification rules for a one-dimensional iterator in a virtual track
#'
#' Defines modification rules for a one-dimensional iterator in a virtual
#' track.
#'
#' This function defines modification rules for one-dimensional iterator
#' intervals in a virtual track.
#'
#' 'dim' converts a 2D iterator interval (chrom1, start1, end1, chrom2, start2,
#' end2) to a 1D interval. If 'dim' is '1' the interval is converted to
#' (chrom1, start1, end1). If 'dim' is '2' the interval is converted to
#' (chrom2, start2, end2). If 1D iterator is used 'dim' must be set to 'NULL'
#' or '0' (meaning: no conversion is made).
#'
#' Iterator interval's 'start' coordinate is modified by adding 'sshift'.
#' Similarly 'end' coordinate is altered by adding 'eshift'.
#'
#' A shifted interval that runs past a chromosome boundary is clamped to it. If
#' nothing is left of it - it falls entirely outside the chromosome, or the
#' shifts collapse it to zero length - the virtual track returns 'NaN'.
#'
#' @param vtrack virtual track name
#' @param dim use 'NULL' or '0' for 1D iterators. '1' converts 2D iterator to
#' (chrom1, start1, end1) , '2' converts 2D iterator to (chrom2, start2, end2)
#' @param sshift shift of 'start' coordinate
#' @param eshift shift of 'end' coordinate
#' @return None.
#' @seealso \code{\link{gvtrack.create}}, \code{\link{gvtrack.iterator.2d}}
#' @keywords ~virtual
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' gvtrack.create("vtrack1", "dense_track")
#' gvtrack.iterator("vtrack1", sshift = 200, eshift = 200)
#' gextract("dense_track", "vtrack1", gintervals(1, 0, 500))
#'
#' gvtrack.create("vtrack2", "dense_track")
#' gvtrack.iterator("vtrack2", dim = 1)
#' gextract("vtrack2", gintervals.2d(1, 0, 1000, 1, 0, -1),
#'     iterator = "rects_track"
#' )
#'
#' @export gvtrack.iterator
gvtrack.iterator <- function(vtrack = NULL, dim = NULL, sshift = 0, eshift = 0) {
    if (is.null(substitute(vtrack))) {
        stop("Usage: gvtrack.iterator(vtrack, dim = NULL, sshift = 0, eshift = 0)", call. = FALSE)
    }
    .gcheckroot()

    vtrackstr <- do.call(.gvtrack, list(substitute(vtrack)), envir = parent.frame())

    .set_vtrack_iterator_1d(vtrackstr, dim = dim, sshift = sshift, eshift = eshift)
    retv <- NULL
}


#' Defines modification rules for a two-dimensional iterator in a virtual track
#'
#' Defines modification rules for a two-dimensional iterator in a virtual
#' track.
#'
#' This function defines modification rules for one-dimensional iterator
#' intervals in a virtual track.
#'
#' Iterator interval's 'start1' coordinate is modified by adding 'sshift1'.
#' Similarly 'end1', 'start2', 'end2' coordinates are altered by adding
#' 'eshift1', 'sshift2' and 'eshift2' accordingly.
#'
#' A shifted interval that runs past a chromosome boundary is clamped to it. If
#' nothing is left of it - it falls entirely outside the chromosome, or the
#' shifts collapse it to zero length - the virtual track returns 'NaN'.
#'
#' @param vtrack virtual track name
#' @param sshift1 shift of 'start1' coordinate
#' @param eshift1 shift of 'end1' coordinate
#' @param sshift2 shift of 'start2' coordinate
#' @param eshift2 shift of 'end2' coordinate
#' @return None.
#' @seealso \code{\link{gvtrack.create}}, \code{\link{gvtrack.iterator}}
#' @keywords ~virtual
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gvtrack.create("vtrack1", "rects_track")
#' gvtrack.iterator.2d("vtrack1", sshift1 = 1000, eshift1 = 2000)
#' gextract(
#'     "rects_track", "vtrack1",
#'     gintervals.2d(1, 0, 5000, 2, 0, 5000)
#' )
#'
#' @export gvtrack.iterator.2d
gvtrack.iterator.2d <- function(vtrack = NULL, sshift1 = 0, eshift1 = 0, sshift2 = 0, eshift2 = 0) {
    if (is.null(substitute(vtrack))) {
        stop("Usage: gvtrack.iterator.2d(vtrack, sshift1 = 0, eshift1 = 0, sshift2 = 0, eshift2 = 0)", call. = FALSE)
    }
    .gcheckroot()

    vtrackstr <- do.call(.gvtrack, list(substitute(vtrack)), envir = parent.frame())

    var <- .gvtrack.get(vtrackstr)
    itr <- list()
    itr$type <- "2d"
    itr$sshift1 <- sshift1
    itr$eshift1 <- eshift1
    itr$sshift2 <- sshift2
    itr$eshift2 <- eshift2
    var$itr <- itr
    .gvtrack.set(vtrackstr, var)
    retv <- NULL
}


#' Returns a list of virtual track names
#'
#' Returns a list of virtual track names.
#'
#' This function returns a list of virtual tracks that exist in current R
#' environment that match the pattern (see 'grep'). If called without any
#' arguments all virtual tracks are returned.
#'
#' @param pattern,ignore.case,perl,fixed,useBytes see 'grep'
#' @return An array that contains the names of virtual tracks.
#' @seealso \code{\link{grep}}, \code{\link{gvtrack.create}},
#' \code{\link{gvtrack.rm}}
#' @keywords ~virtual ~ls
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gvtrack.create("vtrack1", "dense_track", "max")
#' gvtrack.create("vtrack2", "dense_track", "quantile", 0.5)
#' gvtrack.ls()
#' gvtrack.ls(pattern = "*2")
#'
#' @export gvtrack.ls
gvtrack.ls <- function(pattern = "", ignore.case = FALSE, perl = FALSE, fixed = FALSE, useBytes = FALSE) {
    .gcheckroot()

    if (!exists("GVTRACKS", envir = .misha)) {
        return(NULL)
    }

    gvtracks <- get("GVTRACKS", envir = .misha)
    gwds <- names(gvtracks)
    if (!is.list(gvtracks) || (length(gvtracks) && !is.character(gwds)) || length(gvtracks) != length(gwds)) {
        stop("Invalid format of GVTRACKS variable.\nTo continue working with virtual tracks please remove this variable from the environment.", call. = FALSE)
    }

    gwd <- get("GWD", envir = .misha)
    idx <- match(gwd, gwds)
    if (is.na(idx)) {
        return(NULL)
    }

    vtracks <- gvtracks[[idx]]
    vtracknames <- names(vtracks)
    if (!is.list(vtracks) || (length(vtracks) && !is.character(vtracknames)) || length(vtracks) != length(vtracknames)) {
        stop("Invalid format of GVTRACKS variable.\nTo continue working with virtual tracks please remove this variable from the environment.", call. = FALSE)
    }

    if (!length(vtracks)) {
        return(NULL)
    }

    if (pattern != "") {
        grep(pattern, vtracknames, value = TRUE, ignore.case = ignore.case, perl = perl, fixed = fixed, useBytes = useBytes)
    } else {
        vtracknames
    }
}


#' Deletes a virtual track
#'
#' Deletes a virtual track.
#'
#' This function deletes a virtual track from current R environment.
#'
#' @param vtrack virtual track name
#' @return None.
#' @seealso \code{\link{gvtrack.create}}, \code{\link{gvtrack.ls}}
#' @keywords ~virtual
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gvtrack.create("vtrack1", "dense_track", "max")
#' gvtrack.create("vtrack2", "dense_track", "quantile", 0.5)
#' gvtrack.ls()
#' gvtrack.rm("vtrack1")
#' gvtrack.ls()
#'
#' @export gvtrack.rm
gvtrack.rm <- function(vtrack = NULL) {
    if (is.null(substitute(vtrack))) {
        stop("Usage: gvtrack.rm(vtrack)", call. = FALSE)
    }
    .gcheckroot()

    vtrackstr <- do.call(.gvtrack, list(substitute(vtrack)), envir = parent.frame())
    .gvtrack.set(vtrackstr, NULL)
    retv <- NULL
}


#' Deletes all virtual tracks
#'
#' Deletes all virtual tracks of the current working directory.
#'
#' This function removes every virtual track defined for the current working
#' directory in one call. After it returns \code{\link{gvtrack.ls}} reports no
#' virtual tracks. It is a convenient way to reset virtual-track state between
#' analyses. Use \code{\link{gvtrack.rm}} to remove a single virtual track.
#'
#' @return None.
#' @seealso \code{\link{gvtrack.rm}}, \code{\link{gvtrack.ls}},
#' \code{\link{gvtrack.create}}
#' @keywords ~virtual
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gvtrack.create("vtrack1", "dense_track", "max")
#' gvtrack.create("vtrack2", "dense_track", "avg")
#' gvtrack.ls()
#' gvtrack.clear()
#' gvtrack.ls()
#'
#' @export gvtrack.clear
gvtrack.clear <- function() {
    .gcheckroot()

    if (!exists("GVTRACKS", envir = .misha)) {
        return(invisible(NULL))
    }

    gvtracks <- get("GVTRACKS", envir = .misha)
    gwd <- get("GWD", envir = .misha)
    idx <- match(gwd, names(gvtracks))
    if (!is.na(idx)) {
        gvtracks[[idx]] <- list()
        assign("GVTRACKS", gvtracks, envir = .misha)
    }

    invisible(NULL)
}


#' Defines rules for a single value calculation of a virtual 'Array' track
#'
#' Defines how a single value within an interval is achieved for a virtual
#' track based on 'Array' track.
#'
#' A track (regular or virtual) used in a track expression is expected to
#' return one value for each track interval. 'Array' tracks store multiple
#' values per interval (one for each 'column') and hence if used in a track
#' expression one must define the way of how a single value should be deduced
#' from several ones.
#'
#' By default if an 'Array' track is used in a track expressions, its interval
#' value would be the average of all column values that are not NaN.
#' 'gvtrack.array.slice' allows to select specific columns and to specify the
#' function applied to their values.
#'
#' 'slice' parameter allows to choose the columns. Columns can be indicated by
#' their names or their indices. If 'slice' is 'NULL' the non-NaN values of all
#' track columns are used.
#'
#' 'func' parameter determines the function applied to the columns' values. Use
#' the following table for a reference of all valid functions and parameters
#' combinations:
#'
#' \emph{func = "avg", params = NULL} \cr Average of columns' values.
#'
#' \emph{func = "max", params = NULL} \cr Maximum of columns' values.
#'
#' \emph{func = "min", params = NULL} \cr Minimum of columns' values.
#'
#' \emph{func = "stddev", params = NULL} \cr Unbiased standard deviation of
#' columns' values.
#'
#' \emph{func = "sum", params = NULL} \cr Sum of columns' values.
#'
#' \emph{func = "quantile", params = [Percentile in the range of [0, 1]]} \cr
#' Quantile of columns' values.
#'
#' @param vtrack virtual track name
#' @param slice a vector of column names or column indices or 'NULL'
#' @param func,params see below
#' @return None.
#' @seealso \code{\link{gvtrack.create}},
#' \code{\link{gtrack.array.get_colnames}}, \code{\link{gtrack.array.extract}}
#' @keywords ~virtual ~array
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gvtrack.create("vtrack1", "array_track")
#' gvtrack.array.slice("vtrack1", c("col2", "col4"), "max")
#' gextract("vtrack1", gintervals(1, 0, 1000))
#'
#' @export gvtrack.array.slice
gvtrack.array.slice <- function(vtrack = NULL, slice = NULL, func = "avg", params = NULL) {
    if (is.null(substitute(vtrack))) {
        stop("Usage: gvtrack.array.slice(vtrack, slice = NULL, func = \"avg\", params = NULL)", call. = FALSE)
    }
    .gcheckroot()

    vtrackstr <- do.call(.gvtrack, list(substitute(vtrack)), envir = parent.frame())

    var <- .gvtrack.get(vtrackstr)
    .slice <- list()
    .slice$slice <- .gslice(var$src, slice)$slice
    .slice$func <- func
    .slice$params <- params
    var$slice <- .slice
    .gvtrack.set(vtrackstr, var)

    retv <- NULL
}


#' Attach or clear a genomic mask filter on a virtual track
#'
#' Attaches or clears a genomic mask filter on a virtual track. When a filter is attached,
#' the virtual track function is evaluated only over the unmasked regions (i.e., regions
#' not covered by the filter intervals).
#'
#' @param vtrack virtual track name
#' @param filter genomic mask to apply. Can be:
#'   \itemize{
#'     \item A data.frame with columns 'chrom', 'start', 'end' (intervals to mask)
#'     \item A character string naming an intervals set
#'     \item A character string naming a track (must be intervals-type track)
#'     \item A list of any combination of the above (all will be unified)
#'     \item NULL to clear the filter
#'   }
#' @details
#' The filter defines regions to \emph{exclude} from virtual track evaluation.
#' The virtual track function will be evaluated only on the complement of the filter.
#' Once a filter is attached to a virtual track, it applies to \strong{all subsequent extractions}
#' of that virtual track until explicitly cleared with \code{filter = NULL}.
#'
#' \strong{Order of Operations:}
#'
#' Filters are applied \emph{after} iterator modifiers (sshift/eshift/dim). The order is:
#' \enumerate{
#'   \item Apply iterator modifiers (gvtrack.iterator with sshift/eshift)
#'   \item Subtract mask from the modified intervals
#'   \item Evaluate virtual track function over unmasked regions
#' }
#'
#' \strong{Semantics by function type:}
#' \itemize{
#'   \item \strong{Aggregations over values:} a bin or interval of the source that overlaps an unmasked region counts once, even when the mask splits it. \code{avg}, \code{sum}, \code{size}, \code{lse}, \code{min}, \code{max}, \code{quantile} and \code{stddev} (the sample standard deviation) reduce over those values, for a track as for a value-based virtual track. \code{size} and \code{exists} give 0 when the unmasked regions hold no value.
#'   \item \strong{first, last, sample, nearest:} \code{first} and \code{last} (and their positions) are the first and last unmasked values; \code{sample} (and \code{sample.pos.*}) draws one of the unmasked values, each with the same chance; \code{nearest} is the average of the unmasked values when there are any; when there are none, it is the value of a sparse, array or value-based source whose unmasked stretch is nearest to the unmasked regions of the interval (of two at the same distance, the one on the left, as without a filter), and \code{NA} when the chromosome holds no unmasked value. On a dense track \code{nearest} does not look outside the interval, with or without a filter.
#'   \item \strong{coverage:} Returns (covered length in unmasked region) / (total unmasked length)
#'   \item \strong{distance/distance.center:} Unaffected by mask (pure geometry)
#'   \item \strong{weighted.sum:} counts the unmasked bp only: a bin or interval that the mask splits adds its value times its unmasked bp.
#'   \item \strong{PWM/kmer/potts:} Masked bases act as hard boundaries; matches cannot span masked regions.
#'         \strong{Important:} When \code{extend=TRUE} (the default), motifs at the boundaries of unmasked
#'         segments can use bases from the adjacent masked regions to complete the motif scoring.
#'         For example, if a 4bp motif starts at position 1998 in an unmasked region that ends at 2000,
#'         and positions 2000-2002 are masked, the motif will still be scored using the masked bases.
#'         In other words, motif matches \emph{starting positions} must be in unmasked regions,
#'         but the motif sequence itself can extend into masked regions when \code{extend=TRUE}.
#'         Set \code{extend=FALSE} to prevent any use of masked bases in scoring.
#'   \item \strong{potts family specifically:} each unmasked part of the iterator interval is scored on
#'         its own and the parts are combined: log-sum-exp for \code{potts}, maximum for \code{potts.max},
#'         sum for \code{potts.count}, and for \code{potts.max.pos} the position from whichever part
#'         carried the highest score, reported in the iterator interval's own coordinates. A fully
#'         masked interval, and one whose every unmasked part is narrower than the model, give
#'         \code{NA} for all four - \code{potts.count} included, since neither held an anchor to
#'         count. A part that holds anchors and merely has none of them scorable still counts
#'         \code{0}.
#' }
#'
#' \strong{Completely Masked Intervals:}
#' If an entire iterator interval is masked, the function returns \code{NA} (not 0). The counting
#' funcs are no exception: a masked-away interval held no anchor to count, and reporting \code{0}
#' would be indistinguishable from a scan that ran and found nothing.
#'
#'
#' @return None (invisibly).
#' @seealso \code{\link{gvtrack.create}}, \code{\link{gvtrack.iterator}}, \code{\link{gvtrack.info}}
#' @keywords ~virtual ~filter
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' ## Basic usage: Excluding specific regions
#' gvtrack.create("vtrack1", "dense_track", func = "avg")
#'
#' # Create intervals to mask (e.g., repetitive regions)
#' repeats <- gintervals(c(1, 1), c(100, 500), c(200, 600))
#'
#' # Attach filter - track will be evaluated excluding these regions
#' gvtrack.filter("vtrack1", filter = repeats)
#'
#' # Extract values - masked regions are excluded from calculation
#' result_filtered <- gextract("vtrack1", gintervals(1, 0, 1000))
#'
#' # Check filter info
#' gvtrack.info("vtrack1")
#'
#' # Clear the filter and compare
#' gvtrack.filter("vtrack1", filter = NULL)
#' result_unfiltered <- gextract("vtrack1", gintervals(1, 0, 1000))
#'
#' ## Using multiple filter sources (combined automatically)
#' centromeres <- gintervals(1, 10000, 15000)
#' telomeres <- gintervals(1, 0, 1000)
#' combined_mask <- list(repeats, centromeres, telomeres)
#'
#' gvtrack.filter("vtrack1", filter = combined_mask)
#' result_multi_filter <- gextract("vtrack1", gintervals(1, 0, 20000))
#'
#' ## Filters work with iterator modifiers
#' gvtrack.create("vtrack2", "dense_track", func = "sum")
#' gvtrack.filter("vtrack2", filter = repeats)
#' gvtrack.iterator("vtrack2", sshift = -50, eshift = 50)
#'
#' # Iterator shifts applied first, then mask subtracted
#' result_shifted <- gextract("vtrack2", gintervals(1, 1000, 2000), iterator = 100)
#'
#' @export
gvtrack.filter <- function(vtrack = NULL, filter = NULL) {
    if (is.null(substitute(vtrack))) {
        stop("Usage: gvtrack.filter(vtrack, filter = NULL)", call. = FALSE)
    }
    .gcheckroot()

    vtrackstr <- do.call(.gvtrack, list(substitute(vtrack)), envir = parent.frame())
    var <- .gvtrack.get(vtrackstr)

    # Clear filter if NULL
    if (is.null(filter)) {
        var$filter <- NULL
        .gvtrack.set(vtrackstr, var)
        return(invisible(NULL))
    }

    # A named intervals set kept in one file: its mask is taken from the last time it was used,
    # while the file is the same
    # (the file is looked at before the set is read: a set saved again meanwhile is read again next time)
    set_file <- .gvtrack_filter_set_file(filter)
    cached <- .gvtrack_filter_of_set(set_file)
    if (!is.null(cached)) {
        filter_df <- cached$df
        key <- cached$key
    } else {
        # Resolve filter to canonical intervals
        filter_df <- .resolve_filter_sources(filter)

        # Canonicalize: sort, merge overlaps, validate
        filter_df <- gintervals.canonic(filter_df, unify_touching_intervals = TRUE)

        # Generate cache key
        key <- .make_filter_key(filter_df, substitute(filter))

        .gvtrack_filter_keep_set(set_file, filter_df, key)
    }

    # Ensure filter is compiled (calls C to register if needed)
    .ensure_filter_compiled(filter_df, key)

    # Attach filter key to vtrack
    var$filter <- key
    .gvtrack.set(vtrackstr, var)

    invisible(NULL)
}


# The masks of filters given as the name of an intervals set that is kept in one file: the
# canonic intervals and the key of the set, by its file. A mask is reused only while the size,
# the modification and change times and the identity of the file are those it was read with, so a set that was saved
# again is read again. Sets of more than a million intervals are not kept.
.gvtrack_filter_set_file <- function(filter) {
    if (!is.character(filter) || length(filter) != 1 || !(filter %in% get("GINTERVS", envir = .misha))) {
        return(NULL)
    }
    path <- .intervals_dir(filter)
    info <- file.info(path, extra_cols = FALSE)
    if (is.na(info$size) || isTRUE(info$isdir)) {
        return(NULL)
    }
    list(id = paste(get("GWD", envir = .misha), path, sep = "\n"), stamp = .gfasta_stamp(path))
}

.gvtrack_filter_of_set <- function(file) {
    if (is.null(file) || !exists("GVTRACK_FILTER_SETS", envir = .misha, inherits = FALSE)) {
        return(NULL)
    }
    kept <- get("GVTRACK_FILTER_SETS", envir = .misha)[[file$id]]
    if (is.null(kept) || !identical(kept$stamp, file$stamp)) {
        return(NULL)
    }
    kept
}

.gvtrack_filter_keep_set <- function(file, filter_df, key) {
    if (is.null(file) || nrow(filter_df) > 1e6) {
        return(invisible(NULL))
    }
    sets <- if (exists("GVTRACK_FILTER_SETS", envir = .misha, inherits = FALSE)) get("GVTRACK_FILTER_SETS", envir = .misha) else list()
    sets[[file$id]] <- list(df = filter_df, key = key, stamp = file$stamp)
    assign("GVTRACK_FILTER_SETS", sets, envir = .misha)
    invisible(NULL)
}

# Helper: resolve filter sources to a unified data.frame
.resolve_filter_sources <- function(filter) {
    if (is.null(filter)) {
        return(NULL)
    }

    # If it's a list, union all elements
    if (is.list(filter) && !is.data.frame(filter)) {
        parts <- lapply(filter, .resolve_filter_sources)
        if (length(parts) == 0) {
            return(data.frame(chrom = character(0), start = integer(0), end = integer(0)))
        }
        result <- parts[[1]]
        if (length(parts) > 1) {
            for (i in 2:length(parts)) {
                result <- gintervals.union(result, parts[[i]])
            }
        }
        return(result)
    }

    # If it's a data.frame, validate columns
    if (is.data.frame(filter)) {
        if (!all(c("chrom", "start", "end") %in% names(filter))) {
            stop("Filter data frame must have columns: chrom, start, end", call. = FALSE)
        }
        return(filter[, c("chrom", "start", "end"), drop = FALSE])
    }

    # If it's a string, check if it's an intervals set or track
    if (is.character(filter) && length(filter) == 1) {
        # Check if it's an intervals set
        if (filter %in% gintervals.ls()) {
            return(gintervals.load(filter))
        }

        # Check if it's a track
        if (filter %in% gtrack.ls()) {
            track_info <- gtrack.info(filter)
            if (track_info$type %in% c("sparse", "intervals")) {
                # Extract intervals from track
                return(gextract(filter, gintervals.all()))
            } else {
                stop(sprintf("Track '%s' is not an intervals-type track", filter), call. = FALSE)
            }
        }

        stop(.with_unlisted_hint(sprintf("Filter '%s' is neither an intervals set nor a track", filter), filter), call. = FALSE)
    }

    stop("Filter must be a data.frame, intervals set name, track name, or list of these", call. = FALSE)
}


# Helper: generate a unique cache key for a filter
.make_filter_key <- function(filter_df, filter_expr) {
    # Get DB path and genome ID for cache key
    gwd <- get("GWD", envir = .misha)

    hash <- digest::digest(
        filter_df[, c("chrom", "start", "end")],
        algo = "xxhash64",
        serialize = TRUE
    )

    key <- sprintf(
        "filter_%s_%d_%s",
        gsub("[^a-zA-Z0-9]", "_", gwd),
        nrow(filter_df),
        hash
    )

    return(key)
}


# Helper: ensure filter is compiled in C registry
.ensure_filter_compiled <- function(filter_df, key) {
    # Call C function to register filter (idempotent - returns early if already registered)
    .gcall("C_register_filter", filter_df, key, .misha_env())
    invisible(NULL)
}


#' Evaluates code and undoes the virtual track changes it made
#'
#' Evaluates \code{code}, then puts the virtual tracks back as they were before
#' it: those created in it are removed, and those it removed, replaced or
#' changed (e.g. with \code{\link{gvtrack.iterator}} or
#' \code{\link{gvtrack.filter}}) are restored. This happens also when
#' \code{code} fails.
#'
#' The virtual tracks of every working directory are restored, not only those
#' of the current one.
#'
#' @param code the code to evaluate
#' @return The value of \code{code}.
#' @seealso \code{\link{gvtrack.create}}, \code{\link{gvtrack.clear}},
#' \code{\link{gwith.db}}
#' @keywords ~virtual
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gvtrack.clear()
#' gwith.vtracks({
#'     gvtrack.create("vt", "dense_track", "avg")
#'     gvtrack.ls()
#' })
#' gvtrack.ls()
#'
#' @export gwith.vtracks
gwith.vtracks <- function(code) {
    saved <- get0("GVTRACKS", envir = .misha, inherits = FALSE)
    on.exit(
        if (is.null(saved)) {
            if (exists("GVTRACKS", envir = .misha, inherits = FALSE)) {
                remove(list = "GVTRACKS", envir = .misha)
            }
        } else {
            assign("GVTRACKS", saved, envir = .misha)
        },
        add = TRUE
    )
    code
}
