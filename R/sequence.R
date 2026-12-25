#' Get reverse complement of DNA sequence
#'
#' Takes a DNA sequence string and returns its reverse complement.
#'
#' @param seq A character vector containing DNA sequences (using A,C,G,T). Ignores other characters and NA values.
#' @return A character vector of the same length as the input, containing the reverse
#'         complement sequences
#' @examples
#' grevcomp("ACTG") # Returns "CAGT"
#' grevcomp(c("ACTG", "GGCC")) # Returns c("CAGT", "GGCC")
#' grevcomp(c("ACTG", NA, "GGCC")) # Returns c("CAGT", NA, "GGCC")
#'
#' @export
grevcomp <- function(seq) {
    if (!is.character(seq)) {
        stop("Sequence must be a character string")
    }
    rev_s <- .Call("C_revcomp", seq)
    if (anyNA(seq)) {
        rev_s[is.na(seq)] <- NA_character_
    }

    if (!is.null(names(seq))) {
        names(rev_s) <- names(seq)
    }
    return(rev_s)
}

#' Get reverse complement of DNA sequence
#'
#' Alias for \code{\link{grevcomp}}. Takes a DNA sequence string and returns its reverse complement.
#'
#' @return A character vector of the same length as the input, containing the reverse
#'         complement sequences
#' @examples
#' gseq.revcomp("ACTG") # Returns "CAGT"
#' gseq.revcomp(c("ACTG", "GGCC")) # Returns c("CAGT", "GGCC")
#'
#' @inheritParams grevcomp
#' @export
#' @seealso \code{\link{grevcomp}}, \code{\link{gseq.rev}}, \code{\link{gseq.comp}}
gseq.revcomp <- grevcomp

#' Reverse DNA sequence
#'
#' Takes a DNA sequence string and returns its reverse (without complementing).
#'
#' @param seq A character vector containing DNA sequences. Preserves case and handles NA values.
#' @return A character vector of the same length as the input, containing the reversed sequences
#' @examples
#' gseq.rev("ACTG") # Returns "GTCA"
#' gseq.rev(c("ACTG", "GGCC")) # Returns c("GTCA", "CCGG")
#' gseq.rev(c("ACTG", NA, "GGCC")) # Returns c("GTCA", NA, "CCGG")
#'
#' @export
#' @seealso \code{\link{gseq.revcomp}}, \code{\link{gseq.comp}}
gseq.rev <- function(seq) {
    if (!is.character(seq)) {
        stop("Sequence must be a character string")
    }
    rev_s <- .Call("C_rev", seq)
    if (anyNA(seq)) {
        rev_s[is.na(seq)] <- NA_character_
    }

    if (!is.null(names(seq))) {
        names(rev_s) <- names(seq)
    }
    return(rev_s)
}

#' Complement DNA sequence
#'
#' Takes a DNA sequence string and returns its complement (without reversing).
#'
#' @param seq A character vector containing DNA sequences (using A,C,G,T). Preserves case and handles NA values.
#' @return A character vector of the same length as the input, containing the complemented sequences
#' @examples
#' gseq.comp("ACTG") # Returns "TGAC"
#' gseq.comp(c("ACTG", "GGCC")) # Returns c("TGAC", "CCGG")
#' gseq.comp(c("ACTG", NA, "GGCC")) # Returns c("TGAC", NA, "CCGG")
#'
#' @export
#' @seealso \code{\link{gseq.revcomp}}, \code{\link{gseq.rev}}
gseq.comp <- function(seq) {
    if (!is.character(seq)) {
        stop("Sequence must be a character string")
    }
    comp_s <- .Call("C_comp", seq)
    if (anyNA(seq)) {
        comp_s[is.na(seq)] <- NA_character_
    }

    if (!is.null(names(seq))) {
        names(comp_s) <- names(seq)
    }
    return(comp_s)
}

# toupper() for DNA, byte by byte: toupper() fails on a sequence byte >= 128 in a UTF-8 locale
.gseq_toupper <- function(x) gsub("([a-z]+)", "\\U\\1", x, perl = TRUE, useBytes = TRUE)

# Helper function to normalize ROI bounds for sequence scoring
.normalize_bounds <- function(seqs, start_pos, end_pos, extend) {
    n <- length(seqs)
    L <- nchar(seqs, type = "bytes", keepNA = TRUE)

    # Handle start_pos and end_pos (can be NULL, scalar, or vector)
    roi_start <- if (is.null(start_pos)) rep.int(1L, n) else rep_len(as.integer(start_pos), n)
    roi_end <- if (is.null(end_pos)) L else rep_len(as.integer(end_pos), n)

    # Check extend here; C_gseq_pwm/C_gseq_kmer turn it into a number of bases, and an NA
    # would act as TRUE there
    if (length(extend) != 1 || is.na(extend) || (!is.logical(extend) && isTRUE(as.integer(extend) < 0L))) {
        stop("extend must be FALSE, TRUE, or a non-negative integer")
    }

    # The allowed window starts are computed in C++ (compute_bounds)
    list(roi_start = roi_start, roi_end = roi_end)
}

#' Score DNA sequences with a PWM over a region of interest
#'
#' Scores full DNA sequences using a Position Weight Matrix (PWM) over a specified
#' region of interest (ROI). The ROI is defined by \code{start_pos} and \code{end_pos}
#' (1-based, inclusive), with optional extension controlled by \code{extend}.
#' All reported positions are on the full input sequence.
#'
#' @param seqs character vector of DNA sequences (A/C/G/T/N; case-insensitive)
#' @param pssm numeric matrix or data frame with columns named A, C, G, T (additional columns are allowed and will be ignored).
#'   Each row holds the probabilities or counts of the four bases at one motif position; log-odds matrices, \code{NA}
#'   values and rows summing to 0 are rejected.
#' @param mode character; one of "lse", "max", "pos", "count", or "scores"
#' @param bidirect logical; if TRUE, scans both strands (default: TRUE)
#' @param strand integer; \code{1} for the forward strand, \code{-1} for the
#'   reverse (default: \code{1}). Used only when \code{bidirect = FALSE}, and
#'   required there - \code{0} is refused, since exactly one strand is read and
#'   \code{0} cannot name it. Under \code{bidirect = TRUE} both strands are
#'   read and this is ignored.
#' @param score.thresh single number; windows scoring at or above this value are counted.
#'   Required when \code{mode="count"} and ignored otherwise. PWM scores are
#'   log-likelihoods, so the usable range depends on the PSSM, the prior and any
#'   spatial weights - calibrate with \code{mode="max"} before choosing one.
#' @param start_pos integer or NULL; 1-based inclusive start of ROI (default: 1)
#' @param end_pos integer or NULL; 1-based inclusive end of ROI (default: sequence length)
#' @param extend logical or integer; if TRUE, a motif anchored in the ROI may run up to
#'   w - 1 bases past its end (w being the motif length), so boundary-anchored motifs keep
#'   their full context; anchors must still start inside the ROI. If FALSE (default), only
#'   windows fully contained in the ROI are scored. An integer is the number of bases a
#'   window may run past \code{end_pos}: TRUE is w - 1 and FALSE is 0. An integer above
#'   w - 1 also scores windows that start after \code{end_pos}.
#' @param spat.factor numeric vector of finite values that are not negative; spatial weighting factors (optional)
#' @param spat.bin integer; bin size for spatial weighting
#' @param spat.min numeric; 1-based position, counted from \code{start_pos}, where the
#'   scanning window starts; spatial bins are counted from it (optional)
#' @param spat.max numeric; 1-based position, counted from \code{start_pos}, where the
#'   scanning window ends: only windows ending at or before it are scored (optional)
#' @param return_strand logical; if TRUE and \code{mode="pos"}, returns data.frame with
#'   \code{pos} and \code{strand} columns
#' @param skip_gaps logical; if TRUE, treat gap characters as holes and skip them while
#'   scanning. Windows are w consecutive non-gap bases (default: TRUE)
#' @param gap_chars character vector; which characters count as gaps (default: c("-", "."))
#' @param neutral_chars character vector; characters to score as unknown bases, by
#'   \code{neutral_chars_policy}, instead of leaving their windows out. Default: none, so a
#'   window holding \code{N} or any other non-ACGT character is not scored, as in the PWM
#'   virtual tracks. Pass e.g. \code{c("N", "n", "*")} to score them.
#' @param neutral_chars_policy character string; how to score the characters listed in
#'   \code{neutral_chars}. One of \code{"average"} (the column's mean log-probability),
#'   \code{"log_quarter"} (always \code{log(1/4)}), or \code{"na"} (return NA for the
#'   sequence, in every mode, when one stands anywhere in a scanned window, also next to a
#'   character that is not scored). Has no effect when \code{neutral_chars} is empty.
#' @param prior numeric; pseudocount added to frequencies (default: 0.01). Set to 0 for no pseudocounts.
#'
#' @return Numeric vector (for "lse"/"max"/"count" modes), integer vector (for "pos" mode),
#'   or data.frame with \code{pos} and \code{strand} columns (for "pos" mode with
#'   \code{return_strand=TRUE}). A sequence whose windows are all unscorable (for example
#'   all \code{N}) gives \code{0} for \code{"count"}, as \code{pwm.count} does. A sequence
#'   or ROI with no window at all (shorter than the motif), or an \code{NA} sequence, gives
#'   \code{NA} in every other mode, \code{"count"} included, as the PWM virtual tracks give for an
#'   interval without an anchor. For \code{"scores"}, a list with one numeric vector per
#'   sequence (named as \code{seqs}), as long as the sequence; see Details.
#'
#' @details
#' This function scores DNA sequences directly without requiring a genomics database.
#' For detailed documentation on PWM scoring modes, parameters, and spatial weighting,
#' see \code{\link{gvtrack.create}} (functions "pwm", "pwm.max", "pwm.max.pos", "pwm.count").
#'
#' The ROI (region of interest) is defined by \code{start_pos} and \code{end_pos}. As in the
#' PWM virtual tracks, a window on either strand is anchored at its first (leftmost) base,
#' which must not lie before \code{start_pos}. \code{extend} sets how many bases past
#' \code{end_pos} a window may run (w - 1 with TRUE, so every anchor in the ROI is scored),
#' never past the end of the sequence.
#'
#' When \code{skip_gaps=TRUE}, characters specified in \code{gap_chars} are treated as gaps.
#' Windows are defined as w consecutive non-gap bases, and \code{extend} counts non-gap
#' bases. All positions (\code{pos}) are reported
#' as 1-based indices on the original full sequence (including gaps). \code{start_pos} and
#' \code{end_pos} are interpreted as physical coordinates on the full sequence.
#'
#' By default a window holding \code{N} or any other character that is not A, C, G or T (in
#' either case) is not scored on either strand: it is left out, exactly as the \code{pwm},
#' \code{pwm.max}, \code{pwm.max.pos} and \code{pwm.count} virtual tracks leave it out, and a
#' sequence with no scorable window gives \code{-Inf} for \code{"lse"} and \code{"max"},
#' \code{NA} for \code{"pos"} and \code{0} for \code{"count"}. Characters listed in
#' \code{neutral_chars} are instead scored as unknown bases, the same on both strands, as
#' \code{neutral_chars_policy} says.
#'
#' Under \code{bidirect = TRUE} the forward and reverse-complement matches are
#' two readings of the same window, and every mode but \code{"pos"} combines
#' them at each window by log-sum-exp, after any spatial weights are applied:
#' \code{"lse"} then log-sum-exps those unions across the windows, \code{"max"}
#' takes the largest of them, and \code{"count"} thresholds each one once, so a
#' window is at most a single hit however well its reverse complement matches it.
#' That is the same union the \code{pwm}, \code{pwm.max} and \code{pwm.count}
#' virtual tracks take, and over the same windows, with the default \code{neutral_chars}, on a
#' sequence read from the genome (which holds no gap characters), \code{gseq.pwm()} agrees with
#' them to the precision the two share - the virtual tracks accumulate in single
#' precision and \code{gseq.pwm()} in double, so expect agreement to about
#' \code{1e-5} relative, not to the last bit. \code{mode = "pos"} instead takes
#' the better of the two strands, because it has to name one - what the
#' \code{pwm.max.pos} virtual track does - so \code{"max"} and \code{"pos"} can
#' select different windows, and the value from \code{"max"} is not necessarily
#' the score at the position from \code{"pos"}. The asymmetry is the \code{pwm} family's own
#' (\code{pwm.max} combines the strands, \code{pwm.max.pos} does not) and is
#' mirrored here rather than fixed on one side. With \code{bidirect = FALSE}
#' only the strand named by \code{strand} is read and there is nothing to
#' combine.
#'
#' With \code{mode = "scores"} each element of the returned list holds, for the corresponding
#' sequence, the score of the window anchored at each base (1-based, its leftmost base, on
#' either strand), as \code{pwm} gives at \code{iterator = 1}, bit for bit when called with
#' \code{extend = TRUE}. Bases where no window is anchored (before \code{start_pos}, past the
#' last anchor \code{end_pos} and \code{extend} allow, or too close to the end of the sequence)
#' are \code{NaN}; a window holding a base other than A, C, G or T scores \code{-Inf}; an
#' \code{NA} sequence gives a single \code{NA}. It runs in the calling process whatever
#' \code{gmultitasking} says, and refuses \code{spat.factor}, \code{spat.min},
#' \code{spat.max}, \code{neutral_chars}, and, while \code{skip_gaps} is TRUE, sequences
#' holding a gap character.
#'
#' @seealso \code{\link{gvtrack.create}} for detailed PWM parameter documentation
#'
#' @examples
#' \dontrun{
#' # Create a PSSM (position-specific scoring matrix) with frequency values
#' pssm <- matrix(
#'     c(
#'         0.7, 0.1, 0.1, 0.1, # Position 1: mostly A
#'         0.1, 0.7, 0.1, 0.1, # Position 2: mostly C
#'         0.1, 0.1, 0.7, 0.1, # Position 3: mostly G
#'         0.1, 0.1, 0.1, 0.7 # Position 4: mostly T
#'     ),
#'     ncol = 4, byrow = TRUE
#' )
#' colnames(pssm) <- c("A", "C", "G", "T")
#'
#' # Example sequences
#' seqs <- c("ACGTACGTACGT", "GGGGACGTCCCC", "TTTTTTTTTTT")
#'
#' # Score sequences using log-sum-exp (default mode)
#' gseq.pwm(seqs, pssm, mode = "lse")
#'
#' # Get maximum score
#' gseq.pwm(seqs, pssm, mode = "max")
#'
#' # Find position of best match
#' gseq.pwm(seqs, pssm, mode = "pos")
#'
#' # Find position with strand information
#' gseq.pwm(seqs, pssm, mode = "pos", bidirect = TRUE, return_strand = TRUE)
#'
#' # Count matches above threshold. score.thresh is mandatory in "count" mode
#' # and has no default: PWM scores are log-likelihoods, so calibrate it
#' # against the score range of your own PSSM.
#' range(gseq.pwm(seqs, pssm, mode = "max"))
#' gseq.pwm(seqs, pssm, mode = "count", score.thresh = -3)
#'
#' # Score only a region of interest
#' gseq.pwm(seqs, pssm, mode = "max", start_pos = 3, end_pos = 10)
#'
#' # Also score motifs that start in the region and end past it
#' gseq.pwm(seqs, pssm, mode = "count", score.thresh = -3, start_pos = 5, end_pos = 8, extend = TRUE)
#'
#' # Spatial weighting example: higher weight in the center
#' spatial_weights <- c(0.5, 1.0, 2.0, 1.0, 0.5)
#' gseq.pwm(seqs, pssm,
#'     mode = "lse",
#'     spat.factor = spatial_weights,
#'     spat.bin = 2
#' )
#' }
#'
#' @export
gseq.pwm <- function(seqs,
                     pssm,
                     mode = c("lse", "max", "pos", "count", "scores"),
                     bidirect = TRUE,
                     strand = 1L,
                     score.thresh = NULL,
                     start_pos = NULL,
                     end_pos = NULL,
                     extend = FALSE,
                     spat.factor = NULL,
                     spat.bin = 1L,
                     spat.min = NULL,
                     spat.max = NULL,
                     return_strand = FALSE,
                     skip_gaps = TRUE,
                     gap_chars = c("-", "."),
                     neutral_chars = character(0),
                     neutral_chars_policy = c("average", "log_quarter", "na"),
                     prior = 0.01) {
    # Validate inputs
    mode <- match.arg(mode)

    # 'score.thresh' decides what mode = "count" counts, and no value is right
    # for every PSSM: a misha PWM score is a log-likelihood, so its usable
    # range depends entirely on the matrix, the prior and the spatial weights.
    # The old default of 0 sat above the whole range of any non-deterministic
    # PSSM and silently counted nothing. Require it, as gseq.pwm_edits does.
    if (mode == "count") {
        if (is.null(score.thresh)) {
            stop("gseq.pwm(mode = \"count\") requires a 'score.thresh' argument. PWM scores are log-likelihoods, so there is no default that suits every PSSM - pick a threshold from the score distribution of your own matrix, e.g. with mode = \"max\".", call. = FALSE)
        }
        score.thresh <- .coerce_score_thresh(score.thresh)
    } else if (is.null(score.thresh)) {
        # Ignored outside mode = "count"; keep passing the historical value
        # down to C++ so nothing else changes.
        score.thresh <- 0
    }

    pssm <- .coerce_pssm_matrix(
        pssm,
        numeric_msg = "pssm must be a numeric matrix or data frame with numeric columns",
        ncol_msg = "pssm must have columns named A, C, G, T",
        colnames_msg = "pssm must have columns named A, C, G, T"
    )

    seq_names <- names(seqs)
    seqs <- as.character(seqs)

    w <- nrow(pssm)

    # Validate strand
    strand <- as.integer(strand)
    if (!strand %in% c(-1L, 0L, 1L)) {
        stop("strand must be -1, 0, or 1")
    }

    # Under bidirect = FALSE exactly one strand is read, so strand = 0 cannot
    # mean anything there. It used to be the DEFAULT and was honoured
    # inconsistently: "lse", "pos" and "count" read the forward strand while
    # "max" read BOTH and took their maximum, so one call answered -15.8050
    # under one mode and -0.2377 under another. The documentation promised a
    # third thing ("0 = both strands"), and the pwm and potts VIRTUAL TRACKS
    # have always refused the combination, as gseq.potts() does. Refused here
    # too, with the default moved to 1 so an ordinary gseq.pwm(bidirect =
    # FALSE) call keeps working and means what three of the four modes already
    # did.
    if (!bidirect && strand == 0L) {
        stop("gseq.pwm(bidirect = FALSE) needs an explicit strand: 1 for the forward strand, -1 for the reverse.", call. = FALSE)
    }

    # If bidirect is TRUE, override strand to 0
    if (bidirect) {
        strand <- 0L
    }

    # Validate gap parameters
    skip_gaps <- as.logical(skip_gaps)[1]

    neutral_chars <- as.character(neutral_chars)
    if (length(neutral_chars) > 0) {
        if (any(nchar(neutral_chars) != 1)) {
            stop("neutral_chars must contain only single characters")
        }
    }

    neutral_chars_policy <- match.arg(neutral_chars_policy)

    if (skip_gaps) {
        if (!is.character(gap_chars) || length(gap_chars) == 0) {
            stop("gap_chars must be a non-empty character vector")
        }
        if (any(nchar(gap_chars) != 1)) {
            stop("gap_chars must be single characters")
        }
        if (length(gap_chars) != length(unique(gap_chars))) {
            stop("gap_chars must be distinct")
        }
    }

    # Validate prior parameter
    if (!is.numeric(prior) || prior < 0 || prior > 1) {
        stop("prior must be a number between 0 and 1")
    }

    # Normalize bounds
    b <- .normalize_bounds(seqs, start_pos, end_pos, extend)

    for (nm in c("spat.min", "spat.max")) {
        v <- get(nm)
        if (!is.null(v) && (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 1)) {
            stop(sprintf("%s must be a single 1-based position (>= 1)", nm), call. = FALSE)
        }
    }
    if (!is.null(spat.max) && spat.max - (if (is.null(spat.min)) 1 else spat.min) + 1 < w) {
        stop(sprintf("the spat.min..spat.max window is shorter than the motif (%d bp), so no position can be scored", w), call. = FALSE)
    }

    if (!is.null(spat.factor) && (!is.numeric(spat.factor) || !all(is.finite(spat.factor)) || any(spat.factor < 0))) {
        stop("spat.factor must be a numeric vector of finite values that are not negative", call. = FALSE)
    }

    # no sequences: an empty result of the shape that others have
    if (!length(seqs) && mode == "pos") {
        return(if (isTRUE(as.logical(return_strand))) data.frame(pos = integer(0), strand = integer(0)) else integer(0))
    }

    # Prepare spatial parameters as a list
    spat_params <- list(
        spat.factor = if (!is.null(spat.factor)) as.numeric(spat.factor),
        spat.bin = as.integer(spat.bin),
        spat.min = if (!is.null(spat.min)) as.integer(spat.min),
        spat.max = if (!is.null(spat.max)) as.integer(spat.max)
    )

    if (mode == "scores") {
        if (!is.null(spat.factor) || !is.null(spat.min) || !is.null(spat.max)) {
            stop("gseq.pwm(mode = \"scores\") does not take spat.factor, spat.min or spat.max.", call. = FALSE)
        }
        if (length(neutral_chars) > 0) {
            stop("gseq.pwm(mode = \"scores\") does not take neutral_chars.", call. = FALSE)
        }
        if (skip_gaps) {
            has_gap <- Reduce(`|`, lapply(unique(c(toupper(gap_chars), tolower(gap_chars))), function(g) grepl(g, seqs, fixed = TRUE)))
            if (any(has_gap)) {
                stop("gseq.pwm(mode = \"scores\") does not skip gap characters: remove them from the sequences or use skip_gaps = FALSE.", call. = FALSE)
            }
        }
        out <- .Call(
            "C_gseq_pwm", seqs, pssm, mode, as.logical(bidirect), strand, as.numeric(score.thresh),
            as.integer(b$roi_start), as.integer(b$roi_end), extend, spat_params, FALSE,
            skip_gaps, as.character(gap_chars), as.numeric(prior), as.character(neutral_chars),
            neutral_chars_policy
        )
        names(out) <- seq_names
        return(out)
    }

    # Call C++ implementation (multitask or sequential)
    if (.ggetOption("gmultitasking")) {
        # .gcall, not .Call: this entry point forks, and .gcall's pid compare is the only
        # thing that kills a child that escaped back into R before R's shutdown deletes
        # the session tempdir out from under the parent.
        out <- .gcall(
            "C_gseq_pwm_multitask",
            seqs,
            pssm,
            mode,
            as.logical(bidirect),
            strand,
            as.numeric(score.thresh),
            as.integer(b$roi_start),
            as.integer(b$roi_end),
            extend,
            spat_params,
            as.logical(return_strand),
            skip_gaps,
            as.character(gap_chars),
            as.numeric(prior),
            as.character(neutral_chars),
            neutral_chars_policy,
            .misha_env()
        )
    } else {
        out <- .Call(
            "C_gseq_pwm",
            seqs,
            pssm,
            mode,
            as.logical(bidirect),
            strand,
            as.numeric(score.thresh),
            as.integer(b$roi_start),
            as.integer(b$roi_end),
            extend,
            spat_params,
            as.logical(return_strand),
            skip_gaps,
            as.character(gap_chars),
            as.numeric(prior),
            as.character(neutral_chars),
            neutral_chars_policy
        )
    }

    # For mode="pos" with return_strand=TRUE, ensure it's a proper data.frame
    if (mode == "pos" && return_strand && is.list(out)) {
        out <- as.data.frame(out, stringsAsFactors = FALSE)
    }

    return(out)
}

#' Score sequences under a Potts (pairwise energy) model
#'
#' Scores each sequence under a pairwise energy model - the `potts` family's
#' sequence-level entry point, the way \code{\link{gseq.pwm}} is the `pwm`
#' family's. The score of one width-\code{W} window is
#' \code{intercept + sum_i e[i, x_i] + sum_k J_k[x_i, x_j]}, and a sequence
#' longer than \code{W} is reduced over every window by \code{mode}.
#'
#' The parameterisation is not unique: adding a constant to a position's four
#' \code{e} entries, or a row or column shift to a \code{J} block, changes no
#' score, so \code{e} is comparable across positions only in the zero-sum
#' gauge, where \code{rowSums(e)} is 0 and every \code{J} block has zero row
#' and column sums.
#'
#' A Potts carries energies, not probabilities, so there is no \code{prior} and
#' no fallback for an ambiguous base: a window containing any non-ACGT base is
#' not scored and is left out of the reduction. A sequence that has windows but
#' none of them scorable returns \code{NA}, and \code{0} for
#' \code{mode = "count"}: it counted, and found none. A sequence shorter than
#' the model, or \code{NA}, returns \code{NA} for every mode including
#' \code{"count"} - there was no window to count.
#'
#' Under \code{bidirect = TRUE}, \code{mode = "max"} combines the two strands
#' at each window by log-sum-exp, matching the \code{potts} and
#' \code{potts.max} virtual tracks - and \code{\link{gseq.pwm}} with
#' \code{mode = "max"}, which combines them the same way.
#'
#' @param seqs character vector of sequences (case-insensitive).
#' @param model the energy model: a list with \code{e} (a \code{W x 4} numeric
#'   matrix, columns \code{A}, \code{C}, \code{G}, \code{T}), \code{J} (a list
#'   of \code{4x4} matrices, or an \code{npair x 16} matrix), \code{pairs} (an
#'   \code{npair x 2} matrix of 1-based position pairs, lower position first)
#'   and \code{intercept}. Extra elements named \code{width},
#'   \code{pair_strength}, \code{attr} or \code{link} are accepted and ignored,
#'   so an object with exactly these fields can be passed verbatim.
#' @param mode \code{"lse"} for the log-sum-exp over windows, \code{"max"} for
#'   the best window, \code{"pos"} for the 1-based position of the best window
#'   (signed by strand when \code{bidirect = TRUE}), \code{"count"} for the
#'   number of windows scoring at least \code{score.thresh}.
#' @param bidirect if \code{TRUE} (default) both strands are read. The two
#'   strands are combined at each window by log-sum-exp for \code{"lse"},
#'   \code{"max"} and \code{"count"}, and by the maximum for \code{"pos"},
#'   which has to name a strand. \code{\link{gseq.pwm}} splits the two the
#'   same way.
#' @param strand used only when \code{bidirect = FALSE}, and required there:
#'   \code{1} for the forward strand, \code{-1} for the reverse. The default
#'   \code{0} is accepted only under \code{bidirect = TRUE}, where both
#'   strands are read and it is ignored.
#' @param score.thresh required for \code{mode = "count"} and ignored
#'   otherwise. A Potts score is an energy whose usable range depends entirely
#'   on the model, so there is no default; read one off \code{mode = "max"}
#'   over your own sequences.
#' @param extend accepted for signature parity with \code{\link{gseq.pwm}} and
#'   ignored - a bare sequence has no genome to extend into.
#' @return a numeric vector, one value per sequence.
#' @seealso \code{\link{gseq.pwm}}, \code{\link{gvtrack.create}} for the
#'   \code{potts} virtual track functions.
#' @examples
#' # A W=2 model with a real coupling. On the per-position energies alone the
#' # model prefers "AC" (1 + 1), but the pair term penalises A-then-C and
#' # rewards G-then-T, so "GT" wins instead. Zero J out and the score collapses
#' # to intercept + sum_i e[i, x_i], which is a PWM and not a Potts.
#' e <- matrix(c(
#'     1, 0, 0, 0,
#'     0, 1, 0, 0
#' ), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
#' J <- list(matrix(c(
#'     0, -3, 0, 0,
#'     0, 0, 0, 0,
#'     0, 0, 0, 3,
#'     0, 0, 0, 0
#' ), 4, 4, byrow = TRUE))
#' pairs <- matrix(c(1L, 2L), ncol = 2)
#' model <- list(e = e, J = J, pairs = pairs, intercept = 0)
#'
#' # -1 and 3: the coupling picks the winner, not the per-position energies
#' gseq.potts(c("AC", "GT"), model, mode = "max", bidirect = FALSE, strand = 1)
#'
#' # the reverse strand scores the reverse complement, so the two swap
#' gseq.potts(c("AC", "GT"), model, mode = "max", bidirect = FALSE, strand = -1)
#'
#' # bidirect unions the strands by LOG-SUM-EXP, not by maximum. "CA" scores 0
#' # on both strands, so it comes back as log(2) = 0.693 rather than 0 - and a
#' # window with an N is left out of the reduction entirely.
#' gseq.potts(c("AC", "GT", "CA", "AN"), model, mode = "max", bidirect = TRUE)
#'
#' gseq.potts("ACGTACAC", model,
#'     mode = "count", score.thresh = 1.5, bidirect = FALSE, strand = 1
#' )
#' @export
gseq.potts <- function(seqs, model, mode = c("lse", "max", "pos", "count"),
                       bidirect = TRUE, strand = 0L, score.thresh = NULL,
                       extend = FALSE) {
    mode <- match.arg(mode)

    if (mode == "count") {
        if (is.null(score.thresh)) {
            stop("gseq.potts(mode = \"count\") requires a 'score.thresh' argument. A Potts score is an energy whose usable range depends entirely on the model, so there is no default that suits every one - read a threshold off mode = \"max\" over your own sequences.", call. = FALSE)
        }
        score.thresh <- .coerce_score_thresh(score.thresh)
    } else if (is.null(score.thresh)) {
        score.thresh <- 0
    }

    if (!is.logical(bidirect) || length(bidirect) != 1L || is.na(bidirect)) {
        stop("bidirect must be TRUE or FALSE", call. = FALSE)
    }
    strand <- as.integer(strand)
    if (!strand %in% c(-1L, 0L, 1L)) {
        stop("strand must be -1, 0, or 1", call. = FALSE)
    }
    if (bidirect) {
        strand <- 0L
    } else if (strand == 0L) {
        # 0 is the signature default, kept for parity with gseq.pwm(). Under
        # bidirect = FALSE it cannot mean anything: exactly one strand is read,
        # and silently picking the forward one hands half an answer to a caller
        # carrying gseq.pwm()'s "0 = both strands" reading over.
        stop("gseq.potts(bidirect = FALSE) needs an explicit strand: 1 for the forward strand, -1 for the reverse.", call. = FALSE)
    }

    # The same list .vtrack_params_potts() builds, parsed by the same C++, so
    # gseq.potts() and a potts vtrack cannot disagree about what a model means.
    # strand = 0 never reaches strand_mode: bidirect already implies both.
    params <- .potts_params(model,
        bidirect = bidirect,
        extend = extend,
        strand = if (strand == 0L) 1L else strand,
        score.thresh = score.thresh,
        what = "gseq.potts"
    )

    .Call(
        "C_gseq_potts",
        as.character(seqs),
        params,
        as.integer(match(mode, c("lse", "max", "pos", "count")) - 1L),
        .misha_env()
    )
}

#' Show optimal edits to reach a PWM score threshold
#'
#' For each input sequence (or genomic interval), finds the optimal motif window
#' and the specific base changes needed to reach \code{score.thresh}. Returns a
#' long-format data frame with one row per edit.
#'
#' This is an investigation tool: use it on a small set of positions (e.g., from
#' \code{gscreen}) to see what mutations would activate latent binding sites.
#'
#' @param seqs character vector of DNA sequences, OR a data frame of genomic
#'   intervals (with columns chrom, start, end). When intervals are provided,
#'   sequences are extracted automatically via \code{gseq.extract}, and the
#'   windows scanned are those the \code{pwm.edit_distance} virtual track scans
#'   for the same interval. A \code{strand} column is ignored, as by the virtual
#'   track: the strand scanned is set by \code{bidirect} and \code{strand}.
#' @param pssm numeric matrix or data frame with columns A, C, G, T. Each row
#'   is a motif position and holds the probabilities or counts of the four
#'   bases; log-odds matrices, \code{NA} values and rows summing to 0 are
#'   rejected.
#' @param score.thresh single number; target PWM log-likelihood score to reach.
#' @param max_edits integer or NULL; maximum number of edits to search. NULL
#'   means no cap. Default NULL.
#' @param max_indels integer or NULL; maximum number of insertions and deletions
#'   allowed (default NULL, substitutions only). When > 0, a banded
#'   Needleman-Wunsch DP is used. Edits are reported with \code{edit_type}
#'   "sub", "ins", or "del". An inserted base is the best its motif column
#'   allows (the column maximum for \code{"above"}, the minimum for
#'   \code{"below"}) and is scored as such.
#' @param bidirect logical; scan both strands? Default TRUE.
#' @param prior numeric; pseudocount for PSSM frequencies. Default 0.01.
#' @param score.min numeric or NULL; skip windows with PWM score below this.
#'   Default NULL (no filter). The score is the window's ungapped score (the
#'   PSSM-length window from its start), also with \code{max_indels > 0}; a
#'   window without one (a non-ACGT base among its first PSSM-length bases) is
#'   skipped when a filter is set.
#' @param score.max numeric or NULL; skip windows with PWM score above this.
#'   Default NULL (no filter). Same score as \code{score.min}.
#' @param extend logical or integer; extend sequence for boundary motifs.
#'   Default TRUE. For interval input it means what it means for the
#'   \code{pwm.edit_distance} virtual track: \code{TRUE} or a positive integer
#'   lets a window start at every position of the interval and read bases past
#'   its end; \code{FALSE} or 0 keeps every window (deletions included) inside
#'   the interval. For a sequence, its end acts as a chromosome end: with
#'   \code{max_indels > 0}, \code{TRUE} lets a window start wherever at least
#'   \code{max(1, w - max_indels)} bases remain (insertions supply the rest),
#'   as the virtual track does at a chromosome end, and an integer lets a
#'   window run at most that many bases past the end.
#' @param strand integer; which strand to scan when \code{bidirect=FALSE}.
#'   1=forward, -1=reverse. Default 1.
#' @param direction character; direction of the edit distance query.
#'   \code{"above"} (default) finds minimum edits to bring score above
#'   \code{score.thresh}; \code{"below"} finds minimum edits to bring score
#'   below \code{score.thresh}. With \code{"below"} and \code{bidirect = TRUE},
#'   as in the \code{pwm.edit_distance} virtual track, both strand readings of a
#'   window must end up below the threshold. A substitution changes both, so the
#'   substitutions are searched for over the two readings at once, and a window
#'   that cannot be brought below on both is left out. The window is reported as
#'   its forward reading: \code{strand} is 1, and \code{window_seq}, the scores
#'   and each edit's \code{gain} are those of that reading. With
#'   \code{max_indels > 0} the readings are aligned separately and the strand
#'   that needs more edits decides and is reported.
#' @return A data frame (long format) with one row per edit, containing columns:
#' \describe{
#'   \item{seq_idx}{Index into input sequences/intervals (1-based)}
#'   \item{strand}{+1 (forward) or -1 (reverse strand)}
#'   \item{window_start}{1-based position of optimal window within sequence}
#'   \item{score_before}{PWM score before edits}
#'   \item{score_after}{PWM score after all edits}
#'   \item{n_edits}{Total number of edits needed}
#'   \item{edit_num}{Which edit this row represents (1, 2, ...)}
#'   \item{motif_col}{1-based position within the motif where the edit occurs}
#'   \item{ref}{Current base at this position}
#'   \item{alt}{Suggested replacement base}
#'   \item{gain}{Score improvement from this individual edit}
#'   \item{window_seq}{Motif-length sequence at the optimal window (as seen by PSSM, reverse-complemented if on reverse strand)}
#'   \item{mutated_seq}{Same sequence with all edits applied}
#' }
#'
#' When intervals are provided, additional columns \code{chrom}, \code{start},
#' \code{end} are included.
#'
#' Sequences already above the threshold produce a single row with
#' \code{n_edits = 0}. Unreachable sequences are omitted from the output.
#'
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#'
#' # Simple PSSM
#' pssm <- matrix(c(1, 0, 0, 0, 0, 1, 0, 0),
#'     nrow = 2,
#'     dimnames = list(NULL, c("A", "C", "G", "T"))
#' )
#'
#' # What edits are needed?
#' gseq.pwm_edits("CCGTACGT", pssm, score.thresh = -0.5, prior = 0)
#'
#' @export
#' @seealso \code{\link{gseq.pwm}}, \code{\link{gvtrack.create}}
gseq.pwm_edits <- function(seqs,
                           pssm,
                           score.thresh,
                           max_edits = NULL,
                           max_indels = NULL,
                           bidirect = TRUE,
                           prior = 0.01,
                           score.min = NULL,
                           score.max = NULL,
                           extend = TRUE,
                           strand = 1L,
                           direction = "above") {
    # Validate PSSM
    pssm <- .coerce_pssm_matrix(
        pssm,
        numeric_msg = "pssm must be a numeric matrix or data frame with numeric columns",
        ncol_msg = "pssm must have columns named A, C, G, T",
        colnames_msg = "pssm must have columns named A, C, G, T"
    )

    # Handle interval input: extract sequences
    is_intervals <- is.data.frame(seqs) &&
        all(c("chrom", "start", "end") %in% colnames(seqs))

    intervals_df <- NULL
    if (is_intervals) {
        intervals_df <- seqs
        # The windows scanned are the pwm.edit_distance vtrack's for the same
        # interval and extend value. The vtrack reads extend = TRUE or a
        # positive integer as TRUE: the sequence is padded at the END by
        # (motif length + max_indels - 1), clipped at the chromosome end, and a
        # window starts at every interval position. With extend = FALSE or 0
        # nothing is padded and a window must fit in the interval: the last
        # start is interval length - motif length, and with indels a deletion
        # window may not run past the interval end either.
        w <- nrow(pssm)
        indel_extra <- if (!is.null(max_indels)) as.integer(max_indels) else 0L
        ext_flag <- isTRUE(extend) ||
            (is.numeric(extend) && length(extend) == 1 && !is.na(extend) && extend > 0)
        ext <- if (ext_flag) w - 1L + indel_extra else 0L
        extended_intervals <- intervals_df
        # A strand column is ignored, as the vtrack ignores it: gseq.extract()
        # would return strand = -1 rows reverse-complemented, and the scan
        # (and, with indels, its extra bases at the END) would then run over
        # the other strand. The strand scanned is set by bidirect / strand.
        extended_intervals$strand <- NULL
        extended_intervals$end <- extended_intervals$end + ext
        extended_intervals <- .gintervals.canonical_chroms(extended_intervals) # aliases, for the lookup below
        # Clamp to chromosome boundaries (vectorized: O(N) total, not O(N*M))
        chrom_sizes <- gintervals.all()
        chr_end <- setNames(chrom_sizes$end, as.character(chrom_sizes$chrom))
        max_end <- chr_end[as.character(extended_intervals$chrom)]
        keep <- !is.na(max_end)
        extended_intervals$end[keep] <- pmin(extended_intervals$end[keep], max_end[keep])
        seqs <- gseq.extract(extended_intervals)
        # Window starts are limited through the ROI (1-based; C++ lets a window
        # start up to roi_end - w, and no later than where fewer than the
        # shortest window's bases remain). Padded: roi_end = length + w - 1, so
        # the last start is length - 1; where the padding was clipped at the
        # chromosome end, windows of fewer than w bases (indels) start there as
        # in the vtrack. Not padded: roi_end = length, so the last start is
        # length - w.
        interval_lengths <- intervals_df$end - intervals_df$start
        roi_start <- rep(1L, length(seqs))
        roi_end <- as.integer(if (ext_flag) interval_lengths + w - 1L else interval_lengths)
    } else {
        seqs <- as.character(seqs)
        roi_start <- NULL
        roi_end <- NULL
    }

    # Validate parameters
    # Same contract as the pwm.edit_distance vtracks and pwm.count: one value,
    # numbers and character/factor spellings of numbers accepted, everything
    # else rejected by name. See .coerce_score_thresh().
    score.thresh <- .coerce_score_thresh(score.thresh)
    if (!is.null(max_edits)) {
        max_edits <- as.integer(max_edits)
        if (max_edits < 1) stop("max_edits must be NULL or a positive integer")
    }
    if (!is.null(max_indels)) {
        max_indels <- as.integer(max_indels)
        if (max_indels < 0) stop("max_indels must be NULL or a non-negative integer")
    }
    if (!is.logical(bidirect) || length(bidirect) != 1L || is.na(bidirect)) {
        stop("bidirect must be TRUE or FALSE", call. = FALSE)
    }
    # an NA extend acted as TRUE on sequences, as it did in gseq.pwm and gseq.kmer
    if (length(extend) != 1 || is.na(extend)) {
        stop("extend must be FALSE, TRUE, or a non-negative integer", call. = FALSE)
    }
    if (!is.numeric(prior) || prior < 0 || prior > 1) stop("prior must be between 0 and 1")
    if (strand != 1 && strand != -1) stop("strand must be 1 or -1")
    if (!direction %in% c("above", "below")) stop("direction must be 'above' or 'below'")

    strand_mode <- if (bidirect) 0L else as.integer(strand)

    # When intervals were used, extension was already done in R — pass FALSE to C++
    # to avoid double-extension of the ROI window search range.
    # For bare sequences, pass the user's extend value.
    c_extend <- if (is_intervals) FALSE else extend

    # Call C++
    result <- .Call(
        "C_gseq_pwm_edits",
        seqs,
        pssm,
        as.numeric(score.thresh),
        max_edits,
        max_indels,
        as.logical(bidirect),
        strand_mode,
        as.numeric(prior),
        if (!is.null(roi_start)) as.integer(roi_start) else NULL,
        if (!is.null(roi_end)) as.integer(roi_end) else NULL,
        if (is.logical(c_extend)) as.logical(c_extend) else as.integer(c_extend),
        if (!is.null(score.min)) as.numeric(score.min) else NULL,
        if (!is.null(score.max)) as.numeric(score.max) else NULL,
        as.character(direction)
    )

    # Add interval columns if input was intervals
    if (is_intervals) {
        result$chrom <- intervals_df$chrom[result$seq_idx]
        result$start <- intervals_df$start[result$seq_idx]
        result$end <- intervals_df$end[result$seq_idx]
        # Reorder columns
        result <- result[, c(
            "seq_idx", "chrom", "start", "end",
            "strand", "window_start",
            "score_before", "score_after", "n_edits",
            "edit_num", "motif_col", "ref", "alt", "gain",
            "edit_type", "window_seq", "mutated_seq"
        )]
    }

    return(result)
}

#' Score DNA sequences with a k-mer over a region of interest
#'
#' Counts exact matches of a k-mer in DNA sequences over a specified region of interest
#' (ROI). The ROI is defined by \code{start_pos} and \code{end_pos} (1-based, inclusive),
#' with optional extension controlled by \code{extend}.
#'
#' @param seqs character vector of DNA sequences (A/C/G/T/N; case-insensitive)
#' @param kmer single character string containing the k-mer to search for (A/C/G/T only)
#' @param mode character; one of "count" or "frac"
#' @param strand integer; 1=forward, -1=reverse, 0=both strands, summed (default: 0)
#' @param start_pos integer or NULL; 1-based inclusive start of ROI (default: 1)
#' @param end_pos integer or NULL; 1-based inclusive end of ROI (default: sequence length)
#' @param extend logical or integer; if TRUE, counts k-mers whose anchor lies in the ROI
#'   even if the k-mer extends beyond its end; if FALSE (default), only k-mers fully
#'   contained in the ROI are considered. An integer is the number of bases a k-mer may
#'   run past \code{end_pos}: TRUE is k-1 and FALSE is 0. An integer above k-1 also
#'   counts k-mers that start after \code{end_pos} (and \code{frac} counts their starts).
#' @param skip_gaps logical; if TRUE, treat gap characters as holes and skip them while
#'   scanning. Windows are k consecutive non-gap bases (default: TRUE)
#' @param gap_chars character vector; which characters count as gaps (default: c("-", "."))
#'
#' @return Numeric vector with counts (for "count" mode) or fractions (for "frac" mode).
#'   Returns 0 when sequence is too short or ROI is invalid, and NA for an \code{NA} sequence.
#'
#' @details
#' This function counts k-mer occurrences in DNA sequences directly without requiring
#' a genomics database. For detailed documentation on k-mer counting parameters, see
#' \code{\link{gvtrack.create}} (functions "kmer.count" and "kmer.frac").
#'
#' The ROI (region of interest) is defined by \code{start_pos} and \code{end_pos}. As in the
#' k-mer virtual tracks, a match on either strand is anchored at its first (leftmost) base,
#' which must not lie before \code{start_pos}. \code{extend} sets how many bases past
#' \code{end_pos} a match may run (k-1 with TRUE, so every anchor in the ROI counts), never
#' past the end of the sequence.
#'
#' With \code{strand=0} the matches on the two strands are summed, as in the k-mer virtual
#' tracks, so a palindromic k-mer (its own reverse complement) counts twice per site and
#' \code{strand=0} issues a warning; use \code{strand=1} or \code{-1} to count it once.
#'
#' For \code{mode="frac"} the denominator is the number of possible anchors in the ROI:
#' every anchor with \code{extend=TRUE} (minus the last k-1 at the end of the sequence), the
#' first n-k+1 of an n-base ROI with \code{extend=FALSE}; with \code{strand=0} anchors on
#' both strands are counted, so the fraction stays in [0, 1].
#'
#' When \code{skip_gaps=TRUE}, characters specified in \code{gap_chars} are treated as gaps.
#' Windows are k consecutive non-gap bases, anchored at their first base, and \code{extend}
#' and the \code{frac} denominator count non-gap bases and windows. \code{start_pos} and
#' \code{end_pos} are interpreted as physical coordinates on the full sequence.
#'
#' @seealso \code{\link{gvtrack.create}} for detailed k-mer parameter documentation
#'
#' @examples
#' \dontrun{
#' # Example sequences
#' seqs <- c("CGCGCGCGCG", "ATATATATAT", "ACGTACGTACGT")
#'
#' # Count CG dinucleotides on both strands (CG is its own reverse complement, so
#' # each site counts twice and a warning is given)
#' gseq.kmer(seqs, "CG", mode = "count", strand = 0)
#'
#' # Count on forward strand only
#' gseq.kmer(seqs, "CG", mode = "count", strand = 1)
#'
#' # Get CG fraction
#' gseq.kmer(seqs, "CG", mode = "frac", strand = 1)
#'
#' # Count in a specific region
#' gseq.kmer(seqs, "CG", mode = "count", strand = 1, start_pos = 2, end_pos = 8)
#'
#' # Also count k-mers that start in the region and end past it
#' gseq.kmer(seqs, "CG", mode = "count", strand = 1, start_pos = 2, end_pos = 8, extend = TRUE)
#'
#' # Calculate GC content by summing G and C fractions
#' g_frac <- gseq.kmer(seqs, "G", mode = "frac", strand = 1)
#' c_frac <- gseq.kmer(seqs, "C", mode = "frac", strand = 1)
#' gc_content <- g_frac + c_frac
#' gc_content
#'
#' # Compare AC counts on different strands (AC on the reverse strand is GT on the forward)
#' ac_forward <- gseq.kmer(seqs, "AC", mode = "count", strand = 1)
#' ac_reverse <- gseq.kmer(seqs, "AC", mode = "count", strand = -1)
#' ac_both <- gseq.kmer(seqs, "AC", mode = "count", strand = 0)
#' data.frame(forward = ac_forward, reverse = ac_reverse, both = ac_both)
#' }
#'
#' @export
gseq.kmer <- function(seqs,
                      kmer,
                      mode = c("count", "frac"),
                      strand = 0L,
                      start_pos = NULL,
                      end_pos = NULL,
                      extend = FALSE,
                      skip_gaps = TRUE,
                      gap_chars = c("-", ".")) {
    # Validate inputs
    mode <- match.arg(mode)

    if (!is.character(kmer) || length(kmer) != 1) {
        stop("kmer must be a single character string")
    }

    kmer <- toupper(as.character(kmer)[1L])
    if (!grepl("^[ACGT]+$", kmer)) {
        stop("kmer must contain only A, C, G, T characters")
    }

    seqs <- as.character(seqs)

    # Validate strand
    strand <- as.integer(strand)
    if (!strand %in% c(-1L, 0L, 1L)) {
        stop("strand must be -1, 0, or 1")
    }

    # Same warning as the kmer vtracks (.vtrack_params_kmer)
    if (strand == 0L && kmer == grevcomp(kmer)) {
        warning(paste0("kmer sequence '", kmer, "' is palindromic, please set strand to 1 or -1 to avoid double counting"))
    }

    # Validate gap parameters
    skip_gaps <- as.logical(skip_gaps)[1]
    if (skip_gaps) {
        if (!is.character(gap_chars) || length(gap_chars) == 0) {
            stop("gap_chars must be a non-empty character vector")
        }
        if (any(nchar(gap_chars) != 1)) {
            stop("gap_chars must be single characters")
        }
        if (length(gap_chars) != length(unique(gap_chars))) {
            stop("gap_chars must be distinct")
        }
    }

    # Normalize bounds
    b <- .normalize_bounds(seqs, start_pos, end_pos, extend)

    # Call C++ implementation (returns counts or fractions depending on mode)
    result <- .Call(
        "C_gseq_kmer",
        seqs,
        kmer,
        mode,
        strand,
        as.integer(b$roi_start),
        as.integer(b$roi_end),
        extend,
        skip_gaps,
        as.character(gap_chars)
    )

    return(result)
}

#' Compute k-mer distribution in genomic intervals
#'
#' Counts the occurrence of all k-mers (of size k) within the specified
#' genomic intervals, optionally excluding masked regions.
#'
#' @param intervals Genomic intervals to analyze. Overlapping intervals are
#'        unified first, so each position is counted once; a k-mer that crosses
#'        from an interval into an adjacent one is not counted.
#' @param k Integer k-mer size (1-10). Default is 6.
#' @param mask Optional intervals to exclude from counting. A k-mer that
#'        overlaps the mask is not counted. The mask names genome positions,
#'        also for a strand -1 interval, whose sequence is read reverse
#'        complemented.
#'
#' @return A data frame with columns:
#'   \describe{
#'     \item{kmer}{Character string representing the k-mer sequence}
#'     \item{count}{Number of occurrences of this k-mer}
#'   }
#'   Only k-mers with count > 0 are included. K-mers containing N bases
#'   are not counted.
#'
#' @examples
#' gdb.init_examples()
#'
#' # Count all 6-mers in first 10kb of chr1
#' intervals <- data.frame(chrom = "chr1", start = 0, end = 10000)
#' kmer_dist <- gseq.kmer.dist(intervals, k = 6)
#' head(kmer_dist)
#'
#' # Count dinucleotides
#' dinucs <- gseq.kmer.dist(intervals, k = 2)
#' dinucs
#'
#' # Count with mask
#' mask <- data.frame(chrom = "chr1", start = 5000, end = 6000)
#' kmer_dist_masked <- gseq.kmer.dist(intervals, k = 6, mask = mask)
#'
#' @seealso \code{\link{gseq.extract}}, \code{\link{gseq.kmer}}
#' @export
gseq.kmer.dist <- function(intervals, k = 6L, mask = NULL) {
    .gcheckroot()

    # Validate k
    k <- as.integer(k)
    if (length(k) != 1 || is.na(k) || k < 1 || k > 10) {
        stop("k must be an integer between 1 and 10", call. = FALSE)
    }

    # Call C++ implementation
    result <- .gcall(
        "C_gseq_kmer_dist",
        intervals,
        k,
        mask,
        .misha_env()
    )

    result
}

#' Draw sequences from a position weight matrix
#'
#' Draws \code{n} sequences from a position weight matrix: each base is drawn
#' independently from its position's row of the matrix.
#'
#' Each row is normalized to sum to 1, so it may hold probabilities or
#' non-negative weights such as counts. The draws use R's random number
#' generator: \code{set.seed()} before the call makes it reproducible, and with
#' \code{seed} the call sets the seed itself and leaves the generator's state
#' as it was. The first \code{m} sequences of a call with \code{n > m} equal
#' those of the same call with \code{n = m}. The draws differ from those of
#' pymisha's \code{gseq_pwm_sample} for the same seed.
#'
#' @param pssm numeric matrix or data frame with columns named A, C, G, T (other
#' columns are ignored), one row per motif position: probabilities or
#' non-negative weights
#' @param n number of sequences
#' @param seed optional whole number from -2147483647 to 2147483647: the seed of
#' the draws (\code{\link{set.seed}})
#' @return A character vector of \code{n} sequences, each of \code{nrow(pssm)}
#' bases.
#' @seealso \code{\link{gseq.pwm}}, \code{\link{gseq.shuffle}}
#' @keywords ~pwm ~sequence
#' @examples
#' pssm <- matrix(c(
#'     0.97, 0.01, 0.01, 0.01,
#'     0.01, 0.97, 0.01, 0.01,
#'     0.25, 0.25, 0.25, 0.25
#' ), ncol = 4, byrow = TRUE, dimnames = list(NULL, c("A", "C", "G", "T")))
#' gseq.pwm_sample(pssm, 3, seed = 60427)
#'
#' @export
gseq.pwm_sample <- function(pssm, n = 1, seed = NULL) {
    pssm <- .coerce_pssm_matrix(
        pssm,
        numeric_msg = "pssm must be a numeric matrix or data frame with numeric columns",
        ncol_msg = "pssm must have columns named A, C, G, T",
        colnames_msg = "pssm must have columns named A, C, G, T"
    )
    if (!is.numeric(n) || length(n) != 1 || is.na(n) || !is.finite(n) || n != round(n) || n < 0) {
        stop("n must be a whole number of at least 0", call. = FALSE)
    }
    if (!is.null(seed)) {
        # set.seed() takes an R integer: NA_integer_ is -2^31
        if (!is.numeric(seed) || length(seed) != 1 || is.na(seed) || !is.finite(seed) || seed != round(seed) ||
            abs(seed) > .Machine$integer.max) {
            stop(sprintf("seed must be NULL or a whole number from %d to %d", -.Machine$integer.max, .Machine$integer.max), call. = FALSE)
        }
        if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
            old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
            on.exit(assign(".Random.seed", old, envir = globalenv()), add = TRUE)
        } else {
            on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()), add = TRUE)
        }
        set.seed(seed)
    }
    w <- nrow(pssm)
    if (n == 0 || w == 0) {
        return(rep("", n))
    }
    cdf <- t(apply(pssm / rowSums(pssm), 1, cumsum))
    # one column per sequence, its positions in order
    u <- matrix(stats::runif(w * n), nrow = w)
    codes <- 1L + (u > cdf[, 1]) + (u > cdf[, 2]) + (u > cdf[, 3])
    bases <- matrix(c("A", "C", "G", "T")[codes], nrow = w)
    do.call(paste0, lapply(seq_len(w), function(i) bases[i, ]))
}
