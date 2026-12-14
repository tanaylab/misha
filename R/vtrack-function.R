# Virtual tracks whose source is a function of the iterator intervals.

# Whether `f` has a parameter named `param` ("..." alone does not count); with `default`, one
# that has a default.
.gvtrack_function_takes <- function(f, param, default = FALSE) {
    fmls <- tryCatch(formals(args(f)), error = function(e) NULL)
    if (!(param %in% names(fmls))) {
        return(FALSE)
    }
    !default || !identical(fmls[[param]], quote(expr = ))
}

# The checks of gvtrack.create for a function source; returns the fields of the virtual track.
.gvtrack_function_create <- function(vtrackstr, src, func, params, dim, edits, anchor) {
    if (!is.null(func) && !(is.character(func) && length(func) == 1 && !is.na(func) && tolower(func) == "avg")) {
        stop(sprintf(
            "Virtual track %s: a function source gives one value per interval, so func must be 'avg', not '%s'",
            vtrackstr, paste(as.character(func), collapse = " ")
        ), call. = FALSE)
    }
    if (!is.null(params)) {
        stop(sprintf("Virtual track %s: function avg does not accept any parameters", vtrackstr), call. = FALSE)
    }
    if (!is.null(dim) && !identical(as.numeric(dim), 0)) {
        stop(sprintf("Virtual track %s: dim cannot be used with a function source", vtrackstr), call. = FALSE)
    }
    c(list(src = src, func = "avg"), .gvtrack_function_edits_create(vtrackstr, src, edits, anchor))
}

# `f(intervals, ...)` as one number per interval: a numeric vector, a one-column matrix or a
# one-column data frame, in the order of `intervals`. `name` is the virtual track named in errors.
.gvtrack_function_call <- function(name, f, intervals, args = list()) {
    # f(intervals, edits = args[["edits"]], ...): a call that an error of the function shows short
    call <- as.call(c(
        list(quote(f), quote(intervals)),
        lapply(stats::setNames(names(args), names(args)), function(a) call("[[", quote(args), a))
    ))
    values <- eval(call)
    if (is.data.frame(values) && ncol(values) == 1) {
        values <- values[[1]]
    } else if (is.matrix(values) && ncol(values) == 1) {
        values <- values[, 1]
    }
    n <- nrow(intervals)
    if (is.factor(values) || !(is.numeric(values) || is.logical(values)) || !is.null(dim(values))) {
        stop(sprintf(
            "Virtual track %s: the function returned %s for %d intervals; expected one number per interval (a numeric vector or a one-column data frame)",
            name, .gvtrack_function_describe(values), n
        ), call. = FALSE)
    }
    if (length(values) != n) {
        stop(sprintf(
            "Virtual track %s: the function returned %d values for %d intervals; expected one value per interval (a numeric vector or a one-column data frame)",
            name, length(values), n
        ), call. = FALSE)
    }
    as.numeric(values)
}

.gvtrack_function_describe <- function(x) {
    if (!is.null(dim(x))) {
        sprintf("a %s of %s", class(x)[1], paste(dim(x), collapse = " x "))
    } else {
        sprintf("a value of class %s", class(x)[1])
    }
}

# Called by the scan (TrackExpressionVars::set_function_vars) with the intervals of one evaluation
# buffer, already shifted and cut to their chromosomes: the values of virtual track `name` on
# them. `chromid` are 1-based chromosome ids, `row` the 1-based row of the query's intervals each
# one comes from. In gextract.variants `sub_pos` and `sub_base` (0..3 = A, C, G, T; -1 = none)
# give one substitution per interval. `row_edits` are the literal edits of this scan for a virtual
# track whose edits are a table by iterator row (NULL otherwise).
.gvtrack_function_values <- function(name, chromid, start, end, row, sub_pos, sub_base, row_edits = NULL) {
    var <- .gvtrack.get(name)
    f <- var$src
    chroms <- levels(get("ALLGENOME", envir = .misha)[[1]]$chrom)
    intervals <- data.frame(chrom = factor(chroms[chromid], levels = chroms), start = start, end = end)

    if (is.null(sub_base)) {
        return(.gvtrack_function_call(name, f, intervals, .gvtrack_function_edits_args(name, var, intervals, row, row_edits)))
    }

    values <- numeric(nrow(intervals))
    plain <- sub_base < 0
    if (any(plain)) {
        rows <- intervals[plain, , drop = FALSE]
        rownames(rows) <- NULL
        values[plain] <- .gvtrack_function_call(name, f, rows)
    }
    if (!all(plain)) {
        rows <- intervals[!plain, , drop = FALSE]
        rownames(rows) <- NULL
        pos <- sub_pos[!plain]
        ref <- .gseq_toupper(gseq.extract(data.frame(chrom = rows$chrom, start = pos, end = pos + 1)))
        variants <- data.frame(
            chrom = rows$chrom, start = pos, ref = ref, alt = c("A", "C", "G", "T")[sub_base[!plain] + 1L],
            stringsAsFactors = FALSE
        )
        values[!plain] <- .gvtrack_function_call(name, f, rows, list(variants = variants))
    }
    values
}

# gextract.variants: refuses the function virtual tracks `names` of an expression that have
# edits or no `variants` parameter.
.gvtrack_function_check_variants <- function(names) {
    names <- sort(names)
    for (name in names) {
        if (!is.null(.gvtrack.get(name)$edits)) {
            stop(sprintf("gextract.variants: virtual track %s has edits of its own", name), call. = FALSE)
        }
    }
    for (name in names) {
        if (!.gvtrack_function_takes(.gvtrack.get(name)$src, "variants", default = TRUE)) {
            stop(sprintf(
                "Virtual track %s: a function source in gextract.variants needs a parameter named variants with a default, which takes the substitutions",
                name
            ), call. = FALSE)
        }
    }
}
