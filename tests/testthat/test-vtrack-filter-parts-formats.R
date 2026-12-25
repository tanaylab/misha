# Virtual tracks with a filter that splits the iterator interval into parts, on dense, sparse and array tracks of an
# indexed and of a per-chromosome database. Each call reads one virtual track alone: a function that merges the parts
# must not depend on what another virtual track of the same source computes. The expected values are computed here from
# the values that lie on unmasked bases.

parts_functions <- c(
    "avg", "nearest", "sum", "weighted.sum", "min", "max", "stddev", "lse", "exists", "size", "first", "last",
    "first.pos.abs", "first.pos.relative", "last.pos.abs", "last.pos.relative",
    "min.pos.abs", "min.pos.relative", "max.pos.abs", "max.pos.relative", "quantile"
)

# items: start, end, value of the items with a value; free: is a base (0-based position + 1) unmasked
parts_expected <- function(func, items, free, start, end) {
    if (!any(free[(start + 1):end])) {
        return(NaN) # a fully masked interval
    }
    items <- items[items$end > start & items$start < end, ]
    bases <- lapply(seq_len(nrow(items)), function(i) {
        at <- seq(max(items$start[i], start), min(items$end[i], end) - 1)
        at[free[at + 1]]
    })
    kept <- lengths(bases) > 0
    v <- items$value[kept]
    if (!length(v)) {
        return(if (func %in% c("exists", "size")) 0 else NaN)
    }
    pos <- vapply(bases[kept], min, numeric(1))
    # last.pos is the start of the last unmasked stretch of its item
    last_stretch <- bases[kept][[length(v)]]
    last_pos <- max(last_stretch[!((last_stretch - 1) %in% last_stretch)])
    switch(func,
        avg = ,
        nearest = mean(v),
        sum = sum(v),
        weighted.sum = sum(v * lengths(bases)[kept]),
        min = min(v),
        max = max(v),
        stddev = if (length(v) > 1) sd(v) else NaN,
        lse = log(sum(exp(v))),
        exists = 1,
        size = length(v),
        first = v[1],
        last = v[length(v)],
        first.pos.abs = pos[1],
        first.pos.relative = pos[1] - start,
        last.pos.abs = last_pos,
        last.pos.relative = last_pos - start,
        min.pos.abs = pos[which.min(v)],
        min.pos.relative = pos[which.min(v)] - start,
        max.pos.abs = pos[which.max(v)],
        max.pos.relative = pos[which.max(v)] - start,
        quantile = unname(quantile(v, 0.3))
    )
}

# Random dense, sparse and array tracks, a random mask and random intervals. The values are multiples of 0.25 in a
# small range, so that they are exact as floats and a minimum or maximum often occurs more than once.
parts_random_db <- function(format, env = parent.frame()) {
    sizes <- c(chr1 = 6000, chr2 = 4000)
    db <- withr::local_tempdir(.local_envir = env)
    unlink(db, recursive = TRUE)
    fasta <- withr::local_tempfile(fileext = ".fa", .local_envir = env)
    writeLines(paste0(">", names(sizes), "\n", strrep("ACGT", sizes / 4)), fasta)
    suppressMessages(capture.output(gdb.create(groot = db, fasta = fasta, format = format)))
    gdb.init(db)

    dense <- do.call(rbind, lapply(names(sizes), function(chrom) {
        start <- seq(0, sizes[[chrom]] - 20, 20)
        data.frame(chrom = chrom, start = start, end = start + 20)
    }))
    dense$value <- sample(-20:20, nrow(dense), TRUE) / 4
    dense <- dense[runif(nrow(dense)) < 0.8, ]
    sparse <- do.call(rbind, lapply(names(sizes), function(chrom) {
        cuts <- sort(sample(seq_len(sizes[[chrom]] - 1), 400))
        data.frame(chrom = chrom, start = cuts[c(TRUE, FALSE)], end = cuts[c(FALSE, TRUE)])
    }))
    sparse$value <- sample(-20:20, nrow(sparse), TRUE) / 4

    gtrack.create_dense("dense", "", dense[, 1:3], dense$value, 20, NaN)
    gtrack.create_sparse("sparse", "", sparse[, 1:3], sparse$value)
    array_file <- withr::local_tempfile(.local_envir = env)
    write.table(sparse, array_file, sep = "\t", row.names = FALSE, quote = FALSE)
    gtrack.array.import("array", "", array_file)

    random_intervals <- function(n) {
        do.call(rbind, lapply(names(sizes), function(chrom) {
            cuts <- sort(sample(0:sizes[[chrom]], 2 * n))
            data.frame(chrom = chrom, start = cuts[c(TRUE, FALSE)], end = cuts[c(FALSE, TRUE)])
        }))
    }
    mask <- random_intervals(120)
    free <- lapply(sizes, function(size) rep(TRUE, size))
    for (i in seq_len(nrow(mask))) {
        free[[mask$chrom[i]]][(mask$start[i] + 1):mask$end[i]] <- FALSE
    }
    list(items = list(dense = dense, sparse = sparse, array = sparse), mask = mask, free = free, iv = random_intervals(25))
}

for (format in c("indexed", "per-chromosome")) {
    test_that(paste("a function of a filtered virtual track read alone merges the parts right:", format, "database"), {
        local_db_state()
        withr::local_seed(60427)
        r <- parts_random_db(format)
        for (track in names(r$items)) {
            if (track != "array") {
                expect_identical(gtrack.info(track)$format, format)
            }
            for (func in parts_functions) {
                expected <- vapply(seq_len(nrow(r$iv)), function(i) {
                    chrom <- r$iv$chrom[i]
                    items <- r$items[[track]]
                    parts_expected(func, items[items$chrom == chrom, ], r$free[[chrom]], r$iv$start[i], r$iv$end[i])
                }, numeric(1))
                # nearest without an unmasked value in the interval looks outside it (see test-gvtrack.filter.R)
                compared <- func != "nearest" | !is.nan(expected)
                gvtrack.create("vt", track, func, if (func == "quantile") 0.3, filter = r$mask)
                for (shared in c(FALSE, TRUE)) {
                    got <- withr::with_options(
                        list(gshared.track.backend = shared), gextract("vt", r$iv, iterator = r$iv)$vt
                    )
                    expect_equal(got[compared], expected[compared],
                        tolerance = 1e-6, info = paste(track, func, "shared:", shared)
                    )
                }
            }
        }
    })
}
