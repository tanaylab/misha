# Function sources of virtual tracks: gvtrack.create("x", function(intervals) ...).

# Re-roots into a database of its own (the examples database: chr1, chr2 and chrX); hands this
# process's overlay back to the next file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()
gdb.init_examples(tempfile("fn_vtrack_"))

fn_width <- function(intervals) intervals$end - intervals$start

fn_gc <- function(intervals) {
    s <- toupper(gseq.extract(intervals))
    nchar(gsub("[^GC]", "", s))
}

# chrom, start, ref, alt: every alternative base at every A/C/G/T base of [start, end)
fn_saturation <- function(chrom, start, end) {
    seq <- strsplit(toupper(gseq.extract(gintervals(chrom, start, end))), "")[[1]]
    pos <- start + seq_along(seq) - 1
    keep <- seq %in% c("A", "C", "G", "T")
    rows <- lapply(which(keep), function(i) {
        data.frame(chrom = chrom, start = pos[i], ref = seq[i], alt = setdiff(c("A", "C", "G", "T"), seq[i]), stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

# f(rows): the row's start; f(rows, variants = df): plus 1 where the substitution's alt is G.
# Keeps the variants tables it got in `got`.
fn_g_function <- function() {
    got <- list()
    f <- function(rows, variants = NULL) {
        out <- rows$start
        if (is.null(variants)) {
            return(out)
        }
        stopifnot(identical(colnames(variants), c("chrom", "start", "ref", "alt")))
        stopifnot(nrow(variants) == nrow(rows))
        stopifnot(all(as.character(variants$chrom) == as.character(rows$chrom)))
        got[[length(got) + 1]] <<- variants
        out + (variants$alt == "G")
    }
    list(f = f, got = function() do.call(rbind, got))
}

fn_pairs <- function(pos, alt) sort(paste(pos, alt))

test_that("gvtrack.create takes a function as the source", {
    withr::defer(gvtrack.clear())
    gvtrack.create("vt_f", fn_width)
    info <- gvtrack.info("vt_f")
    expect_identical(info$src, fn_width)
    expect_equal(info$func, "avg")
    gvtrack.create("vt_f", fn_width, func = "avg", sshift = -10, eshift = 10)
    gvtrack.create("vt_f", fn_width, func = "mean")
    expect_equal(gvtrack.info("vt_f")$func, "avg")
    expect_true("vt_f" %in% gvtrack.ls())
})

test_that("func other than avg, params and dim are refused with a function source", {
    withr::defer(gvtrack.clear())
    expect_error(gvtrack.create("vt_f", fn_width, func = "max"), "Virtual track vt_f: .*func must be 'avg', not 'max'")
    expect_error(gvtrack.create("vt_f", fn_width, func = "pwm"), "func must be 'avg'")
    expect_error(gvtrack.create("vt_f", fn_width, params = 0.5), "Virtual track vt_f: function avg does not accept any parameters")
    expect_error(gvtrack.create("vt_f", fn_width, func = "avg", params = list(a = 1)), "does not accept any parameters")
    expect_error(gvtrack.create("vt_f", fn_width, dim = 1), "Virtual track vt_f: dim cannot be used with a function source")
    expect_error(gvtrack.create("vt_f", fn_width, pssm = 1))
    expect_false("vt_f" %in% gvtrack.ls())
    gvtrack.create("vt_f", fn_width)
    expect_error(gvtrack.iterator("vt_f", dim = 1), "dim cannot be used with a function source")
})

test_that("the function gets the iterator intervals and gives one value per row", {
    withr::defer(gvtrack.clear())
    seen <- list()
    width <- function(intervals) {
        seen[[length(seen) + 1]] <<- intervals
        intervals$end - intervals$start
    }
    gvtrack.create("f", width)
    iv <- data.frame(chrom = c("chr1", "chr1", "chr2"), start = c(100, 5000, 0), end = c(400, 5003, 1000))
    df <- gextract("f", iv, iterator = iv)
    expect_equal(df$f, c(300, 3, 1000))
    expect_length(seen, 1)
    expect_identical(colnames(seen[[1]]), c("chrom", "start", "end"))
    expect_equal(as.character(seen[[1]]$chrom), iv$chrom)
    expect_equal(levels(seen[[1]]$chrom), levels(gintervals.all()$chrom))
    expect_equal(seen[[1]]$start, iv$start)
    expect_equal(seen[[1]]$end, iv$end)

    df <- gextract("f", gintervals(1, 10, 345), iterator = 100)
    expect_equal(df$f, c(90, 100, 100, 45))

    gvtrack.create("f", width, sshift = -10, eshift = 10)
    expect_equal(gextract("f", iv, iterator = iv)$f, c(320, 23, 1010))
})

test_that("the intervals are shifted, then cut to the chromosome", {
    withr::defer(gvtrack.clear())
    gvtrack.create("f", fn_width, sshift = -60, eshift = 60)
    expect_equal(gextract("f", gintervals(1, 0, 300), iterator = 100)$f, c(160, 220, 220))

    size <- gintervals.all()$end[1]
    gvtrack.create("st", function(d) d$start, sshift = -40, eshift = 30)
    gvtrack.create("en", function(d) d$end, sshift = -40, eshift = 30)
    df <- gextract("st", "en", gintervals(1, c(0, size - 100), c(700, size)), iterator = gintervals(1, c(0, size - 100), c(700, size)))
    expect_equal(df$st, c(0, size - 140))
    expect_equal(df$en, c(730, size))
})

test_that("an interval shifted out of its chromosome gets NaN and is not passed", {
    withr::defer(gvtrack.clear())
    seen <- list()
    f <- function(d) {
        seen[[length(seen) + 1]] <<- d
        d$start
    }
    gvtrack.create("f", f, sshift = -500, eshift = -500)
    iv <- gintervals(1, c(0, 100, 1000), c(100, 200, 1100))
    df <- gextract("f", iv, iterator = iv)
    expect_equal(df$f, c(NaN, NaN, 500))
    expect_equal(sum(vapply(seen, nrow, 1L)), 1)
    seen <- list()
    df <- gextract("f", gintervals(1, 0, 200), iterator = gintervals(1, 0, 200))
    expect_true(is.nan(df$f))
    expect_length(seen, 0)
})

test_that("overlapping and repeated iterator intervals each get their own row", {
    withr::defer(gvtrack.clear())
    gvtrack.create("f", function(d) (d$end - d$start) * 1.5, sshift = -20, eshift = 20)
    for (starts in list(c(1000, 5000, 9000), c(1000, 1050, 9000), c(1000, 1000, 1000))) {
        iv <- data.frame(chrom = "chr1", start = starts, end = starts + 300)
        a <- gextract("f", iv, iterator = iv)
        b <- gextract("f * 1", iv, iterator = iv, colnames = "f")
        expect_equal(a, b)
        expect_equal(a$f, rep(510, 3))
        expect_equal(a$intervalID, 1:3)
        for (i in seq_len(nrow(iv))) {
            one <- gextract("f", iv[i, ], iterator = iv[i, ])
            expect_equal(one$f, a$f[i])
        }
    }
})

test_that("each row the scan gives, cut to its scope interval, gets the function's value", {
    withr::defer(gvtrack.clear())
    f <- function(d) d$start %% 1000 + d$end - d$start
    gvtrack.create("f", f)
    for (ends in list(c(3000, 5000), c(5000, 9000))) {
        df <- gextract("f", data.frame(chrom = "chr1", start = c(1000, 3000), end = ends), iterator = 32)
        expect_equal(df$f, f(df))
    }
})

test_that("the function is called on the rows of the scan when scope intervals touch", {
    withr::defer(gvtrack.clear())
    gvtrack.create("ln", function(r) r$end - r$start)
    gvtrack.create("st", function(r) r$start)
    sc <- data.frame(chrom = "chr1", start = c(100, 105), end = c(105, 130))
    # gscreen, gsummary, gquantiles and gdist merge the scope: rows [100, 110), [110, 120), [120, 130)
    expect_equal(gscreen("ln == 10", sc, iterator = 10), gintervals(1, 100, 130))
    expect_null(gscreen("st > 102 & st < 103", sc, iterator = 10))
    s <- gsummary("ln", sc, iterator = 10)
    expect_equal(unname(s[c("Total intervals", "Min", "Sum")]), c(3, 10, 30))
    expect_equal(unname(gquantiles("ln", 0, sc, iterator = 10)), 10)
    expect_equal(as.vector(gdist("ln", c(0, 7, 12), sc, iterator = 10)), c(0, 3))
    # gextract does not: [100, 105), [105, 110), [110, 120), [120, 130)
    expect_equal(gextract("ln", sc, iterator = 10)$ln, c(5, 5, 10, 10))
})

test_that("a function source in gscreen, gsummary, gquantiles and gdist equals the same values as a track", {
    withr::defer(gvtrack.clear())
    withr::defer(if (gtrack.exists("fn_gc_track")) gtrack.rm("fn_gc_track", force = TRUE))
    gvtrack.create("gc", fn_gc)
    scope <- gintervals(c(1, 2), c(1024, 0), c(59968, 4992)) # on the grid of the track
    gtrack.create("fn_gc_track", "gc counts", "gc", iterator = 32)
    expect_equal(gextract("gc", scope, iterator = 32)$gc, gextract("fn_gc_track", scope, iterator = 32)$fn_gc_track)
    expect_equal(gscreen("gc > 18", scope, iterator = 32), gscreen("fn_gc_track > 18", scope, iterator = 32))
    expect_equal(gsummary("gc", scope, iterator = 32), gsummary("fn_gc_track", scope, iterator = 32))
    expect_equal(
        gquantiles("gc", c(0.1, 0.5, 0.9), scope, iterator = 32),
        gquantiles("fn_gc_track", c(0.1, 0.5, 0.9), scope, iterator = 32)
    )
    breaks <- c(0, 8, 16, 24, 32)
    expect_equal(
        as.vector(gdist("gc", breaks, scope, iterator = 32)),
        as.vector(gdist("fn_gc_track", breaks, scope, iterator = 32))
    )
    expect_equal(
        gintervals.summary("gc", scope, iterator = 32)[, -(1:3)],
        gintervals.summary("fn_gc_track", scope, iterator = 32)[, -(1:3)]
    )
    expect_equal(
        gbins.summary("fn_gc_track", c(0, 16, 32), expr = "gc", intervals = scope, iterator = 32),
        gbins.summary("fn_gc_track", c(0, 16, 32), expr = "fn_gc_track", intervals = scope, iterator = 32)
    )
})

test_that("gtrack.create and gtrack.smooth write the values of a function source", {
    withr::defer(gvtrack.clear())
    withr::defer(for (t in c("fn_whole", "fn_smooth", "fn_smooth_ref")) if (gtrack.exists(t)) gtrack.rm(t, force = TRUE))
    gvtrack.create("gc", fn_gc)
    gtrack.create("fn_whole", "", "gc", iterator = 1000)
    all <- gintervals.all()
    bins <- gextract("fn_whole", all)
    expect_equal(bins$fn_whole, fn_gc(bins))

    gtrack.smooth("fn_smooth", "", "gc", winsize = 3000, iterator = 1000)
    gtrack.smooth("fn_smooth_ref", "", "fn_whole", winsize = 3000, iterator = 1000)
    expect_equal(gextract("fn_smooth", all)$fn_smooth, gextract("fn_smooth_ref", all)$fn_smooth_ref)
})

test_that("a function source mixes with tracks and other virtual tracks in an expression", {
    withr::defer(gvtrack.clear())
    gvtrack.create("ln", fn_width, sshift = -5, eshift = 5)
    gvtrack.create("avg", "dense_track", "avg")
    scope <- gintervals(1, 0, 5000)
    a <- gextract("ln + avg", "ln * 2", "dense_track", scope, iterator = 100, colnames = c("x", "y", "t"))
    b <- gextract("avg", scope, iterator = 100)
    expect_equal(a$x, c(105, rep(110, 49)) + b$avg)
    expect_equal(a$y, c(210, rep(220, 49)))
    expect_equal(a$t, b$avg)
})

test_that("the value is one float per interval, as an in-memory value source", {
    withr::defer(gvtrack.clear())
    iv <- data.frame(chrom = c("chr1", "chr1", "chr2"), start = c(100, 5000, 0), end = c(400, 5003, 1000))
    values <- c(3.5, -1.0, 0.1)
    gvtrack.create("ref", cbind(iv, v = values))
    want <- gextract("ref", iv, iterator = iv)$ref
    forms <- list(
        vector = function(d) values[seq_len(nrow(d))],
        integer = function(d) c(7L, -1L, NA)[seq_len(nrow(d))],
        logical = function(d) c(TRUE, FALSE, NA)[seq_len(nrow(d))],
        matrix = function(d) matrix(values[seq_len(nrow(d))], ncol = 1),
        frame = function(d) data.frame(x = values[seq_len(nrow(d))])
    )
    for (name in c("vector", "matrix", "frame")) {
        gvtrack.create(name, forms[[name]])
        expect_identical(gextract(name, iv, iterator = iv)[[name]], want)
    }
    gvtrack.create("int", forms$integer)
    expect_equal(gextract("int", iv, iterator = iv)$int, c(7, -1, NaN))
    gvtrack.create("lgl", forms$logical)
    expect_equal(gextract("lgl", iv, iterator = iv)$lgl, c(1, 0, NaN))
    gvtrack.create("nas", function(d) c(NA, NaN, Inf))
    expect_equal(gextract("nas", iv, iterator = iv)$nas, c(NaN, NaN, Inf))
})

test_that("a wrong length or a value that is not a number is an error naming the virtual track", {
    withr::defer(gvtrack.clear())
    iv <- data.frame(chrom = c("chr1", "chr1", "chr2"), start = c(100, 5000, 0), end = c(400, 5003, 1000))
    bad <- list(
        two = function(d) data.frame(x = seq_len(nrow(d)), y = 1),
        short = function(d) 1,
        long = function(d) rep(1, nrow(d) + 1),
        text = function(d) rep("a", nrow(d)),
        fct = function(d) factor(rep("a", nrow(d))),
        null = function(d) NULL,
        lst = function(d) as.list(seq_len(nrow(d))),
        wide = function(d) matrix(1, nrow = nrow(d), ncol = 2)
    )
    for (name in names(bad)) {
        gvtrack.create(name, bad[[name]])
        expect_error(gextract(name, iv, iterator = iv), sprintf("Virtual track %s: the function returned .* for 3 intervals; expected one", name))
    }
    expect_error(gextract("short", iv, iterator = iv), "returned 1 values for 3 intervals; expected one value per interval")
    expect_error(gsummary("text", iv, iterator = iv), "Virtual track text: the function returned a value of class character")
    # an error of the function itself is reported, and the session goes on
    gvtrack.create("boom", function(d) stop("the function failed here"))
    expect_error(gextract("boom", iv, iterator = iv), "the function failed here")
    gvtrack.create("ok", fn_width)
    expect_equal(gextract("ok", iv, iterator = iv)$ok, c(300, 3, 1000))
})

test_that("a function source needs a 1D iterator", {
    withr::defer(gvtrack.clear())
    gvtrack.create("f", fn_width)
    expect_error(
        gextract("f", gintervals.2d(1, 0, 1000, 1, 0, 1000), iterator = "rects_track"),
        "Virtual track f: a function source needs a 1D scope and iterator"
    )
    expect_error(gextract("f", gintervals(1, 0, 1000)), "iterator")
})

test_that("a filter leaves no value on an interval it covers whole", {
    withr::defer(gvtrack.clear())
    f <- function(rows) rows$start %/% 10
    gvtrack.create("f", f)
    # [100, 110) covered whole, [110, 120) in part, [120, 130) not
    gvtrack.filter("f", data.frame(chrom = "chr1", start = c(100, 115), end = c(110, 117)))
    expect_equal(gextract("f", gintervals(1, 100, 130), iterator = 10)$f, c(NaN, 11, 12))

    for (name in c("ro", "shared")) {
        gvtrack.create(name, function(rows) rep(7, nrow(rows)), sshift = -1, eshift = 1)
        gvtrack.filter(name, data.frame(chrom = "chr1", start = 90, end = 150))
        got <- gextract(name, gintervals(1, 100, 160), iterator = 10)[[name]]
        expect_equal(got, c(rep(NaN, 4), 7, 7))
    }
})

test_that("the function runs in the forked processes of multitasking with the same result", {
    withr::defer(gvtrack.clear())
    withr::local_options(list(gmultitasking = TRUE, gmin.scope4process = 1000, gmax.processes = 4, gmax.processes2core = 4))
    gvtrack.create("pid", function(iv) rep(Sys.getpid() %% 4096, nrow(iv)))
    gvtrack.create("gc", fn_gc, sshift = -3, eshift = 3)
    # a function that calls misha itself, in the forked process too
    gvtrack.create("nested", function(iv) gextract("dense_track", iv, iterator = iv, colnames = "v")$v)
    gvtrack.create("avg", "dense_track", "avg")
    scope <- gintervals.all()
    it <- 5

    multi <- gextract("pid", "gc", "nested", "avg", scope, iterator = it)
    expect_gt(length(unique(multi$pid)), 1)
    expect_false((Sys.getpid() %% 4096) %in% multi$pid)
    expect_equal(multi$nested, multi$avg)
    multi_summary <- gsummary("gc", scope, iterator = it)
    multi_quantiles <- gquantiles("gc", c(0.1, 0.5, 0.9), scope, iterator = it)
    multi_screen <- gscreen("gc > 5", scope, iterator = it)
    multi_dist <- gdist("gc", c(-1, 2, 4, 20), scope, iterator = it)

    options(gmultitasking = FALSE)
    single <- gextract("pid", "gc", "nested", "avg", scope, iterator = it)
    expect_equal(unique(single$pid), Sys.getpid() %% 4096)
    expect_equal(multi[, colnames(multi) != "pid"], single[, colnames(single) != "pid"])
    expect_equal(multi_summary, gsummary("gc", scope, iterator = it))
    expect_equal(multi_quantiles, gquantiles("gc", c(0.1, 0.5, 0.9), scope, iterator = it))
    expect_equal(multi_screen, gscreen("gc > 5", scope, iterator = it))
    expect_equal(multi_dist, gdist("gc", c(-1, 2, 4, 20), scope, iterator = it))

    # an error in a forked process is reported, and the session goes on
    options(gmultitasking = TRUE)
    gvtrack.create("boom", function(d) if (any(d$start > 1000)) stop("the function failed here") else d$start)
    expect_error(gextract("boom", scope, iterator = it), "the function failed here")
    expect_equal(nrow(gextract("gc", scope, iterator = it)), nrow(single))
})

test_that("a function source works with a small evaluation buffer", {
    withr::defer(gvtrack.clear())
    gvtrack.create("f", function(d) d$start + nrow(d) * 0)
    scope <- gintervals(c(1, 2), 0, 2050)
    want <- gextract("f", scope, iterator = 100)
    calls <- 0
    gvtrack.create("f", function(d) {
        calls <<- calls + 1
        d$start
    })
    for (size in c(1, 7, 1000)) {
        withr::with_options(list(gbuf.size = size, gmultitasking = FALSE), {
            calls <- 0
            expect_equal(gextract("f", scope, iterator = 100), want)
            expect_equal(calls, ceiling(nrow(want) / size))
        })
    }
})

# ---------------------------------------------------------------------------- gextract.variants

test_that("gextract.variants gives a function source the substitutions of each row", {
    withr::defer(gvtrack.clear())
    g <- fn_g_function()
    gvtrack.create("f", g$f, sshift = -2, eshift = 1)
    iv <- gintervals(1, 10000, 10010)
    res <- gextract.variants("f", iv, iterator = 5)
    # saturation: the bases of each row after the shifts, [start - 2, end + 1)
    for (s in unique(res$start)) {
        grp <- res[res$start == s, ]
        want <- fn_saturation("chr1", s - 2, s + 5 + 1)
        expect_equal(grp$pos, want$start)
        expect_equal(grp$alt, want$alt)
        expect_equal(grp$ref, want$ref)
    }
    expect_equal(res$f.ref, res$start - 2)
    expect_equal(res$f.alt - res$f.ref, as.numeric(res$alt == "G"))
    got <- g$got()
    expect_equal(fn_pairs(got$start, got$alt), fn_pairs(res$pos, res$alt))
    expect_equal(got$ref, toupper(gseq.extract(data.frame(chrom = got$chrom, start = got$start, end = got$start + 1))))

    # a variants table: only the substitutions inside a row after the shifts pair with it
    v <- fn_saturation("chr1", 9990, 10020)
    v <- v[seq(1, nrow(v), by = 5), ]
    res <- gextract.variants("f", iv, variants = v, iterator = 5)
    expect_gt(nrow(res), 0)
    expect_true(all(res$pos >= res$start - 2 & res$pos < res$end + 1))
    inside <- v[v$start >= 9998 & v$start < 10011, ]
    want <- do.call(rbind, lapply(c(10000, 10005), function(s) inside[inside$start >= s - 2 & inside$start < s + 6, ]))
    expect_equal(fn_pairs(res$pos, res$alt), fn_pairs(want$start, want$alt))
    expect_equal(res$f.alt - res$f.ref, as.numeric(res$alt == "G"))
})

test_that("gextract.variants refuses a function source without a variants parameter", {
    withr::defer(gvtrack.clear())
    iv <- gintervals(1, 10000, 10010)
    funcs <- list(
        plain = function(d) numeric(nrow(d)),
        dots = function(d, ...) numeric(nrow(d)),
        nodefault = function(d, variants) numeric(nrow(d))
    )
    for (name in names(funcs)) {
        gvtrack.create(name, funcs[[name]])
        expect_error(
            gextract.variants(name, iv, iterator = 5),
            sprintf("Virtual track %s: a function source in gextract.variants needs a parameter named variants with a default", name)
        )
    }
    v <- fn_saturation("chr1", 10000, 10010)
    expect_error(gextract.variants("plain", iv, variants = v, iterator = 5), "function source.*parameter named variants")
})

test_that("a function source does not add to the reach of the sequence virtual tracks", {
    withr::defer(gvtrack.clear())
    g <- fn_g_function()
    gvtrack.create("km", NULL, "kmer.count", kmer = "CG", strand = 1, sshift = -1, eshift = 2)
    gvtrack.create("f", g$f, sshift = -5, eshift = 5)
    expect_equal(as.vector(misha:::.gvariants_reach("f")), c(-5, 5))
    expect_equal(attr(misha:::.gvariants_reach("f + km"), "function.vtracks"), "f")
    expect_equal(nrow(misha:::.gvariants_reach("f + km")), 1)
    iv <- gintervals(1, 10020, 10024)
    seq_only <- gextract.variants("km", iv, iterator = iv)
    res <- gextract.variants("km + f", iv, iterator = iv)
    # the sequence virtual track's reach decides the pairs; the function's wider shifts do not widen them
    expect_equal(res$pos, seq_only$pos)
    expect_equal(res$alt, seq_only$alt)
    expect_equal(res[["km + f.ref"]], seq_only$km.ref + 10015)
    expect_equal(res[["km + f.alt"]] - seq_only$km.alt - 10015, as.numeric(res$alt == "G"))
    got <- g$got()
    expect_equal(fn_pairs(got$start, got$alt), fn_pairs(res$pos, res$alt))
})

test_that("gextract.variants applies the filter of a function source", {
    withr::defer(gvtrack.clear())
    f <- function(rows, variants = NULL) rows$start %/% 10
    gvtrack.create("f", f)
    gvtrack.filter("f", data.frame(chrom = "chr1", start = c(100, 115), end = c(110, 117)))
    res <- gextract.variants("f", gintervals(1, 100, 130), iterator = 10)
    first <- res[!duplicated(res$start), ]
    expect_equal(first$start, c(100, 110, 120))
    expect_equal(first$f.ref, c(NaN, 11, 12))
    expect_equal(first$f.alt, c(NaN, 11, 12))
})

test_that("gextract.variants with score.thresh keeps the substitutions that cross it", {
    withr::defer(gvtrack.clear())
    g <- fn_g_function()
    gvtrack.create("f", g$f)
    iv <- gintervals(1, 10000, 10005)
    all <- gextract.variants("f", iv, iterator = 5)
    res <- gextract.variants("f", iv, iterator = 5, score.thresh = 10000.5)
    expect_equal(res$pos, all$pos[all$alt == "G"])
    expect_true(all(res$alt == "G"))
})

test_that("an error of a query inside a function source can be handled there, in a forked process too", {
    withr::defer(gvtrack.clear())
    withr::local_options(list(gmultitasking = TRUE, gmin.scope4process = 0, gmax.processes = 4, gmax.processes2core = 4))
    gvtrack.create("pid", function(iv) rep(Sys.getpid() %% 4096, nrow(iv)))
    gvtrack.create("safe", function(iv) {
        tryCatch(gextract("stop('inner')", iv, iterator = iv, colnames = "v")$v, error = function(e) rep(-1, nrow(iv)))
    })
    gvtrack.create("unsafe", function(iv) gextract("stop('inner')", iv, iterator = iv, colnames = "v")$v)
    # rows on two chromosomes, which a forked scan gives to two processes
    lib <- data.frame(chrom = rep(c("chr1", "chr2"), each = 20), start = rep(seq(1000, 20000, by = 1000), 2))
    lib$end <- lib$start + 200
    multi <- gextract("pid", "safe", intervals = lib, iterator = lib)
    expect_gt(length(unique(multi$pid)), 1)
    expect_false((Sys.getpid() %% 4096) %in% multi$pid)
    expect_true(all(multi$safe == -1))
    expect_error(gextract("pid", "unsafe", intervals = lib, iterator = lib), "inner")
    options(gmultitasking = FALSE)
    single <- gextract("pid", "safe", intervals = lib, iterator = lib)
    expect_equal(unique(single$pid), Sys.getpid() %% 4096)
    expect_equal(multi$safe, single$safe)
    expect_error(gextract("pid", "unsafe", intervals = lib, iterator = lib), "inner")
})
