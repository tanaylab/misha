# gsynth.train and gsynth.sample in chunks of whole rows (max_chunk_size, allow_parallel,
# num_cores)

# Re-roots into a database of its own; hand this process's overlay back to the next
# file in the parallel worker (helper-test_db.R).
restore_groot_on_exit()

quiet <- function(x) suppressWarnings(suppressMessages(x))

# 300 intervals not aligned to the iterator, with overlaps and touching ones
many_intervals <- function() {
    iv <- gintervals(
        c(rep(1, 200), rep(2, 100)),
        c(seq(0, 398000, 2000), seq(0, 297000, 3000)),
        c(seq(1500, 399500, 2000), seq(2900, 299900, 3000))
    )
    rbind(iv, gintervals(c(1, 1, "X"), c(1000, 9000, 0), c(4000, 9500, 150000)))
}

local_chunk_vtracks <- function(env = parent.frame()) {
    gvtrack.create("chunk_vt_d", "dense_track", "avg")
    gvtrack.create("chunk_vt_g", NULL, "kmer.frac", kmer = "G")
    withr::defer(
        {
            gvtrack.rm("chunk_vt_d")
            gvtrack.rm("chunk_vt_g")
        },
        envir = env
    )
}

dim_d <- list(expr = "chunk_vt_d", breaks = c(0, 0.1, 0.2, 0.4, 1))
dim_g <- list(expr = "chunk_vt_g", breaks = c(0, 0.2, 0.25, 0.3, 1), bin_merge = list(list(from = 0.3, to = c(0.25, 0.3))))

test_that("rows are cut into chunks of consecutive whole rows", {
    expect_identical(.gsynth_chunk_rows(c(10, 20, 30), 100), list(1:3))
    expect_identical(.gsynth_chunk_rows(c(10, 20, 30, 40, 5), 50), list(1:2, 3L, 4:5))
    # a row of more than the bound is a chunk of its own
    expect_identical(.gsynth_chunk_rows(c(10, 200, 10), 50), list(1L, 2L, 3L))
    # a row counts the iterator bins it spans times the bin size
    iv <- data.frame(chrom = "chr1", start = c(150, 0, 100), end = c(250, 100, 100))
    expect_equal(.gsynth_row_bases(iv, 100), c(200, 100, 0))
    expect_equal(.gsynth_row_bases(iv), c(100, 100, 0))
})

test_that("the default chunk size is gmax.data.size times the bin size", {
    withr::local_options(list(gmax.data.size = 1234))
    expect_equal(.gsynth_max_chunk_bases(NULL, 200), 1234 * 200)
    expect_equal(.gsynth_max_chunk_bases(NULL, NULL), Inf)
    expect_equal(.gsynth_max_chunk_bases(500, 200), 500)
    expect_error(.gsynth_max_chunk_bases(0, 200), "max_chunk_size")
})

test_that("gsynth.train in chunks gives the model of one chunk", {
    gdb.init_examples()
    local_chunk_vtracks()
    args <- list(dim_d, dim_g,
        intervals = many_intervals(), iterator = 100, k = 3, min_obs = 2000,
        mask = gintervals(c(1, "X"), c(5000, 100), c(20000, 150000))
    )
    ref <- quiet(do.call(gsynth.train, args))
    expect_gt(length(ref$sparse_bins), 0)
    for (max_chunk_size in c(1, 5000, 60000)) {
        for (run in list(list(FALSE, NULL), list(TRUE, 1), list(TRUE, 3))) {
            model <- quiet(do.call(gsynth.train, c(args, list(
                allow_parallel = run[[1]], num_cores = run[[2]], max_chunk_size = max_chunk_size
            ))))
            expect_identical(model, ref)
        }
    }
})

test_that("gsynth.train in chunks computes the prior and CDF of one chunk", {
    gdb.init_examples()
    local_chunk_vtracks()
    set.seed(60427)
    explicit <- matrix(runif(64), 16, 4) * rep(c(1, 1, 0, 1), each = 16)
    for (p in list(list("marginal", 1), list("global", 0.5), list("uniform", 0), list(explicit, 2))) {
        args <- list(dim_d, dim_g, intervals = many_intervals(), iterator = 100, k = 2, prior = p[[1]], pseudocount = p[[2]])
        ref <- quiet(do.call(gsynth.train, args))
        model <- quiet(do.call(gsynth.train, c(args, list(max_chunk_size = 20000, num_cores = 3))))
        expect_identical(model, ref)
        if (p[[2]] == 0) {
            expect_true(any(vapply(model$model_data$cdf, anyNA, logical(1))))
        }
    }
})

test_that("gsynth.train and gsynth.sample work on more bins than gmax.data.size", {
    gdb.init_examples()
    spec <- list(expr = "dense_track", breaks = c(0, 0.1, 0.2, 1))
    ref <- quiet(gsynth.train(spec, intervals = gintervals.all(), iterator = 200))
    ref_seqs <- quiet(gsynth.sample(ref,
        intervals = gintervals.all(), seed = 60427, output_format = "vector",
        max_chunk_size = 1000 * 200
    ))

    withr::local_options(list(gmax.data.size = 1000))
    # rows of more than gmax.data.size bins: extracted in parts
    expect_gt(500000 / 200, 1000)
    for (allow_parallel in c(FALSE, TRUE)) {
        model <- quiet(gsynth.train(spec, intervals = gintervals.all(), iterator = 200, allow_parallel = allow_parallel, num_cores = 2))
        expect_identical(model, ref)
        seqs <- quiet(gsynth.sample(model,
            intervals = gintervals.all(), seed = 60427, output_format = "vector",
            allow_parallel = allow_parallel, num_cores = 2
        ))
        expect_identical(seqs, ref_seqs)
    }
    expect_equal(nchar(ref_seqs), c(500000, 300000, 200000))

    # an unstratified model too
    ref0 <- withr::with_options(list(gmax.data.size = 1e9), quiet(gsynth.train(intervals = gintervals.all(), iterator = 200, k = 2)))
    expect_identical(quiet(gsynth.train(intervals = gintervals.all(), iterator = 200, k = 2)), ref0)
})

test_that("gsynth.sample in chunks does not depend on the workers", {
    gdb.init_examples()
    local_chunk_vtracks()
    model <- quiet(gsynth.train(dim_d, intervals = many_intervals(), iterator = 100, k = 3))
    runs <- list(list(FALSE, NULL), list(TRUE, 1), list(TRUE, 2), list(TRUE, 5))
    sample_run <- function(run, seed) {
        quiet(gsynth.sample(model,
            intervals = many_intervals(), output_format = "vector", seed = seed,
            max_chunk_size = 30000, n_samples = 2, mask_copy = gintervals(1, 100, 20000),
            allow_parallel = run[[1]], num_cores = run[[2]]
        ))
    }
    seeded <- lapply(runs, sample_run, seed = 60427)
    for (s in seeded[-1]) expect_identical(s, seeded[[1]])
    unseeded <- lapply(runs, function(run) {
        set.seed(9)
        sample_run(run, NULL)
    })
    for (s in unseeded[-1]) expect_identical(s, unseeded[[1]])
    expect_false(identical(unseeded[[1]], seeded[[1]]))
    expect_length(seeded[[1]], 2 * nrow(many_intervals()))
})

test_that("each chunk of gsynth.sample draws from its own seed, drawn from seed", {
    gdb.init_examples()
    local_chunk_vtracks()
    model <- quiet(gsynth.train(dim_d, intervals = many_intervals(), iterator = 100, k = 3))
    iv <- many_intervals()
    chrom_order <- match(as.character(iv$chrom), as.character(gintervals.all()$chrom))
    row_order <- order(chrom_order, iv$start, method = "radix")
    ordered <- iv[row_order, ]
    chunks <- .gsynth_chunk_rows(.gsynth_row_bases(ordered, 100), 30000)
    expect_gt(length(chunks), 5)

    seqs <- quiet(gsynth.sample(model, intervals = iv, seed = 5, output_format = "vector", max_chunk_size = 30000, num_cores = 3))
    set.seed(5)
    chunk_seeds <- sample.int(.Machine$integer.max, length(chunks))
    alone <- unlist(lapply(seq_along(chunks), function(i) {
        quiet(gsynth.sample(model, intervals = ordered[chunks[[i]], ], seed = chunk_seeds[i], output_format = "vector"))
    }))
    # drawn in genome order, returned in the order of the rows
    expect_identical(seqs[row_order], alone)
    # one chunk draws from seed as is
    expect_false(identical(alone, quiet(gsynth.sample(model, intervals = ordered, seed = 5, output_format = "vector"))))
})

test_that("gsynth.sample in chunks writes FASTA and misha files", {
    gdb.init_examples()
    local_chunk_vtracks()
    model <- quiet(gsynth.train(dim_d, intervals = many_intervals(), iterator = 100, k = 3))
    iv <- gintervals(c(1, 1, 2, "X"), c(0, 60000, 0, 0), c(50000, 120000, 70000, 30000))
    args <- list(model, intervals = iv, seed = 60427, max_chunk_size = 60000, n_samples = 2)
    seqs <- quiet(do.call(gsynth.sample, c(args, output_format = "vector")))

    fa <- tempfile(fileext = ".fa")
    seqf <- tempfile(fileext = ".seq")
    withr::defer(unlink(c(fa, paste0(fa, ".fai"), seqf)))
    before <- list.files(tempdir(), pattern = "^gsynth_chunk")
    for (allow_parallel in c(FALSE, TRUE)) {
        quiet(do.call(gsynth.sample, c(args, output_path = fa, output_format = "fasta", allow_parallel = allow_parallel)))
        lines <- readLines(fa)
        headers <- grep("^>", lines)
        expect_length(headers, length(seqs))
        got <- vapply(seq_along(headers), function(i) {
            last <- if (i < length(headers)) headers[i + 1] - 1 else length(lines)
            paste(lines[(headers[i] + 1):last], collapse = "")
        }, character(1))
        expect_identical(got, seqs)
        fai <- read.table(paste0(fa, ".fai"), sep = "\t")
        expect_equal(fai$V2, nchar(seqs))
        con <- file(fa, "rb")
        starts <- vapply(fai$V3, function(off) {
            seek(con, off)
            rawToChar(readBin(con, "raw", 10))
        }, character(1))
        close(con)
        expect_identical(starts, substr(seqs, 1, 10))

        quiet(do.call(gsynth.sample, c(args, output_path = seqf, output_format = "misha", allow_parallel = allow_parallel)))
        expect_identical(rawToChar(readBin(seqf, "raw", file.size(seqf))), paste(seqs, collapse = ""))
    }
    # the chunk files are removed
    expect_identical(list.files(tempdir(), pattern = "^gsynth_chunk"), before)
})

test_that("an unstratified model is sampled in one chunk unless max_chunk_size is given", {
    gdb.init_examples()
    model <- quiet(gsynth.train(intervals = gintervals.all(), iterator = 1000, k = 2))
    withr::local_options(list(gmax.data.size = 10))
    one <- quiet(gsynth.sample(model, intervals = gintervals.all(), seed = 60427, output_format = "vector"))
    expect_identical(
        withr::with_options(list(gmax.data.size = 1e9), quiet(gsynth.sample(model, intervals = gintervals.all(), seed = 60427, output_format = "vector"))),
        one
    )
    chunked <- quiet(gsynth.sample(model, intervals = gintervals.all(), seed = 60427, output_format = "vector", max_chunk_size = 1))
    expect_equal(nchar(chunked), nchar(one))
    expect_false(identical(chunked, one))
})

test_that("a chunk of many short rows with more bins than gmax.data.size is extracted in parts", {
    gdb.init_examples()
    spec <- list(expr = "dense_track", breaks = c(0, 0.1, 0.2, 1))
    starts <- seq(0, 399000, by = 1000)
    short <- gintervals(1, starts, starts + 600)
    ref <- quiet(gsynth.train(spec, intervals = short, iterator = 200))
    withr::local_options(list(gmax.data.size = 500))
    # one chunk (max_chunk_size above gmax.data.size bins) of rows shorter than a part
    expect_identical(quiet(gsynth.train(spec, intervals = short, iterator = 200, max_chunk_size = 1e9)), ref)
})

test_that("a chunk without iterator intervals adds nothing to gsynth.train", {
    gdb.init_examples()
    # chr1:6400-9900 has no sparse_track rows
    sc <- rbind(gintervals(1, 0, 1000), gintervals(1, 6400, 9900), gintervals(2, 0, 3000))
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    ref <- quiet(gsynth.train(d, intervals = sc, iterator = "sparse_track", k = 2))
    for (run in list(list(FALSE, NULL), list(TRUE, 3))) {
        model <- quiet(gsynth.train(d,
            intervals = sc, iterator = "sparse_track", k = 2, max_chunk_size = 2000,
            allow_parallel = run[[1]], num_cores = run[[2]]
        ))
        expect_identical(model, ref)
    }
    # a scope without iterator intervals at all is an error, in one chunk or in several
    empty <- gintervals(1, c(4800, 6400), c(6350, 9900))
    expect_error(quiet(gsynth.train(d, intervals = empty, iterator = "sparse_track", k = 2)), "No track data extracted")
    for (allow_parallel in c(FALSE, TRUE)) {
        expect_error(
            quiet(gsynth.train(d, intervals = empty, iterator = "sparse_track", k = 2, max_chunk_size = 2000, allow_parallel = allow_parallel, num_cores = 2)),
            "No track data extracted"
        )
    }
})

test_that("a chunk without iterator intervals is sampled as a row without bins", {
    gdb.init_examples()
    sc <- rbind(gintervals(1, 0, 1000), gintervals(1, 6400, 9900), gintervals(2, 0, 3000))
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = "sparse_track", k = 2))
    chunks <- .gsynth_chunk_rows(.gsynth_row_bases(sc), 2000)
    expect_length(chunks, 3)
    set.seed(60427)
    chunk_seeds <- sample.int(.Machine$integer.max, length(chunks))
    # in a call of one chunk, the row without bins comes first: its draws start from the seed
    alone <- quiet(gsynth.sample(model, output_format = "vector", intervals = sc[2:3, ], seed = chunk_seeds[2]))
    for (run in list(list(FALSE, NULL), list(TRUE, 3))) {
        seqs <- quiet(gsynth.sample(model,
            output_format = "vector", intervals = sc, seed = 60427, max_chunk_size = 2000,
            allow_parallel = run[[1]], num_cores = run[[2]]
        ))
        expect_equal(nchar(seqs), c(1000, 3500, 3000))
        expect_identical(seqs[2], alone[1])
    }
    empty <- gintervals(1, c(4800, 6400), c(6350, 9900))
    expect_error(quiet(gsynth.sample(model, output_format = "vector", intervals = empty, seed = 60427)), "No track data extracted")
    for (allow_parallel in c(FALSE, TRUE)) {
        expect_error(
            quiet(gsynth.sample(model, output_format = "vector", intervals = empty, seed = 60427, max_chunk_size = 2000, allow_parallel = allow_parallel, num_cores = 2)),
            "No track data extracted"
        )
    }
})

test_that("the chunk number of a failed gsynth.train chunk is reported", {
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 1, 2), c(0, 2000, 4000, 0), c(1000, 3000, 5000, 1000))
    local_mocked_bindings(.gsynth_extract_bins = function(exprs, intervals, ...) {
        if (any(as.character(intervals$chrom) == "chr2")) stop("forced failure", call. = FALSE)
        list(flat = integer(0), chromid = integer(0), start = integer(0), end = integer(0), ivid = integer(0))
    })
    for (allow_parallel in c(FALSE, TRUE)) {
        expect_error(
            quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2, max_chunk_size = 1000, allow_parallel = allow_parallel, num_cores = 2)),
            "chunk 4: forced failure"
        )
    }
})

test_that("gsynth.sample removes the chunk files when a chunk fails", {
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 2), c(0, 20000, 0), c(10000, 30000, 10000))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    real <- .gsynth_extract_bins
    local_mocked_bindings(.gsynth_extract_bins = function(exprs, intervals, ...) {
        if (any(as.character(intervals$chrom) == "chr2")) stop("forced failure", call. = FALSE)
        real(exprs, intervals, ...)
    })
    fa <- tempfile(fileext = ".fa")
    withr::defer(unlink(c(fa, paste0(fa, ".fai"))))
    before <- list.files(tempdir(), pattern = "^gsynth_chunk")
    for (allow_parallel in c(FALSE, TRUE)) {
        expect_error(quiet(gsynth.sample(model,
            intervals = sc, output_path = fa, output_format = "fasta", seed = 60427,
            max_chunk_size = 10000, allow_parallel = allow_parallel, num_cores = 3
        )), "forced failure")
        expect_identical(list.files(tempdir(), pattern = "^gsynth_chunk"), before)
    }
})

test_that("the random state after gsynth.sample in chunks does not depend on the workers", {
    gdb.init_examples()
    old_kind <- RNGkind()[1]
    withr::defer(RNGkind(old_kind))
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    model <- quiet(gsynth.train(d, k = 2))
    iv <- gintervals(c(1, 1, 2), c(0, 10000, 0), c(5000, 15000, 5000))
    n_chunks <- length(.gsynth_chunk_rows(.gsynth_row_bases(iv, model$iterator), 6000))
    expect_equal(n_chunks, 3)
    runs <- list(list(FALSE, NULL), list(TRUE, 1), list(TRUE, 2), list(TRUE, 3))
    for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
        RNGkind(kind)
        for (seed in list(60427, NULL)) {
            after <- lapply(runs, function(run) {
                set.seed(1)
                quiet(gsynth.sample(model,
                    output_format = "vector", intervals = iv, seed = seed, max_chunk_size = 6000,
                    allow_parallel = run[[1]], num_cores = run[[2]]
                ))
                .Random.seed
            })
            # the state right after the chunk seeds are drawn
            set.seed(1)
            if (!is.null(seed)) {
                set.seed(seed)
            }
            sample.int(.Machine$integer.max, n_chunks)
            for (a in after) expect_identical(a, .Random.seed)
        }
    }
})

test_that("gsynth.train in chunks leaves the random state as it was", {
    gdb.init_examples()
    old_kind <- RNGkind()[1]
    withr::defer(RNGkind(old_kind))
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    iv <- gintervals(c(1, 1, 2), c(0, 10000, 0), c(5000, 15000, 5000))
    for (kind in c("Mersenne-Twister", "L'Ecuyer-CMRG")) {
        RNGkind(kind)
        for (run in list(list(FALSE, NULL), list(TRUE, 3))) {
            set.seed(1)
            before <- .Random.seed
            quiet(gsynth.train(d, intervals = iv, k = 2, max_chunk_size = 6000, allow_parallel = run[[1]], num_cores = run[[2]]))
            expect_identical(.Random.seed, before)
        }
    }
})

test_that("a failed gsynth.sample chunk is reported by its number with and without workers", {
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 2), c(0, 20000, 0), c(10000, 30000, 10000))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    real <- .gsynth_extract_bins
    local_mocked_bindings(.gsynth_extract_bins = function(exprs, intervals, ...) {
        if (any(as.character(intervals$chrom) == "chr2")) stop("forced failure", call. = FALSE)
        real(exprs, intervals, ...)
    })
    for (allow_parallel in c(FALSE, TRUE)) {
        expect_error(
            quiet(gsynth.sample(model,
                intervals = sc, output_format = "vector", seed = 60427,
                max_chunk_size = 10000, allow_parallel = allow_parallel, num_cores = 3
            )),
            "^Failed to process chunk 3: forced failure$"
        )
    }
})

test_that("a gsynth.train worker that dies is reported by its chunks", {
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 1, 2), c(0, 2000, 4000, 0), c(1000, 3000, 5000, 1000))
    parent <- Sys.getpid()
    local_mocked_bindings(.gsynth_extract_bins = function(exprs, intervals, ...) {
        if (Sys.getpid() != parent && any(as.character(intervals$chrom) == "chr2")) {
            tools::pskill(Sys.getpid(), tools::SIGKILL)
        }
        list(flat = integer(0), chromid = integer(0), start = integer(0), end = integer(0), ivid = integer(0))
    })
    train <- function(num_cores) {
        quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2, max_chunk_size = 1000, num_cores = num_cores))
    }
    expect_error(train(4), "^Failed to process chunk 4: the process returned no result$")
    expect_error(train(2), "^Failed to process chunks 2, 4: the process returned no result$")
})

test_that("chunked gsynth.sample checks the output path before sampling", {
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 2), c(0, 20000, 0), c(10000, 30000, 10000))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    dir <- withr::local_tempdir()
    ro <- file.path(dir, "ro")
    dir.create(ro)
    Sys.chmod(ro, "0555")
    withr::defer(Sys.chmod(ro, "0755"))
    skip_if(file.access(ro, 2) == 0, "the directory is writable (running as root)")
    for (out in c(file.path(ro, "x.fa"), file.path(dir, "nodir", "x.fa"), dir)) {
        one <- tryCatch(quiet(gsynth.sample(model, out, "fasta", intervals = sc, seed = 60427)), error = conditionMessage)
        expect_identical(one, sprintf("Failed to open output file: %s", out))
        # nothing is sampled
        with_mocked_bindings(
            expect_error(
                quiet(gsynth.sample(model, out, "fasta", intervals = sc, seed = 60427, max_chunk_size = 10000)),
                sprintf("Failed to open output file: %s", out),
                fixed = TRUE
            ),
            .gsynth_extract_bins = function(...) stop("sampled", call. = FALSE)
        )
    }
    expect_identical(list.files(dir, recursive = TRUE, all.files = TRUE), character(0))
})

test_that("chunk workers share num_cores, and no workers are forked without multitasking", {
    gdb.init_examples()
    withr::local_options(gmax.processes = 8)
    # num_cores divided among the workers, at most gmax.processes, at least 1
    expect_identical(.gsynth_worker_processes(8, 2), 4L)
    expect_identical(.gsynth_worker_processes(7, 2), 3L)
    expect_identical(.gsynth_worker_processes(3, 3), 1L)
    expect_identical(.gsynth_worker_processes(32, 2), 8L)
    expect_identical(.gsynth_worker_processes(NULL, 2), 4L)
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 2), c(0, 20000, 0), c(10000, 30000, 10000))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    ref <- quiet(gsynth.sample(model, intervals = sc, output_format = "vector", seed = 60427, max_chunk_size = 10000, allow_parallel = FALSE))
    ref_model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2, max_chunk_size = 10000, allow_parallel = FALSE))
    parent <- Sys.getpid()
    real <- .gsynth_extract_bins
    run_checking_workers <- function(num_cores, processes, multitasking) {
        local_mocked_bindings(
            .gsynth_extract_bins = function(...) {
                if (Sys.getpid() != parent &&
                    !(identical(as.integer(getOption("gmax.processes")), processes) && identical(getOption("gmultitasking"), multitasking))) {
                    stop(sprintf("gmax.processes %s, gmultitasking %s in a worker", getOption("gmax.processes"), getOption("gmultitasking")), call. = FALSE)
                }
                real(...)
            }
        )
        run(num_cores)
    }
    run <- function(num_cores) {
        list(
            quiet(gsynth.sample(model, intervals = sc, output_format = "vector", seed = 60427, max_chunk_size = 10000, num_cores = num_cores)),
            quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2, max_chunk_size = 10000, num_cores = num_cores))
        )
    }
    # 3 chunks in 3 workers: 2 processes each out of 6, 1 (multitasking off) out of 3
    expect_identical(run_checking_workers(6, 2L, TRUE), list(ref, ref_model))
    expect_identical(run_checking_workers(3, 1L, FALSE), list(ref, ref_model))
    expect_identical(getOption("gmax.processes"), 8)
    expect_true(getOption("gmultitasking"))

    withr::local_options(gmultitasking = FALSE)
    expect_identical(.gsynth_num_workers(TRUE, 4, 10), 1L)
    local_mocked_bindings(.gsynth_extract_bins = function(...) {
        if (Sys.getpid() != parent) stop("a worker was forked", call. = FALSE)
        real(...)
    })
    expect_identical(run(3), list(ref, ref_model))
})

test_that("the lowest-numbered failing gsynth.train chunk is reported with and without workers", {
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 1, 1, 2), c(0, 2000, 4000, 6000, 0), c(1000, 3000, 5000, 7000, 1000))
    # chunks 2 and 5 fail; with 2 workers, chunks 1, 3, 5 run in one and 2, 4 in the other
    local_mocked_bindings(.gsynth_extract_bins = function(exprs, intervals, ...) {
        if (any(as.character(intervals$chrom) == "chr2" | intervals$start == 2000)) stop("forced failure", call. = FALSE)
        list(flat = integer(0), chromid = integer(0), start = integer(0), end = integer(0), ivid = integer(0))
    })
    for (allow_parallel in c(FALSE, TRUE)) {
        expect_error(
            quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2, max_chunk_size = 1000, allow_parallel = allow_parallel, num_cores = 2)),
            "^Failed to process chunk 2: forced failure$"
        )
    }
})

test_that("an interrupt in a chunk is not reported as a failed chunk, and the chunk files are removed", {
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 1, 2), c(0, 20000, 0), c(10000, 30000, 10000))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    real <- .gsynth_extract_bins
    # .gcall turns an interrupt into this error
    local_mocked_bindings(.gsynth_extract_bins = function(exprs, intervals, ...) {
        if (any(as.character(intervals$chrom) == "chr2")) stop("Command interrupted!", call. = FALSE)
        real(exprs, intervals, ...)
    })
    fa <- tempfile(fileext = ".fa")
    withr::defer(unlink(c(fa, paste0(fa, ".fai"))))
    before <- list.files(tempdir(), pattern = "^gsynth_chunk")
    expect_error(
        quiet(gsynth.sample(model, intervals = sc, output_path = fa, output_format = "fasta", max_chunk_size = 10000, allow_parallel = FALSE)),
        "^Command interrupted!$"
    )
    expect_identical(list.files(tempdir(), pattern = "^gsynth_chunk"), before)
    expect_false(file.exists(fa))
    # the state right after the chunk seeds are drawn
    set.seed(1)
    sample.int(.Machine$integer.max, 3)
    after_seeds <- .Random.seed
    set.seed(1)
    expect_error(
        quiet(gsynth.sample(model, intervals = sc, output_format = "vector", max_chunk_size = 10000, allow_parallel = FALSE)),
        "^Command interrupted!$"
    )
    expect_identical(.Random.seed, after_seeds)
    expect_error(
        quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2, max_chunk_size = 10000, allow_parallel = FALSE)),
        "^Command interrupted!$"
    )
})

test_that("checking the output path of chunked gsynth.sample leaves what exists as it is", {
    skip_on_os("windows")
    dir <- withr::local_tempdir()
    old <- file.path(dir, "old.fa")
    writeLines("old", old)
    Sys.chmod(old, "0600")
    Sys.setFileTime(old, as.POSIXct("2020-01-01 00:00:00", tz = "UTC"))
    info <- file.info(old)[, c("size", "mode", "mtime")]
    .gsynth_check_output_path(old)
    expect_identical(file.info(old)[, c("size", "mode", "mtime")], info)
    expect_identical(readLines(old), "old")
    # a symbolic link to a file stays a link to the file as it was
    link <- file.path(dir, "link.fa")
    file.symlink(old, link)
    .gsynth_check_output_path(link)
    expect_identical(Sys.readlink(link), old)
    expect_identical(file.info(old)[, c("size", "mode", "mtime")], info)
    # a dangling link stays dangling, its target is not created
    dangling <- file.path(dir, "dangling.fa")
    file.symlink(file.path(dir, "target.fa"), dangling)
    .gsynth_check_output_path(dangling)
    expect_identical(Sys.readlink(dangling), file.path(dir, "target.fa"))
    expect_false(file.exists(file.path(dir, "target.fa")))
    # a new file is not left behind
    .gsynth_check_output_path(file.path(dir, "new.fa"))
    expect_setequal(list.files(dir, all.files = TRUE, no.. = TRUE), c("old.fa", "link.fa", "dangling.fa"))
    # a leading ~ is not expanded, as the sampler does not
    expect_error(.gsynth_check_output_path("~/gsynth_no_such_dir_60427/x.fa"), "^Failed to open output file: ~/gsynth_no_such_dir_60427/x\\.fa$")
})

test_that("chunked gsynth.sample writes where one chunk writes", {
    skip_on_os("windows")
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 2), 0, 30000)
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    dir <- withr::local_tempdir()
    sample_to <- function(path, format, chunked) {
        args <- list(model, path, format, intervals = sc, seed = 60427)
        if (chunked) {
            args$max_chunk_size <- 10000
        }
        tryCatch(
            {
                quiet(do.call(gsynth.sample, args))
                "ok"
            },
            error = conditionMessage
        )
    }
    paths <- c("new", "existing", "link", "dangling", "rel/new", "~/gsynth_no_such_dir_60427/x", "/dev/null")
    for (format in c("fasta", "misha")) {
        seen <- list()
        for (chunked in c(FALSE, TRUE)) {
            sub <- file.path(dir, paste(format, chunked, sep = "_"))
            dir.create(sub)
            ref <- file.path(dir, paste(format, chunked, "ref", sep = "_"))
            expect_identical(sample_to(ref, format, chunked), "ok")
            withr::with_dir(sub, {
                writeLines("old", "existing")
                Sys.chmod("existing", "0600")
                writeLines("old", "target_of_link")
                file.symlink(file.path(sub, "target_of_link"), "link")
                file.symlink(file.path(sub, "dangling_target"), "dangling")
                dir.create("rel")
                res <- vapply(paths, sample_to, character(1), format = format, chunked = chunked)
                files <- sort(list.files(".", recursive = TRUE, all.files = TRUE))
                links <- vapply(c("link", "dangling"), function(f) basename(Sys.readlink(f)), character(1))
                regular <- setdiff(files, c("link", "dangling"))
                modes <- format(file.info(regular)$mode)
                # every file written holds the output of the reference call (or its index)
                same <- vapply(regular, function(f) {
                    r <- if (endsWith(f, ".fai")) paste0(ref, ".fai") else ref
                    identical(readBin(f, "raw", file.size(f) + 1), readBin(r, "raw", file.size(r)))
                }, logical(1))
            })
            seen[[length(seen) + 1]] <- list(res = res, files = files, links = links, modes = modes, same = same)
        }
        expect_identical(seen[[2]], seen[[1]])
        expect_identical(names(which(seen[[2]]$same)), setdiff(seen[[2]]$files, c("link", "dangling", "rel")))
    }
})

test_that("chunked gsynth.sample writes to a FIFO", {
    skip_on_os("windows")
    skip_if(Sys.which("mkfifo") == "" || Sys.which("timeout") == "", "mkfifo or timeout not found")
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    # more than a pipe buffer of output, in 6 chunks
    sc <- gintervals(c(1, 2), 0, c(400000, 200000))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    dir <- withr::local_tempdir()
    for (format in c("fasta", "misha")) {
        ref <- file.path(dir, paste0("ref_", format))
        quiet(gsynth.sample(model, ref, format, intervals = sc, seed = 60427, max_chunk_size = 100000))
        ref_bytes <- readBin(ref, "raw", file.size(ref))
        # a reader that stops at the first end of file: opening the FIFO twice loses the output or hangs,
        # depending on timing, hence several tries
        for (try in 1:4) {
            fifo <- file.path(dir, sprintf("fifo_%s_%d", format, try))
            got <- file.path(dir, sprintf("got_%s_%d", format, try))
            expect_identical(system2("mkfifo", fifo), 0L)
            # the reader in the background and the sampling in a forked process, both with a time
            # limit, so that a hang fails the test
            system2("timeout", c("30", "cat", shQuote(fifo)), stdout = got, wait = FALSE)
            job <- parallel::mcparallel(quiet(gsynth.sample(model, fifo, format, intervals = sc, seed = 60427, max_chunk_size = 100000)))
            res <- parallel::mccollect(job, wait = FALSE, timeout = 30)
            if (is.null(res)) {
                tools::pskill(job$pid, tools::SIGKILL)
                parallel::mccollect(job, wait = FALSE)
            }
            expect_false(is.null(res))
            expect_false(inherits(res[[1]], "try-error"))
            # the reader has written what it read once the writer closed the FIFO
            for (i in 1:100) {
                if (file.exists(got) && file.size(got) >= length(ref_bytes)) break
                Sys.sleep(0.1)
            }
            expect_identical(readBin(got, "raw", length(ref_bytes) + 1), ref_bytes)
        }
    }
})

test_that("gsynth.sample stops on a failed write and leaves no .fai of an earlier file", {
    skip_on_os("windows")
    skip_if_not(file.exists("/dev/full"), "no /dev/full")
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 2), 0, 30000)
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    dir <- withr::local_tempdir()
    # writing through a link to /dev/full fails as on a full disk, after the output was opened
    out <- file.path(dir, "out")
    file.symlink("/dev/full", out)
    for (format in c("fasta", "misha")) {
        for (chunked in c(FALSE, TRUE)) {
            writeLines("old\t1\t2\t3\t4", paste0(out, ".fai"))
            args <- list(model, out, format, intervals = sc, seed = 60427)
            if (chunked) {
                args$max_chunk_size <- 10000
            }
            expect_error(quiet(do.call(gsynth.sample, args)), sprintf("^Failed to write %s: ", out))
            # the .fai is of the earlier FASTA output; a misha output has none of its own
            expect_identical(file.exists(paste0(out, ".fai")), format == "misha")
        }
    }
    expect_error(quiet(gsynth.sample(model, "/dev/full", "fasta", intervals = sc, seed = 60427)), "^Failed to write /dev/full: No space left on device$")
})

test_that("gsynth.sample keeps a .fai it could not open, and the .fai of an output it could not open, in one chunk and in chunks", {
    skip_on_os("windows")
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    sc <- gintervals(c(1, 2), 0, 30000)
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    dir <- withr::local_tempdir()
    for (chunked in c(FALSE, TRUE)) {
        args <- list(model, NULL, "fasta", intervals = sc, seed = 60427)
        if (chunked) {
            args$max_chunk_size <- 10000
        }
        for (read_only in c("fai", "output")) {
            out <- file.path(dir, paste0("out_", read_only, "_", chunked, ".fa"))
            fai <- paste0(out, ".fai")
            writeLines("old", out)
            writeLines("old\t1\t2\t3\t4", fai)
            ro <- if (read_only == "fai") fai else out
            Sys.chmod(ro, "0444")
            withr::defer(Sys.chmod(ro, "0644"))
            skip_if(file.access(ro, 2) == 0, "read-only files are writable (root)")
            fai_mode <- file.mode(fai)
            args[[2]] <- out
            msg <- if (read_only == "fai") "^Failed to open \\.fai file for writing: " else "^Failed to open output file: "
            expect_error(quiet(do.call(gsynth.sample, args)), msg)
            expect_identical(readLines(fai), "old\t1\t2\t3\t4")
            expect_identical(file.mode(fai), fai_mode)
        }
    }
})

test_that("gsynth.sample in one chunk stops with a failed write when the reader of its FIFO goes away", {
    skip_on_os("windows")
    skip_if(Sys.which("mkfifo") == "" || Sys.which("timeout") == "" || Sys.which("head") == "", "mkfifo, timeout or head not found")
    skip_if_not(dir.exists("/proc/self/fd"), "no /proc/self/fd")
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    # more than a pipe buffer of output
    sc <- gintervals(c(1, 2), 0, c(200000, 100000))
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    dir <- withr::local_tempdir()
    fifo_with_short_reader <- function(name) {
        fifo <- file.path(dir, name)
        system2("mkfifo", fifo)
        system2("timeout", c("30", "head", "-c", "100", shQuote(fifo)), stdout = FALSE, wait = FALSE)
        fifo
    }
    # in a forked process with a time limit, so that a hang fails the test and a SIGPIPE does not
    # end the test session
    job <- parallel::mcparallel({
        fds <- function() length(list.files("/proc/self/fd"))
        fd0 <- fds()
        res <- character(0)
        for (format in c("fasta", "misha", "fasta")) {
            fifo <- fifo_with_short_reader(paste0("fifo_", length(res), "_", format))
            if (format == "fasta") {
                writeLines("old\t1\t2\t3\t4", paste0(fifo, ".fai"))
            }
            msg <- tryCatch(
                {
                    quiet(gsynth.sample(model, fifo, format, intervals = sc, seed = 60427))
                    "ok"
                },
                error = conditionMessage
            )
            res <- c(res, sub(fifo, "<fifo>", msg, fixed = TRUE), file.exists(paste0(fifo, ".fai")))
        }
        # R's own SIGPIPE handling is back: a write to a FIFO without a reader is its error
        fifo <- fifo_with_short_reader("fifo_r")
        con <- file(fifo, "wb", raw = TRUE)
        r_msg <- tryCatch(
            {
                for (i in 1:100) writeBin(raw(65536), con)
                "ok"
            },
            error = conditionMessage
        )
        try(close(con), silent = TRUE)
        list(res = res, fds = fds() - fd0, r_msg = r_msg)
    })
    out <- parallel::mccollect(job, wait = FALSE, timeout = 60)
    if (is.null(out)) {
        tools::pskill(job$pid, tools::SIGKILL)
        parallel::mccollect(job, wait = FALSE)
    }
    expect_false(is.null(out))
    out <- out[[1]]
    expect_false(inherits(out, "try-error"))
    # a misha output reports the failed write as on a full disk
    expect_identical(out$res, c(
        "Failed to write <fifo>: Broken pipe", "FALSE",
        "Failed to write <fifo>: an earlier write failed", "FALSE",
        "Failed to write <fifo>: Broken pipe", "FALSE"
    ))
    expect_identical(out$fds, 0L)
    expect_match(out$r_msg, "SIGPIPE")
})

test_that("gsynth.sample and gsynth.random in one chunk leave no .fai of an earlier file when interrupted after opening the output", {
    skip_on_os("windows")
    skip_if(Sys.which("mkfifo") == "" || Sys.which("head") == "" || Sys.which("kill") == "", "mkfifo, head or kill not found")
    gdb.init_examples()
    d <- list(expr = "dense_track", breaks = seq(0, 1, 0.1))
    # more than a pipe buffer of output in one interval, so the interrupt comes while it is written
    sc <- gintervals(1, 0, 200000)
    model <- quiet(gsynth.train(d, intervals = sc, iterator = 100, k = 2))
    dir <- withr::local_tempdir()
    # in a forked process, so that the interrupt reaches only that process
    job <- parallel::mcparallel({
        res <- character(0)
        for (fn in c("sample", "random")) {
            fifo <- file.path(dir, paste0("fifo_", fn))
            system2("mkfifo", fifo)
            writeLines("old\t1\t2\t3\t4", paste0(fifo, ".fai"))
            # the reader interrupts the writer after its first bytes, then reads the rest
            system(sprintf("(exec 3<%s; head -c 100 <&3 > /dev/null; kill -INT %d; cat <&3 > /dev/null) &", shQuote(fifo), Sys.getpid()))
            msg <- tryCatch(
                {
                    if (fn == "sample") {
                        quiet(gsynth.sample(model, fifo, "fasta", intervals = sc, seed = 60427))
                    } else {
                        quiet(gsynth.random(intervals = sc, output_path = fifo, output_format = "fasta", seed = 60427))
                    }
                    "ok"
                },
                error = conditionMessage
            )
            res <- c(res, msg, file.exists(paste0(fifo, ".fai")))
        }
        res
    })
    out <- parallel::mccollect(job, wait = FALSE, timeout = 60)
    if (is.null(out)) {
        tools::pskill(job$pid, tools::SIGKILL)
        parallel::mccollect(job, wait = FALSE)
    }
    expect_false(is.null(out))
    expect_identical(out[[1]], c("Command interrupted!", "FALSE", "Command interrupted!", "FALSE"))
})

test_that("gsynth.sample, gsynth.random and gsynth.replace_kmer refuse an output that is a file of the database", {
    skip_on_os("windows")
    local_db_state()
    dir <- withr::local_tempdir()
    db <- file.path(dir, "db")
    create_test_db(db)
    set.seed(60427)
    seqs <- vapply(1:2, function(i) paste(sample(c("A", "C", "G", "T"), 10000, replace = TRUE), collapse = ""), character(1))
    for (i in 1:2) writeLines(seqs[i], file.path(db, "seq", sprintf("chr%d.seq", i)), sep = "")
    fa <- file.path(dir, "g.fa")
    writeLines(c(">chr1", seqs[1], ">chr2", seqs[2]), fa)
    writeLines(c("chr1\t10000\t6\t10000\t10001", "chr2\t10000\t10013\t10000\t10001"), paste0(fa, ".fai"))
    iv <- gintervals(c("chr1", "chr2"), 0, 10000)
    md5 <- function(files) unname(tools::md5sum(files))
    run <- function(fn, out, format) {
        quiet(switch(fn,
            one = gsynth.sample(model, out, format, intervals = iv, seed = 60427),
            chunked = gsynth.sample(model, out, format, intervals = iv, seed = 60427, max_chunk_size = 5000, num_cores = 1),
            random = gsynth.random(iv, out, format, seed = 60427),
            replace = gsynth.replace_kmer("CG", "GC", out, format, intervals = iv)
        ))
    }
    check <- function(outs, files) {
        before <- md5(files)
        for (out in outs) {
            for (fn in c("one", "chunked", "random", "replace")) {
                for (format in c("fasta", "misha")) {
                    expect_error(run(fn, out, format), "a file of the current database$")
                    expect_identical(md5(files), before)
                }
            }
        }
    }

    gsetroot(db)
    model <- quiet(gsynth.train(list(expr = "1", breaks = c(0, 2)), k = 2, iterator = 200))
    db_files <- file.path(db, c("chrom_sizes.txt", "seq/chr1.seq", "seq/chr2.seq"))
    db_md5 <- md5(db_files)
    file.symlink(file.path(db, "seq", "chr1.seq"), file.path(dir, "link.seq"))
    file.link(file.path(db, "chrom_sizes.txt"), file.path(dir, "hard.txt"))
    withr::with_dir(db, check(c("seq/chr1.seq", "./seq/../chrom_sizes.txt"), db_files))
    check(c(db_files[2], file.path(dir, "link.seq"), file.path(dir, "hard.txt")), db_files)
    # an output whose .fai is a file of the database is refused as a FASTA, written as misha
    file.symlink(file.path(db, "seq", "chr2.seq"), file.path(dir, "o.seq.fai"))
    expect_error(run("one", file.path(dir, "o.seq"), "fasta"), "a file of the current database$")
    run("one", file.path(dir, "o.seq"), "misha")
    expect_identical(file.size(file.path(dir, "o.seq")), 20000)
    expect_identical(md5(db_files), db_md5)

    gsetroot(fa)
    fa_files <- c(fa, paste0(fa, ".fai"))
    fa_md5 <- md5(fa_files)
    file.symlink(fa, file.path(dir, "link.fa"))
    file.symlink(paste0(fa, ".fai"), file.path(dir, "o.fa.fai"))
    check(c(fa, file.path(dir, "link.fa")), fa_files)
    for (fn in c("one", "chunked", "random", "replace")) {
        expect_error(run(fn, file.path(dir, "o.fa"), "fasta"), "a file of the current database$")
    }
    expect_identical(md5(fa_files), fa_md5)
    expect_false(file.exists(file.path(dir, "o.fa")))
    # an output elsewhere is written
    for (fn in c("one", "chunked", "random", "replace")) {
        out <- file.path(dir, paste0("new_", fn, ".fa"))
        run(fn, out, "fasta")
        expect_gt(file.size(out), 20000)
    }
})

test_that("the check of an output against the database files lists the sequence directory only when the output can be one of its files", {
    skip_on_os("windows")
    local_db_state()
    dir <- withr::local_tempdir()
    db <- file.path(dir, "db")
    create_test_db(db)
    for (i in 1:2) writeLines(strrep("A", 10000), file.path(db, "seq", sprintf("chr%d.seq", i)), sep = "")
    gsetroot(db)
    check <- function(out, format = "misha") misha:::.gsynth_check_not_db_file(out, format)
    calls <- new.env()
    trace("list.files", bquote(assign("n", .(calls)$n + 1, envir = .(calls))), where = baseenv(), print = FALSE)
    withr::defer(untrace("list.files", where = baseenv()))
    count <- function(expr) {
        calls$n <- 0
        expr
        calls$n
    }
    msg <- "a file of the current database$"

    # an existing output elsewhere, a link to one, and its .fai: nothing is listed
    out <- file.path(dir, "o.fa")
    writeLines("old", out)
    writeLines("old", paste0(out, ".fai"))
    file.symlink(out, file.path(dir, "l.fa"))
    expect_identical(count(check(out, "fasta")), 0)
    expect_identical(count(check(file.path(dir, "l.fa"), "fasta")), 0)
    expect_identical(count(check(file.path(dir, "new.fa"), "fasta")), 0)
    expect_identical(count(expect_error(check(file.path(db, "chrom_sizes.txt")), msg)), 0)

    # an output in the sequence directory, a link into it and a hard link to one of its files
    writeLines("old", file.path(db, "seq", "x.seq"))
    expect_identical(count(expect_error(check(file.path(db, "seq", "x.seq")), msg)), 1)
    expect_error(check(file.path(db, "seq", "chr1.seq")), msg)
    file.symlink(file.path(db, "seq", "chr2.seq"), file.path(dir, "l.seq"))
    expect_error(check(file.path(dir, "l.seq")), msg)
    file.link(file.path(db, "seq", "chr1.seq"), file.path(dir, "h.seq"))
    expect_error(check(file.path(dir, "h.seq")), msg)
    writeLines("old", file.path(dir, "h2.seq"))
    file.link(file.path(dir, "h2.seq"), file.path(dir, "h3.seq"))
    expect_identical(count(check(file.path(dir, "h2.seq"))), 1)

    # a sequence file that is a link to a file elsewhere with the same name
    ext <- file.path(dir, "ext")
    dir.create(ext)
    file.rename(file.path(db, "seq", "chr2.seq"), file.path(ext, "chr2.seq"))
    file.symlink(file.path(ext, "chr2.seq"), file.path(db, "seq", "chr2.seq"))
    expect_error(check(file.path(ext, "chr2.seq")), msg)
})

test_that("gsynth.replace_kmer stops on a failed write", {
    skip_on_os("windows")
    skip_if_not(file.exists("/dev/full"), "no /dev/full")
    gdb.init_examples()
    sc <- gintervals(1, 0, 50000)
    dir <- withr::local_tempdir()
    for (format in c("fasta", "misha")) {
        out <- file.path(dir, paste0("out_", format))
        file.symlink("/dev/full", out)
        expect_error(
            quiet(gsynth.replace_kmer("CG", "GC", intervals = sc, output_path = out, output_format = format)),
            sprintf("^Failed to write %s: ", out)
        )
    }
})
