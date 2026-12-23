# The bases gsynth.sample() has no k-mer context for (the first k of an interval, those within k bases of an N, and
# those without a bin) follow the model's base composition: its k-mer counts summed per base.

# An AT-rich genome with an N every 7 bases from 40,000 on
marginal_db <- function(env = parent.frame()) {
    restore_groot_on_exit(env)
    db <- tempfile("marginal_db_")
    size <- 60000
    create_test_db(db, data.frame(chrom = "chr1", size = size))
    withr::defer(unlink(db, recursive = TRUE), envir = env)
    withr::local_seed(60427)
    bases <- sample(c("A", "C", "G", "T"), size, TRUE, prob = c(0.45, 0.05, 0.1, 0.4))
    bases[seq(40001, size, 7)] <- "N"
    writeBin(charToRaw(paste(bases, collapse = "")), file.path(db, "seq", "chr1.seq"))
    suppressMessages(gsetroot(db))
}

composition <- function(bases) {
    as.numeric(table(factor(bases, c("A", "C", "G", "T")))) / length(bases)
}

expect_composition <- function(bases, expected) {
    sd <- sqrt(expected * (1 - expected) / length(bases))
    expect_true(all(abs(composition(bases) - expected) < 4 * sd), info = toString(round(composition(bases), 3)))
}

test_that("bases without a context follow the model's base composition", {
    marginal_db()
    model <- suppressMessages(gsynth.train(intervals = gintervals("chr1", 0, 40000), iterator = 100, k = 8))
    marginal <- colSums(Reduce(`+`, model$model_data$counts))
    marginal <- unname(marginal / sum(marginal))
    expect_gt(max(abs(marginal - 0.25)), 0.1)

    # intervals shorter than k: every base is drawn without a context
    iv <- gintervals("chr1", seq(0, 39990, 10), seq(0, 39990, 10) + 5)
    for (max_chunk_size in list(NULL, 5000)) {
        seqs <- suppressMessages(gsynth.sample(model,
            output_format = "vector", intervals = iv, seed = 60427,
            max_chunk_size = max_chunk_size, num_cores = 2
        ))
        expect_length(seqs, nrow(iv))
        expect_composition(unlist(strsplit(seqs, "")), marginal)
    }

    # an N every 7 bases: no base has 8 bases before it without an N
    seq <- suppressMessages(gsynth.sample(model,
        output_format = "vector", intervals = gintervals("chr1", 40000, 60000), seed = 60427
    ))
    bases <- strsplit(seq, "")[[1]]
    expect_equal(which(bases == "N"), seq(1, 20000, 7))
    expect_composition(bases[bases != "N"], marginal)
})

test_that("bases without a bin follow the model's base composition", {
    marginal_db()
    # chr1:0-20000 has a bin, the rest is outside the breaks
    gtrack.create_sparse("cov", "", gintervals("chr1", c(0, 20000), c(20000, 40000)), c(1, 9))
    model <- suppressMessages(gsynth.train(list(expr = "cov", breaks = c(0, 2)),
        intervals = gintervals("chr1", 0, 40000), iterator = 100, k = 2
    ))
    marginal <- colSums(Reduce(`+`, model$model_data$counts))
    seq <- suppressMessages(gsynth.sample(model,
        output_format = "vector", intervals = gintervals("chr1", 20100, 39900), seed = 60427
    ))
    expect_composition(strsplit(seq, "")[[1]], unname(marginal / sum(marginal)))
})

test_that("a model without counts draws them uniformly", {
    marginal_db()
    model <- suppressMessages(gsynth.train(intervals = gintervals("chr1", 0, 40000), iterator = 100, k = 8))
    iv <- gintervals("chr1", seq(0, 39990, 10), seq(0, 39990, 10) + 5)
    no_counts <- list(NULL, lapply(model$model_data$counts, function(m) m * 0))
    for (counts in no_counts) {
        model$model_data["counts"] <- list(counts)
        seqs <- suppressMessages(gsynth.sample(model, output_format = "vector", intervals = iv, seed = 60427))
        expect_composition(unlist(strsplit(seqs, "")), rep(0.25, 4))
    }
})
