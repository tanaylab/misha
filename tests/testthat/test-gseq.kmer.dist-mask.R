# gseq.kmer.dist() with a mask against a count of the k-mers of gseq.extract(), base by base

kmer_dist_reference <- function(intervals, mask, k) {
    kmers <- unlist(lapply(seq_len(nrow(intervals)), function(i) {
        iv <- intervals[i, ]
        pos <- iv$start:(iv$end - 1)
        masked <- rep(FALSE, length(pos))
        for (j in which(as.character(mask$chrom) == as.character(iv$chrom))) {
            masked <- masked | (pos >= mask$start[j] & pos < mask$end[j])
        }
        if (iv$strand == -1) masked <- rev(masked)
        bases <- strsplit(toupper(gseq.extract(iv)), "")[[1]]
        bases[masked] <- "N"
        n <- length(bases)
        if (n < k) character(0) else substring(paste(bases, collapse = ""), seq_len(n - k + 1), k:n)
    }))
    kmers <- kmers[!grepl("[^ACGT]", kmers)]
    counts <- table(kmers)
    data.frame(kmer = names(counts), count = as.numeric(counts))
}

test_that("a mask leaves out its genome positions on both strands", {
    local_db_state()
    gdb.init_examples()
    mask <- gintervals("chr2", c(2003, 2100, 2105, 2300, 3990), c(2009, 2140, 2110, 2301, 4100))
    for (strand in c(1, -1)) {
        for (k in c(1, 3, 6)) {
            one <- data.frame(chrom = "chr2", start = 2000, end = 2030, strand = strand)
            expect_equal(gseq.kmer.dist(one, k = k, mask = mask), kmer_dist_reference(one, mask, k), ignore_attr = TRUE)
        }
    }
    several <- data.frame(
        chrom = c("chr1", "chr2", "chr2", "chr2", "chr2"),
        start = c(100, 1990, 2050, 2200, 4000), end = c(400, 2050, 2150, 2500, 4005), strand = c(-1, 1, -1, -1, -1)
    )
    for (k in c(2, 4)) {
        expect_equal(gseq.kmer.dist(several, k = k, mask = mask), kmer_dist_reference(several, mask, k), ignore_attr = TRUE)
        expect_equal(gseq.kmer.dist(several, k = k), kmer_dist_reference(several, mask[0, ], k), ignore_attr = TRUE)
    }
})

test_that("the k-mers of many intervals, with N and lower case bases, are those of their sequences", {
    local_db_state()
    gdb.init_examples()
    set.seed(60427)
    # intervals that do not touch, on both strands, some shorter than k; chr1 starts with N
    starts <- c(0, 5, 40, sort(sample(seq(1000, 490000, 500), 60)))
    intervals <- data.frame(
        chrom = "chr1", start = starts, end = starts + c(3, 30, 200, sample(1:400, 60, replace = TRUE)),
        strand = sample(c(-1, 1), length(starts), replace = TRUE)
    )
    bases <- unlist(strsplit(gseq.extract(intervals), ""))
    expect_true(all(c("N", "a", "A") %in% bases))
    mask <- gintervals("chr1", seq(900, 480000, 7000), seq(900, 480000, 7000) + 600)
    for (k in c(1, 5, 10)) {
        expect_equal(gseq.kmer.dist(intervals, k = k), kmer_dist_reference(intervals, mask[0, ], k), ignore_attr = TRUE)
        expect_equal(gseq.kmer.dist(intervals, k = k, mask = mask), kmer_dist_reference(intervals, mask, k), ignore_attr = TRUE)
    }
})

test_that("gseq.kmer.dist counts no k-mer across an N on either strand", {
    restore_groot_on_exit()
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "g.fa")
    writeLines(c(">chr1", "ACGTANNCGTACCGTNACGATTACA"), fasta)
    suppressMessages(gdb.create(file.path(dir, "db"), fasta))
    suppressMessages(gsetroot(file.path(dir, "db")))
    for (strand in c(1, -1)) {
        iv <- cbind(gintervals(1, 0, 25), strand = strand)
        for (k in 1:4) {
            seq <- gseq.extract(iv)
            kmers <- substring(seq, seq_len(26 - k), k:25)
            expected <- table(kmers[!grepl("N", kmers)])
            res <- gseq.kmer.dist(iv, k = k)
            expect_equal(res$count[order(res$kmer)], as.vector(expected), info = paste(strand, k))
            expect_identical(sort(res$kmer), names(expected))
        }
    }
})
