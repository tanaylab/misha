# gdb.subset(): a self-contained database of chosen tracks, interval sets and chromosomes

restore_groot_on_exit()

subset_sizes <- c(chr1 = 1000, chr2 = 330, chr3 = 520)

# A database of three chromosomes with two dense tracks, a sparse track and two interval sets; the
# session is rooted at it. Returns list(root, base): base is the directory to write subsets into.
make_subset_db <- function(format, env = parent.frame()) {
    set.seed(60427)
    fasta_dir <- withr::local_tempdir(.local_envir = env)
    base <- withr::local_tempdir(.local_envir = env)
    seqs <- vapply(subset_sizes, function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = ""), "")
    if (format == "indexed") {
        fasta <- file.path(fasta_dir, "genome.fa")
        writeLines(paste0(">", names(seqs), "\n", seqs), fasta)
    } else {
        fasta <- file.path(fasta_dir, paste0(names(seqs), ".fasta"))
        for (i in seq_along(seqs)) writeLines(c(paste0(">", names(seqs)[i]), seqs[[i]]), fasta[i])
    }
    root <- file.path(base, "db")
    suppressMessages(capture.output(gdb.create(groot = root, fasta = fasta, format = format)))
    gdb.init(root)
    bins <- do.call(rbind, lapply(names(subset_sizes), function(chrom) {
        starts <- seq(0, subset_sizes[[chrom]] - 1, by = 10)
        gintervals(chrom, starts, pmin(starts + 10, subset_sizes[[chrom]]))
    }))
    gtrack.create_dense("dense", "a dense track", bins, rnorm(nrow(bins)), 10, 0)
    gtrack.create_dense("other", "another", bins, rnorm(nrow(bins)), 10, 0)
    gdir.create("ns")
    sparse <- bins[seq(1, nrow(bins), by = 7), ]
    rownames(sparse) <- NULL
    gtrack.create_sparse("ns.sparse", "a sparse track", sparse, rnorm(nrow(sparse)))
    gtrack.attr.set("dense", "color", "red")
    gtrack.var.set("dense", "v", 1:3)
    gintervals.save("ns.peaks", cbind(sparse, score = as.numeric(seq_len(nrow(sparse)))))
    gintervals.save("only3", gintervals("chr3", 0, 100))
    list(root = normalizePath(root), base = normalizePath(base))
}

# data frames as plain columns: the chrom factors of two databases have different levels
plain <- function(df) {
    df[] <- lapply(df, function(x) if (is.factor(x)) as.character(x) else x)
    rownames(df) <- NULL
    df
}

subset_snapshot <- function(tracks, chroms) {
    out <- lapply(tracks, function(t) plain(gextract(t, gintervals(chroms), iterator = t)))
    names(out) <- tracks
    out$seq <- gseq.extract(gintervals(chroms))
    out
}

check_subset <- function(sub, before, tracks, chroms) {
    # checked before gdb.init(), which writes its .db.cache
    hidden <- basename(list.files(sub, all.files = TRUE, recursive = TRUE, include.dirs = TRUE))
    hidden <- hidden[startsWith(hidden, ".") & !hidden %in% c(".attributes", ".ro_attributes")]
    expect_equal(hidden, character(0))
    gdb.init(sub)
    expect_equal(as.character(gintervals.all()$chrom), chroms)
    expect_setequal(gtrack.ls(), tracks)
    after <- subset_snapshot(tracks, chroms)
    for (t in tracks) expect_equal(after[[t]], before[[t]])
    expect_equal(after$seq, before$seq)
}

inode <- function(f) system2("stat", c("-L", "-c", "%i", shQuote(f)), stdout = TRUE)

for (format in c("per-chromosome", "indexed")) {
    test_that(sprintf("gdb.subset with all chromosomes copies the files (%s)", format), {
        db <- make_subset_db(format)
        keep <- c("dense", "ns.sparse")
        before <- subset_snapshot(keep, names(subset_sizes))
        peaks <- plain(gintervals.load("ns.peaks"))
        dest <- file.path(db$base, "sub")
        expect_message(
            sub <- gdb.subset(dest, tracks = keep, intervals = "ns.peaks"),
            "2 tracks, 1 interval sets, 3 chromosomes"
        )
        expect_equal(sub, dest)
        expect_equal(.misha$GROOT, db$root) # the session stays on the source
        expect_equal(gdb.info(sub)$format, gdb.info(db$root)$format)
        for (t in keep) { # no re-encoding
            rel <- paste0(gsub(".", "/", t, fixed = TRUE), ".track")
            src <- file.path(db$root, "tracks", rel)
            dst <- file.path(dest, "tracks", rel)
            # (the lock files are not copied)
            files <- setdiff(list.files(src, all.files = TRUE, no.. = TRUE), c(".attributes.lock", ".data.lock"))
            expect_setequal(list.files(dst, all.files = TRUE, no.. = TRUE), files)
            for (f in files[!dir.exists(file.path(src, files))]) {
                expect_equal(tools::md5sum(file.path(dst, f))[[1]], tools::md5sum(file.path(src, f))[[1]])
                expect_false(inode(file.path(src, f)) == inode(file.path(dst, f)))
            }
        }
        check_subset(sub, before, keep, names(subset_sizes))
        expect_equal(gtrack.attr.get("dense", "color"), "red")
        expect_equal(gtrack.attr.get("dense", "description"), "a dense track")
        expect_equal(gtrack.var.get("dense", "v"), 1:3)
        expect_equal(gintervals.ls(), "ns.peaks")
        expect_equal(plain(gintervals.load("ns.peaks")), peaks)
    })

    test_that(sprintf("gdb.subset cuts tracks and interval sets to the kept chromosomes (%s)", format), {
        db <- make_subset_db(format)
        keep <- c("dense", "ns.sparse")
        chroms <- c("chr1", "chr3")
        before <- subset_snapshot(keep, chroms)
        peaks <- plain(gintervals.load("ns.peaks"))
        peaks <- peaks[peaks$chrom %in% chroms, ]
        rownames(peaks) <- NULL
        expect_no_warning(
            sub <- gdb.subset(file.path(db$base, "sub"),
                tracks = keep, intervals = c("ns.peaks", "only3"),
                chroms = c("chr3", "chr1"), verbose = FALSE
            )
        )
        expect_equal(.misha$GROOT, db$root)
        check_subset(sub, before, keep, chroms)
        indexed <- gdb.info(sub)$format == "indexed"
        files <- list.files(file.path(sub, "tracks", "dense.track"))
        expect_equal("track.idx" %in% files, indexed)
        expect_equal("chr1" %in% files, !indexed)
        expect_false("chr2" %in% files)
        expect_equal(gtrack.attr.get("dense", "color"), "red")
        expect_equal(gtrack.var.get("dense", "v"), 1:3)
        expect_setequal(gintervals.ls(), c("ns.peaks", "only3"))
        got <- plain(gintervals.load("ns.peaks"))
        expect_equal(got$chrom, peaks$chrom)
        for (col in c("start", "end", "score")) expect_equal(got[[col]], peaks[[col]])
        expect_error(gextract("dense", gintervals("chr2")))
        # the subset is a working database: a track can be created in it
        gtrack.create("twice", "", "dense * 2", iterator = 10)
        expect_true(gtrack.exists("twice"))
    })
}

test_that("gdb.subset takes patterns, and no tracks", {
    db <- make_subset_db("indexed")
    sub <- gdb.subset(file.path(db$base, "sub"), tracks = c("*ense", "ns.*"), verbose = FALSE)
    gdb.init(sub)
    expect_setequal(gtrack.ls(), c("dense", "ns.sparse"))
    expect_length(gintervals.ls(), 0)
    gdb.init(db$root)
    empty <- gdb.subset(file.path(db$base, "empty"), chroms = "chr2", verbose = FALSE)
    gdb.init(empty)
    expect_length(gtrack.ls(), 0)
    expect_equal(as.character(gintervals.all()$chrom), "chr2")
})

test_that("gdb.subset(link = TRUE) hard links the files", {
    db <- make_subset_db("per-chromosome")
    sub <- gdb.subset(file.path(db$base, "sub"), tracks = "dense", link = TRUE, verbose = FALSE)
    src <- file.path(db$root, "tracks", "dense.track")
    files <- setdiff(list.files(src, all.files = TRUE, no.. = TRUE), c(".attributes.lock", ".data.lock"))
    for (f in files[!dir.exists(file.path(src, files))]) {
        expect_equal(inode(file.path(src, f)), inode(file.path(sub, "tracks", "dense.track", f)))
    }
})

test_that("gdb.subset errors leave nothing behind", {
    db <- make_subset_db("indexed")
    nothing_left <- function() identical(list.files(db$base, all.files = TRUE, no.. = TRUE), "db")
    dest <- file.path(db$base, "sub")
    expect_error(gdb.subset(dest, tracks = c("dense", "nosuch")), "nosuch")
    expect_error(gdb.subset(dest, intervals = "nosuch"), "nosuch")
    expect_error(gdb.subset(dest, tracks = "dense", chroms = c("chr1", "chr9")), "chr9")
    # nothing of it on the kept chromosomes
    expect_error(gdb.subset(dest, intervals = "only3", chroms = "chr1"), "only3")
    expect_true(nothing_left())
    expect_error(gdb.subset(db$root, tracks = "dense"), "not empty")
    expect_equal(.misha$GROOT, db$root)
    expect_true(gtrack.exists("dense"))
})

test_that("gdb.subset refuses a 2D track with chroms and cuts the example database", {
    gdb.init_examples()
    base <- withr::local_tempdir()
    expect_error(
        gdb.subset(file.path(base, "sub"), tracks = c("dense_track", "rects_track"), chroms = "chr1"),
        "rects_track"
    )
    expect_length(list.files(base, all.files = TRUE, no.. = TRUE), 0)
    one_d <- c("dense_track", "sparse_track", "subdir.dense_track2")
    chroms <- c("chr1", "chrX")
    before <- subset_snapshot(one_d, chroms)
    arr <- plain(gextract("array_track", gintervals(chroms), iterator = "array_track"))
    annotations <- plain(gintervals.load("annotations"))
    sub <- gdb.subset(file.path(base, "sub"),
        tracks = c(one_d, "array_track"), intervals = "annotations",
        chroms = chroms, verbose = FALSE
    )
    gdb.init(sub)
    after <- subset_snapshot(one_d, chroms)
    for (t in names(before)) expect_equal(after[[t]], before[[t]])
    expect_equal(plain(gextract("array_track", gintervals(chroms), iterator = "array_track")), arr)
    got <- plain(gintervals.load("annotations"))
    want <- annotations[annotations$chrom %in% chroms, ]
    rownames(want) <- NULL
    expect_equal(got, want)
    expect_gt(nrow(gtrack.attr.export()), 0)
})

test_that("gdb.subset copies a track of a loaded dataset into the subset", {
    db <- make_subset_db("indexed")
    ds <- file.path(db$base, "ds")
    gdb.create_linked(ds, parent = db$root)
    withr::defer(gdataset.unload(normalizePath(ds)))
    gwith.db(ds, gtrack.create_dense("ds_track", "of the dataset", gintervals("chr1", 0, 100), 5, 10, 0))
    gdataset.load(ds)
    before <- subset_snapshot("ds_track", "chr1")
    sub <- gdb.subset(file.path(db$base, "sub"), tracks = "ds_track", chroms = "chr1", verbose = FALSE)
    expect_true(dir.exists(file.path(sub, "tracks", "ds_track.track")))
    check_subset(sub, before, "ds_track", "chr1")
})

test_that("gdb.subset leaves the random number stream alone and returns the absolute path", {
    db <- make_subset_db("indexed")
    set.seed(60427)
    state <- .Random.seed
    withr::with_dir(db$base, sub <- gdb.subset("rel_sub", tracks = "dense", verbose = FALSE))
    expect_identical(.Random.seed, state)
    expect_equal(sub, file.path(db$base, "rel_sub"))
    withr::with_dir(db$base, sub2 <- gdb.subset("x/../nested/sub", tracks = "dense", verbose = FALSE))
    expect_equal(sub2, file.path(db$base, "nested", "sub"))
    withr::with_envvar(c(HOME = db$base), sub3 <- gdb.subset("~/home_sub", verbose = FALSE))
    expect_equal(sub3, file.path(db$base, "home_sub"))
    expect_message(gdb.subset(file.path(db$base, "loud"), tracks = "dense"), file.path(db$base, "loud"), fixed = TRUE)
    expect_identical(.Random.seed, state)
})

test_that("gdb.subset copies chrom_aliases.tsv, cut to the kept chromosomes, and pssms/", {
    for (format in c("per-chromosome", "indexed")) {
        db <- make_subset_db(format)
        writeLines(c(
            "canonical\talias\tsource",
            "chr1\tNC_000001\trefseq",
            "chr2\tNC_000002\trefseq",
            "chr3\tNC_000003\trefseq"
        ), file.path(db$root, "chrom_aliases.tsv"))
        dir.create(file.path(db$root, "pssms"), showWarnings = FALSE)
        writeLines("key\tdata", file.path(db$root, "pssms", "motifs.key"))
        writeLines("1\t2", file.path(db$root, "pssms", "motifs.data"))
        gdb.init(db$root)
        want <- gextract("dense", gintervals("NC_000001", 0, 100))$dense

        all_sub <- gdb.subset(file.path(db$base, "all"), tracks = "dense", verbose = FALSE)
        expect_equal(readLines(file.path(all_sub, "chrom_aliases.tsv")), readLines(file.path(db$root, "chrom_aliases.tsv")))
        expect_setequal(list.files(file.path(all_sub, "pssms")), c("motifs.key", "motifs.data"))
        expect_equal(readLines(file.path(all_sub, "pssms", "motifs.data")), "1\t2")
        expect_equal(gwith.db(all_sub, gextract("dense", gintervals("NC_000001", 0, 100))$dense), want)

        cut_sub <- gdb.subset(file.path(db$base, "cut"), tracks = "dense", chroms = c("chr1", "chr3"), verbose = FALSE)
        expect_equal(readLines(file.path(cut_sub, "chrom_aliases.tsv")), c("canonical\talias\tsource", "chr1\tNC_000001\trefseq", "chr3\tNC_000003\trefseq"))
        expect_setequal(list.files(file.path(cut_sub, "pssms")), c("motifs.key", "motifs.data"))
        gwith.db(cut_sub, {
            expect_equal(gextract("dense", gintervals("NC_000001", 0, 100))$dense, want)
            expect_error(gintervals("NC_000002", 0, 100))
        })
    }
})
