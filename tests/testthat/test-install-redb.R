# gdb.install_redb(). fixtures/redb holds what the old Perl and R scripts wrote for a small genome
# (make-fixtures.R there).

restore_groot_on_exit()

redb_fixture <- function(...) test_path("fixtures", "redb", ...)

read_lines_gz <- function(path) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    readLines(con)
}

# The database of the fixtures' genome
make_redb_db <- function(format, env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    fasta <- file.path(dir, "genome.fa")
    writeLines(read_lines_gz(redb_fixture("genome.fa.gz")), fasta)
    if (format == "per-chromosome") {
        lines <- readLines(fasta)
        chrom <- cumsum(startsWith(lines, ">"))
        fasta <- vapply(split(lines, chrom), function(x) {
            f <- file.path(dir, paste0(substring(x[1], 2), ".fa"))
            writeLines(x, f)
            f
        }, "")
    }
    root <- file.path(dir, "db")
    suppressMessages(gdb.create(root, fasta, format = format))
    gdb.init(root)
    mapab <- utils::read.delim(redb_fixture("mapab.tsv"))
    gtrack.create_sparse("mapab", "mappability", mapab, mapab$value)
    root
}

# A database of the given sequences
make_seq_db <- function(seqs, env = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = env)
    fasta <- file.path(dir, "genome.fa")
    writeLines(paste0(">", names(seqs), "\n", seqs), fasta)
    root <- file.path(dir, "db")
    suppressMessages(gdb.create(root, fasta, format = "indexed"))
    root
}

read_raw_file <- function(path) readBin(path, "raw", file.size(path))
read_raw_gz <- function(path) {
    con <- gzfile(path, "rb")
    on.exit(close(con))
    readBin(con, "raw", 1e8)
}

redb_files <- function(re_seq) {
    fe <- paste0("fe", re_seq)
    c(paste0(re_seq, c(".fends", ".frags", ".frags_cont", "_flen", "_gc", "_map")), paste0(fe, c("_flen", "_gc", "_map")))
}
redb_tracks <- function(re_seq) paste0("redb.", rep(c(re_seq, paste0("fe", re_seq)), each = 3), c("_flen", "_gc", "_map"))

# Everything below a directory that a user of the database could see changed
dir_state <- function(dir) {
    f <- sort(list.files(dir, recursive = TRUE, all.files = TRUE))
    f <- f[!grepl("^\\.db\\.cache|\\.trash\\.", f)]
    f <- f[!dir.exists(file.path(dir, f))]
    stats::setNames(unname(tools::md5sum(file.path(dir, f))), f)
}

for (format in c("per-chromosome", "indexed")) {
    for (re_seq in c("GATC", "AAGCTT")) {
        test_that(sprintf("gdb.install_redb writes the files and tracks of the old scripts (%s, %s)", re_seq, format), {
            root <- make_redb_db(format)
            n <- gdb.install_redb(root, tolower(re_seq), mapab_track = "mapab")
            dir <- file.path(root, "seq", "redb")
            expect_equal(sort(list.files(dir, all.files = TRUE, no.. = TRUE)), sort(redb_files(re_seq)))
            for (f in redb_files(re_seq)) {
                expect_identical(read_raw_file(file.path(dir, f)), read_raw_gz(redb_fixture(re_seq, paste0(f, ".gz"))), label = f)
            }
            expect_equal(n, length(readLines(file.path(dir, paste0(re_seq, ".frags")))))

            expected <- utils::read.delim(redb_fixture(re_seq, "tracks.tsv.gz"))
            expect_setequal(unique(expected$track), redb_tracks(re_seq))
            expect_setequal(gtrack.ls("^redb"), redb_tracks(re_seq))
            for (track in redb_tracks(re_seq)) {
                expect_equal(gtrack.info(track)$type, "sparse")
                got <- gextract(track, gintervals.all(), colnames = "value")
                want <- expected[expected$track == track, ]
                expect_identical(as.character(got$chrom), want$chrom, label = track)
                expect_equal(got$start, want$start, label = track)
                expect_equal(got$end, want$end, label = track)
                expect_identical(sprintf("%.15g", got$value), sprintf("%.15g", want$value), label = track)
                expect_equal(file.exists(file.path(root, "tracks", "redb", paste0(sub("redb.", "", track), ".track"), "track.idx")), format == "indexed")
            }
            expect_match(gtrack.attr.get(paste0("redb.", re_seq, "_map"), "created.by"), "mapab")
        })
    }
}

test_that("chromosomes read one at a time or together give the same files", {
    root <- make_redb_db("indexed")
    dir <- withr::local_tempdir()
    with_mocked_bindings(
        gdb.install_redb(root, "GATC", mapab_track = "mapab", redb_dir = dir),
        .redb_batch_bases = function() 1,
        .package = "misha"
    )
    for (f in redb_files("GATC")) {
        expect_identical(read_raw_file(file.path(dir, f)), read_raw_gz(redb_fixture("GATC", paste0(f, ".gz"))), label = f)
    }
})

# A direct transcription of the loop of map3c::ReDB::build_from_genome
frags_by_hand <- function(seqs, site, max_frag) {
    fid <- 0
    out <- character(0)
    for (i in seq_along(seqs)) {
        s <- toupper(seqs[[i]])
        prev <- 0
        starts <- seq_len(max(nchar(s) - nchar(site) + 1, 0))
        found <- if (length(starts)) starts[substring(s, starts, starts + nchar(site) - 1) == site]
        for (pos in found - 1) {
            if (pos != 0 && pos - prev < max_frag) {
                b <- strsplit(substr(s, prev + 1, pos), "")[[1]]
                counts <- vapply(c("A", "C", "G", "T"), function(x) sum(b == x), 0)
                out <- c(out, paste(c(fid, sub("^chr", "", names(seqs)[i]), prev + 2, pos + 2, counts), collapse = "\t"))
            }
            prev <- pos
            fid <- fid + 1
        }
    }
    out
}

test_that("fragments of random genomes, overlapping sites, short and unprefixed chromosomes", {
    withr::local_seed(60427)
    for (site in c("ATAT", "GATC", "CATG")) {
        seqs <- vapply(1:6, function(i) paste(sample(c("A", "C", "G", "T", "N", "a", "t", "c", "g"), 1500, TRUE), collapse = ""), "")
        seqs <- c(seqs, paste0(site, "ATATATATATAT", site), "ACG", paste0("C", site), site)
        names(seqs) <- c("chr2", "chr1", "contig_1", "7", "scaffold_chr3", "chr10", "chrZ", "tiny", "chrY", "chrW")
        root <- make_seq_db(seqs)
        with_mocked_bindings(
            gdb.install_redb(root, site),
            .redb_max_frag = function() 300,
            .package = "misha"
        )
        dir <- file.path(root, "seq", "redb")
        chroms <- as.character(gintervals.all()$chrom)
        expect_setequal(chroms, names(seqs))
        want <- frags_by_hand(seqs[chroms], site, 300)
        expect_gt(length(want), 10)
        expect_identical(readLines(file.path(dir, paste0(site, ".frags_cont"))), want)
        flen <- utils::read.delim(file.path(dir, paste0(site, "_flen")))
        expect_true(all(flen$chrom %in% names(seqs)))
        got <- gextract(paste0("redb.", site, "_flen"), gintervals.all(), colnames = "flen")
        expect_equal(got$flen, flen$flen)
        expect_equal(got$start, flen$start)
    }
})

test_that("without a mappability there are no _map files and tracks; a number is the value of all fragments", {
    root <- make_redb_db("indexed")
    gdb.install_redb(root, "AAGCTT")
    dir <- file.path(root, "seq", "redb")
    expect_equal(sort(list.files(dir)), sort(grep("_map$", redb_files("AAGCTT"), value = TRUE, invert = TRUE)))
    expect_setequal(gtrack.ls("^redb"), grep("_map$", redb_tracks("AAGCTT"), value = TRUE, invert = TRUE))

    # another enzyme beside it
    n <- gdb.install_redb(root, "GATC", mapab_track = 5)
    expect_length(list.files(dir), 7 + 9)
    expect_equal(utils::read.delim(file.path(dir, "GATC_map"))$redb.GATC_map, rep(5, n))
    expect_equal(gextract("redb.GATC_map", gintervals.all())$redb.GATC_map, rep(5, n))
})

test_that("mapab_track takes a track expression", {
    root <- make_redb_db("indexed")
    gdb.install_redb(root, "GATC", mapab_track = "mapab * 2")
    single <- utils::read.delim(redb_fixture("GATC", "GATC_map.gz"))$redb.GATC_map
    expect_equal(gextract("redb.GATC_map", gintervals.all())$redb.GATC_map, single * 2, tolerance = 1e-6)

    gvtrack.create("mapab_max", "mapab", "max")
    withr::defer(gvtrack.rm("mapab_max"))
    gdb.install_redb(root, "AAGCTT", mapab_track = "mapab_max")
    frags <- gextract("redb.AAGCTT_map", gintervals.all())
    expect_equal(frags$redb.AAGCTT_map, gextract("mapab_max", frags, iterator = frags)$mapab_max, tolerance = 1e-6)
})

test_that("existing files or tracks are refused, or replaced as a whole with overwrite", {
    root <- make_redb_db("indexed")
    dir <- file.path(root, "seq", "redb")
    gdb.install_redb(root, "GATC", mapab_track = "mapab")
    before <- dir_state(root)
    expect_error(gdb.install_redb(root, "GATC"), "GATC.frags, .*; overwrite = TRUE")
    expect_error(gdb.install_redb(root, "GATC", redb_dir = withr::local_tempdir()), "existing ones .tracks redb.GATC_flen")
    expect_equal(dir_state(root), before)

    writeLines("old", file.path(dir, "GATC.frags"))
    writeLines("another enzyme", file.path(dir, "CATG.frags"))
    n <- gdb.install_redb(root, "GATC", overwrite = TRUE)
    expect_length(readLines(file.path(dir, "GATC.frags")), n)
    expect_equal(readLines(file.path(dir, "CATG.frags")), "another enzyme")
    # the mappability was not asked for and stays
    expect_length(list.files(dir, all.files = TRUE, no.. = TRUE), 10)
    expect_setequal(gtrack.ls("^redb"), redb_tracks("GATC"))
    expect_no_match(gtrack.attr.get("redb.GATC_gc", "created.by"), "mapab")
    expect_match(gtrack.attr.get("redb.GATC_map", "created.by"), "mapab")
    gdb.reload(rescan = TRUE)
    expect_setequal(gtrack.ls("^redb"), redb_tracks("GATC"))
    expect_length(list.files(file.path(root, "tracks", "redb"), pattern = "tmp", all.files = TRUE), 0)
})

test_that("a run that fails leaves the database as it was", {
    root <- make_redb_db("indexed")
    before <- dir_state(root)
    new_dir <- file.path(withr::local_tempdir(), "a", "b")
    expect_error(gdb.install_redb(root, "GATC", mapab_track = "no_such_track"))
    expect_equal(dir_state(root), before)
    # no site in the genome
    expect_error(gdb.install_redb(root, "GCATGCGCATGC", redb_dir = new_dir), "no fragments")
    expect_equal(dir_state(root), before)
    expect_false(dir.exists(dirname(new_dir)))
    expect_equal(gtrack.ls(), "mapab")

    # a failure at every rename and at the registration of the tracks, over an existing set and over none
    rename <- .redb_rename
    register <- .redb_register_track
    for (overwrite in c(FALSE, TRUE)) {
        if (overwrite) {
            gdb.install_redb(root, "GATC", mapab_track = "mapab")
            before <- dir_state(root)
            values <- gextract("redb.GATC_map", gintervals.all())
        }
        tracks <- gtrack.ls()
        for (fail_at in if (overwrite) c(1, 9, 12, 15, 16, 24, 30, 31, 36) else c(1, 9, 10, 15, 16, 21)) {
            calls <- 0
            count <- function(f) {
                function(...) {
                    calls <<- calls + 1
                    if (calls == fail_at) stop("failed on purpose")
                    f(...)
                }
            }
            with_mocked_bindings(
                expect_error(gdb.install_redb(root, "GATC", mapab_track = 5, overwrite = overwrite), "on purpose"),
                .redb_rename = count(rename), .redb_register_track = count(register),
                .package = "misha"
            )
            expect_equal(dir_state(root), before, label = sprintf("overwrite %s, failure %d", overwrite, fail_at))
            expect_equal(gtrack.ls(), tracks)
        }
        if (overwrite) expect_equal(gextract("redb.GATC_map", gintervals.all()), values)
    }
    gdb.reload(rescan = TRUE)
    expect_length(gtrack.ls("^redb"), 6)
})

test_that("sites that are not one palindrome of A, C, G and T are refused", {
    root <- make_seq_db(c(chr1 = "ACGATCACGATCA"))
    expect_error(gdb.install_redb(root, "GANTC"), "IUPAC")
    expect_error(gdb.install_redb(root, "GATC,GANTC"), "IUPAC")
    expect_error(gdb.install_redb(root, c("GATC", "CATG")), "several enzymes")
    expect_error(gdb.install_redb(root, "GC"), "4 or more")
    expect_error(gdb.install_redb(root, "GGATG"), "reverse complement")
    expect_error(gdb.install_redb(root, NA_character_), "single recognition sequence")
    expect_error(gdb.install_redb(root), "Usage")
    expect_error(gdb.install_redb(root, "GATC", mapab_track = c("a", "b")), "mapab_track")
    expect_error(gdb.install_redb(root, "GATC", redb_dir = ""), "redb_dir")
    expect_false(dir.exists(file.path(root, "seq", "redb")))
})

test_that("the default directory is refused when seq is a link to another database", {
    root <- make_seq_db(c(chr1 = "ACGATCACGATCA"))
    linked <- file.path(withr::local_tempdir(), "linked")
    suppressMessages(gdb.create_linked(linked, root))
    expect_error(gdb.install_redb(linked, "GATC"), "redb_dir")
    expect_false(dir.exists(file.path(root, "seq", "redb")))
    expect_equal(gdb.install_redb(linked, "GATC", redb_dir = file.path(linked, "redb")), 2)
    expect_true(file.exists(file.path(linked, "redb", "GATC.frags")))
    expect_true(dir.exists(file.path(linked, "tracks", "redb", "GATC_gc.track")))

    # sequence files kept elsewhere, not in a database, are the database's own
    elsewhere <- file.path(withr::local_tempdir(), "seq")
    file.rename(file.path(root, "seq"), elsewhere)
    file.symlink(elsewhere, file.path(root, "seq"))
    expect_equal(gdb.install_redb(root, "GATC"), 2)
    expect_true(file.exists(file.path(elsewhere, "redb", "GATC.frags")))
})

test_that("a relative redb_dir is taken from the working directory", {
    root <- make_seq_db(c(chr1 = "ACGATCACGATCA"))
    dir <- withr::local_tempdir()
    withr::with_dir(dir, gdb.install_redb(root, "GATC", redb_dir = "frags"))
    expect_equal(readLines(file.path(dir, "frags", "GATC.frags")), c("0\t1\t2\t4", "1\t1\t4\t10"))
    # without a header, as the old scripts leave it
    expect_equal(readLines(file.path(dir, "frags", "feGATC_flen")), c("chr1\t2\t3\t2", "chr1\t3\t4\t2", "chr1\t4\t5\t6", "chr1\t9\t10\t6"))
})

test_that("gtrack.2d.import_contacts reads the fends", {
    root <- make_redb_db("indexed")
    gdb.install_redb(root, "GATC")
    fends <- file.path(root, "seq", "redb", "GATC.fends")
    ids <- utils::read.delim(fends)
    pairs <- ids[c(1, 20, 240, nrow(ids)), ]
    contacts <- withr::local_tempfile()
    utils::write.table(data.frame(fend1 = pairs$fend[c(1, 3)], fend2 = pairs$fend[c(2, 4)], count = c(3, 7)), contacts,
        sep = "\t", quote = FALSE, row.names = FALSE
    )
    gtrack.2d.import_contacts("hic", "", contacts, fends)
    got <- gextract("hic", gintervals.2d.all(), colnames = "n")
    got <- got[as.character(got$chrom1) <= as.character(got$chrom2) & (as.character(got$chrom1) != as.character(got$chrom2) | got$start1 <= got$start2), ]
    expect_setequal(got$n, c(3, 7))
    expect_setequal(c(got$start1, got$start2), pairs$coord)
})

test_that("a database with a seq/redb directory can be rescanned, converted and subset", {
    root <- make_redb_db("per-chromosome")
    gdb.install_redb(root, "GATC", mapab_track = "mapab")
    before <- gextract("redb.feGATC_map", gintervals.all())
    suppressMessages(gdb.convert_to_indexed(root, force = TRUE, convert_tracks = TRUE))
    gdb.init(root, rescan = TRUE)
    expect_equal(gextract("redb.feGATC_map", gintervals.all()), before)
    expect_length(list.files(file.path(root, "seq", "redb")), 9)
})

test_that("a FASTA genome gives the text files only", {
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "g.fa")
    writeLines(c(">chr1", "ACGATCACGATCA"), fasta)
    writeLines("chr1\t13\t6\t13\t14", paste0(fasta, ".fai"))
    expect_error(gdb.install_redb(fasta, "GATC"), "redb_dir")
    out <- file.path(dir, "out")
    expect_warning(n <- gdb.install_redb(fasta, "GATC", mapab_track = 5, redb_dir = out), "no redb tracks were created")
    expect_equal(n, 2)
    expect_equal(sort(list.files(out, all.files = TRUE, no.. = TRUE)), sort(redb_files("GATC")))
    expect_equal(readLines(file.path(out, "GATC_map")), c("chrom\tstart\tend\tredb.GATC_map", "chr1\t2\t4\t5", "chr1\t4\t10\t5"))
    expect_length(gtrack.ls("redb"), 0)
    expect_error(gdb.install_redb(fasta, "GATC", redb_dir = out), "overwrite = TRUE")
})

test_that("a sequence shorter than chrom_sizes.txt says is used as it is, with a warning", {
    dir <- withr::local_tempdir()
    fasta <- file.path(dir, "chr1.fa")
    writeLines(c(">chr1", "ACGATCACGATCA"), fasta)
    root <- file.path(dir, "db")
    suppressMessages(gdb.create(root, fasta, format = "per-chromosome"))
    writeLines("chr1\t20", file.path(root, "chrom_sizes.txt"))
    expect_warning(n <- gdb.install_redb(root, "GATC"), "chr1 has 13 bases, while chrom_sizes.txt says 20")
    expect_equal(n, 2)
    expect_equal(gextract("redb.GATC_flen", gintervals.all())$end, c(4, 10))
})
