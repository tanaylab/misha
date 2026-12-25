# gtrack.2d.import_cool: the rectangles of the track against the pixels of the file, for files that
# gtrack.2d.export_cool and hdf5r (here) write.

skip_if_not_installed("hdf5r")

NAME <- "cool_in"
SRC <- "cool_src"
COLS <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2")

import_cool <- function(...) suppressMessages(gtrack.2d.import_cool(NAME, "x", ...))
remove <- function() gtrack.rm(NAME, force = TRUE)

local_examples <- function(env = parent.frame()) {
    local_db_state(env = env)
    gdb.init_examples()
    withr::local_seed(60427, .local_envir = env)
}

db_lengths <- function() {
    genome <- gintervals.all()
    stats::setNames(genome$end, as.character(genome$chrom))
}

# The bin table of chromosomes given as c(name = length)
make_bins <- function(lengths, binsize) {
    n <- ceiling(lengths / binsize)
    start <- unlist(lapply(n, function(k) (seq_len(k) - 1) * binsize), use.names = FALSE)
    data.frame(
        chrom = rep(seq_along(lengths) - 1, n), start = start,
        end = pmin(start + binsize, rep(unname(lengths), n))
    )
}

# Bin ids are 0-based, as in the file. attrs: a named list of the values of a divisive_weights attribute.
write_cool <- function(lengths, bins, bin1, bin2, count, mode = "symmetric-upper", binsize = NULL, columns = list(),
                       resolution = NULL, file = withr::local_tempfile(fileext = ".cool", .local_envir = parent.frame()),
                       attrs = list()) {
    h5 <- hdf5r::H5File$new(file, "a")
    on.exit(h5$close_all())
    group <- h5
    if (!is.null(resolution)) {
        if (!h5$exists("resolutions")) h5$create_group("resolutions")
        group <- h5[["resolutions"]]$create_group(resolution)
    }
    for (table in c("chroms", "bins", "pixels")) group$create_group(table)
    write <- function(name, values, type) {
        dset <- group$create_dataset(name,
            dtype = type, space = hdf5r::H5S$new("simple", dims = length(values), maxdims = max(length(values), 1)),
            chunk_dims = max(length(values), 1)
        )
        if (length(values)) {
            space <- dset$get_space()
            space$select_hyperslab(start = 1, count = length(values))
            dset$write_low_level(as.double(values), file_space = space, mem_type = hdf5r::h5types$H5T_NATIVE_DOUBLE)
        }
    }
    group[["chroms"]][["name"]] <- names(lengths)
    write("chroms/length", lengths, hdf5r::h5types$H5T_STD_I32LE)
    write("bins/chrom", bins$chrom, hdf5r::h5types$H5T_STD_I32LE)
    write("bins/start", bins$start, hdf5r::h5types$H5T_STD_I32LE)
    write("bins/end", bins$end, hdf5r::h5types$H5T_STD_I32LE)
    for (name in names(columns)) write(paste0("bins/", name), columns[[name]], hdf5r::h5types$H5T_IEEE_F64LE)
    for (name in names(attrs)) hdf5r::h5attr(group[[paste0("bins/", name)]], "divisive_weights") <- attrs[[name]]
    write("pixels/bin1_id", bin1, hdf5r::h5types$H5T_STD_I64LE)
    write("pixels/bin2_id", bin2, hdf5r::h5types$H5T_STD_I64LE)
    write("pixels/count", count, if (all(count == floor(count), na.rm = TRUE) && !anyNA(count)) hdf5r::h5types$H5T_STD_I32LE else hdf5r::h5types$H5T_IEEE_F64LE)
    hdf5r::h5attr(group, "storage-mode") <- mode
    hdf5r::h5attr(group, "bin-size") <- if (is.null(binsize)) "null" else as.integer(binsize)
    file
}

random_pixels <- function(nbins, n) {
    b <- matrix(sample.int(nbins, 2 * n, replace = TRUE) - 1, ncol = 2)
    b <- unique(cbind(pmin(b[, 1], b[, 2]), pmax(b[, 1], b[, 2])))
    b <- b[order(b[, 1], b[, 2]), ]
    list(bin1 = b[, 1], bin2 = b[, 2], count = sample.int(1000, nrow(b), replace = TRUE))
}

sort_rects <- function(df) {
    df <- df[do.call(order, c(unname(as.list(df[COLS])), method = "radix")), c(COLS, "value")]
    rownames(df) <- NULL
    df
}

# The rectangles that the pixels give, off-diagonal ones mirrored. chroms: the database's names of the
# chromosomes of the file.
expected <- function(chroms, bins, bin1, bin2, value, symmetric = TRUE) {
    if (symmetric) {
        off <- bin1 != bin2
        b <- list(c(bin1, bin2[off]) + 1, c(bin2, bin1[off]) + 1)
        value <- c(value, value[off])
    } else {
        b <- list(bin1 + 1, bin2 + 1)
    }
    sort_rects(data.frame(
        chrom1 = chroms[bins$chrom[b[[1]]] + 1], start1 = bins$start[b[[1]]], end1 = bins$end[b[[1]]],
        chrom2 = chroms[bins$chrom[b[[2]]] + 1], start2 = bins$start[b[[2]]], end2 = bins$end[b[[2]]], value = value
    ))
}

track_rects <- function(track = NAME) {
    r <- gextract(track, gintervals.2d.all(), colnames = "value")
    r$chrom1 <- as.character(r$chrom1)
    r$chrom2 <- as.character(r$chrom2)
    sort_rects(r)
}

expect_track <- function(want, tolerance = 1e-6) {
    got <- track_rects()
    expect_gt(nrow(got), 0)
    expect_equal(got[COLS], want[COLS])
    expect_equal(got$value, want$value, tolerance = tolerance)
}

track_files <- function() {
    dir <- gtrack.info(NAME)$path %||% .track_dir(NAME)
    files <- list.files(dir)
    stats::setNames(lapply(file.path(dir, files), function(f) readBin(f, "raw", file.size(f))), files)
}

contacts_track <- function(value, n = 4000) {
    sizes <- db_lengths()
    c1 <- sample(names(sizes), n, replace = TRUE)
    c2 <- ifelse(runif(n) < 0.6, c1, sample(names(sizes), n, replace = TRUE))
    x <- floor(runif(n) * sizes[c1])
    y <- floor(runif(n) * sizes[c2])
    y <- ifelse(c1 == c2 & runif(n) < 0.7, pmax(x - sample.int(9000, n, replace = TRUE), 0), y)
    f <- withr::local_tempfile()
    withr::local_options(scipen = 100) # (write.table() writes 1e+05 otherwise)
    write.table(data.frame(
        chrom1 = c1, start1 = x, end1 = x + 1, chrom2 = c2, start2 = y, end2 = y + 1, value = value(n)
    ), f, sep = "\t", quote = FALSE, row.names = FALSE)
    suppressMessages(gtrack.2d.import_contacts(SRC, "", f))
}

test_that("a track exported to a cooler file and imported is its matrix", {
    local_examples()
    contacts_track(function(n) sample.int(3, n, replace = TRUE))
    src <- gextract(SRC, gintervals.2d.all(), colnames = "value")
    gvtrack.create("ws", SRC, "weighted.sum")
    for (binsize in c(1000, 7000, 50000)) {
        f <- withr::local_tempfile(fileext = ".cool")
        gtrack.2d.export_cool(SRC, f, binsize)
        import_cool(f)
        info <- gtrack.info(NAME)
        expect_equal(info$type, "rectangles")
        want <- gextract("ws", gintervals.2d.all(), iterator = c(binsize, binsize), colnames = "value")
        want <- want[!is.na(want$value), ]
        want$chrom1 <- as.character(want$chrom1)
        want$chrom2 <- as.character(want$chrom2)
        # the source holds a contact inside a diagonal pixel twice, the file counts it once
        on_diagonal <- function(r) r$chrom1 == r$chrom2 & r$start1 == r$start2
        got <- track_rects()
        expect_equal(got[!on_diagonal(got), ], sort_rects(want[!on_diagonal(want), ]), ignore_attr = "row.names")
        expect_equal(sum(on_diagonal(got)), sum(on_diagonal(want)))
        in_diagonal <- as.character(src$chrom1) == as.character(src$chrom2) &
            src$start1 %/% binsize == src$start2 %/% binsize & src$start1 <= src$start2
        expect_equal(sum(got$value[on_diagonal(got)]), sum(src$value[in_diagonal]))
        remove()
    }
})

test_that("a resolution of an .mcool file with fractional values is imported", {
    local_examples()
    contacts_track(function(n) round(runif(n) + 0.01, 3) * 10)
    f <- withr::local_tempfile(fileext = ".mcool")
    gtrack.2d.export_cool(SRC, f, c(1000, 100000))
    suppressMessages(gtrack.2d.import_cool(NAME, "matrix", f, binsize = 1e5))
    h5 <- hdf5r::H5File$new(f, "r")
    px <- lapply(c("bin1_id", "bin2_id", "count"), function(name) as.numeric(h5[["resolutions/100000/pixels"]][[name]][]))
    h5$close_all()
    lengths <- db_lengths()
    expect_track(expected(names(lengths), make_bins(lengths, 1e5), px[[1]], px[[2]], px[[3]]))
    expect_equal(
        gtrack.attr.get(NAME, "created.by"),
        sprintf("gtrack.2d.import_cool(\"%s\", description, \"%s\", binsize = 100000)", NAME, f)
    )
    expect_equal(gtrack.attr.get(NAME, "description"), "matrix")
})

test_that("the parts the pixels are read in, processes and subtrees do not change the track", {
    local_examples()
    lengths <- db_lengths()
    bins <- make_bins(lengths, 7000)
    px <- random_pixels(nrow(bins), 6000)
    f <- write_cool(lengths, bins, px$bin1, px$bin2, px$count, binsize = 7000)
    want <- expected(names(lengths), bins, px$bin1, px$bin2, px$count)
    import_cool(f)
    expect_track(want)
    files <- track_files()
    expect_length(files, length(lengths)^2)
    remove()

    local({
        local_mocked_bindings(.gcool_part_pixels = function() 77, .package = "misha")
        withr::local_options(gmultitasking = FALSE)
        import_cool(f)
        expect_identical(track_files(), files)
        remove()
    })

    # several subtrees, whose borders cut bins
    split <- lapply(c(FALSE, TRUE), function(multitasking) {
        withr::with_options(list(gmultitasking = multitasking, gmax.data.size = 50), import_cool(f))
        res <- track_files()
        expect_track(want)
        # the statistics of the tree, through the subtrees
        gvtrack.create("a", NAME, "avg")
        r <- gextract("a", gintervals.2d(names(lengths)[1], 0, -1, names(lengths)[2], 0, -1), iterator = c(35000, 35000), colnames = "a")
        w <- want[want$chrom1 == names(lengths)[1] & want$chrom2 == names(lengths)[2], ]
        ref <- vapply(seq_len(nrow(r)), function(i) {
            area <- pmax(pmin(w$end1, r$end1[i]) - pmax(w$start1, r$start1[i]), 0) *
                pmax(pmin(w$end2, r$end2[i]) - pmax(w$start2, r$start2[i]), 0)
            sum(area * w$value) / sum(area)
        }, numeric(1))
        expect_equal(r$a, ref, tolerance = 1e-5)
        gvtrack.rm("a")
        remove()
        res
    })
    expect_identical(split[[1]], split[[2]])
    expect_named(split[[1]], names(files))
    expect_false(identical(split[[1]], files))
})

test_that("weighted.sum over whole bins is the sum of their counts times binsize^2, and avg over a pixel its count", {
    local_examples()
    lengths <- db_lengths()
    f <- write_cool(lengths, make_bins(lengths, 1000), c(0, 0, 2), c(1, 3, 2), c(5, 7, 11), binsize = 1000)
    import_cool(f)
    gvtrack.create("ws", NAME, "weighted.sum")
    gvtrack.create("a", NAME, "avg")
    chrom <- names(lengths)[1]
    r <- gextract("ws", gintervals.2d(chrom, 0, 4000, chrom, 0, 4000), iterator = c(4000, 4000), colnames = "ws")
    expect_equal(r$ws / 1000^2, 5 * 2 + 7 * 2 + 11)
    r <- gextract("a", gintervals.2d(chrom, 200, 300, chrom, 3100, 3900), iterator = c(1000, 1000), colnames = "a")
    expect_equal(r$a, 7)
})

test_that("binsize chooses the resolution of an .mcool file", {
    local_examples()
    lengths <- db_lengths()
    f <- withr::local_tempfile(fileext = ".mcool")
    write_cool(lengths, make_bins(lengths, 5000), 0, 1, 2, binsize = 5000, resolution = "5000", file = f)
    write_cool(lengths, make_bins(lengths, 1e5), 0, 1, 1, binsize = 1e5, resolution = "100000", file = f)
    expect_error(import_cool(f), "several resolutions.*binsize \\(5000, 100000\\)")
    expect_error(import_cool(f, binsize = 2000), "no resolution of 2000 bp; its resolutions are 5000, 100000")
    import_cool(f, binsize = 5000L)
    got <- track_rects()
    expect_equal(got$value, c(2, 2))
    expect_equal(got$end1, c(5000, 10000))
    remove()

    one <- withr::local_tempfile(fileext = ".mcool")
    write_cool(lengths, make_bins(lengths, 1000), 0, 1, 3, binsize = 1000, resolution = "1000", file = one)
    import_cool(one)
    expect_equal(track_rects()$value, c(3, 3))
    remove()

    single <- write_cool(lengths, make_bins(lengths, 1000), 0, 1, 3, binsize = 1000)
    expect_error(import_cool(single, binsize = 5000), "of 1000 bp, not of 5000 bp")
    import_cool(single, binsize = 1000)
    expect_equal(track_rects()$value, c(3, 3))
})

test_that("balanced values are count x weight x weight, or divided by the weights that divide", {
    local_examples()
    lengths <- db_lengths()
    bins <- make_bins(lengths, 10000)
    px <- random_pixels(nrow(bins), 2000)
    weight <- runif(nrow(bins)) + 0.5
    weight[sample.int(nrow(bins), 8)] <- NaN
    kr <- 1 / weight
    kr[6] <- 0
    f <- write_cool(lengths, bins, px$bin1, px$bin2, px$count,
        binsize = 10000,
        columns = list(weight = weight, KR = kr, mine = weight * 2, SCALE = 1 / weight, VC = weight, VC_SQRT = 1 / weight),
        # as hictk convert marks its columns
        attrs = list(SCALE = TRUE, VC = 0L)
    )
    kr_weight <- replace(weight, 6, NaN)
    cases <- list(
        list(TRUE, weight), list("weight", weight), list("mine", weight * 2), list("SCALE", weight), list("VC", weight),
        list("VC_SQRT", weight), list("KR", kr_weight)
    )
    for (case in cases) {
        value <- px$count * case[[2]][px$bin1 + 1] * case[[2]][px$bin2 + 1]
        keep <- !is.na(value)
        expect_true(any(keep) && !all(keep))
        import_cool(f, balance = case[[1]])
        expect_track(expected(names(lengths), bins, px$bin1[keep], px$bin2[keep], value[keep]))
        expect_match(gtrack.attr.get(NAME, "created.by"), sprintf("balance = %s\\)", deparse(case[[1]])))
        remove()
    }
    import_cool(f)
    expect_track(expected(names(lengths), bins, px$bin1, px$bin2, px$count))
    remove()
    expect_error(import_cool(f, balance = "ICE"), "no ICE column of balancing.* other columns are KR, SCALE, VC, VC_SQRT, mine")
    plain <- write_cool(lengths, bins, px$bin1, px$bin2, px$count, binsize = 10000)
    expect_error(import_cool(plain, balance = TRUE), "run cooler balance")
})

test_that("names are resolved through the aliases, and unknown chromosomes are refused or skipped", {
    local_examples()
    db <- db_lengths()
    lengths <- c(X = db[["chrX"]], chrUn_1 = 30000, chr2 = db[["chr2"]], `7` = 30000, `1` = db[["chr1"]])
    bins <- make_bins(lengths, 5000)
    px <- random_pixels(nrow(bins), 3000)
    f <- write_cool(lengths, bins, px$bin1, px$bin2, px$count, binsize = 5000)
    expect_error(import_cool(f), "2 chromosome\\(s\\) of .* chrUn_1, 7\\. .*skip_unknown_chroms = TRUE")
    expect_false(gtrack.exists(NAME))
    expect_warning(
        import_cool(f, skip_unknown_chroms = TRUE),
        "2 chromosome name\\(s\\).*skipped, among them primary chromosome\\(s\\): 7"
    )
    known <- !(bins$chrom %in% c(1, 3))
    keep <- known[px$bin1 + 1] & known[px$bin2 + 1]
    expect_track(expected(c("chrX", NA, "chr2", NA, "chr1"), bins, px$bin1[keep], px$bin2[keep], px$count[keep]))
    remove()

    many <- c(db["chr1"], stats::setNames(rep(1000, 60), paste0("scaf", 1:60)))
    f <- write_cool(many, make_bins(many, 5000), 0, 1, 1, binsize = 5000)
    expect_error(import_cool(f), "^60 chromosome\\(s\\) of .* scaf1, scaf2, .*, scaf50 \\(and 10 more\\)\\.")
    other <- c(scaf1 = 10000, scaf2 = 10000)
    f <- write_cool(other, make_bins(other, 5000), 0, 1, 1, binsize = 5000)
    expect_error(import_cool(f, skip_unknown_chroms = TRUE), "None of the chromosome names")
    twice <- c(`1` = db[["chr1"]], chr1 = db[["chr1"]])
    f <- write_cool(twice, make_bins(twice, 5000), 0, 1, 1, binsize = 5000)
    expect_error(import_cool(f), "1 and chr1 .* are both chromosome chr1")
})

test_that("names are resolved through chrom_aliases.tsv", {
    local_examples()
    writeLines(c("canonical\talias\tsource", "chr1\tNC_1\tx", "chr2\tNC_2\tx"), file.path(.misha$GROOT, "chrom_aliases.tsv"))
    gdb.init(.misha$GROOT, rescan = TRUE)
    lengths <- stats::setNames(db_lengths()[c("chr2", "chr1")], c("NC_2", "NC_1"))
    bins <- make_bins(lengths, 1000)
    f <- write_cool(lengths, bins, 3, sum(bins$chrom == 0) + 5, 4, binsize = 1000)
    import_cool(f)
    expect_equal(track_rects(), data.frame(
        chrom1 = c("chr1", "chr2"), start1 = c(5000, 3000), end1 = c(6000, 4000),
        chrom2 = c("chr2", "chr1"), start2 = c(3000, 5000), end2 = c(4000, 6000), value = 4
    ))
})

test_that("another chromosome size is a warning, and a pixel past the end of the chromosome an error", {
    local_examples()
    lengths <- db_lengths() + 3000
    bins <- make_bins(lengths, 1000)
    f <- write_cool(lengths, bins, 0, 1, 1, binsize = 1000)
    expect_warning(import_cool(f), "other chromosome sizes .* chr1 \\(503000 bp in the file, 500000 in the database\\)")
    remove()
    f <- write_cool(lengths, bins, 0, 501, 1, binsize = 1000)
    expect_error(
        suppressWarnings(import_cool(f)),
        "\\.cool: .*The bin \\(chr1, 501000, 502000\\) .* exceeds .* 500000"
    )
    expect_false(gtrack.exists(NAME))
})

test_that("a square matrix is not mirrored, and bins may differ in size", {
    local_examples()
    lengths <- db_lengths()
    bins <- make_bins(lengths, 1000)
    n1 <- sum(bins$chrom == 0)
    f <- write_cool(lengths, bins, c(0, 5, n1 + 3), c(5, 0, 2), 1:3, mode = "square", binsize = 1000)
    import_cool(f)
    expect_track(expected(names(lengths), bins, c(0, 5, n1 + 3), c(5, 0, 2), 1:3, symmetric = FALSE))
    remove()

    bins <- do.call(rbind, lapply(seq_along(lengths), function(i) {
        data.frame(chrom = i - 1, start = c(0, 137, 2000, 2001), end = c(137, 2000, 2001, lengths[[i]]))
    }))
    px <- which(upper.tri(diag(nrow(bins)), diag = TRUE), arr.ind = TRUE) - 1
    f <- write_cool(lengths, bins, px[, 1], px[, 2], seq_len(nrow(px)))
    import_cool(f)
    expect_track(expected(names(lengths), bins, px[, 1], px[, 2], seq_len(nrow(px))))
    expect_no_match(gtrack.attr.get(NAME, "created.by"), "binsize")
    remove()
    expect_error(import_cool(f, binsize = 1000), "not of one size")
})

test_that("zero and NaN pixels are not stored, and a file with no other is an error", {
    local_examples()
    lengths <- db_lengths()
    bins <- make_bins(lengths, 1000)
    f <- write_cool(lengths, bins, c(0, 0, 1), c(0, 1, 1), c(0, NaN, 2.5), binsize = 1000)
    import_cool(f)
    expect_equal(track_rects()$value, 2.5)
    remove()
    for (px in list(list(numeric(0), numeric(0), numeric(0)), list(0, 1, 0))) {
        f <- write_cool(lengths, bins, px[[1]], px[[2]], px[[3]], binsize = 1000)
        expect_error(import_cool(f), "No non-zero pixel")
        expect_false(gtrack.exists(NAME))
    }
})

test_that("invalid files and arguments are errors that leave no track", {
    local_examples()
    lengths <- db_lengths()
    bins <- make_bins(lengths, 1000)
    before <- list.files(file.path(.misha$GROOT, "tracks"), all.files = TRUE)
    expect_error(import_cool("no_such.cool"), "File not found")
    expect_error(import_cool(tempdir()), "File not found")
    text <- withr::local_tempfile(lines = "not hdf5")
    expect_error(import_cool(text), "not an HDF5 file")
    f <- withr::local_tempfile()
    h5 <- hdf5r::H5File$new(f, "w")
    h5[["x"]] <- 1
    h5$close_all()
    expect_error(import_cool(f), "not a cooler file")
    f <- write_cool(lengths, bins, 3, 4, 1, binsize = 1000)
    h5 <- hdf5r::H5File$new(f, "a")
    h5$link_delete("pixels/count")
    h5$close_all()
    expect_error(import_cool(f), "it has no pixels/count")
    expect_error(import_cool(write_cool(lengths, bins, 0, nrow(bins), 1, binsize = 1000)), "names bins")
    expect_error(import_cool(write_cool(lengths, bins, c(3, 3), c(4, 4), 1:2, binsize = 1000)), "intersects existing")
    expect_error(import_cool(write_cool(lengths, bins, c(3, 3), 4, 1:2, binsize = 1000)), "differ in length")
    bad <- bins
    bad$chrom[1] <- 7
    expect_error(import_cool(write_cool(lengths, bad, 3, 4, 1, binsize = 1000)), "bin table .* is not valid")

    ok <- write_cool(lengths, bins, 3, 4, 1, binsize = 1000)
    expect_error(gtrack.2d.import_cool(NAME, "x"), "Usage")
    expect_error(import_cool(5), "file")
    for (balance in list(c(TRUE, TRUE), NA, 1, NULL, "")) expect_error(import_cool(ok, balance = balance), "balance")
    for (skip in list(NA, "yes", NULL)) expect_error(import_cool(ok, skip_unknown_chroms = skip), "skip_unknown_chroms")
    for (binsize in list(0, 1.5, "1000", NA, c(1000, 2000))) expect_error(import_cool(ok, binsize = binsize), "binsize")
    local({
        local_mocked_bindings(.gcool_has_hdf5r = function() FALSE, .package = "misha")
        expect_error(import_cool(ok), "install.packages(\"hdf5r\")", fixed = TRUE)
    })
    expect_false(gtrack.exists(NAME))
    left <- setdiff(list.files(file.path(.misha$GROOT, "tracks"), all.files = TRUE), before)
    expect_length(grep("trash", left, value = TRUE, invert = TRUE), 0)
    import_cool(ok)
    expect_error(import_cool(ok), "already exists")
})

test_that("the track of an indexed database is indexed", {
    local_examples()
    suppressMessages(gdb.convert_to_indexed(.misha$GROOT, force = TRUE))
    gdb.init(.misha$GROOT, rescan = TRUE)
    lengths <- db_lengths()
    bins <- make_bins(lengths, 5000)
    px <- random_pixels(nrow(bins), 1000)
    f <- write_cool(lengths, bins, px$bin1, px$bin2, px$count, binsize = 5000)
    import_cool(f)
    expect_equal(gtrack.info(NAME)$format, "indexed")
    expect_track(expected(names(lengths), bins, px$bin1, px$bin2, px$count))
})
