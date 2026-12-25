# gtrack.2d.export_cool: every pixel against gextract of a weighted.sum virtual track at the same bin
# size (the upper triangle by band = c(-L, 1) on a chromosome with itself), against a binning of the
# source contacts in R, and the layout of the cooler format, read here with hdf5r.

skip_if_not_installed("hdf5r")

TRACKS <- c("cool_a", "cool_b", "cool_c")

make_track <- function(name, df, contacts = TRUE) {
    f <- tempfile(fileext = ".tsv")
    on.exit(unlink(f))
    withr::local_options(scipen = 100) # (write.table() writes 1e+05 otherwise)
    write.table(df, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NaN")
    suppressMessages(if (contacts) gtrack.2d.import_contacts(name, "", f) else gtrack.2d.import(name, "", f))
}

points_df <- function(chrom1, x, chrom2, y, value) {
    data.frame(chrom1, start1 = x, end1 = x + 1, chrom2, start2 = y, end2 = y + 1, value)
}

# Random contacts on every chromosome pair, mostly short-range cis, a few on the diagonal and at the
# chromosome ends
random_contacts <- function(n, value) {
    genome <- gintervals.all()
    sizes <- stats::setNames(genome$end, as.character(genome$chrom))
    c1 <- sample(names(sizes), n, replace = TRUE)
    c2 <- ifelse(runif(n) < 0.6, c1, sample(names(sizes), n, replace = TRUE))
    x <- floor(runif(n) * sizes[c1])
    y <- floor(runif(n) * sizes[c2])
    near <- pmin(pmax(x + sample(-30000:30000, n, replace = TRUE), 0), sizes[c2] - 1)
    y <- ifelse(c1 == c2, near, y)
    k <- seq_len(n %/% 20)
    y[k] <- ifelse(c1[k] == c2[k], x[k], y[k])
    k <- k + length(k)
    x[k] <- sizes[c1[k]] - 1
    y[k] <- sizes[c2[k]] - sample(5, length(k), replace = TRUE)
    points_df(c1, unname(x), c2, unname(y), value)
}

# The example database with three tracks: whole values (contacts), values with fractions, and a track
# of gtrack.2d.import, not mirrored: points on both sides of the diagonal and of the chromosome pairs,
# some of them NaN. Returns the contacts of the first.
cool_db <- function(env = parent.frame()) {
    local_db_state(env = env)
    gdb.init_examples()
    withr::local_seed(60427)
    a <- random_contacts(1500, sample(3, 1500, replace = TRUE))
    make_track(TRACKS[1], a)
    make_track(TRACKS[2], random_contacts(1000, round(runif(1000), 3) * 10 - 2))
    c <- random_contacts(500, ifelse(runif(500) < 0.1, NaN, sample(4, 500, replace = TRUE)))
    make_track(TRACKS[3], c[!duplicated(c[, c("chrom1", "start1", "chrom2", "start2")]), ], contacts = FALSE)
    a
}

chrom_offsets <- function(binsize) {
    c(0, cumsum(ceiling(gintervals.all()$end / binsize)))
}

# The pixels of the upper triangle at binsize: weighted.sum vtracks, summed over the tracks, a pixel
# kept when one of them is not NaN
reference <- function(tracks, binsize) {
    genome <- gintervals.all()
    chroms <- as.character(genome$chrom)
    offsets <- chrom_offsets(binsize)
    vtracks <- paste0("cool_ws", seq_along(tracks))
    for (i in seq_along(tracks)) gvtrack.create(vtracks[i], tracks[i], "weighted.sum")
    on.exit(for (v in vtracks) gvtrack.rm(v))
    parts <- list()
    for (i in seq_along(chroms)) {
        for (j in i:length(chroms)) {
            r <- gextract(vtracks, gintervals.2d(chroms[i], 0, -1, chroms[j], 0, -1),
                iterator = c(binsize, binsize), band = if (i == j) c(-2 * genome$end[i], 1)
            )
            values <- as.matrix(r[, vtracks, drop = FALSE])
            keep <- rowSums(!is.na(values)) > 0
            parts[[length(parts) + 1]] <- data.frame(
                bin1_id = offsets[i] + r$start1[keep] %/% binsize, bin2_id = offsets[j] + r$start2[keep] %/% binsize,
                count = rowSums(values[keep, , drop = FALSE], na.rm = TRUE)
            )
        }
    }
    ref <- do.call(rbind, parts)
    ref <- ref[order(ref$bin1_id, ref$bin2_id), ]
    rownames(ref) <- NULL
    ref
}

with_h5 <- function(file, fun) {
    h5 <- hdf5r::H5File$new(file, "r")
    on.exit(h5$close_all())
    fun(h5)
}

column <- function(group, name) {
    if (group[[name]]$dims == 0) numeric(0) else as.numeric(group[[name]][])
}

pixels <- function(group) {
    data.frame(
        bin1_id = column(group, "pixels/bin1_id"), bin2_id = column(group, "pixels/bin2_id"),
        count = column(group, "pixels/count")
    )
}

h5_type <- function(dset) dset$get_type()$to_text()

# The tables, indexes and attributes of a cooler group, as the cooler package writes them
expect_cooler <- function(group, binsize, tracks) {
    genome <- gintervals.all()
    chroms <- as.character(genome$chrom)
    offsets <- chrom_offsets(binsize)
    nbins <- diff(offsets)
    starts <- unlist(lapply(nbins, function(n) (seq_len(n) - 1) * binsize))
    expect_equal(group[["chroms/name"]][], chroms)
    expect_equal(column(group, "chroms/length"), genome$end)
    expect_equal(as.character(group[["bins/chrom"]][]), rep(chroms, nbins))
    expect_match(h5_type(group[["bins/chrom"]]), "H5T_ENUM.*H5T_STD_I32LE.*\"chr1\" +0;")
    expect_equal(column(group, "bins/start"), starts)
    expect_equal(column(group, "bins/end"), pmin(starts + binsize, rep(genome$end, nbins)))
    expect_equal(column(group, "indexes/chrom_offset"), offsets)
    px <- pixels(group)
    expect_true(all(px$bin1_id <= px$bin2_id))
    expect_true(all(diff(px$bin1_id * sum(nbins) + px$bin2_id) > 0))
    expect_equal(column(group, "indexes/bin1_offset"), findInterval(seq_len(sum(nbins) + 1) - 2, px$bin1_id))
    for (name in c("pixels/bin1_id", "pixels/bin2_id", "indexes/bin1_offset", "indexes/chrom_offset")) {
        expect_equal(h5_type(group[[name]]), "H5T_STD_I64LE")
    }
    for (name in c("chroms/length", "bins/start", "bins/end")) {
        expect_equal(h5_type(group[[name]]), "H5T_STD_I32LE")
    }

    attrs <- hdf5r::h5attributes(group)
    expect_equal(attrs$format, "HDF5::Cooler")
    expect_equal(as.numeric(attrs$`format-version`), 3)
    expect_equal(attrs$`bin-type`, "fixed")
    expect_equal(as.numeric(attrs$`bin-size`), binsize)
    expect_equal(attrs$`storage-mode`, "symmetric-upper")
    expect_equal(as.numeric(attrs$nbins), sum(nbins))
    expect_equal(as.numeric(attrs$nchroms), length(chroms))
    expect_equal(as.numeric(attrs$nnz), nrow(px))
    expect_equal(as.numeric(attrs$sum), sum(px$count))
    expect_equal(attrs$metadata, sprintf("{\"tracks\": [%s]}", paste0("\"", tracks, "\"", collapse = ", ")))
    expect_match(attrs$`generated-by`, "^misha-")
}

test_that("the pixels of a .cool file are the weighted.sum of each cell", {
    cool_db()
    f <- withr::local_tempfile(fileext = ".cool")
    for (tracks in list(TRACKS[1], TRACKS[2], TRACKS[3], TRACKS)) {
        for (binsize in c(5000, 7000, 50000)) {
            gtrack.2d.export_cool(tracks, f, binsize)
            with_h5(f, function(h5) {
                expect_equal(pixels(h5), reference(tracks, binsize), tolerance = 1e-6)
                expect_cooler(h5, binsize, tracks)
            })
        }
    }
})

test_that("an .mcool file holds each resolution as a .cool file does", {
    cool_db()
    sizes <- c(1000, 2000, 5000, 10000, 50000)
    f <- withr::local_tempfile(fileext = ".mcool")
    one <- withr::local_tempfile(fileext = ".cool")
    gtrack.2d.export_cool(TRACKS, f, c(50000, 1000, 10000, 2000, 5000, 1000))
    with_h5(f, function(h5) {
        attrs <- hdf5r::h5attributes(h5)
        expect_equal(attrs$format, "HDF5::MCOOL")
        expect_equal(as.numeric(attrs$`format-version`), 2)
        expect_equal(attrs$`bin-type`, "fixed")
        expect_equal(names(h5), "resolutions")
        expect_setequal(names(h5[["resolutions"]]), format(sizes, trim = TRUE, scientific = FALSE))
        for (binsize in sizes) {
            group <- h5[[sprintf("resolutions/%d", binsize)]]
            expect_cooler(group, binsize, TRACKS)
            gtrack.2d.export_cool(TRACKS, one, binsize)
            expect_equal(pixels(group), with_h5(one, pixels))
        }
    })
})

test_that("the strips the points are read in do not change the pixels", {
    cool_db()
    sizes <- c(1000, 3000, 7000, 21000, 100000)
    read_all <- function() {
        f <- withr::local_tempfile(fileext = ".mcool")
        gtrack.2d.export_cool(TRACKS, f, sizes)
        with_h5(f, function(h5) lapply(sizes, function(s) pixels(h5[[sprintf("resolutions/%d", s)]])))
    }
    whole <- read_all()
    local_mocked_bindings(.gcool_strip_points = function() 40, .package = "misha")
    expect_identical(read_all(), whole)
    expect_gt(nrow(whole[[1]]), 1000)
})

test_that("a contact is counted once", {
    src <- cool_db()
    chroms <- as.character(gintervals.all()$chrom)
    offsets <- chrom_offsets(5000)
    i1 <- match(src$chrom1, chroms)
    i2 <- match(src$chrom2, chroms)
    flip <- i1 > i2 | (i1 == i2 & src$start1 > src$start2)
    bin1 <- offsets[i1] + src$start1 %/% 5000
    bin2 <- offsets[i2] + src$start2 %/% 5000
    want <- stats::aggregate(
        list(count = src$value),
        list(bin1_id = ifelse(flip, bin2, bin1), bin2_id = ifelse(flip, bin1, bin2)), sum
    )
    want <- want[order(want$bin1_id, want$bin2_id), ]
    f <- withr::local_tempfile(fileext = ".cool")
    gtrack.2d.export_cool(TRACKS[1], f, 5000)
    expect_equal(with_h5(f, pixels), want, ignore_attr = TRUE)
})

test_that("points below the diagonal and NaN values are not read", {
    local_db_state()
    gdb.init_examples()
    make_track("cool_rule", points_df(
        c("chr1", "chr1", "chr1", "chr1", "chr1", "chr2", "chr1"), c(100, 5000, 300, 700, 900, 2500, 1500),
        c("chr1", "chr1", "chr1", "chr1", "chr2", "chr1", "chr1"), c(5000, 100, 300, 200, 2500, 900, 1600),
        c(1, 10, 100, 20, 10000, 1000, NaN)
    ), contacts = FALSE)
    f <- withr::local_tempfile(fileext = ".cool")
    gtrack.2d.export_cool("cool_rule", f, 1000)
    expect_equal(with_h5(f, pixels), data.frame(bin1_id = c(0, 0, 0), bin2_id = c(0, 5, 502), count = c(100, 1, 10000)))
})

test_that("counts are int32, int64 past 2^31 - 1, and float64 with a fraction", {
    local_db_state()
    gdb.init_examples()
    f <- withr::local_tempfile(fileext = ".mcool")
    cases <- list(
        list(c(3, 4), "H5T_STD_I32LE"), list(c(1.5e9, 1.5e9), "H5T_STD_I64LE"),
        list(c(1, 0.25), "H5T_IEEE_F64LE"), list(c(-2, 2), "H5T_STD_I32LE")
    )
    for (case in cases) {
        make_track("cool_dtype", points_df("chr1", c(100, 200), "chr1", c(300, 400), case[[1]]))
        gtrack.2d.export_cool("cool_dtype", f, c(1000, 2000))
        with_h5(f, function(h5) {
            for (res in c("1000", "2000")) {
                group <- h5[["resolutions"]][[res]]
                expect_equal(h5_type(group[["pixels/count"]]), case[[2]])
                expect_equal(pixels(group)$count, sum(case[[1]]))
                expect_equal(as.numeric(hdf5r::h5attr(group, "sum")), sum(case[[1]]))
            }
        })
        gtrack.rm("cool_dtype", force = TRUE)
    }
})

test_that("tracks without points in the upper triangle give an empty file and a warning", {
    local_db_state()
    gdb.init_examples()
    make_track("cool_lower", points_df("chr1", 5000, "chr1", 100, 1), contacts = FALSE)
    f <- withr::local_tempfile(fileext = ".cool")
    expect_warning(gtrack.2d.export_cool("cool_lower", f, 1000), "no points")
    with_h5(f, function(h5) {
        expect_equal(as.numeric(hdf5r::h5attr(h5, "nnz")), 0)
        expect_equal(h5[["pixels/count"]]$dims, 0)
        expect_true(all(column(h5, "indexes/bin1_offset") == 0))
    })
})

test_that("chromosome names too many for an enumeration are given by their ids", {
    f <- withr::local_tempfile(fileext = ".cool")
    level <- .gcool_level(1000, rep(1000, 6000), NULL)
    level$group <- hdf5r::H5File$new(f, "w")
    .gcool_write_tables(level, sprintf("NW_%012d.1", 1:6000), rep(1000, 6000))
    expect_equal(as.numeric(level$group[["bins/chrom"]][]), 0:5999)
    expect_equal(hdf5r::h5attr(level$group[["bins/chrom"]], "enum_path"), "/chroms/name")
    level$group$close_all()
})

test_that("invalid arguments are errors", {
    cool_db()
    dir <- withr::local_tempdir()
    f <- file.path(dir, "x.cool")
    expect_error(gtrack.2d.export_cool(TRACKS[1], f), "Usage")
    expect_error(gtrack.2d.export_cool("rects_track", f, 1000), "points tracks")
    expect_error(gtrack.2d.export_cool("dense_track", f, 1000), "points tracks")
    expect_error(gtrack.2d.export_cool("no_such_track", f, 1000), "does not exist")
    expect_error(gtrack.2d.export_cool(character(0), f, 1000), "tracks")
    for (bad in list(0, -5, 1.5, TRUE, "1000", numeric(0), c(1000, NA))) {
        expect_error(gtrack.2d.export_cool(TRACKS[1], f, bad), "binsize")
    }
    expect_error(gtrack.2d.export_cool(TRACKS[1], f, c(1000, 2000)), "mcool")
    expect_error(gtrack.2d.export_cool(TRACKS[1], file.path(dir, "x.mcool"), c(1000, 2500)), "multiple of the smallest")
    expect_error(gtrack.2d.export_cool(TRACKS[1], file.path(dir, "no", "x.cool"), 1000), "does not exist")
    expect_error(gtrack.2d.export_cool(TRACKS[1], dir, 1000), "is a directory")
    expect_error(gtrack.2d.export_cool(TRACKS[1], 5, 1000), "file")
    expect_length(list.files(dir, all.files = TRUE, no.. = TRUE), 0)
    local_mocked_bindings(.gcool_has_hdf5r = function() FALSE, .package = "misha")
    expect_error(gtrack.2d.export_cool(TRACKS[1], f, 1000), "install.packages(\"hdf5r\")", fixed = TRUE)
})

test_that("an export that fails leaves the file already there", {
    cool_db()
    dir <- withr::local_tempdir()
    f <- file.path(dir, "keep.cool")
    writeLines("old", f)
    local({
        local_mocked_bindings(.gcool_finish_level = function(...) stop("interrupted"), .package = "misha")
        expect_error(gtrack.2d.export_cool(TRACKS, f, 1000), "interrupted")
    })
    expect_equal(readLines(f), "old")
    expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE), "keep.cool")
    gtrack.2d.export_cool(TRACKS, f, 1000)
    expect_equal(readBin(f, "raw", 4), as.raw(c(0x89, 0x48, 0x44, 0x46)))
    expect_equal(list.files(dir, all.files = TRUE, no.. = TRUE), "keep.cool")
})

test_that("an indexed track gives the pixels of its per-pair files", {
    cool_db()
    f <- withr::local_tempfile(fileext = ".cool")
    gtrack.2d.export_cool(TRACKS[1], f, 1000)
    pairs <- with_h5(f, pixels)
    suppressMessages(gtrack.2d.convert_to_indexed(TRACKS[1], remove.old = TRUE))
    gtrack.2d.export_cool(TRACKS[1], f, 1000)
    expect_identical(with_h5(f, pixels), pairs)
})
