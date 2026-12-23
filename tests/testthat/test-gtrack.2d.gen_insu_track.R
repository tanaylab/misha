# gtrack.2d.gen_insu_track against the values PyMisha computes from the same contacts
# (fixtures/insulation), and against the contacts of each window summed in R.

insulation_db <- function(env = parent.frame()) {
    local_db_state(env = env)
    gdb.init_examples()
    suppressMessages(gtrack.2d.import_contacts("contacts", "", test_path("fixtures/insulation/contacts.tsv")))
}

insulation <- function(tracks, scale, res, min_diag_d) {
    gtrack.2d.gen_insu_track(tracks, scale, res, min_diag_d, "insu_out")
    on.exit(gtrack.rm("insu_out", force = TRUE))
    r <- gextract("insu_out", gintervals.all(), iterator = res)
    r$chrom <- as.character(r$chrom)
    r[order(match(r$chrom, as.character(gintervals.all()$chrom)), r$start), ]
}

# misha stores the values as floats
as_float <- function(x) {
    readBin(writeBin(as.numeric(x), raw(), size = 4), "numeric", length(x), size = 4)
}

CASES <- list(
    contacts = list("contacts", 20000, 3000, 1000),
    contacts_rects = list(c("contacts", "rects_track"), 15000, 3000, 2000),
    rects = list("rects_track", 25000, 3000, 500)
)

test_that("the values are those of PyMisha", {
    insulation_db()
    expected <- read.delim(test_path("fixtures/insulation/pymisha.tsv"))
    for (case in names(CASES)) {
        got <- do.call(insulation, CASES[[case]])
        expect_equal(got[, c("chrom", "start", "end")], expected[, c("chrom", "start", "end")], ignore_attr = TRUE)
        expect_identical(got$insu_out, as_float(expected[[case]]), info = case)
        expect_gt(sum(!is.na(got$insu_out)), 30)
    }
    # no contact on chrX
    expect_true(all(is.nan(expected$contacts[expected$chrom == "chrX"])))
})

test_that("the values are log2(ins / (big + 10)) of the objects in the windows", {
    insulation_db()
    size <- gintervals.all()$end[1]
    for (case in CASES) {
        scale <- case[[2]]
        res <- case[[3]]
        min_diag_d <- case[[4]]
        got <- do.call(insulation, case)
        got <- got[got$chrom == "chr1" & got$start < 60000, ]
        objs <- do.call(rbind, lapply(case[[1]], function(track) {
            o <- gextract(track, gintervals.2d("chr1", 0, 120000, "chr1", 0, 120000))
            data.frame(x1 = o$start1, x2 = o$end1, y1 = o$start2, y2 = o$end2, v = o[[track]])
        }))
        # the area of [x1, x2) x [y1, y2) with min_diag_d < y - x <= 2 * scale, summed over x
        area <- function(x1, x2, y1, y2) {
            if (x1 >= x2 || y1 >= y2) {
                return(0)
            }
            x <- x1:(x2 - 1)
            sum(pmax(pmin(y2 - 1, x + 2 * scale) - pmax(y1, x + min_diag_d + 1) + 1, 0))
        }
        window <- function(x1, x2, y1, y2) {
            sum(objs$v * mapply(
                area, pmax(objs$x1, x1), pmin(objs$x2, x2), pmax(objs$y1, y1), pmin(objs$y2, y2)
            ))
        }
        expected <- vapply(seq_len(nrow(got)), function(i) {
            s <- got$start[i]
            e <- got$end[i]
            # the bin's square as the 2D iterator emits it, cut to a band that excludes its d2
            # diagonal: x < e - 1 and y >= s + 1, then shifted
            big <- window(max(s - scale, 0), min(e - 1 + scale, size), max(s + 1 - scale, 0), min(e + scale, size))
            ins <- window(max(s - scale, 0), e - 1, s + 1, min(e + scale, size))
            if (big == 0 || ins == 0) NaN else log2(ins / (big + 10))
        }, numeric(1))
        expect_equal(is.nan(got$insu_out), is.nan(expected))
        expect_equal(got$insu_out, expected, tolerance = 1e-6)
    }
})

test_that("one process and several write the same files", {
    insulation_db()
    files <- lapply(c(FALSE, TRUE), function(multitask) {
        withr::local_options(gmultitasking = multitask, gmax.processes = 2)
        gtrack.2d.gen_insu_track(c("contacts", "rects_track"), 20000, 1000, new_track = "insu_out")
        dir <- .track_dir("insu_out")
        names <- list.files(dir)
        res <- lapply(stats::setNames(names, names), function(f) unname(tools::md5sum(file.path(dir, f))))
        gtrack.rm("insu_out", force = TRUE)
        res
    })
    expect_identical(files[[1]], files[[2]])
})

test_that("the track is a Dense track with a description", {
    insulation_db()
    gtrack.2d.gen_insu_track("contacts", 2e4, 1e5, new_track = "insu_out")
    info <- gtrack.info("insu_out")
    expect_equal(info$type, "dense")
    expect_equal(info$bin.size, 100000)
    expect_equal(gtrack.attr.get("insu_out", "description"), "Insulation of contacts: scale 20000, res 100000, min_diag_d 1000")
    expect_equal(
        gtrack.attr.get("insu_out", "created.by"),
        "gtrack.2d.gen_insu_track(\"contacts\", 20000, 100000, min_diag_d = 1000, new_track = \"insu_out\", description)"
    )
    # the call of the copies' users: min_diag_d by name, the new track by position
    name <- "insu_copy"
    gtrack.2d.gen_insu_track("contacts", 20000, 1000, min_diag_d = 1000, name, description = "joint")
    expect_equal(gtrack.attr.get("insu_copy", "description"), "joint")
})

test_that("borders and domains of the track cover the genome", {
    insulation_db()
    gtrack.2d.gen_insu_track("contacts", 20000, 1000, new_track = "insu_out")
    thresh <- gquantiles("insu_out", 0.1)
    borders <- gtrack.2d.get_insu_borders("insu_out", thresh, iterator = 1000)
    domains <- gtrack.2d.get_insu_doms("insu_out", thresh, iterator = 1000)
    expect_gt(nrow(borders), 0)
    at <- gextract("insu_out", gintervals.all(), iterator = 1000)$insu_out
    at_thresh <- sum(at == thresh, na.rm = TRUE) * 1000
    expect_equal(sum(borders$end - borders$start) + sum(domains$end - domains$start) + at_thresh, sum(gintervals.all()$end))
})

test_that("indexed 2D tracks and indexed databases give the same values", {
    insulation_db()
    args <- CASES$contacts_rects
    expected <- do.call(insulation, args)
    for (track in args[[1]]) {
        suppressMessages(gtrack.2d.convert_to_indexed(track, remove.old = TRUE))
    }
    expect_identical(do.call(insulation, args), expected)

    root <- get("GROOT", envir = .misha)
    suppressMessages(gdb.convert_to_indexed(root, convert_tracks = TRUE, remove_old_files = TRUE, verbose = FALSE, force = TRUE))
    gsetroot(root)
    gtrack.2d.gen_insu_track(args[[1]], args[[2]], args[[3]], args[[4]], "insu_indexed")
    expect_true(file.exists(file.path(.track_dir("insu_indexed"), "track.idx")))
    expect_identical(gextract("insu_indexed", gintervals.all(), iterator = args[[3]])$insu_indexed, expected$insu_out)
})

test_that("invalid arguments are errors that create no track", {
    insulation_db()
    call <- function(track_nm = "contacts", scale = 20000, res = 1000, min_diag_d = 1000, new_track = "insu_out", ...) {
        gtrack.2d.gen_insu_track(track_nm, scale, res, min_diag_d, new_track, ...)
    }
    expect_error(gtrack.2d.gen_insu_track("contacts", 20000, 1000), "Usage")
    expect_error(call("no_such_track"), "does not exist")
    expect_error(call("dense_track"), "not a 2D")
    expect_error(call(character(0)), "track_nm")
    expect_error(call(scale = 0), "scale")
    expect_error(call(scale = 1.5), "scale")
    expect_error(call(scale = TRUE), "scale")
    expect_error(call(res = 0), "res")
    expect_error(call(res = 2^32), "too large")
    expect_error(call(min_diag_d = -1), "min_diag_d")
    expect_error(call(min_diag_d = 40000), "2 \\* scale")
    expect_error(call(new_track = "dense_track"), "already exists")
    expect_error(call(new_track = NA), "new_track")
    expect_error(call(description = 5), "description")
    expect_false(gtrack.exists("insu_out"))
    expect_length(list.files(dirname(.track_dir("insu_out")), pattern = "insu_out", all.files = TRUE), 0)
})
