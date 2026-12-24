# The files that describe tracks and interval sets (attributes, track variables, read-only
# attributes, column names, updated interval sets) are written under a hidden temporary name and
# renamed into place: a write that fails leaves the old file.
restore_groot_on_exit()

# A database with a sparse track, an array track and two interval sets, one of them small
local_metadata_db <- function(env = parent.frame()) {
    withr::local_options(gmultitasking = FALSE, .local_envir = env)
    dir <- withr::local_tempdir(.local_envir = env)
    withr::local_dir(dir, .local_envir = env)
    create_test_db("db", chrom_sizes = data.frame(chrom = c("chr1", "chr2"), size = c(10000, 10000)))
    gdb.init("db")
    gtrack.create_sparse("sp", "", gintervals("chr1", 0, 10), 1)
    writeLines(c("chrom\tstart\tend\ta\tb", "chr1\t0\t10\t1\t2"), "arr.txt")
    gtrack.array.import("arr", "", "arr.txt")
    gintervals.save("small", gintervals(c("chr1", "chr2"), 0, 10))
    withr::with_options(list(gbig.intervals.size = 10), {
        starts <- seq(0, 38, by = 2)
        gintervals.save("big", gintervals(rep(c("chr1", "chr2"), each = 20), starts, starts + 1))
    })
    file.path(dir, "db")
}

with_limit <- function(bytes, code) {
    .Call("C_test_file_size_limit", as.numeric(bytes))
    on.exit(.Call("C_test_file_size_limit", -1))
    code
}

# How each kind of file is written with a value of about n bytes, read, and where it is
metadata_writers <- function(db) {
    text <- function(n) paste(rep("x", n), collapse = "")
    rows <- function(n) {
        n <- max(2, n %/% 8)
        gintervals("chr1", seq_len(n) * 3, seq_len(n) * 3 + 1)
    }
    list(
        attributes = list(
            write = function(n) gtrack.attr.set("sp", "note", text(n)),
            read = function() gtrack.attr.export("sp"),
            path = file.path(db, "tracks/sp.track/.attributes")
        ),
        variable = list(
            write = function(n) gtrack.var.set("sp", "v", text(n)),
            read = function() gtrack.var.get("sp", "v"),
            path = file.path(db, "tracks/sp.track/vars/v")
        ),
        interval_attributes = list(
            write = function(n) gintervals.attr.set("small", "note", text(n)),
            read = function() gintervals.attr.export("small"),
            path = file.path(db, "tracks/small.iattr")
        ),
        readonly_attributes = list(
            write = function(n) gdb.set_readonly_attrs(c("ro", text(n))),
            read = function() gdb.get_readonly_attrs(),
            path = file.path(db, ".ro_attributes")
        ),
        column_names = list(
            write = function(n) gtrack.array.set_colnames("arr", c("a", text(n))),
            read = function() gtrack.array.get_colnames("arr"),
            path = file.path(db, "tracks/arr.track/.colnames")
        ),
        small_set = list(
            write = function(n) gintervals.update("small", rows(n), chrom = "chr1"),
            read = function() gintervals.load("small"),
            path = file.path(db, "tracks/small.interv")
        ),
        big_set = list(
            write = function(n) withr::with_options(list(gbig.intervals.size = 10), gintervals.update("big", rows(max(n, 160)), chrom = "chr1")),
            read = function() gintervals.load("big"),
            path = file.path(db, "tracks/big.interv/chr1")
        )
    )
}

all_files <- function(db) {
    files <- list.files(db, all.files = TRUE, recursive = TRUE)
    files[!grepl("\\.db\\.cache", files)]
}

test_that("a failed write leaves the old file and no temporary one", {
    db <- local_metadata_db()
    writers <- metadata_writers(db)
    for (writer in writers) writer$write(5)
    for (what in names(writers)) {
        writer <- writers[[what]]
        old <- writer$read()
        bytes <- readBin(writer$path, "raw", 1e6)
        files <- all_files(db)
        # 100 KB: larger than the stdio buffer; 2 KB: smaller, the write fails when the file is closed
        for (n in c(2000, 100000)) {
            if (n > 2000 && what %in% c("small_set", "big_set")) next # over the size of the chromosome
            expect_error(with_limit(600, writer$write(n)), "Failed to write .*: File too large", info = what)
            expect_identical(readBin(writer$path, "raw", 1e6), bytes, info = what)
            expect_equal(writer$read(), old, info = what)
            expect_equal(all_files(db), files, info = what)
        }
        gdb.reload()
        expect_equal(writer$read(), old, info = what)
    }
})

test_that("a replaced file keeps its permission bits, and a new one has those of misha's umask", {
    skip_on_os("windows")
    db <- local_metadata_db()
    withr::local_options(gpermissions.umask = "0007")
    writers <- metadata_writers(db)
    for (writer in writers) writer$write(5)
    expect_equal(format(file.mode(writers$variable$path)), "660")
    expect_equal(format(file.mode(writers$attributes$path)), "660")
    # replaced by a file that already has their permission bits when it is created
    for (writer in writers) writer$write(6)
    expect_equal(format(file.mode(writers$variable$path)), "660")
    expect_equal(format(file.mode(writers$attributes$path)), "660")
    for (what in names(writers)) {
        writer <- writers[[what]]
        Sys.chmod(writer$path, "0604", use_umask = FALSE)
        old <- readBin(writer$path, "raw", 1e6)
        writer$write(300)
        expect_false(identical(readBin(writer$path, "raw", 1e6), old), info = what)
        expect_equal(format(file.mode(writer$path)), "604", info = what)
    }
})

test_that("a file that is not writable is not replaced", {
    skip_on_os("windows")
    skip_if(Sys.info()[["effective_user"]] == "root", "root writes any file")
    db <- local_metadata_db()
    for (writer in metadata_writers(db)) {
        writer$write(5)
        old <- writer$read()
        Sys.chmod(writer$path, "0440", use_umask = FALSE)
        expect_error(writer$write(300), "Failed to write .*: Permission denied")
        expect_equal(writer$read(), old)
    }
})

test_that("a linked file is written where the link leads", {
    skip_on_os("windows")
    db <- local_metadata_db()
    writers <- metadata_writers(db)[c("attributes", "variable", "interval_attributes", "small_set")]
    for (what in names(writers)) {
        writer <- writers[[what]]
        writer$write(5)
        dir.create("elsewhere", showWarnings = FALSE)
        real <- file.path(getwd(), "elsewhere", what)
        file.rename(writer$path, real)
        file.symlink(real, writer$path)
        old <- readBin(real, "raw", 1e6)
        writer$write(300)
        expect_true(nzchar(Sys.readlink(writer$path)))
        expect_false(identical(readBin(real, "raw", 1e6), old))
        expect_equal(readBin(writer$path, "raw", 1e6), readBin(real, "raw", 1e6))
        # a link to a file that is not there yet
        file.remove(real)
        if (what != "small_set") {
            writer$write(5)
            expect_true(file.exists(real))
        }
    }
})

test_that("the attribute files hold names and values ended by zero bytes", {
    db <- local_metadata_db()
    gtrack.attr.import(data.frame(z = "1", a = "2", row.names = "sp"), remove.others = TRUE)
    bytes <- readBin(file.path(db, "tracks/sp.track/.attributes"), "raw", 1000)
    expect_equal(tail(bytes, 4), as.raw(c(0x7a, 0, 0x31, 0)))
    gintervals.attr.set("small", "b", "x y")
    gintervals.attr.set("small", "a", "1")
    expect_equal(
        readBin(file.path(db, "tracks/small.iattr"), "raw", 1000),
        c(charToRaw("b"), as.raw(0), charToRaw("x y"), as.raw(0), charToRaw("a"), as.raw(0), charToRaw("1"), as.raw(0))
    )
})

test_that("the temporary files of a killed process are in no listing", {
    db <- local_metadata_db()
    writers <- metadata_writers(db)
    for (writer in writers) writer$write(5)
    names <- function() list(gtrack.ls(), gintervals.ls(), gtrack.var.ls("sp"), gdb.get_readonly_attrs(), gtrack.attr.export(), gintervals.attr.export())
    before <- names()
    loaded <- gintervals.load("big")
    for (writer in writers) {
        file.copy(writer$path, file.path(dirname(writer$path), misha:::.gdb.staging_name(basename(writer$path))))
    }
    gdb.reload()
    expect_equal(names(), before)
    expect_equal(gintervals.load("big"), loaded)
})
