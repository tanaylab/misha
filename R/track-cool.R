# Export of 2D points tracks (contacts) to cooler files (.cool, .mcool), the format of the cooler
# package (https://github.com/open2c/cooler), and import of cooler files to 2D rectangles tracks. The
# files are written and read with hdf5r, an optional dependency.

# Threads reading a chromosome's pair files ahead (gtrack.prefetch)
.GCOOL_PREFETCH_THREADS <- 8
# Counts copied from the temporary file into the count column at a time
.GCOOL_COPY_CHUNK <- 2^22
# Elements of a chunk of a dataset
.GCOOL_H5_CHUNK <- 2^14
.GCOOL_INT32_MAX <- 2^31 - 1
# The weights that divide the counts rather than multiply them, by name, as the cooler package takes them;
# hictk states it in the divisive_weights attribute of the column
.GCOOL_DIVISIVE_WEIGHTS <- c("KR", "VC", "VC_SQRT")

#' Export 2D points tracks to a cooler file
#'
#' Exports 2D 'Points' tracks (contacts) to a cooler file, or to a
#' multi-resolution cooler file.
#'
#' The points are binned at 'binsize' into a contact matrix of the whole genome,
#' of every chromosome with itself and with every other, and written as a cooler
#' file (format version 3, as the cooler package writes it), which cooler,
#' cooltools, HiGlass and other tools read. A file whose name ends with
#' \code{.mcool} holds one such matrix for each bin size in 'binsize', under
#' \code{resolutions/<binsize>}, the layout HiGlass reads; a file of any other
#' name holds one bin size.
#'
#' The count of a pixel is the sum of the values of the points in it, as a
#' \code{weighted.sum} virtual track gives over the pixel's rectangle; points
#' whose value is \code{NaN} are skipped. Several tracks are summed into the
#' same pixels. A pixel is written when at least one point lies in it. The
#' counts are stored as 32-bit integers when every value summed is a whole
#' number (as 64-bit integers if a count does not fit in 32 bits), and as 64-bit
#' floats otherwise.
#'
#' Only the upper triangle of the matrix is stored, as cooler stores a symmetric
#' matrix (\code{storage-mode} "symmetric-upper"), and only the points of the
#' upper triangle are read: a point \code{(x, y)} of a chromosome with itself
#' when \code{x <= y}, and the points of two chromosomes from their pair in the
#' database's order (chr1 with chr2, not chr2 with chr1). A track of
#' \code{\link{gtrack.2d.import_contacts}} holds each contact twice, at
#' \code{(x, y)} and at \code{(y, x)}, so each contact is counted once, as cooler
#' counts a read pair.
#'
#' The chromosomes are those of the database, in its order and with its names (as
#' \code{\link{gintervals.all}} gives them). Each chromosome is cut into bins of
#' 'binsize' from its start, the last one shorter.
#'
#' Balancing weights (the \code{weight} column of the bins, used by
#' \code{cooler balance} and HiGlass) are not computed. Run \code{cooler balance}
#' on the file, or on each \code{resolutions/<binsize>} of an \code{.mcool} file.
#'
#' The tracks are read one strip of rows of a chromosome at a time, of about a
#' million points, so the memory used does not grow with the number of contacts.
#' The files of each chromosome are first read into the page cache, as
#' \code{\link{gtrack.prefetch}} reads them. The coarser bin sizes of an
#' \code{.mcool} file are summed from the finest. The file is written under a
#' temporary name in the same directory and renamed to 'file' once it is
#' complete, so an export that fails or is interrupted leaves a file already at
#' 'file' unchanged. Until then the counts are kept in a temporary file of 8
#' bytes per pixel in that directory.
#'
#' Writing the file needs the \code{hdf5r} package
#' (\code{install.packages("hdf5r")}).
#'
#' @param tracks names of 2D 'Points' tracks, such as those of
#'   \code{\link{gtrack.2d.import_contacts}}
#' @param file output file path: \code{*.mcool} for a multi-resolution file,
#'   typically \code{*.cool} otherwise
#' @param binsize bin size in bp; for an \code{.mcool} file, one or several, each a
#'   multiple of the smallest (as \code{cooler zoomify} and HiGlass require)
#' @return \code{NULL} (invisible). Called for its side effect of writing a file.
#' @seealso \code{\link{gtrack.2d.import_cool}},
#'   \code{\link{gtrack.2d.import_contacts}}, \code{\link{gpileup}},
#'   \code{\link{gtrack.export_bigwig}}
#' @keywords ~track ~export ~contacts ~cooler
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' contacts <- tempfile()
#' write.table(data.frame(
#'     chrom1 = "chr1", start1 = c(100, 2500, 2600), end1 = c(101, 2501, 2601),
#'     chrom2 = "chr1", start2 = c(5000, 400, 2700), end2 = c(5001, 401, 2701),
#'     value = 1
#' ), contacts, sep = "\t", quote = FALSE, row.names = FALSE)
#' gtrack.2d.import_contacts("example_contacts", "Three contacts", contacts)
#' if (requireNamespace("hdf5r", quietly = TRUE)) {
#'     f <- tempfile(fileext = ".cool")
#'     gtrack.2d.export_cool("example_contacts", f, 1000)
#'     h5 <- hdf5r::H5File$new(f, "r")
#'     print(h5[["pixels/bin1_id"]][])
#'     print(h5[["pixels/bin2_id"]][])
#'     print(h5[["pixels/count"]][])
#'     h5$close_all()
#'     unlink(f)
#' }
#' gtrack.rm("example_contacts", force = TRUE)
#'
#' @export gtrack.2d.export_cool
gtrack.2d.export_cool <- function(tracks, file, binsize) {
    if (missing(tracks) || missing(file) || missing(binsize)) {
        stop("Usage: gtrack.2d.export_cool(tracks, file, binsize)", call. = FALSE)
    }
    .gcheckroot()

    if (!is.character(tracks) || !length(tracks) || anyNA(tracks)) {
        stop("'tracks' must be a character vector of track names", call. = FALSE)
    }
    for (track in unique(tracks)) {
        if (!gtrack.exists(track)) {
            stop(sprintf("Track %s does not exist", track), call. = FALSE)
        }
        type <- gtrack.info(track)$type
        if (type != "points") {
            stop(sprintf("gtrack.2d.export_cool exports 2D points tracks (contacts); %s is a %s track", track, type), call. = FALSE)
        }
    }
    if (!is.character(file) || length(file) != 1 || is.na(file) || !nzchar(file)) {
        stop("'file' must be a single character string (output file path)", call. = FALSE)
    }
    file <- path.expand(file)
    mcool <- grepl("\\.mcool$", file, ignore.case = TRUE)
    if (!is.numeric(binsize) || !length(binsize) || any(!is.finite(binsize)) || any(binsize < 1 | binsize != floor(binsize))) {
        stop("'binsize' must be a positive whole number or a vector of them", call. = FALSE)
    }
    sizes <- sort(unique(as.numeric(binsize)))
    if (length(sizes) > 1 && !mcool) {
        stop("Several bin sizes are written to a multi-resolution file, whose name ends with .mcool", call. = FALSE)
    }
    if (any(sizes %% sizes[1] != 0)) {
        stop(sprintf("Every bin size must be a multiple of the smallest, %s", .gcool_num(sizes[1])), call. = FALSE)
    }
    .gcool_need_hdf5r()

    if (!dir.exists(dirname(file))) {
        stop(sprintf("Cannot write to '%s': directory does not exist", file), call. = FALSE)
    }
    # a symbolic link is written through, to the file it points to
    dest <- if (nzchar(Sys.readlink(file))) normalizePath(file, mustWork = FALSE) else file
    if (dir.exists(dest)) {
        stop(sprintf("Cannot write to '%s': it is a directory", file), call. = FALSE)
    }
    if (file.access(dirname(dest), 2) != 0 || (file.exists(dest) && file.access(dest, 2) != 0)) {
        stop(sprintf("Cannot write to '%s': permission denied", file), call. = FALSE)
    }

    genome <- gintervals.all()
    chroms <- as.character(genome$chrom)
    lengths <- as.numeric(genome$end)

    tmp_name <- function() tempfile(pattern = paste0(".", basename(dest), "."), tmpdir = dirname(dest), fileext = ".tmp")
    levels <- list()
    tmp <- tmp_name()
    h5 <- NULL
    on.exit(
        {
            for (level in levels) {
                if (!is.null(level$counts)) try(close(level$counts), silent = TRUE)
                unlink(level$counts_file)
            }
            if (!is.null(h5)) try(h5$close_all(), silent = TRUE)
            unlink(tmp)
        },
        add = TRUE
    )

    h5 <- hdf5r::H5File$new(tmp, mode = "w")
    for (size in sizes) {
        # made from the coarsest finer resolution it is a multiple of, as cooler zoomify makes it
        parent <- NULL
        for (level in levels) {
            if (size %% level$binsize == 0) parent <- level
        }
        level <- .gcool_level(size, lengths, parent)
        level$group <- h5
        if (mcool) {
            resolutions <- if (length(levels)) h5[["resolutions"]] else h5$create_group("resolutions")
            level$group <- resolutions$create_group(.gcool_num(size))
        }
        level$counts_file <- tmp_name()
        level$counts <- file(level$counts_file, "wb")
        levels[[length(levels) + 1]] <- level
        .gcool_write_tables(level, chroms, lengths)
    }

    integral <- .gcool_read_pixels(levels[[1]], tracks, chroms, lengths)
    fits32 <- all(vapply(levels, function(level) level$min >= -.GCOOL_INT32_MAX - 1 && level$max <= .GCOOL_INT32_MAX, logical(1)))
    count_type <- if (!integral) "float64" else if (fits32) "int32" else "int64"
    metadata <- sprintf("{\"tracks\": [%s]}", paste0("\"", tracks, "\"", collapse = ", "))
    for (level in levels) {
        .gcool_finish_level(level, count_type, metadata)
    }
    if (mcool) {
        .gcool_attr(h5, "format", "HDF5::MCOOL")
        .gcool_attr(h5, "format-version", 2)
        .gcool_attr(h5, "bin-type", "fixed")
    }
    h5$close_all()
    h5 <- NULL
    if (file.exists(dest)) {
        Sys.chmod(tmp, file.mode(dest), use_umask = FALSE)
    }
    if (!suppressWarnings(file.rename(tmp, dest))) {
        stop(sprintf("Cannot write to '%s': renaming the finished file into place failed", file), call. = FALSE)
    }

    if (levels[[1]]$nnz == 0) {
        warning("The tracks have no points; the cooler file holds no pixels", call. = FALSE)
    }
    invisible(NULL)
}

# A strip of rows read at a time holds about this many points
.gcool_strip_points <- function() 2^20

.gcool_has_hdf5r <- function() {
    requireNamespace("hdf5r", quietly = TRUE)
}

.gcool_need_hdf5r <- function() {
    if (!.gcool_has_hdf5r()) {
        stop("Cooler files need the hdf5r package: install.packages(\"hdf5r\")", call. = FALSE)
    }
}

.gcool_num <- function(x) {
    format(x, scientific = FALSE, trim = TRUE)
}

# One resolution of the file: its bins, its pixel table being written, and the pixels of the finer
# resolution it is made from (its parent) whose row of this resolution is not complete yet. Bin ids
# are 0-based; offsets[i] is the first bin of chromosome i.
.gcool_level <- function(binsize, lengths, parent) {
    level <- new.env(parent = emptyenv())
    level$binsize <- binsize
    level$children <- list()
    level$parent <- parent
    level$offsets <- c(0, cumsum(ceiling(lengths / binsize)))
    level$nbins <- level$offsets[length(level$offsets)]
    level$max_pixels <- level$nbins * (level$nbins + 1) / 2
    level$row_counts <- numeric(level$nbins)
    level$nnz <- 0
    level$min <- Inf
    level$max <- -Inf
    level$pending <- list(numeric(0), numeric(0), numeric(0))
    if (!is.null(parent)) {
        level$mult <- binsize / parent$binsize
        parent$children <- c(parent$children, level)
    }
    level
}

# A dataset with the storage options of cooler: gzip 6 after shuffle. A name and values of the whole
# dataset, or no values and the maximal size it can grow to.
.gcool_dataset <- function(group, name, dtype, values = NULL, max_size = length(values)) {
    dtype <- if (is.character(dtype)) {
        hdf5r::h5types[[c(int32 = "H5T_STD_I32LE", int64 = "H5T_STD_I64LE", float64 = "H5T_IEEE_F64LE")[[dtype]]]]
    } else {
        dtype
    }
    pl <- hdf5r::H5P_DATASET_CREATE$new()
    pl$set_chunk(max(min(max_size, .GCOOL_H5_CHUNK), 1))
    pl$set_shuffle()
    pl$set_deflate(6)
    dset <- group$create_dataset(
        name,
        dtype = dtype, space = hdf5r::H5S$new("simple", dims = length(values), maxdims = max(max_size, 1)),
        chunk_dims = NULL, gzip_level = NULL, dataset_create_pl = pl
    )
    if (is.numeric(values)) {
        .gcool_write(dset, 0, values)
    } else if (length(values)) {
        dset$write(list(seq_along(values)), values)
    }
    dset
}

# Writes numbers at position 'start' (0-based) of a dataset of numbers. They are given to HDF5 as doubles,
# which it converts to the type of the dataset.
.gcool_write <- function(dset, start, values) {
    space <- dset$get_space()
    space$select_hyperslab(start = start + 1, count = length(values))
    dset$write_low_level(as.double(values), file_space = space, mem_type = hdf5r::h5types$H5T_NATIVE_DOUBLE)
    space$close()
    invisible()
}

# An attribute of one value: a UTF-8 string of variable length, a 64-bit integer or a float, as h5py
# writes them
.gcool_attr <- function(object, name, value, float = FALSE) {
    dtype <- if (is.character(value)) {
        hdf5r::H5T_STRING$new(size = Inf)$set_cset(hdf5r::h5const$H5T_CSET_UTF8)
    } else if (float) {
        hdf5r::h5types$H5T_IEEE_F64LE
    } else {
        hdf5r::h5types$H5T_STD_I64LE
    }
    object$create_attr(name, robj = value, dtype = dtype, space = hdf5r::H5S$new("scalar"))
    invisible()
}

# The chroms and bins tables of a resolution, and its pixel columns, empty
.gcool_write_tables <- function(level, chroms, lengths) {
    group <- level$group
    n <- length(chroms)
    coord_type <- if (max(lengths) > .GCOOL_INT32_MAX) "int64" else "int32"

    table <- group$create_group("chroms")
    name_type <- hdf5r::H5T_STRING$new(size = max(nchar(chroms, "bytes")))
    name_type$set_strpad(hdf5r::h5const$H5T_STR_NULLPAD)
    .gcool_dataset(table, "name", name_type, chroms)
    .gcool_dataset(table, "length", coord_type, lengths)

    nbins <- diff(level$offsets)
    ids <- rep(seq_len(n) - 1L, nbins)
    starts <- (seq_len(level$nbins) - 1 - rep(level$offsets[-(n + 1)], nbins)) * level$binsize
    ends <- pmin(starts + level$binsize, rep(lengths, nbins))
    table <- group$create_group("bins")
    dset <- tryCatch(
        .gcool_dataset(table, "chrom", hdf5r::text_to_dtype(sprintf(
            "H5T_ENUM { H5T_STD_I32LE; %s }", paste0("\"", chroms, "\" ", seq_len(n) - 1L, ";", collapse = " ")
        )), max_size = level$nbins),
        error = function(e) NULL
    )
    if (is.null(dset)) {
        # too many chromosomes for the header of the enumeration: their ids, named by the chroms table
        dset <- .gcool_dataset(table, "chrom", "int32", ids)
        .gcool_attr(dset, "enum_path", "/chroms/name")
    } else {
        dset$set_extent(level$nbins)
        dset$write(list(seq_along(ids)), hdf5r::factor_ext(ids, values = seq_len(n) - 1L, levels = chroms))
    }
    .gcool_dataset(table, "start", coord_type, starts)
    .gcool_dataset(table, "end", coord_type, ends)

    level$pixels <- group$create_group("pixels")
    level$bin1_id <- .gcool_dataset(level$pixels, "bin1_id", "int64", max_size = level$max_pixels)
    level$bin2_id <- .gcool_dataset(level$pixels, "bin2_id", "int64", max_size = level$max_pixels)
    invisible()
}

# Reads the points of the tracks into the pixels of the finest resolution 'base', which passes them on
# to the coarser ones: chromosome by chromosome, a strip of rows at a time. TRUE if every value summed
# is a whole number.
.gcool_read_pixels <- function(base, tracks, chroms, lengths) {
    integral <- TRUE
    for (i in seq_along(chroms)) {
        others <- i:length(chroms)
        num_points <- matrix(
            .gcall("C_cool_num_points", tracks, chroms[i], chroms[others], .misha_env()),
            nrow = length(others)
        )
        used <- which(num_points > 0, arr.ind = TRUE)
        if (!nrow(used)) {
            next
        }
        # by chromosome pair and then by track
        used <- used[order(used[, 1], used[, 2]), , drop = FALSE]
        js <- others[used[, 1]]
        # the strips read every pair of the chromosome whole: its files are read ahead at once, by
        # several threads, rather than a piece at a time as the strips reach them
        pairs <- unique(js)
        gtrack.prefetch(
            tracks[unique(used[, 2])],
            gintervals.2d(chroms[i], 0, lengths[i], chroms[pairs], 0, lengths[pairs]),
            threads = .GCOOL_PREFETCH_THREADS
        )

        length1 <- lengths[i]
        strip_width <- function(points) base$binsize * max(1, floor(points / base$binsize))
        width <- strip_width(.gcool_strip_points() * length1 / sum(num_points))
        x0 <- 0
        while (x0 < length1) {
            x1 <- min(length1, x0 + width)
            px <- .gcall(
                "C_cool_read", tracks[used[, 2]], chroms[i], chroms[js], base$offsets[js], base$binsize,
                base$offsets[i], x0, x1, .misha_env()
            )
            integral <- integral && px[[4]]
            .gcool_emit(base, i, px[1:3], ceiling(x1 / base$binsize), x1 == length1)
            # the next strip, from the points of this one, growing at most 4 times
            width <- strip_width(min(4 * width, .gcool_strip_points() * (x1 - x0) / max(px[[5]], 1)))
            x0 <- x1
        }
    }
    integral
}

# Writes the pixels of rows of chromosome 'chrom', and passes them on to the coarser resolutions.
# 'done' rows of the chromosome are complete; 'final': all of them.
.gcool_emit <- function(level, chrom, px, done, final) {
    n <- length(px[[1]])
    if (n) {
        start <- level$nnz
        level$nnz <- level$nnz + n
        level$bin1_id$set_extent(level$nnz)
        .gcool_write(level$bin1_id, start, px[[1]])
        level$bin2_id$set_extent(level$nnz)
        .gcool_write(level$bin2_id, start, px[[2]])
        writeBin(px[[3]], level$counts)
        first <- which(c(TRUE, px[[1]][-1] != px[[1]][-n]))
        ids <- px[[1]][first] + 1
        level$row_counts[ids] <- level$row_counts[ids] + diff(c(first, n + 1))
        level$min <- min(level$min, px[[3]])
        level$max <- max(level$max, px[[3]])
    }
    for (child in level$children) {
        .gcool_take(child, chrom, px, done, final)
    }
}

# Pixels of the parent resolution, 'done' of whose rows of 'chrom' are complete: the rows of this
# resolution they complete are summed and emitted, the others wait for the next pixels.
.gcool_take <- function(level, chrom, px, done, final) {
    parent <- level$parent
    if (length(level$pending[[1]])) {
        px <- Map(c, level$pending, px)
    }
    mine_done <- floor(done / level$mult)
    ready <- final | px[[1]] < parent$offsets[chrom] + mine_done * level$mult
    ready <- rep_len(ready, length(px[[1]]))
    level$pending <- lapply(px, function(x) x[!ready])
    px <- .gcall(
        "C_cool_coarsen", px[[1]][ready], px[[2]][ready], px[[3]][ready], parent$offsets, level$offsets,
        chrom - 1, level$mult, .misha_env()
    )
    .gcool_emit(level, chrom, px, mine_done, final)
}

# The count column (from the temporary file), the indexes and the attributes of a resolution
.gcool_finish_level <- function(level, count_type, metadata) {
    close(level$counts)
    level$counts <- NULL
    dset <- .gcool_dataset(level$pixels, "count", count_type, max_size = level$max_pixels)
    total <- 0
    if (level$nnz) {
        dset$set_extent(level$nnz)
        level$counts <- file(level$counts_file, "rb")
        for (start in seq(0, level$nnz - 1, by = .GCOOL_COPY_CHUNK)) {
            n <- min(.GCOOL_COPY_CHUNK, level$nnz - start)
            values <- readBin(level$counts, "double", n)
            if (length(values) != n) {
                stop(sprintf("Failed to write the counts to a temporary file %s", level$counts_file), call. = FALSE)
            }
            .gcool_write(dset, start, values)
            total <- total + sum(values)
        }
    }

    indexes <- level$group$create_group("indexes")
    .gcool_dataset(indexes, "chrom_offset", "int64", level$offsets)
    .gcool_dataset(indexes, "bin1_offset", "int64", c(0, cumsum(level$row_counts)))

    .gcool_attr(level$group, "format", "HDF5::Cooler")
    .gcool_attr(level$group, "format-version", 3)
    .gcool_attr(level$group, "format-url", "https://github.com/open2c/cooler")
    .gcool_attr(level$group, "generated-by", paste0("misha-", utils::packageVersion("misha")))
    .gcool_attr(level$group, "creation-date", format(Sys.time(), "%Y-%m-%dT%H:%M:%S"))
    .gcool_attr(level$group, "genome-assembly", "unknown")
    .gcool_attr(level$group, "metadata", metadata)
    .gcool_attr(level$group, "bin-type", "fixed")
    .gcool_attr(level$group, "bin-size", level$binsize)
    .gcool_attr(level$group, "storage-mode", "symmetric-upper")
    .gcool_attr(level$group, "nchroms", length(level$offsets) - 1)
    .gcool_attr(level$group, "nbins", level$nbins)
    .gcool_attr(level$group, "sum", total, float = count_type == "float64")
    .gcool_attr(level$group, "nnz", level$nnz)
    invisible()
}

# Pixels read from a cooler file at a time by the import
.gcool_part_pixels <- function() 2^22

# Whether the group has an object of this path. H5Lexists fails when a group on the way is missing.
.gcool_exists <- function(group, path) {
    parts <- strsplit(path, "/", fixed = TRUE)[[1]]
    for (i in seq_along(parts)) {
        if (!group$exists(paste(parts[seq_len(i)], collapse = "/"))) {
            return(FALSE)
        }
    }
    TRUE
}

# 'count' numbers of a dataset from position 'start' (0-based), by default all of them, as doubles whatever
# their type in the file
.gcool_read <- function(dset, start = 0, count = .gcool_length(dset) - start) {
    if (!count) {
        return(numeric(0))
    }
    space <- dset$get_space()
    on.exit(space$close())
    space$select_hyperslab(start = start + 1, count = count)
    dset$read_low_level(file_space = space, mem_type = hdf5r::h5types$H5T_NATIVE_DOUBLE)
}

.gcool_length <- function(dset) prod(as.numeric(dset$dims))

# The value of an attribute, 'default' if there is none
.gcool_get_attr <- function(object, name, default) {
    if (object$attr_exists(name)) hdf5r::h5attr(object, name) else default
}

# The matrix of a cooler file to import, one of the resolutions of a multi-resolution file, and its bin
# size, NULL if its bins are not of one size
.gcool_open_matrix <- function(h5, file, binsize) {
    if (.gcool_exists(h5, "pixels")) {
        group <- h5
    } else if (.gcool_exists(h5, "resolutions")) {
        sizes <- grep("^[0-9]+$", names(h5[["resolutions"]]), value = TRUE)
        sizes <- sizes[order(as.numeric(sizes))]
        listed <- paste(sizes, collapse = ", ")
        if (is.null(binsize)) {
            if (length(sizes) != 1) {
                stop(sprintf("%s holds several resolutions: choose one of them with binsize (%s)", file, listed), call. = FALSE)
            }
            binsize <- as.numeric(sizes)
        } else if (!(binsize %in% as.numeric(sizes))) {
            stop(sprintf("%s has no resolution of %s bp; its resolutions are %s", file, .gcool_num(binsize), listed), call. = FALSE)
        }
        group <- h5[[paste0("resolutions/", sizes[match(binsize, as.numeric(sizes))])]]
    } else {
        stop(sprintf("%s is not a cooler file (.cool, or .mcool with its matrices under resolutions/)", file), call. = FALSE)
    }
    for (name in c(
        "chroms/name", "chroms/length", "bins/chrom", "bins/start", "bins/end", "pixels/bin1_id",
        "pixels/bin2_id", "pixels/count"
    )) {
        if (!.gcool_exists(group, name)) {
            stop(sprintf("%s is not a valid cooler file: it has no %s", file, name), call. = FALSE)
        }
    }
    # "null", a string, where the bins are not of one size
    size <- .gcool_get_attr(group, "bin-size", NULL)
    size <- if (is.null(size) || is.character(size)) NULL else as.numeric(size)
    if (length(size) != 1 || is.na(size) || size <= 0) {
        size <- NULL
    }
    if (!is.null(binsize) && !identical(size, as.numeric(binsize))) {
        stop(sprintf(
            "The bins of %s are %s, not of %s bp", file,
            if (is.null(size)) "not of one size" else sprintf("of %s bp", .gcool_num(size)), .gcool_num(binsize)
        ), call. = FALSE)
    }
    list(group = group, size = size)
}

# The factor of each bin by which its counts are multiplied; NULL for the counts as they are
.gcool_weights <- function(group, file, balance) {
    if (isFALSE(balance)) {
        return(NULL)
    }
    name <- if (isTRUE(balance)) "weight" else balance
    others <- setdiff(names(group[["bins"]]), c("chrom", "start", "end"))
    if (!(name %in% others)) {
        stop(sprintf(
            "The bins of %s have no %s column of balancing weights%s", file, name,
            if (length(others)) {
                sprintf("; their other columns are %s", paste(others, collapse = ", "))
            } else {
                ": run cooler balance on the file, or import the counts (balance = FALSE)"
            }
        ), call. = FALSE)
    }
    dset <- group[["bins"]][[name]]
    weights <- .gcool_read(dset)
    divisive <- .gcool_get_attr(dset, "divisive_weights", name %in% .GCOOL_DIVISIVE_WEIGHTS)
    # a boolean of HDF5 is an enumeration of FALSE and TRUE
    divisive <- if (is.factor(divisive)) as.character(divisive) == "TRUE" else as.numeric(divisive) != 0
    if (isTRUE(divisive)) 1 / weights else weights
}

#' Creates a 2D track from a cooler file
#'
#' Creates a 'Rectangles' track from a contact matrix in a cooler file
#' (\code{.cool} or \code{.mcool}).
#'
#' Each non-zero pixel of the matrix (a pair of bins) becomes one rectangle, the
#' first bin by the second, whose value is the pixel's count, or its balanced
#' value with 'balance'. Pixels of one chromosome (cis) and of two chromosomes
#' (trans) are both imported. The bins need not be of one size.
#'
#' A cooler file stores one triangle of a symmetric matrix (\code{storage-mode}
#' "symmetric-upper"). The track holds the whole matrix, as a track of
#' \code{\link{gtrack.2d.import_contacts}} does: a pixel off the diagonal is
#' stored at (bin1, bin2) and at (bin2, bin1), and a pixel of two chromosomes in
#' both orders of the pair. The pixels of a matrix that is not symmetric
#' (\code{storage-mode} "square") are stored where they are.
#'
#' The value of the track at any point of a pixel is the count of the pixel. An
#' \code{avg} virtual track, and the track's name in an expression, therefore
#' give the count over the area of one pixel, and the mean count of the non-zero
#' pixels over a larger area. \code{weighted.sum} gives the sum of value x area,
#' so the sum of the counts in an area of whole bins is \code{weighted.sum}
#' divided by the bin size squared. This holds except where the last bin of a
#' chromosome, which is shorter, is in the area. \code{\link{gextract}} of the
#' track with no iterator returns the pixels themselves. Functions that sum
#' contacts as points (\code{\link{gpileup}},
#' \code{\link{gtrack.2d.export_cool}}) read 'Points' tracks only.
#'
#' Balanced values are those of the cooler package: the count multiplied by the
#' weights of its two bins, or divided by them where the weights are named
#' \code{KR}, \code{VC} or \code{VC_SQRT} (weights that hic2cool copies from a
#' \code{.hic} file). A \code{divisive_weights} attribute of the column, which
#' hictk writes, decides instead of the name. The pixels of a bin without a
#' weight (one that \code{cooler balance} filtered out) have no balanced value
#' and are not stored, as zero pixels are not. Values are stored as 32-bit
#' floats, as in every track: a count above 16,777,216 is rounded.
#'
#' Chromosome names are resolved through the database's aliases (chr1 and 1, and
#' \code{chrom_aliases.tsv}). A chromosome whose size in the file differs from the
#' database's is reported with a warning, and a pixel past the end of the
#' database's chromosome is an error.
#'
#' A \code{.hic} file (Juicer) is converted to a cooler file with hictk
#' (\url{https://github.com/paulsengroup/hictk}):
#' \code{hictk convert x.hic x.mcool}.
#'
#' The pixel table is read some four million pixels at a time and split into a
#' temporary file per chromosome pair in the new track's directory, 12 bytes per
#' pixel (and 36 bytes per rectangle for a pair of more than 4 x 'gmax.data.size'
#' rectangles). The pairs are then written as \code{\link{gtrack.2d.import}}
#' writes them: in parallel if 'gmultitasking' is on, one pair per process at a
#' time, a pair starting only when its estimated memory fits in 'gmax.mem.usage'
#' with those being written. A pair takes some 200 bytes of memory per pixel (4
#' GB for 20 million), or per pixel of its largest part if it is written in
#' parts: a smaller 'gmax.data.size' makes smaller parts.
#'
#' Reading the file needs the \code{hdf5r} package
#' (\code{install.packages("hdf5r")}).
#'
#' @param track track name
#' @param description a character string description
#' @param file path of a \code{.cool} or \code{.mcool} file
#' @param binsize the resolution of an \code{.mcool} file to import, in bp.
#'   Needed if the file holds several. For a file of one matrix it is checked
#'   against the matrix's bin size.
#' @param balance if 'FALSE', the counts are imported. If 'TRUE', the balanced
#'   values by the \code{weight} column of the bins, which \code{cooler balance}
#'   writes; a character string names another column of weights
#' @param skip_unknown_chroms what to do with a file that has chromosomes the
#'   database does not have: by default they are listed in an error; if 'TRUE',
#'   their pixels are skipped, and their names reported as
#'   \code{\link{gtrack.import}} reports them
#' @return None.
#' @seealso \code{\link{gtrack.2d.export_cool}},
#'   \code{\link{gtrack.2d.import_contacts}}, \code{\link{gtrack.2d.import}}
#' @keywords ~track ~import ~contacts ~cooler
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' contacts <- tempfile()
#' write.table(data.frame(
#'     chrom1 = "chr1", start1 = c(100, 2500, 2600), end1 = c(101, 2501, 2601),
#'     chrom2 = "chr1", start2 = c(5000, 5400, 2700), end2 = c(5001, 5401, 2701),
#'     value = 1:3
#' ), contacts, sep = "\t", quote = FALSE, row.names = FALSE)
#' gtrack.2d.import_contacts("example_contacts", "Three contacts", contacts)
#' if (requireNamespace("hdf5r", quietly = TRUE)) {
#'     f <- tempfile(fileext = ".mcool")
#'     gtrack.2d.export_cool("example_contacts", f, c(1000, 5000))
#'     gtrack.2d.import_cool("example_matrix", "Contacts at 1 kb", f, binsize = 1000)
#'     print(gextract("example_matrix", gintervals.2d.all()))
#'     gtrack.rm("example_matrix", force = TRUE)
#'     unlink(f)
#' }
#' gtrack.rm("example_contacts", force = TRUE)
#'
#' @export gtrack.2d.import_cool
gtrack.2d.import_cool <- function(track, description, file, binsize = NULL, balance = FALSE, skip_unknown_chroms = FALSE) {
    if (missing(track) || missing(description) || missing(file)) {
        stop("Usage: gtrack.2d.import_cool(track, description, file, binsize = NULL, balance = FALSE, skip_unknown_chroms = FALSE)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)
    if (!is.character(file) || length(file) != 1 || is.na(file)) {
        stop("'file' must be a single character string (path of a cooler file)", call. = FALSE)
    }
    if (!is.null(binsize) && (!is.numeric(binsize) || length(binsize) != 1 || !is.finite(binsize) || binsize < 1 || binsize != floor(binsize))) {
        stop("'binsize' must be a positive whole number", call. = FALSE)
    }
    if (length(balance) != 1 || is.na(balance) || !(is.logical(balance) || (is.character(balance) && nzchar(balance)))) {
        stop("'balance' must be TRUE, FALSE or the name of a column of weights", call. = FALSE)
    }
    if (!is.logical(skip_unknown_chroms) || length(skip_unknown_chroms) != 1 || is.na(skip_unknown_chroms)) {
        stop("'skip_unknown_chroms' must be TRUE or FALSE", call. = FALSE)
    }
    .gcool_need_hdf5r()
    path <- path.expand(file)
    if (!file.exists(path) || dir.exists(path)) {
        stop(sprintf("File not found: %s", file), call. = FALSE)
    }
    if (!hdf5r::is_hdf5(path)) {
        stop(sprintf("%s is not a cooler file: it is not an HDF5 file", file), call. = FALSE)
    }

    h5 <- hdf5r::H5File$new(path, "r")
    on.exit(if (!is.null(h5)) try(h5$close_all(), silent = TRUE), add = TRUE)
    cool <- .gcool_open_matrix(h5, file, binsize)
    group <- cool$group
    weights <- .gcool_weights(group, file, balance)
    chrom_names <- as.character(group[["chroms/name"]][])
    chrom_ids <- .gcall("C_cool_chroms", chrom_names, .gcool_read(group[["chroms/length"]]), file, skip_unknown_chroms, .misha_env())
    symmetric <- !identical(as.character(.gcool_get_attr(group, "storage-mode", "symmetric-upper")), "square")
    bin_chroms <- .gcool_read(group[["bins/chrom"]])
    starts <- .gcool_read(group[["bins/start"]])
    ends <- .gcool_read(group[["bins/end"]])
    if (length(unique(c(length(bin_chroms), length(starts), length(ends), if (!is.null(weights)) length(weights)))) != 1 ||
        !all(bin_chroms %in% (seq_along(chrom_names) - 1)) || !isTRUE(all(starts >= 0 & starts < ends))) {
        stop(sprintf("The bin table of %s is not valid", file), call. = FALSE)
    }
    bin_chroms <- chrom_ids[bin_chroms + 1]

    .gtrack.create_atomic(trackstr, function() {
        dir <- get(".create_dir_override", envir = .misha)
        assign(".create_dir_override", NULL, envir = .misha)
        if (!.gwith_umask(dir.create(dir, mode = "0777"))) {
            stop(sprintf("Failed to create a directory %s", dir), call. = FALSE)
        }
        .gcool_split_pixels(group, file, dir, bin_chroms, weights, symmetric)
        h5$close_all()
        h5 <<- NULL
        # the errors name a bin or two rectangles, not the file
        imported <- tryCatch(
            .gcall("C_cool_import", dir, starts, ends, symmetric, .misha_env()),
            error = function(e) stop(sprintf("%s: %s", file, conditionMessage(e)), call. = FALSE)
        )
        if (!imported) {
            stop(sprintf("No non-zero pixel of %s is left to import: a 2D track needs at least one", file), call. = FALSE)
        }
        # reports the names skipped
        .gcall("gimport_check_chroms", chrom_names, file, TRUE, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            args <- if (is.null(cool$size)) "" else sprintf(", binsize = %s", .gcool_num(cool$size))
            if (!isFALSE(balance)) {
                args <- sprintf("%s, balance = %s", args, if (isTRUE(balance)) "TRUE" else sprintf("\"%s\"", balance))
            }
            if (skip_unknown_chroms) {
                args <- paste0(args, ", skip_unknown_chroms = TRUE")
            }
            .gtrack_set_created_attrs(trackstr, description, sprintf(
                "gtrack.2d.import_cool(\"%s\", description, \"%s\"%s)", trackstr, file, args
            ), NULL)

            # If database is indexed, automatically convert the 2D track to indexed format
            if (.gdb.is_indexed()) {
                .gtrack.2d.convert_to_indexed(trackstr, remove.old = TRUE)
            }
            success <- TRUE
        },
        finally = {
            if (!success) {
                if (!.gdb.trash(final_dir) && dir.exists(final_dir)) {
                    warning(sprintf(
                        "Track %s post-create cleanup left residue at %s; manual cleanup required",
                        trackstr, final_dir
                    ), call. = FALSE)
                }
                try(.gdb.rm_track(trackstr), silent = TRUE)
            }
        }
    )
    invisible(0)
}

# Writes the non-zero pixels of a cooler file into a file per chromosome pair in 'dir' for C_cool_import.
# bin_chroms: the database's chromosome id of each bin, or -1.
.gcool_split_pixels <- function(group, file, dir, bin_chroms, weights, symmetric) {
    bin1_id <- group[["pixels/bin1_id"]]
    bin2_id <- group[["pixels/bin2_id"]]
    count <- group[["pixels/count"]]
    nnz <- .gcool_length(bin1_id)
    if (.gcool_length(bin2_id) != nnz || .gcool_length(count) != nnz) {
        stop(sprintf("The columns of the pixel table of %s differ in length", file), call. = FALSE)
    }
    start <- 0
    while (start < nnz) {
        n <- min(.gcool_part_pixels(), nnz - start)
        .gcall(
            "C_cool_split", dir, .gcool_read(bin1_id, start, n), .gcool_read(bin2_id, start, n),
            .gcool_read(count, start, n), weights, bin_chroms, symmetric, .misha_env()
        )
        start <- start + n
    }
}
