# Export of 2D points tracks (contacts) to cooler files (.cool, .mcool), the format of the cooler
# package (https://github.com/open2c/cooler), written with hdf5r, an optional dependency.

# Threads reading a chromosome's pair files ahead (gtrack.prefetch)
.GCOOL_PREFETCH_THREADS <- 8
# Counts copied from the temporary file into the count column at a time
.GCOOL_COPY_CHUNK <- 2^22
# Elements of a chunk of a dataset
.GCOOL_H5_CHUNK <- 2^14
.GCOOL_INT32_MAX <- 2^31 - 1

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
#' @seealso \code{\link{gtrack.2d.import_contacts}}, \code{\link{gpileup}},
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
    if (!.gcool_has_hdf5r()) {
        stop("Writing cooler files needs the hdf5r package: install.packages(\"hdf5r\")", call. = FALSE)
    }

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
