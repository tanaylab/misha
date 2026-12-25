# Importers from common interval file formats (BED, GFF/GTF, VCF) into
# misha 1D intervals data frames.
#
# misha uses 0-based, half-open [start, end) coordinates, like BED.
# GFF/GTF/VCF are 1-based; the importers below subtract 1 from start.

# Internal: whether the data.table package is available. Indirection point
# so tests can force the utils::read.table() fallback below without
# requiring data.table to actually be uninstalled.
.gdata_table_available <- function() {
    requireNamespace("data.table", quietly = TRUE)
}

# Internal: does `file` start with the gzip magic bytes (1f 8b)? Detected
# from content rather than the ".gz" suffix so a misnamed-but-gzipped file
# is still handled correctly.
.gis_gzip_file <- function(file) {
    con <- file(file, "rb")
    on.exit(close(con))
    magic <- tryCatch(readBin(con, "raw", n = 2), error = function(e) raw(0))
    length(magic) == 2 && magic[1] == as.raw(0x1f) && magic[2] == as.raw(0x8b)
}

# Internal: does `file` start with the bigBed magic number (0x8789F2EB), in
# either byte order?
.gis_bigbed_file <- function(file) {
    con <- file(file, "rb")
    on.exit(close(con))
    magic <- tryCatch(readBin(con, "raw", n = 4), error = function(e) raw(0))
    bytes <- as.raw(c(0xeb, 0xf2, 0x89, 0x87))
    identical(magic, bytes) || identical(magic, rev(bytes))
}

# Internal: all the records of a bigBed file, in file order: chrom, start, end
# and the fields the file declares past them, named by its autoSql.
.gread_bigbed <- function(file) {
    df <- .gcall("gintervals_import_bigbed", path.expand(file), .misha_env())
    dup <- unique(names(df)[duplicated(names(df))])
    if (length(dup)) {
        stop(sprintf("bigBed file %s has more than one column named %s", file, paste(dup, collapse = ", ")), call. = FALSE)
    }
    df
}

# Internal: decompress a gzipped file to a temp file, the same way
# gtrack.import() does (R/track-import.R), and check the exit status.
# Returns the temp file path when the data came out whole, or NULL when gunzip
# itself could not be run (status 127 = command not found), which tells the
# caller to leave the file compressed and let utils::read.table() decompress it
# through R's connection layer. A real decompression failure - a truncated or
# corrupt archive - is an error: the alternative is a partial,
# plausible-looking interval set.
#
# gzip's exit conventions: 0 = ok, 1 = fatal error, 2 = warning. Status 2 means
# the data decompressed correctly and something else was odd about the file
# (typically "trailing garbage ignored"), so it is accepted - such files
# imported fine before this check existed.
#
# Note this cannot be done as "gunzip -c f | grep ...": a pipeline's exit
# status is the status of its *last* command, so gunzip dying mid-stream is
# invisible (grep exits 0 on the bytes it did receive).
.gunzip_to_tempfile <- function(file) {
    out <- tempfile(pattern = "misha_gunzip_")
    # suppressWarnings: system() warns ("error in running command") when the
    # command cannot be run at all; that case is handled below via status 127.
    status <- suppressWarnings(
        system(sprintf("gunzip -q -c %s > %s", shQuote(file), shQuote(out)), intern = FALSE)
    )
    if (status == 0 || status == 2) {
        return(out)
    }
    unlink(out)
    if (status == 127) {
        return(NULL)
    }
    stop(sprintf(
        "Failed to decompress %s: gunzip exited with status %d. The file appears to be truncated or corrupt.",
        file, status
    ), call. = FALSE)
}

# Internal: read a tabular file, drop common header lines, return a
# stringsAsFactors=FALSE data frame. Used by BED/GFF/VCF importers. end_pat:
# the header line after which the file holds no more records.
.gread_table_filtered <- function(file, header_pat, end_pat = NULL) {
    bed <- NULL
    src <- file
    use_fread <- .gdata_table_available()

    drop_headers <- function(bed) {
        v1 <- trimws(bed[[1]])
        keep <- !grepl(header_pat, v1)
        if (!is.null(end_pat)) {
            keep <- keep & cumsum(grepl(end_pat, v1)) == 0
        }
        bed[keep, , drop = FALSE]
    }

    if (.gis_gzip_file(file)) {
        .gcheck_bgzf_end(file)
        # grep treats gzipped content as binary and, instead of filtering it,
        # just prints "Binary file ... matches" -- a single line that fread
        # happily parses as a 1x1 frame, masking the real (tab-separated,
        # multi-column) data underneath. Decompress to a temp file before
        # anything else looks at it, so both branches below behave exactly as
        # they do for uncompressed input.
        unzipped <- .gunzip_to_tempfile(file)
        if (is.null(unzipped)) {
            # gunzip is not installed. Neither grep nor fread can see through
            # the compression, so skip them entirely and go straight to
            # utils::read.table(), which decompresses gzip content by itself
            # regardless of what is on PATH. (Handing the still-gzipped file
            # to fread instead would be actively worse: no header-line
            # pre-filter, and fread locks its column count from the first
            # line, so a gz BED with a leading "track" header comes back as a
            # single wrong column.)
            use_fread <- FALSE
        } else {
            on.exit(unlink(unzipped), add = TRUE)
            src <- unzipped
        }
    }

    if (use_fread) {
        tryCatch(
            {
                can_grep <- nzchar(Sys.which("grep")) && (is.null(end_pat) || nzchar(Sys.which("sed")))
                if (can_grep) {
                    cmd <- sprintf("grep -vE %s %s", shQuote(header_pat), shQuote(src))
                    if (!is.null(end_pat)) {
                        # (sed quits at the end line, which it prints: a header line, that grep drops)
                        cmd <- sprintf("sed %s %s | grep -vE %s", shQuote(paste0("/", end_pat, "/q")), shQuote(src), shQuote(header_pat))
                    }
                    bed <- data.table::fread(
                        cmd = cmd,
                        header = FALSE, sep = "\t", quote = "",
                        fill = TRUE, stringsAsFactors = FALSE, colClasses = "character",
                        data.table = FALSE, showProgress = FALSE
                    )
                } else {
                    bed <- data.table::fread(
                        src,
                        header = FALSE, sep = "\t", quote = "",
                        fill = TRUE, stringsAsFactors = FALSE, colClasses = "character",
                        data.table = FALSE, showProgress = FALSE
                    )
                    if (!is.null(bed) && nrow(bed) > 0) {
                        bed <- drop_headers(bed)
                    }
                }
                if (is.null(bed) || nrow(bed) == 0) bed <- NULL
            },
            error = function(e) bed <<- NULL
        )
    }
    if (is.null(bed)) {
        bed <- utils::read.table(
            src,
            header = FALSE, sep = "\t", quote = "", comment.char = "",
            fill = TRUE, stringsAsFactors = FALSE, colClasses = "character"
        )
        if (nrow(bed) > 0) {
            bed <- drop_headers(bed)
        }
    }
    bed
}

# Internal: full-table BED reader (returns N-col data.frame). Used by both
# gtrack.import (BED -> track) and gintervals.import_bed (BED -> intervals).
.gread_bed_table <- function(file) {
    bed <- .gread_table_filtered(file, "^(track|browser|#|$)")
    if (is.null(bed) || nrow(bed) == 0) {
        stop(sprintf("BED file %s appears to be empty or contains no data intervals", file), call. = FALSE)
    }
    if (ncol(bed) < 3) {
        stop(sprintf("BED file %s appears to be malformed (less than 3 columns)", file), call. = FALSE)
    }
    bed
}

# Internal: sort an intervals data frame by (chromid, start), preserving all
# columns. Used by importers because gintervsort strips columns beyond
# chrom/start/end/strand.
.gsort_intervals_df <- function(df) {
    allchroms <- get("ALLGENOME", envir = .misha)[[1]]$chrom
    chromid <- match(as.character(df$chrom), as.character(allchroms))
    df <- df[order(chromid, df$start, df$end), , drop = FALSE]
    rownames(df) <- NULL
    df
}

# Internal: parse a strand string vector to misha numeric strand (1/-1/0).
# Mirrors GInterval::str2strand in C++.
.gparse_strand_vec <- function(s, context = "input") {
    s <- as.character(s)
    out <- rep(NA_integer_, length(s))
    out[s == "+"] <- 1L
    out[s == "-"] <- -1L
    out[s == "." | s == "*" | s == "" | is.na(s)] <- 0L
    bad <- is.na(out)
    if (any(bad)) {
        i <- which(bad)[1]
        stop(sprintf("Invalid strand value \"%s\" at row %d of %s", s[i], i, context), call. = FALSE)
    }
    as.numeric(out)
}

# Internal: the columns that each gintervals.import_bed format adds after the
# six BED columns, named as in the UCSC format descriptions.
.gbed_format_columns <- list(
    bed = character(0),
    narrowPeak = c("signalValue", "pValue", "qValue", "peak"),
    broadPeak = c("signalValue", "pValue", "qValue")
)

# Internal: the format argument of gintervals.import_bed, or its guess from the
# file name when NULL.
.gbed_format <- function(file, format) {
    formats <- names(.gbed_format_columns)
    if (is.null(format)) {
        for (f in setdiff(formats, "bed")) {
            if (grepl(sprintf("\\.%s(\\.gz)?$", f), file, ignore.case = TRUE)) {
                return(f)
            }
        }
        return("bed")
    }
    if (!is.character(format) || length(format) != 1 || !(format %in% formats)) {
        stop(sprintf("format must be one of %s", paste0("\"", formats, "\"", collapse = ", ")), call. = FALSE)
    }
    format
}


#' Import intervals from a BED file
#'
#' Reads a BED file, plain or gzipped, and returns a misha 1D intervals data
#' frame. Track/browser/comment header lines are skipped automatically.
#' Chromosome names are normalized through the active database's
#' \code{CHROM_ALIAS} mechanism (so \code{chr1} <-> \code{1} works without
#' explicit configuration).
#'
#' BED is already 0-based half-open, so coordinates are taken as-is.
#'
#' A bigBed file (recognized by its first bytes, whatever its name) is read
#' natively. Its columns are chrom, start, end and then its other fields in
#' the file's order, named by the file's autoSql: fields of a numeric autoSql
#' type (int, uint, short, ushort, byte, ubyte, float, double, bigint) are
#' numeric, the others (string, lstring, char[n], enum, set, arrays) are kept
#' as the text stored, and so is itemRgb (BED field 9, "R,G,B" text although
#' autoSql declares it a uint). \code{name}, \code{score} and \code{strand}
#' apply to the fields of those names. The fields of a bigBed without autoSql
#' get the names UCSC's tools give them (name, score, strand, thickStart,
#' thickEnd, reserved, blockCount, blockSizes, chromStarts, ...).
#' As in \code{\link{gtrack.import}} of a bigWig, records on chromosomes the
#' database lacks are skipped with a message (a warning if one of them looks
#' like a primary chromosome), and records past the end of their chromosome
#' are clipped to it (dropped if they start past it) with a warning.
#' \code{format} must be \code{NULL} for a bigBed.
#'
#' ENCODE narrowPeak (BED6+4) and broadPeak (BED6+3) files carry extra
#' columns, which are added after the BED columns under their UCSC names:
#' \code{signalValue}, \code{pValue} and \code{qValue} (numeric) for both,
#' and \code{peak} (integer) for narrowPeak. \code{peak} is the summit's
#' offset from \code{start}; -1 means no summit was called, and is kept
#' as-is.
#'
#' By default the intervals are sorted by chrom and start. With
#' \code{keep_order = TRUE} they stay in the file's order, so row \code{i}
#' is the \code{i}-th data line, as peak IDs that are row numbers expect.
#' The functions below accept unsorted intervals. \code{gextract},
#' \code{gscreen}, \code{gintervals.canonic} and the set operations return
#' their rows in genomic order (\code{gextract}'s \code{intervalID} column
#' gives the input row), while \code{gseq.extract},
#' \code{gintervals.annotate},
#' \code{gintervals.normalize} and \code{gintervals.summary} return one row
#' per input row in input order. \code{gintervals()} sorts its input.
#'
#' @param file path to a BED file (\code{.bed} or \code{.bed.gz}) or a
#'   bigBed file. Zip archives are not supported - unzip them first.
#' @param name if \code{TRUE} and a 4th column exists, include it as
#'   \code{name}.
#' @param score if \code{TRUE} and a 5th (numeric) column exists, include
#'   it as \code{score}.
#' @param strand if \code{TRUE} and a 6th column exists, include it as
#'   \code{strand} (mapped to \code{1}/\code{-1}/\code{0}).
#' @param keep_order if \code{TRUE}, return the intervals in the file's
#'   order (header and comment lines skipped) instead of sorting them.
#' @param format one of \code{"bed"}, \code{"narrowPeak"} or
#'   \code{"broadPeak"}. \code{NULL} guesses from the file name: a name
#'   ending in \code{.narrowPeak} or \code{.narrowPeak.gz} (any case) is
#'   narrowPeak, \code{.broadPeak} or \code{.broadPeak.gz} is broadPeak,
#'   anything else is BED.
#' @return A 1D intervals data frame, sorted by chrom and start unless
#'   \code{keep_order} is \code{TRUE}.
#' @seealso \code{\link{gintervals.import_gff}},
#'   \code{\link{gintervals.import_vcf}}.
#' @keywords ~intervals ~import ~BED
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' f <- tempfile(fileext = ".narrowPeak")
#' writeLines(c(
#'     "chr1\t20000\t20400\tpeak_1\t500\t.\t8.1\t12.3\t10.2\t150",
#'     "chr1\t10000\t10300\tpeak_2\t800\t.\t9.4\t15.0\t12.8\t120"
#' ), f)
#' peaks <- gintervals.import_bed(f, keep_order = TRUE)
#' peaks
#'
#' # 200 bp windows centred on the summits, in the file's order: the summit
#' # is at (start + end) %/% 2. Drop rows with peak = -1 (no summit) first.
#' summit <- peaks$start + peaks$peak
#' windows <- transform(peaks, start = summit - 100, end = summit + 100, peak = 100L)
#' windows
#'
#' @export
gintervals.import_bed <- function(file = NULL, name = TRUE, score = TRUE, strand = TRUE, keep_order = FALSE, format = NULL) {
    if (is.null(file)) {
        stop("Usage: gintervals.import_bed(file, name = TRUE, score = TRUE, strand = TRUE, keep_order = FALSE, format = NULL)", call. = FALSE)
    }
    .gcheckroot()
    if (!file.exists(file)) {
        stop(sprintf("BED file %s does not exist", file), call. = FALSE)
    }
    if (!is.logical(keep_order) || length(keep_order) != 1 || is.na(keep_order)) {
        stop("keep_order must be TRUE or FALSE", call. = FALSE)
    }
    if (.gis_bigbed_file(file)) {
        if (!is.null(format)) {
            stop(sprintf("format cannot be given for bigBed file %s: a bigBed names its columns in its autoSql", file), call. = FALSE)
        }
        df <- .gread_bigbed(file)
        if (nrow(df) == 0) {
            stop(sprintf("BED file %s appears to be empty or contains no data intervals", file), call. = FALSE)
        }
        if (!name) {
            df$name <- NULL
        }
        if (!score) {
            df$score <- NULL
        }
        if (!strand) {
            df$strand <- NULL
        }
        if (!is.null(df[["score"]])) {
            df$score <- suppressWarnings(as.numeric(df[["score"]]))
        }
        if (!is.null(df[["strand"]])) {
            df$strand <- .gparse_strand_vec(df[["strand"]], context = sprintf("BED file %s", file))
        }
        if (keep_order) {
            return(df)
        }
        return(.gsort_intervals_df(df))
    }

    format <- .gbed_format(file, format)
    format_cols <- .gbed_format_columns[[format]]

    bed <- .gread_bed_table(file)
    n <- ncol(bed)
    if (length(format_cols) && n < 6 + length(format_cols)) {
        stop(sprintf(
            "BED file %s has %d columns, but format \"%s\" needs %d",
            file, n, format, 6 + length(format_cols)
        ), call. = FALSE)
    }

    starts <- suppressWarnings(as.numeric(bed[[2]]))
    ends <- suppressWarnings(as.numeric(bed[[3]]))
    if (any(is.na(starts)) || any(is.na(ends))) {
        stop(sprintf("Non-numeric coordinates detected in BED file %s", file), call. = FALSE)
    }

    df <- data.frame(
        chrom = .gchroms(as.character(bed[[1]])),
        start = starts,
        end = ends,
        stringsAsFactors = FALSE
    )

    if (n >= 6 && strand) {
        df$strand <- .gparse_strand_vec(bed[[6]], context = sprintf("BED file %s", file))
    }
    if (n >= 4 && name) {
        df$name <- as.character(bed[[4]])
    }
    if (n >= 5 && score) {
        df$score <- suppressWarnings(as.numeric(as.character(bed[[5]])))
    }
    for (i in seq_along(format_cols)) {
        df[[format_cols[i]]] <- suppressWarnings(as.numeric(as.character(bed[[6 + i]])))
    }
    if (format == "narrowPeak") {
        # an offset that is not a whole number (or is missing) would silently
        # shift every window centred on it
        bad <- !is.finite(df$peak) | df$peak != round(df$peak)
        if (any(bad)) {
            i <- which(bad)[1]
            stop(sprintf(
                "narrowPeak file %s: peak (column 10) must be a whole number, got \"%s\" at data row %d",
                file, bed[[10]][i], i
            ), call. = FALSE)
        }
        df$peak <- as.integer(df$peak)
    }

    if (keep_order) {
        return(df)
    }
    .gsort_intervals_df(df)
}


#' Import intervals from a GFF/GTF file
#'
#' Reads a GFF3 or GTF file (optionally gzipped) and returns a misha 1D
#' intervals data frame. GFF/GTF are 1-based and inclusive on both ends;
#' coordinates are converted to 0-based half-open by subtracting 1 from
#' \code{start} and leaving \code{end} as-is. The sequences after a
#' \code{##FASTA} line are not read.
#'
#' Chromosome names are normalized through the active database's
#' \code{CHROM_ALIAS} mechanism.
#'
#' @param file path to a GFF/GTF file.
#' @param feature optional feature-type filter (column 3 of GFF). Pass a
#'   character vector to keep only those types (e.g. \code{"exon"},
#'   \code{c("gene", "transcript")}).
#' @param strand if \code{TRUE}, include the \code{strand} column (1, -1
#'   or 0, the last for \code{.} and \code{?}).
#' @param attrs if \code{TRUE}, include the raw attributes string as
#'   column \code{attrs}. The attribute string is not parsed.
#' @return A 1D intervals data frame with columns chrom, start, end, and
#'   optionally strand, type, source, score, attrs.
#' @seealso \code{\link{gintervals.import_bed}},
#'   \code{\link{gintervals.import_vcf}}.
#' @keywords ~intervals ~import ~GFF ~GTF
#' @export
gintervals.import_gff <- function(file = NULL, feature = NULL, strand = TRUE, attrs = TRUE) {
    if (is.null(file)) {
        stop("Usage: gintervals.import_gff(file, feature = NULL, strand = TRUE, attrs = TRUE)", call. = FALSE)
    }
    .gcheckroot()
    if (!file.exists(file)) {
        stop(sprintf("GFF file %s does not exist", file), call. = FALSE)
    }

    gff <- .gread_table_filtered(file, "^#", end_pat = "^##FASTA")
    if (is.null(gff) || nrow(gff) == 0) {
        stop(sprintf("GFF file %s appears to be empty or contains no records", file), call. = FALSE)
    }
    if (ncol(gff) < 8) {
        stop(sprintf("GFF file %s appears to be malformed (expected at least 8 tab-separated columns, got %d)", file, ncol(gff)), call. = FALSE)
    }

    if (!is.null(feature)) {
        keep <- gff[[3]] %in% feature
        gff <- gff[keep, , drop = FALSE]
        if (nrow(gff) == 0) {
            stop(sprintf(
                "No records of feature type(s) %s found in GFF file %s",
                paste(feature, collapse = ", "), file
            ), call. = FALSE)
        }
    }

    starts1 <- suppressWarnings(as.numeric(gff[[4]]))
    ends1 <- suppressWarnings(as.numeric(gff[[5]]))
    if (any(is.na(starts1)) || any(is.na(ends1))) {
        stop(sprintf("Non-numeric coordinates detected in GFF file %s", file), call. = FALSE)
    }

    df <- data.frame(
        chrom = .gchroms(as.character(gff[[1]])),
        start = starts1 - 1,
        end = ends1,
        stringsAsFactors = FALSE
    )

    if (strand) {
        strands <- as.character(gff[[7]])
        strands[strands %in% "?"] <- "." # GFF3: a strand that is not known
        df$strand <- .gparse_strand_vec(strands, context = sprintf("GFF file %s", file))
    }
    df$source <- as.character(gff[[2]])
    df$type <- as.character(gff[[3]])
    score_num <- suppressWarnings(as.numeric(as.character(gff[[6]])))
    df$score <- score_num
    if (attrs && ncol(gff) >= 9) {
        df$attrs <- as.character(gff[[9]])
    }

    .gsort_intervals_df(df)
}


#' Import intervals from a VCF file
#'
#' Reads a VCF/VCF.gz file and returns a misha 1D intervals data frame
#' with one row per record. VCF is 1-based; \code{start} is set to
#' \code{POS - 1} and \code{end} is set to \code{POS - 1 + nchar(REF)},
#' yielding a 0-based half-open span covering the reference allele.
#'
#' Chromosome names are normalized through the active database's
#' \code{CHROM_ALIAS} mechanism.
#'
#' Multi-allelic records are kept as a single row; the \code{ALT} column
#' contains the original comma-separated string.
#'
#' @param file path to a VCF/VCF.gz file.
#' @param info if \code{TRUE}, include the raw INFO column as
#'   \code{info}. The string is not parsed.
#' @return A 1D intervals data frame with columns chrom, start, end, and
#'   id, ref, alt, qual, filter, optionally info.
#' @seealso \code{\link{gintervals.import_bed}},
#'   \code{\link{gintervals.import_gff}}.
#' @keywords ~intervals ~import ~VCF
#' @export
gintervals.import_vcf <- function(file = NULL, info = TRUE) {
    if (is.null(file)) {
        stop("Usage: gintervals.import_vcf(file, info = TRUE)", call. = FALSE)
    }
    .gcheckroot()
    if (!file.exists(file)) {
        stop(sprintf("VCF file %s does not exist", file), call. = FALSE)
    }

    vcf <- .gread_table_filtered(file, "^#")
    if (is.null(vcf) || nrow(vcf) == 0) {
        stop(sprintf("VCF file %s appears to be empty or contains no records", file), call. = FALSE)
    }
    if (ncol(vcf) < 5) {
        stop(sprintf("VCF file %s appears to be malformed (expected at least 5 tab-separated columns, got %d)", file, ncol(vcf)), call. = FALSE)
    }

    pos <- suppressWarnings(as.numeric(vcf[[2]]))
    if (any(is.na(pos))) {
        stop(sprintf("Non-numeric POS detected in VCF file %s", file), call. = FALSE)
    }
    ref <- as.character(vcf[[4]])
    ref_len <- nchar(ref)
    if (any(ref_len < 1)) {
        stop(sprintf("Empty REF allele detected in VCF file %s", file), call. = FALSE)
    }

    df <- data.frame(
        chrom = .gchroms(as.character(vcf[[1]])),
        start = pos - 1,
        end = pos - 1 + ref_len,
        stringsAsFactors = FALSE
    )
    df$id <- as.character(vcf[[3]])
    df$ref <- ref
    df$alt <- as.character(vcf[[5]])
    if (ncol(vcf) >= 6) df$qual <- suppressWarnings(as.numeric(as.character(vcf[[6]])))
    if (ncol(vcf) >= 7) df$filter <- as.character(vcf[[7]])
    if (info && ncol(vcf) >= 8) df$info <- as.character(vcf[[8]])

    .gsort_intervals_df(df)
}


#' Read the records of a bigWig file that overlap intervals
#'
#' Reads the records of a bigWig file over a set of intervals without
#' importing the file into a track. Only the data blocks that the file's index
#' places over the intervals are read and decompressed, so reading a few
#' thousand regions of a large bigWig is fast.
#'
#' Each record that overlaps \code{intervals} is returned once, whole (not
#' clipped to the intervals), also when it overlaps several of them, and the
#' records are sorted by chrom and start. The full-resolution records are read
#' (bedGraph, variableStep and fixedStep sections alike), never the zoom
#' levels; zero-length records are skipped. As in \code{\link{gtrack.import}},
#' chromosome names are matched to the database through its aliases
#' (\code{chr1} <-> \code{1}, ...), a file none of whose chromosomes the
#' database has is an error, and a record that runs past the end of its
#' chromosome is clipped to it (dropped if it starts past it) with a warning.
#' With \code{intervals = NULL}, records on chromosomes the database lacks are
#' skipped with a message, or a warning if one of them looks like a primary
#' chromosome. If no record overlaps \code{intervals}, the result is a data
#' frame of no rows with the same columns (a sparse signal often has no record
#' over a region); with \code{intervals = NULL}, a file of no records is an
#' error.
#'
#' The result works directly as the source of a value-based virtual track
#' (\code{\link{gvtrack.create}}), which computes the signal over intervals
#' without importing the file. \code{func = "sum"} adds up the values of the
#' records an interval touches, each counted once; \code{"weighted.sum"} weighs
#' each by the number of its bases inside the interval, which is the sum of the
#' signal over the interval's bases. An interval that no record overlaps gets
#' \code{NaN} from \code{sum}, \code{weighted.sum}, \code{avg}, \code{min},
#' \code{max} and \code{lse}, and 0 from \code{size} and \code{exists}.
#'
#' @param file path to a bigWig file.
#' @param intervals intervals to read the records of. \code{NULL} reads all
#'   the records of the file.
#' @return A data frame with columns chrom, start, end and value.
#' @seealso \code{\link{gtrack.import}}, \code{\link{gvtrack.create}},
#'   \code{\link{gintervals.import_bed}}.
#' @keywords ~intervals ~import ~bigwig
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' # dense_track.bw holds only chr1 and chr2, positions 0-5000, of the example
#' # database's dense_track: no record overlaps intervals outside them
#' f <- system.file("extdata", "dense_track.bw", package = "misha")
#' peaks <- gintervals(c(1, 2), c(1000, 3000), c(1500, 3600))
#' signal <- gintervals.import_bigwig(f, peaks)
#' head(signal)
#'
#' # the signal summed over each peak's bases, without importing the file
#' gvtrack.create("sig", src = signal, func = "weighted.sum")
#' gextract("sig", peaks, iterator = peaks)
#'
#' @export
gintervals.import_bigwig <- function(file, intervals = NULL) {
    .gcheckroot()
    if (!file.exists(file)) {
        stop(sprintf("bigWig file %s does not exist", file), call. = FALSE)
    }
    .gcall("gintervals_import_bigwig", path.expand(file), intervals, .misha_env())
}
