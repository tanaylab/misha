# Track import functions and helpers

# Internal helpers for gtrack.import
.gtrack_is_bed_path <- function(path) {
    grepl("\\.bed(\\.(gz|zip))?$", path, ignore.case = TRUE, perl = TRUE)
}

.gtrack_read_bed <- function(file) {
    bed <- .gread_bed_table(file)

    chrom <- as.character(bed[[1]])
    start <- suppressWarnings(as.numeric(bed[[2]]))
    end <- suppressWarnings(as.numeric(bed[[3]]))

    if (any(is.na(start)) || any(is.na(end))) {
        stop(sprintf("Non-numeric coordinates detected in BED file %s", file), call. = FALSE)
    }

    values <- rep(1, nrow(bed))
    if (ncol(bed) >= 5) {
        score <- suppressWarnings(as.numeric(bed[[5]]))
        if (!all(is.na(score))) {
            values <- ifelse(is.na(score), 1, score)
        }
    }

    intervals_df <- data.frame(
        chrom = chrom,
        start = start,
        end = end,
        stringsAsFactors = FALSE
    )

    list(intervals = intervals_df, values = values)
}

# BED files from other tools often have records that run past the end of the chromosome, or that are empty.
# Clips the first to the chromosome end and drops records left empty (zero length, or starting at or past the
# end), which the track creators would reject, and sets $warning to a message giving the counts, if any. Fails
# when no record is left. The chromosomes of bed must exist in the database.
.gtrack_bed_fit_chroms <- function(bed, file) {
    allgenome <- get("ALLGENOME", envir = .misha)[[1]]
    iv <- bed$intervals
    sizes <- allgenome$end[match(as.character(.gchroms(iv$chrom)), as.character(allgenome$chrom))]
    # an inverted record (start > end) is left for the creator to reject
    past <- iv$end > sizes & iv$start <= iv$end
    end <- ifelse(past, sizes, iv$end)
    empty <- iv$end == iv$start | (past & end <= iv$start)
    num_clipped <- sum(past & !empty)
    if (length(empty) && all(empty)) {
        stop(sprintf(
            "BED file %s: all of its %d record(s) are empty (zero length, or starting at or past the end of their chromosome): nothing to import",
            file, length(empty)
        ), call. = FALSE)
    }
    if (num_clipped || any(empty)) {
        iv$end <- end
        bed$intervals <- iv[!empty, , drop = FALSE]
        bed$values <- bed$values[!empty]
        bed$warning <- sprintf(
            "BED file %s: %d record(s) running past the end of their chromosome were clipped to it, and %d empty record(s) (zero length, or starting at or past the chromosome end) were dropped",
            file, num_clipped, sum(empty)
        )
    }
    bed
}

.gtrack_set_created_attrs <- function(trackstr, description, created_by, attrs) {
    .gtrack.attr.set(trackstr, "created.by", created_by, TRUE)
    .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
    .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
    .gtrack.attr.set(trackstr, "description", description, TRUE)

    if (!is.null(attrs)) {
        if (is.null(names(attrs)) || any(names(attrs) == "")) {
            stop("attrs must be a named vector or list", call. = FALSE)
        }
        for (attr_name in names(attrs)) {
            .gtrack.attr.set(trackstr, attr_name, attrs[[attr_name]], FALSE)
        }
    }
}


#' Creates a track from WIG / BigWig / BedGraph / BED / tab-delimited file
#'
#' Creates a track from WIG / BigWig / BedGraph / BED / tab-delimited file
#'
#' This function creates a track from WIG / BigWig / BedGraph / tab-delimited
#' file. Zipped files are supported (file name must have '.gz' or '.zip' suffix).
#'
#' BigWig files are read directly at full resolution (zoom levels are not
#' used). A truncated bigWig is an error.
#'
#' Tab-delimited files must start with a header line with the following column
#' names (tab-separated): 'chrom', 'start', 'end', and exactly one value column
#' name (e.g. 'value'). Each subsequent line provides a single interval:
#' - chrom: chromosome name (e.g. 'chr1')
#' - start: 0-based start coordinate (inclusive)
#' - end: 0-based end coordinate (exclusive)
#' - value: numeric value (floating point allowed); exactly one value column is supported
#'
#' Columns must be separated by tabs. Coordinates must refer to chromosomes
#' existing in the current genome. Missing values can be specified as 'NaN'.
#'
#' Chromosome names are matched against the genome database through the
#' chromosome alias chain (\code{chr1} <-> \code{1}, \code{M} <-> \code{MT},
#' and \code{<groot>/chrom_aliases.tsv} if present). If the file names
#' chromosomes and none of them can be matched, 'gtrack.import' fails instead of
#' creating an empty track; a file with no chromosome records at all is not an
#' error and still imports as an empty track. If only some of the names can be
#' matched, the rest of the file is imported and the unmatched names are
#' reported: a message for contigs the database does not have (unplaced
#' scaffolds, patches), a warning when the unmatched name looks like a primary
#' chromosome, since that suggests a naming mismatch.
#'
#' BED files (.bed/.bed.gz/.bed.zip) are also supported. If the BED 'score'
#' column (5th column) exists and is numeric, it is used as the interval value;
#' otherwise a constant value of 1 is used. For BED inputs, 'binsize' controls
#' the output type: if 'binsize' is 0 the track is 'Sparse'; otherwise the track
#' is 'Dense' with bin-averaged values based on overlaps with BED intervals (and
#' 'defval' for regions not covered). Empty BED records (zero length) are
#' dropped; a BED file with no record left is an error.
#'
#' In every format, records that run past the end of their chromosome are
#' clipped to it, and records that start at or past the end are dropped, with
#' one warning giving the counts.
#'
#' If 'binsize' is 0 the resulted track is created in 'Sparse' format.
#' Otherwise the 'Dense' format is chosen with a bin size equal to 'binsize'.
#' The values that were not defined in input file file are substituted by
#' 'defval' value.
#'
#' 'description' is added as a track attribute.
#'
#' When multiple databases are connected via \code{\link{gsetroot}}, the track
#' is created in the current working directory (.misha$GWD), which defaults to the
#' last connected database. Use \code{\link{gdir.cd}} with an absolute path to
#' change where new tracks are created.
#'
#' @param track track name
#' @param description a character string description
#' @param file file path. A Parquet file (recognized by its first bytes, whatever its name)
#' is imported when it has exactly one value column besides 'chrom', 'start' and 'end';
#' it always makes a dense track, so 'binsize' must be > 0, and the column's field metadata
#' becomes attributes of the track as in \code{\link{gtrack.import_parquet}} ('attrs' wins
#' over it). Use \code{\link{gtrack.import_parquet}} for several columns.
#' @param binsize bin size of the newly created 'Dense' track or '0' for a
#' 'Sparse' track
#' @param defval default track value
#' @param attrs a named vector or list of attributes to be set on the track after import
#' @param func per-bin aggregation of the values of a 'Dense' track (positive
#' 'binsize'), as in \code{\link{gtrack.create_dense}}: one of
#' \code{"weighted.mean"} (default), \code{"weighted.sum"}, \code{"max"},
#' \code{"min"}, \code{"median"}, \code{"count"} and \code{"coverage"}.
#' \code{func = "coverage"} on a BED file without scores gives a pileup track
#' (mean number of records per base). A bin gets what
#' \code{\link{gtrack.create_dense}} gives it for the records of the file and
#' 'defval'. Must be left at the default for a 'Sparse' track ('binsize' 0) and
#' for a Parquet file.
#' @return None.
#' @seealso \code{\link{gtrack.import_set}}, \code{\link{gtrack.rm}},
#' \code{\link{gtrack.info}}, \code{\link{gdir.create}}, \code{\link{gextract}}
#' @keywords ~wig ~bigwig ~bedgraph ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' \donttest{
#' gdb.init_examples()
#'
#' # Create a simple WIG file for demonstration
#' temp_file <- tempfile(fileext = ".wig")
#' writeLines(c(
#'     "track type=wiggle_0 name=\"example track\"",
#'     "fixedStep chrom=chr1 start=1 step=1",
#'     "1.5",
#'     "2.0",
#'     "1.8",
#'     "3.2"
#' ), temp_file)
#'
#' # Basic import
#' gtrack.import("example_track", "Example track from WIG file",
#'     temp_file,
#'     binsize = 1
#' )
#' gtrack.info("example_track")
#' gtrack.rm("example_track", force = TRUE)
#'
#' # Import with custom attributes
#' attrs <- c("author" = "researcher", "version" = "1.0", "experiment" = "test")
#' gtrack.import("example_track_with_attrs", "Example track with attributes",
#'     temp_file,
#'     binsize = 1, attrs = attrs
#' )
#'
#' # Check that attributes were set
#' gtrack.attr.get("example_track_with_attrs", "author")
#' gtrack.attr.get("example_track_with_attrs", "version")
#' gtrack.attr.get("example_track_with_attrs", "experiment")
#'
#' # Clean up
#' gtrack.rm("example_track_with_attrs", force = TRUE)
#' }
#'
#' @export gtrack.import
gtrack.import <- function(track = NULL, description = NULL, file = NULL, binsize = NULL, defval = NaN, attrs = NULL, func = "weighted.mean") {
    if (is.null(substitute(track)) || is.null(description) || is.null(file)) {
        stop("Usage: gtrack.import(track, description, file, binsize, defval = NaN, attrs = NULL, func = \"weighted.mean\")", call. = FALSE)
    }

    valid_funcs <- c("weighted.mean", "weighted.sum", "max", "min", "median", "count", "coverage")
    if (!is.character(func) || length(func) != 1L || !(func %in% valid_funcs)) {
        stop(sprintf(
            "Invalid 'func': must be one of %s",
            paste0("\"", valid_funcs, "\"", collapse = ", ")
        ), call. = FALSE)
    }
    if (func != "weighted.mean" && (is.null(binsize) || is.na(binsize) || binsize <= 0)) {
        stop(sprintf("func = \"%s\" needs a positive binsize: a Sparse track has no bins to aggregate in", func), call. = FALSE)
    }
    func_canonical <- if (func == "median") "weighted.median" else func
    func_suffix <- if (func == "weighted.mean") "" else sprintf(", func = \"%s\"", func)

    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)
    retv <- 0

    tmp.dirname <- ""
    file.original <- file
    bed_parsed <- NULL
    used_bed <- FALSE

    # File-preparation phase: unzip. tmp.dirname must
    # be cleaned regardless of whether track create succeeds.
    tryCatch(
        {
            report.progress <- FALSE
            is_bed_input <- .gtrack_is_bed_path(file)

            if (length(grep("^.+\\.gz$", file, perl = TRUE)) || length(grep("^.+\\.zip$", file, perl = TRUE))) {
                message("Unzipping...\n")
                report.progress <- TRUE
                tmp.dirname <- tempfile()
                if (!.gwith_umask(dir.create(tmp.dirname, recursive = TRUE, mode = "0777"))) {
                    stop(sprintf("Failed to create a directory %s", tmp.dirname), call. = FALSE)
                }

                file.unzipped <- paste(tmp.dirname, "/", basename(gsub("\\.(gz|zip)$", "", file, perl = TRUE)), sep = "")
                retv <- system(sprintf("gunzip -q -c %s > %s", shQuote(file), shQuote(file.unzipped)), intern = FALSE)
                if (retv != 0) {
                    stop(sprintf("Failed to unzip file %s", file), call. = FALSE)
                }
                file <- file.unzipped
            }

            pq_columns <- NULL
            if (file.exists(file) && identical(readBin(file, "raw", 4), charToRaw("PAR1"))) {
                if (is.null(binsize) || is.na(binsize) || binsize == 0) {
                    stop("Parquet import creates dense tracks; binsize must be > 0", call. = FALSE)
                }
                if (func != "weighted.mean") {
                    stop("func is not supported for a Parquet file: its bins are the weighted mean of the values", call. = FALSE)
                }
                pq_columns <- .gcall("parquet_columns", file, file.original, .misha_env())$name
                pq_columns <- setdiff(pq_columns, c("chrom", "start", "end"))
                if (length(pq_columns) != 1) {
                    stop(sprintf(
                        "gtrack.import needs a Parquet file with exactly one value column, but %s has %d (%s); use gtrack.import_parquet to import several columns",
                        file.original, length(pq_columns), paste(pq_columns, collapse = ", ")
                    ), call. = FALSE)
                }
                pq_metadata <- .gcall("parquet_field_metadata", file, file.original, pq_columns, .misha_env())
            } else if (is_bed_input || length(grep("^.+\\.bed$", file, perl = TRUE))) {
                message("Importing BED file...\n")
                report.progress <- TRUE
                bed_parsed <- .gtrack_read_bed(file)
                used_bed <- TRUE
                # the creators accept only chromosomes of the database: drop the others here, and report
                # them once the track is created, as the other formats do
                bed_chroms <- unique(bed_parsed$intervals$chrom)
                bed_known <- .gcall("gimport_check_chroms", bed_chroms, file.original, FALSE, .misha_env())
                if (!all(bed_known)) {
                    keep <- bed_parsed$intervals$chrom %in% bed_chroms[bed_known]
                    bed_parsed$intervals <- bed_parsed$intervals[keep, , drop = FALSE]
                    bed_parsed$values <- bed_parsed$values[keep]
                }
                bed_parsed <- .gtrack_bed_fit_chroms(bed_parsed, file.original)
            }

            if (!used_bed && report.progress) {
                message("Converting to track...\n")
            }

            .gtrack.create_atomic(trackstr, function() {
                if (!is.null(pq_columns)) {
                    pq_stage <- .misha$.create_dir_override
                    assign(".create_dir_override", NULL, envir = .misha)
                    if (!.gwith_umask(dir.create(pq_stage, mode = "0777"))) {
                        stop(sprintf("Failed to create a directory %s", pq_stage), call. = FALSE)
                    }
                    .gcall("gtrackimportparquet", pq_stage, file, file.original, pq_columns, binsize, defval, .misha_env())
                } else if (used_bed) {
                    if (!is.null(binsize) && !is.na(binsize) && binsize > 0) {
                        intervalData <- data.frame(
                            chrom = bed_parsed$intervals$chrom,
                            start = bed_parsed$intervals$start,
                            end = bed_parsed$intervals$end,
                            value = as.numeric(bed_parsed$values)
                        )
                        .gcall("gtrack_create_dense", trackstr, intervalData, binsize, defval, func_canonical, .misha_env())
                    } else {
                        .gcall("gtrack_create_sparse", trackstr, bed_parsed$intervals, bed_parsed$values, .misha_env())
                    }
                    .gcall("gimport_check_chroms", bed_chroms, file.original, TRUE, .misha_env())
                    if (!is.null(bed_parsed$warning)) {
                        warning(bed_parsed$warning, call. = FALSE)
                    }
                } else {
                    # file may be a temporary unzipped copy that is
                    # deleted before this call returns; file.original is what the user
                    # asked for, and is what C++ names in its diagnostics.
                    .gcall("gtrackimportwig", trackstr, file, file.original, binsize, defval, func_canonical, .misha_env())
                }
            })

            final_dir <- .track_dir(trackstr)
            success <- FALSE
            tryCatch(
                {
                    .gdb.add_track(trackstr)
                    if (used_bed) {
                        bed_binsize <- if (!is.null(binsize) && !is.na(binsize) && binsize > 0) binsize else 0
                        .gtrack_set_created_attrs(trackstr, description, sprintf("gtrack.import(%s, description, \"%s\", %d, %g, attrs%s)", trackstr, file.original, bed_binsize, defval, func_suffix), attrs)
                    } else {
                        .gtrack_set_created_attrs(trackstr, description, sprintf("gtrack.import(%s, description, \"%s\", %d, %g, attrs%s)", trackstr, file.original, binsize, defval, func_suffix), attrs)
                        if (!is.null(pq_columns)) {
                            .gtrack_restore_parquet_attrs(trackstr, pq_metadata[[pq_columns]], description, names(attrs))
                        }
                    }

                    # If database is indexed, automatically convert the track to indexed format
                    if (.gdb.is_indexed()) {
                        gtrack.convert_to_indexed(trackstr)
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
        },
        finally = {
            if (tmp.dirname != "") {
                unlink(tmp.dirname, recursive = TRUE)
            }
        }
    )
    invisible(0)
}


# Returns TRUE if `path` looks like a BAM file (bgzip magic 1f 8b 08 04 in
# the first 4 bytes). BAM files renamed away from `.bam` are still detected.
# With `payload = TRUE` the decompressed stream must also start with "BAM\1",
# which tells a BAM from bgzipped text (SAM, 10x fragments.tsv.gz).
# Returns FALSE on any read error or non-character/NA input.
.is_bam_file <- function(path, payload = FALSE) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path)) {
        return(FALSE)
    }
    # a FIFO (size 0) must not be read here: that would consume its stream
    size <- file.info(path, extra_cols = FALSE)$size
    if (is.na(size) || size == 0) {
        return(FALSE)
    }
    bytes <- tryCatch(
        readBin(path, what = "raw", n = 4),
        error = function(e) raw(0)
    )
    if (length(bytes) != 4L || !identical(as.integer(bytes), c(0x1fL, 0x8bL, 0x08L, 0x04L))) {
        return(FALSE)
    }
    if (!payload) {
        return(TRUE)
    }
    read_payload <- function() {
        con <- gzfile(path, "rb")
        on.exit(close(con))
        readBin(con, what = "raw", n = 4)
    }
    payload <- tryCatch(read_payload(), error = function(e) raw(0))
    identical(payload, as.raw(c(0x42, 0x41, 0x4d, 0x01)))
}

#' Creates a track from a file of mapped sequences
#'
#' Creates a track from a file of mapped sequences.
#'
#' This function creates a track from a file of mapped sequences. The file can
#' be in SAM format, in a general TAB delimited text format where each line
#' describes a single read, in gzipped variants of either (`.sam.gz`,
#' `.tsv.gz`), or in BAM format (detected from its content and read by misha
#' itself; `samtools` is not needed). Without 'paired', any bgzipped file is
#' read as SAM.
#' 'file' may also be a named pipe (FIFO) carrying SAM or text, plain or
#' gzipped, but not BAM. A pipe is not inspected, so the BAM and bgzip rules
#' above do not apply to it: pass 'cols.order = NULL' for SAM. An import that
#' brings in no read at all gives a warning.
#'
#' For a SAM file 'cols.order' must be set to 'NULL'. BAM records are read as
#' the SAM records they encode, so for BAM input the default
#' `cols.order = c(9, 11, 13, 14)` is treated as SAM mode; passing a non-NULL
#' `cols.order` explicitly with BAM input is an error. A BAM import gives the
#' track that importing the output of `samtools view` gives. A truncated or
#' corrupt BAM file is an error, including one that does not end with the
#' BGZF end-of-file block.
#'
#' For a general TAB delimited text format the following columns must be
#' presented in the file: sequence, chromosome, coordinate and strand. The
#' position of these columns should be specified in 'cols.order' argument. The
#' default value of 'cols.order' is an array of (9, 11, 13, 14) meaning that
#' sequence is expected to be found at column number 9, chromosome - at column
#' 11, coordinate - at column 13 and strand - at column 14. The column indices
#' are 1-based, i.e. the first column is referenced by 1. Valid strand values
#' are '+' or 'F' for forward strand and '-' or 'R' for the reverse strand.
#'
#' In every format, chromosome names are matched against the genome database
#' through the chromosome alias chain, as in \code{\link{gtrack.import}}
#' (\code{chr1} <-> \code{1}, \code{M} <-> \code{MT}, and
#' \code{<groot>/chrom_aliases.tsv} if present). Reads on other chromosomes
#' are counted as unmapped.
#'
#' Coordinates. SAM / BAM 'POS' is 1-based, as the SAM specification defines
#' it, and is converted to the 0-based leftmost aligned base. The 5' end of a
#' reverse-strand read is its rightmost aligned base, from the CIGAR. A mapped
#' SAM record without a CIGAR ('*'), or with a malformed one, is counted as
#' unmapped, as htslib does. In a tab-delimited file the coordinate is the
#' leftmost base of the read, and the 5' end of a reverse read is found from
#' the length of the sequence. With 'one.based = TRUE' the coordinate is read
#' as 1-based and reads are placed as for SAM; Illumina export files (the
#' default 'cols.order' layout) are 1-based. With the default
#' 'one.based = FALSE' a tab-delimited file keeps the placement of earlier
#' misha versions: the coordinate is used as is, which places dense coverage
#' correctly for a 0-based file, but in a sparse track a reverse read is
#' recorded one base past its 5' end.
#'
#' Each read at given coordinate can be "expanded" to cover an interval rather
#' than a single point. The length of the interval is controlled by 'pileup'
#' argument. The direction of expansion depends on the strand value. If
#' 'pileup' is '0', no expansion is performed and the read is converted to a
#' single point. The track is created in sparse format. If 'pileup' is greater
#' than zero, the output track is in dense format. 'binsize' controls the bin
#' size of the dense track.
#'
#' If 'remove.dups' is 'TRUE' the duplicated coordinates are counted only once.
#'
#' For SAM and BAM input, unmapped, secondary, QC-failed and supplementary
#' records (FLAG 0x4, 0x100, 0x200, 0x800) are never imported, and
#' 'min.mapq' drops records with a lower MAPQ.
#'
#' If 'paired' is 'TRUE' each fragment covers its own span instead of being
#' expanded by 'pileup' (which must be 0), and the track is dense with bins of
#' 'binsize'. Each bin holds the mean number of fragments covering its bases
#' (the last, partial bin of a chromosome is also divided by 'binsize').
#' For SAM / BAM input ('cols.order = NULL', or any BAM) the fragment is read
#' from each proper pair (FLAG 0x1 and 0x2 set, 0x8 unset) by its first mate,
#' as [min(POS, PNEXT), min(POS, PNEXT) + |TLEN|), the way MACS3 does with
#' '-f BAMPE': records of second mates (FLAG 0x80) are skipped. The input may be sorted in any order. 'min.mapq' is
#' tested on the first mate only. With 'remove.dups' fragments with the same
#' start and end are counted once. Any other input (not a BAM, and
#' 'cols.order' not set to 'NULL') is read as a fragment file:
#' tab-delimited, 0-based half-open chromosome, start and end in columns 1-3
#' (BED, or a 10x 'fragments.tsv.gz'), lines starting with '#' skipped.
#' Fragment files are taken as already deduplicated, so 'remove.dups' does not
#' apply to them, and 'cols.order' must not be set. Fragments longer than
#' 'max.fraglen' are skipped in both cases. With 'paired' the records of
#' second mates are not counted in the returned statistics.
#'
#' The statistics report 'total' records, 'total.mapped' (imported,
#' duplicates included), 'total.unmapped' (unmapped, unparsable, with an
#' unusable CIGAR, or with its 5' end outside the chromosomes of the
#' database), 'total.dups' and 'total.filtered' (left out by
#' the flag, MAPQ, proper-pair or fragment length filters).
#'
#' 'description' is added as a track attribute.
#'
#' 'gtrack.import_mappedseq' returns the statistics of the conversion process.
#'
#' @param track track name
#' @param description a character string description
#' @param file path to the mapped sequences file (see Description for
#' accepted formats)
#' @param pileup interval expansion
#' @param binsize bin size of a dense track
#' @param cols.order order of sequence, chromosome, coordinate and strand
#' columns in mapped sequences file or NULL if SAM file is used. For BAM
#' input the only accepted values are `NULL` or omission; an explicit
#' non-NULL `cols.order` with BAM input is an error.
#' @param remove.dups if 'TRUE' the duplicated coordinates are counted only
#' once.
#' @param paired if 'TRUE' import paired-end fragments (see Description).
#' @param min.mapq minimal MAPQ of an imported SAM / BAM record.
#' @param max.fraglen maximal fragment length when 'paired' is 'TRUE' ('Inf'
#' for no limit).
#' @param one.based if 'TRUE' the coordinates of a tab-delimited file are
#' 1-based (see Description). Not used for SAM / BAM, which are always 1-based.
#' @return A list of conversion process statistics.
#' @seealso \code{\link{gtrack.rm}}, \code{\link{gtrack.info}},
#' \code{\link{gdir.create}}
#' @keywords ~mapped ~sequence ~track
#' @export gtrack.import_mappedseq
gtrack.import_mappedseq <- function(track = NULL, description = NULL, file = NULL, pileup = 0, binsize = -1, cols.order = c(9, 11, 13, 14), remove.dups = TRUE,
                                    paired = FALSE, min.mapq = 0, max.fraglen = 2000, one.based = FALSE) {
    if (is.null(substitute(track)) || is.null(description) || is.null(file)) {
        stop("Usage: gtrack.import_mappedseq(track, description, file, pileup = 0, binsize = -1, cols.order = c(9, 11, 13, 14), remove.dups = TRUE, paired = FALSE, min.mapq = 0, max.fraglen = 2000, one.based = FALSE)", call. = FALSE)
    }
    .gcheckroot()

    # Any bgzip file is read as SAM (BAM, or a bgzipped SAM) - except with `paired`, where a
    # bgzipped text file is a fragment file (e.g. 10x fragments.tsv.gz).
    sam_input <- .is_bam_file(file, payload = isTRUE(paired))

    # paired fragment files have a fixed layout (chrom, start, end in columns 1-3)
    if (isTRUE(paired) && !missing(cols.order) && !is.null(cols.order) && !sam_input) {
        stop("cols.order is not used for fragment files: columns 1-3 must be chrom, start and end. ",
            "Pass `cols.order = NULL` for a SAM file.",
            call. = FALSE
        )
    }

    # BAM auto-detect: BAM records are read as SAM records, so cols.order
    # must be NULL. Honor the function-arg default (user didn't pass anything)
    # by silently switching; error if the user passed something explicit.
    if (sam_input) {
        if (!missing(cols.order) && !is.null(cols.order)) {
            stop(
                "BAM input forces SAM column layout (without `paired`, any bgzipped file is read as SAM). ",
                "Pass `cols.order = NULL` or omit the argument; for a bgzipped fragment file pass `paired = TRUE`.",
                call. = FALSE
            )
        }
        cols.order <- NULL
    }

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)

    retv <- NULL
    .gtrack.create_atomic(trackstr, function() {
        retv <<- .gcall(
            "gtrackimport_mappedseq", trackstr, file, pileup, binsize, cols.order, remove.dups, paired, min.mapq,
            if (identical(max.fraglen, Inf)) 2^62 else max.fraglen, one.based, .misha_env()
        )
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(
                trackstr, "created.by",
                sprintf(
                    "gtrack.import_mappedseq(%s, description, \"%s\", pileup=%d, binsize=%d, remove.dups=%s%s%s)", trackstr, file, pileup, binsize, remove.dups,
                    if (isTRUE(paired) || min.mapq > 0) sprintf(", paired=%s, min.mapq=%s, max.fraglen=%s", paired, min.mapq, max.fraglen) else "",
                    if (isTRUE(one.based)) ", one.based=TRUE" else ""
                ), TRUE
            )
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

            # If database is indexed, automatically convert the track to indexed format
            if (.gdb.is_indexed()) {
                gtrack.convert_to_indexed(trackstr)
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
    if (retv[[1]][["total.mapped"]] == 0) {
        warning(
            if (!isTRUE(paired)) {
                "No read was imported. A SAM file needs `cols.order = NULL`, a fragment file `paired = TRUE`, and a tab-delimited file a matching `cols.order`."
            } else if (is.null(cols.order)) {
                "No fragment was imported: no record was the first mate of a proper pair that passed the filters."
            } else {
                "No fragment was imported. A SAM file needs `cols.order = NULL`; other files are read as fragments (chrom, start, end)."
            },
            call. = FALSE
        )
    }
    retv
}


#' Creates one or more tracks from multiple WIG / BigWig / BedGraph /
#' tab-delimited files on disk or FTP
#'
#' Creates one or more tracks from WIG / BigWig / BedGraph / tab-delimited
#' files on disk or FTP.
#'
#' This function is similar to 'gtrack.import' however unlike the latter it can
#' create multiple tracks. Additionally the files can be fetched from an FTP
#' server.
#'
#' The files are expected to be in WIG / BigWig / BedGraph / tab-delimited
#' formats. One can learn about the format of the tab-delimited file by running
#' 'gextract' function with a 'file' parameter set to the name of the file.
#' Zipped files are supported (file name must have '.gz' or '.zip' suffix).
#'
#' Files are specified by 'path' argument. 'path' can be also a URL of an FTP
#' server in the form of 'ftp://[address]/[files]'. If 'path' is a URL, the
#' files are first downloaded from FTP server to a temporary directory and then
#' imported to tracks. The temporary directory is created at 'GROOT/downloads'.
#'
#' Regardless whether 'path' is file path or to a URL, it can contain
#' wildcards. Hence multiple files can be imported (and downloaded) at once.
#'
#' If 'binsize' is 0 the resulted tracks are created in 'Sparse' format.
#' Otherwise the 'Dense' format is chosen with a bin size equal to 'binsize'.
#' The values that were not defined in input file file are substituted by
#' 'defval' value.
#'
#' The name of a each created track is of '[track.prefix][filename]' form,
#' where 'filename' is the name of the WIG file. For example, if 'track.prefix'
#' equals to "wigs."" and an input file name is 'mydata', a track named
#' 'wigs.mydata' is created. If 'track.prefix' is 'NULL' no prefix is appended
#' to the name of the created track.
#'
#' Existing tracks are not overwritten and no new directories are automatically
#' created.
#'
#' 'description' is added to the created tracks as an attribute.
#'
#' 'gtrack.import_set' does not stop if an error occurs while importing a file.
#' It rather continues importing the rest of the files.
#'
#' 'gtrack.import_set' returns the names of the files that were successfully
#' imported and those that failed.
#'
#' @param path file path or URL (may contain wildcards)
#' @param description a character string description
#' @param binsize bin size of the newly created 'Dense' track or '0' for a
#' 'Sparse' track
#' @param track.prefix prefix for a track name
#' @param defval default track value
#' @return Names of files that were successfully imported and those that
#' failed.
#' @seealso \code{\link{gtrack.import}}, \code{\link{gwget}},
#' \code{\link{gtrack.rm}}, \code{\link{gtrack.info}},
#' \code{\link{gdir.create}}, \code{\link{gextract}}
#' @keywords ~wig ~bigwig ~bedgraph ~track
#' @export gtrack.import_set
gtrack.import_set <- function(description = NULL, path = NULL, binsize = NULL, track.prefix = NULL, defval = NaN) {
    .gcheckroot()
    .gcheck_writable("create tracks")

    if (is.null(description) || is.null(path) || is.null(binsize)) {
        stop("Usage: gtrack.import_set(description, path, binsize, track.prefix = NULL, defval = NaN)", call. = FALSE)
    }

    if (is.null(substitute(track.prefix))) {
        track.prefix <- ""
    } else {
        track.prefix <- do.call(.gexpr2str, list(substitute(track.prefix)), envir = parent.frame())
    }

    files <- c()
    tmp.dirname <- ""

    tryCatch(
        {
            tmp.dirname <- tempfile(pattern = "", tmpdir = paste(get("GROOT", envir = .misha), "/downloads", sep = ""))
            if (!.gwith_umask(dir.create(tmp.dirname, recursive = TRUE, mode = "0777"))) {
                stop(sprintf("Failed to create a directory %s", tmp.dirname), call. = FALSE)
            }
            protocol <- "ftp://"
            if (substr(path, 1, nchar(protocol)) == protocol) {
                # ftp
                files <- gwget(path, tmp.dirname)

                if (!length(files)) {
                    stop("No files downloaded. Exiting.", call. = FALSE)
                }
            } else {
                # local path (glob); Sys.glob avoids shelling out so a path
                # containing spaces or shell metacharacters works the same way.
                files <- Sys.glob(path)
            }

            files <- files[!file.info(files)$isdir]
            if (!length(files)) {
                stop("No files to import. Exiting.", call. = FALSE)
            }

            files.imported <- c()

            for (file in files) {
                tryCatch(
                    {
                        message(sprintf("Importing file %s", file))
                        # Strip the extension from the file NAME (basename first):
                        # applying the regex to the full path truncated the name at
                        # the first dot in any ancestor directory (e.g. "GSE123.RAW/").
                        file.noext <- gsub("^([^.]+)(\\..*)*$", "\\1", basename(file), perl = TRUE)
                        trackstr <- paste(track.prefix, file.noext, sep = "")

                        .gcall_noninteractive(gtrack.import, trackstr, description, file, binsize, defval)
                        files.imported <- c(files.imported, file)
                        success <- TRUE
                    },
                    error = function(e) {
                        msg <- as.character(e)
                        if (msg == "Error: Command interrupted!\n") {
                            stop("Command interrupted!", call. = FALSE)
                        } else {
                            message(sprintf("%s", msg))
                        }
                    }
                )
            }

            files <- basename(files)
            if (length(files.imported)) {
                files.imported <- basename(files.imported)
            }
            files.failed <- setdiff(files, files.imported)
            res <- new.env()
            if (length(files.failed)) {
                res$files.failed <- files.failed
            }
            if (length(files.imported)) {
                res$files.imported <- files.imported
            }
            as.list(res)
        },
        finally = {
            unlink(tmp.dirname, recursive = TRUE)
        }
    )
}


# Sets the attributes of a track created from a Parquet column from md, the column's field
# metadata (a named character vector), except those the import sets or that describe how the
# source track was stored: created.by, created.date, created.user, type and binsize (set by
# gtrack.create_dense and gsynth), description unless the description given is empty, and the
# names in keep (attributes the caller set)
.gtrack_restore_parquet_attrs <- function(track, md, description, keep = NULL) {
    skip <- c("created.by", "created.date", "created.user", "type", "binsize", if (nzchar(description)) "description", keep)
    md <- md[!is.na(names(md)) & nzchar(names(md)) & !names(md) %in% skip & !is.na(md) & nzchar(md)]
    md <- md[!duplicated(names(md))]
    if (length(md)) {
        table <- as.data.frame(as.list(md), stringsAsFactors = FALSE, check.names = FALSE)
        rownames(table) <- track
        .gtrack.attr.import(table, FALSE, TRUE)
    }
    invisible(NULL)
}


#' Creates dense tracks from the columns of Parquet files
#'
#' Creates one 'Dense' track per value column of one or more Parquet files.
#'
#' The files must have the interval columns 'chrom' (string), 'start' and
#' 'end' (0-based, end exclusive; integers, or floating point numbers that
#' are whole) and one or more value columns (integer or floating point),
#' such as the files \code{\link{gextract}} writes with
#' \code{file = "x.parquet"} or pandas' \code{to_parquet}.
#' 'path' may contain wildcards, so that per-chromosome files import in one
#' call; all the files must have the same value columns. Columns are matched
#' by name, not by position.
#'
#' 'columns' selects the value columns to import, in the order of the
#' created tracks. With 'columns = NULL' every column other than 'chrom',
#' 'start' and 'end' is imported, and a column that is not numeric is an
#' error.
#'
#' The track of column 'col' is named '[track.prefix]col'. All the track
#' names are checked before anything is written: a name must start with a
#' letter and hold only letters, digits, '_' and '.' (columns are never
#' renamed; leave such a column out with 'columns'). Existing tracks are not
#' overwritten and no directories are created.
#'
#' Values are binned as \code{\link{gtrack.import}} bins the same rows read
#' from a tab-delimited file: each bin holds the mean of the values that
#' overlap it, weighted by the overlap. Bases no row covers, and rows whose
#' value is null or NaN, count as 'defval' (unless it is NaN). The rows of a chromosome may
#' be spread over several files and row groups in any order, but may not
#' overlap. Chromosome names are matched through the chromosome alias chain
#' as in \code{\link{gtrack.import}}, with the same reporting of names the
#' database does not have.
#'
#' Rows that run past the end of their chromosome (such as a last 32 bp bin
#' written with 'end = start + 32') are clipped to it, and rows that start at
#' or past the end are dropped, with one warning that gives the counts and the
#' first such row. Messages number the rows of a file from 0, as pyarrow and
#' pandas do.
#'
#' The field metadata of a column in the first file (Arrow field metadata, as
#' \code{\link{gextract}} writes the attributes of a track column, or as
#' pyarrow writes 'pa.field(name, type, metadata = ...)') becomes attributes
#' of its track, except 'created.by', 'created.date' and 'created.user', which
#' the import sets, 'type' and 'binsize', which describe how the source track
#' was stored, and 'description' unless the 'description' argument is an
#' empty string. A file without field metadata imports with only those
#' attributes. See \code{\link{gtrack.attr.set}} for the attributes of model
#' predictions.
#'
#' The import is all or nothing: if it fails or is interrupted, none of the
#' tracks is created.
#'
#' Supported: flat schemas; PLAIN, dictionary and BYTE_STREAM_SPLIT
#' encodings; data pages v1 and v2; UNCOMPRESSED, SNAPPY and GZIP compression.
#' Other compression codecs (e.g. ZSTD) and encodings (e.g.
#' DELTA_BINARY_PACKED) are an error that names them. Unsigned integer columns
#' are read as unsigned; decimal, date, time and timestamp columns are not
#' numbers and are refused.
#'
#' 'description' is added to the created tracks as an attribute.
#'
#' @param description a character string description
#' @param path Parquet file path (may contain wildcards)
#' @param binsize bin size of the newly created 'Dense' tracks (> 0)
#' @param track.prefix prefix for the track names
#' @param columns names of the value columns to import, or NULL for all
#' @param defval default track value
#' @return Names of the created tracks, invisibly.
#' @seealso \code{\link{gtrack.import_set}}, \code{\link{gtrack.import}},
#' \code{\link{gextract}}
#' @keywords ~parquet ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' \donttest{
#' gdb.init_examples()
#'
#' f <- tempfile(fileext = ".parquet")
#' gextract("dense_track", "dense_track * 2", gintervals(1, 0, 10000), iterator = 50, file = f)
#' gtrack.import_parquet("from parquet", f, 50, track.prefix = "pq_", columns = "dense_track")
#' gextract("pq_dense_track", gintervals(1, 0, 200))
#' gtrack.rm("pq_dense_track", force = TRUE)
#' }
#'
#' @export gtrack.import_parquet
gtrack.import_parquet <- function(description, path, binsize, track.prefix = NULL, columns = NULL, defval = NaN) {
    if (missing(description) || missing(path) || missing(binsize) || is.null(description)) {
        stop("Usage: gtrack.import_parquet(description, path, binsize, track.prefix = NULL, columns = NULL, defval = NaN)", call. = FALSE)
    }
    .gcheckroot()

    if (!is.character(path) || length(path) != 1 || is.na(path)) {
        stop("path must be a single string (it may contain wildcards)", call. = FALSE)
    }
    if (!is.numeric(binsize) || length(binsize) != 1 || !is.finite(binsize) || binsize < 0 || binsize != round(binsize) || binsize >= 2^32) {
        stop("binsize must be a positive integer below 2^32", call. = FALSE)
    }
    if (binsize == 0) {
        stop("Parquet import creates dense tracks; binsize must be > 0", call. = FALSE)
    }
    if (!is.numeric(defval) || length(defval) != 1) {
        stop("defval must be a number", call. = FALSE)
    }
    if (is.null(track.prefix)) {
        track.prefix <- ""
    }
    if (!is.character(track.prefix) || length(track.prefix) != 1 || is.na(track.prefix)) {
        stop("track.prefix must be a string", call. = FALSE)
    }

    files <- sort(Sys.glob(path))
    files <- files[!dir.exists(files)]
    if (!length(files)) {
        if (dir.exists(path)) {
            stop(sprintf("%s is a directory; to import the Parquet files in it use path = \"%s\"", path, file.path(path, "*.parquet")), call. = FALSE)
        }
        stop(sprintf("No files match %s", path), call. = FALSE)
    }

    coords <- c("chrom", "start", "end")
    if (is.null(columns)) {
        info <- .gcall("parquet_columns", files[1], files[1], .misha_env())
        info <- info[!info$name %in% coords, ]
        bad <- info$name[!info$type %in% c("int32", "int64", "float", "double")]
        if (length(bad)) {
            stop(sprintf(
                "Column(s) %s of %s are not numeric; choose the columns to import with 'columns'",
                paste(bad, collapse = ", "), files[1]
            ), call. = FALSE)
        }
        columns <- info$name
    }
    if (!is.character(columns) || !length(columns) || anyNA(columns)) {
        stop("No value columns to import", call. = FALSE)
    }
    if (any(columns %in% coords) || anyDuplicated(columns)) {
        stop("columns must be distinct and cannot include chrom, start or end", call. = FALSE)
    }
    # every file has the imported columns, and all have the same value columns (in any order)
    first_values <- NULL
    for (pq_file in files) {
        file_cols <- .gcall("parquet_columns", pq_file, pq_file, .misha_env())$name
        absent <- setdiff(c(coords, columns), file_cols)
        if (length(absent)) {
            stop(sprintf("File %s has no column(s) %s", pq_file, paste(absent, collapse = ", ")), call. = FALSE)
        }
        file_values <- sort(setdiff(file_cols, coords))
        if (is.null(first_values)) {
            first_values <- file_values
        } else if (!identical(file_values, first_values)) {
            stop(sprintf(
                "File %s has value columns %s, but %s has %s: all files must have the same value columns",
                pq_file, paste(file_values, collapse = ", "), files[1], paste(first_values, collapse = ", ")
            ), call. = FALSE)
        }
    }

    # the attributes gextract(file = "*.parquet") wrote for track columns: Arrow field metadata
    field_md <- .gcall("parquet_field_metadata", files[1], files[1], columns, .misha_env())

    tracks <- paste0(track.prefix, columns)
    # the rule gintervals.save applies to interval set names; dots are directories
    bad <- !grepl("^[A-Za-z][\\w.]*$", tracks, perl = TRUE)
    if (any(bad)) {
        stop(sprintf(
            "Column(s) %s do not make valid track names with track.prefix \"%s\" (a letter, then letters, digits, _ or .). Leave them out with 'columns =' or rename them in the file.",
            paste0("\"", columns[bad], "\"", collapse = ", "), track.prefix
        ), call. = FALSE)
    }
    for (track in tracks) {
        .gconfirmtrackcreate(track)
    }

    # Each track is written into a hidden staging directory and renamed into place only once
    # all of them are complete (as .gtrack.create_atomic does for one track).
    finals <- vapply(tracks, .track_dir, character(1), USE.NAMES = FALSE)
    staging <- file.path(dirname(finals), vapply(basename(finals), .gdb.staging_name, character(1), USE.NAMES = FALSE))
    created <- rep(FALSE, length(tracks))
    success <- FALSE
    tryCatch(
        {
            for (parent in unique(dirname(finals))) {
                try(.gdb.trash_sweep_old(parent), silent = TRUE)
            }
            for (stage_dir in staging) {
                if (!.gwith_umask(dir.create(stage_dir, mode = "0777"))) {
                    stop(sprintf("Failed to create a directory %s", stage_dir), call. = FALSE)
                }
            }

            .gcall("gtrackimportparquet", staging, files, files, columns, binsize, defval, .misha_env())

            for (i in seq_along(tracks)) {
                .gdb.fsync(staging[i], recursive = TRUE)
                if (dir.exists(finals[i])) {
                    stop(sprintf("Refusing to overwrite existing %s", finals[i]), call. = FALSE)
                }
                created[i] <- file.rename(staging[i], finals[i])
                if (!created[i]) {
                    stop(sprintf("Failed to rename %s -> %s", staging[i], finals[i]), call. = FALSE)
                }
                .gdb.fsync(dirname(finals[i]))
                .gdb.invalidate_dir_cache(finals[i])
                .gdb.add_track(tracks[i])
                .gtrack_set_created_attrs(
                    tracks[i], description,
                    sprintf(
                        "gtrack.import_parquet(description, \"%s\", %.0f, \"%s\", \"%s\", %g)",
                        path, binsize, track.prefix, columns[i], defval
                    ),
                    NULL
                )
                .gtrack_restore_parquet_attrs(tracks[i], field_md[[columns[i]]], description)
                if (.gdb.is_indexed()) {
                    gtrack.convert_to_indexed(tracks[i])
                }
            }
            success <- TRUE
        },
        finally = {
            if (!success) {
                for (stage_dir in staging[dir.exists(staging)]) {
                    .gdb.trash(stage_dir)
                }
                for (i in which(created)) {
                    if (!.gdb.trash(finals[i]) && dir.exists(finals[i])) {
                        warning(sprintf(
                            "Track %s post-create cleanup left residue at %s; manual cleanup required",
                            tracks[i], finals[i]
                        ), call. = FALSE)
                    }
                    try(.gdb.rm_track(tracks[i]), silent = TRUE)
                }
            }
        }
    )
    invisible(tracks)
}
