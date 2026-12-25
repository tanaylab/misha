.gtrack.create_test_computer2d <- function(track = NULL, prob.skip.chrom = 0.5, max.rect = 100000, max.rect.size = 10000) {
    if (is.null(substitute(track))) {
        stop("Usage: gtrack.create_test_computer2d(trackname, prob.skip.chrom, max.rect, max.rect.size)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        .gcall("gcreate_test_computer2d_track", trackstr, prob.skip.chrom, max.rect, max.rect.size, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(trackstr, "created.by", sprintf(".gtrack.create_test_computer2d(%s, %g, %g, %g)", trackstr, prob.skip.chrom, max.rect, max.rect.size), TRUE)
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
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


#' Creates a 'Rectangles' track from intervals and values
#'
#' Creates a 'Rectangles' track from intervals and values.
#'
#' This function creates a new 'Rectangles' (two-dimensional) track with values
#' at given intervals. 'description' is added as a track attribute.
#'
#' When multiple databases are connected via \code{\link{gsetroot}}, the track
#' is created in the current working directory (.misha$GWD), which defaults to the
#' last connected database. Use \code{\link{gdir.cd}} with an absolute path to
#' change where new tracks are created.
#'
#' @param track track name
#' @param description a character string description
#' @param intervals a set of two-dimensional intervals
#' @param values an array of numeric values - one for each interval
#' @return None.
#' @seealso \code{\link{gtrack.create}}, \code{\link{gtrack.create_sparse}},
#' \code{\link{gtrack.smooth}}, \code{\link{gtrack.modify}},
#' \code{\link{gtrack.rm}}, \code{\link{gtrack.info}},
#' \code{\link{gdir.create}}, \code{\link{gtrack.attr.get}}
#' @keywords ~create ~track
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' intervs1 <- gintervals.2d(
#'     1, (1:4) * 200, (1:4) * 200 + 100,
#'     1, (1:4) * 300, (1:4) * 300 + 200
#' )
#' intervs2 <- gintervals.2d(
#'     "X", (7:10) * 100, (7:10) * 100 + 50,
#'     2, (1:4) * 200, (1:4) * 200 + 130
#' )
#' intervs <- rbind(intervs1, intervs2)
#' gtrack.2d.create(
#'     "test_rects", "Test 2d track", intervs,
#'     runif(dim(intervs)[1], 1, 100)
#' )
#' gextract("test_rects", .misha$ALLGENOME)
#' gtrack.rm("test_rects", force = TRUE)
#'
#' @export gtrack.2d.create
gtrack.2d.create <- function(track = NULL, description = NULL, intervals = NULL, values = NULL) {
    # Capture the deparsed argument expressions for `created.by` BEFORE reassigning
    # `intervals` below - otherwise substitute(intervals) deparses the data frame value.
    # nlines = 1: the first line is all that is kept, and a data frame or a vector passed by
    # value (do.call) would be deparsed whole - seconds per million values.
    intervalsstr <- deparse(substitute(intervals), width.cutoff = 500, nlines = 1)
    valuesstr <- deparse(substitute(values), width.cutoff = 500, nlines = 1)
    intervals <- rescue_ALLGENOME(intervals, substitute(intervals))

    if (is.null(substitute(track)) || is.null(description) || is.null(intervals) || is.null(values)) {
        stop("Usage: gtrack.2d.create(track, description, intervals, values)", call. = FALSE)
    }
    .gcheckroot()

    intervals <- .gscope_expand_2d(intervals)

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        .gcall("gtrack_create_track2d", trackstr, intervals, values, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(trackstr, "created.by", sprintf("gtrack.2d.create(%s, description, %s, %s)", trackstr, intervalsstr, valuesstr), TRUE)
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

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


#' Creates a 2D track from tab-delimited file
#'
#' Creates a 2D track from tab-delimited file(s).
#'
#' This function creates a 2D track track from one or more tab-delimited files.
#' Each file must start with a header describing the columns. The first 6
#' columns must have the following names: 'chrom1', 'start1', 'end1', 'chrom2',
#' 'start2', 'end2'. The last column is designated for the value and it may
#' have an arbitrary name. The header is followed by a list of intervals and a
#' value for each interval. Overlapping intervals are forbidden.
#'
#' One can learn about the format of the tab-delimited file by running
#' 'gextract' function on a 2D track with a 'file' parameter set to the name of
#' the file.
#'
#' If all the imported intervals represent a point (i.e. end == start + 1) a
#' 'Points' track is created otherwise it is a 'Rectangles' track.
#'
#' Chromosome names are matched as in \code{\link{gtrack.import}}: through
#' the chromosome alias chain, with the intervals of other chromosomes skipped
#' and their names reported. If no name matches, or no interval is left to
#' import, the function fails and no track is created.
#'
#' If 'gmultitasking' is on (the default), the input files are read by
#' several processes in parallel, each process reading a contiguous subset of
#' the files, and the chromosome pairs are then written in parallel, one pair
#' per process at a time. A single input file is read by one process, so split
#' a large input into several files to read it in parallel. The number of
#' processes is bounded by 'gmax.processes'. The resulting track is identical
#' to the one created with 'gmultitasking' off.
#' A pair is started only when its estimated memory, added to that of the
#' pairs being written, stays within 'gmax.mem.usage'. Larger pairs are taken
#' first, but a smaller pair that fits may start while a larger one waits, and
#' a pair estimated above 'gmax.mem.usage' is written alone. A pair with at
#' least 4 x 'gmax.data.size' records is written in parts and estimated by its
#' largest part, so lowering 'gmax.data.size' lets more pairs be written at
#' once. Lower 'gmax.mem.usage' to use less memory. Reading the input is not
#' covered by the estimate.
#'
#' 'description' is added as a track attribute.
#'
#' Note: temporary files are created in the directory of the track during the
#' run of the function. A few of them need to be kept simultaneously open. If
#' the number of chromosomes and / or intervals is particularly high, a few
#' thousands files might be needed to be opened simultaneously. Some operating
#' systems limit the number of open files per user, in which case the function
#' might fail with "Too many open files" or similar error. The workaround could
#' be:
#'
#' 1. Increase the limit of simultaneously opened files (the way varies
#' depending on your operating system). 2. Increase the value of
#' 'gmax.data.size' option. Higher values of 'gmax.data.size' option will
#' increased memory usage of the function but create fewer temporary files.
#'
#' @param track track name
#' @param description a character string description
#' @param file vector of file paths
#' @return None.
#' @seealso \code{\link{gtrack.rm}}, \code{\link{gtrack.info}},
#' \code{\link{gdir.create}}
#' @keywords ~track
#' @export gtrack.2d.import
gtrack.2d.import <- function(track = NULL, description = NULL, file = NULL) {
    if (is.null(substitute(track)) || is.null(description) || is.null(file)) {
        stop("Usage: gtrack.2d.import(track, description, file)", call. = FALSE)
    }

    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        .gcall("gtrack_2d_import", trackstr, path.expand(file), .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            .gtrack.attr.set(
                trackstr, "created.by",
                sprintf("gtrack.2d.import(%s, description, c(\"%s\"))", trackstr, paste(file, collapse = "\", \"")), TRUE
            )
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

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


# The size in bytes of the parts that gtrack.2d.import_contacts cuts a plain or bgzipped .pairs file into, each read
# by one process
.GPAIRS_PART_SIZE <- 32 * 2^20

#' Creates a track from a file of inter-genomic contacts
#'
#' Creates a track from a file of inter-genomic contacts.
#'
#' This function creates a 'Points' (two-dimensional) track from contacts
#' files. If 'allow.duplicates' is 'TRUE' duplicated contacts are allowed and
#' summed up, otherwise an error is reported.
#'
#' Contacts (coord1, coord2) within the same chromosome are automatically
#' doubled to include also '(coord2, coord1)' unless 'coord1' equals to
#' 'coord2'.
#'
#' Contacts may come in one or more files.
#'
#' Chromosome names (in the contacts file, or in the fragment ends file if
#' 'fends' is given) are matched as in \code{\link{gtrack.import}}: through
#' the chromosome alias chain, with the contacts on other chromosomes skipped
#' and their names reported. If no name matches, or no contact is left to
#' import, the function fails and no track is created.
#'
#' If 'gmultitasking' is on (the default), the input files are read by
#' several processes in parallel, each process reading a contiguous subset of
#' the files and of the parts of the '.pairs' files, and the chromosome pairs
#' are then written in parallel, one pair per process at a time. A single
#' "intervals-value" file is read by one process, so split a large input into
#' several files to read it in parallel. The number of
#' processes is bounded by 'gmax.processes'. The resulting track is identical
#' to the one created with 'gmultitasking' off.
#' A pair is started only when its estimated memory, added to that of the
#' pairs being written, stays within 'gmax.mem.usage'. Larger pairs are taken
#' first, but a smaller pair that fits may start while a larger one waits, and
#' a pair estimated above 'gmax.mem.usage' is written alone. A pair with at
#' least 4 x 'gmax.data.size' contacts (2 x for a chromosome with itself, whose
#' contacts are stored mirrored) is written in parts and estimated by its
#' largest part, so lowering 'gmax.data.size' lets more pairs be written at
#' once. Lower 'gmax.mem.usage' to use less memory. Reading the input is not
#' covered by the estimate.
#'
#' If 'fends' is 'NULL' each contacts file is either a '.pairs' file (see
#' below) or in "intervals-value" tab-separated format. An "intervals-value"
#' file starts with a header defining the column
#' names. The first 6 columns must have the following names: 'chrom1',
#' 'start1', 'end1', 'chrom2', 'start2', 'end2'. The last column is designated
#' for the value and it may have an arbitrary name. The header is followed by a
#' list of intervals and a value for each interval. An interval of form
#' (chrom1, start1, end1, chrom2, start2, end2) is added as a point (X, Y) to
#' the resulted track where X = (start1 + end1) / 2 and Y = (start2 + end2) /
#' 2.
#'
#' One can see an example of "intervals-value" format by running 'gextract'
#' function on a 2D track with a 'file' parameter set to the name of the file.
#'
#' A file whose first line starts with "## pairs format" is read as a '.pairs'
#' file of the 4DN pairs format (as pairtools and the 4DN portal write them),
#' plain, gzipped or bgzipped. Its header lines start with '#', and its
#' "#columns" line names the columns, among them 'chrom1', 'pos1', 'chrom2'
#' and 'pos2' ('chr1' and 'chr2' in the specification's own naming); without
#' a "#columns" line they are columns 2 - 5, the positions the specification
#' reserves for them. Each line is one contact of value 1 at (pos1 - 1,
#' pos2 - 1): 'pos' is 1-based (the 5' end of the read in the files of
#' pairtools), so the strand columns are not read, and the track is the one
#' that importing the same lines as 1 bp intervals [pos - 1, pos) of value 1
#' in "intervals-value" format gives. A line with "!" as a chromosome (an
#' unmapped read, as pairtools writes it) is skipped. If the "#columns" line
#' names a 'pair_type' column, the lines whose 'pair_type' is exactly "DD" (the
#' duplicates that 'pairtools dedup --mark-dups' keeps in the file) are skipped
#' and a message gives their number. 'min.mapq' skips the
#' lines whose 'mapq1' or 'mapq2' is below it. A chromosome whose size in a
#' "#chromsize" line differs from the database's is reported with a warning.
#' A plain or bgzipped '.pairs' file is read in parts of about 32 MB, so that
#' one file is read by several processes; a gzipped file that is not bgzipped
#' is read by one process. A bgzipped file must end with the BGZF end-of-file
#' block, and every block is checked against its CRC32, so that a truncated
#' file is an error.
#'
#' If 'fends' is not 'NULL' the contacts files are either all '.pairs' files,
#' whose reads are assigned to fragment ends (see the section below), or all in
#' "fends-value" tab-separated format. A "fends-value" file should start with a
#' header containing at least 3 column names 'fend1', 'fend2' and 'count' in
#' arbitrary order followed by lines each defining a contact between two
#' fragment ends.
#'
#' \tabular{lll}{ COLUMN \tab VALUE \tab DESCRIPTION\cr fend1 \tab Integer \tab
#' ID of the first fragment end \cr fend2 \tab Integer \tab ID of the second
#' fragment end \cr count \tab Numeric \tab Value associated with the contact
#' \cr }
#'
#' A fragment ends file is also in tab-separated format. It should start with a
#' header containing at least 3 column names 'fend', 'chr' and 'coord' in
#' arbitrary order followed by lines each defining a single fragment end.
#'
#' \tabular{lll}{ COLUMN \tab VALUE \tab DESCRIPTION\cr fend \tab Unique
#' integer \tab ID of the fragment end \cr chr \tab Chromosome name \tab Can be
#' specified with or without "chr" prefix, like: "X" or "chrX" \cr coord \tab
#' Integer \tab Coordinate\cr }
#'
#' 'description' is added as a track attribute.
#'
#' Note: temporary files are created in the directory of the track during the
#' run of the function. A few of them need to be kept simultaneously open. If
#' the number of chromosomes and / or contacts is particularly high, a few
#' thousands files might be needed to be opened simultaneously. Some operating
#' systems limit the number of open files per user, in which case the function
#' might fail with "Too many open files" or similar error. The workaround could
#' be:
#'
#' 1. Increase the limit of simultaneously opened files (the way varies
#' depending on your operating system). 2. Increase the value of
#' 'gmax.data.size' option. Higher values of 'gmax.data.size' option will
#' increased memory usage of the function but create fewer temporary files.
#'
#' @section Fragment ends of '.pairs' files:
#' With 'fends', each read of a '.pairs' file is assigned to an end of a
#' restriction fragment, and a read pair is one contact of value 1 between the
#' two fragment ends. The rule is that of the script 'sampair2adj.pl' of the
#' lab's older Hi-C pipelines, so that new tracks can be used together with the
#' tracks made from its output:
#' \itemize{
#'   \item In the 'fends' file, fends 2f and 2f + 1 are the first and the last
#'     base of fragment f, as \code{\link{gdb.install_redb}} writes them; a
#'     fend without the other one, or fragments that overlap, are an error.
#'     Fragments shorter than 15 bp are left out.
#'   \item The position tested lies about 20 bp into the read: pos + 20 for a
#'     '+' read, pos - 19 for a '-' read. It is compared, in bins of 10 bp, with
#'     the points 10 bp inside the two ends of each fragment. The read belongs to
#'     the fragment of the nearest point; if two are equally near, to that of the
#'     higher coordinate.
#'   \item A '+' read is assigned to the last base of its fragment, a '-' read to
#'     the first: the end that the read points to.
#'   \item A pair is dropped if one of its reads is 500 bins (about 5 kb) or more
#'     from the nearest point, or if both reads are in one fragment. Pairs of
#'     neighbouring fragments are kept.
#' }
#' A read past the last site of a chromosome, or in a fragment that is not in the
#' file, is therefore assigned to a fragment up to about 5 kb away. The strands
#' are read from the 'strand1' and 'strand2' columns, or from columns 6 and 7
#' without a "#columns" line. A message gives the numbers of the pairs imported
#' and dropped.
#'
#' The track differs from that of the script's output in these points. The script
#' counts pairs with the same positions and strands once; here only the lines
#' marked as duplicates (see above) are left out, so remove or mark the
#' duplicates first (with 'pairtools dedup'). It takes only reads
#' with a MAPQ of 38 or more by default, 'min.mapq' is 0. It places the end of a
#' read with soft-clipped bases or indels up to that many bp off, and it leaves
#' out the last pair when the two reads are in two SAM files.
#'
#' @param track track name
#' @param description a character string description
#' @param contacts vector of contacts files
#' @param fends name of fragment ends file, such as the '.fends' file of
#' \code{\link{gdb.install_redb}}
#' @param allow.duplicates if 'TRUE' duplicated contacts are allowed
#' @param min.mapq minimal mapping quality of an imported read pair of a
#' '.pairs' file: a line is skipped unless both its 'mapq1' and 'mapq2' are at
#' least 'min.mapq'. 0 imports every line. Above 0, every file must be a
#' '.pairs' file whose "#columns" line names 'mapq1' and 'mapq2'.
#' @return None.
#' @seealso \code{\link{gtrack.2d.import}}, \code{\link{gtrack.rm}},
#' \code{\link{gtrack.info}}, \code{\link{gdir.create}}
#' @examples
#' \dontrun{
#' gtrack.2d.import_contacts("hic", "Hi-C contacts", "sample.pairs.gz", min.mapq = 30)
#'
#' # contacts between restriction fragment ends
#' gdb.install_redb("/data/mm39", "GATC")
#' gtrack.2d.import_contacts("hic_fends", "Hi-C contacts", "sample.pairs.gz",
#'     fends = "/data/mm39/seq/redb/GATC.fends", min.mapq = 30
#' )
#' }
#'
#' @keywords ~contacts ~fragment ~track
#' @export gtrack.2d.import_contacts
gtrack.2d.import_contacts <- function(track = NULL, description = NULL, contacts = NULL, fends = NULL, allow.duplicates = TRUE, min.mapq = 0) {
    if (is.null(substitute(track)) || is.null(description) || is.null(contacts)) {
        stop("Usage: gtrack.2d.import_contacts(track, description, contacts, fends = NULL, allow.duplicates = TRUE, min.mapq = 0)", call. = FALSE)
    }
    .gcheckroot()

    trackstr <- do.call(.gexpr2str, list(substitute(track)), envir = parent.frame())
    .gconfirmtrackcreate(trackstr)

    .gtrack.create_atomic(trackstr, function() {
        .gcall("gtrack_import_contacts", trackstr, path.expand(contacts), if (!is.null(fends)) path.expand(fends), allow.duplicates, min.mapq, .GPAIRS_PART_SIZE, .misha_env())
    })

    final_dir <- .track_dir(trackstr)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(trackstr)
            # Emit NULL unquoted (a quoted "NULL" would re-run as a filename).
            fends_str <- if (is.null(fends)) "NULL" else sprintf("\"%s\"", fends)
            mapq_str <- if (min.mapq != 0) sprintf(", min.mapq=%s", min.mapq) else ""
            .gtrack.attr.set(
                trackstr, "created.by",
                sprintf(
                    "gtrack.2d.import_contacts(\"%s\", description, c(\"%s\"), %s, %s%s)",
                    trackstr, paste(contacts, collapse = "\", \""), fends_str, allow.duplicates, mapq_str
                ),
                TRUE
            )
            .gtrack.attr.set(trackstr, "created.date", date(), TRUE)
            .gtrack.attr.set(trackstr, "created.user", Sys.getenv("USER"), TRUE)
            .gtrack.attr.set(trackstr, "description", description, TRUE)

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

#' Creates an insulation track from 2D contact tracks
#'
#' Creates a 'Dense' track of the insulation of 2D contact tracks.
#'
#' For each bin \code{[s, e)} of 'res' bp the insulation is
#' \code{log2(ins / (big + 10))}: \code{ins} sums the contacts across the bin,
#' those in \code{[s - scale, e) x [s, e + scale)}, and \code{big} the contacts
#' in the square \code{[s - scale, e + scale) x [s - scale, e + scale)} around
#' it. Both count only cis contacts \code{(x, y)} with
#' \code{min_diag_d < y - x <= 2 * scale}, each by its value; a rectangle of a
#' 'Rectangles' track counts by its value times its area in the window, as a
#' \code{weighted.sum} virtual track counts it. A bin is \code{NaN} where
#' either sum is 0. Low values mark the borders between domains: pass the track
#' to \code{\link{gtrack.2d.get_insu_borders}} or
#' \code{\link{gtrack.2d.get_insu_doms}}.
#'
#' The arguments and the values are those of the
#' \code{gtrack.2d.gen_insu_track} function of the lab's Hi-C code that analysis
#' scripts copy, with the copies' patch for missing values and their sum of
#' several tracks (\code{gtrack.2d.gen_joint_insu_prof}), except that a bin with
#' no contact across it is \code{NaN} where a patched one-track copy writes
#' \code{-Inf}. The copies write a 'Sparse' track of the same bins. They read
#' each window sum as a float, so where the values are not whole numbers theirs
#' differ from these in the last digits. The values are those the copies give
#' with misha up to 5.24.0; with later versions, whose 2D band ends one base
#' earlier, the copies miss the contacts at \code{x = e - 1} and at
#' \code{y = s}.
#'
#' Chromosomes are split across up to \code{getOption("gmax.processes")}
#' worker processes when \code{gmultitasking} is on. The contacts of a
#' chromosome are read once, and only the sums of its bins are held in memory.
#'
#' @param track_nm names of 'Rectangles' or 'Points' tracks; with several, their
#' contacts are summed
#' @param scale how far the windows reach on each side of the bin, in bp
#' @param res bin size of the new track, in bp
#' @param min_diag_d contacts with \code{y - x <= min_diag_d} (near the
#' diagonal) are not counted. Less than \code{2 * scale}
#' @param new_track name of the new track (a character string)
#' @param ignore_below as in the lab's Hi-C code: contacts with
#' \code{y - x <= ignore_below} are not counted either, and \code{ins} leaves
#' out the last 'ignore_below' bases of the bin for \code{x} and its first
#' 'ignore_below' bases for \code{y}: it sums
#' \code{[s - scale, e - ignore_below) x [s + ignore_below, e + scale)}. When it
#' is less than 'min_diag_d', only the second applies. Less than
#' \code{2 * scale} and than \code{res - 1}
#' @param description description of the new track; by default (\code{NULL}) one
#' that names the tracks and the parameters
#' @return None.
#' @seealso \code{\link{gtrack.2d.get_insu_borders}},
#' \code{\link{gtrack.2d.get_insu_doms}}, \code{\link{gquantiles}},
#' \code{\link{gtrack.2d.import_contacts}}
#' @keywords ~insulation ~domains ~contacts
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gtrack.2d.gen_insu_track("rects_track", 20000, 1000, new_track = "rects_insu")
#' thresh <- gquantiles("rects_insu", percentiles = 0.1)
#' gtrack.2d.get_insu_borders("rects_insu", thresh, iterator = 1000)
#' gtrack.2d.get_insu_doms("rects_insu", thresh, iterator = 1000)
#' gtrack.rm("rects_insu", force = TRUE)
#'
#' @export gtrack.2d.gen_insu_track
gtrack.2d.gen_insu_track <- function(track_nm, scale, res, min_diag_d = 1000, new_track, ignore_below = 0, description = NULL) {
    if (missing(track_nm) || missing(scale) || missing(res) || missing(new_track)) {
        stop("Usage: gtrack.2d.gen_insu_track(track_nm, scale, res, min_diag_d = 1000, new_track, ignore_below = 0, description = NULL)", call. = FALSE)
    }
    .gcheckroot()

    if (!is.character(track_nm) || !length(track_nm) || anyNA(track_nm)) {
        stop("track_nm must be a character vector of track names", call. = FALSE)
    }
    unknown <- setdiff(track_nm, get("GTRACKS", envir = .misha))
    if (length(unknown)) {
        stop(sprintf("Track %s does not exist", unknown[1]), call. = FALSE)
    }
    for (track in unique(track_nm)) {
        if (!(gtrack.info(track)$type %in% c("rectangles", "points"))) {
            stop(sprintf("Track %s is not a 2D rectangles or points track", track), call. = FALSE)
        }
    }
    whole <- function(x, name, min) {
        if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x != floor(x) || x < min) {
            stop(sprintf("%s must be a whole number, at least %d", name, min), call. = FALSE)
        }
        as.numeric(x)
    }
    scale <- whole(scale, "scale", 1)
    res <- whole(res, "res", 1)
    min_diag_d <- whole(min_diag_d, "min_diag_d", 0)
    if (scale > 2^40 || res >= 2^32) {
        stop("scale or res is too large", call. = FALSE)
    }
    if (min_diag_d >= 2 * scale) {
        stop("min_diag_d must be less than 2 * scale", call. = FALSE)
    }
    ignore_below <- whole(ignore_below, "ignore_below", 0)
    if (ignore_below >= 2 * scale) {
        stop("ignore_below must be less than 2 * scale", call. = FALSE)
    }
    if (ignore_below > 0 && res <= ignore_below + 1) {
        stop("ignore_below must be less than res - 1", call. = FALSE)
    }
    if (!is.character(new_track) || length(new_track) != 1 || is.na(new_track)) {
        stop("new_track must be a track name", call. = FALSE)
    }
    num <- function(x) format(x, scientific = FALSE, trim = TRUE)
    if (is.null(description)) {
        description <- sprintf(
            "Insulation of %s: scale %s, res %s, min_diag_d %s",
            paste(track_nm, collapse = ", "), num(scale), num(res), num(min_diag_d)
        )
        if (ignore_below > 0) {
            description <- sprintf("%s, ignore_below %s", description, num(ignore_below))
        }
    } else if (!is.character(description) || length(description) != 1 || is.na(description)) {
        stop("description must be a character string", call. = FALSE)
    }
    .gconfirmtrackcreate(new_track)

    .gtrack.create_atomic(new_track, function() {
        dir <- get(".create_dir_override", envir = .misha)
        assign(".create_dir_override", NULL, envir = .misha)
        if (!.gwith_umask(dir.create(dir, mode = "0777"))) {
            stop(sprintf("Failed to create a directory %s", dir), call. = FALSE)
        }
        .gtrack.2d.insu_files(track_nm, dir, scale, res, min_diag_d, ignore_below)
    })

    final_dir <- .track_dir(new_track)
    success <- FALSE
    tryCatch(
        {
            .gdb.add_track(new_track)
            names_str <- paste0("\"", track_nm, "\"", collapse = ", ")
            if (length(track_nm) > 1) {
                names_str <- sprintf("c(%s)", names_str)
            }
            .gtrack_set_created_attrs(new_track, description, sprintf(
                "gtrack.2d.gen_insu_track(%s, %s, %s, min_diag_d = %s, new_track = \"%s\"%s, description)",
                names_str, num(scale), num(res), num(min_diag_d), new_track,
                if (ignore_below > 0) sprintf(", ignore_below = %s", num(ignore_below)) else ""
            ), NULL)

            # If database is indexed, automatically convert the track to indexed format
            if (.gdb.is_indexed()) {
                .gtrack.convert_to_indexed(new_track)
            }
            success <- TRUE
        },
        finally = {
            if (!success) {
                if (!.gdb.trash(final_dir) && dir.exists(final_dir)) {
                    warning(sprintf(
                        "Track %s post-create cleanup left residue at %s; manual cleanup required",
                        new_track, final_dir
                    ), call. = FALSE)
                }
                try(.gdb.rm_track(new_track), silent = TRUE)
            }
        }
    )
    invisible(0)
}

# Writes the files of an insulation track into 'dir', the chromosomes split among forked jobs
.gtrack.2d.insu_files <- function(tracks, dir, scale, res, min_diag_d, ignore_below) {
    # 10 is k_reg, the regularization of the ratio in the copies
    write <- function(chroms) {
        .gcall("C_gen_insu_track", tracks, dir, chroms, scale, res, min_diag_d, ignore_below, 10, .misha_env())
        TRUE
    }
    sizes <- gintervals.all()
    chroms <- as.character(sizes$chrom)[order(-sizes$end)]
    n_workers <- min(length(chroms), as.integer(.ggetOption("gmax.processes")))
    if (!isTRUE(.ggetOption("gmultitasking")) || is.na(n_workers) || n_workers < 2) {
        write(chroms)
        return(invisible())
    }
    # the chromosomes by size, dealt to the jobs 1, 2, ..., n, n, ..., 2, 1, 1, 2, ...
    jobs <- split(chroms, rep_len(c(seq_len(n_workers), rev(seq_len(n_workers))), length(chroms)))
    done <- parallel::mclapply(jobs, function(chroms) {
        options(gmultitasking = FALSE)
        write(chroms)
    }, mc.cores = n_workers, mc.preschedule = FALSE)
    for (k in seq_along(done)) {
        if (inherits(done[[k]], "try-error")) {
            stop(conditionMessage(attr(done[[k]], "condition")), call. = FALSE)
        }
        if (!isTRUE(done[[k]])) {
            stop(sprintf(
                "gtrack.2d.gen_insu_track: the worker for %s ended without a result (killed, e.g. by the out-of-memory killer, or crashed)",
                jobs[[k]][1]
            ), call. = FALSE)
        }
    }
    invisible()
}

#' Domains of an insulation track
#'
#' Returns the intervals where a 1D insulation track is missing or above a
#' threshold: the inside of domains.
#'
#' Lower insulation values mark stronger boundaries between domains, so the
#' bins above 'thresh', together with the bins that have no value, are the
#' domains. The intervals are those \code{\link{gscreen}} returns for
#' \code{is.na(insu_track) | insu_track > thresh}.
#'
#' @param insu_track name of a 1D track of insulation values, such as
#' \code{\link{gtrack.2d.gen_insu_track}} creates
#' @param thresh insulation threshold: bins above it (or with no value) are kept
#' @param iterator iterator of \code{\link{gscreen}}
#' @return A set of intervals (\code{chrom}, \code{start}, \code{end}).
#' @seealso \code{\link{gtrack.2d.gen_insu_track}},
#' \code{\link{gtrack.2d.get_insu_borders}}, \code{\link{gscreen}}
#' @keywords ~insulation ~domains
#' @examples
#' \dontrun{
#' domains <- gtrack.2d.get_insu_doms("insulation_track", thresh = -2)
#' }
#'
#' @export gtrack.2d.get_insu_doms
gtrack.2d.get_insu_doms <- function(insu_track, thresh, iterator = 500) {
    .gtrack.2d.insu_screen(insu_track, thresh, "is.na(%1$s) | %1$s > %2$s", iterator)
}

#' Borders of an insulation track
#'
#' Returns the intervals where a 1D insulation track has a value below a
#' threshold: the borders between domains.
#'
#' The intervals are those \code{\link{gscreen}} returns for
#' \code{!is.na(insu_track) & insu_track < thresh}. Bins with no value are
#' not borders.
#'
#' @inheritParams gtrack.2d.get_insu_doms
#' @param thresh insulation threshold: bins below it are kept
#' @return A set of intervals (\code{chrom}, \code{start}, \code{end}).
#' @seealso \code{\link{gtrack.2d.gen_insu_track}},
#' \code{\link{gtrack.2d.get_insu_doms}}, \code{\link{gscreen}}
#' @keywords ~insulation ~domains
#' @examples
#' \dontrun{
#' borders <- gtrack.2d.get_insu_borders("insulation_track", thresh = -2)
#' }
#'
#' @export gtrack.2d.get_insu_borders
gtrack.2d.get_insu_borders <- function(insu_track, thresh, iterator = 500) {
    .gtrack.2d.insu_screen(insu_track, thresh, "!is.na(%1$s) & %1$s < %2$s", iterator)
}

.gtrack.2d.insu_screen <- function(insu_track, thresh, fmt, iterator) {
    if (!is.character(insu_track) || length(insu_track) != 1 || is.na(insu_track)) {
        stop("'insu_track' must be the name of a track", call. = FALSE)
    }
    if (!is.numeric(thresh) || length(thresh) != 1 || is.na(thresh)) {
        stop("'thresh' must be a number", call. = FALSE)
    }
    # all the digits of thresh, so that the expression compares with the number given
    gscreen(sprintf(fmt, insu_track, sprintf("%.17g", thresh)), iterator = iterator)
}
