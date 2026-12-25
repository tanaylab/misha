# Database creation functions
#' Creates a new Genomic Database
#'
#' Creates a new Genomic Database.
#'
#' This function creates a new Genomic Database at the location specified by
#' 'groot'. FASTA files are converted to 'Seq' format and appropriate
#' 'chrom_sizes.txt' file is generated (see "User Manual" for more details).
#'
#' Two database formats are supported:
#' \itemize{
#'   \item \strong{indexed}: Single genome.seq + genome.idx (default). Recommended for
#'         genomes with many contigs. Provides better performance and scalability.
#'   \item \strong{per-chromosome}: Separate .seq file per contig. A FASTA file
#'         holding one record gives one contig, named after the file; a file
#'         holding several records gives one contig per record, named after its
#'         header as in the indexed format.
#' }
#'
#' If 'genes.file' is not 'NULL' four sets of intervals are created in the
#' database: \code{tss}, \code{exons}, \code{utr3} and \code{utr5}. A set
#' without intervals is not created. See
#' \link{gintervals.import_genes} for more details about importing genes
#' intervals.
#'
#' 'fasta', 'genes.file' and 'annots.file' can be either a file path or URL in
#' a form of 'ftp://[address]/[file]'. 'fasta' can also contain wildcards to
#' indicate multiple files. Files that these arguments point to can be zipped
#' or unzipped.
#'
#' See the 'Genomes' vignette for details on how to create a database from common
#' genome sources.
#'
#' @param groot path to newly created database
#' @param fasta an array of names or URLs of FASTA files. Can contain wildcards
#' for multiple files
#' @param genes.file name or URL of file that contains genes. If 'NULL' no
#' genes are imported
#' @param annots.file name of URL file that contains annotations. If 'NULL' no
#' annotations are imported
#' @param annots.names annotations names
#' @param format database format: "indexed" (default, single genome.seq + genome.idx)
#' or "per-chromosome" (separate .seq file per contig). If NULL, uses the value from
#' \code{getOption("gmulticontig.indexed_format", TRUE)}
#' @param verbose if TRUE, prints verbose messages
#' @return None.
#' @seealso \code{\link{gdb.init}}, \code{\link{gdb.reload}},
#' \code{\link{gintervals.import_genes}}
#' @keywords ~database ~create ~genes
#' @examples
#' \donttest{
#' # ftp <- "ftp://hgdownload.soe.ucsc.edu/goldenPath/mm10"
#' # mm10_dir <- file.path(tempdir(), "mm10")
#' # # only a single chromosome is loaded in this example
#' # # see "Genomes" vignette how to download all of them and how
#' # # to download other genomes
#' # gdb.create(
#' #     mm10_dir,
#' #     paste(ftp, "chromosomes", paste0(
#' #         "chr", c("X"),
#' #         ".fa.gz"
#' #     ), sep = "/"),
#' #     paste(ftp, "database/knownGene.txt.gz", sep = "/"),
#' #     paste(ftp, "database/kgXref.txt.gz", sep = "/"),
#' #     c(
#' #         "kgID", "mRNA", "spID", "spDisplayID", "geneSymbol",
#' #         "refseq", "protAcc", "description", "rfamAcc",
#' #         "tRnaName"
#' #     )
#' # )
#' # gdb.init(mm10_dir)
#' # gintervals.ls()
#' # gintervals.all()
#' }
#'
#' @export gdb.create
gdb.create <- function(groot = NULL, fasta = NULL, genes.file = NULL, annots.file = NULL, annots.names = NULL, format = NULL, verbose = FALSE) {
    if (is.null(groot) || is.null(fasta)) {
        stop("Usage: gdb.create(groot, fasta, genes.file = NULL, annots.file = NULL, annots.names = NULL, format = 'indexed', verbose = FALSE)", call. = FALSE)
    }

    # Determine format: parameter overrides option
    if (is.null(format)) {
        # Check for per-chromosome option for backward compatibility
        use_indexed_format <- getOption("gmulticontig.indexed_format", TRUE)
        format <- if (use_indexed_format) "indexed" else "per-chromosome"
    } else {
        # Validate format parameter
        format <- match.arg(format, c("indexed", "per-chromosome"))
    }
    use_indexed_format <- (format == "indexed")

    if (file.exists(groot)) {
        stop(sprintf("Directory %s already exists", groot), call. = FALSE)
    }

    success <- FALSE
    allgenome.old <- NULL
    groot.old <- NULL
    chrom_alias.old <- NULL
    db_per_chromosome.old <- NULL
    if (exists("ALLGENOME", envir = .misha)) {
        allgenome.old <- get("ALLGENOME", envir = .misha)
    }
    if (exists("GROOT", envir = .misha)) {
        groot.old <- get("GROOT", envir = .misha)
    }
    if (exists("CHROM_ALIAS", envir = .misha)) {
        chrom_alias.old <- get("CHROM_ALIAS", envir = .misha)
    }
    # the aliases of its chrom_aliases.tsv (.refresh_chrom_alias_env)
    chrom_alias_env.old <- Filter(Negate(is.null), mget(c("CHROM_ALIAS_ENV", "CHROM_ALIAS_PENDING"), envir = .misha, ifnotfound = list(NULL)))
    if (exists("DB_IS_PER_CHROMOSOME", envir = .misha)) {
        db_per_chromosome.old <- get("DB_IS_PER_CHROMOSOME", envir = .misha)
    }

    tryCatch(
        {
            assign("CHROM_ALIAS", NULL, envir = .misha)
            .refresh_chrom_alias_env()
            assign("DB_IS_PER_CHROMOSOME", FALSE, envir = .misha)
            .gwith_umask({
                dir.create(groot, showWarnings = FALSE, recursive = TRUE, mode = "0777")
                dir.create(paste(groot, "pssms", sep = "/"), showWarnings = FALSE, recursive = TRUE, mode = "0777")
                dir.create(paste(groot, "seq", sep = "/"), showWarnings = FALSE, recursive = TRUE, mode = "0777")
                dir.create(paste(groot, "tracks", sep = "/"), showWarnings = FALSE, recursive = TRUE, mode = "0777")
            })

            # Detect import mode: multi-FASTA (indexed) vs per-chromosome
            is_single_file <- (length(fasta) == 1 && file.exists(fasta))

            chroms <- NULL
            chrom.sizes <- NULL

            if (use_indexed_format && is_single_file) {
                # Multi-FASTA import to indexed format
                # C++ function parses FASTA, creates genome.seq and genome.idx,
                # and returns a data frame with columns: name, size (sorted alphabetically)
                if (verbose) message("Creating indexed genome format...")
                contig_info <- .gseq.import_multifasta(groot, fasta, verbose)

                if (nrow(contig_info) == 0) {
                    stop("No contigs were imported from multi-FASTA file", call. = FALSE)
                }

                # Use the data frame directly (sorted by name to match genome.idx)
                chrom.sizes <- data.frame(chrom = contig_info$name, size = contig_info$size)
            } else {
                # Per-chromosome import
                if (verbose) message("Creating per-chromosome genome format...")
                chroms <- .gseq.import(groot, fasta)

                if (!length(chroms)) {
                    stop("No FASTA files were imported", call. = FALSE)
                }

                # Use chromosome names as-is (no chr prefix)
                seq.files <- paste(chroms, ".seq", sep = "")
                seq.files <- paste(paste(groot, "seq", sep = "/"), seq.files, sep = "/")
                chrom.sizes <- data.frame(chrom = chroms, size = file.info(seq.files, extra_cols = FALSE)$size)
            }

            .gwith_umask(utils::write.table(chrom.sizes, paste(groot, "chrom_sizes.txt", sep = "/"), quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE))

            # Compute chromosome aliases early so we can add them to factor levels
            canonical_names <- as.character(chrom.sizes$chrom)
            alias_map <- .compute_chrom_aliases(canonical_names, groot = groot)
            all_chrom_names <- unique(c(canonical_names, names(alias_map)))

            # before calling gintervals.import_genes new ALLGENOME must be set
            intervals <- data.frame(
                chrom = canonical_names,
                start = 0, end = as.numeric(chrom.sizes$size)
            )
            intervals$chrom <- factor(intervals$chrom, levels = all_chrom_names)
            # For indexed databases, chrom_sizes and intervals are already sorted by the C++ import
            # Don't sort again to maintain consistency with genome.idx chromid assignments
            # For per-chromosome databases, sort alphabetically for consistency
            if (!use_indexed_format) {
                intervals <- intervals[order(intervals$chrom), ]
            }
            rownames(intervals) <- seq_len(nrow(intervals))

            # Lazy 2D generation: only materialize for small genomes
            contig_threshold <- getOption("gmulticontig.2d.threshold", 100)

            if (nrow(intervals) <= contig_threshold) {
                # Small genome: materialize full 2D grid
                cartesian <- expand.grid(seq_len(nrow(intervals)), seq_len(nrow(intervals)))
                intervals2d <- cbind(intervals[cartesian[, 2], ], intervals[cartesian[, 1], ])
                names(intervals2d) <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2")
                # Ensure chrom1 and chrom2 have the same factor levels as intervals$chrom (including aliases)
                intervals2d$chrom1 <- factor(intervals2d$chrom1, levels = all_chrom_names)
                intervals2d$chrom2 <- factor(intervals2d$chrom2, levels = all_chrom_names)
                rownames(intervals2d) <- seq_len(nrow(intervals2d))
            } else {
                # Large genome: defer 2D generation
                intervals2d <- .create_deferred_2d(nrow(intervals))
                if (verbose) {
                    message(sprintf(
                        "Deferring 2D genome generation (%d contigs > threshold %d). Use gintervals.2d() for specific pairs.",
                        nrow(intervals), contig_threshold
                    ))
                }
            }

            assign("ALLGENOME", list(intervals, intervals2d), envir = .misha)
            assign("GROOT", groot, envir = .misha)
            .store_chrom_aliases(levels(intervals$chrom), groot = groot)

            if (!is.null(genes.file)) {
                intervs <- gintervals.import_genes(genes.file, annots.file, annots.names)
                if (!is.null(intervs)) {
                    for (i in seq_along(intervs)) {
                        if (!is.null(intervs[[i]])) {
                            .gcall_noninteractive(.gintervals.save_file, sprintf("%s/tracks/%s.interv", groot, names(intervs)[i]), intervs[[i]])
                        }
                    }
                }
            }

            # write read-only attributes
            .gwith_umask(.gserialize_file(c("created.by", "created.date", "created.user"), paste(groot, ".ro_attributes", sep = "/")))

            if (verbose) message("Database was successfully created")
            success <- TRUE
        },
        finally = {
            assign("ALLGENOME", allgenome.old, envir = .misha)
            assign("GROOT", groot.old, envir = .misha)
            assign("CHROM_ALIAS", chrom_alias.old, envir = .misha)
            .refresh_chrom_alias_env()
            list2env(chrom_alias_env.old, envir = .misha)
            assign("DB_IS_PER_CHROMOSOME", db_per_chromosome.old, envir = .misha)
            if (!success) {
                unlink(groot, recursive = TRUE)
            }
        }
    )
    retv <- 0 # suppress return value
}

#' Create and Load a Genome Database
#'
#' This function downloads, extracts, and loads a misha genome database for the specified genome.
#'
#' @param genome A character string specifying the genome to download. Supported genomes are "mm9", "mm10", "mm39", "hg19", and "hg38".
#' @param path A character string specifying the directory where the genome will be extracted. Defaults to genome name (e.g. "mm10") in the current working directory.
#' @param tmpdir A character string specifying the directory for storing temporary files. This is used for storing the downloaded genome file.
#'
#' @details
#' The function checks if the specified genome is available. If tmpdir, it constructs the download URL, downloads the genome file,
#' extracts it to the specified directory, and loads the genome database using \code{gsetroot}. The function also calls \code{gdb.reload} to reload the genome database.
#'
#' @return None.
#'
#' @examples
#' \dontrun{
#' mm10_dir <- tempdir()
#' gdb.create_genome("mm10", path = mm10_dir)
#' list.files(file.path(mm10_dir, "mm10"))
#' gsetroot(file.path(mm10_dir, "mm10"))
#' gintervals.ls()
#' }
#'
#' @export
gdb.create_genome <- function(genome, path = getwd(), tmpdir = tempdir()) {
    supported_genomes <- c("mm9", "mm10", "mm39", "hg19", "hg38")

    if (!genome %in% supported_genomes) {
        stop(paste("The genome", genome, "is not available yet. Available genomes are:", paste(supported_genomes, collapse = ", ")))
    }

    base_url <- "https://misha-genome.s3.eu-west-1.amazonaws.com/"
    url <- paste0(base_url, genome, ".tar.gz")

    temp_file <- tempfile(fileext = ".tar.gz", tmpdir = tmpdir)

    withr::local_options(list(timeout = 60 * 60 * 2))
    message("Downloading ", genome, " genome...")
    utils::download.file(url, temp_file, mode = "wb")

    .gwith_umask(dir.create(path, showWarnings = FALSE, recursive = TRUE))

    message("Extracting ", genome, " genome...")
    .gwith_umask(utils::untar(temp_file, exdir = path))

    unlink(temp_file)

    message("Loading misha root...")
    gdb.init(file.path(path, genome), rescan = TRUE)

    message(genome, " genome has been successfully downloaded and extracted to ", file.path(path, genome))
}


#' Returns a list of read-only track attributes
#'
#' Returns a list of read-only track attributes.
#'
#' This function returns a list of read-only track attributes. These attributes
#' are not allowed to be modified or deleted.
#'
#' If no attributes are marked as read-only a 'NULL' is returned.
#'
#' @return A list of read-only track attributes.
#' @seealso \code{\link{gdb.set_readonly_attrs}},
#' \code{\link{gtrack.attr.get}}, \code{\link{gtrack.attr.set}}
#' @keywords ~attr ~attribute
#' @export gdb.get_readonly_attrs
gdb.get_readonly_attrs <- function() {
    .gcheckroot()

    filename <- paste(get("GROOT", envir = .misha), ".ro_attributes", sep = "/")
    attrs <- NULL
    if (file.exists(filename)) {
        f <- file(filename, "rb")
        attrs <- unserialize(f)
        close(f)
        if (!is.character(attrs)) {
            stop(sprintf("Invalid format of read-only atrributes file %s", filename), call. = FALSE)
        }

        attrs <- unique(attrs)
        attrs <- attrs[attrs != ""]
    }
    attrs
}


#' Initializes connection with Genomic Database
#'
#' Initializes connection with Genomic Database: loads the list of tracks,
#' intervals, etc.
#'
#' 'gdb.init' initializes the connection with the Genomic Database. It is
#' typically called first prior to any other function. When the package is
#' attached it internally calls to 'gdb.init.examples' which opens the
#' connection with the database located at 'PKGDIR/trackdb/test' directory,
#' where 'PKGDIR' is the directory where the package is installed.
#'
#' The current working directory inside the Genomic Database is set to 'dir'.
#' If 'dir' is 'NULL', the current working directory is set to 'GROOT/tracks'.
#'
#' If 'rescan' is 'TRUE', the list of tracks and intervals is achieved by
#' rescanning directory structure under the current current working directory.
#' Otherwise 'gdb.init' attempts to use the cached list that resides in
#' 'groot/.db.cache' file.
#'
#' Upon completion the connection is established with the database. If
#' auto-completion mode is switched on (see 'gset_input_method') the list of
#' tracks and intervals sets is loaded and added as variables to the global
#' environment allowing auto-completion of object names with <TAB> key. Also a
#' few variables are defined at an environment called \code{.misha}, and can be
#' accessed using \code{.misha$variable}, e.g. \code{.misha$ALLGENOME}.
#' These variables should not be modified by user.
#'
#' \tabular{ll}{ GROOT \tab Root directory of Genomic Database\cr GWD \tab
#' Current working directory inside Genomic Database\cr GTRACKS \tab List of
#' all available tracks\cr GINTERVS \tab List of all available intervals\cr
#' GVTRACKS \tab List of all available virtual tracks\cr ALLGENOME \tab List of
#' all chromosomes and their sizes\cr GITERATOR.INTERVALS \tab A set of
#' iterator intervals for which the track expression is evaluated\cr }
#'
#' When option 'gmulticontig.indexed_format' is set to TRUE, the function
#' loads a database with "indexed" track format.
#'
#' In a per-chromosome database whose 'chrom_sizes.txt' names lack the "chr"
#' prefix of its '.seq' files, the chromosomes get that prefix, and their order
#' (in ALLGENOME and by chromosome id) is that of the sorted names: the order R's
#' \code{order()} gives in an en_US.UTF-8 session of an R built with ICU,
#' whatever the session's locale. A name with a character outside ASCII sorts
#' after the ASCII ones, byte by byte, which may differ from that order.
#'
#' 'groot' may also be the path of an uncompressed FASTA file with its '.fai'
#' index ('samtools faidx'), next to the path given or, for a link, next to the
#' file it points to. Such a FASTA is a genome without tracks: its chromosomes
#' are the sequences of the index, in its order, and every sequence function
#' (\code{\link{gseq.extract}}, \code{\link{gseq.onehot}}, the sequence
#' virtual tracks such as "kmer.count", "pwm" and "masked.count", ...) reads it
#' through the index. The chromosomes keep the names and the order of the
#' '.fai', while \code{\link{gdb.create}} sorts and sanitizes the names, so
#' the row order of \code{\link{gintervals.all}} and the intervals that a
#' seeded \code{\link{gintervals.random}} draws can differ from those of a
#' database made from the same FASTA. A private root in \code{tempdir()} holds its
#' 'chrom_sizes.txt' and a link to the FASTA, and is removed when the R session
#' ends. Nothing can be written to such a genome: creating tracks, interval
#' sets or directories, or converting it, stops with an error and leaves the
#' FASTA and its index untouched. \code{\link{gdb.create}} makes a database
#' from the FASTA for that.
#'
#' @aliases gdb.init gsetroot
#' @param groot the root directory of the Genomic Database, or a FASTA file with
#' its '.fai' index (see Details)
#' @param dir the current working directory inside the Genomic Database
#' @param rescan indicates whether the file structure should be rescanned
#' @return None.
#' @seealso \code{\link{gdb.reload}}, \code{\link{gdb.create}},
#' \code{\link{gdir.cd}}, \code{\link{gtrack.ls}}, \code{\link{gintervals.ls}},
#' \code{\link{gvtrack.ls}}
#' @keywords ~db ~data ~database
#' @export gdb.init
gdb.init <- function(groot = NULL, dir = NULL, rescan = FALSE) {
    if (is.null(groot)) {
        stop("Usage: gdb.init(groot, dir = NULL, rescan = FALSE)", call. = FALSE)
    }
    gsetroot(groot, dir, rescan)
}

#' Initialise the example Genomic Database
#'
#' Extracts the bundled \code{testdb} tarball under \code{dir} and points the
#' active groot at \code{<dir>/trackdb/test}. Used by examples and tests.
#'
#' If \code{dir} is \code{NULL} (default), uses the value of environment
#' variable \code{MISHA_EXAMPLES_DIR}, falling back to \code{\link{tempdir}()}.
#' Set \code{MISHA_EXAMPLES_DIR} to a roomy path when \code{/tmp} is tight.
#'
#' @param dir Directory under which to extract the example trackdb. Created if
#'   it does not exist. Defaults to \code{Sys.getenv("MISHA_EXAMPLES_DIR")} if
#'   set, otherwise \code{tempdir()}.
#' @return None.
#' @seealso \code{\link{gdb.init}}
#' @aliases gdb.init.examples
#' @export
gdb.init_examples <- function(dir = NULL) {
    if (is.null(dir) || !nzchar(dir)) {
        env <- Sys.getenv("MISHA_EXAMPLES_DIR", unset = "")
        dir <- if (nzchar(env)) env else tempdir()
    }
    if (!dir.exists(dir)) .gwith_umask(dir.create(dir, recursive = TRUE, mode = "0755"))
    test_path <- file.path(dir, "trackdb/test")
    unlink(test_path, recursive = TRUE)
    .gwith_umask(utils::untar(system.file("testdb.tar.gz", package = "misha"), exdir = dir))
    gsetroot(test_path)
    if (getOption("gmulticontig.indexed_format", FALSE)) {
        gdb.convert_to_indexed(test_path, convert_tracks = TRUE, remove_old_files = TRUE, convert_intervals = TRUE, verbose = FALSE, force = TRUE)
        gsetroot(test_path)
    }
}

#' Write a self-contained database holding part of the current one
#'
#' Writes a new database with the chosen tracks and interval sets, and the
#' sequence and \code{chrom_sizes.txt} of the chosen chromosomes. It is in the
#' format of the current database (indexed or per-chromosome), opens with
#' \code{\link{gdb.init}}, and depends on nothing outside its directory, so it
#' can be copied to a machine that cannot see the source. The current database
#' is only read and stays the current one.
#'
#' With all chromosomes kept, every track and interval set is copied file by
#' file, whatever its type. With \code{chroms}, a track in the per-chromosome
#' format gets the files of the kept chromosomes; an indexed track
#' (\code{track.idx}) is written again for the chromosomes of the new database
#' (\code{\link{gtrack.copy}}); an interval set is loaded, filtered and saved
#' (a big set may then be saved in another form). Dense, Sparse and Array tracks
#' are supported with \code{chroms}; 2D tracks are not. Virtual tracks are not
#' tracks of the database and are not copied.
#'
#' @param path Root directory of the new database. It must not exist, or be an
#'   empty directory.
#' @param tracks Track names, or shell-style patterns matched against the full
#'   names (e.g. \code{"atac.*"}, see \code{\link[utils]{glob2rx}}). A track of
#'   a loaded dataset is copied into the new database's own \code{tracks/}.
#'   \code{NULL} (default): no tracks.
#' @param intervals Names or patterns of interval sets, as \code{tracks}.
#'   \code{NULL} (default): none.
#' @param chroms Chromosomes to keep (with or without the "chr" prefix). They
#'   keep the order they have in the current database. \code{NULL} (default):
#'   all of them.
#' @param link If \code{TRUE}, files that are copied unchanged are hard linked
#'   instead of copied, where source and destination are on one filesystem. A
#'   linked file is shared with the source database: do not modify the subset
#'   then.
#' @param verbose If \code{TRUE}, reports what was written and its size.
#' @return The absolute path of the new database (invisibly).
#'
#' @details A call that fails (a name or pattern that matches nothing, an
#' unknown chromosome, a 2D track asked for with \code{chroms}, a track or
#' interval set with nothing on the kept chromosomes) leaves nothing at
#' \code{path}.
#'
#' @seealso \code{\link{gtrack.copy}}, \code{\link{gdb.create_linked}},
#'   \code{\link{gdb.init}}, \code{\link{gwith.db}}
#' @keywords ~db
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' dest <- tempfile("subset")
#' gdb.subset(dest,
#'     tracks = c("dense_*", "sparse_track"), chroms = c("chr1", "chrX"),
#'     verbose = FALSE
#' )
#' gwith.db(dest, list(gtrack.ls(), gintervals.all()))
#'
#' @export gdb.subset
gdb.subset <- function(path, tracks = NULL, intervals = NULL, chroms = NULL, link = FALSE, verbose = TRUE) {
    if (missing(path) || !is.character(path) || length(path) != 1L || !nzchar(path)) {
        stop("Usage: gdb.subset(path, tracks = NULL, intervals = NULL, chroms = NULL, link = FALSE, verbose = TRUE)", call. = FALSE)
    }
    .gcheckroot()
    .gcheck_writable("write a subset of it")
    groot <- get("GROOT", envir = .misha)
    dest <- path.expand(path)
    if (!startsWith(dest, "/")) {
        dest <- file.path(getwd(), dest)
    }
    if (file.exists(dest) && (!dir.exists(dest) || length(list.files(dest, all.files = TRUE, no.. = TRUE)))) {
        stop(sprintf("%s exists and is not empty", dest), call. = FALSE)
    }

    track_names <- .gdb.subset_names(tracks, gtrack.ls(), "track")
    interv_names <- .gdb.subset_names(intervals, gintervals.ls(), "intervals set")
    rows <- utils::read.csv(file.path(groot, "chrom_sizes.txt"),
        sep = "\t", header = FALSE, col.names = c("chrom", "size"), colClasses = c("character", "numeric")
    )
    strip_chr <- function(x) sub("^chr", "", x)
    kept <- NULL
    if (!is.null(chroms)) {
        given <- as.character(chroms)
        if (!length(given)) {
            stop("chroms is empty", call. = FALSE)
        }
        unknown <- given[!strip_chr(given) %in% strip_chr(rows$chrom)]
        if (length(unknown)) {
            stop(sprintf("Unknown chromosomes: %s", paste(unknown, collapse = ", ")), call. = FALSE)
        }
        kept <- unique(strip_chr(given))
        rows <- rows[strip_chr(rows$chrom) %in% kept, , drop = FALSE]
        for (track in track_names) {
            type <- gtrack.info(track)$type
            if (!type %in% c("dense", "sparse", "array")) {
                stop(sprintf(
                    "Track %s is a %s track, which gdb.subset cannot cut to a subset of the chromosomes; leave it out, or keep all chromosomes",
                    track, type
                ), call. = FALSE)
            }
        }
    }

    .gwith_umask({
        dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
        dest <- file.path(normalizePath(dirname(dest), mustWork = TRUE), basename(dest))
        # built beside the destination and renamed at the end: a failed call leaves nothing.
        # (tempfile() does not draw from R's random number generator.)
        tmp <- tempfile(pattern = sprintf(".%s.", basename(dest)), tmpdir = dirname(dest))
        if (!dir.create(tmp)) {
            stop(sprintf("Cannot create %s", tmp), call. = FALSE)
        }
        done <- FALSE
        on.exit(if (!done) unlink(tmp, recursive = TRUE), add = TRUE)

        for (sub in c("seq", "tracks", "pssms")) dir.create(file.path(tmp, sub))
        writeLines(sprintf("%s\t%.0f", rows$chrom, rows$size), file.path(tmp, "chrom_sizes.txt"))
        if (file.exists(file.path(groot, ".ro_attributes"))) {
            file.copy(file.path(groot, ".ro_attributes"), file.path(tmp, ".ro_attributes"), copy.date = TRUE)
        }
        .gdb.subset_sequence(groot, tmp, rows$chrom, link)
        .gdb.subset_chrom_aliases(groot, tmp, kept)
        if (dir.exists(file.path(groot, "pssms"))) {
            .gdb.subset_copy_dir(file.path(groot, "pssms"), file.path(tmp, "pssms"), character(0), link)
        }

        for (track in track_names) {
            .gdb.subset_track(track, tmp, kept, link)
        }

        cut <- list()
        for (name in interv_names) {
            src <- .intervals_dir(name)
            target <- file.path(tmp, "tracks", paste0(gsub(".", "/", name, fixed = TRUE), ".interv"))
            dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
            if (is.null(kept)) {
                if (dir.exists(src)) {
                    .gdb.subset_copy_dir(src, target, character(0), FALSE)
                } else {
                    .gdb.subset_place(src, target, link)
                    .gdb.subset_iattr(src, target)
                }
                next
            }
            df <- gintervals.load(name)
            for (col in intersect(c("chrom", "chrom1", "chrom2"), names(df))) {
                df <- df[strip_chr(as.character(df[[col]])) %in% kept, , drop = FALSE]
            }
            if (!nrow(df)) {
                stop(sprintf("Intervals set %s has no intervals on the kept chromosomes", name), call. = FALSE)
            }
            rownames(df) <- NULL
            cut[[name]] <- list(df = df, src = src, target = target)
        }
        if (length(cut)) {
            gwith.db(tmp, for (name in names(cut)) gintervals.save(name, cut[[name]]$df))
            for (x in cut) .gdb.subset_iattr(x$src, x$target)
        }

        # nothing of this call's bookkeeping: the track list is read from the directories, and the
        # publication lock of its gintervals.save calls is not part of the database
        unlink(list.files(tmp, pattern = "^\\.db\\.cache", all.files = TRUE, recursive = TRUE, full.names = TRUE))
        unlink(list.files(tmp, pattern = paste0("^", gsub(".", "\\.", .gdb.publish_lock_name, fixed = TRUE), "$"), all.files = TRUE, recursive = TRUE, full.names = TRUE))
        if (dir.exists(dest)) {
            unlink(dest, recursive = TRUE)
        }
        if (!file.rename(tmp, dest)) {
            stop(sprintf("Failed to rename %s -> %s", tmp, dest), call. = FALSE)
        }
        done <- TRUE
    })

    if (verbose) {
        files <- list.files(dest, all.files = TRUE, recursive = TRUE, full.names = TRUE)
        message(sprintf(
            "gdb.subset: %s: %d tracks, %d interval sets, %d chromosomes, %.1f MB",
            dest, length(track_names), length(interv_names), nrow(rows), sum(file.size(files)) / 1e6
        ))
    }
    invisible(dest)
}

# chrom_aliases.tsv of groot into tmp: as it is, or with the rows whose canonical chromosome is
# among kept (names without "chr") when kept is not NULL
.gdb.subset_chrom_aliases <- function(groot, tmp, kept) {
    src <- file.path(groot, "chrom_aliases.tsv")
    if (!file.exists(src)) {
        return(invisible())
    }
    dst <- file.path(tmp, "chrom_aliases.tsv")
    if (is.null(kept)) {
        file.copy(src, dst, copy.date = TRUE)
        return(invisible())
    }
    lines <- readLines(src, warn = FALSE)
    col <- match("canonical", strsplit(lines[1], "\t", fixed = TRUE)[[1]])
    if (is.na(col)) {
        file.copy(src, dst, copy.date = TRUE)
        return(invisible())
    }
    body <- lines[-1]
    canonical <- vapply(strsplit(body, "\t", fixed = TRUE), function(f) if (length(f) >= col) f[col] else "", "")
    writeLines(c(lines[1], body[sub("^chr", "", canonical) %in% kept]), dst)
    invisible()
}

# The names a vector of names and shell-style patterns selects, in the order of names
.gdb.subset_names <- function(spec, names, what) {
    if (is.null(spec)) {
        return(character(0))
    }
    names <- as.character(names)
    picked <- character(0)
    for (pattern in as.character(spec)) {
        matched <- names[grepl(utils::glob2rx(pattern), names)]
        if (!length(matched)) {
            stop(sprintf("No %s matches '%s'", what, pattern), call. = FALSE)
        }
        picked <- union(picked, matched)
    }
    names[names %in% picked]
}

# Copy one file; with link, hard link it where the filesystem allows
.gdb.subset_place <- function(src, dst, link) {
    src <- normalizePath(src)
    if (link && suppressWarnings(file.link(src, dst))) {
        return(invisible(TRUE))
    }
    if (!file.copy(src, dst, copy.date = TRUE)) {
        stop(sprintf("Failed to copy %s to %s", src, dst), call. = FALSE)
    }
    invisible(TRUE)
}

# The attributes of the interval set at src (inside a big set's directory, beside a small set's
# file) to the set at target, in its own form
.gdb.subset_iattr <- function(src, target) {
    iattr <- function(path) if (dir.exists(path)) file.path(path, ".iattr") else sub("\\.interv$", ".iattr", path)
    if (file.exists(iattr(src))) {
        file.copy(iattr(src), iattr(target), overwrite = TRUE, copy.date = TRUE)
    }
    invisible()
}

# Copy the directory src to dst, without the files of src named in skip
.gdb.subset_copy_dir <- function(src, dst, skip, link) {
    dir.create(dst, recursive = TRUE, showWarnings = FALSE)
    files <- list.files(src, all.files = TRUE, recursive = TRUE, no.. = TRUE)
    files <- files[!files %in% skip & !.gdb.is_writer_file(files)]
    for (f in files) {
        dir.create(dirname(file.path(dst, f)), recursive = TRUE, showWarnings = FALSE)
        .gdb.subset_place(file.path(src, f), file.path(dst, f), link)
    }
    for (d in list.dirs(src, full.names = FALSE, recursive = TRUE)) {
        if (nzchar(d)) dir.create(file.path(dst, d), recursive = TRUE, showWarnings = FALSE)
    }
}

# seq/ of the chromosomes `names` (chrom_sizes.txt names), in the format of groot
.gdb.subset_sequence <- function(groot, tmp, names, link) {
    seq_dir <- file.path(groot, "seq")
    out <- file.path(tmp, "seq")
    if (!all(file.exists(file.path(seq_dir, c("genome.idx", "genome.seq"))))) {
        for (name in names) {
            cand <- file.path(seq_dir, paste0(unique(c(name, paste0("chr", name), sub("^chr", "", name))), ".seq"))
            cand <- cand[file.exists(cand)]
            if (!length(cand)) {
                stop(sprintf("No sequence file of chromosome %s in %s", name, seq_dir), call. = FALSE)
            }
            .gdb.subset_place(cand[1], file.path(out, basename(cand[1])), link)
        }
        return(invisible())
    }
    # an indexed sequence is read through misha and imported again, in chrom_sizes.txt order
    allgenome <- as.character(get("ALLGENOME", envir = .misha)[[1]]$chrom)
    sizes <- get("ALLGENOME", envir = .misha)[[1]]$end
    fasta <- file.path(tmp, "genome.fa")
    con <- file(fasta, "wb")
    tryCatch(
        for (name in names) {
            i <- match(sub("^chr", "", name), sub("^chr", "", allgenome))
            writeBin(charToRaw(sprintf(">%s\n", name)), con)
            for (start in if (sizes[i] > 0) seq(0, sizes[i] - 1, by = 2^24)) {
                end <- min(start + 2^24, sizes[i])
                writeBin(charToRaw(gseq.extract(gintervals(allgenome[i], start, end))), con)
            }
            writeBin(charToRaw("\n"), con)
        },
        finally = close(con)
    )
    contig_info <- .gcall("gseq_multifasta_import", fasta, file.path(out, "genome.seq"), file.path(out, "genome.idx"), FALSE, .misha_env())
    unlink(fasta)
    if (!identical(as.character(contig_info$name), as.character(names))) {
        stop(sprintf("The sequence was imported as %s", paste(contig_info$name, collapse = ", ")), call. = FALSE)
    }
    invisible()
}

# One track into tmp: its files as they are, or those of the kept chromosomes (kept: names without
# "chr", or NULL for all)
.gdb.subset_track <- function(track, tmp, kept, link) {
    src <- .track_dir(track)
    dst <- file.path(tmp, "tracks", paste0(gsub(".", "/", track, fixed = TRUE), ".track"))
    dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
    skip <- character(0)
    if (!is.null(kept)) {
        if (file.exists(file.path(src, "track.idx"))) {
            # keyed by the chromosome ids of the source: written again by gtrack.copy, in the ids of
            # the subset (it warns of each dropped chromosome)
            tryCatch(
                suppressWarnings(gtrack.copy(track, db = tmp)),
                error = function(e) {
                    if (grepl("no chromosomes", conditionMessage(e))) {
                        stop(sprintf("Track %s has no data on the kept chromosomes", track), call. = FALSE)
                    }
                    stop(e)
                }
            )
            return(invisible())
        }
        files <- .gchrom_files(src, FALSE)
        keep <- files$file[files$used & sub("^chr", "", files$chrom) %in% kept]
        if (!length(keep)) {
            stop(sprintf("Track %s has no data on the kept chromosomes", track), call. = FALSE)
        }
        skip <- setdiff(files$file, keep)
    }
    .gdb.subset_copy_dir(src, dst, skip, link)
    invisible()
}

#' Reloads database from the disk
#'
#' Reloads database from disk: list of tracks, intervals, etc.
#'
#' Reloads Genomic Database from disk: list of tracks, intervals, etc. Use this
#' function if you manually add tracks or if for any reason the database
#' becomes corrupted. If 'rescan' is 'TRUE', the list of tracks and intervals
#' is achieved by rescanning directory structure under the current current
#' working directory. Otherwise 'gdb.reload' attempts to use the cached list
#' that resides in 'GROOT/.db.cache' file.
#'
#' @param rescan indicates whether the file structure should be rescanned
#' @seealso \code{\link{gdb.init}}, \code{\link{gdb.create}},
#' \code{\link{gdir.cd}},
#' @keywords ~db
#' @return No return value, called for side effects.
#' @export gdb.reload
