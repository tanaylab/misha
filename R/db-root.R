# Root and initialization functions

.gcheckroot <- function() {
    if (!exists("GROOT", envir = .misha) || !exists("ALLGENOME", envir = .misha) || is.null(get("GROOT", envir = .misha)) || is.null(get("ALLGENOME", envir = .misha))) {
        stop("Database root directory is not set. Please call gdb.init().", call. = FALSE)
    }
}


.gdir.cd <- function(dir, rescan) {
    oldwd <- getwd()
    on.exit(setwd(oldwd), add = TRUE)
    setwd(get("GWD", envir = .misha))
    tryCatch(
        {
            t <- .gfindtrackinpath(dir)
            if (!is.null(t)) {
                stop(sprintf("Directory %s belongs to track %s", dir, t), call. = FALSE)
            }

            # Check if directory exists before trying to setwd
            if (!dir.exists(dir)) {
                stop(sprintf("Directory does not exist: %s", dir), call. = FALSE)
            }

            tryCatch(
                {
                    setwd(dir)
                },
                error = function(e) {
                    stop(sprintf("Cannot change to directory '%s': %s", dir, e$message), call. = FALSE)
                }
            )

            newwd <- getwd()

            assign("GWD", newwd, envir = .misha)
            setwd(oldwd)
            gdb.reload(rescan)
        },
        # No interrupt handler: Ctrl-C during gdb.reload() used to be swallowed
        # here, so gsetroot() reported success while GROOT pointed at the new
        # database and GTRACKS still listed the old one. Let it propagate so
        # gsetroot()'s cleanup unloads the session instead. `finally` already
        # restores the working directory.
        finally = {
            setwd(oldwd)
        }
    )
}

# Whether the error `e` is a time limit (setTimeLimit()) that was reached, also when a function on
# the way added to its message
.gtime_limit_reached <- function(e) {
    limits <- gettext(c(
        "reached elapsed time limit", "reached CPU time limit",
        "reached session elapsed time limit", "reached session CPU time limit"
    ), domain = "R")
    any(vapply(limits, grepl, logical(1), conditionMessage(e), fixed = TRUE))
}

# The roots of the FASTA genomes this session opened (gsetroot() on a FASTA file), removed when
# the session ends. Each holds the FASTA and the .fai it was made from (`files`), their sizes,
# times and inodes then (`stamp`), the process that made it (`pid`), and how many saved sessions
# (.gdb.session_reopener(), .gdb.session_restorer()) will open it again (`pins`). A forked child
# inherits the roots of its parent; only the process that made a root pins or removes it.
.gfasta_roots <- new.env(parent = emptyenv())

# The size, modification and change times, and device and inode of each file, NA for one that is
# gone: a file rewritten or replaced keeps none of its change time and inode
.gfasta_stamp <- function(files) {
    info <- file.info(files, extra_cols = FALSE)
    list(info$size, as.numeric(info$mtime), as.numeric(info$ctime), .Call("C_gfile_ids", files, PACKAGE = "misha"))
}

# Adds `by` to the pins of the FASTA genome root `groot`; nothing for another root, or for one
# another process made
.gfasta_pin <- function(groot, by) {
    holder <- if (is.character(groot) && length(groot) == 1) get0(groot, envir = .gfasta_roots, inherits = FALSE)
    if (is.environment(holder) && identical(holder$pid, Sys.getpid())) {
        holder$pins <- holder$pins + by
    }
    invisible()
}

# Removes the directory of the FASTA genome root `root`, its directories made writable first. Not
# unlink(force = TRUE): it changes the mode of the files that the links in seq/ point to, the
# user's FASTA and .fai, to 0777; a directory that is a link is not changed either.
.gfasta_unlink_root <- function(root) {
    dirs <- c(root, file.path(root, c("tracks", "seq")))
    Sys.chmod(dirs[!nzchar(Sys.readlink(dirs))], "0700", use_umask = FALSE)
    unlink(root, recursive = TRUE)
}

# Removes the FASTA genome root `root`; a root another process made is only forgotten
.gfasta_remove_root <- function(root) {
    holder <- get0(root, envir = .gfasta_roots, inherits = FALSE)
    if (!is.null(holder)) {
        rm(list = root, envir = .gfasta_roots)
    }
    if (is.null(holder) || identical(holder$pid, Sys.getpid())) {
        .gfasta_unlink_root(root)
    }
}

# Whether the FASTA genome root `root` still has what gsetroot() made in it for the FASTA and
# .fai `files`
.gfasta_root_complete <- function(root, files) {
    seq <- file.path(root, "seq")
    marker <- tryCatch(readLines(file.path(seq, "fasta_genome"), n = 1, warn = FALSE), error = function(e) {
        if (.gtime_limit_reached(e)) stop(e)
        character(0)
    }, warning = function(w) character(0))
    linked <- normalizePath(file.path(seq, c("genome.fa", "genome.fa.fai")), mustWork = FALSE)
    dir.exists(file.path(root, "tracks")) && file.exists(file.path(root, "chrom_sizes.txt")) &&
        identical(marker, files[1]) && identical(linked, files)
}

# Reads chrom_sizes.txt as gsetroot() does: a data frame of chrom (character) and size. With
# `bom`, a UTF-8 byte-order mark at the start of the file stays in the first name, as in the FASTA
# index of a FASTA genome (read.csv drops it in a UTF-8 locale).
.gdb.read_chrom_sizes <- function(path, bom = FALSE) {
    sizes <- read.csv(
        path,
        sep = "\t",
        header = FALSE,
        col.names = c("chrom", "size"),
        colClasses = c("character", "numeric")
    )
    mark <- as.raw(c(0xef, 0xbb, 0xbf))
    if (bom && nrow(sizes)) {
        # the name read has n leading marks; the file has one more when read.csv dropped one
        name <- charToRaw(sizes$chrom[1])
        n <- 0
        while (identical(name[3 * n + 1:3], mark)) n <- n + 1
        if (identical(readBin(path, "raw", 3 * n + 3)[3 * n + 1:3], mark)) {
            sizes$chrom[1] <- paste0(rawToChar(mark), sizes$chrom[1])
        }
    }
    sizes
}

# Reads and checks the FASTA index `fai` of the FASTA file `fasta`: 5 tab-separated columns (name,
# length, offset, line bases, line bytes) of non-negative integers of at most 2^63-1, unique
# names of UTF-8 text without spaces or control characters (bytes 0 to 32 and 127), and for each
# record with bases a line layout and an extent that fit in the file.
# Lines end at LF, CRLF or a lone CR, and lines of only spaces and tabs are skipped; the sequence
# reader (GenomeSeqFetch.cpp) reads the index the same way, as bytes: a NUL byte is refused, and a
# UTF-8 byte-order mark at the start is part of the first name. Returns the names and the lengths.
.gfasta_read_fai <- function(fai, fasta) {
    data <- readBin(fai, "raw", file.size(fai))
    nul <- which(data == as.raw(0))
    if (length(nul)) {
        stop(sprintf("FASTA index %s has a NUL byte (byte %.0f), which a FASTA index cannot hold", fai, nul[1]), call. = FALSE)
    }
    cr <- which(data == as.raw(13))
    crlf <- cr[cr < length(data) & data[cr + 1] == as.raw(10)]
    if (length(crlf)) {
        data <- data[-crlf]
    }
    data[data == as.raw(13)] <- as.raw(10)
    lines <- strsplit(rawToChar(data), "\n", fixed = TRUE, useBytes = TRUE)[[1]]
    # (strsplit drops an empty last field; the tab added keeps it, so a trailing tab is a 6th column)
    rows <- strsplit(paste0(lines[!grepl("^[ \t]*$", lines, useBytes = TRUE)], "\t"), "\t", fixed = TRUE, useBytes = TRUE)
    if (!length(rows) || any(lengths(rows) != 5)) {
        stop(sprintf("%s is not a FASTA index (name, length, offset, line bases, line bytes)", fai), call. = FALSE)
    }
    m <- matrix(unlist(rows), ncol = 5, byrow = TRUE)
    name <- m[, 1]
    bad <- which(!nzchar(name) | !validUTF8(name) | grepl("[\x01-\x20\x7f]", name, useBytes = TRUE))
    if (length(bad)) {
        stop(sprintf("FASTA index %s: the chromosome name %s is empty, not UTF-8 text, or has whitespace or a control character", fai, encodeString(name[bad[1]], quote = "'")), call. = FALSE)
    }
    dup <- name[duplicated(name)]
    if (length(dup)) {
        stop(sprintf("FASTA index %s: chromosome %s appears more than once", fai, dup[1]), call. = FALSE)
    }
    fields <- c("length", "offset", "line bases", "line bytes")
    num <- matrix(NA_real_, nrow(m), 4)
    for (j in 1:4) {
        # at most 2^63-1, as the sequence reader reads it
        digits <- sub("^0+(?=[0-9])", "", m[, j + 1], perl = TRUE)
        n <- nchar(digits)
        high <- suppressWarnings(as.numeric(substr(digits, 1, n - 9)))
        low <- suppressWarnings(as.numeric(substr(digits, n - 8, n)))
        big <- n > 19 | (n == 19 & (high > 9223372036 | (high == 9223372036 & low > 854775807)))
        bad <- which(!grepl("^[0-9]+$", m[, j + 1]) | big)
        if (length(bad)) {
            stop(sprintf("FASTA index %s: the %s of chromosome %s is not a non-negative integer of at most 2^63-1: '%s'", fai, fields[j], name[bad[1]], m[bad[1], j + 1]), call. = FALSE)
        }
        num[, j] <- as.numeric(m[, j + 1])
    }
    len <- num[, 1]
    off <- num[, 2]
    lb <- num[, 3]
    lby <- num[, 4]
    has <- len > 0
    bad <- which(has & (lb <= 0 | lby < lb | lby - lb > 2))
    if (length(bad)) {
        i <- bad[1]
        stop(sprintf(
            "FASTA index %s: chromosome %s has %.0f line bases and %.0f line bytes; a line needs at least one base and at most 2 line-end bytes",
            fai, name[i], lb[i], lby[i]
        ), call. = FALSE)
    }
    size <- file.size(fasta)
    last <- ifelse(has, off + len + (lby - lb) * floor((len - 1) / pmax(lb, 1)), 0)
    bad <- which(has & last > size)
    if (length(bad)) {
        i <- bad[1]
        stop(sprintf(
            "FASTA index %s does not match %s: chromosome %s ends at byte %.0f, past the end of the file (%.0f bytes)",
            fai, fasta, name[i], last[i], size
        ), call. = FALSE)
    }
    data.frame(name = name, length = len, stringsAsFactors = FALSE)
}

# Opens the FASTA file `path` as the genome: a private root in tempdir() holds chrom_sizes.txt
# (from the .fai), an empty read-only tracks/, seq/genome.fa linked to the FASTA, which the
# sequence readers read through its index, and seq/fasta_genome, which marks the root as a FASTA
# genome. The .fai is the one next to the path as given (a link), else the one next to the file it
# points to. The root made before for the same FASTA and .fai is opened again when neither has
# changed (size, times and inode) since and the root is whole; otherwise a new one is made. The
# earlier roots of that FASTA are then removed, except the current root, one a saved session will
# open again, and one another process made.
.gsetroot_fasta <- function(path) {
    given <- if (startsWith(path.expand(path), "/")) path.expand(path) else file.path(getwd(), path)
    fasta <- normalizePath(path, mustWork = TRUE)
    # seq/fasta_genome holds the path of the file as one line (the links to the file and its index
    # may have any name)
    if (grepl("[\r\n]", fasta)) {
        stop(sprintf("The FASTA path %s contains a newline or carriage return; rename or link the file to a path without one", encodeString(fasta)), call. = FALSE)
    }
    compressed <- grepl("\\.(gz|bgz|bz2|xz|zst)$", fasta, ignore.case = TRUE) ||
        identical(readBin(fasta, "raw", 2), as.raw(c(0x1f, 0x8b)))
    if (compressed) {
        stop(sprintf("%s is compressed: gsetroot reads an uncompressed FASTA with a .fai index", fasta), call. = FALSE)
    }
    fai <- c(paste0(given, ".fai"), paste0(fasta, ".fai"))
    fai <- fai[file.exists(fai)][1]
    if (is.na(fai)) {
        stop(sprintf("%s has no index %s.fai; make one with 'samtools faidx %s'", given, basename(given), given), call. = FALSE)
    }
    files <- c(fasta, normalizePath(fai))
    stamp <- .gfasta_stamp(files)
    root <- NULL
    for (r in ls(.gfasta_roots)) {
        holder <- get(r, envir = .gfasta_roots)
        if (is.null(root) && identical(holder$files, files) && identical(holder$stamp, stamp)) {
            # a root that a cleaner of tempdir() emptied in part, or that fails to open, is
            # replaced by a new one; a time limit or an interrupt is raised and keeps the root
            opened <- .gfasta_root_complete(r, files) && tryCatch(
                {
                    gsetroot(r)
                    TRUE
                },
                error = function(e) {
                    if (.gtime_limit_reached(e)) stop(e)
                    FALSE
                }
            )
            if (opened) {
                root <- r
            } else if (holder$pins == 0 || !identical(holder$pid, Sys.getpid())) {
                .gfasta_remove_root(r)
            }
        }
    }
    if (is.null(root)) {
        root <- .gfasta_new_root(fasta, fai, files, stamp)
    }
    assign("FASTA", fasta, envir = .misha)
    for (old in setdiff(ls(.gfasta_roots), root)) {
        holder <- get(old, envir = .gfasta_roots)
        if (identical(holder$files[1], fasta) && holder$pins == 0 && identical(holder$pid, Sys.getpid())) {
            .gfasta_remove_root(old)
        }
    }
    invisible()
}

# Makes a root for the FASTA `fasta` with its index `fai` (`files` and their `stamp` as
# .gsetroot_fasta() has them) and opens it; returns the root
.gfasta_new_root <- function(fasta, fai, files, stamp) {
    contigs <- .gfasta_read_fai(fai, fasta)
    # chrom_sizes.txt must give back each name as it is in the index
    sizes <- tempfile("chrom_sizes")
    on.exit(unlink(sizes), add = TRUE)
    writeLines(sprintf("%s\t%.0f", contigs$name, contigs$length), sizes)
    back <- tryCatch(suppressWarnings(.gdb.read_chrom_sizes(sizes, bom = TRUE)$chrom), error = function(e) {
        if (.gtime_limit_reached(e)) stop(e)
        character(0)
    })
    length(back) <- nrow(contigs)
    bad <- which(is.na(back) | back != contigs$name)
    if (length(bad)) {
        stop(sprintf("FASTA index %s: the chromosome name %s cannot be used by misha (it is read back as another name)", fai, encodeString(contigs$name[bad[1]], quote = "'")), call. = FALSE)
    }

    root <- tempfile("misha-fasta-")
    dir.create(file.path(root, "seq"), recursive = TRUE)
    dir.create(file.path(root, "tracks"))
    holder <- new.env(parent = emptyenv())
    holder$files <- files
    holder$stamp <- stamp
    holder$pins <- 0
    holder$pid <- Sys.getpid()
    reg.finalizer(holder, function(e) {
        if (identical(e$pid, Sys.getpid())) {
            .gfasta_unlink_root(root)
        }
    }, onexit = TRUE)
    assign(root, holder, envir = .gfasta_roots)
    file.copy(sizes, file.path(root, "chrom_sizes.txt"))
    file.symlink(fasta, file.path(root, "seq", "genome.fa"))
    file.symlink(files[2], file.path(root, "seq", "genome.fa.fai"))
    writeLines(fasta, file.path(root, "seq", "fasta_genome"))
    # nothing is written here: refused with a message first (.gcheck_writable())
    Sys.chmod(c(file.path(root, "tracks"), root), "0500", use_umask = FALSE)

    tryCatch(gsetroot(root), error = function(e) {
        .gfasta_remove_root(root)
        stop(e)
    })
    root
}

# Stops when the genome is a FASTA file (gsetroot() on a FASTA): it has no tracks directory, so
# nothing that writes into the database can run. `what` completes "misha cannot ...".
# `fasta` is the FASTA of the current genome by default.
.gcheck_writable <- function(what = "create tracks", fasta = get0("FASTA", envir = .misha, inherits = FALSE)) {
    if (!is.null(fasta)) {
        stop(sprintf(
            "The genome is the FASTA %s, which has no tracks directory, so misha cannot %s; open a database for that (gdb.create() makes one from this FASTA)",
            fasta, what
        ), call. = FALSE)
    }
}

# Whether the database at groot is the root that gsetroot() made for a FASTA file (marked by
# seq/fasta_genome); a database with a genome.fa among its sequence files is not
.gdb.is_fasta_root <- function(groot) {
    file.exists(file.path(groot, "seq", "fasta_genome"))
}

# The FASTA file of a genome path: the path itself when it is a file (gsetroot() of a FASTA), the
# FASTA of a root that gsetroot() made for one, else NULL (a database)
.gdb.fasta_of <- function(groot) {
    if (file.exists(groot) && !dir.exists(groot)) {
        return(normalizePath(groot))
    }
    if (.gdb.is_fasta_root(groot)) {
        return(readLines(file.path(groot, "seq", "fasta_genome"), n = 1, warn = FALSE))
    }
    NULL
}

#' @rdname gdb.init
#' @export
gsetroot <- function(groot = NULL, dir = NULL, rescan = FALSE) {
    if (is.null(groot)) {
        stop("Usage: gsetroot(groot, dir = NULL, rescan = FALSE)", call. = FALSE)
    }

    # Dataset API: only accept single database path
    if (length(groot) > 1) {
        stop("gsetroot() accepts a single database path. Use gdataset.load() to load additional datasets.", call. = FALSE)
    }

    # A FASTA file with its .fai index is a genome without tracks
    if (is.character(groot) && length(groot) == 1 && !is.na(groot) && file.exists(groot) && !dir.exists(groot)) {
        if (!is.null(dir)) {
            stop("A FASTA genome has no tracks directory, so no dir", call. = FALSE)
        }
        .gsetroot_fasta(groot)
        if (rescan) {
            gdb.reload(rescan = TRUE)
        }
        return(invisible())
    }

    # Validate path exists before calling normalizePath
    if (!dir.exists(groot)) {
        stop(sprintf("Database directory does not exist: %s", groot), call. = FALSE)
    }

    # Check for required directories
    tracks_dir <- file.path(groot, "tracks")
    seq_dir <- file.path(groot, "seq")

    if (!dir.exists(tracks_dir)) {
        stop(sprintf("Database directory '%s' does not contain a 'tracks' subdirectory. This does not appear to be a valid misha database.", groot), call. = FALSE)
    }

    if (!dir.exists(seq_dir)) {
        stop(sprintf("Database directory '%s' does not contain a 'seq' subdirectory. This does not appear to be a valid misha database.", groot), call. = FALSE)
    }

    groot <- normalizePath(groot, mustWork = TRUE)

    # Read and validate chrom_sizes BEFORE clearing the current session state, so
    # a missing/malformed chrom_sizes.txt leaves the previously-loaded database
    # intact instead of unloading it on a failed gsetroot.
    chrom_sizes_path <- file.path(groot, "chrom_sizes.txt")
    if (!file.exists(chrom_sizes_path)) {
        stop(sprintf("Database directory '%s' does not contain a chrom_sizes.txt file. This does not appear to be a valid misha database.", groot), call. = FALSE)
    }

    chromsizes <- tryCatch(
        .gdb.read_chrom_sizes(chrom_sizes_path, bom = .gdb.is_fasta_root(groot)),
        error = function(e) {
            stop(sprintf("Failed to read chrom_sizes.txt from '%s': %s", groot, e$message), call. = FALSE)
        }
    )

    if (nrow(chromsizes) == 0) {
        stop("chrom_sizes.txt file does not contain any chromosomes", call. = FALSE)
    }

    # The chromosome names and chrom id order (for per-chromosome databases, the names get the "chr"
    # prefix of the seq files and are sorted), and an indexed seq/ checked against them, before the
    # session state is cleared: a database that fails leaves the loaded one loaded
    chrom_order <- .gdb.chrom_order(groot, chromsizes)
    .gdb.check_genome_idx(groot, chrom_order$names[chrom_order$id_order], chromsizes$size[chrom_order$id_order])

    # Drop the process-static index caches. They are keyed by absolute track /
    # interval-set directory, so pointing the session at a database whose
    # contents changed under the same paths (a rebuilt db, gdb.init_examples()
    # re-extracting the tarball, an external conversion) would otherwise keep
    # routing reads through the previous layout - e.g. opening a track.dat on
    # what is now a per-chromosome track.
    .gdb.clear_all_dir_caches()

    # Clear all state
    assign("ALLGENOME", NULL, envir = .misha)
    assign("ALLGENOME_2D_BUILT", NULL, envir = .misha)
    assign("GROOT", NULL, envir = .misha)
    assign("FASTA", NULL, envir = .misha)
    assign("CHROM_ALIAS", NULL, envir = .misha)
    .refresh_chrom_alias_env()
    assign("GTRACKS_SRC", NULL, envir = .misha)
    assign("GTRACK_DATASET", NULL, envir = .misha)
    assign("GINTERVALS_DATASET", NULL, envir = .misha)
    assign("GDATASETS", character(0), envir = .misha)
    assign("GDATASET_CHROMS", NULL, envir = .misha)

    is_per_chromosome <- chrom_order$per_chromosome
    assign("DB_IS_PER_CHROMOSOME", is_per_chromosome, envir = .misha)

    canonical_names <- chrom_order$names

    # Always compute chromosome aliases for better usability.
    # This allows users to use both "chr1" and "1" interchangeably and
    # ensures aliases remain available after database conversion. When a
    # <groot>/chrom_aliases.tsv exists (written by gdb.build_genome for
    # NCBI sources), refseq/GenBank/sequenceName aliases are added too.
    alias_map <- .compute_chrom_aliases(canonical_names, groot = groot)

    # Include both canonical names and aliases in factor levels.
    # `names(alias_map)` always starts with canonical_names by construction
    # (see .compute_chrom_aliases: basic_names <- chroms ...) and is already
    # de-duplicated, so this is equivalent to unique(c(canonical_names,
    # names(alias_map))) without the ~1 s cost of allocating + uniqueing
    # ~5M strings on a million-contig database.
    all_chrom_names <- names(alias_map)

    intervals <- data.frame(
        chrom = canonical_names,
        start = 0,
        end = as.numeric(chromsizes$size)
    )

    # For indexed databases, preserve the order from chrom_sizes.txt to match genome.idx chromid assignments
    # For per-chromosome databases, sort the names (.gdb.chrom_order: the same order in every locale)
    if (is_per_chromosome) {
        intervals <- intervals[chrom_order$id_order, ]
        canonical_names <- canonical_names[chrom_order$id_order]
    }

    intervals$chrom <- factor(intervals$chrom, levels = canonical_names)

    if (nrow(intervals) == 0) {
        stop("chrom_sizes.txt file does not contain any chromosomes", call. = FALSE)
    }

    # Check for duplicate chromosomes
    dupes <- intervals$chrom[duplicated(intervals$chrom)]
    if (length(dupes) > 0) {
        stop(sprintf("Chromosome \"%s\" appears more than once in chrom_sizes.txt", dupes[1]), call. = FALSE)
    }

    rownames(intervals) <- seq_len(nrow(intervals))

    # Lazy 2D generation: only materialize for small genomes
    contig_threshold <- getOption("gmulticontig.2d.threshold", 100)

    if (nrow(intervals) <= contig_threshold) {
        # Small genome: materialize full 2D grid
        cartesian <- expand.grid(seq_len(nrow(intervals)), seq_len(nrow(intervals)))
        intervals2d <- cbind(intervals[cartesian[, 2], ], intervals[cartesian[, 1], ])
        names(intervals2d) <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2")
        # Ensure chrom1 and chrom2 have the same factor levels as intervals$chrom
        # Use canonical_names only (not aliases) for consistency with 1D intervals
        intervals2d$chrom1 <- factor(intervals2d$chrom1, levels = canonical_names)
        intervals2d$chrom2 <- factor(intervals2d$chrom2, levels = canonical_names)
        rownames(intervals2d) <- seq_len(nrow(intervals2d))
    } else {
        # Large genome: defer 2D generation
        intervals2d <- .create_deferred_2d(nrow(intervals))
    }

    assign("ALLGENOME", list(intervals, intervals2d), envir = .misha)
    assign("GROOT", groot, envir = .misha)
    assign("GWD", groot, envir = .misha)
    # Split the alias map: only the basic toggles (chr-prefix + MT) go into
    # CHROM_ALIAS for the C++ side; the env mirror gets everything (including
    # any TSV-derived NCBI/GenBank/sequenceName aliases) for the R-side
    # .gchroms() to consult at query time.
    n_basic <- attr(alias_map, "n_basic")
    if (is.null(n_basic) || n_basic > length(alias_map)) n_basic <- length(alias_map)
    cpp_map <- if (n_basic > 0L) alias_map[seq_len(n_basic)] else stats::setNames(character(0), character(0))
    attr(cpp_map, "n_basic") <- NULL
    assign("CHROM_ALIAS", cpp_map, envir = .misha)
    .refresh_chrom_alias_env(full_alias_map = alias_map)

    # Check if database cache is dirty
    if (.gdb.cache_is_dirty(groot)) {
        rescan <- TRUE
    }

    # Best-effort cleanup of leftover trash dirs from prior sessions. Only the
    # top-level tracks/ directory is swept; per-track parents are handled
    # lazily on next operation in that namespace.
    try(
        .gdb.trash_sweep_old(tracks_dir, max_age_hours = 24),
        silent = TRUE
    )

    success <- FALSE
    tryCatch(
        {
            if (is.null(dir)) {
                # Default to tracks directory
                .gdir.cd(file.path(groot, "tracks"), rescan)
            } else {
                if (nchar(dir) < 1) {
                    stop("dir argument is an empty string", call. = FALSE)
                }

                # Check if user is trying to pass a second database path instead of a directory
                # This is a common mistake when migrating from single-db to multi-db
                if (dir.exists(dir)) {
                    has_tracks <- dir.exists(file.path(dir, "tracks"))
                    has_seq <- dir.exists(file.path(dir, "seq"))
                    has_chrom_sizes <- file.exists(file.path(dir, "chrom_sizes.txt"))

                    if ((has_tracks || has_seq) && has_chrom_sizes) {
                        stop(sprintf(
                            "The 'dir' parameter ('%s') looks like a misha database path.\nTo connect multiple databases, use: gsetroot(\"%s\"); gdataset.load(\"%s\")",
                            dir, groot[1], dir
                        ), call. = FALSE)
                    }
                }

                c <- substr(dir, 1, 1)
                if (c == "~" || c == "/") {
                    .gdir.cd(dir, rescan)
                } else {
                    .gdir.cd(paste(groot, dir, sep = "/"), rescan)
                }
            }
            if (.gdb.is_fasta_root(groot)) {
                assign("FASTA", .gdb.fasta_of(groot), envir = .misha)
            }
            success <- TRUE
        },
        finally = {
            if (!success) {
                assign("ALLGENOME", NULL, envir = .misha)
                assign("ALLGENOME_2D_BUILT", NULL, envir = .misha)
                assign("GROOT", NULL, envir = .misha)
                assign("FASTA", NULL, envir = .misha)
                assign("GWD", NULL, envir = .misha)
                assign("CHROM_ALIAS", NULL, envir = .misha)
                .refresh_chrom_alias_env()
                assign("DB_IS_PER_CHROMOSOME", NULL, envir = .misha)
                assign("GTRACKS_SRC", NULL, envir = .misha)
                assign("GTRACK_DATASET", NULL, envir = .misha)
                assign("GINTERVALS_DATASET", NULL, envir = .misha)
                assign("GDATASETS", character(0), envir = .misha)
                assign("GDATASET_CHROMS", NULL, envir = .misha)
            }
        }
    )
}


#' Unloads the genome database
#'
#' Unloads the currently active genome database and clears the session state.
#'
#' Resets the misha session to an uninitialized state: the database root, the
#' working directory, the genome intervals, the virtual tracks, the loaded
#' datasets, the chromosome aliases and the track / intervals-set
#' auto-completion symbols are all cleared. After calling this function
#' \code{\link{gdb.init}} (or \code{\link{gsetroot}}) must be called again
#' before any other misha function is used.
#'
#' Package internals are preserved, so the package itself stays loaded; this is
#' not the same as detaching the package.
#'
#' @return None.
#' @seealso \code{\link{gdb.init}}, \code{\link{gsetroot}},
#' \code{\link{gdb.reload}}
#' @keywords ~database
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' gdb.unload()
#' gdb.init_examples()
#'
#' @export gdb.unload
gdb.unload <- function() {
    # Remove the per-name auto-completion symbols first, then their registries.
    for (listvar in c("GTRACKS", "GINTERVS")) {
        if (exists(listvar, envir = .misha, inherits = FALSE)) {
            syms <- get(listvar, envir = .misha)
            syms <- syms[vapply(syms, function(s) exists(s, envir = .misha, inherits = FALSE), logical(1))]
            if (length(syms)) {
                remove(list = syms, envir = .misha)
            }
            remove(list = listvar, envir = .misha)
        }
    }

    session_vars <- c(
        "GROOT", "GWD", "ALLGENOME", "ALLGENOME_2D_BUILT", "GINTERVID", "GITERATOR.INTERVALS",
        "GVTRACKS", "GDATASETS", "GDATASET_CHROMS", "GTRACK_DATASET", "GINTERVALS_DATASET", "GTRACKS_SRC",
        "CHROM_ALIAS", "DB_IS_PER_CHROMOSOME", "FASTA"
    )
    for (v in session_vars) {
        if (exists(v, envir = .misha, inherits = FALSE)) {
            remove(list = v, envir = .misha)
        }
    }

    invisible(NULL)
}

#' Evaluates code with another database as the current one
#'
#' Makes \code{groot} the current database (as \code{\link{gdb.init}}),
#' evaluates \code{code}, and puts the session back: it opens the previous
#' database again, so tracks and interval sets that \code{code} created or
#' removed in it are listed as they are, and restores its working directory,
#' loaded datasets and virtual tracks. This happens also when \code{code}
#' fails. A dataset that cannot be loaded again, or a working directory that
#' no longer exists, is left out with a warning (the working directory is then
#' the database's tracks directory). If \code{groot} is already the current
#' database, \code{code} is evaluated and nothing changes.
#'
#' @param groot the root directory of the database to use while \code{code}
#' runs, or a FASTA file with its index (as \code{\link{gsetroot}})
#' @param code the code to evaluate
#' @return The value of \code{code}.
#' @seealso \code{\link{gdb.init}}, \code{\link{gwith.vtracks}},
#' \code{\link{gdataset.load}}
#' @keywords ~db
#' @examples
#' \dontshow{
#' options(gmax.processes = 2)
#' }
#'
#' gdb.init_examples()
#' other <- tempfile()
#' gdb.create_linked(other, parent = .misha$GROOT)
#' gwith.db(other, gtrack.ls())
#' gtrack.ls()
#'
#' @export gwith.db
gwith.db <- function(groot, code) {
    if (missing(groot) || is.null(groot)) {
        stop("Usage: gwith.db(groot, code)", call. = FALSE)
    }
    if (!file.exists(groot)) {
        stop(sprintf("Database directory %s does not exist", groot), call. = FALSE)
    }
    old_groot <- get0("GROOT", envir = .misha, inherits = FALSE)
    loaded <- !is.null(old_groot) && !identical(old_groot, "")
    if (loaded) {
        # a FASTA genome is current as its file
        current <- get0("FASTA", envir = .misha, inherits = FALSE)
        if (is.null(current) || dir.exists(groot)) {
            current <- old_groot
        }
        if (normalizePath(current, mustWork = FALSE) == normalizePath(groot)) {
            return(code)
        }
    }
    restore <- if (loaded) .gdb.session_reopener() else gdb.unload
    on.exit(restore(), add = TRUE)
    gdb.init(groot)
    code
}

# The current session (its database, working directory, datasets, virtual tracks), for a function
# that loads another database for a while. The returned function opens the database again, so its
# track and interval lists are read as they are then, and puts back the datasets, the working
# directory and the virtual tracks; once, later calls do nothing. If the database cannot be opened
# again, the session is put back as it was saved; a dataset that cannot be loaded again is left
# out, and a working directory that is gone is replaced by the database's tracks directory, each
# with a warning.
.gdb.session_reopener <- function() {
    saved <- as.list(.misha, all.names = TRUE)
    # its root is not removed while the session is saved (.gsetroot_fasta())
    .gfasta_pin(saved$GROOT, 1)
    function() {
        if (is.null(saved)) {
            return(invisible())
        }
        snapshot <- saved
        saved <<- NULL
        .gfasta_pin(snapshot$GROOT, -1)
        # a time limit (setTimeLimit()) reached while the session is opened again is raised, not
        # warned about; an interrupt is not an error, so it is raised anyway
        put_back <- function() {
            rm(list = ls(.misha, all.names = TRUE), envir = .misha)
            list2env(snapshot, envir = .misha)
            .gdb.clear_all_dir_caches()
            invisible()
        }
        reopened <- tryCatch(
            {
                gsetroot(snapshot$GROOT)
                TRUE
            },
            error = function(e) {
                if (.gtime_limit_reached(e)) {
                    put_back()
                    stop(e)
                }
                warning(sprintf("Cannot open the database %s again (%s); its track and interval lists are those from before", snapshot$GROOT, conditionMessage(e)), call. = FALSE)
                FALSE
            }
        )
        if (!reopened) {
            return(put_back())
        }
        for (ds in snapshot$GDATASETS) {
            tryCatch(gdataset.load(ds, force = TRUE), error = function(e) {
                if (.gtime_limit_reached(e)) stop(e)
                warning(sprintf("Cannot load the dataset %s again (%s); it is not loaded", ds, conditionMessage(e)), call. = FALSE)
            })
        }
        tracks_dir <- file.path(snapshot$GROOT, "tracks")
        if (!is.null(snapshot$GWD) && normalizePath(snapshot$GWD, mustWork = FALSE) != normalizePath(tracks_dir, mustWork = FALSE)) {
            tryCatch(.gdir.cd(snapshot$GWD, FALSE), error = function(e) {
                if (.gtime_limit_reached(e)) stop(e)
                warning(sprintf("Cannot go back to the directory %s (%s); the working directory is %s", snapshot$GWD, conditionMessage(e), get("GWD", envir = .misha)), call. = FALSE)
            })
        }
        if (is.null(snapshot$GVTRACKS)) {
            if (exists("GVTRACKS", envir = .misha, inherits = FALSE)) remove(list = "GVTRACKS", envir = .misha)
        } else {
            assign("GVTRACKS", snapshot$GVTRACKS, envir = .misha)
        }
        invisible()
    }
}

# The session as it is now (its database, datasets, working directory, virtual tracks), for a
# function that loads another database to read from it. The returned function puts it back, once;
# later calls do nothing. Called with discard = TRUE, it drops the saved session instead.
.gdb.session_restorer <- function() {
    saved <- as.list(.misha, all.names = TRUE)
    # its root is not removed while the session is saved (.gsetroot_fasta())
    .gfasta_pin(saved$GROOT, 1)
    function(discard = FALSE) {
        if (is.null(saved)) {
            return(invisible())
        }
        .gfasta_pin(saved$GROOT, -1)
        if (discard) {
            saved <<- NULL
            return(invisible())
        }
        rm(list = ls(.misha, all.names = TRUE), envir = .misha)
        list2env(saved, envir = .misha)
        saved <<- NULL
        # the other database's directories were cached under their own paths
        .gdb.clear_all_dir_caches()
        invisible()
    }
}

#' Create a linked database with symlinks to a parent database
#'
#' Creates a new database directory structure with symbolic links to the
#' parent database's seq/ directory and chrom_sizes.txt file.
#'
#' This is useful for creating a writable database that shares sequence
#' data with a read-only main database. The new database can be set as the
#' working database via \code{gsetroot()}, and then the parent database
#' can be loaded as a dataset via \code{gdataset.load()}.
#'
#' @param path Path for the new linked database
#' @param parent Path to the parent database (with seq and chrom_sizes.txt)
#' @return Invisible TRUE on success
#' @seealso \code{\link{gsetroot}}, \code{\link{gdb.create}},
#'   \code{\link{gdataset.load}}, \code{\link{gdataset.ls}}
#' @keywords ~db ~database ~create
#' @examples
#' \dontrun{
#' # Create linked database sharing sequence data with main database
#' gdb.create_linked("~/my_tracks", parent = "/shared/genomics/hg38")
#'
#' # Set linked database as working database and load parent as dataset
#' gsetroot("~/my_tracks")
#' gdataset.load("/shared/genomics/hg38")
#' }
#'
#' @export gdb.create_linked
gdb.create_linked <- function(path, parent) {
    if (missing(path) || missing(parent)) {
        stop("Usage: gdb.create_linked(path, parent)", call. = FALSE)
    }

    parent <- normalizePath(parent, mustWork = TRUE)
    path <- path.expand(path)
    if (.gdb.is_fasta_root(parent)) {
        stop("The parent is a FASTA genome (gsetroot() of a FASTA file), not a database", call. = FALSE)
    }

    # Validate parent database
    parent_chrom_sizes <- file.path(parent, "chrom_sizes.txt")
    parent_seq <- file.path(parent, "seq")
    if (!file.exists(parent_chrom_sizes)) {
        stop("Parent database missing chrom_sizes.txt", call. = FALSE)
    }
    if (!dir.exists(parent_seq)) {
        stop("Parent database missing seq/ directory", call. = FALSE)
    }

    if (dir.exists(path)) {
        stop(sprintf("Directory '%s' already exists", path), call. = FALSE)
    }

    # Create user database structure
    .gwith_umask({
        dir.create(path, recursive = TRUE, showWarnings = FALSE)
        dir.create(file.path(path, "tracks"), showWarnings = FALSE)
    })

    # Create symlinks to parent database
    chrom_link <- file.path(path, "chrom_sizes.txt")
    seq_link <- file.path(path, "seq")

    if (!file.symlink(parent_chrom_sizes, chrom_link)) {
        unlink(path, recursive = TRUE)
        stop("Failed to create symbolic link for chrom_sizes.txt", call. = FALSE)
    }

    if (!file.symlink(parent_seq, seq_link)) {
        unlink(path, recursive = TRUE)
        stop("Failed to create symbolic link for seq/", call. = FALSE)
    }

    message(sprintf("Created linked database at %s (linked to %s)", path, parent))
    invisible(TRUE)
}
