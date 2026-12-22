# Core chromosome and genome functions

# Build (or refresh) an environment-based mirror of CHROM_ALIAS for O(1)
# lookup. R's named-vector subscript path uses match(), which rebuilds an
# internal hash on every call - O(M) per call, where M is the alias count.
# For large alias maps (e.g. NCBI assemblies with chrom_aliases.tsv loaded:
# ~12k entries on rabbit), this becomes the dominant cost in .gchroms().
# An environment offers genuine O(1) hashed lookup that survives across calls.
.refresh_chrom_alias_env <- function(full_alias_map = NULL,
                                     lazy_threshold = getOption("misha.chrom_alias_lazy_threshold", 1e6)) {
    # Drop any existing mirror first.
    if (exists("CHROM_ALIAS_ENV", envir = .misha, inherits = FALSE)) {
        rm("CHROM_ALIAS_ENV", envir = .misha)
    }
    # Drop any stale pending map; caller will set a fresh one if applicable.
    if (exists("CHROM_ALIAS_PENDING", envir = .misha, inherits = FALSE)) {
        rm("CHROM_ALIAS_PENDING", envir = .misha)
    }
    if (!exists("CHROM_ALIAS", envir = .misha, inherits = FALSE)) {
        return(invisible(NULL))
    }
    # The env mirror exists only to give O(1) lookup for the *extra* aliases
    # (TSV-derived NCBI/GenBank/sequenceName) that don't go into the
    # C++-facing CHROM_ALIAS. If the full map is the same as CHROM_ALIAS
    # (no TSV extras present), skip building the env entirely - .gchroms
    # then uses the original named-vector path with no per-call overhead.
    cpp_map <- get("CHROM_ALIAS", envir = .misha)
    alias_map <- full_alias_map
    if (is.null(alias_map) || length(alias_map) == length(cpp_map)) {
        return(invisible(NULL))
    }
    # Defer the env build for very large maps. list2env(as.list(named_char))
    # is ~10us per entry; on the Phylo447 / Crocidura assembly's 7.2M-entry
    # alias map that's ~80s of gsetroot stall. The full map is stashed in
    # CHROM_ALIAS_PENDING and .gchroms() materializes the env on the first
    # query that actually requires alias resolution (i.e. has a non-canonical
    # name). Canonical-only workflows never pay the cost.
    if (length(alias_map) > lazy_threshold) {
        assign("CHROM_ALIAS_PENDING", alias_map, envir = .misha)
        return(invisible(NULL))
    }
    env <- new.env(
        hash = TRUE, parent = emptyenv(),
        size = max(length(alias_map), 1L)
    )
    if (length(alias_map)) {
        list2env(as.list(alias_map), envir = env)
    }
    assign("CHROM_ALIAS_ENV", env, envir = .misha)
    invisible(NULL)
}

# Materialize the alias env from CHROM_ALIAS_PENDING. Called by .gchroms() the
# first time a query needs alias resolution on a DB whose map was deferred at
# gsetroot time.
.materialize_chrom_alias_env <- function() {
    if (!exists("CHROM_ALIAS_PENDING", envir = .misha, inherits = FALSE)) {
        return(invisible(NULL))
    }
    full_map <- get("CHROM_ALIAS_PENDING", envir = .misha)
    env <- new.env(
        hash = TRUE, parent = emptyenv(),
        size = max(length(full_map), 1L)
    )
    if (length(full_map)) {
        list2env(as.list(full_map), envir = env)
    }
    assign("CHROM_ALIAS_ENV", env, envir = .misha)
    rm("CHROM_ALIAS_PENDING", envir = .misha)
    invisible(NULL)
}

# Look up a single chrom name in the alias env. Returns the canonical target
# or NA_character_ if not present.
.chrom_alias_lookup <- function(name, env) {
    if (exists(name, envir = env, inherits = FALSE)) {
        get(name, envir = env, inherits = FALSE)
    } else {
        NA_character_
    }
}

.gchroms <- function(chroms) {
    if (!is.character(chroms)) {
        chroms <- as.character(chroms)
    }

    allchroms <- get("ALLGENOME", envir = .misha)[[1]]$chrom
    uniq <- unique(chroms)

    # chr-prefix toggling (chr1 <-> 1, chrX <-> X), mitochondrial aliasing
    # (M <-> MT <-> chrM), and accession aliasing (chr1 <-> NC_*) are all
    # handled via CHROM_ALIAS / CHROM_ALIAS_ENV, populated by
    # .compute_chrom_aliases at DB-load time. The env mirror gives O(1)
    # lookup; falling back to the named vector path keeps backward compat
    # if an external caller manipulates .misha$CHROM_ALIAS directly without
    # refreshing the env.
    has_alias_env <- exists("CHROM_ALIAS_ENV", envir = .misha, inherits = FALSE)
    has_alias_map <- exists("CHROM_ALIAS", envir = .misha, inherits = FALSE)

    # Lazy alias-env materialization: if .refresh_chrom_alias_env deferred the
    # build (huge alias map, e.g. Phylo447), build it now -- but only when the
    # query actually needs alias resolution. Canonical-only queries take a
    # direct match() shortcut and never pay either the env build or the
    # named-vector hash on CHROM_ALIAS.
    if (!has_alias_env &&
        exists("CHROM_ALIAS_PENDING", envir = .misha, inherits = FALSE)) {
        indices <- match(chroms, allchroms)
        if (!anyNA(indices)) {
            # All canonical; allchroms[] yields factor-typed output, matching
            # the function's "alias-resolution" tail return semantics.
            return(allchroms[indices])
        }
        .materialize_chrom_alias_env()
        has_alias_env <- exists("CHROM_ALIAS_ENV", envir = .misha, inherits = FALSE)
    }

    if (has_alias_env) {
        env <- get("CHROM_ALIAS_ENV", envir = .misha)
        # Fast probe: do any unique chroms hit the alias env at all?
        # (We deliberately don't gate on length(env) here -- length() on a
        # 7M-entry env is ~700 ms, while a per-uniq exists() probe on the same
        # env is ~5 us.)
        any_hit <- FALSE
        for (u in uniq) {
            if (exists(u, envir = env, inherits = FALSE)) {
                any_hit <- TRUE
                break
            }
        }
        if (!any_hit) {
            if (all(uniq %in% allchroms)) {
                return(chroms)
            }
        } else {
            # Map only the unique values, then expand back to chroms.
            u_targets <- vapply(uniq, .chrom_alias_lookup, character(1), env = env)
            names(u_targets) <- uniq
            mapped <- u_targets[chroms]
            matched <- !is.na(mapped)
            if (any(matched)) {
                chroms[matched] <- unname(mapped[matched])
            } else if (all(uniq %in% allchroms)) {
                return(chroms)
            }
        }
    } else if (has_alias_map) {
        # Backward-compat path: no env mirror present (e.g. user assigned
        # CHROM_ALIAS manually). Use the named-vector fallback.
        alias_map <- get("CHROM_ALIAS", envir = .misha)
        if (length(alias_map)) {
            alias_names <- names(alias_map)
            if (length(alias_names) && !any(uniq %in% alias_names)) {
                if (all(uniq %in% allchroms)) {
                    return(chroms)
                }
            } else {
                mapped <- alias_map[chroms]
                matched <- !is.na(mapped)
                if (!any(matched) && all(uniq %in% allchroms)) {
                    return(chroms)
                }
                if (any(matched)) chroms[matched] <- mapped[matched]
            }
        } else if (all(uniq %in% allchroms)) {
            return(chroms)
        }
    } else if (all(uniq %in% allchroms)) {
        return(chroms)
    }

    indices <- match(chroms, allchroms)

    err.chroms <- chroms[is.na(indices)]
    if (length(err.chroms) > 0) {
        sample_known <- utils::head(as.character(allchroms), 5)
        more <- if (length(allchroms) > 5) sprintf(", ... (%d total)", length(allchroms)) else ""
        stop(sprintf(
            "Chromosome %s does not exist in the database. Known chromosomes: %s%s. To register custom names, set .misha$CHROM_ALIAS.",
            err.chroms[1], paste(sample_known, collapse = ", "), more
        ), call. = FALSE)
    }
    allchroms[indices]
}

# .gchroms(as.character(x)) for a factor x, mapping its levels instead of its rows: a genome-wide
# gextract returns ~10^8 rows but only as many levels as the genome has contigs. Only the levels in
# use are mapped, as that call maps only the values present, so the result (values, type, levels)
# is the same. An NA, or a level .gchroms() rejects, goes through that call itself, so the error
# names the same chromosome.
.gchroms_factor <- function(x) {
    codes <- unclass(x)
    attributes(codes) <- NULL
    if (anyNA(codes)) {
        return(.gchroms(as.character(x)))
    }
    lv <- levels(x)
    used <- which(tabulate(codes, length(lv)) > 0L)
    mapped <- tryCatch(.gchroms(lv[used]), error = function(e) NULL)
    if (is.null(mapped)) {
        return(.gchroms(as.character(x)))
    }
    pos <- integer(length(lv))
    pos[used] <- seq_along(used)
    mapped[pos[codes]]
}

.gnormalize_chrom_names <- function(intervals) {
    if (!is.data.frame(intervals)) {
        return(intervals)
    }

    normalize_col <- function(df, col) {
        if (col %in% colnames(df)) {
            x <- df[[col]]
            df[[col]] <- if (is.factor(x)) .gchroms_factor(x) else .gchroms(as.character(x))
        }
        df
    }

    intervals <- normalize_col(intervals, "chrom")
    intervals <- normalize_col(intervals, "chrom1")
    intervals <- normalize_col(intervals, "chrom2")
    intervals
}

.is_per_chromosome_db <- function(groot, chromsizes) {
    # indexed as gdb.convert_to_indexed() and the sequence readers see it: genome.idx and
    # genome.seq both, not a genome.idx left over from an interrupted conversion
    if (file.exists(file.path(groot, "seq", "genome.idx")) && file.exists(file.path(groot, "seq", "genome.seq"))) {
        return(FALSE)
    }

    if (!nrow(chromsizes)) {
        return(FALSE)
    }

    names_chr <- chromsizes$chrom
    no_prefix <- names_chr[!startsWith(names_chr, "chr")]

    if (!length(no_prefix)) {
        return(FALSE)
    }

    if (length(no_prefix) < 0.8 * length(names_chr)) {
        return(FALSE)
    }

    seq_dir <- file.path(groot, "seq")
    sample_names <- head(no_prefix, 5)
    prefixed_exist <- vapply(sample_names, function(name) {
        file.exists(file.path(seq_dir, paste0("chr", name, ".seq")))
    }, logical(1))

    if (!all(prefixed_exist)) {
        return(FALSE)
    }

    unprefixed_exist <- vapply(sample_names, function(name) {
        file.exists(file.path(seq_dir, paste0(name, ".seq")))
    }, logical(1))

    if (any(unprefixed_exist)) {
        return(FALSE)
    }

    TRUE
}

# The canonical chromosome names of the database at groot and the order of their chrom
# ids, as gsetroot() sets them; chromsizes is its chrom_sizes.txt. A per-chromosome
# database (.is_per_chromosome_db) gets the "chr" prefix of its seq files, and its chrom
# ids follow the sorted names (.gdb.chrom_sort_key), for backward compatibility with
# existing test snapshots. Any other database keeps the chrom_sizes.txt order, which
# matches the chromids of an indexed database's genome.idx. An indexed track (track.idx)
# is keyed by these ids. Returns list(names, id_order, per_chromosome): names in
# chrom_sizes.txt order, and chrom id i (0-based) is names[id_order[i + 1]].
.gdb.chrom_order <- function(groot, chromsizes) {
    per_chromosome <- .is_per_chromosome_db(groot, chromsizes)
    names <- chromsizes$chrom
    if (!per_chromosome) {
        return(list(names = names, id_order = seq_along(names), per_chromosome = FALSE))
    }
    needs_prefix <- !startsWith(names, "chr")
    names[needs_prefix] <- paste0("chr", names[needs_prefix])
    # radix: by bytes in every locale, and stable as order() is
    list(names = names, id_order = order(.gdb.chrom_sort_key(names), method = "radix"), per_chromosome = TRUE)
}

# An indexed seq/ (genome.idx and genome.seq) is read by chrom id: the index's contig i holds the
# sequence of chrom id i. Stop unless its contig lengths are the database's chromosome sizes in chrom
# id order (names, sizes: the database's, in chrom id order), and unless every name the two share
# (up to the "chr" prefix) is at the same chrom id in both, as otherwise chromosomes read other
# chromosomes' sequence: a seq/ linked to a database converted after this one was made from it, or
# the reverse. Contigs named differently at the same chrom ids with the same sizes (another naming
# of the same assembly, as tgdb/evo/Phylo241/NZW_T2T) are a warning: the index cannot show whether
# they are the same contigs. A chrom_sizes.txt may list only the index's first contigs (trimmed by
# hand), with their names and sizes.
.gdb.check_genome_idx <- function(groot, names, sizes) {
    seq_dir <- file.path(groot, "seq")
    if (!file.exists(file.path(seq_dir, "genome.idx")) || !file.exists(file.path(seq_dir, "genome.seq"))) {
        return(invisible())
    }
    idx <- .gcall("gseq_validate_index", seq_dir, .misha_env())
    sizes <- as.numeric(sizes)
    mismatch <- function(what) {
        # a seq/ that is another database's: that database's chrom_sizes.txt is the one to match
        owner <- dirname(normalizePath(seq_dir))
        hint <- if (owner != normalizePath(groot) && file.exists(file.path(owner, "chrom_sizes.txt"))) {
            sprintf(" Its seq/ is in %s: if that database was converted after this one was made from it, copy %s into %s.", owner, file.path(owner, "chrom_sizes.txt"), groot)
        } else {
            ""
        }
        stop(sprintf(
            "%s/genome.idx does not match chrom_sizes.txt in %s: %s, so chromosomes would read other chromosomes' sequence.%s",
            seq_dir, groot, what, hint
        ), call. = FALSE)
    }
    n <- length(sizes)
    if (n > length(idx$length) || !identical(idx$length[seq_len(n)], sizes)) {
        k <- seq_len(max(length(idx$length), n))
        i <- which(is.na(idx$length[k]) | is.na(sizes[k]) | idx$length[k] != sizes[k])[1]
        describe <- function(name, size) {
            if (is.na(name)) "missing" else if (is.na(size)) sprintf("%s (with no size)", name) else sprintf("%s (%.0f bp)", name, size)
        }
        mismatch(sprintf("chrom id %d is %s in the index and %s in chrom_sizes.txt", i - 1L, describe(idx$name[i], idx$length[i]), describe(names[i], sizes[i])))
    }
    # the prefix is dropped only from the names that differ (millions of contigs in some databases)
    idx$name <- idx$name[seq_len(n)]
    differ <- which(idx$name != names)
    if (length(differ)) {
        # A chromosome listed twice stops: by the same name, or by a name that differs from the
        # index's at its chrom id while its form with or without "chr" is listed at a chrom id the
        # index gives that name (as "chr1" and "1" for an index with only "chr1"). Each name reads
        # its own chrom id, but misha takes a name with or without "chr" for the same chromosome,
        # so such a file is ambiguous. Names equal to the index's (distinct contigs "chr1" and "1")
        # are not compared so.
        same <- duplicated(names) | duplicated(names, fromLast = TRUE)
        first <- match(names[differ], names)
        last <- length(names) + 1L - match(names[differ], rev(names))
        twins <- ifelse(same[differ], ifelse(first != differ, first, last), NA)
        other <- ifelse(startsWith(names[differ], "chr"), sub("^chr", "", names[differ]), paste0("chr", names[differ]))
        prefix_twins <- match(other, names)
        prefix_twins[!is.na(prefix_twins) & sub("^chr", "", idx$name[prefix_twins]) != sub("^chr", "", names[differ])] <- NA
        twins[is.na(twins)] <- prefix_twins[is.na(twins)]
        k <- which(!is.na(twins))[1]
        dup <- if (is.na(k)) 0L else differ[k]
        twin <- if (is.na(k)) NA else twins[k]
        if (dup) {
            stop(sprintf(
                "chrom_sizes.txt in %s lists the same chromosome twice: %s (chrom id %d) and %s (chrom id %d).",
                groot, names[min(dup, twin)], min(dup, twin) - 1L, names[max(dup, twin)], max(dup, twin) - 1L
            ), call. = FALSE)
        }
    }
    idx_names <- sub("^chr", "", idx$name[differ])
    db_names <- sub("^chr", "", names[differ])
    keep <- idx_names != db_names
    differ <- differ[keep]
    if (length(differ)) {
        # a name of chrom_sizes.txt at another chrom id in the index
        moved <- match(db_names[keep], idx_names[keep])
        i <- which(!is.na(moved))[1]
        if (!is.na(i)) {
            mismatch(sprintf("%s is chrom id %d in chrom_sizes.txt and %d in the index", names[differ[i]], differ[i] - 1L, differ[moved[i]] - 1L))
        }
        if (n < length(idx$length)) {
            mismatch(sprintf(
                "chrom_sizes.txt lists %d of the index's %d contigs, which have to be its first ones, and chrom id %d is %s in the index and %s in chrom_sizes.txt",
                n, length(idx$length), differ[1] - 1L, idx$name[differ[1]], names[differ[1]]
            ))
        }
        warning(sprintf(
            "%s/genome.idx names %d of its %d contigs differently from chrom_sizes.txt in %s (chrom id %d is %s in the index and %s in chrom_sizes.txt). Sequence is read by chrom id and the sizes agree, so each chromosome reads the index contig at its chrom id; unless that is the same contig under another name, its sequence is wrong.",
            seq_dir, length(differ), length(names), groot, differ[1] - 1L, idx$name[differ[1]], names[differ[1]]
        ), call. = FALSE)
    }
    invisible()
}

# Keys that sort by bytes as the names sort under ICU's root collation, which is how order()
# sorts a character vector in an R built with ICU and run in an en_US.UTF-8 session, the
# lab's setting when per-chromosome databases got their chrom ids. order() on the names
# themselves follows the session's LC_COLLATE instead: a C locale sorts by bytes and puts
# chr10 before chr1_KI270706v1_random, so a session's locale changed the chrom ids.
#
# For ASCII, ICU root gives each printable character a primary weight, in the order of
# `punct_digits` below and then the letters, a letter's two cases sharing one; the cases
# differ at the tertiary level, lowercase first; control characters are ignored. Names are
# compared by their primary weights, then by their tertiary weights. A byte outside ASCII
# sorts after every ASCII character, by its value: ICU's order of non-ASCII characters is
# not reproduced, so a name with one may sort differently than order() sorts it in an
# en_US.UTF-8 session. TAB, LF and CR are not ignored by ICU either (it sorts them before the
# space), so a name with one of them sorts differently too. pymisha's r_collate_less (src/PMDb.cpp) uses the same rule, as of
# commit e6c52e9 on its chrom-names-r-order branch; released pymisha does not yet.
.gdb.chrom_sort_key <- function(names) {
    punct_digits <- utf8ToInt(" _-,;:!?.'\"()[]{}@*/\\&#%`^+<=>|~$0123456789")
    primary <- rep(NA_integer_, 256) # by byte value + 1; NA: ignored
    tertiary <- integer(256)
    primary[punct_digits + 1L] <- seq_along(punct_digits)
    letter_weights <- length(punct_digits) + seq_len(26)
    primary[utf8ToInt(paste(letters, collapse = "")) + 1L] <- letter_weights
    primary[utf8ToInt(paste(LETTERS, collapse = "")) + 1L] <- letter_weights
    tertiary[utf8ToInt(paste(LETTERS, collapse = "")) + 1L] <- 1L
    primary[129:256] <- 1000L + 128:255
    # fixed-width primary weights, then a space (below any digit, so a name sorts before the
    # names it is a prefix of), then the tertiary weights
    vapply(names, function(name) {
        bytes <- as.integer(charToRaw(name)) + 1L
        bytes <- bytes[!is.na(primary[bytes])]
        paste0(paste(sprintf("%04d", primary[bytes]), collapse = ""), " ", paste(tertiary[bytes], collapse = ""))
    }, character(1), USE.NAMES = FALSE)
}

# Build the full alias map (chr-prefix toggles + MT aliases + optional TSV
# extras like refseqAccession / genbankAccession / sequenceName / chrName).
# The result is consumed in two ways at .store_chrom_aliases time:
#   - The "basic" subset (everything EXCEPT the TSV extras) goes to
#     .misha$CHROM_ALIAS, which the C++ IntervUtils constructor iterates on
#     every .gcall(). Keeping this small bounds per-call overhead.
#   - The full map (including TSV extras) goes to .misha$CHROM_ALIAS_ENV, used
#     by the R-side .gchroms() for query-time alias resolution. The C++ side
#     does not get it: its chromosome key reads chrom_aliases.tsv itself, at the
#     first name that is neither a chromosome nor a CHROM_ALIAS alias
#     (GenomeChromKey::set_aliases_file).
# Self-mapping entries (chrom -> chrom) are kept in the alias map so that
# .gchroms() always takes the alias-resolution path for canonical names; that
# path returns chroms typed by ALLGENOME's factor, while the fast "all
# canonical" early-return would otherwise hand back the input character
# vector and silently strip factor-ness from gextract output. The C++
# add_chrom_alias no-ops on entries whose alias already names a chrom, so
# self-entries cost only a no-op lookup on the C++ side.
.compute_chrom_aliases <- function(chroms, groot = NULL) {
    if (!is.character(chroms)) chroms <- as.character(chroms)
    chroms <- unique(chroms)
    n <- length(chroms)
    if (!n) {
        result <- stats::setNames(character(0), character(0))
        attr(result, "n_basic") <- 0L
        return(result)
    }

    has_chr_prefix <- startsWith(chroms, "chr")
    any_chr_prefix <- any(has_chr_prefix)

    # Cheap mito detection on million-contig assemblies: enumerate the known
    # forms and let %in% (hashed) decide. Skips the O(N) toupper / ifelse /
    # paste0 work that the general path needs only for the mito branch.
    # The general path below still uses toupper-based detection so unusual
    # mito naming (e.g. "MT-DNA") in smaller curated assemblies still works.
    mito_forms <- c(
        "M", "MT", "Mt", "mt", "m",
        "chrM", "chrMT", "chrMt", "chrmt", "chrm",
        "CHRM", "CHRMT"
    )

    # Fast path for fragmented assemblies (Phylo447 et al.): if there are
    # many contigs and none start with "chr" and none are a known mito form,
    # the prefixed-aliases pass would generate millions of "chrXXX" entries
    # that no user will look up. Skip all the per-row vector work in that
    # case and return the identity map.
    if (n > 1000L && !any_chr_prefix && !any(chroms %in% mito_forms)) {
        basic_names <- chroms
        basic_targets <- chroms
    } else {
        unprefixed <- ifelse(has_chr_prefix, substring(chroms, 4), chroms)
        prefixed <- ifelse(has_chr_prefix, chroms, paste0("chr", chroms))
        upper_unpref <- toupper(unprefixed)
        upper_chr <- toupper(chroms)
        is_mito <- upper_unpref %in% c("M", "MT") | upper_chr %in% c("CHRM", "CHRMT")

        # Candidate chr-toggle aliases tagged with source-chrom index, so we can
        # reproduce the original loop's "first-seen wins" semantics via
        # order + !duplicated.
        diff_un <- nzchar(unprefixed) & unprefixed != chroms
        diff_pf <- nzchar(prefixed) & prefixed != chroms
        cand_names <- c(unprefixed[diff_un], prefixed[diff_pf])
        cand_targets <- c(chroms[diff_un], chroms[diff_pf])
        cand_pri <- c(which(diff_un), which(diff_pf))

        # Canonical names always win: drop aliases that collide with a canonical.
        not_canon <- !(cand_names %in% chroms)
        cand_names <- cand_names[not_canon]
        cand_targets <- cand_targets[not_canon]
        cand_pri <- cand_pri[not_canon]

        # First-seen wins: order by source-chrom index, then keep first occurrence.
        o <- order(cand_pri)
        cand_names <- cand_names[o]
        cand_targets <- cand_targets[o]
        keep <- !duplicated(cand_names)
        cand_names <- cand_names[keep]
        cand_targets <- cand_targets[keep]

        basic_names <- c(chroms, cand_names)
        basic_targets <- c(chroms, cand_targets)

        # Mitochondrial: M, MT, chrM all point to the first mito-like canonical.
        # Add only if not already present in basic.
        if (any(is_mito)) {
            mt_target <- chroms[which(is_mito)[1]]
            for (mt in c("M", "MT", "chrM")) {
                if (!(mt %in% basic_names)) {
                    basic_names <- c(basic_names, mt)
                    basic_targets <- c(basic_targets, mt_target)
                }
            }
        }
    }

    n_basic <- length(basic_names)

    # No TSV -> short-circuit before read.table (which would otherwise produce
    # a confusing relative-path read on NULL/empty groot).
    no_tsv <- is.null(groot) || length(groot) != 1L || !nzchar(groot) ||
        !file.exists(file.path(groot, "chrom_aliases.tsv"))
    if (no_tsv) {
        result <- stats::setNames(basic_targets, basic_names)
        attr(result, "n_basic") <- n_basic
        return(result)
    }

    # Optional pass: load <groot>/chrom_aliases.tsv and add aliases pointing at
    # canonical chrom names. Two on-disk shapes are handled:
    #   - Wide (NCBI builds): canonical, refseqAccession, genbankAccession,
    #     sequenceName, chrName, role, length.
    #   - Long (ucsc-hub builds): canonical, alias, source -- one row per
    #     (canonical, alias) pair.
    # The whole pass is vectorized: a per-row add_alias closure with <<- env
    # and vector grows took ~260 s on a 7.2M-row TSV (Phylo447 / Crocidura).
    tsv_path <- file.path(groot, "chrom_aliases.tsv")
    # data.table::fread (Suggests) is ~20x faster than utils::read.table on
    # the multi-million-row TSVs produced by Phylo447-scale builds. Fall back
    # to read.table when data.table is not installed.
    tsv <- tryCatch(
        if (requireNamespace("data.table", quietly = TRUE)) {
            data.table::fread(tsv_path,
                sep = "\t", header = TRUE,
                colClasses = "character",
                na.strings = character(0),
                data.table = FALSE,
                showProgress = FALSE
            )
        } else {
            utils::read.table(tsv_path,
                sep = "\t", header = TRUE,
                quote = "", comment.char = "",
                stringsAsFactors = FALSE,
                colClasses = "character",
                na.strings = character(0)
            )
        },
        error = function(e) NULL
    )

    extra_names <- character(0)
    extra_targets <- character(0)

    if (!is.null(tsv) && nrow(tsv) && "canonical" %in% names(tsv)) {
        # Defensive: ignore TSV rows whose canonical is no longer among `chroms`
        # (e.g. stale alias file referring to renamed contigs).
        keep_canon <- tsv$canonical %in% chroms
        tsv <- tsv[keep_canon, , drop = FALSE]

        if (nrow(tsv)) {
            if (all(c("alias", "source") %in% names(tsv))) {
                # Long format: each row is one (alias -> canonical) mapping.
                extra_names <- tsv$alias
                extra_targets <- tsv$canonical
            } else {
                # Wide format: stack alias-bearing columns in priority order so
                # earlier columns win first-seen-wins below.
                alias_cols <- intersect(
                    c("refseqAccession", "genbankAccession", "sequenceName", "chrName"),
                    names(tsv)
                )
                for (col in alias_cols) {
                    extra_names <- c(extra_names, tsv[[col]])
                    extra_targets <- c(extra_targets, tsv$canonical)
                }
            }
        }
    }

    if (length(extra_names)) {
        # Drop empty / NA aliases.
        valid <- !is.na(extra_names) & nzchar(extra_names)
        extra_names <- extra_names[valid]
        extra_targets <- extra_targets[valid]

        # Basic entries always win: drop TSV aliases that collide with basic.
        not_basic <- !(extra_names %in% basic_names)
        extra_names <- extra_names[not_basic]
        extra_targets <- extra_targets[not_basic]

        # First-seen wins within the TSV pass (matches the original loop's
        # `seen` env semantics: earlier row / earlier column wins on collisions).
        keep <- !duplicated(extra_names)
        extra_names <- extra_names[keep]
        extra_targets <- extra_targets[keep]
    }

    # n_basic is the length of the "basic" prefix; .store_chrom_aliases uses
    # this to carve out the C++-facing CHROM_ALIAS without re-running.
    result <- stats::setNames(
        c(basic_targets, extra_targets),
        c(basic_names, extra_names)
    )
    attr(result, "n_basic") <- n_basic
    result
}

.store_chrom_aliases <- function(chroms, groot = NULL) {
    alias_map <- .compute_chrom_aliases(chroms, groot = groot)
    n_basic <- attr(alias_map, "n_basic") %||% length(alias_map)
    if (is.null(n_basic)) n_basic <- length(alias_map)

    # CHROM_ALIAS is what the C++ IntervUtils constructor reads on every
    # .gcall(). Iterating it costs ~2 hash ops per entry, so we only put the
    # basic toggles (chr-prefix + MT) here. TSV-derived extras stay in the
    # R-only env mirror; the C++ side reads them from chrom_aliases.tsv when it
    # first meets a name it does not know.
    if (n_basic > 0L && n_basic <= length(alias_map)) {
        cpp_map <- alias_map[seq_len(n_basic)]
    } else {
        cpp_map <- alias_map
    }
    attr(cpp_map, "n_basic") <- NULL
    assign("CHROM_ALIAS", cpp_map, envir = .misha)
    # The env mirror always carries the full set so .gchroms can resolve
    # accession / GenBank / sequenceName aliases at query time.
    .refresh_chrom_alias_env(full_alias_map = alias_map)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Helper function for lazy 2D genome generation
.generate_2d_on_demand <- function(intervals, mode = "full") {
    # Preserve the factor levels from the input intervals (includes aliases)
    chrom_levels <- levels(intervals$chrom)

    if (mode == "diagonal") {
        # Only intra-chromosomal pairs (chrom1 == chrom2)
        intervals2d <- cbind(intervals, intervals)
        names(intervals2d) <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2")
    } else if (mode == "full") {
        # Full cartesian product of all chromosome pairs
        cartesian <- expand.grid(seq_len(nrow(intervals)), seq_len(nrow(intervals)))
        intervals2d <- cbind(intervals[cartesian[, 2], ], intervals[cartesian[, 1], ])
        names(intervals2d) <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2")
    } else {
        stop("Unknown 2D generation mode: ", mode, ". Must be 'diagonal' or 'full'")
    }

    # Ensure chrom1 and chrom2 have the same factor levels as intervals$chrom (including aliases)
    intervals2d$chrom1 <- factor(intervals2d$chrom1, levels = chrom_levels)
    intervals2d$chrom2 <- factor(intervals2d$chrom2, levels = chrom_levels)

    rownames(intervals2d) <- seq_len(nrow(intervals2d))
    intervals2d
}

# The whole-genome 2D intervals built in options(gmulticontig.2d.mode), NULL when the option is not
# set. Called from C++ (IntervUtils::build_deferred_2d_scope) when a 2D computation runs over the
# whole-genome scope of a genome above gmulticontig.2d.threshold contigs, whose 2D part is a
# placeholder: only a 2D computation builds it.
.gintervals.2d.whole_genome <- function() {
    mode <- getOption("gmulticontig.2d.mode")
    if (is.null(mode)) {
        return(NULL)
    }
    .gintervals.2d.build(mode)
}

# The whole-genome 2D intervals built in `mode` and kept in this session (.gintervals.2d.build), or
# NULL.
.gintervals.2d.kept <- function(mode) {
    kept <- get0("ALLGENOME_2D_BUILT", envir = .misha, inherits = FALSE)
    if (is.character(mode) && length(mode) == 1 && mode %in% names(kept)) kept[[mode]] else NULL
}

# The whole-genome 2D intervals of a genome above gmulticontig.2d.threshold contigs, in `mode`. With
# options(gmulticontig.2d.cache) they are kept in .misha$ALLGENOME_2D_BUILT under their mode and reused
# in that mode only. .misha$ALLGENOME[[2]] stays the placeholder (it is what C++ and .gscope_expand_2d
# test for), so every use of the whole-genome 2D scope comes here and gets the current mode's pairs.
.gintervals.2d.build <- function(mode) {
    intervals2d <- .gintervals.2d.kept(mode)
    if (!is.null(intervals2d)) {
        return(intervals2d)
    }
    intervals2d <- .generate_2d_on_demand(get("ALLGENOME", envir = .misha)[[1]], mode)
    if (getOption("gmulticontig.2d.cache", FALSE)) {
        kept <- get0("ALLGENOME_2D_BUILT", envir = .misha, inherits = FALSE)
        if (is.null(kept)) {
            kept <- list()
        }
        kept[[mode]] <- intervals2d
        assign("ALLGENOME_2D_BUILT", kept, envir = .misha)
    }
    intervals2d
}

# Helper function to create deferred 2D placeholder
.create_deferred_2d <- function(n_contigs) {
    intervals2d <- list() # Use empty list instead of NULL so we can set attributes
    attr(intervals2d, "deferred") <- TRUE
    attr(intervals2d, "n_contigs") <- n_contigs
    intervals2d
}

# Helper function to check if 2D is deferred
.is_2d_deferred <- function(intervals2d) {
    is.null(intervals2d) || !is.null(attr(intervals2d, "deferred"))
}
