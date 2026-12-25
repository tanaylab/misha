# Track and intervals set management functions

# Helper function to apply collision resolution for resources (tracks or intervals).
# Returns a list with updated dataset_map, visible count, and shadowed count.
# Vectorized implementation for better performance with large datasets.
.gdb.apply_collisions <- function(items, dataset_map, groot, new_path) {
    if (length(items) == 0) {
        return(list(map = dataset_map, visible = 0L, shadowed = 0L))
    }

    existing_names <- names(dataset_map)

    # Vectorized collision detection
    is_existing <- items %in% existing_names

    # Items that don't exist - all become visible
    new_items <- items[!is_existing]

    # Items that exist - check if from working db
    existing_items <- items[is_existing]
    if (length(existing_items) > 0) {
        existing_dbs <- dataset_map[existing_items]
        is_from_groot <- existing_dbs == groot

        # Working db wins - these are shadowed
        shadowed <- sum(is_from_groot)

        # Dataset collisions - new dataset wins, these become visible
        overridable_items <- existing_items[!is_from_groot]
        visible_from_override <- length(overridable_items)

        # Update map for overridable items
        if (length(overridable_items) > 0) {
            dataset_map[overridable_items] <- new_path
        }
    } else {
        shadowed <- 0L
        visible_from_override <- 0L
    }

    # Add new items to map
    if (length(new_items) > 0) {
        new_entries <- setNames(rep(new_path, length(new_items)), new_items)
        dataset_map <- c(dataset_map, new_entries)
    }

    visible <- length(new_items) + visible_from_override

    list(map = dataset_map, visible = visible, shadowed = shadowed)
}

# Helper function to find all databases containing a resource.
# Returns character vector of database paths, or NA_character_ if not found.
.gdb.find_resource_dbs <- function(name, extension, all_dbs) {
    rel_path <- paste0(gsub("\\.", "/", name), extension)
    # in a subdirectory (gdir.cd()), a name is the one under GWD, in the database holding it
    gwd_db <- .gdb.gwd_db()
    if (!is.null(gwd_db)) {
        all_dbs <- intersect(all_dbs, gwd_db)
    }
    resource_paths <- file.path(vapply(all_dbs, .gdb.names_dir, ""), rel_path)
    dbs <- all_dbs[file.exists(resource_paths)]
    if (length(dbs) == 0) NA_character_ else dbs
}

# Helper to validate resources exist in dataset map
.gdb.validate_resources <- function(names, available_names, resource_type) {
    if (is.null(names) || length(names) == 0) {
        return(invisible(TRUE))
    }
    missing <- setdiff(names, available_names)
    if (length(missing) > 0) {
        stop(sprintf(
            "%s does not exist: %s", resource_type,
            paste0("'", missing, "'", collapse = ", ")
        ), call. = FALSE)
    }
    invisible(TRUE)
}

# Shared implementation for gtrack.dbs() and gintervals.dbs()
# Handles single/multiple names, vector/dataframe output
.gdb.resource_dbs_impl <- function(namestr, extension, col_name, dataframe, recurse_fn) {
    if (length(namestr) == 0) {
        if (dataframe) {
            df <- data.frame(character(0), character(0), stringsAsFactors = FALSE)
            names(df) <- c(col_name, "db")
            return(df)
        }
        return(character(0))
    }

    if (length(namestr) > 1) {
        if (!dataframe) {
            return(unlist(lapply(namestr, recurse_fn, dataframe = FALSE), use.names = TRUE))
        }
        res <- lapply(namestr, function(n) recurse_fn(n, dataframe = TRUE))
        return(do.call(rbind, res))
    }

    # Single name - find all databases containing this resource
    groot <- get("GROOT", envir = .misha)
    gdatasets <- get("GDATASETS", envir = .misha)
    if (is.null(gdatasets)) gdatasets <- character(0)
    all_dbs <- c(groot, gdatasets)

    dbs <- .gdb.find_resource_dbs(namestr, extension, all_dbs)

    if (!dataframe) {
        names(dbs) <- rep(namestr, length(dbs))
        return(dbs)
    }

    df <- data.frame(rep(namestr, length(dbs)), dbs, stringsAsFactors = FALSE)
    names(df) <- c(col_name, "db")
    df
}

.gpath_is_within <- function(path, root) {
    if (is.null(path) || is.null(root)) {
        return(FALSE)
    }

    path <- normalizePath(path, mustWork = FALSE)
    root <- normalizePath(root, mustWork = FALSE)

    if (path == root) {
        return(TRUE)
    }

    startsWith(path, paste0(root, .Platform$file.sep))
}

.gdb.resolve_db_for_path <- function(path) {
    groot <- get("GROOT", envir = .misha)
    gdatasets <- get("GDATASETS", envir = .misha)
    if (is.null(gdatasets)) gdatasets <- character(0)
    groots <- c(groot, gdatasets)

    if (length(groots) == 0 || is.null(groot)) {
        return(NULL)
    }

    root_tracks_dirs <- file.path(groots, "tracks")
    idx <- which(vapply(root_tracks_dirs, function(root) .gpath_is_within(path, root), logical(1)))[1]
    if (!is.na(idx)) {
        groots[idx]
    } else {
        NULL
    }
}

# The loaded database a path is in: the one whose tracks/ holds it, the most specific one when
# several do (comparing the directories with links resolved), or NA when none does or when a database
# root (a directory with chrom_sizes.txt and tracks/, loaded or not) lies between the path and that
# tracks/
.gdb.path_db <- function(path) {
    groots <- c(get("GROOT", envir = .misha), get("GDATASETS", envir = .misha))
    tracks_dirs <- normalizePath(file.path(groots, "tracks"), mustWork = FALSE)
    # links are followed in the part of the path that exists (a new track's directory does not yet)
    rest <- character(0)
    while (!file.exists(path) && dirname(path) != path) {
        rest <- c(basename(path), rest)
        path <- dirname(path)
    }
    path <- do.call(file.path, as.list(c(normalizePath(path, mustWork = FALSE), rest)))
    within <- path == tracks_dirs | startsWith(path, paste0(tracks_dirs, "/"))
    if (!any(within)) {
        return(NA_character_)
    }
    best <- which(within)[which.max(nchar(tracks_dirs[within]))]
    while (nchar(path) > nchar(tracks_dirs[best])) {
        if (file.exists(file.path(path, "chrom_sizes.txt")) && dir.exists(file.path(path, "tracks"))) {
            return(NA_character_)
        }
        path <- dirname(path)
    }
    groots[best]
}

# Whether the session's chromosome ids are those of loaded database `db`: the working database's
# are, and a dataset's only when its order can be read now and is the same (as gdataset.load()
# compares them); NA or an unreadable order is not
.gdb.same_order <- function(db) {
    if (is.na(db)) {
        return(FALSE)
    }
    if (identical(db, get("GROOT", envir = .misha))) {
        return(TRUE)
    }
    chroms <- tryCatch(suppressWarnings(.gdb.chrom_names_at(db, from_disk = TRUE)), error = function(e) NULL)
    !is.null(chroms) && identical(sub("^chr", "", chroms), sub("^chr", "", as.character(get("ALLGENOME", envir = .misha)[[1]]$chrom)))
}

# The database GWD is in, when GWD is a subdirectory (gdir.cd()) and not the tracks/ of the working
# database or of a loaded dataset: the session then lists only the names under GWD (gdb.reload), in
# this database (.gdb.path_db(), NA: in none). NULL otherwise, where names are relative to each
# database's tracks/.
.gdb.gwd_db <- function() {
    gwd <- get("GWD", envir = .misha)
    if (gwd %in% file.path(c(get("GROOT", envir = .misha), get("GDATASETS", envir = .misha)), "tracks")) {
        return(NULL)
    }
    .gdb.path_db(gwd)
}

# The directory the names of database `db` are relative to: GWD for NULL and for .gdb.gwd_db(), its
# tracks/ otherwise
.gdb.names_dir <- function(db) {
    if (is.null(db) || identical(db, .gdb.gwd_db())) get("GWD", envir = .misha) else file.path(db, "tracks")
}

.gdb.resolve_track_db <- function(track) {
    .gdb.resolve_resource_db(track, ".track")
}

# The database a track (extension ".track") or an interval set (".interv") of this name is read
# from, by what is on disk: the working database, else the dataset loaded last that has it (the
# precedence of gdb.reload()); NULL if none
.gdb.resolve_resource_db <- function(name, extension) {
    groot <- get("GROOT", envir = .misha)
    gdatasets <- get("GDATASETS", envir = .misha)
    if (is.null(gdatasets)) gdatasets <- character(0)
    groots <- c(groot, gdatasets)

    if (length(groots) == 0 || is.null(groot)) {
        return(NULL)
    }

    dbs <- .gdb.find_resource_dbs(name, extension, groots)
    if (is.na(dbs[1])) {
        return(NULL)
    }
    if (groot %in% dbs) groot else dbs[length(dbs)]
}

# An error message that names tracks (names: names, or track expressions that may use them), ended with
# the advice to call gdb.reload() when some of them are tracks on disk that the session does not list:
# created by another session, or copied in by hand, after gsetroot() or the last gdb.reload(). Looks only
# (a dir.exists() per database and name) and lists nothing. C++ errors call it too (rdb::with_unlisted_hint).
.with_unlisted_hint <- function(msg, names) {
    dirs <- tryCatch(.gdb.unlisted_track_dirs(names), error = function(e) character(0))
    if (!length(dirs)) {
        return(msg)
    }
    msg <- sub("\\s+$", "", msg)
    one <- length(dirs) == 1
    # error messages are cut at 1000 characters: the hint stays whole, and the message before it is shortened
    if (length(dirs) > 3) {
        dirs <- c(dirs[1:3], sprintf("%d more", length(dirs) - 3))
    }
    hint <- paste0(
        if (one) dirs else paste(paste(head(dirs, -1), collapse = ", "), "and", tail(dirs, 1)),
        if (one) " is" else " are", " on disk but not in the track list this session read: call gdb.reload() to list ",
        if (one) "it." else "them."
    )
    room <- 950 - nchar(hint)
    if (room >= 20 && nchar(msg) > room) {
        msg <- paste0(substr(msg, 1, room - 3), "...")
    }
    paste0(msg, if (endsWith(msg, ".")) " " else ". ", hint)
}

# The directories of the tracks named in x (names or track expressions) that gdb.reload() would list and
# the session does not
.gdb.unlisted_track_dirs <- function(x) {
    # a name does not start within a number ("1e5") or a longer name, nor has it empty parts ("a..b")
    names <- unlist(regmatches(x, gregexpr("(?<![A-Za-z0-9_.])[A-Za-z_][A-Za-z0-9_.]*", x, perl = TRUE)))
    names <- setdiff(names[!grepl("..", names, fixed = TRUE) & !endsWith(names, ".")], get("GTRACKS", envir = .misha))
    roots <- if (is.null(.gdb.gwd_db())) {
        file.path(c(get("GROOT", envir = .misha), rev(get("GDATASETS", envir = .misha))), "tracks")
    } else {
        get("GWD", envir = .misha)
    }
    dirs <- lapply(names, function(name) {
        paths <- file.path(roots, paste0(gsub(".", "/", name, fixed = TRUE), ".track"))
        head(paths[dir.exists(paths)], 1)
    })
    as.character(unlist(dirs))
}

.gdb.ensure_dataset_maps <- function() {
    .gcheckroot()

    groot <- get("GROOT", envir = .misha)
    tracks <- get("GTRACKS", envir = .misha)
    intervals <- get("GINTERVS", envir = .misha)

    track_db <- get("GTRACK_DATASET", envir = .misha)
    intervals_db <- get("GINTERVALS_DATASET", envir = .misha)

    if (is.null(track_db)) {
        track_db <- character(0)
        if (length(tracks)) {
            track_db[tracks] <- groot
        }
        assign("GTRACK_DATASET", track_db, envir = .misha)
    }

    if (is.null(intervals_db)) {
        intervals_db <- character(0)
        if (length(intervals)) {
            intervals_db[intervals] <- groot
        }
        assign("GINTERVALS_DATASET", intervals_db, envir = .misha)
    }

    invisible(TRUE)
}

# The precedence of a database for a name that more than one loaded database holds, as in
# gdb.reload() and gdataset.load(): the working database wins, then the dataset loaded last.
.gdb.db_precedence <- function(db) {
    if (identical(db, get("GROOT", envir = .misha))) {
        return(Inf)
    }
    match(db, get("GDATASETS", envir = .misha), nomatch = 0L)
}

.gdb.add_track <- function(track, db = NULL) {
    .gcheckroot()

    # In a subdirectory (gdir.cd()) the session lists the names under GWD only: a track at the top of
    # another database's tracks/ is listed once GWD is back there (gdir.cd() rescans)
    gwd_db <- .gdb.gwd_db()
    if (!is.null(db) && !is.null(gwd_db) && !identical(db, gwd_db)) {
        .gdb.cache_mark_dirty(db)
        return(invisible())
    }

    # Get the track directory, using db if specified
    trackdir <- .track_dir(track, db)

    if (file.exists(trackdir)) {
        # (the name may be listed already: a track of a dataset that this one now shadows)
        tracks <- get("GTRACKS", envir = .misha)
        tracks <- .gdb.sorted_insert(tracks, track) %||% sort(unique(c(tracks, track)))

        res <- intersect(tracks, get("GINTERVS", envir = .misha))
        if (length(res) > 0) {
            stop("The following tracks exist also as intervals: ", paste(res, collapse = " "))
        }

        if (.ggetOption(".gautocompletion", FALSE)) {
            if (exists(track, envir = .misha)) {
                stop(sprintf("Variable \"%s\" shadows the name of identically named track.\nPlease remove this variable from the environment or switch off autocompletion mode.", track), call. = FALSE)
            }

            if (.ggetOption(".ginteractive", FALSE)) { # set track to NULL otherwise evaluation of track expression pmin(track, 2) will produce a string "2"
                assign(track, NULL, envir = .misha)
            } else {
                assign(track, track, envir = .misha)
            }
        }

        assign("GTRACKS", tracks, envir = .misha)

        if (is.null(db)) {
            # in a subdirectory (gdir.cd()), the names under GWD are the database's holding it
            db <- if (!is.null(gwd_db) && !is.na(gwd_db)) gwd_db else .gdb.resolve_db_for_path(trackdir)
            if (is.null(db)) {
                db <- get("GROOT", envir = .misha)
            }
        }

        # Seed the map from the current track list before touching it. Starting
        # from character(0) when the map has never been built (it is only built
        # lazily by the dataset API) drops every pre-existing track, so a single
        # gtrack.create() would leave gtrack.dataset() returning NA for all the
        # tracks that were already there.
        .gdb.ensure_dataset_maps()
        track_db <- get("GTRACK_DATASET", envir = .misha)
        if (is.null(track_db)) {
            track_db <- character(0)
        }
        # A name that another loaded database holds too stays where gdb.reload() would map it
        # (gtrack.copy(db = <a dataset>) of a name of the working database)
        if (!(track %in% names(track_db)) || .gdb.db_precedence(db) >= .gdb.db_precedence(track_db[[track]])) {
            track_db[[track]] <- db
            assign("GTRACK_DATASET", track_db, envir = .misha)
        }

        .gdb.cache_update_lists(db, track, "tracks", add = TRUE)
    }
}

# Clean up empty directories after track operations
.cleanup_empty_dirs <- function(dir) {
    db_root <- .gdb.resolve_db_for_path(dir)
    if (!is.null(db_root)) {
        tracks_dir <- file.path(db_root, "tracks")
    } else {
        tracks_dir <- get("GWD", envir = .misha)
    }

    # Walk up from dir, removing empty directories until we hit tracks_dir, and never GWD or the
    # tracks/ of another database kept below it
    current <- dir
    while (current != tracks_dir && nchar(current) > nchar(tracks_dir)) {
        if (current == get("GWD", envir = .misha) || (basename(current) == "tracks" && file.exists(file.path(dirname(current), "chrom_sizes.txt")))) {
            break
        }
        # (file.remove() fails on a directory that is not empty: another process may have just created
        # a track in it)
        if (dir.exists(current) && length(list.files(current, all.files = TRUE, no.. = TRUE)) == 0 &&
            suppressWarnings(file.remove(current))) {
            current <- dirname(current)
        } else {
            break
        }
    }
}

.rm_track_dir <- function(trackname) {
    dirname <- .track_dir(trackname)
    unlink(dirname, recursive = TRUE)
    if (dir.exists(dirname)) {
        message(sprintf("Failed to remove track directory %s", dirname))
        invisible(FALSE)
    }
    invisible(TRUE)
}

.gdb.rm_track <- function(track, trackdir = NULL, db = NULL) {
    .gcheckroot()

    if (is.null(trackdir)) {
        trackdir <- .track_dir(track)
    }
    if (is.null(db)) {
        db <- .gtrack_db_path(track)
        if (is.null(db)) {
            db <- .gdb.resolve_db_for_path(trackdir)
        }
        if (is.null(db)) {
            db <- get("GROOT", envir = .misha)
        }
    }

    if (!file.exists(trackdir)) {
        if (.ggetOption(".gautocompletion", FALSE)) {
            if (exists(track, envir = .misha)) {
                remove(list = track, envir = .misha)
            }
        }

        new_db <- .gdb.resolve_track_db(track)

        tracks <- get("GTRACKS", envir = .misha)
        track_db <- get("GTRACK_DATASET", envir = .misha)

        if (is.null(new_db)) {
            tracks <- tracks[tracks != track]
            if (!is.null(track_db) && track %in% names(track_db)) {
                track_db <- track_db[names(track_db) != track]
            }
        } else {
            if (!(track %in% tracks)) {
                tracks <- sort(c(tracks, track))
            }
            if (is.null(track_db)) {
                track_db <- character(0)
            }
            track_db[[track]] <- new_db
        }

        assign("GTRACKS", tracks, envir = .misha)
        assign("GTRACK_DATASET", track_db, envir = .misha)

        # (the database the name falls back to, new_db, lists it already)
        .gdb.cache_update_lists(db, track, "tracks", add = FALSE)
    }
}

.gdb.add_intervals.set <- function(intervals.set) {
    .gcheckroot()

    fname <- sprintf("%s.interv", paste(get("GWD", envir = .misha), gsub("\\.", "/", intervals.set), sep = "/"))
    if (file.exists(fname)) {
        tracks <- get("GTRACKS", envir = .misha)
        intervals <- sort(unique(c(get("GINTERVS", envir = .misha), intervals.set)))

        res <- intersect(tracks, intervals)
        if (length(res) > 0) {
            stop("The following tracks exist also as intervals: ", paste(res, collapse = " "))
        }

        if (.ggetOption(".gautocompletion", FALSE)) {
            if (exists(intervals.set, envir = .misha)) {
                stop(sprintf("Variable \"%s\" shadows the name of identically named intervals set.\nPlease remove this variable from the environment or switch off autocompletion mode.", intervals.set), call. = FALSE)
            }

            assign(intervals.set, intervals.set, envir = .misha)
        }

        assign("GINTERVS", intervals, envir = .misha)

        # in a subdirectory (gdir.cd()), the names under GWD are the database's holding it
        gwd_db <- .gdb.gwd_db()
        db <- if (!is.null(gwd_db) && !is.na(gwd_db)) gwd_db else .gdb.resolve_db_for_path(fname)
        if (is.null(db)) {
            db <- get("GROOT", envir = .misha)
        }

        # See .gdb.add_track(): seed the map so saving one intervals set does
        # not erase every other set from GINTERVALS_DATASET.
        .gdb.ensure_dataset_maps()
        intervals_db <- get("GINTERVALS_DATASET", envir = .misha)
        if (is.null(intervals_db)) {
            intervals_db <- character(0)
        }
        intervals_db[[intervals.set]] <- db
        assign("GINTERVALS_DATASET", intervals_db, envir = .misha)

        .gdb.cache_update_lists(db, intervals.set, "intervals", add = TRUE)
    }
}

.gdb.rm_intervals.set <- function(intervals.set, db = NULL) {
    .gcheckroot()

    fname <- sprintf("%s.interv", paste(get("GWD", envir = .misha), gsub("\\.", "/", intervals.set), sep = "/"))

    # If db was explicitly provided, use it; otherwise determine from existing info
    if (is.null(db)) {
        db <- .gintervals_db_path(intervals.set)
        if (is.null(db)) {
            db <- .gdb.resolve_db_for_path(fname)
            if (is.null(db)) {
                db <- get("GROOT", envir = .misha)
            }
        }
    }

    if (!file.exists(fname)) {
        if (.ggetOption(".gautocompletion", FALSE)) {
            if (exists(intervals.set, envir = .misha)) {
                remove(list = intervals.set, envir = .misha)
            }
        }

        # a copy it hid (in a loaded dataset) is the one read now, as for tracks (.gdb.rm_track)
        new_db <- .gdb.resolve_resource_db(intervals.set, ".interv")
        intervals <- get("GINTERVS", envir = .misha)
        intervals_db <- get("GINTERVALS_DATASET", envir = .misha)
        if (is.null(new_db)) {
            intervals <- intervals[intervals != intervals.set]
            if (!is.null(intervals_db) && intervals.set %in% names(intervals_db)) {
                intervals_db <- intervals_db[names(intervals_db) != intervals.set]
            }
        } else {
            if (!(intervals.set %in% intervals)) {
                intervals <- sort(c(intervals, intervals.set))
            }
            if (is.null(intervals_db)) {
                .gdb.ensure_dataset_maps()
                intervals_db <- get("GINTERVALS_DATASET", envir = .misha)
            }
            intervals_db[[intervals.set]] <- new_db
        }
        assign("GINTERVS", intervals, envir = .misha)
        assign("GINTERVALS_DATASET", intervals_db, envir = .misha)

        .gdb.cache_update_lists(db, intervals.set, "intervals", add = FALSE)
    }
}
