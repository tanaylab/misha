# The attributes of many tracks, which are read a batch at a time on several threads

local_many_tracks_db <- function(n, env = parent.frame()) {
    local_db_state(env)
    db <- withr::local_tempdir(.local_envir = env)
    create_test_db(db)
    gdb.init(db)
    for (i in seq_len(n)) {
        track <- sprintf("t%03d", i)
        gtrack.create_sparse(track, "", gintervals("chr1", 0, 10), i)
        if (i %% 3 != 0) gtrack.attr.set(track, "number", as.character(i))
        if (i %% 7 == 0) gtrack.attr.set(track, sprintf("own%d", i), "x")
    }
    db
}

test_that("the attributes of many tracks are those of each track", {
    # more tracks than one batch holds
    local_many_tracks_db(300)
    tracks <- gtrack.ls()
    expect_length(tracks, 300)

    all <- gtrack.attr.export()
    expect_identical(rownames(all), tracks)
    expect_identical(all$number, ifelse(seq_len(300) %% 3 != 0, as.character(seq_len(300)), ""))
    expect_identical(all$own7, ifelse(seq_len(300) == 7, "x", ""))
    for (i in c(1, 3, 7, 21, 256, 257, 300)) {
        one <- gtrack.attr.export(tracks[i])
        expect_identical(unlist(one[1, ]), unlist(all[i, colnames(one)]))
    }

    # in the order asked for, and only the attributes asked for
    some <- gtrack.attr.export(rev(tracks), c("number", "created.by"))
    expect_identical(rownames(some), rev(tracks))
    expect_identical(colnames(some), c("number", "created.by"))
    expect_identical(some$number, rev(all$number))
    expect_identical(gtrack.ls(number = "^29[0-9]$"), tracks[c(290, 292, 293, 295, 296, 298, 299)])
})

test_that("an attributes file that cannot be parsed is an error that names the first such file", {
    db <- local_many_tracks_db(40)
    for (i in c(31, 12, 25)) {
        # a name with no value
        writeBin(as.raw(c(0x61, 0x00)), file.path(db, "tracks", sprintf("t%03d.track", i), ".attributes"))
    }
    expect_error(gtrack.attr.export(), "Invalid format of attributes file .*t012\\.track")
    expect_error(gtrack.attr.export(rev(gtrack.ls())), "Invalid format of attributes file .*t031\\.track")
})
