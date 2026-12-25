# The scan of a tracks directory (gfind_tracks_n_intervals), which lists the directories of each depth on threads

test_that("the scan finds tracks and interval sets at every depth, through links, and passes over the rest", {
    skip_on_os("windows")
    root <- file.path(withr::local_tempdir(), "tracks")
    dir.create(root)
    mk <- function(...) dir.create(file.path(root, ...), recursive = TRUE)
    touch <- function(...) file.create(file.path(root, ...))

    mk("top.track")
    touch("set.interv")
    mk("bigset.interv")
    touch("file.track") # a file named as a track is listed as one
    mk("a.b.track") # a dot in the name of a track
    touch("a.b.interv")
    mk("with.dot", "hidden.track") # a directory with a dot is not looked into
    mk("top.track", "inside.track") # nor is a track
    touch("plainfile")
    expected_tracks <- c("top", "file")
    expected_intervs <- c("set", "bigset")
    # more directories at a depth than threads, three levels deep
    for (i in 1:40) {
        mk(sprintf("d%d", i), sprintf("t%d.track", i))
        touch(sprintf("d%d", i), sprintf("s%d.interv", i))
        mk(sprintf("d%d", i), "sub", "deep", "x.track")
        expected_tracks <- c(expected_tracks, sprintf("d%d.t%d", i, i), sprintf("d%d.sub.deep.x", i))
        expected_intervs <- c(expected_intervs, sprintf("d%d.s%d", i, i))
    }
    # links: to a directory outside, back to a directory above (not followed again), to nothing
    outside <- withr::local_tempdir()
    dir.create(file.path(outside, "lt.track"))
    dir.create(file.path(outside, "more", "m.track"), recursive = TRUE)
    skip_if_not(file.symlink(outside, file.path(root, "linked")))
    file.symlink(root, file.path(root, "d1", "back"))
    file.symlink(file.path(root, "nowhere"), file.path(root, "dangling"))
    file.symlink(file.path(root, "nowhere"), file.path(root, "gone.track"))
    file.symlink(file.path(root, "top.track"), file.path(root, "d2", "lnk.track"))
    expected_tracks <- c(expected_tracks, "linked.lt", "linked.more.m", "gone", "d2.lnk")

    res <- .gcall("gfind_tracks_n_intervals", root, .misha_env())
    expect_setequal(res[[1]], expected_tracks)
    expect_equal(anyDuplicated(res[[1]]), 0)
    expect_setequal(res[[2]], expected_intervs)
    expect_equal(anyDuplicated(res[[2]]), 0)

    # nothing under a directory that is not there, or under a file
    expect_identical(.gcall("gfind_tracks_n_intervals", file.path(root, "nowhere"), .misha_env()), list(character(0), character(0)))
    expect_identical(.gcall("gfind_tracks_n_intervals", file.path(root, "plainfile"), .misha_env()), list(character(0), character(0)))
})
