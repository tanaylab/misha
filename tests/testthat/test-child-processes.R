load_test_db()

# misha collects only the child processes it started. It used to wait with waitpid(-1) at the
# end of every call, which also reaped any other finished child of the R process, and that
# child's owner then lost its exit status. A pipe() connection is such a child: close()
# returns its exit status.

# The status close() gives for a child that ended while `f` ran.
pipe_status_after <- function(f) {
    con <- pipe("exit 3", "r")
    readLines(con) # returns once the child closed its output, i.e. as it ends
    Sys.sleep(0.2)
    f()
    close(con)
}

test_that("a misha call leaves the exit status of other child processes to their owner", {
    expected <- pipe_status_after(function() NULL)
    expect_gt(expected, 0)

    expect_equal(pipe_status_after(function() gextract("test.fixedbin", gintervals(1, 0, 1000))), expected)
    # gmax.processes pinned: by default it is 1 on a host of 2 cores, which does not fork
    withr::with_options(list(gmultitasking = TRUE, gmax.processes = 4), {
        expect_equal(pipe_status_after(function() gsummary("test.fixedbin")), expected)
    })
})

# A child that ended without finishing its call (killed, or by a call that R code of its scan made)
# is an error of the call, never a result without its part.
.kid_options <- list(gmultitasking = TRUE, gmax.processes = 4, gmin.scope4process = 1000)

# Runs f(slow), slow() being a function for a track expression that notes the children that evaluate
# it, and signals the second of them
.with_child_killed <- function(f, signal) {
    dir <- tempfile("pids")
    dir.create(dir)
    withr::defer(unlink(dir, recursive = TRUE))
    main <- Sys.getpid()
    slow <- function(x) {
        if (Sys.getpid() != main) {
            file.create(file.path(dir, Sys.getpid()))
            Sys.sleep(0.05)
        }
        x
    }
    killer <- parallel::mcparallel({
        for (i in 1:600) {
            pids <- as.integer(list.files(dir))
            if (length(pids) > 1) {
                tools::pskill(sort(pids)[2], signal)
                break
            }
            Sys.sleep(0.01)
        }
        length(pids)
    })
    res <- tryCatch(f(slow), error = conditionMessage)
    expect_gt(parallel::mccollect(killer)[[1]], 1)
    res
}

test_that("a child that is killed is an error, whatever the signal", {
    skip_on_os("windows")
    withr::local_options(.kid_options)
    withr::defer(rm("slow", envir = globalenv()))
    calls <- list(
        gsummary = function() gsummary("slow(test.fixedbin)"),
        gscreen = function() gscreen("slow(test.fixedbin) > 0.2"),
        gdist = function() gdist("slow(test.fixedbin)", seq(0, 1, 0.1)),
        gquantiles = function() gquantiles("slow(test.fixedbin)", c(0.5, 0.9)),
        gextract = function() gextract("slow(test.fixedbin)", .misha$ALLGENOME, iterator = 1000)
    )
    for (signal in c(tools::SIGTERM, tools::SIGKILL)) {
        for (name in names(calls)) {
            res <- .with_child_killed(function(slow) {
                assign("slow", slow, envir = globalenv())
                calls[[name]]()
            }, signal)
            expect_true(is.character(res), info = paste(name, signal))
            expect_match(res[1], sprintf("Child process .* ended unexpectedly \\(signal %d\\)", signal), info = name)
        }
    }
})

test_that("a call that finds no rows does not end the child whose R code made it", {
    sp <- gextract("test.sparse", gintervals(1))
    k <- which(sp$start[-1] > sp$end[-nrow(sp)])[1]
    empty <- gintervals(1, sp$end[k], sp$start[k + 1])
    nested <- function() glookup(1:2, "test.sparse", c(0, 0.5, 1), intervals = empty, iterator = "test.sparse")
    expect_null(nested())
    serial <- list(gmultitasking = FALSE)

    assign("with_nested", function(x) {
        nested()
        x
    }, envir = globalenv())
    withr::defer(rm("with_nested", envir = globalenv()))
    f <- function() gsummary("with_nested(test.fixedbin)", iterator = 1000)
    expect_equal(withr::with_options(.kid_options, f()), withr::with_options(serial, f()))

    iv <- giterator.intervals(intervals = gintervals(c(1, 2), 0, 500000), iterator = 1000)[, 1:3]
    g <- function() {
        gintervals.mapply(function(x) {
            if (.misha$GAPPLY.INTERVID == 3) nested()
            .misha$GAPPLY.INTERVID
        }, "test.fixedbin", iv)
    }
    res <- withr::with_options(.kid_options, g())
    expect_length(res$value, nrow(iv))
    expect_equal(res, withr::with_options(serial, g()))
})
