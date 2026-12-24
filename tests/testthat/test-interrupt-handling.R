load_test_db()

# Ctrl-C during a misha call, and what happens to the session afterwards.
#
# The mechanism these tests guard: RdbInitializer displaces R's SIGINT handler for the
# duration of a .Call, so a raw Rf_error inside that scope longjmps past the destructor
# that puts R's handler back - and the session's Ctrl-C is dead from then on, printing
# "CTL-C!" and doing nothing. Every test here therefore checks the session as well as
# the call.

# TRUE when R's own SIGINT handling is intact: a signal to ourselves raises an interrupt
# condition. If misha left its handler installed, the signal only sets misha's flag and
# Sys.sleep() runs to completion.
r_interrupt_works <- function() {
    tryCatch(
        {
            tools::pskill(Sys.getpid(), tools::SIGINT)
            Sys.sleep(1)
            FALSE
        },
        interrupt = function(i) TRUE
    )
}

test_that("an unusable gbuf.size is reported and leaves the session intact", {
    scope <- gintervals(1, 0, 100000)
    n <- nrow(gextract("test.fixedbin", scope))

    for (bad in list(2^32, 2^31, NA_real_, NA_integer_, Inf, 0, -5)) {
        withr::with_options(list(gbuf.size = bad), {
            expect_error(gextract("test.fixedbin", scope), "gbuf.size option must be a finite number")
        })
    }
    for (bad in list("abc", c(1000, 2000), TRUE)) {
        withr::with_options(list(gbuf.size = bad), {
            expect_error(gextract("test.fixedbin", scope), "gbuf.size option must be a single number")
        })
    }

    # The point of the fix: the rejected option used to reach R as a raw Rf_error from
    # VECTOR_ELT(NULL, ...), which never unwound misha's SIGINT handler.
    expect_equal(nrow(gextract("test.fixedbin", scope)), n)
    expect_true(r_interrupt_works())
})

test_that("gbuf.size accepts an integer and a real alike", {
    scope <- gintervals(1, 0, 100000)
    ref <- gextract("test.fixedbin", scope)
    for (good in list(1, 1L, 1000, 5000L, 1e5)) {
        withr::with_options(list(gbuf.size = good), {
            expect_equal(gextract("test.fixedbin", scope), ref)
        })
    }
})

test_that("an interrupt inside a track expression aborts the call, not the session", {
    # Deterministic: the expression signals us on its first evaluation, and the scanner's
    # next check_interrupt() throws. No timing involved.
    fired <- new.env(parent = emptyenv())
    fired$done <- FALSE
    e <- new.env(parent = globalenv())
    e$sigme <- function(x) {
        if (!fired$done) {
            fired$done <- TRUE
            tools::pskill(Sys.getpid(), tools::SIGINT)
        }
        x
    }
    # Single process on purpose: the expression has to run in this process for the signal
    # and the flag it sets to be ours.
    withr::with_options(list(gmultitasking = FALSE), {
        expect_error(
            eval(quote(gextract("sigme(test.fixedbin)", gintervals.all(), iterator = 10000)), e),
            "Command interrupted"
        )
    })
    expect_true(fired$done)

    expect_equal(nrow(gextract("test.fixedbin", gintervals(1, 0, 100000))), 2000)
    expect_true(r_interrupt_works())
})

test_that("a misha call inside a track expression does not lose the Ctrl-C of the outer call", {
    scope <- gintervals(1, 0, 1000)
    fired <- FALSE
    e <- new.env(parent = globalenv())
    e$sigme <- function(x) {
        if (!fired) {
            fired <<- TRUE
            tools::pskill(Sys.getpid(), tools::SIGINT)
            gextract("test.fixedbin", scope)
        }
        x
    }
    withr::with_options(list(gmultitasking = FALSE), {
        expect_error(
            eval(quote(gextract("sigme(test.fixedbin)", gintervals(1, 0, 1000), iterator = 100)), e),
            "Command interrupted"
        )
    })
    expect_true(r_interrupt_works())
})

test_that("a Ctrl-C after the last check of a call stops it all the same", {
    # nothing checks for an interrupt after the one evaluation of FUN
    steps <- character(0)
    res <- tryCatch(
        {
            gintervals.mapply(function(x) {
                steps <<- c(steps, "signal")
                tools::pskill(Sys.getpid(), tools::SIGINT)
                sum(x)
            }, "test.fixedbin", gintervals(1, 0, 1000), iterator = 100)
            "completed"
        },
        interrupt = function(i) "interrupted",
        error = function(e) conditionMessage(e)
    )
    expect_equal(steps, "signal")
    expect_equal(res, "Command interrupted!")
    # and only once
    expect_equal(tryCatch(
        {
            Sys.sleep(0.2)
            "nothing pending"
        },
        interrupt = function(i) "interrupted"
    ), "nothing pending")
    expect_true(r_interrupt_works())
})

test_that("a Ctrl-C during gdb.convert_to_indexed stops it", {
    for (threads in c(1, 2)) {
        tried <- withr::local_tempdir()
        convert <- function(track) {
            file.create(file.path(tried, track))
            if (track == "b") {
                stop("Failed to convert track b: Command interrupted!")
            }
        }
        expect_error(
            # mclapply() warns of the worker's error
            suppressWarnings(.gdb.convert_to_indexed.parallel_apply(c("a", "b", "c"), convert, threads)),
            "^Command interrupted!$"
        )
        if (threads == 1) {
            expect_setequal(list.files(tried), c("a", "b"))
        }
    }
})

test_that("the processes of a multitasked call end when the process that made the call is killed", {
    skip_on_cran()
    skip_if_not(file.exists("/proc/self/stat"), "needs Linux")
    dir <- withr::local_tempdir()
    withr::local_options(list(gmultitasking = TRUE, gmax.processes = 4, gmin.scope4process = 1))
    e <- new.env(parent = globalenv())
    e$in_kid <- function(x) {
        if (Sys.getpid() != e$worker) {
            file.create(file.path(dir, Sys.getpid()))
            Sys.sleep(60)
        }
        x
    }
    job <- parallel::mcparallel({
        e$worker <- Sys.getpid()
        eval(quote(gextract("in_kid(test.fixedbin)", gintervals.all(), iterator = 100)), e)
    })
    wait_for <- function(done) {
        for (i in 1:300) {
            if (done()) {
                return(TRUE)
            }
            Sys.sleep(0.1)
        }
        FALSE
    }
    # a process that ended but was not reaped (the init of a container may not reap) counts as ended
    running <- function(pids) {
        Filter(function(pid) {
            stat <- tryCatch(suppressWarnings(readLines(file.path("/proc", pid, "stat"))), error = function(e) "")
            nzchar(stat[1]) && !grepl("\\) Z ", stat[1])
        }, pids)
    }
    expect_true(wait_for(function() length(list.files(dir)) > 1))
    tools::pskill(job$pid, tools::SIGTERM)
    ended <- wait_for(function() length(running(list.files(dir))) == 0)
    lapply(as.integer(running(list.files(dir))), tools::pskill, tools::SIGKILL)
    suppressWarnings(parallel::mccollect(job))
    expect_true(ended)
})

test_that("Ctrl-C stops a running gseq.pwm scan", {
    skip_on_cran()
    # Timing-based, but only in one direction: the workload is far larger than the delay,
    # and if the machine still outran the signal the test skips rather than failing.
    delay <- 0.5
    n <- 40000
    seqs <- vapply(
        seq_len(n),
        function(i) paste(sample(c("A", "C", "G", "T"), 4000, TRUE), collapse = ""),
        character(1)
    )
    pssm <- matrix(rep(c(0.7, 0.1, 0.1, 0.1), 15), ncol = 4, byrow = TRUE)
    colnames(pssm) <- c("A", "C", "G", "T")

    sender <- sprintf(
        "sleep %g; kill -INT %d",
        delay, Sys.getpid()
    )
    t0 <- Sys.time()
    system2("/bin/sh", c("-c", shQuote(sender)), wait = FALSE)
    res <- withr::with_options(
        list(gmultitasking = FALSE),
        tryCatch(
            {
                gseq.pwm(seqs, pssm, mode = "max")
                "completed"
            },
            error = function(e) conditionMessage(e)
        )
    )
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    # Absorb a signal that landed after the call: outside a misha call it is R's, and an
    # uncaught interrupt would take the rest of the file with it.
    tryCatch(Sys.sleep(max(0, delay - elapsed) + 0.5), interrupt = function(i) NULL)

    if (identical(res, "completed") && elapsed < delay) {
        skip(sprintf("gseq.pwm finished in %.1fs, before the %gs signal", elapsed, delay))
    }
    # Completing despite a signal delivered mid-scan is the defect, not a reason to skip.
    expect_match(res, "Command interrupted")
    expect_lt(elapsed, delay + 5)

    expect_equal(nrow(gextract("test.fixedbin", gintervals(1, 0, 100000))), 2000)
    expect_true(r_interrupt_works())
})

test_that("Ctrl-C stops the bigWig writer's append and finish", {
    skip_on_cran()
    # Timing-based as the gseq.pwm test above: each call takes several seconds on 10 million
    # records, on one thread, and the signal comes after one.
    delay <- 1
    n <- 1e7
    f <- tempfile(fileext = ".bw")
    withr::defer(unlink(f))
    withr::local_options(list(gmax.processes = 1))
    starts <- seq(0, by = 10, length.out = n) + rep_len(c(0, 3), n)
    ends <- starts + 2 + rep_len(c(0, 1, 2), n)
    values <- runif(n)
    env <- .misha_env()

    interrupted <- function(call) {
        system2("/bin/sh", c("-c", shQuote(sprintf("sleep %g; kill -INT %d", delay, Sys.getpid()))), wait = FALSE)
        t0 <- Sys.time()
        res <- tryCatch(
            {
                call()
                "completed"
            },
            error = function(e) conditionMessage(e)
        )
        elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
        tryCatch(Sys.sleep(max(0, delay - elapsed) + 0.5), interrupt = function(i) NULL)
        if (identical(res, "completed") && elapsed < delay) {
            skip(sprintf("the call finished in %.1fs, before the %gs signal", elapsed, delay))
        }
        expect_match(res, "Command interrupted")
        expect_lt(elapsed, delay + 3)
        expect_identical(.glifetime_counters(), c(ref_count = 0L, protect_count = 0L))
    }

    state <- .gcall("gtrack_bigwig_create", f, "chr1", 4e9, env)
    interrupted(function() .gcall("gtrack_bigwig_append", f, state, rep(0L, n), starts, ends, values, env))

    # the interrupted append left the file behind its state: start it over
    state <- .gcall("gtrack_bigwig_create", f, "chr1", 4e9, env)
    state <- .gcall("gtrack_bigwig_append", f, state, rep(0L, n), starts, ends, values, env)
    rm(starts, ends, values)
    interrupted(function() .gcall("gtrack_bigwig_finish", f, state, env))

    expect_true(r_interrupt_works())
})

test_that("gtrack.lookup reports a readable error when it fails before the first chromosome", {
    # The message used to be built with an uninitialised stack buffer, so it carried
    # arbitrary bytes and could not even be passed to nchar().
    gdir.create("temp", showWarnings = FALSE)
    # The expression goes in as a string: a bare symbol is resolved by .gexpr2str() in R
    # and never reaches the C++ scanner. This one parses, names no track, and so throws
    # while the iterator policy is being inferred - before any chromosome file is opened.
    msg <- tryCatch(
        {
            gtrack.lookup("temp.interrupt_lookup", "d", c(1, 2), "no_such_track_at_all", c(0, 1, 2))
            NA_character_
        },
        error = function(e) conditionMessage(e)
    )
    expect_false(is.na(msg))
    expect_true(validUTF8(msg))
    expect_silent(nchar(msg))
    expect_false(grepl("Error writing", msg, fixed = TRUE))
    expect_match(msg, "no_such_track_at_all")
})
