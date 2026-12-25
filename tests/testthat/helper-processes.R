# Starts n R processes that load this misha, open db and wait for one another; process number `me` then
# evaluates `lines`. Returns the files their output goes to: "done" at the end.
start_processes <- function(db, n, lines) {
    pkg <- find.package("misha")
    load <- if (file.exists(file.path(pkg, "Meta", "package.rds"))) {
        sprintf("suppressPackageStartupMessages(library(misha, lib.loc = %s))", deparse(dirname(pkg)))
    } else {
        sprintf("suppressMessages(pkgload::load_all(%s, quiet = TRUE, compile = FALSE, export_all = FALSE))", deparse(pkg))
    }
    ready <- withr::local_tempfile(.local_envir = parent.frame())
    dir.create(ready)
    vapply(seq_len(n), function(me) {
        script <- tempfile(fileext = ".R")
        out <- tempfile(fileext = ".out")
        writeLines(c(
            load, sprintf("suppressMessages(gsetroot(%s))", deparse(db)), sprintf("me <- %d", me),
            sprintf("invisible(file.create(file.path(%s, me)))", deparse(ready)),
            sprintf("while (length(list.files(%s)) < %d) Sys.sleep(0.01)", deparse(ready), n),
            "tryCatch({", lines, "}, error = function(e) cat('error:', conditionMessage(e), '\\n'))", "cat('done\\n')"
        ), script)
        system2(file.path(R.home("bin"), "R"), c("--no-echo", "--no-save", "-f", shQuote(script)),
            stdout = out, stderr = out, wait = FALSE
        )
        out
    }, character(1))
}

wait_for_line <- function(outs, line, timeout = 120) {
    deadline <- Sys.time() + timeout
    for (out in outs) {
        repeat {
            lines <- if (file.exists(out)) readLines(out, warn = FALSE) else character(0)
            if (line %in% lines) break
            if (Sys.time() > deadline) stop(paste(c("a process did not end:", lines), collapse = "\n"))
            Sys.sleep(0.05)
        }
    }
    unlist(lapply(outs, readLines, warn = FALSE))
}
