# What R CMD check --as-cran asks of a package's library ("checking native routine registration")
test_that("the C++ routines are reached by their registered symbols only", {
    dll <- getLoadedDLLs()[["misha"]]
    expect_false(dll[["dynamicLookup"]])
    expect_true(dll[["forceSymbols"]])
    expect_error(.Call("C_lifetime_counters", PACKAGE = "misha"))

    routines <- names(getDLLRegisteredRoutines(dll)$.Call)
    expect_gt(length(routines), 100)
    symbols <- mget(routines, envir = asNamespace("misha"))
    expect_true(all(vapply(symbols, inherits, logical(1), "NativeSymbolInfo")))
})

test_that("every routine that .gcall() is given by name is registered", {
    ns <- asNamespace("misha")
    called <- character()
    walk <- function(e) {
        if (is.call(e)) {
            if (identical(e[[1]], as.name(".gcall")) && length(e) > 1 && is.character(e[[2]])) {
                called <<- c(called, e[[2]])
            }
            for (x in as.list(e)) if (!missing(x)) walk(x)
        } else if (is.pairlist(e) || is.expression(e)) {
            for (x in as.list(e)) if (!missing(x)) walk(x)
        }
    }
    for (f in Filter(is.function, mget(ls(ns, all.names = TRUE), envir = ns))) walk(body(f))
    expect_gt(length(unique(called)), 80)
    expect_setequal(setdiff(called, names(getDLLRegisteredRoutines("misha")$.Call)), character())
})
