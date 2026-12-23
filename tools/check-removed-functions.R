# Fails if an installed package calls a function that misha on CRAN exports and the installed misha does not.
# R CMD check only notes such a call, unless an example or a test reaches it.
#
# Usage: Rscript check-removed-functions.R <source directory of the package>

package <- read.dcf(file.path(commandArgs(TRUE)[1], "DESCRIPTION"), "Package")[[1]]

dir <- tempfile()
dir.create(dir)
tarball <- download.packages("misha", dir, repos = "https://cloud.r-project.org", type = "source")[1, 2]
untar(tarball, exdir = dir)
removed <- setdiff(parseNamespaceFile("misha", dir)$exports, getNamespaceExports("misha"))

functions <- Filter(is.function, as.list(asNamespace(package), all.names = TRUE))
used <- unique(unlist(lapply(functions, function(f) all.names(body(f)))))
missing <- setdiff(intersect(removed, used), names(functions))

cat("misha", format(packageVersion("misha")), "- exported on CRAN and not here:", if (length(removed)) removed else "none", "\n")
if (length(missing)) {
    stop(package, " calls functions that misha no longer has: ", paste(missing, collapse = ", "), call. = FALSE)
}
