#' Generate a random track name for testing
#'
#' Creates a unique track name by combining "test." prefix with a random
#' alphanumeric string. Useful for avoiding name collisions in parallel tests.
#'
#' @param prefix Character string to use as prefix (default: "test")
#' @param length Integer, length of random suffix (default: 12)
#' @return Character string with format "prefix.randomstring"
#' @examples
#' random_track_name()
#' random_track_name(prefix = "mytrack", length = 8)
#' @noRd
random_track_name <- function(prefix = "temp", length = 12) {
    random_suffix <- paste(sample(c(letters, as.character(0:9)), length, replace = TRUE), collapse = "")
    paste0(prefix, ".", random_suffix)
}

#' Create and open a small database of two chromosomes, chr1 (1000 bp) and chr2 (330 bp)
#'
#' @param format "indexed" or "per-chromosome"
#' @return The path of the database, removed when the calling test ends.
#' @noRd
local_two_chrom_db <- function(format = "indexed", envir = parent.frame()) {
    dir <- withr::local_tempdir(.local_envir = envir)
    fasta <- file.path(dir, "genome.fa")
    writeLines(c(">chr1", strrep("A", 1000), ">chr2", strrep("C", 330)), fasta)
    db <- file.path(dir, "db")
    suppressMessages(gdb.create(db, fasta, format = format))
    gsetroot(db)
    db
}
