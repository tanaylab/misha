# Makes sampair2adj.pairs.gz, random read pairs on genome.fa.gz, and sampair2adj.adj.gz, the contacts that the script
# TG3C/sampair2adj.pl of the schic2 package writes for the same reads as SAM files, without removing duplicates and
# with a minimal MAPQ of 30.
# Usage, in this directory: Rscript make-sampair2adj.R <schic2 checkout>

schic2 <- normalizePath(commandArgs(TRUE)[1])
options(scipen = 20)
set.seed(60427)
fasta <- readLines("genome.fa.gz")
sizes <- tapply(nchar(fasta) * !startsWith(fasta, ">"), cumsum(startsWith(fasta, ">")), sum)
names(sizes) <- substring(fasta[startsWith(fasta, ">")], 2)
ends <- read.delim("GATC/GATC.fends.gz")
n <- 3000
read_len <- 30

side <- function() {
    chrom <- sample(names(sizes), n, TRUE)
    pos <- floor(runif(n) * sizes[chrom]) + 1
    near <- which(runif(n) < 0.8)
    e <- sample.int(nrow(ends), n, TRUE)[near]
    chrom[near] <- paste0("chr", ends$chr[e])
    pos[near] <- ends$coord[e] + sample(-45:45, length(near), TRUE)
    # an end-to-end alignment on either strand
    pos <- pmin(pmax(pos, read_len), sizes[chrom] - read_len + 1)
    data.frame(chrom, pos = as.integer(pos), strand = sample(c("+", "-"), n, TRUE), mapq = sample(c(0L, 29L, 30L, 60L), n, TRUE, c(1, 1, 9, 9)))
}
s1 <- side()
s2 <- side()

con <- gzfile("sampair2adj.pairs.gz", "wb", compression = 9)
writeLines(c(
    "## pairs format v1.0", "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 mapq1 mapq2",
    paste(".", s1$chrom, s1$pos, s2$chrom, s2$pos, s1$strand, s2$strand, s1$mapq, s2$mapq, sep = "\t")
), con)
close(con)

work <- tempfile()
dir.create(work)
sam <- function(s) {
    forward <- s$strand == "+"
    paste(".", ifelse(forward, 0, 16), s$chrom, ifelse(forward, s$pos, s$pos - read_len + 1), s$mapq, paste0(read_len, "M"),
        "*", 0, 0, strrep("A", read_len), "*",
        sep = "\t"
    )
}
sam_file <- file.path(work, "reads.sam")
writeLines(rbind(sam(s1), sam(s2)), sam_file) # the two reads of a pair in consecutive lines
index <- file.path(work, "index")
writeLines(paste0(sam_file, "\t."), index)
writeLines(readLines("GATC/GATC.frags.gz"), file.path(work, "GATC.frags"))
adj <- file.path(work, "adj")
stopifnot(system2("perl", c(
    paste0("-I", schic2), file.path(schic2, "map3c", "TG3C", "sampair2adj.pl"), work, "GATC", index, adj, "naive", "F", 30
)) == 0)
contacts <- read.delim(adj)
con <- gzfile("sampair2adj.adj.gz", "wb", compression = 9)
write.table(contacts[order(contacts$fend1, contacts$fend2), ], con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)
unlink(work, recursive = TRUE)
