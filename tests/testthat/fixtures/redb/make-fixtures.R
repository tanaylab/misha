# Makes genome.fa.gz, mapab.tsv and the files under GATC/ and AAGCTT/: what the TG3C Perl and R scripts of
# umi4cPackage (gtrack.create_redb_tracks) write for a small genome, which test-install-redb.R compares
# gdb.install_redb() to, byte for byte. The tracks these scripts made are in tracks.tsv.gz of each.
#
# Run in this directory with umi4cPackage and Perl installed: Rscript make-fixtures.R

library(misha)
library(umi4cPackage)

set.seed(60427)
bases <- function(n, prob = rep(0.25, 4)) sample(c("A", "C", "G", "T"), n, replace = TRUE, prob = prob)
plant <- function(seq, site, pos) {
    seq[pos + seq_len(nchar(site))] <- strsplit(site, "")[[1]]
    seq
}
no_sites <- function(seq) gsub("GATC|AAGCTT", "ACAC", paste(seq, collapse = ""))

chr1 <- bases(30000)
chr1[5001:6000] <- "N"
chr1[8001:12000] <- tolower(chr1[8001:12000])
for (pos in c(0, 15000, 15004)) chr1 <- plant(chr1, "GATC", pos)
for (pos in c(100, 16000, 16007)) chr1 <- plant(chr1, "AAGCTT", pos)
# a site at position 1, as in chr17_NT_462588v1_random of galGal5, and one at the last bases
chr2 <- plant(plant(bases(4000, c(0.35, 0.15, 0.15, 0.35)), "GATC", 1), "GATC", 3996)
chr2 <- plant(chr2, "AAGCTT", 20)
seqs <- c(
    chr1 = paste(chr1, collapse = ""),
    chr2 = paste(chr2, collapse = ""),
    # a fragment of 10,000,000 bases, which is left out, and one of a base less
    chr3 = paste0("GATCAAGCTT", strrep("N", 1e7 - 10), "GATCAAGCTT", strrep("n", 1e7 - 11), "GATCAAGCTTACGGATC"),
    chr4 = no_sites(bases(500)),
    chrUn_1 = paste(plant(plant(bases(3000), "AAGCTT", 0), "GATC", 1), collapse = "")
)

work <- tempfile("redb")
dir.create(file.path(work, "fa"), recursive = TRUE)
fasta <- file.path(work, "fa", paste0(names(seqs), ".fa"))
for (i in seq_along(seqs)) writeLines(c(paste0(">", names(seqs)[i]), gsub("(.{60})", "\\1\n", seqs[[i]])), fasta[i])
con <- gzfile("genome.fa.gz", "wb", compression = 9)
for (f in fasta) writeLines(readLines(f), con)
close(con)

gdb.create(file.path(work, "db"), fasta, format = "per-chromosome")
gdb.init(file.path(work, "db"))
# a mappability with stretches of no value
mapab <- giterator.intervals(intervals = gintervals(c("chr1", "chr2"), 0, c(29000, 4000)), iterator = 37)
mapab <- mapab[!(mapab$chrom == "chr1" & mapab$start > 20000 & mapab$start < 24000), ]
mapab$value <- round(runif(nrow(mapab), 0, 5), 3)
write.table(mapab[, 1:4], "mapab.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
gtrack.create_sparse("mapab", "mappability", mapab, mapab$value)

key <- file.path(work, "chrom_key.txt")
write.table(data.frame(sub("^chr", "", names(seqs)), fasta), key, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
conf <- file.path(work, "redb.conf")
writeLines(c("TG3C.mapab_track=mapab", paste0("TG3C.re_workdir=", work, "/redb"), paste0("TG3C.chrom_seq_key=", key)), conf)

for (re_seq in c("GATC", "AAGCTT")) {
    gtrack.create_redb_tracks(re_seq, conf)
    dir.create(re_seq, showWarnings = FALSE)
    files <- list.files(file.path(work, "redb"), pattern = re_seq)
    for (f in files[!grepl("\\.wd$", files)]) {
        con <- gzfile(file.path(re_seq, paste0(f, ".gz")), "wb", compression = 9)
        writeBin(readBin(file.path(work, "redb", f), "raw", 1e8), con)
        close(con)
    }
    tracks <- paste0("redb.", c(re_seq, paste0("fe", re_seq)))
    tracks <- as.vector(outer(tracks, c("_flen", "_gc", "_map"), paste0))
    values <- do.call(rbind, lapply(tracks, function(track) {
        x <- gextract(track, gintervals.all(), colnames = "value")
        data.frame(track = track, chrom = x$chrom, start = x$start, end = x$end, value = sprintf("%.15g", x$value))
    }))
    con <- gzfile(file.path(re_seq, "tracks.tsv.gz"), "wb", compression = 9)
    write.table(values, con, sep = "\t", quote = FALSE, row.names = FALSE)
    close(con)
}
unlink(work, recursive = TRUE)
