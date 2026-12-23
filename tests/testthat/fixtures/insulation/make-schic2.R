# Writes schic2.tsv of this directory: the values that the insulation function of the lab's Hi-C code
# (schic2.R) computes from the contacts of contacts.tsv, as whole counts. Run in this directory with
# misha 5.24.0 or older, whose 2D band leaves the bin's square whole:
#
#     Rscript make-schic2.R

library(misha)
stopifnot(packageVersion("misha") <= "5.24.0")
gdb.init_examples()
square <- gintervals.2d.band_intersect(gintervals.2d("chr1", 0, 10, "chr1", 0, 10), c(-20, 0))
stopifnot(square$end1 == 10, square$start2 == 0)

contacts <- read.delim("contacts.tsv")
contacts$value <- ceiling(contacts$value)
file <- tempfile()
write.table(contacts, file, sep = "\t", quote = FALSE, row.names = FALSE)
gtrack.2d.import_contacts("counts", "", file)

# schic2.R takes ALLGENOME[[1]]
ALLGENOME <- list(gintervals.all())
source("schic2.R")

cases <- list(
    c(20000, 1000, 1000, 0),
    c(20000, 5000, 3000, 0),
    c(20000, 20000, 8192, 1024),
    c(20000, 1000, 1000, 500),
    c(20000, 3000, 1000, 1000),
    c(20000, 3000, 500, 2500),
    c(1000, 5000, 0, 1500)
)
out <- do.call(rbind, lapply(cases, function(p) {
    gtrack.2d.gen_insu_track("counts", p[1], p[2], p[3], "insu", ignore_below = p[4])
    v <- gextract("insu", gintervals.all(), iterator = giterator.intervals(intervals = gintervals.all(), iterator = p[2]))
    gtrack.rm("insu", force = TRUE)
    v <- v[is.finite(v$insu), ]
    data.frame(
        scale = p[1], res = p[2], min_diag_d = p[3], ignore_below = p[4],
        chrom = v$chrom, start = format(v$start, scientific = FALSE, trim = TRUE), value = sprintf("%.9g", v$insu)
    )
}))
write.table(out, "schic2.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
