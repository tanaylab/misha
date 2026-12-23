# Export 2D points tracks to a cooler file

Exports 2D 'Points' tracks (contacts) to a cooler file, or to a
multi-resolution cooler file.

## Usage

``` r
gtrack.2d.export_cool(tracks, file, binsize)
```

## Arguments

- tracks:

  names of 2D 'Points' tracks, such as those of
  [`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)

- file:

  output file path: `*.mcool` for a multi-resolution file, typically
  `*.cool` otherwise

- binsize:

  bin size in bp; for an `.mcool` file, one or several, each a multiple
  of the smallest (as `cooler zoomify` and HiGlass require)

## Value

`NULL` (invisible). Called for its side effect of writing a file.

## Details

The points are binned at 'binsize' into a contact matrix of the whole
genome, of every chromosome with itself and with every other, and
written as a cooler file (format version 3, as the cooler package writes
it), which cooler, cooltools, HiGlass and other tools read. A file whose
name ends with `.mcool` holds one such matrix for each bin size in
'binsize', under `resolutions/<binsize>`, the layout HiGlass reads; a
file of any other name holds one bin size.

The count of a pixel is the sum of the values of the points in it, as a
`weighted.sum` virtual track gives over the pixel's rectangle; points
whose value is `NaN` are skipped. Several tracks are summed into the
same pixels. A pixel is written when at least one point lies in it. The
counts are stored as 32-bit integers when every value summed is a whole
number (as 64-bit integers if a count does not fit in 32 bits), and as
64-bit floats otherwise.

Only the upper triangle of the matrix is stored, as cooler stores a
symmetric matrix (`storage-mode` "symmetric-upper"), and only the points
of the upper triangle are read: a point `(x, y)` of a chromosome with
itself when `x <= y`, and the points of two chromosomes from their pair
in the database's order (chr1 with chr2, not chr2 with chr1). A track of
[`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
holds each contact twice, at `(x, y)` and at `(y, x)`, so each contact
is counted once, as cooler counts a read pair.

The chromosomes are those of the database, in its order and with its
names (as
[`gintervals.all`](https://tanaylab.github.io/misha/reference/gintervals.all.md)
gives them). Each chromosome is cut into bins of 'binsize' from its
start, the last one shorter.

Balancing weights (the `weight` column of the bins, used by
`cooler balance` and HiGlass) are not computed. Run `cooler balance` on
the file, or on each `resolutions/<binsize>` of an `.mcool` file.

The tracks are read one strip of rows of a chromosome at a time, of
about a million points, so the memory used does not grow with the number
of contacts. The files of each chromosome are first read into the page
cache, as
[`gtrack.prefetch`](https://tanaylab.github.io/misha/reference/gtrack.prefetch.md)
reads them. The coarser bin sizes of an `.mcool` file are summed from
the finest. The file is written under a temporary name in the same
directory and renamed to 'file' once it is complete, so an export that
fails or is interrupted leaves a file already at 'file' unchanged. Until
then the counts are kept in a temporary file of 8 bytes per pixel in
that directory.

Writing the file needs the `hdf5r` package
(`install.packages("hdf5r")`).

## See also

[`gtrack.2d.import_cool`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_cool.md),
[`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md),
[`gpileup`](https://tanaylab.github.io/misha/reference/gpileup.md),
[`gtrack.export_bigwig`](https://tanaylab.github.io/misha/reference/gtrack.export_bigwig.md)

## Examples

``` r

gdb.init_examples()
contacts <- tempfile()
write.table(data.frame(
    chrom1 = "chr1", start1 = c(100, 2500, 2600), end1 = c(101, 2501, 2601),
    chrom2 = "chr1", start2 = c(5000, 400, 2700), end2 = c(5001, 401, 2701),
    value = 1
), contacts, sep = "\t", quote = FALSE, row.names = FALSE)
gtrack.2d.import_contacts("example_contacts", "Three contacts", contacts)
if (requireNamespace("hdf5r", quietly = TRUE)) {
    f <- tempfile(fileext = ".cool")
    gtrack.2d.export_cool("example_contacts", f, 1000)
    h5 <- hdf5r::H5File$new(f, "r")
    print(h5[["pixels/bin1_id"]][])
    print(h5[["pixels/bin2_id"]][])
    print(h5[["pixels/count"]][])
    h5$close_all()
    unlink(f)
}
#> [1] 0 0 2
#> [1] 2 5 2
#> [1] 1 1 1
gtrack.rm("example_contacts", force = TRUE)
```
