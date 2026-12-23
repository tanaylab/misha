# Creates a 2D track from a cooler file

Creates a 'Rectangles' track from a contact matrix in a cooler file
(`.cool` or `.mcool`).

## Usage

``` r
gtrack.2d.import_cool(
  track,
  description,
  file,
  binsize = NULL,
  balance = FALSE,
  skip_unknown_chroms = FALSE
)
```

## Arguments

- track:

  track name

- description:

  a character string description

- file:

  path of a `.cool` or `.mcool` file

- binsize:

  the resolution of an `.mcool` file to import, in bp. Needed if the
  file holds several. For a file of one matrix it is checked against the
  matrix's bin size.

- balance:

  if 'FALSE', the counts are imported. If 'TRUE', the balanced values by
  the `weight` column of the bins, which `cooler balance` writes; a
  character string names another column of weights

- skip_unknown_chroms:

  what to do with a file that has chromosomes the database does not
  have: by default they are listed in an error; if 'TRUE', their pixels
  are skipped, and their names reported as
  [`gtrack.import`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  reports them

## Value

None.

## Details

Each non-zero pixel of the matrix (a pair of bins) becomes one
rectangle, the first bin by the second, whose value is the pixel's
count, or its balanced value with 'balance'. Pixels of one chromosome
(cis) and of two chromosomes (trans) are both imported. The bins need
not be of one size.

A cooler file stores one triangle of a symmetric matrix (`storage-mode`
"symmetric-upper"). The track holds the whole matrix, as a track of
[`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
does: a pixel off the diagonal is stored at (bin1, bin2) and at (bin2,
bin1), and a pixel of two chromosomes in both orders of the pair. The
pixels of a matrix that is not symmetric (`storage-mode` "square") are
stored where they are.

The value of the track at any point of a pixel is the count of the
pixel. An `avg` virtual track, and the track's name in an expression,
therefore give the count over the area of one pixel, and the mean count
of the non-zero pixels over a larger area. `weighted.sum` gives the sum
of value x area, so the sum of the counts in an area of whole bins is
`weighted.sum` divided by the bin size squared. This holds except where
the last bin of a chromosome, which is shorter, is in the area.
[`gextract`](https://tanaylab.github.io/misha/reference/gextract.md) of
the track with no iterator returns the pixels themselves. Functions that
sum contacts as points
([`gpileup`](https://tanaylab.github.io/misha/reference/gpileup.md),
[`gtrack.2d.export_cool`](https://tanaylab.github.io/misha/reference/gtrack.2d.export_cool.md))
read 'Points' tracks only.

Balanced values are those of the cooler package: the count multiplied by
the weights of its two bins, or divided by them where the weights are
named `KR`, `VC` or `VC_SQRT` (weights that hic2cool copies from a
`.hic` file). A `divisive_weights` attribute of the column, which hictk
writes, decides instead of the name. The pixels of a bin without a
weight (one that `cooler balance` filtered out) have no balanced value
and are not stored, as zero pixels are not. Values are stored as 32-bit
floats, as in every track: a count above 16,777,216 is rounded.

Chromosome names are resolved through the database's aliases (chr1 and
1, and `chrom_aliases.tsv`). A chromosome whose size in the file differs
from the database's is reported with a warning, and a pixel past the end
of the database's chromosome is an error.

A `.hic` file (Juicer) is converted to a cooler file with hictk
(<https://github.com/paulsengroup/hictk>):
`hictk convert x.hic x.mcool`.

The pixel table is read some four million pixels at a time and split
into a temporary file per chromosome pair in the new track's directory,
12 bytes per pixel (and 36 bytes per rectangle for a pair of more than 4
x 'gmax.data.size' rectangles). The pairs are then written as
[`gtrack.2d.import`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md)
writes them: in parallel if 'gmultitasking' is on, one pair per process
at a time, a pair starting only when its estimated memory fits in
'gmax.mem.usage' with those being written. A pair takes some 200 bytes
of memory per pixel (4 GB for 20 million), or per pixel of its largest
part if it is written in parts: a smaller 'gmax.data.size' makes smaller
parts.

Reading the file needs the `hdf5r` package
(`install.packages("hdf5r")`).

## See also

[`gtrack.2d.export_cool`](https://tanaylab.github.io/misha/reference/gtrack.2d.export_cool.md),
[`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md),
[`gtrack.2d.import`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md)

## Examples

``` r

gdb.init_examples()
contacts <- tempfile()
write.table(data.frame(
    chrom1 = "chr1", start1 = c(100, 2500, 2600), end1 = c(101, 2501, 2601),
    chrom2 = "chr1", start2 = c(5000, 5400, 2700), end2 = c(5001, 5401, 2701),
    value = 1:3
), contacts, sep = "\t", quote = FALSE, row.names = FALSE)
gtrack.2d.import_contacts("example_contacts", "Three contacts", contacts)
if (requireNamespace("hdf5r", quietly = TRUE)) {
    f <- tempfile(fileext = ".mcool")
    gtrack.2d.export_cool("example_contacts", f, c(1000, 5000))
    gtrack.2d.import_cool("example_matrix", "Contacts at 1 kb", f, binsize = 1000)
    print(gextract("example_matrix", gintervals.2d.all()))
    gtrack.rm("example_matrix", force = TRUE)
    unlink(f)
}
#>   chrom1 start1 end1 chrom2 start2 end2 example_matrix intervalID
#> 1   chr1      0 1000   chr1   5000 6000              1          1
#> 2   chr1   5000 6000   chr1      0 1000              1          1
#> 3   chr1   2000 3000   chr1   2000 3000              3          1
#> 4   chr1   2000 3000   chr1   5000 6000              2          1
#> 5   chr1   5000 6000   chr1   2000 3000              2          1
gtrack.rm("example_contacts", force = TRUE)
```
