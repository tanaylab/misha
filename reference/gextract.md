# Returns evaluated track expression

Returns the result of track expressions evaluation for each of the
iterator intervals.

## Usage

``` r
gextract(
  ...,
  intervals = NULL,
  colnames = NULL,
  iterator = NULL,
  band = NULL,
  file = NULL,
  intervals.set.out = NULL,
  intervals_join = c("id", "intervals", "none"),
  keep_order = FALSE
)
```

## Arguments

- ...:

  track expression

- intervals:

  genomic scope for which the function is applied

- colnames:

  sets the columns names in the returned value. If 'NULL' names are set
  to track expression. The names must differ from each other and from
  the columns gextract adds ('chrom', 'start', 'end', 'chrom1', ...,
  'end2', 'intervalID').

- iterator:

  track expression iterator. If 'NULL' iterator is determined implicitly
  based on track expressions.

- band:

  track expression band. If 'NULL' no band is used.

- file:

  file name where the function result is optionally outputted:
  GZIP-compressed Parquet if the name ends in '.parquet' (chrom, start,
  end and one double column per expression, all nullable as in
  arrow-written files), tab-delimited otherwise

- intervals.set.out:

  intervals set name where the function result is optionally outputted

- intervals_join:

  how the output relates to the input intervals data frame. `"id"`
  (default) appends an `intervalID` integer column carrying the 1-based
  row index of the originating input interval. `"intervals"` drops
  `intervalID` and instead attaches every column of the input intervals
  data frame (coords + metadata) to each output row, suffixing names
  that collide with existing output columns with `"1"`. `"none"` drops
  `intervalID` and attaches nothing. The `"intervals"` mode is only
  supported when the result is returned in memory; combining it with
  `file` or `intervals.set.out` raises an error.

- keep_order:

  if `TRUE`, the rows are returned in the order of the input
  'intervals': the rows of each input interval together, in the order
  they have without 'keep_order', and the input intervals in their
  order. Not supported with `file` or `intervals.set.out`.

## Value

If 'file' and 'intervals.set.out' are 'NULL' a set of intervals with an
additional column for each of the track expressions and 'intervalID'
column.

## Details

This function returns the result of track expressions evaluation for
each of the iterator intervals. The returned value is a set of intervals
with an additional column for each of the track expressions. This value
can be used as an input for any other function that accepts intervals.
If the intervals inside 'intervals' argument overlap gextract returns
the overlapped coordinate more than once.

Unless 'keep_order' is 'TRUE', the order inside the result might not be
the same as the order of intervals. An additional column 'intervalID' is
added to the return value. Use this column to refer to the index of the
original interval from the supplied 'intervals'.

If 'file' parameter is not 'NULL' the result is outputted to a
tab-delimited text file (without 'intervalID' column) rather than
returned to the user. This can be especially useful when the result is
too big to fit into the physical memory. The resulted file can be used
as an input for 'gtrack.import' or 'gtrack.array.import' functions.

A 'file' name ending in '.parquet' (in any case) writes a Parquet file
instead: columns 'chrom', 'start' and 'end', then one double column per
track expression, named as in the text file. 'start' and 'end' are
32-bit integers unless a chromosome of the scope is 2^31 bp or longer.
NaN values are written as NaN, not as missing values. Only 1D iterators
are supported, and the column names must be unique and other than
'chrom', 'start' and 'end'. The file is written under a temporary name
in its directory (a symbolic link is followed, and the file it points to
is replaced) and renamed when complete, so an error or an interrupt
leaves an existing file as it was. With a numeric 'iterator' the file is
a table of dense bins that pyarrow reads directly. A column whose track
expression is exactly the name of a track carries the track's attributes
as its field metadata (Arrow field metadata: in pyarrow,
`pq.read_schema(file).field(name).metadata`);
[`gtrack.import_parquet`](https://tanaylab.github.io/misha/reference/gtrack.import_parquet.md)
restores them.

If 'intervals.set.out' is not 'NULL' the result is saved as an intervals
set. Similarly to 'file' parameter 'intervals.set.out' can be useful to
overcome the limits of the physical memory.

'colnames' parameter controls the names of the columns that contain the
evaluated expressions. By default the column names match the track
expressions.

## NaN values

A track expression evaluates to `NaN` wherever the iterator produces a
bin the track has no data for. What happens next depends on the
function:

- `gextract` **keeps** `NaN` rows, so the result has one row per
  iterator interval whether or not the track covered it.

- [`gsummary`](https://tanaylab.github.io/misha/reference/gsummary.md)
  **counts** them and reports the count as the "NaN intervals" element,
  while the statistics themselves are computed over the non-`NaN` values
  only.

- [`gdist`](https://tanaylab.github.io/misha/reference/gdist.md),
  [`gquantiles`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  and [`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)
  **drop** them: `NaN` bins are not counted into any distribution bin,
  do not contribute to a percentile, and never satisfy a screening
  condition - including a condition that would be true of every real
  value.

- [`gsegment`](https://tanaylab.github.io/misha/reference/gsegment.md)
  **spans** them: a `NaN` bin contributes no evidence to the test that
  places a boundary, but it still falls inside whichever segment
  surrounds it, so the returned segments tile the scope continuously
  rather than skipping the gaps.

So on 20 bins of which 7 are `NaN`, `gextract` returns 20 rows,
`gsummary` reports 20 total and 7 `NaN`, and `gdist` counts 13; and on a
300 kb scope where 120 of 300 bins are `NaN`, `gsegment` still returns
segments covering the full 300 kb.

The practical consequence is that `NaN` and zero are different, and
collapsing them with `ifelse(is.na(x), 0, x)` turns "no data here" into
a measured value of zero. Where that is genuinely what you want, note
that it also changes every mean, quantile and distribution computed
downstream.

## See also

[`gtrack.array.extract`](https://tanaylab.github.io/misha/reference/gtrack.array.extract.md),
[`gsample`](https://tanaylab.github.io/misha/reference/gsample.md),
[`gtrack.import`](https://tanaylab.github.io/misha/reference/gtrack.import.md),
[`gtrack.array.import`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md),
[`glookup`](https://tanaylab.github.io/misha/reference/glookup.md),
[`gpartition`](https://tanaylab.github.io/misha/reference/gpartition.md),
[`gdist`](https://tanaylab.github.io/misha/reference/gdist.md)

## Examples

``` r

gdb.init_examples()

## get values of 'dense_track' for [0, 400), chrom 1
gextract("dense_track", gintervals(1, 0, 400))
#>   chrom start end dense_track intervalID
#> 1  chr1     0  50   0.1777778          1
#> 2  chr1    50 100   0.1600000          1
#> 3  chr1   100 150   0.1800000          1
#> 4  chr1   150 200   0.1600000          1
#> 5  chr1   200 250   0.1600000          1
#> 6  chr1   250 300   0.2000000          1
#> 7  chr1   300 350   0.1600000          1
#> 8  chr1   350 400   0.1600000          1

## get values of 'rects_track' (a 2D track) for a 2D interval
gextract(
    "rects_track",
    gintervals.2d("chr1", 0, 4000, "chr2", 2000, 5000)
)
#> NULL

## rows in the order of the input intervals
intervs <- data.frame(chrom = c("chr2", "chr1"), start = 0, end = 400)
gextract("dense_track", intervs, iterator = 200, keep_order = TRUE)
#>   chrom start end dense_track intervalID
#> 1  chr2     0 200   0.0150000          1
#> 2  chr2   200 400   0.1250000          1
#> 3  chr1     0 200   0.1694444          2
#> 4  chr1   200 400   0.1700000          2
```
