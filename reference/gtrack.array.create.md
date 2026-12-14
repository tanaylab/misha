# Creates an array track from intervals and a matrix of values

Creates an 'Array' track from intervals and a matrix of values with a
row per interval and a column per array column.

## Usage

``` r
gtrack.array.create(
  track = NULL,
  description = NULL,
  intervals = NULL,
  values = NULL,
  colnames = base::colnames(values)
)
```

## Arguments

- track:

  track name

- description:

  a character string description

- intervals:

  a set of one-dimensional intervals

- values:

  a numeric matrix (or data frame) with a row per interval and a column
  per array column (at least one); a numeric vector for a track of one
  column

- colnames:

  the names of the array columns, one per column of 'values'. Defaults
  to the column names of 'values'.

## Value

None.

## Details

This is the in-memory counterpart of
[`gtrack.array.import`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md):
instead of files of tab-separated values, 'values' holds the values of
the intervals. The intervals need not be sorted, but must not overlap.
'NaN' and 'NA' values are missing values: they are not stored, and an
interval whose every value is missing is not stored at all, as in
[`gtrack.array.import`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md).
Values are stored as 32-bit floats.

'description' is added as a track attribute. On an indexed database the
track is written in the indexed format.

## See also

[`gtrack.array.import`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md),
[`gtrack.array.extract`](https://tanaylab.github.io/misha/reference/gtrack.array.extract.md),
[`gtrack.array.get_colnames`](https://tanaylab.github.io/misha/reference/gtrack.array.get_colnames.md),
[`gtrack.create_sparse`](https://tanaylab.github.io/misha/reference/gtrack.create_sparse.md)

## Examples

``` r

gdb.init_examples()
intervs <- gintervals(1, c(0, 200, 1000), c(100, 300, 1100))
vals <- cbind(a = c(1, 2, NaN), b = c(4, NaN, 6))
gtrack.array.create("test_array", "Test array track", intervs, vals)
gtrack.array.extract("test_array", NULL, gintervals(1, 0, 2000))
#>   chrom start  end   a   b intervalID
#> 1  chr1     0  100   1   4          1
#> 2  chr1   200  300   2 NaN          1
#> 3  chr1  1000 1100 NaN   6          1
gtrack.rm("test_array", force = TRUE)
```
