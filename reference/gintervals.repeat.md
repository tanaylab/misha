# Repeat each interval a number of times

Repeats each interval `n` times. The copies of an interval are
consecutive rows, in the order of `intervals`. This makes the rows of a
library: several variants of every interval, each on a row of its own,
as the iterator of a query and as the rows that edits name (`row` of the
[`gseq.edit`](https://tanaylab.github.io/misha/reference/gseq.edit.md)
functions).

## Usage

``` r
gintervals.repeat(intervals, n)
```

## Arguments

- intervals:

  intervals, 1D or 2D. All their columns are kept.

- n:

  number of copies: one number for all intervals, or one per interval.
  Zero drops the interval.

## Value

The repeated intervals, with row names 1 to the number of rows, plus a
`window` column: the 1-based row of `intervals` that the row is a copy
of. (PyMisha's `window` is 0-based.)

## See also

[`gseq.edit`](https://tanaylab.github.io/misha/reference/gseq.edit.md)

## Examples

``` r

gdb.init_examples()
peaks <- gintervals(1, c(1000, 5000), c(1200, 5200))
gintervals.repeat(peaks, 2)
#>   chrom start  end window
#> 1  chr1  1000 1200      1
#> 2  chr1  1000 1200      1
#> 3  chr1  5000 5200      2
#> 4  chr1  5000 5200      2
gintervals.repeat(peaks, c(1, 2))$window
#> [1] 1 2 2
```
