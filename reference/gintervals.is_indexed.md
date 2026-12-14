# Tests whether an intervals set is in indexed format

Tests whether an intervals set is a big intervals set stored in the
indexed format: one `intervals.idx`/`intervals.dat` pair (1D) or
`intervals2d.idx`/`intervals2d.dat` pair (2D) instead of a file per
chromosome.

## Usage

``` r
gintervals.is_indexed(intervals.set = NULL)
```

## Arguments

- intervals.set:

  name of an intervals set

## Value

'TRUE' if the intervals set is stored in indexed format, otherwise
'FALSE' (also for a set that is not a big intervals set, or does not
exist).

## See also

[`gintervals.convert_to_indexed`](https://tanaylab.github.io/misha/reference/gintervals.convert_to_indexed.md),
[`gintervals.2d.convert_to_indexed`](https://tanaylab.github.io/misha/reference/gintervals.2d.convert_to_indexed.md),
[`gintervals.is.bigset`](https://tanaylab.github.io/misha/reference/gintervals.is.bigset.md),
[`gintervals.exists`](https://tanaylab.github.io/misha/reference/gintervals.exists.md)

## Examples

``` r

gdb.init_examples()
gintervals.is_indexed("annotations")
#> [1] FALSE
```
