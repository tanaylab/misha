# Calculates quantiles of a track expression

Calculates the quantiles of a track expression for the given
percentiles.

## Usage

``` r
gquantiles(
  expr = NULL,
  percentiles = 0.5,
  intervals = get("ALLGENOME", envir = .misha),
  iterator = NULL,
  band = NULL
)
```

## Arguments

- expr:

  track expression

- percentiles:

  an array of percentiles of quantiles in \[0, 1\] range

- intervals:

  genomic scope for which the function is applied

- iterator:

  track expression iterator. If 'NULL' iterator is determined implicitly
  based on track expression.

- band:

  track expression band. If 'NULL' no band is used.

## Value

An array that represent quantiles.

## Details

This function calculates the quantiles for the given percentiles.

Values are kept with float precision (about 7 significant digits), so
the quantiles of values with more significant digits are rounded.

The quantiles are exact while the values that are not NaN number at most
'getOption("gmax.data.size")', with multitasking or without. Beyond that
they are computed from a random sample of that many values, except a
quantile that falls among the 'getOption("gquantile.edge.data.size")'
lowest or highest values, which is exact. A warning is generated when a
quantile is approximate. Call
[`set.seed()`](https://rdrr.io/r/base/Random.html) before this function
to make the sample reproducible.

With multitasking each process holds up to 'gmax.data.size' values.
Where the scope may have more values than fit in half the RAM (at most
'gmax.mem.usage'), a process holds at most its share of that, or of
'gmax.data.size' if that is more and the machine can allocate it, and
samples beyond it. Under a memory limit of the session (a batch job, a
container) the values are held in what 'gmax.mem.usage' leaves, in one
process where they fit in one only, and sampled beyond it, also below
'gmax.data.size'. An approximate quantile depends on the number of
processes, and so on the number of CPU cores: switch off multitasking
for identical results on any machine.

## NaN values

A track expression evaluates to `NaN` wherever the iterator produces a
bin the track has no data for. What happens next depends on the
function:

- [`gextract`](https://tanaylab.github.io/misha/reference/gextract.md)
  **keeps** `NaN` rows, so the result has one row per iterator interval
  whether or not the track covered it.

- [`gsummary`](https://tanaylab.github.io/misha/reference/gsummary.md)
  **counts** them and reports the count as the "NaN intervals" element,
  while the statistics themselves are computed over the non-`NaN` values
  only.

- [`gdist`](https://tanaylab.github.io/misha/reference/gdist.md),
  `gquantiles` and
  [`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)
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

[`gbins.quantiles`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md),
[`gintervals.quantiles`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md),
[`gdist`](https://tanaylab.github.io/misha/reference/gdist.md)

## Examples

``` r

gdb.init_examples()
gquantiles("dense_track", c(0.1, 0.6, 0.8), gintervals(c(1, 2)))
#>  0.1  0.6  0.8 
#> 0.02 0.10 0.14 
```
