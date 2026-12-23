# Borders of an insulation track

Returns the intervals where a 1D insulation track has a value below a
threshold: the borders between domains.

## Usage

``` r
gtrack.2d.get_insu_borders(insu_track, thresh, iterator = 500)
```

## Arguments

- insu_track:

  name of a 1D track of insulation values, such as
  [`gtrack.2d.gen_insu_track`](https://tanaylab.github.io/misha/reference/gtrack.2d.gen_insu_track.md)
  creates

- thresh:

  insulation threshold: bins below it are kept

- iterator:

  iterator of
  [`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)

## Value

A set of intervals (`chrom`, `start`, `end`).

## Details

The intervals are those
[`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)
returns for `!is.na(insu_track) & insu_track < thresh`. Bins with no
value are not borders.

## See also

[`gtrack.2d.gen_insu_track`](https://tanaylab.github.io/misha/reference/gtrack.2d.gen_insu_track.md),
[`gtrack.2d.get_insu_doms`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_doms.md),
[`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)

## Examples

``` r
if (FALSE) { # \dontrun{
borders <- gtrack.2d.get_insu_borders("insulation_track", thresh = -2)
} # }
```
