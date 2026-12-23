# Domains of an insulation track

Returns the intervals where a 1D insulation track is missing or above a
threshold: the inside of domains.

## Usage

``` r
gtrack.2d.get_insu_doms(insu_track, thresh, iterator = 500)
```

## Arguments

- insu_track:

  name of a 1D track of insulation values, such as
  [`gtrack.2d.gen_insu_track`](https://tanaylab.github.io/misha/reference/gtrack.2d.gen_insu_track.md)
  creates

- thresh:

  insulation threshold: bins above it (or with no value) are kept

- iterator:

  iterator of
  [`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)

## Value

A set of intervals (`chrom`, `start`, `end`).

## Details

Lower insulation values mark stronger boundaries between domains, so the
bins above 'thresh', together with the bins that have no value, are the
domains. The intervals are those
[`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)
returns for `is.na(insu_track) | insu_track > thresh`.

## See also

[`gtrack.2d.gen_insu_track`](https://tanaylab.github.io/misha/reference/gtrack.2d.gen_insu_track.md),
[`gtrack.2d.get_insu_borders`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_borders.md),
[`gscreen`](https://tanaylab.github.io/misha/reference/gscreen.md)

## Examples

``` r
if (FALSE) { # \dontrun{
domains <- gtrack.2d.get_insu_doms("insulation_track", thresh = -2)
} # }
```
