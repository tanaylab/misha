# Creates an insulation track from 2D contact tracks

Creates a 'Dense' track of the insulation of 2D contact tracks.

## Usage

``` r
gtrack.2d.gen_insu_track(
  track_nm,
  scale,
  res,
  min_diag_d = 1000,
  new_track,
  ignore_below = 0,
  description = NULL
)
```

## Arguments

- track_nm:

  names of 'Rectangles' or 'Points' tracks; with several, their contacts
  are summed

- scale:

  how far the windows reach on each side of the bin, in bp

- res:

  bin size of the new track, in bp

- min_diag_d:

  contacts with `y - x <= min_diag_d` (near the diagonal) are not
  counted. Less than `2 * scale`

- new_track:

  name of the new track (a character string)

- ignore_below:

  as in the lab's Hi-C code: contacts with `y - x <= ignore_below` are
  not counted either, and `ins` leaves out the last 'ignore_below' bases
  of the bin for `x` and its first 'ignore_below' bases for `y`: it sums
  `[s - scale, e - ignore_below) x [s + ignore_below, e + scale)`. When
  it is less than 'min_diag_d', only the second applies. Less than
  `2 * scale` and than `res - 1`

- description:

  description of the new track; by default (`NULL`) one that names the
  tracks and the parameters

## Value

None.

## Details

For each bin `[s, e)` of 'res' bp the insulation is
`log2(ins / (big + 10))`: `ins` sums the contacts across the bin, those
in `[s - scale, e) x [s, e + scale)`, and `big` the contacts in the
square `[s - scale, e + scale) x [s - scale, e + scale)` around it. Both
count only cis contacts `(x, y)` with `min_diag_d < y - x <= 2 * scale`,
each by its value; a rectangle of a 'Rectangles' track counts by its
value times its area in the window, as a `weighted.sum` virtual track
counts it. A bin is `NaN` where either sum is 0. Low values mark the
borders between domains: pass the track to
[`gtrack.2d.get_insu_borders`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_borders.md)
or
[`gtrack.2d.get_insu_doms`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_doms.md).

The arguments and the values are those of the `gtrack.2d.gen_insu_track`
function of the lab's Hi-C code that analysis scripts copy, with the
copies' patch for missing values and their sum of several tracks
(`gtrack.2d.gen_joint_insu_prof`), except that a bin with no contact
across it is `NaN` where a patched one-track copy writes `-Inf`. The
copies write a 'Sparse' track of the same bins. They read each window
sum as a float, so where the values are not whole numbers theirs differ
from these in the last digits. The values are those the copies give with
misha up to 5.24.0; with later versions, whose 2D band ends one base
earlier, the copies miss the contacts at `x = e - 1` and at `y = s`.

Chromosomes are split across up to `getOption("gmax.processes")` worker
processes when `gmultitasking` is on. The contacts of a chromosome are
read once, and only the sums of its bins are held in memory.

## See also

[`gtrack.2d.get_insu_borders`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_borders.md),
[`gtrack.2d.get_insu_doms`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_doms.md),
[`gquantiles`](https://tanaylab.github.io/misha/reference/gquantiles.md),
[`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)

## Examples

``` r

gdb.init_examples()
gtrack.2d.gen_insu_track("rects_track", 20000, 1000, new_track = "rects_insu")
thresh <- gquantiles("rects_insu", percentiles = 0.1)
gtrack.2d.get_insu_borders("rects_insu", thresh, iterator = 1000)
#>   chrom  start    end
#> 1  chr1  35000  37000
#> 2  chr1  61000  63000
#> 3  chr1 473000 474000
gtrack.2d.get_insu_doms("rects_insu", thresh, iterator = 1000)
#>   chrom  start    end
#> 1  chr1      0  35000
#> 2  chr1  37000  61000
#> 3  chr1  63000 473000
#> 4  chr1 474000 500000
#> 5  chr2      0 300000
#> 6  chrX      0 200000
gtrack.rm("rects_insu", force = TRUE)
```
