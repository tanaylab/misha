# Sum cis contacts on a grid centered on each anchor

Reads each cis chromosome pair of each POINTS track once and adds every
point to every anchor window that holds both of its coordinates. The
result equals extracting one rectangle per anchor and cell with a
`weighted.sum` virtual track, without building those rectangles.

## Usage

``` r
gpileup(
  tracks,
  anchors,
  binsize = 5000,
  radius = 150000,
  triangle = c("upper", "full"),
  reduce = c("none", "sum")
)
```

## Arguments

- tracks:

  Names of physical 2D POINTS tracks, one output group each, or a named
  list of character vectors: the tracks of an element are summed into
  one group (replicates).

- anchors:

  1D intervals (or the name of an intervals set). The center of an
  anchor is `start + (end - start) %/% 2`; without an `end` column,
  `start`. Strand is ignored.

- binsize:

  Bin width, bp.

- radius:

  Distance from the center to the outermost bin centers, bp; a multiple
  of `binsize`.

- triangle:

  `"upper"`: the cells `i <= j` only (no mirroring; a diagonal cell
  counts points of both orientations). `"full"`: all cells.

- reduce:

  `"none"`: one map per anchor. `"sum"`: the sum over the anchors.

  Chromosomes are split across up to `getOption("gmax.processes")`
  worker processes when `gmultitasking` is on.

## Value

A numeric array `[anchor, cell, group]` in the order of `anchors` and
`tracks`, or a matrix `[cell, group]` with `reduce = "sum"`. Upper cells
are ordered by `i`, then `j` (row-major upper triangle); full cells
row-major. Attribute `"cells"`: a data frame with the 1-based bins `i`
and `j` of each cell. The default upper triangle has 1891 cells.

## Details

Each anchor's grid has `n = 2 * radius / binsize + 1` bins per axis, the
anchor's center in the middle bin: bin `k` (0-based) covers
`[center - radius - binsize %/% 2 + k * binsize, ... + binsize)` on both
axes. Bins stay on this grid at chromosome ends; nothing lies outside
the genome. A point `(x, y)` goes to the cell of the bins holding `x`
(first axis) and `y` (second axis). Empty cells, missing chromosome
pairs and NaN values contribute 0. Duplicated and overlapping anchors
each get all their points.

## See also

[`gextract`](https://tanaylab.github.io/misha/reference/gextract.md),
[`gvtrack.create`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)

## Examples

``` r

gdb.init_examples()
contacts <- tempfile()
write.table(data.frame(
    chrom1 = "chr1", start1 = c(100200, 99100, 150300), end1 = c(100201, 99101, 150301),
    chrom2 = "chr1", start2 = c(101500, 100700, 150400), end2 = c(101501, 100701, 150401),
    value = c(1, 2, 5)
), contacts, sep = "\t", quote = FALSE, row.names = FALSE)
gtrack.2d.import("example_contacts", "", contacts)
anchors <- gintervals(1, c(100000, 150000), c(100001, 150001))
p <- gpileup("example_contacts", anchors, binsize = 1000, radius = 2000)
dim(p)
#> [1]  2 15  1
head(attr(p, "cells"))
#>   i j
#> 1 1 1
#> 2 1 2
#> 3 1 3
#> 4 1 4
#> 5 1 5
#> 6 2 2
gtrack.rm("example_contacts", force = TRUE)
```
