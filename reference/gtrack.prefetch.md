# Reads the files of tracks into the page cache

Reads the files of tracks ahead of their use, so that later reads are
served from memory.

## Usage

``` r
gtrack.prefetch(tracks = NULL, intervals = NULL, threads = 32)
```

## Arguments

- tracks:

  track names: Dense, Sparse, Array and 2D tracks, per-chromosome or
  indexed

- intervals:

  `NULL` (every file of the tracks), or intervals or the name of an
  intervals set that limit the reading

- threads:

  the number of files or parts of files read at once; on a network file
  system more threads read faster, up to tens

## Value

The number of bytes read.

## Details

A track file that is not in the operating system's page cache is read
from the disk or the file server when a function first needs it, a few
pages at a time. On a network file system this costs milliseconds per
access, and a scan along whole chromosomes, or of windows at scattered
positions, then waits on the file server for most of its time. This
function reads the files in large reads by several threads at once. The
page cache belongs to the machine: what is read here serves every
process on it (multitasking workers, other sessions) until the system
needs the memory, and nothing on other machines. The function holds no
data itself.

With `intervals`, a Dense track is read in the bins the intervals
overlap (rounded out to blocks of 4 MB of its file), Sparse and Array
tracks in the chromosomes the intervals touch, and a 2D track in the
chromosome pairs of 2D intervals, or in every pair of the chromosomes of
1D intervals.

## See also

[`gtrack.info`](https://tanaylab.github.io/misha/reference/gtrack.info.md),
[`gdb.subset`](https://tanaylab.github.io/misha/reference/gdb.subset.md)

## Examples

``` r

gdb.init_examples()
gtrack.prefetch(c("dense_track", "sparse_track"))
#> [1] 112024
gtrack.prefetch("dense_track", gintervals(1, 0, 10000))
#> [1] 40004
```
