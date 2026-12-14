# Write a self-contained database holding part of the current one

Writes a new database with the chosen tracks and interval sets, and the
sequence and `chrom_sizes.txt` of the chosen chromosomes. It is in the
format of the current database (indexed or per-chromosome), opens with
[`gdb.init`](https://tanaylab.github.io/misha/reference/gdb.init.md),
and depends on nothing outside its directory, so it can be copied to a
machine that cannot see the source. The current database is only read
and stays the current one.

## Usage

``` r
gdb.subset(
  path,
  tracks = NULL,
  intervals = NULL,
  chroms = NULL,
  link = FALSE,
  verbose = TRUE
)
```

## Arguments

- path:

  Root directory of the new database. It must not exist, or be an empty
  directory.

- tracks:

  Track names, or shell-style patterns matched against the full names
  (e.g. `"atac.*"`, see
  [`glob2rx`](https://rdrr.io/r/utils/glob2rx.html)). A track of a
  loaded dataset is copied into the new database's own `tracks/`. `NULL`
  (default): no tracks.

- intervals:

  Names or patterns of interval sets, as `tracks`. `NULL` (default):
  none.

- chroms:

  Chromosomes to keep (with or without the "chr" prefix). They keep the
  order they have in the current database. `NULL` (default): all of
  them.

- link:

  If `TRUE`, files that are copied unchanged are hard linked instead of
  copied, where source and destination are on one filesystem. A linked
  file is shared with the source database: do not modify the subset
  then.

- verbose:

  If `TRUE`, reports what was written and its size.

## Value

The absolute path of the new database (invisibly).

## Details

With all chromosomes kept, every track and interval set is copied file
by file, whatever its type. With `chroms`, a track in the per-chromosome
format gets the files of the kept chromosomes; an indexed track
(`track.idx`) is written again for the chromosomes of the new database
([`gtrack.copy`](https://tanaylab.github.io/misha/reference/gtrack.copy.md));
an interval set is loaded, filtered and saved (a big set may then be
saved in another form). Dense, Sparse and Array tracks are supported
with `chroms`; 2D tracks are not. Virtual tracks are not tracks of the
database and are not copied.

A call that fails (a name or pattern that matches nothing, an unknown
chromosome, a 2D track asked for with `chroms`, a track or interval set
with nothing on the kept chromosomes) leaves nothing at `path`.

## See also

[`gtrack.copy`](https://tanaylab.github.io/misha/reference/gtrack.copy.md),
[`gdb.create_linked`](https://tanaylab.github.io/misha/reference/gdb.create_linked.md),
[`gdb.init`](https://tanaylab.github.io/misha/reference/gdb.init.md),
[`gwith.db`](https://tanaylab.github.io/misha/reference/gwith.db.md)

## Examples

``` r

gdb.init_examples()
dest <- tempfile("subset")
gdb.subset(dest,
    tracks = c("dense_*", "sparse_track"), chroms = c("chr1", "chrX"),
    verbose = FALSE
)
gwith.db(dest, list(gtrack.ls(), gintervals.all()))
#> [[1]]
#> [1] "dense_track"  "sparse_track"
#> 
#> [[2]]
#>   chrom start   end
#> 1  chr1     0 5e+05
#> 2  chrX     0 2e+05
#> 
```
