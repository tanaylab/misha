# Create the G or C track of a database from its sequence

Creates a Sparse track with one 1 bp interval of value 1 at every G or C
base (either case) and nothing elsewhere, as the `seq.G_or_C` track of
the Tanay lab databases: the `sum` of a window is its number of G and C
bases. Nothing is downloaded. The track takes 20 bytes per G or C base,
about 25 GB for hg38.

## Usage

``` r
gdb.install_gc_track(groot, track = "seq.G_or_C", overwrite = FALSE)
```

## Arguments

- groot:

  Path to an existing misha database; it becomes the current database.

- track:

  Name of the track to create.

- overwrite:

  If `TRUE`, an existing track of this name is replaced; otherwise it is
  an error.

## Value

The number of G and C bases, which is the number of intervals written
(invisibly).

## See also

[`gdb.build_genome`](https://tanaylab.github.io/misha/reference/gdb.build_genome.md),
[`gdb.install_intervals`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md),
[`gtrack.create_sparse`](https://tanaylab.github.io/misha/reference/gtrack.create_sparse.md)

## Examples

``` r
if (FALSE) { # \dontrun{
gdb.install_gc_track("/data/mm39")
gvtrack.create("gc", "seq.G_or_C", "sum")
} # }
```
