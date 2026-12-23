# Evaluates code with another database as the current one

Makes `groot` the current database (as
[`gdb.init`](https://tanaylab.github.io/misha/reference/gdb.init.md)),
evaluates `code`, and puts the session back: it opens the previous
database again, so tracks and interval sets that `code` created or
removed in it are listed as they are, and restores its working
directory, loaded datasets and virtual tracks. This happens also when
`code` fails. A dataset that cannot be loaded again, or a working
directory that no longer exists, is left out with a warning (the working
directory is then the database's tracks directory). If `groot` is
already the current database, `code` is evaluated and nothing changes.

## Usage

``` r
gwith.db(groot, code)
```

## Arguments

- groot:

  the root directory of the database to use while `code` runs, or a
  FASTA file with its index (as
  [`gsetroot`](https://tanaylab.github.io/misha/reference/gdb.init.md))

- code:

  the code to evaluate

## Value

The value of `code`.

## See also

[`gdb.init`](https://tanaylab.github.io/misha/reference/gdb.init.md),
[`gwith.vtracks`](https://tanaylab.github.io/misha/reference/gwith.vtracks.md),
[`gdataset.load`](https://tanaylab.github.io/misha/reference/gdataset.load.md)

## Examples

``` r

gdb.init_examples()
other <- tempfile()
gdb.create_linked(other, parent = .misha$GROOT)
#> Created linked database at /tmp/RtmpGjYfOX/file1c3b2349c210 (linked to /tmp/RtmpGjYfOX/trackdb/test)
gwith.db(other, gtrack.ls())
#> NULL
gtrack.ls()
#> [1] "array_track"         "dense_track"         "rects_track"        
#> [4] "sparse_track"        "subdir.dense_track2"
```
