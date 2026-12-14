# Creates 'Dense' tracks one chromosome at a time

Returns a writer that creates one or more 'Dense' tracks from values
given one chromosome at a time, such as the predictions of a model with
one column per output. Only the chromosome being written is held in
memory.

## Usage

``` r
gtrack.writer(
  tracks = NULL,
  binsize = NULL,
  description = "",
  overwrite = FALSE,
  attrs = NULL
)
```

## Arguments

- tracks:

  names of the tracks to create

- binsize:

  bin size of the tracks

- description:

  a character string description, set on every track

- overwrite:

  if `TRUE`, existing tracks are replaced when the writer is closed;
  otherwise an existing track is an error

- attrs:

  attributes to set on the tracks: a named list (or named vector) of
  attribute values. A value that is a named vector or list is looked up
  by track name, so each track can get its own value. `NULL` and `NA`
  values are skipped.

## Value

A writer: an environment of class `gtrack.writer` with the functions
`write`, `close` and `abort`.

## Details

The writer has three functions:

- `write(chrom, starts, ends, values)`:

  writes one chromosome of every track. 'starts' and 'ends' are the
  intervals the values cover; they need not follow the bins of the
  tracks: each bin gets what
  [`gtrack.create_dense`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md)
  gives it for these intervals and values (the mean of the values
  weighted by their overlap with the bin, `NaN` where no value covers
  it). 'values' has a row per interval and a column per track, in the
  order of 'tracks'; a writer of one track also takes a vector. `NaN`
  and `NA` are missing values; infinite values are written as missing
  values. An interval whose start is greater than its end is an error.
  An interval that runs past the end of the chromosome is clipped to it,
  and an empty one (zero length, or wholly past the end) is dropped.
  Chromosome aliases are resolved (`1` for `chr1`); a chromosome the
  database does not have is skipped with a warning. Writing a chromosome
  twice is an error.

- `close(attrs = NULL)`:

  creates the tracks. A chromosome that was never written is all `NaN`.
  'attrs' are added to (and override) the attributes given to
  `gtrack.writer`, for values computed while writing. All the tracks
  appear together, or none of them if `close` fails.

- `abort()`:

  discards what was written; no track is created and the tracks that
  were to be overwritten are left as they were. It does nothing once the
  writer is closed or aborted, so it can be registered with `on.exit` as
  soon as the writer is made (see the examples), to leave nothing behind
  when the code that writes fails.

`write` and `close` work only while the database the writer was created
in is the working one: after
[`gsetroot`](https://tanaylab.github.io/misha/reference/gdb.init.md) to
another database they stop with an error and keep what was written, so
that the writer can be closed once its database is set again.

The track names are relative to the directory
([`gdir.cd`](https://tanaylab.github.io/misha/reference/gdir.cd.md)) the
writer was created in, whatever the working directory is when `write`,
`close` or `abort` run. If that directory is removed, only `abort`
works; if it was renamed, `abort` cannot find the hidden directory the
tracks are written into (see below) and warns, naming it.

`write`, `close` and `abort` work only in the process that created the
writer: called from another process, such as a process forked by
[`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html), they
stop with an error, since what that process writes would be lost. A
forked process that ends, or garbage collects its copy of the writer,
leaves what was written as it is.

The data files of a track are those
[`gtrack.create_dense`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md)
writes for the same intervals and values. The attributes are those
[`gtrack.import`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
sets (`created.by`, `created.date`, `created.user` and `description`)
and 'attrs'; unlike `gtrack.create_dense`, the writer does not set the
`type` and `binsize` attributes
([`gtrack.info`](https://tanaylab.github.io/misha/reference/gtrack.info.md)
reads both from the track itself).

The tracks are written into hidden directories next to the tracks they
will become, and renamed into place by `close`. A writer that is neither
closed nor aborted leaves them behind until it is garbage collected or
the session ends. Directories left by a process that is gone (on the
same host) or older than a day are removed by
[`gdb.init`](https://tanaylab.github.io/misha/reference/gdb.init.md)
when they are in the top-level tracks directory, and by the next track
created in their directory otherwise.

With `overwrite = TRUE` a track that is replaced is kept under a hidden
name until the new one is in place; if the process is killed at that
moment, the next writer of that track puts the old one back.

The writer checks its track names and renames its tracks into place
under a lock on the tracks directory (a hidden file,
`.pymisha-publish.lock`, that PyMisha locks too), which
[`gintervals.save`](https://tanaylab.github.io/misha/reference/gintervals.save.md)
takes as well: a writer or a save of another process waits for it, up to
60 seconds, and then finds the names this one published taken. The lock
is held for the checks and the renames only; the tracks are completed
(chromosomes that were not written, attributes, the indexed format)
before it is taken. A `close` that does not get the lock, because
another process holds it for longer or because it was called by code
that runs inside another publication of this process, fails and leaves
the writer open: call `close` again, or `abort`. A writer that fails
while publishing removes only the tracks it renamed into place and puts
the old ones back; an old track that cannot be put back stays under its
hidden name, which the error gives.

The lock is taken with `flock`. On a file system mounted with locks
local to each host (NFS with `local_lock=flock` or `nolock`) processes
on different hosts do not exclude each other.

On an indexed database the tracks are written in the indexed format.

## See also

[`gtrack.create_dense`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md),
[`gtrack.import_parquet`](https://tanaylab.github.io/misha/reference/gtrack.import_parquet.md)

## Examples

``` r

gdb.init_examples()

write_predictions <- function() {
    w <- gtrack.writer(c("pred_a", "pred_b"), binsize = 1000)
    # nothing is left behind if anything below fails
    on.exit(w$abort())
    for (chrom in c("chr1", "chr2")) {
        starts <- seq(0, 499000, by = 1000)
        preds <- matrix(runif(2 * length(starts)), ncol = 2)
        w$write(chrom, starts, starts + 1000, preds)
    }
    w$close(attrs = list(model = "example"))
}
write_predictions()
gextract(c("pred_a", "pred_b"), gintervals(1, 0, 5000))
#>   chrom start  end     pred_a    pred_b intervalID
#> 1  chr1     0 1000 0.91475439 0.8038538          1
#> 2  chr1  1000 2000 0.91032732 0.4778002          1
#> 3  chr1  2000 3000 0.84310418 0.8106928          1
#> 4  chr1  3000 4000 0.04923157 0.3609687          1
#> 5  chr1  4000 5000 0.13522133 0.3439661          1
gtrack.rm("pred_a", force = TRUE)
gtrack.rm("pred_b", force = TRUE)
```
