# Sequence edits from intervals

Make tables of sequence edits, one edit per interval, for the `edits`
argument of
[`gvtrack.create`](https://tanaylab.github.io/misha/reference/gvtrack.create.md):
write a sequence over an interval (`gseq.edit.implant`), insert one
before it (`gseq.edit.insert`), delete it (`gseq.edit.delete`), replace
it by a copy of another interval (`gseq.edit.transplant`), reverse
complement it (`gseq.edit.revcomp`) or shuffle it keeping its k-mer
counts (`gseq.edit.shuffle`). The functions only build the table; the
edits are applied by the virtual track.

## Usage

``` r
gseq.edit.implant(intervals, seqs, row = NULL)

gseq.edit.insert(intervals, seqs, row = NULL)

gseq.edit.delete(intervals, row = NULL)

gseq.edit.transplant(intervals, source, row = NULL)

gseq.edit.revcomp(intervals, row = NULL)

gseq.edit.shuffle(intervals, k = 2, seed = NULL, row = NULL)
```

## Arguments

- intervals:

  intervals (`chrom`, `start`, `end`), one edit per interval. Their
  other columns are copied to the result; a column named like a column
  of an edits table (`row`, `op`, `seq`, `k`, `seed`, `chrom_src`,
  `start_src`, `end_src`, `strand_src`) is an error.

- seqs:

  the sequences, one per interval, or one for all.

- row:

  `NULL`, or the 1-based output row of each edit (one number for all, or
  one per interval).

- source:

  intervals to copy (`chrom`, `start`, `end` and an optional `strand`),
  one per interval, or one for all.

- k:

  length of the k-mers whose counts the shuffle keeps.

- seed:

  a whole number from 0 to 2^53 - 1 seeding the shuffles of this call,
  or `NULL`: the table then has `seed` -1 and the virtual track draws
  its own seed.

## Value

A data frame with one edit per row: `chrom` (or `row`), `start`, `end`,
`op`, the columns of the edit kind and the other columns of `intervals`.
`op` is "seq" for implant, insert and delete (with a `seq` column, empty
for a deletion), "copy" for transplant (with `chrom_src`, `start_src`,
`end_src` and `strand_src`, 1 or -1), "revcomp" for revcomp (no other
column), and "shuffle" for shuffle (with `k` and `seed`).

## Details

The result addresses each edit by chromosome (a `chrom` column): the
edit applies wherever the edited interval falls. With `row`, it
addresses the edits by output row instead (a `row` column in place of
`chrom`): `row` is the 1-based row of the iterator intervals of a query
that the edit applies to, and `start` and `end` stay chromosome
coordinates. Rows are 1-based as `intervalID` is; PyMisha's `row` is
0-based.

`gseq.edit.implant` writes each sequence over its interval, whose length
must be the length of the sequence; the length of the window does not
change. `gseq.edit.insert` inserts each sequence before the `start` of
its interval (the `end` is not used and is set to `start`).
`gseq.edit.delete` deletes each interval. `gseq.edit.transplant`
replaces each interval by a copy of a `source` interval of the current
genome; a source on the minus strand (`strand` -1 or "-") is copied
reverse complemented, and a source of another length than the interval
changes the length. `gseq.edit.revcomp` reverse complements each
interval in place. `gseq.edit.shuffle` records a shuffle of each
interval that keeps its k-mer counts: `k = 1` permutes the bases,
`k = 2` keeps the dinucleotide counts. The shuffle itself is drawn when
the edit is applied, with
[`gseq.shuffle`](https://tanaylab.github.io/misha/reference/gseq.shuffle.md).

Sequences are written and inserted on the plus strand: a `strand` column
of `intervals` is carried to the result and not interpreted. To write a
motif in the orientation of each site, give `seqs` so, e.g.
`ifelse(sites$strand == -1, grevcomp(motif), motif)`.

Join edits of different kinds with
[`dplyr::bind_rows`](https://dplyr.tidyverse.org/reference/bind_rows.html)
(which fills the columns one kind lacks with `NA`).

## See also

[`gvtrack.create`](https://tanaylab.github.io/misha/reference/gvtrack.create.md),
[`gintervals.repeat`](https://tanaylab.github.io/misha/reference/gintervals.repeat.md)
for several edited copies of each interval,
[`gseq.shuffle`](https://tanaylab.github.io/misha/reference/gseq.shuffle.md),
[`ggenome.implant`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
and
[`ggenome.transplant`](https://tanaylab.github.io/misha/reference/ggenome.transplant.md),
which write the edits into a genome FASTA.

## Examples

``` r

gdb.init_examples()
gseq.edit.implant(gintervals(1, c(100, 250), c(107, 257)), "TGACTCA")
#>   chrom start end  op     seq
#> 1  chr1   100 107 seq TGACTCA
#> 2  chr1   250 257 seq TGACTCA
gseq.edit.insert(gintervals(1, 120, 130), "ACGT")
#>   chrom start end  op  seq
#> 1  chr1   120 120 seq ACGT
gseq.edit.delete(gintervals(1, c(100, 300), c(110, 320)))
#>   chrom start end  op seq
#> 1  chr1   100 110 seq    
#> 2  chr1   300 320 seq    
gseq.edit.transplant(gintervals(1, 100, 120), gintervals(2, 5000, 5020))
#>   chrom start end   op chrom_src start_src end_src strand_src
#> 1  chr1   100 120 copy      chr2      5000    5020          1
gseq.edit.revcomp(gintervals(1, 100, 120))
#>   chrom start end      op
#> 1  chr1   100 120 revcomp
gseq.edit.shuffle(gintervals(1, c(100, 300), c(120, 320)), k = 2, seed = 60427)
#>   chrom start end      op k  seed
#> 1  chr1   100 120 shuffle 2 60427
#> 2  chr1   300 320 shuffle 2 60427

# by output row: edits of the rows of a library of repeated intervals
lib <- gintervals.repeat(gintervals(1, c(1000, 5000), c(1200, 5200)), 3)
gseq.edit.shuffle(
    transform(lib, start = start + 50, end = start + 70),
    seed = 60427, row = seq_len(nrow(lib))
)
#>   row start  end      op k  seed window
#> 1   1  1050 1070 shuffle 2 60427      1
#> 2   2  1050 1070 shuffle 2 60427      1
#> 3   3  1050 1070 shuffle 2 60427      1
#> 4   4  5050 5070 shuffle 2 60427      2
#> 5   5  5050 5070 shuffle 2 60427      2
#> 6   6  5050 5070 shuffle 2 60427      2
```
