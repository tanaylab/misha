# Creates a track from a file of inter-genomic contacts

Creates a track from a file of inter-genomic contacts.

## Usage

``` r
gtrack.2d.import_contacts(
  track = NULL,
  description = NULL,
  contacts = NULL,
  fends = NULL,
  allow.duplicates = TRUE,
  min.mapq = 0
)
```

## Arguments

- track:

  track name

- description:

  a character string description

- contacts:

  vector of contacts files

- fends:

  name of fragment ends file, such as the '.fends' file of
  [`gdb.install_redb`](https://tanaylab.github.io/misha/reference/gdb.install_redb.md)

- allow.duplicates:

  if 'TRUE' duplicated contacts are allowed

- min.mapq:

  minimal mapping quality of an imported read pair of a '.pairs' file: a
  line is skipped unless both its 'mapq1' and 'mapq2' are at least
  'min.mapq'. 0 imports every line. Above 0, every file must be a
  '.pairs' file whose "#columns" line names 'mapq1' and 'mapq2'.

## Value

None.

## Details

This function creates a 'Points' (two-dimensional) track from contacts
files. If 'allow.duplicates' is 'TRUE' duplicated contacts are allowed
and summed up, otherwise an error is reported.

Contacts (coord1, coord2) within the same chromosome are automatically
doubled to include also '(coord2, coord1)' unless 'coord1' equals to
'coord2'.

Contacts may come in one or more files.

Chromosome names (in the contacts file, or in the fragment ends file if
'fends' is given) are matched as in
[`gtrack.import`](https://tanaylab.github.io/misha/reference/gtrack.import.md):
through the chromosome alias chain, with the contacts on other
chromosomes skipped and their names reported. If no name matches, or no
contact is left to import, the function fails and no track is created.

If 'gmultitasking' is on (the default), the input files are read by
several processes in parallel, each process reading a contiguous subset
of the files and of the parts of the '.pairs' files, and the chromosome
pairs are then written in parallel, one pair per process at a time. A
single "intervals-value" file is read by one process, so split a large
input into several files to read it in parallel. The number of processes
is bounded by 'gmax.processes'. The resulting track is identical to the
one created with 'gmultitasking' off. A pair is started only when its
estimated memory, added to that of the pairs being written, stays within
'gmax.mem.usage'. Larger pairs are taken first, but a smaller pair that
fits may start while a larger one waits, and a pair estimated above
'gmax.mem.usage' is written alone. A pair with at least 4 x
'gmax.data.size' contacts (2 x for a chromosome with itself, whose
contacts are stored mirrored) is written in parts and estimated by its
largest part, so lowering 'gmax.data.size' lets more pairs be written at
once. Lower 'gmax.mem.usage' to use less memory. Reading the input is
not covered by the estimate.

If 'fends' is 'NULL' each contacts file is either a '.pairs' file (see
below) or in "intervals-value" tab-separated format. An
"intervals-value" file starts with a header defining the column names.
The first 6 columns must have the following names: 'chrom1', 'start1',
'end1', 'chrom2', 'start2', 'end2'. The last column is designated for
the value and it may have an arbitrary name. The header is followed by a
list of intervals and a value for each interval. An interval of form
(chrom1, start1, end1, chrom2, start2, end2) is added as a point (X, Y)
to the resulted track where X = (start1 + end1) / 2 and Y = (start2 +
end2) / 2.

One can see an example of "intervals-value" format by running 'gextract'
function on a 2D track with a 'file' parameter set to the name of the
file.

A file whose first line starts with "## pairs format" is read as a
'.pairs' file of the 4DN pairs format (as pairtools and the 4DN portal
write them), plain, gzipped or bgzipped. Its header lines start with
'#', and its "#columns" line names the columns, among them 'chrom1',
'pos1', 'chrom2' and 'pos2' ('chr1' and 'chr2' in the specification's
own naming); without a "#columns" line they are columns 2 - 5, the
positions the specification reserves for them. Each line is one contact
of value 1 at (pos1 - 1, pos2 - 1): 'pos' is 1-based (the 5' end of the
read in the files of pairtools), so the strand columns are not read, and
the track is the one that importing the same lines as 1 bp intervals
\[pos - 1, pos) of value 1 in "intervals-value" format gives. A line
with "!" as a chromosome (an unmapped read, as pairtools writes it) is
skipped. If the "#columns" line names a 'pair_type' column, the lines
whose 'pair_type' is exactly "DD" (the duplicates that 'pairtools dedup
–mark-dups' keeps in the file) are skipped and a message gives their
number. 'min.mapq' skips the lines whose 'mapq1' or 'mapq2' is below it.
A chromosome whose size in a "#chromsize" line differs from the
database's is reported with a warning. A plain or bgzipped '.pairs' file
is read in parts of about 32 MB, so that one file is read by several
processes; a gzipped file that is not bgzipped is read by one process. A
bgzipped file must end with the BGZF end-of-file block, and every block
is checked against its CRC32, so that a truncated file is an error.

If 'fends' is not 'NULL' the contacts files are either all '.pairs'
files, whose reads are assigned to fragment ends (see the section
below), or all in "fends-value" tab-separated format. A "fends-value"
file should start with a header containing at least 3 column names
'fend1', 'fend2' and 'count' in arbitrary order followed by lines each
defining a contact between two fragment ends.

|        |         |                                   |
|--------|---------|-----------------------------------|
| COLUMN | VALUE   | DESCRIPTION                       |
| fend1  | Integer | ID of the first fragment end      |
| fend2  | Integer | ID of the second fragment end     |
| count  | Numeric | Value associated with the contact |

A fragment ends file is also in tab-separated format. It should start
with a header containing at least 3 column names 'fend', 'chr' and
'coord' in arbitrary order followed by lines each defining a single
fragment end.

|  |  |  |
|----|----|----|
| COLUMN | VALUE | DESCRIPTION |
| fend | Unique integer | ID of the fragment end |
| chr | Chromosome name | Can be specified with or without "chr" prefix, like: "X" or "chrX" |
| coord | Integer | Coordinate |

'description' is added as a track attribute.

Note: temporary files are created in the directory of the track during
the run of the function. A few of them need to be kept simultaneously
open. If the number of chromosomes and / or contacts is particularly
high, a few thousands files might be needed to be opened simultaneously.
Some operating systems limit the number of open files per user, in which
case the function might fail with "Too many open files" or similar
error. The workaround could be:

1\. Increase the limit of simultaneously opened files (the way varies
depending on your operating system). 2. Increase the value of
'gmax.data.size' option. Higher values of 'gmax.data.size' option will
increased memory usage of the function but create fewer temporary files.

## Fragment ends of '.pairs' files

With 'fends', each read of a '.pairs' file is assigned to an end of a
restriction fragment, and a read pair is one contact of value 1 between
the two fragment ends. The rule is that of the script 'sampair2adj.pl'
of the lab's older Hi-C pipelines, so that new tracks can be used
together with the tracks made from its output:

- In the 'fends' file, fends 2f and 2f + 1 are the first and the last
  base of fragment f, as
  [`gdb.install_redb`](https://tanaylab.github.io/misha/reference/gdb.install_redb.md)
  writes them; a fend without the other one, or fragments that overlap,
  are an error. Fragments shorter than 15 bp are left out.

- The position tested lies about 20 bp into the read: pos + 20 for a '+'
  read, pos - 19 for a '-' read. It is compared, in bins of 10 bp, with
  the points 10 bp inside the two ends of each fragment. The read
  belongs to the fragment of the nearest point; if two are equally near,
  to that of the higher coordinate.

- A '+' read is assigned to the last base of its fragment, a '-' read to
  the first: the end that the read points to.

- A pair is dropped if one of its reads is 500 bins (about 5 kb) or more
  from the nearest point, or if both reads are in one fragment. Pairs of
  neighbouring fragments are kept.

A read past the last site of a chromosome, or in a fragment that is not
in the file, is therefore assigned to a fragment up to about 5 kb away.
The strands are read from the 'strand1' and 'strand2' columns, or from
columns 6 and 7 without a "#columns" line. A message gives the numbers
of the pairs imported and dropped.

The track differs from that of the script's output in these points. The
script counts pairs with the same positions and strands once; here only
the lines marked as duplicates (see above) are left out, so remove or
mark the duplicates first (with 'pairtools dedup'). It takes only reads
with a MAPQ of 38 or more by default, 'min.mapq' is 0. It places the end
of a read with soft-clipped bases or indels up to that many bp off, and
it leaves out the last pair when the two reads are in two SAM files.

## See also

[`gtrack.2d.import`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md),
[`gtrack.rm`](https://tanaylab.github.io/misha/reference/gtrack.rm.md),
[`gtrack.info`](https://tanaylab.github.io/misha/reference/gtrack.info.md),
[`gdir.create`](https://tanaylab.github.io/misha/reference/gdir.create.md)

## Examples

``` r
if (FALSE) { # \dontrun{
gtrack.2d.import_contacts("hic", "Hi-C contacts", "sample.pairs.gz", min.mapq = 30)

# contacts between restriction fragment ends
gdb.install_redb("/data/mm39", "GATC")
gtrack.2d.import_contacts("hic_fends", "Hi-C contacts", "sample.pairs.gz",
    fends = "/data/mm39/seq/redb/GATC.fends", min.mapq = 30
)
} # }
```
