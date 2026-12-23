# Create the restriction fragment files and tracks of a genome

Finds the sites of a restriction enzyme in the genome of a database and
writes its fragments and fragment ends ("fends") as the text files and
tracks that umi4cPackage, schic2, the map3c pipeline and the `fends`
argument of
[`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
read. It replaces `gtrack.create_redb_tracks` of umi4cPackage and its
Perl scripts, and needs no FASTA files, chromosome key or configuration
file. The files are the same, byte for byte, as those the scripts write
for the same chromosomes in the same order.

## Usage

``` r
gdb.install_redb(
  groot,
  re_seq,
  mapab_track = NULL,
  redb_dir = NULL,
  overwrite = FALSE
)
```

## Arguments

- groot:

  Path to an existing misha database, or a FASTA file; it becomes the
  current database.

- re_seq:

  Recognition sequence of the enzyme, such as `"GATC"` (DpnII, MboI),
  `"AAGCTT"` (HindIII) or `"CATG"` (NlaIII): 4 or more of the bases A,
  C, G and T, in any case, that are their own reverse complement. IUPAC
  codes and several enzymes at once are not supported.

- mapab_track:

  Mappability track, or a track expression, whose value for a fragment
  (the average, for a track) is the mappability of the fragment; or a
  number to give to all fragments. With `NULL` the `_map` files and
  tracks are not created; umi4cPackage needs them.

- redb_dir:

  Directory for the text files, created if it does not exist. `NULL` is
  `seq/redb` in the database, which is an error when `seq` is a link
  into another database
  ([`gdb.create_linked`](https://tanaylab.github.io/misha/reference/gdb.create_linked.md)).

- overwrite:

  If `TRUE`, existing files and tracks of the enzyme are replaced;
  otherwise they are an error. Without `mapab_track`, existing `_map`
  files and tracks stay as they are.

## Value

The number of fragments (invisibly).

## Fragments

The sites on a chromosome cut it into fragments. With `p` and `q` the
positions (from 0) of two consecutive sites, the fragment is
`[p + 2, q + 2)`; the first fragment of a chromosome starts at 2. The
files keep the conventions of the old scripts, which programs that read
them expect:

- The cut is always taken 2 bases into the site, whatever the enzyme.

- The length and the GC content of a fragment are those of the bases
  from site to site, `[p, q)`.

- Ids count from 0 over the whole genome, in the order of the
  chromosomes in the database, and every site uses one. A fragment of 10
  Mb or more (such as one that spans a centromere) is left out, and its
  id is not used again.

- The bases after the last site of a chromosome are not in any fragment.

Fend ids have a meaning only together with the `.fends` file of the same
run: contacts that name fends by the ids of another file, made from
another chromosome order for example, must be imported with that file.

## Files

For the enzyme GATC, tab-separated, in `redb_dir`:

|  |  |  |
|----|----|----|
| **File** | **Header** | **Columns** |
| `GATC.frags` | no | fragment id, chromosome, start, end |
| `GATC.fends` | yes | fend, chr, coord: the fends `2 * id`, at the start of the fragment, and `2 * id + 1`, at its last base |
| `GATC.frags_cont` | no | as `GATC.frags`, and the number of A, C, G and T bases |
| `GATC_flen` | yes | chrom, start, end, length |
| `GATC_gc` | yes | chrom, start, end, GC content (three digits, rounded down) |
| `GATC_map` | yes | chrom, start, end, mappability |
| `feGATC_flen` | **no** | as `GATC_flen`, for the first and the last base of each fragment |
| `feGATC_gc`, `feGATC_map` | yes | the same for `GATC_gc` and `GATC_map` |

The chromosomes are written without a leading `chr` in `GATC.frags`,
`GATC.fends` and `GATC.frags_cont`, and as the database names them in
the others.

The Sparse tracks `redb.GATC_flen`, `redb.GATC_gc`, `redb.GATC_map`,
`redb.feGATC_flen`, `redb.feGATC_gc` and `redb.feGATC_map` hold the
values of the files of these names.

A fragment without a mappability value has `nan` in the `_map` files and
NaN in the `_map` tracks.

All files and tracks are put in place together at the end: if the
function fails or is interrupted, the database is as it was before.

A FASTA file as `groot` (see
[`gdb.init`](https://tanaylab.github.io/misha/reference/gdb.init.md))
has no tracks directory and is not written to: `redb_dir` is required,
only the text files are written, and a warning says that there are no
tracks. When the sequence of a chromosome is shorter than
`chrom_sizes.txt` says, a warning says so and the fragments are those of
the sequence.

## See also

[`gtrack.2d.import_contacts`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md),
[`gdb.install_gc_track`](https://tanaylab.github.io/misha/reference/gdb.install_gc_track.md),
[`gdb.build_genome`](https://tanaylab.github.io/misha/reference/gdb.build_genome.md)

## Examples

``` r
if (FALSE) { # \dontrun{
gdb.install_redb("/data/mm39", "GATC", mapab_track = "mapab.umap_k50")
gextract("redb.GATC_flen", gintervals("chr1", 0, 1e7))
} # }
```
