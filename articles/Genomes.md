# Genomes

``` r

library(misha)
```

## Create a `misha` database from UCSC

The easiest way to create a `misha` database is to use the
`gdb.create_genome` function:

``` r

gdb.create_genome("hg19") # creates a database for the hg19 genome
gdb.create_genome("hg38") # creates a database for the hg38 genome
gdb.create_genome("mm10") # creates a database for the mm10 genome
gdb.create_genome("mm9") # creates a database for the mm9 genome
gdb.create_genome("mm39") # creates a database for the mm39 genome
```

However, if you need to create a database for a genome that is not
supported by `gdb.create_genome`, or if you want to make sure that the
database is created from the latest version of the genome in ucsc, you
can create it manually using the commands below.

### hg19

In order to create a misha database for *hg19* genome, run the following
commands (assuming *“hg19”* is your new data base path):

``` r

ftp <- "ftp://hgdownload.soe.ucsc.edu/goldenPath/hg19"
gdb.create(
    "hg19",
    paste(ftp, "chromosomes", paste0("chr", c(1:22, "X", "Y", "M"), ".fa.gz"), sep = "/"),
    paste(ftp, "database/knownGene.txt.gz", sep = "/"),
    paste(ftp, "database/kgXref.txt.gz", sep = "/"),
    c(
        "kgID", "mRNA", "spID", "spDisplayID", "geneSymbol",
        "refseq", "protAcc", "description", "rfamAcc",
        "tRnaName"
    )
)
gdb.init("hg19")
```

### hg38

In order to create a misha database for *hg38* genome, run the following
commands (assuming *“hg38”* is your new data base path):

``` r

ftp <- "ftp://hgdownload.soe.ucsc.edu/goldenPath/hg38"
gdb.create(
    "hg38",
    paste(ftp, "chromosomes", paste0("chr", c(1:22, "X", "Y", "M"), ".fa.gz"), sep = "/"),
    paste(ftp, "database/knownGene.txt.gz", sep = "/"),
    paste(ftp, "database/kgXref.txt.gz", sep = "/"),
    c(
        "kgID", "mRNA", "spID", "spDisplayID", "geneSymbol",
        "refseq", "protAcc", "description", "rfamAcc",
        "tRnaName"
    )
)
gdb.init("hg38")
```

### mm9

In order to create a misha database for *mm9* genome, run the following
commands (assuming *“mm9”* is your new data base path):

``` r

ftp <- "ftp://hgdownload.soe.ucsc.edu/goldenPath/mm9"
gdb.create(
    "mm9",
    paste(ftp, "chromosomes", paste0("chr", c(1:19, "X", "Y", "M"), ".fa.gz"), sep = "/"),
    paste(ftp, "database/knownGene.txt.gz", sep = "/"),
    paste(ftp, "database/kgXref.txt.gz", sep = "/"),
    c(
        "kgID", "mRNA", "spID", "spDisplayID", "geneSymbol",
        "refseq", "protAcc", "description"
    )
)
gdb.init("mm9")
```

### mm10

In order to create a misha database for *mm10* genome, run the following
commands (assuming *“mm10”* is your new data base path):

``` r

ftp <- "ftp://hgdownload.soe.ucsc.edu/goldenPath/mm10"
gdb.create(
    "mm10",
    paste(ftp, "chromosomes", paste0("chr", c(1:19, "X", "Y", "M"), ".fa.gz"), sep = "/"),
    paste(ftp, "database/knownGene.txt.gz", sep = "/"),
    paste(ftp, "database/kgXref.txt.gz", sep = "/"),
    c(
        "kgID", "mRNA", "spID", "spDisplayID", "geneSymbol",
        "refseq", "protAcc", "description", "rfamAcc",
        "tRnaName"
    )
)
gdb.init("mm10")
```

### mm39

In order to create a misha database for *mm39* genome, run the following
commands (assuming *“mm39”* is your new data base path):

``` r

ftp <- "ftp://hgdownload.soe.ucsc.edu/goldenPath/mm39"
gdb.create(
    "mm39",
    paste(ftp, "chromosomes", paste0("chr", c(1:19, "X", "Y", "M"), ".fa.gz"), sep = "/"),
    paste(ftp, "database/knownGene.txt.gz", sep = "/"),
    paste(ftp, "database/kgXref.txt.gz", sep = "/"),
    c(
        "kgID", "mRNA", "spID", "spDisplayID", "geneSymbol",
        "refseq", "protAcc", "description", "rfamAcc",
        "tRnaName"
    )
)
gdb.init("mm39")
```

### Building from UCSC mammal hubs (Zoonomia)

UCSC mammal hubs host 224 of the 241 Cactus / Zoonomia mammalian genomes
under a uniform per-species directory layout, including chromAlias,
repeat masker output, and one or more GTFs per species. Build a misha
groot from a hub assembly with:

``` r

# One-shot. Default sets = c("genes", "rmsk", "cgi", "cytoband"); cytoband and
# (often) cgi are skipped with a warning since hubs don't ship them.
gdb.build_genome("GCA_004023825.1",
    path   = "/genomes/arctic_fox",
    prefix = "intervs.global."
)
```

If you already have a private FASTA build for the same accession (or a
HAL- derived assembly) and just want to layer canonical annotations on
it:

``` r

gdb.install_intervals(
    groot  = "/genomes/my_private_assembly",
    source = list(source = "ucsc-hub", accession = "GCA_004023825.1"),
    sets   = c("genes", "rmsk"),
    prefix = "intervs.global."
)
```

If your groot was built with a different chromosome-naming scheme than
the hub uses (for example, Cactus-derived names), the hub’s
`chromAlias.txt` is consulted to translate annotation chroms into the
groot’s canonical names — strictly. The chosen alias column must contain
*every* groot chrom and *every* distinct chrom in the source file;
otherwise the install errors with a diagnostic per-column overlap table.

To convert hub GTFs the install needs UCSC’s `gtfToGenePred` binary (and
`gff3ToGenePred` for NCBI Datasets sources). On the first call the
package prompts for consent to download UCSC’s prebuilt binaries (~5 MB
each). To pre-install in non-interactive contexts:

``` r

gdb.install_gff3_converter()
gdb.install_gtf_converter()
```

The prebuilt binaries require glibc ≥ 2.34. On older systems
(e.g. CentOS 8) the download will succeed but the binary won’t run.
Workaround:

``` sh
conda install -c bioconda ucsc-gff3togenepred ucsc-gtftogenepred
```

Then point misha at the env’s binaries:

``` r

Sys.setenv(MISHA_GFF3_TO_GENEPRED = "/path/to/env/bin/gff3ToGenePred")
Sys.setenv(MISHA_GTF_TO_GENEPRED = "/path/to/env/bin/gtfToGenePred")
```

### Restriction fragments for a new genome

4C, UMI-4C and Hi-C pipelines that work with restriction fragments need
a list of the fragments of the genome and tracks of their length, GC
content and mappability.
[`gdb.install_redb()`](https://tanaylab.github.io/misha/reference/gdb.install_redb.md)
finds the sites of the enzyme in the sequence of a database and writes
both:

``` r

gdb.build_genome("mm39", path = "/genomes/mm39")

# DpnII or MboI (GATC); HindIII is AAGCTT and NlaIII is CATG
gdb.install_redb("/genomes/mm39", "GATC", mapab_track = "mapab.umap_k50")
```

This creates

- text files in `/genomes/mm39/seq/redb`: `GATC.frags`, `GATC.fends`,
  `GATC.frags_cont`, `GATC_flen`, `GATC_gc`, `GATC_map`, `feGATC_flen`,
  `feGATC_gc` and `feGATC_map`
- Sparse tracks: `redb.GATC_flen`, `redb.GATC_gc` and `redb.GATC_map`
  with a value per fragment, and `redb.feGATC_flen`, `redb.feGATC_gc`
  and `redb.feGATC_map` with the same values at the two ends of each
  fragment

They are what `gtrack.create_redb_tracks()` of umi4cPackage and its Perl
scripts write, without the per-chromosome FASTA files, the chromosome
key file and the configuration file these need.
[`?gdb.install_redb`](https://tanaylab.github.io/misha/reference/gdb.install_redb.md)
describes the columns.

`mapab_track` is a track or a track expression, and the mappability of a
fragment is its average over the fragment. umi4cPackage keeps the
fragment ends whose mappability is above its `TG3C.map_thresh` and needs
the `_map` tracks; its mappability goes from 0 to 5. To scale a track of
0 to 1, or to take the whole genome as mappable:

``` r

gdb.install_redb("/genomes/mm39", "GATC", mapab_track = "mapab.umap_k50 * 5")
gdb.install_redb("/genomes/mm39", "CATG", mapab_track = 5)
```

Without `mapab_track` the `_map` files and tracks are not created. [A
mappability track for a genome](#a-mappability-track-for-a-genome),
below, says how to get a track of 0 to 1 and what `* 5` makes of it.

Contacts between fragment ends are imported with the `.fends` file:

``` r

# contacts.adj: tab-separated columns fend1, fend2 and count
gtrack.2d.import_contacts("hic.my_sample", "My sample",
    contacts = "contacts.adj",
    fends = "/genomes/mm39/seq/redb/GATC.fends"
)
```

The numbers of the fragment ends follow the order of the chromosomes in
the database, so contacts must be imported with the `.fends` file their
numbers were taken from.

The enzyme must have one site of the bases A, C, G and T that is its own
reverse complement. Mixtures of enzymes and sites such as GANTC are not
supported.

### A mappability track for a genome

Mappability is a value between 0 and 1 for each base of a genome: how
much of the reads of length k that cover it have only one place to map
to. misha does not compute it. Human, mouse and a few other assemblies
have published files; for any other genome, an edited one included, a
program computes it from the FASTA file.

**Which k.** The length of the part of the read that is mapped to the
genome. A longer k makes more of the genome mappable: of the GATC
fragments of dm6, 82% are over 3 on the 0 to 5 scale with k = 36, 84%
with 50 and 87% with 100. If there is no file for your length, take the
nearest shorter one.

#### From a published file

[Umap](https://bismap.hoffmanlab.org) has files of hg19, hg38, mm9 and
mm10 for k = 24, 36, 50 and 100, at
`https://bismap.hoffmanlab.org/raw/<assembly>/k<k>.umap.<format>.gz`.
Take the “multi-read” mappability, the fraction of the k-mers over a
base that occur once in the genome, in one of two formats with the same
values: `wg` (WIG, 61 MB for mm10 and k = 50) or `bedgraph` (1.5 GB).
`bed` is another measure: whether at least one such k-mer covers the
base. The WIG files are also on
[Zenodo](https://zenodo.org/records/800645), under the GPL 2.0 license;
the paper to cite is [Karimzadeh et
al. 2018](https://doi.org/10.1093/nar/gky677).

``` r

options(timeout = 3600)
download.file("https://bismap.hoffmanlab.org/raw/mm10/k50.umap.wg.gz", "k50.umap.wg.gz")

gdb.init("/genomes/mm10")
gdir.create("mapab")
gtrack.import("mapab.umap_k50", "Umap multi-read mappability, k=50",
    "k50.umap.wg.gz",
    binsize = 10, defval = 0
)
```

- The import took 5 minutes. It unzips the file to R’s temporary
  directory, 10 GB for this one: if `/tmp` is small, set the environment
  variable `TMPDIR` before R starts.
- `defval = 0` is needed: the files leave out the bases whose value
  is 0. Without it these bins are NaN, which an average skips, so a
  fragment that is half unmappable looks fully mappable.
- The files cover only the assembled chromosomes. With `defval = 0`, the
  `_random` and `chrUn_` contigs get 0 throughout.
- T2T-CHM13 (hs1), mm39 and danRer11 have bigWig files only, linked from
  the same page; UCSC has
  [hg38](https://hgdownload.soe.ucsc.edu/gbdb/hg38/hoffmanMappability/)
  and
  [hs1](https://hgdownload.soe.ucsc.edu/gbdb/hs1/hoffmanMappability/) as
  bigWig.
  [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  reads them in the same way.

#### For any other genome

[GenMap](https://github.com/cpockrandt/genmap) counts, exactly and on
both strands, how many times the k-mer at each position occurs in the
genome, and gives 1 / count. It is no longer maintained, but version
1.3.0 installs from bioconda and runs:

``` bash
conda create -n genmap -c conda-forge -c bioconda genmap
```

``` r

gdb.init("/genomes/sacCer3")
gdb.export_fasta("genome.fa")
```

``` bash
genmap index -F genome.fa -I genome_idx
# writes genome_k50.bedgraph
genmap map -K 50 -E 0 -T 8 -I genome_idx -O genome_k50 -bg
```

``` r

gdir.create("mapab")
gtrack.import("mapab.genmap_k50_starts", "GenMap 1.3.0, k=50 e=0, at the start of the k-mer",
    "genome_k50.bedgraph",
    binsize = 10, defval = 0
)

# GenMap gives the value of a k-mer to the base where it starts. The mean over the
# k-mers that cover a base takes in the starts up to k - 1 = 49 bases before it.
gvtrack.create("covering", "mapab.genmap_k50_starts", "avg", sshift = -49)
gtrack.create("mapab.genmap_k50", "GenMap 1.3.0, k=50 e=0, average of the k-mers over a base",
    "covering",
    iterator = 10
)
```

| Genome | `genmap index` | `genmap map`, k = 50 | `gtrack.import` |
|----|----|----|----|
| sacCer3, 12 Mb | 2 s, 0.1 GB | 0.5 s with 8 threads, 0.1 GB | seconds |
| dm6, 144 Mb | 30 s, 1 GB | 10 s with 8 threads, 0.7 GB | 10 s |
| mm10, 2.7 Gb | 15 min, 28 GB | 4.5 min with 16 threads, 13 GB | 1.5 min |

`-T` is all the CPUs of the machine unless given. `-E 2` also counts
places with up to 2 mismatches, which is stricter and slower (68 seconds
instead of 10 for dm6). `defval = 0` is needed here too, for the k-mers
that contain an N and the last k - 1 bases of each chromosome.

[Newmap](https://github.com/hoffmangroup/newmap), by the group that made
Umap, is maintained and also on bioconda. It gives the same measure as
the Umap files (a k-mer that occurs twice counts 0, where GenMap gives
1/2), and needs no shift. It is much slower than GenMap: 10 minutes
instead of 40 seconds for dm6, with 8 threads.

``` bash
newmap index genome.fa
newmap search --num-threads=8 --search-range=50 --output-directory=genome_newmap genome.fa
newmap track --multi-read=genome_newmap_k50.wig 50 genome_newmap/*.unique.uint8
```

Import `genome_newmap_k50.wig` with `binsize = 10, defval = 0`.

#### The scale of umi4cPackage

umi4cPackage uses the fragment ends whose `redb.fe<RE>_map` is over
`TG3C.map_thresh`, which is 3. That scale is a count: the old pipeline
cut the genome into reads of 36 bases every 10 bp, mapped them back,
kept those that came back to their own place, extended them to 50 bp,
and counted them. At most 5 cover a base, so 5 is fully mappable, and
over 3 means that over 60% of the reads are. A track of 0 to 1 is
brought to it by `* 5`:

``` r

gdb.install_redb("/genomes/mm10", "GATC", mapab_track = "mapab.umap_k50 * 5")
```

The values are not those of the old tracks, but close. Against the 2016
mm10 track, over the 6.7 million GATC fragments:

| Track, `* 5` | Correlation | Fragments over 3 | On the other side of 3 than with the old track |
|----|----|----|----|
| the old track, not multiplied |  | 78.4% |  |
| GenMap, k = 36 | 0.995 | 78.6% | 1.1% |
| GenMap, k = 50 | 0.974 | 82.3% | 4.0% |
| Umap, k = 50 | 0.972 | 80.9% | 3.2% |
| Umap, k = 100 | 0.855 | 86.8% | 8.6% |

So take k = 36 to continue an analysis made with an old track. The
GenMap track with the values at the starts, without the shift, gives
2.1% instead of 1.1%.
