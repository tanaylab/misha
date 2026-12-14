---
name: using-misha
description: Read BEFORE writing, reviewing, or debugging any misha (R) genomic analysis code. Triggers - 'misha', library(misha), gintervals, gextract, gscreen, gdist, gtrack.create, gtrack.import, gvtrack.create, 'Hi-C pile-up', 'import a track into misha', 'set up a misha genome', 'convert bigwig to misha', 'annotate intervals', 'what's the misha way to...', 'install misha', 'set up misha', 'get hg38 / mm10 in misha'. Many misha calls look right and are silently wrong; load this skill first, even for short snippets.
---

# using-misha

Before writing or reviewing misha code, read the misha agent guides in full. They are not installed with the R package; they ship with this skill, two directories above this file (`../../`). Read them with `cat` or a file read, not a summarizing fetch: a summary can drop the "Avoid:" blocks that carry the hard rules.

Mandatory on every misha task:

- `../../misha-core.md` - concepts, bootstrap, and the everyday recipes (intervals, annotation, distance, extract, vtracks, gscreen, gdist, gtrack.create). Read this first.
- `../../misha-anti-patterns.md` - silent pitfalls, cross-referenced from core. Read it with core.

Load on demand:

- `../../misha-advanced.md` - 2D / Hi-C pile-ups, insulation, sequence and PWM tracks, bulk import and export, new genomes, cross-species.
- the `importing-tracks` skill - choosing a `gtrack.*import*` function and checking the result.

How to apply:

- When a recipe has an "Avoid:" block, treat it as a hard rule.
- If a call you are about to write is not covered by a recipe in core, check `misha-anti-patterns.md` before using the obvious form.
- The guides follow the latest misha release (this plugin's copy is as of its last update). If the project uses an older misha (`packageVersion("misha")`), check the package `NEWS.md` before applying a recipe.

## Installing misha and a genome

When misha is missing (`Rscript -e 'library(misha)'` fails) or the user asks to set it up:

```r
install.packages("misha")                 # CRAN
# or: conda install -c aviezerl r-misha   (in the project's conda env)
# development version: remotes::install_github("tanaylab/misha")
```

Check it, and get a database to work in:

```r
library(misha)
packageVersion("misha")

gdb.init_examples()                          # small bundled database: nothing to download, good for a first try
gdb.create_genome("hg38", path = "/data/genomes")  # download a prebuilt mm9, mm10, mm39, hg19 or hg38, and open it
gsetroot("/data/genomes/hg38")               # later sessions: open it by path
misha.ext::gset_genome("hg38")              # lab setups: open a genome by name from .misha.yaml
```

`gdb.create_genome` downloads a whole genome database: ask the user where to put it before running it. For other assemblies, `gdb.build_genome` builds a database from a recipe (`gdb.list_genomes()` lists them), and `gdb.create` from local FASTA files; see `../../misha-advanced.md`.

When only sequence is needed (motif scans, one-hot inputs), `gsetroot("genome.fa")` on an uncompressed FASTA with its `.fai` opens it as a read-only genome, with no database to build (see `../../misha-core.md` §2). To give someone part of a database, `gdb.subset` writes a self-contained one.

