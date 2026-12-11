
<!-- README.md is generated from README.Rmd. Please edit that file -->

# misha

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/misha)](https://CRAN.R-project.org/package=misha)
[![R-CMD-check](https://github.com/tanaylab/misha/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tanaylab/misha/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

The `misha` package is a toolkit for analysis of genomic data. it
implements an efficient data structure for storing genomic data, and
provides a set of functions for data extraction, manipulation and
analysis.

## Use it from Claude Code or Codex

Install the misha plugin from inside your agent, then ask it for what you need in plain words: it installs misha, sets up a genome and writes the code, following the misha guides.

**Claude Code** (type in the session):

```
/plugin install misha --marketplace tanaylab/misha
/reload-plugins
```

(Before Claude Code 2.1.275: `/plugin marketplace add tanaylab/misha`, then `/plugin install misha@misha`.)

**Codex**: type `/plugins`, choose *Add marketplace*, enter `tanaylab/misha` and install `misha`. Or from a shell: `codex plugin marketplace add tanaylab/misha && codex plugin add misha@misha`. Start a new session to load it.

Then, for example:

> Install misha and open the example database.
>
> Get hg38 into /data/genomes and plot the GC content around TSSs.

The plugin's `using-misha` skill has the agent read the misha guides before it writes code; `importing-tracks` covers bringing bigWig, BED, BAM and other files in. More in [Using misha with an LLM agent](#using-misha-with-an-llm-agent).

## Installation

You can install the released version of misha from
[CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("misha")
```

Or from conda:

``` bash
conda install -c aviezerl r-misha
```

And the development version from GitHub with:

``` r
remotes::install_github("tanaylab/misha")
```

## Quick start

The package ships a small example database, so there is nothing to
download before the first query:

``` r
library(misha)
gdb.init_examples() # a tiny example genome, unpacked into tempdir()
gtrack.ls() # what is in it
#> [1] "array_track"         "dense_track"         "rects_track"        
#> [4] "sparse_track"        "subdir.dense_track2"
gextract("dense_track", gintervals(1, 0, 500), iterator = 100) # signal in 100 bp bins
#>   chrom start end dense_track intervalID
#> 1  chr1     0 100   0.1688889          1
#> 2  chr1   100 200   0.1700000          1
#> 3  chr1   200 300   0.1800000          1
#> 4  chr1   300 400   0.1600000          1
#> 5  chr1   400 500   0.1100000          1
head(gscreen("dense_track > 0.2", gintervals(1, 0, 50000), iterator = 100)) # bins above a threshold
#>   chrom start   end
#> 1  chr1 17200 17300
#> 2  chr1 20000 20100
#> 3  chr1 23300 23400
#> 4  chr1 26200 26300
#> 5  chr1 32600 32800
#> 6  chr1 32900 33000
```

Every misha analysis is that shape: a **scope** (where to look), an
**iterator** (in what chunks), and a **track expression** evaluated over
it.

## Usage

Start with the [Misha
Basics](https://tanaylab.github.io/misha/articles/Misha-Basics.html)
short guide.

See the
[Genomes](https://tanaylab.github.io/misha/articles/Genomes.html)
vignette for instructions on how to create a misha database for common
genomes.

See the [user
manual](https://tanaylab.github.io/misha/articles/Manual.html) for more
usage details.

### Using misha with an LLM agent

**Install as a skill (Claude Code, Codex):** see [Use it from Claude Code or Codex](#use-it-from-claude-code-or-codex). The plugin adds the skills `using-misha` (the guides, plus how to install misha and a genome) and `importing-tracks`.

**Without the plugin.** Paste the block below into your
agent at the start of a misha task. It points the agent at the raw files
on GitHub, so it works without a local checkout:

    Before writing any misha code, fetch and read:

    - https://raw.githubusercontent.com/tanaylab/misha/master/agent-guides/misha-core.md  (mandatory: concepts + everyday recipes)
    - https://raw.githubusercontent.com/tanaylab/misha/master/agent-guides/misha-anti-patterns.md  (silent footguns; cross-referenced from core)
    - https://raw.githubusercontent.com/tanaylab/misha/master/agent-guides/misha-advanced.md  (consult on demand: 2D / Hi-C, PWM, import/export, new genomes)

    Follow the conventions in those files. When you hit a recipe with an "Avoid:" block, treat it as a hard rule.

For agents (Claude Code, Copilot, Cursor, etc.) writing misha analysis
code in a downstream project, point them at the maintained agent guides
in this repo:

- [`agent-guides/misha-core.md`](https://github.com/tanaylab/misha/blob/master/agent-guides/misha-core.md) -
  concepts, bootstrap, and the everyday recipes (intervals, annotation,
  distance, extract, vtracks, gscreen, gdist, gtrack.create). Start
  here.
- [`agent-guides/misha-advanced.md`](https://github.com/tanaylab/misha/blob/master/agent-guides/misha-advanced.md) -
  2D / Hi-C pile-ups, insulation, sequence and PWM tracks, bulk
  import/export, new genomes and cross-species.
- [`agent-guides/misha-anti-patterns.md`](https://github.com/tanaylab/misha/blob/master/agent-guides/misha-anti-patterns.md) -
  silent footguns referenced inline from the above.
- [`agent-guides/skills/`](https://github.com/tanaylab/misha/tree/master/agent-guides/skills) -
  deep playbooks for specific tasks. Currently:
  [`importing-tracks`](https://github.com/tanaylab/misha/blob/master/agent-guides/skills/importing-tracks/SKILL.md)
  (format chooser across all `gtrack.*import*` variants +
  pre/post-import validation). Load when the task specifically calls for
  one of these.

The core guide is ~4k words and targets a system-prompt-sized context.
For Claude Code-style setups, dropping `misha-core.md` (or all three)
into the project’s `CLAUDE.md` / `AGENTS.md` is the intended use.

#### Running scripts from old versions of misha (\< 4.2.0)

Starting in `misha` 4.2.0, the package no longer stores global variables
such as `ALLGENOME` or `GROOT`. Instead, these variables are stored in a
special environment called `.misha`. This means that scripts written for
older versions of `misha` will no longer work. To run such scripts,
either add a prefix of `.misha$` to all those variables
(`.misha$ALLGENOME` instead of `ALLGENOME`), or run the following
command before running the script:

``` r
ALLGENOME <<- .misha$ALLGENOME
GROOT <<- .misha$GROOT
ALLGENOME <<- .misha$ALLGENOME
GINTERVID <<- .misha$GINTERVID
GITERATOR.INTERVALS <<- .misha$GITERATOR.INTERVALS
GROOT <<- .misha$GROOT
GWD <<- .misha$GWD
GTRACKS <<- .misha$GTRACKS
```
