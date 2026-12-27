# misha - advanced topics

Specialized recipes that aren't part of the everyday flow. Read [`misha-core.md`](misha-core.md) first for concepts and the common workhorse recipes.

## Contents

- [1. Meta-profile around peak centers](#1-meta-profile-around-peak-centers)
- [2. 2D contact pile-ups](#2-2d-contact-pile-ups)
- [3. Insulation, directionality index, domain borders](#3-insulation-directionality-index-domain-borders)
- [4. Sequence and PWM (motif) tracks](#4-sequence-and-pwm-motif-tracks)
- [5. Bulk import and export](#5-bulk-import-and-export)
- [6. Side topics (pointers)](#6-side-topics-pointers)

## 1. Meta-profile around peak centers

**Goal.** For a peak set, get a `(peak × offset)` signal matrix you can heatmap, row-cluster, or average into a smooth meta-profile.

```r
# 1. Equal-width windows centered on the peak midpoints, in the peaks' row order.
W   <- 1000L
mid <- (peaks$start + peaks$end) %/% 2L
win <- transform(peaks, start = mid - W, end = mid + W)
win <- gintervals.force_range(win)
win <- win[win$end - win$start == 2L * W, ]      # drop windows clipped at a chromosome end

# 2. Row i = window i, column j = the 20bp bin starting at -W + 20 * (j - 1).
mat <- gextract.matrix("ifelse(is.na(epi.k27me3.es), 0, epi.k27me3.es)",
                       intervals = win, iterator = 20)
colnames(mat) <- seq(-W, W - 20L, by = 20L)
profile <- colMeans(mat)
```

The bins start at each window's start, so every row shares the same offset axis (an integer `gextract` iterator would put them on the chromosome's grid, A13).

**Variants.**
- **Multi-track in one pass.** `gextract.matrix(track_names, intervals = win, iterator = 20, colnames = track_names)` returns an N x L x E array, one slice per track.
- **Stranded anchors (TSS).** Columns are in genomic order whatever the strand; flip the minus-strand rows to read upstream -> downstream: `mat[win$strand == -1, ] <- mat[win$strand == -1, ncol(mat):1]`.
- **Pre-aggregated sum (no offset axis).** If you don't need the offset axis, skip the matrix and build a window vtrack: `gvtrack.create("v", track, "sum", sshift = -W, eshift = W)`, then `gextract("v", intervals = peaks, iterator = peaks)`.
- **Argmax-recenter first.** When peak centers are coarse, refine via the `slice_max` recipe in misha-core §4.6 before building the windows.
- **Row-clustering.** `tglkmeans::TGL_kmeans_tidy(mat, k = 8)` is the lab-standard meta-profile clustering pass.

**Avoid:**
- `(peaks$start + peaks$end) / 2` - float division yields non-integer centers. Always `%/% 2L`.
- Forgetting to wrap the signal column with `ifelse(is.na(...), 0, ...)` inside the extract expression.
- Building the offset axis from a `distance.center` vtrack on 1bp centers - `distance.center` is NaN wherever the bin center is outside a source interval, so every bin but the center's comes back NaN.
- Rebuilding the windows with `gintervals()` - it sorts them, so row `i` of the matrix is no longer peak `i` (A14b).

## 2. 2D contact pile-ups

**Goal.** From a 2D contact track (Hi-C / capture-HiC), build a feature-pair contact density matrix - e.g. CTCF × CTCF, enhancer × promoter - stratified by genomic distance.

**Build a 2D pair iterator.** `giterator.cartesian_grid(intervals1, expansion1, intervals2, expansion2, min.band.idx, max.band.idx)` produces a 2D iterator over the cartesian product of two 1D intervals sets. `expansionN` is a sorted vector of offsets from each interval's center, and consecutive values are bin edges: `c(-1000, 1000)` gives one 2kb bin per center, `seq(-1000, 1000, by = 200)` ten. A single value is an error.

Self-pair (CTCF × CTCF) restricted to a cis off-diagonal band - the common case. `intervals2 = NULL` makes it a self-pair, which is the form that supports `min.band.idx` / `max.band.idx`:

```r
sites <- gintervals.load("intervs.ctcf_peaks")

it <- giterator.cartesian_grid(
    intervals1   = sites,  expansion1 = c(-1000, 1000),
    intervals2   = NULL,   expansion2 = NULL,     # NULL: same as expansion1
    min.band.idx = 1, max.band.idx = Inf)         # cis-only, off-diagonal
```

`min.band.idx` / `max.band.idx` restrict to a diagonal band - `1, Inf` is "off-diagonal cis only", `1, 1` is "near-diagonal", `0, 0` is "diagonal only". **Constraint:** band-index filtering requires `intervals2 = NULL`. For an explicit pair of two different intervals sets (`sites_x` × `sites_y`), pass `intervals2 = sites_y` and omit `min.band.idx` / `max.band.idx` - the band filter is unavailable in that mode.

**Aggregate contacts in the 2D window per pair.**

```r
gvtrack.create("obs", src = "hic.es.score", func = "area")

pair_mat <- gextract("obs", intervals = it, iterator = it,
                     band = c(-1e8, -1e3))   # exclude near-diagonal trivial contacts
```

`band = c(-1e8, -1e3)` keeps only contacts at least 1kb off-diagonal. The `band =` arg is a 2D-specific feature of `gextract` / `gscreen` / `gdist`.

**A region, or many windows, as matrices (`gextract.matrix`).** For a heatmap of a region or a stack of equal-size windows (loops, pile-ups), take the cells as an array instead of pivoting `gextract` rows:

```r
gvtrack.create("obs", src = "hic.es.contacts", func = "area")
region <- gintervals.2d("chr1", 10e6, 12e6, "chr1", 10e6, 12e6)
m      <- gextract.matrix("obs", intervals = region, iterator = c(5000, 5000))[1, , ]    # 400 x 400: m[i, j] is bin i of axis 1, bin j of axis 2
stack  <- gextract.matrix("obs", intervals = loop_windows, iterator = c(5000, 5000))     # N x n1 x n2, every window of one size
```

Values are `gextract`'s with `iterator = c(w, h)`, cell by cell; cells start at each window's corner, so windows off the `c(w, h)` grid work too. `band =` as in `gextract`; cells outside the band are NaN. A cell without data is 0 for `area`, NaN for `weighted.sum`, `avg`, `min`, `max` and the bare track. Windows may be cis or trans, rectangular, unsorted or overlapping. Width and height must be multiples of `w` and `h`: for a whole chromosome, round its end down.

**Per-axis distance binning** (asymmetric feature pile-up). Use the explicit-pair iterator (two different intervals sets, no band filter):

```r
sites_x <- gintervals.load("intervs.ctcf_peaks")
sites_y <- gintervals.load("intervs.global.tss")
grid    <- seq(-1000, 1000, by = 200)
it_pair <- giterator.cartesian_grid(
    intervals1 = sites_x, expansion1 = grid,
    intervals2 = sites_y, expansion2 = grid)        # no band.idx in explicit-pair mode

# Signed offset of each bin from the nearest center: `distance` to 1bp + strand centers.
centers <- function(x) {
    m <- (x$start + x$end) %/% 2L
    gintervals(x$chrom, m, m + 1L, strands = 1)
}
gvtrack.create("dx", src = centers(sites_x), func = "distance"); gvtrack.iterator("dx", dim = 1)
gvtrack.create("dy", src = centers(sites_y), func = "distance"); gvtrack.iterator("dy", dim = 2)

h <- gdist("dx", dist_breaks,
           "dy", dist_breaks,
           "obs", obs_breaks,
           intervals = gintervals.2d.all(), iterator = it_pair, include.lowest = TRUE)
# Collapse the obs-value axis to (dx, dy) mean obs, weighting each obs-bin by
# its midpoint (not its lower edge) and dividing by the total count per cell:
mids   <- (head(obs_breaks, -1) + tail(obs_breaks, -1)) / 2
mat    <- apply(h, c(1, 2), function(w) sum(w * mids) / max(sum(w), 1))
```

**Materialize a 2D track from a contacts text file.**

```r
gtrack.2d.import_contacts("hic.cell_a", "Cell A Hi-C contacts",
                          contacts = "/path/to/contacts.txt",
                          fends    = "/path/to/redb.fends",
                          allow.duplicates = FALSE)
```

For pre-scored rectangle outputs (shaman `.score` files), `contacts =` accepts a vector of file paths.

**`gtrack.2d.create` for sparse rectangles from R.**

```r
rects$value <- rects$obs
gtrack.2d.create("hic.derived", "Per-rectangle scores",
                 intervals = rects, values = rects$value)
```

**Avoid:**
- `giterator.cartesian.grid` (dot-form) - legacy name, no longer exported. Always underscore.
- 2D iterator without `min.band.idx` / `max.band.idx` when you only care about cis - the implicit "everything" scope is much slower.
- `gtrack.2d.create` with overlapping rectangles - 2D tracks expect non-overlapping cells.
- Forgetting `band = c(-X, -Y)` on cis extracts - the near-diagonal dominates the signal numerically.
- Per-axis offsets from `distance.center` vtracks on the sites - NaN for every grid bin whose center lies outside a site. Note that `distance` measures to the nearest center, which near clustered sites can be a neighbor's.

## 3. Insulation, directionality index, domain borders

**Goal.** From a 2D track of contact counts (as `gtrack.2d.import_contacts` writes, not a track of scores), build 1D per-bin scores of local TAD structure - *insulation* (low at a TAD border, high inside) and the *directionality index* (whether a bin contacts more upstream or downstream) - then call borders and domains.

**Insulation track.** `gtrack.2d.gen_insu_track` writes a Dense track with one value per bin of `res` bp: `log2(ins / (big + 10))`, where `ins` sums the contacts across the bin (one end up to `scale` bp before the bin's start, the other up to `scale` bp after its end) and `big` the contacts of the square `[start - scale, end + scale)` around it, both without the contacts within `min_diag_d` of the diagonal. It reads each chromosome's contacts once, the chromosomes in parallel. Bins with no contact across them are NaN. `ignore_below` is that of the lab's Hi-C scripts (see `?gtrack.2d.gen_insu_track`).

```r
gtrack.2d.gen_insu_track("hic.es.obs", 1e5, 1000, min_diag_d = 1000,
                         new_track = "hic.es.ins_100k")
# replicates: their contacts are summed into the same windows
gtrack.2d.gen_insu_track(c("hic.es.rep1", "hic.es.rep2"), 1e5, 1000,
                         new_track = "hic.es.pool_ins_100k")
```

**Borders and domains.** Take the threshold from the track's own distribution: borders are the bins below it, domains the bins above it or without a value. Both are `gscreen` calls, so adjacent bins merge and each valley comes back as one interval; `iterator` defaults to 500, so pass the bin size of the insulation track.

```r
threshold <- gquantiles("hic.es.ins_100k", percentiles = 0.1)
valleys <- gtrack.2d.get_insu_borders("hic.es.ins_100k", threshold, iterator = 1000)
domains <- gtrack.2d.get_insu_doms("hic.es.ins_100k", threshold, iterator = 1000)
```

**One border per valley.** A valley below the threshold spans several bins; keep the bins that are the minimum of their neighborhood:

```r
W <- 1e5
gvtrack.create("ins_min", src = "hic.es.ins_100k", func = "min", sshift = -W, eshift = W)
borders <- gscreen("hic.es.ins_100k == ins_min & hic.es.ins_100k < threshold",
                   iterator = 1000)
```

The bins at the ends of a chromosome have few contacts across them, so their insulation is low too: leave out the borders there.

**Multi-scale insulation.** TAD sizes vary; one track per scale:

```r
for (scale in c(5e4, 1e5, 2e5, 5e5)) {
    track_nm <- sprintf("hic.es.ins_%dk", as.integer(scale / 1000))
    if (gtrack.exists(track_nm)) next
    gtrack.2d.gen_insu_track("hic.es.obs", scale, 1000, new_track = track_nm)
}
```

**Directionality index.** Count the contacts of each bin with the `W` bp before it and with the `W` bp after it. A 2D track takes a 2D iterator: one square on the diagonal per bin, `[s, e) x [s, e)`, and 2D `weighted.sum` vtracks shifted from it (an integer `iterator` over a 2D track is an error). `weighted.sum` sums the counts of a contacts track; `area` would count each contacted position once.

```r
# Per bin of size res: the contacts with the W upstream of it (up) and with the W
# downstream of it (dn); the contacts closer than min_diag to the diagonal left out.
contact_counts <- function(track, W, res, min_diag = 1000) {
    gvtrack.create("up", track, "weighted.sum")
    gvtrack.iterator.2d("up", sshift1 = -W, eshift1 = -res, sshift2 = 0, eshift2 = 0)
    gvtrack.create("dn", track, "weighted.sum")
    gvtrack.iterator.2d("dn", sshift1 = 0, eshift1 = 0, sshift2 = res, eshift2 = W)
    bins <- giterator.intervals(intervals = gintervals.all(), iterator = res)
    diag <- gintervals.2d(bins$chrom, bins$start, bins$end, bins$chrom, bins$start, bins$end)

    counts <- function(band) {
        r <- gextract("up", "dn", gintervals.2d.all(), iterator = diag, band = band)
        r$up[is.na(r$up)] <- 0
        r$dn[is.na(r$dn)] <- 0
        r
    }
    # one triangle (x <= y: the track holds each cis contact twice, as (x, y) and (y, x)),
    # minus the band next to the diagonal, which holds the diagonal itself too
    far <- counts(c(-2 * W, 1))
    near <- counts(c(-min_diag, 1))
    data.frame(chrom = far$chrom1, start = far$start1, end = far$end1,
               up = far$up - near$up, dn = far$dn - near$dn)
}

W <- 1e5
res <- 2e4
prof <- contact_counts("hic.es.obs", W, res)
prof$di <- (prof$dn - prof$up) / (prof$dn + prof$up + 1)   # > 0: leans downstream
gtrack.create_dense("hic.es.di_100k", "Directionality index, 100kb",
                    prof[, c("chrom", "start", "end")], prof$di, res)
```

The near-diagonal band is taken off with a second extract because a band that ends at or below 0 also shrinks each diagonal square to its part inside the band before the shifts apply, which moves the edges of the windows (by `min_diag + 1` for a band that ends at `-min_diag`, by one base for one that ends at 0); a band that ends at 1 leaves the square as it is.

**Avoid:**
- An integer `iterator` (or a 1D scope) with a 2D vtrack - a 2D track needs a 2D iterator such as the diagonal squares above.
- `sshift1` / `eshift1` / `sshift2` / `eshift2` in `gvtrack.create` - they are arguments of `gvtrack.iterator.2d`.
- A sum over one square window around each bin as "insulation" - it measures coverage, not insulation; `gtrack.2d.gen_insu_track` divides the contacts across the bin by those around it.
- A score track (shaman scores) as the source - the ratios need contact counts.
- One band for the triangle and the near-diagonal together (`band = c(-2 * W, -min_diag)`) - it moves the edges of the windows by `min_diag` (see above).
- A single hardcoded scale - TAD sizes vary; multi-scale is the lab norm.
- Computing DI without normalizing by `(up + dn + 1)` - raw difference scales with chromosome-arm coverage.
- Calling borders directly from `ins < threshold` without the local-min constraint - every bin in a deep valley qualifies, inflating border counts.

## 4. Sequence and PWM (motif) tracks

**Goal.** Extract genome sequence under intervals, score PSSMs on the fly via vtracks, and persist motif energies as tracks when reuse warrants it.

**Before writing string-level sequence code, check `gseq.*`.** Misha ships a sequence-manipulation family - `gseq.extract`, `gseq.rev`, `gseq.comp`, `gseq.revcomp` (reverse / complement / both), `gseq.kmer` / `gseq.kmer.dist` (kmer counting / distance), `gseq.shuffle` (shuffles keeping exact k-mer counts), `gseq.pwm` / `gseq.pwm_edits` (direct PWM scoring on R character strings), `gseq.pwm_sample(pssm, n = 1, seed = NULL)` (draws `n` sequences from a PWM, each position independently), `gseq.onehot` (one-hot arrays for model inputs; with `codes = TRUE` one code per base, A C G T = 0 to 3, anything else 4), `gseq.read_homer` / `.read_jaspar` / `.read_meme` (motif file readers). Reach for these before hand-rolling reverse complement / kmer scans / PWM scoring in base R.

**Extract sequence.**

```r
seqs <- gseq.extract(intervals)
# Character vector, one DNA string per row. Reverse-complements when
# intervals$strand == -1; positive strand if `strand` is absent.
```

For 2D intervals frames, returns paired sequences (one per axis).

**Hide regions from a model.** `gseq.extract(intervals, mask = heldout)` and `gseq.onehot(intervals, mask = heldout)` return the bases inside the `mask` intervals as `N` (one-hot: all-zero columns; `codes = TRUE`: 4), at the same genome positions on strand -1 rows. Use it for held-out or blacklisted regions instead of editing the strings in R.

**Sequence-content vtracks.** Built-in `seq.GC500_bin20`, `seq.CG_500_mean`, etc. For custom windows, build `kmer.frac` / `kmer.count` vtracks. The `kmer` argument is a **single** k-mer string (e.g. `"G"`, `"CG"`, `"GATC"`); to count two or more, build one vtrack per k-mer and combine in the expression:

```r
gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G", sshift = -250, eshift = 250)
gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C", sshift = -250, eshift = 250)
gextract("g_frac + c_frac", intervals = peaks, iterator = peaks, colnames = "gc_w")

# Palindromic / strand-explicit k-mer: pass strand = 1 (or -1) to avoid double-counting.
gvtrack.create("cg_frac", NULL, "kmer.frac", kmer = "CG", strand = 1)
```

`src = NULL` selects the genome sequence as the source. Optional named args via `...`: `strand` (0 = both, default; 1 / -1 = stranded), `extend` (TRUE by default, scan past iterator bin edges so a k-mer straddling the boundary still gets counted). `kmer.frac` divides by the anchors whose k-mer fits: all L of an interval of length L with `extend = TRUE`, L-k+1 with `extend = FALSE` (twice that with `strand = 0`).

**Materialize a k-mer track.** To persist the multi-k-mer sum as a track you'll reuse, write the same expression with `gtrack.create`:

```r
# 200bp GC fraction at 20bp resolution, written as a dense track:
# each 20bp bin is widened by 90bp on each side.
gvtrack.create("g_frac", NULL, "kmer.frac", kmer = "G", strand = 1)
gvtrack.create("c_frac", NULL, "kmer.frac", kmer = "C", strand = 1)
gvtrack.iterator("g_frac", sshift = -90, eshift = 90)
gvtrack.iterator("c_frac", sshift = -90, eshift = 90)
gtrack.create("seq.GC", "GC fraction in 200bp window", "g_frac + c_frac", iterator = 20)
```

**Where motifs come from.** `prego` is an optional companion package (not in misha's `Imports` / `Suggests`); install it separately when you need curated PSSM libraries:

```r
prego::all_motif_datasets()       # union of HOMER + JASPAR + JOLMA + HOCOMOCO
prego::HOMER_motifs               # HOMER only
prego::JASPAR_motifs              # JASPAR only
ctcf_pssm <- prego::get_motif_pssm("CTCF", dataset = prego::JASPAR_motifs)
```

For de-novo motifs, train a PSSM from labelled sequences with `prego::regress_pwm(...)`.

**Dependency-free path.** When `prego` isn't installed, read PSSMs directly from motif files with misha's own `gseq.read_homer(file)`, `gseq.read_jaspar(file)`, or `gseq.read_meme(file)`. The resulting matrix plugs straight into `params = list(pssm = ...)`.

**PWM vtrack semantics.** A PWM vtrack scans the source sequence with sliding windows of width `nrow(pssm)`. Per-window score = log-likelihood under the PSSM relative to a uniform background (modulated by `prior`). Different funcs aggregate the per-window scores differently:

| `func` | What it returns per iterator bin | Aggregation across windows |
|---|---|---|
| `pwm`     | log-sum-exp of all window scores in the iterator interval | LSE (soft sum) |
| `pwm.max` | the maximum window score in the iterator interval. Under `bidirect = TRUE` each window's score is itself the LSE over the two strands - see the bidirect table below | best-window |
| `pwm.max.pos` | the **1-based** position of the best-scoring window's first base, measured in bp from the start of the scanned region. **Sign carries strand** when `bidirect = TRUE`: `+pos` = best window is on the forward strand, `-pos` = reverse strand. With `bidirect = FALSE` the value is always positive. | argmax |
| `pwm.count` | number of windows with score ≥ `score.thresh` (**required** - see below) | count above threshold |
| `pwm.edit_distance` | min #edits to raise (`direction = "above"`) or disrupt (`direction = "below"`) the best-window score across `score.thresh` | search over edit budget |
| `pwm.edit_distance.lse` | same but LSE of windows, not the max | LSE-based |
| `pwm.edit_distance.pos` / `pwm.edit_distance.lse.pos` | 1-based position of the most impactful single edit; same sign-by-strand convention as `pwm.max.pos` when `bidirect = TRUE` | argmax over edit positions |
| `pwm.n_mutations` | number of single-base substitutions that each *independently* bring a window across `score.thresh`; `0` if already met, `NaN` if no single edit suffices | max across windows |

**`score.thresh` is mandatory for `pwm.count`** (and for `gseq.pwm(mode = "count")`), with no default. A PWM score is a log-likelihood, so its usable range depends entirely on the PSSM, the `prior` and any spatial weights - a threshold of 0 counts nothing for any realistic matrix, and a threshold far below the matrix's minimum counts every window. Calibrate first: run the same scan with `pwm.max` (or `gseq.pwm(mode = "max")`) over the intervals you care about, look at the score range, and pick a threshold inside it.

**Edit-distance knobs.** `direction = "above"` (default) finds the minimum edits to *raise* the score across `score.thresh` - "how close is this site to becoming a hit". `direction = "below"` finds the minimum edits to *disrupt* an existing hit - "how robust is this site"; with `bidirect = TRUE` both readings of a window must end up below the threshold and one substitution changes both, so the search runs over the two readings at once (and `gseq.pwm_edits` reports the window as its forward reading). `max_edits` caps the total budget (exhaustive search for `max_edits <= 2`, greedy heuristic for `max_edits >= 3`). `max_indels` allows insertions / deletions in addition to substitutions. `score.min` / `score.max` clip the per-window score range before the edit search to keep the optimization bounded. With `bidirect = TRUE`, an edit's effect is evaluated against both strands and the better orientation is kept.

The iterator-bin width and the **PSSM width** interact. With `iterator = 20` and a 12bp PSSM, every 20bp bin contains 9 candidate windows (offsets 0..8 within the bin). With `iterator = 1`, each bin contains a single window.

For a score at every base, extract the region extended by `nrow(pssm) - 1` (clipped at the chromosome end) as `iv_ext`: the first `n` elements (`n` = region length) of `gseq.pwm(gseq.extract(iv_ext), pssm, mode = "scores")[[1]]` are the same values as the `pwm` vtrack at `iterator = 1` over the region, and it is 2.5x (both strands) to 4x (one strand) faster than `gextract()`. Use `[[1]][seq_len(n)]`; the trailing elements are NaN (no full window fits).

**`extend`** (logical, default `TRUE`): when `TRUE`, the scan window is extended by `nrow(pssm) - 1` bp past the *end* of the iterator interval, so a motif whose anchor sits just before the boundary still gets scored without being clipped. (No extension on the start side; the engine only walks anchors forward.) Set `FALSE` only if you specifically want to drop boundary-straddling motifs.

**`bidirect` and `strand` - which strand(s) get scanned.**

The two params interact, and which one wins depends on `bidirect`:

| `bidirect` | `strand` | What the engine actually scans |
|---|---|---|
| `TRUE` *(default)* | *(ignored)* | Both strands at every window position. For `pwm`, `pwm.count` **and `pwm.max`** the per-window score is the LSE of the forward and reverse-complement matches; `pwm.max` then takes the max over those per-window LSEs. A hit in a palindromic window therefore reads `single-strand max + log 2`. Only the `*.pos` funcs take the per-window max instead of the LSE - they have to pick one strand to report in the sign. |
| `FALSE` | `+1` *(default)* | Forward strand only. |
| `FALSE` | `-1` | Reverse-complement strand only. Positions are remapped back to forward-strand coordinates, so values stay positive and use the same convention as the forward walk. |

So `strand` is a no-op while `bidirect = TRUE`. To get strand-resolved hits, you must set `bidirect = FALSE` explicitly. Note also that there is **no `strand = 0`** for PWM (that's the kmer convention); the PWM equivalent of "both strands" is `bidirect = TRUE`.

```r
# bidirect = TRUE (default): both strands at every position, LSE-combined
# into the pwm.max score. The .pos value instead picks the better strand and
# carries it in the sign: +pos = forward hit, -pos = reverse hit.
gvtrack.create("ctcf_max",
               func   = "pwm.max",
               params = list(pssm = ctcf_pssm, prior = 0.01,
                             bidirect = TRUE))

# Strand-specific: pair two vtracks, strand = +1 / -1, bidirect = FALSE.
# Each .pos is always positive; you know the strand from which vtrack it came from.
gvtrack.create("ctcf_fwd", func = "pwm.max",
               params = list(pssm = ctcf_pssm, prior = 0.01,
                             strand = +1, bidirect = FALSE))
gvtrack.create("ctcf_rev", func = "pwm.max",
               params = list(pssm = ctcf_pssm, prior = 0.01,
                             strand = -1, bidirect = FALSE))
```

**Position semantics (`pwm.max.pos`, `pwm.edit_distance.pos`).** All `*.pos` values are **1-based** bp offsets *relative to the iterator interval* (after any `gvtrack.iterator()` `sshift` / `eshift` shifts), pointing at the first base of the best window. `pos = 1` means the best window starts at the very first base of the (possibly shifted) iterator interval; the motif occupies `pos .. pos + nrow(pssm) - 1`. The sign convention above only applies under `bidirect = TRUE`; under `bidirect = FALSE` the value is always positive regardless of `strand`.

**Which end does `*.pos` point at.** `|pos|` is always the **start** of the match in *forward-strand* coordinates - on both strands, under either `bidirect` setting. Under `bidirect = TRUE` the sign tells you which strand won, not which end you are pointed at. So span arithmetic is `pos .. pos + nrow(pssm) - 1` in forward coordinates in every case. Note the consequence of the LSE/max split above: the window `pwm.max.pos` points at is **not** guaranteed to be the window that produced the `pwm.max` score - `*.pos` is the argmax of the per-position max, `pwm.max` is the max of the per-position LSE, and they diverge whenever the reverse strand contributes enough at a neighbouring position to flip which window wins the LSE. Measured over ~3M motif hits the two agree for 99.6%; the rest re-score up to `log 2` below the bin score. Do not treat `pwm.max` as "the score at `pwm.max.pos`".

Ties break by scan order, which is strand-dependent: `strand = 1` (and `bidirect = TRUE`) keeps the most 5' tied anchor and the forward strand wins a tie at the same coordinate, but `bidirect = FALSE, strand = -1` scans a reverse-complemented buffer and so keeps the most 3' tied anchor in forward coordinates.

> **Version caveat.** That uniform convention holds from misha 5.11.25. In 5.11.24 and earlier, `bidirect = FALSE, strand = -1` returned a position one less than the 1-based forward start, `pwm.edit_distance.pos` returned reverse-complemented target coordinates, and passing `strand = -1` alongside `bidirect = TRUE` inverted the reported strand sign. Reading positions off an older build: verify the offset on a planted motif before building spans from it.

`prior` controls the strength of the uniform-background regularizer (smaller = sharper PWM; typical range 0.001-0.05). Tune by AUC on labelled data.

**Materialize a PWM energy track when reuse is warranted.** Preferred path: feed a `pwm` vtrack into `gtrack.create` - composes cleanly with any aggregator and lets you control `iterator`, `prior`, `bidirect`, etc. in one place:

```r
gvtrack.create("ctcf_lse",
               func   = "pwm",
               params = list(pssm = ctcf_pssm, prior = 0.01))

gtrack.create("motifs.ctcf",
              description = "CTCF JASPAR PWM energy (mm10)",
              expr        = "ctcf_lse",
              iterator    = 20)
```

Standard recipe: **materialize a dense PWM track at 20bp with the `pwm` (LSE) func**, then aggregate over arbitrary regions with `func = "lse"` vtracks on top - log-sum-exp composes correctly across bins. There's also a one-shot `gtrack.create_pwm_energy(track, description, pssmset, pssmid, prior, iterator)` for PSSMs stored under `<GROOT>/pssms/`, but the vtrack-then-`gtrack.create` route is more flexible (custom PSSM in `params`, control of `bidirect` / `strand` / `prior`, no `pssms/` directory required) and is the recommended form.

```r
# Re-aggregate a stored LSE track over arbitrary windows:
gvtrack.create("ctcf_region",
               src    = "motifs.ctcf",
               func   = "lse",
               sshift = -250, eshift = 250)
```

**Background calibration.** `gintervals.random(size, n, chromosomes, filter)` draws `n` fixed-width random intervals - feed to `gseq.extract` + `prego::regress_pwm` for de-novo training, or score with a PWM vtrack for empirical-quantile calibration.

**Avoid:**
- Aggregating a stored `pwm` (LSE) track with `func = "sum"` - LSE doesn't compose under summation. Use `func = "lse"`.
- `bidirect = TRUE` when downstream code cares about motif orientation - use paired `strand = +1` / `strand = -1` vtracks.
- Manually reverse-complementing strings from `gseq.extract` to score the opposite strand - the PWM engine handles strand internally.
- Picking `iterator = 1` "to be safe" - for most motifs `iterator = 10` or `20` with `extend = nrow(pssm) - 1` gives the same hits with 10-20× less storage.

## 5. Bulk import and export

**Goal.** Get external data into the misha track DB and round-trip tracks back out to standard formats for browser viewing, deposition, sharing.

For the deep version (format chooser across all 9+ import paths, pre-import validation for concatenated inputs, post-import sanity protocol, failure-mode lookup) read [`skills/importing-tracks/SKILL.md`](skills/importing-tracks/SKILL.md). The recipes below are the everyday shorthand.

**bigWig / WIG / TSV → dense fixed-bin track.**

```r
gtrack.import("epi.k27me3.es",
              description = "K27me3 ES bigWig (ENCODE ENCSR...)",
              file        = "k27me3_es.bw",
              binsize     = 20,
              defval      = NaN)
```

`gtrack.import` auto-dispatches on extension (`.bw`, `.wig`, `.bed`, `.txt`/`.tsv`) and on the PAR1 magic of a Parquet file (one value column; use `gtrack.import_parquet()` for several). For a dense track, `func =` sets the per-bin aggregation, with the choices of `gtrack.create_dense` (default `"weighted.mean"`); on a BED file without scores, `func = "coverage"` gives a pileup track straight from the file.

**BED-style read intervals (R data.frame) → pileup track in one call.** `gtrack.create_dense(..., func = "coverage")`: bin value = `sum(value_i * overlap_i / binsize)` = average per-base signal in the bin. With `values = rep(1, n)`, this is a ChIP-seq-style pileup in a single call:

```r
gtrack.create_dense("atac.es",
                    description = "ATAC ES pileup",
                    intervals   = read_intervals,
                    values      = rep(1, nrow(read_intervals)),
                    binsize     = 20,
                    defval      = 0,
                    func        = "coverage")
```

Preferred path for any read-intervals-in-R source.

**Paired-end BAM → fragment coverage (misha ≥ 5.13.0).** Each proper pair covers its own fragment; there is no `pileup`. Only pairs the aligner flagged proper are read, so its insert-size limit (bowtie2 default `-X 500`) caps fragment length before `max.fraglen` does. The same call with a fragment file (chrom/start/end, e.g. 10x `fragments.tsv.gz`) streams it without loading it into R.

```r
gtrack.import_mappedseq("chip.oct4",
                        description = "Oct4 ChIP fragment coverage",
                        file        = "oct4.bam",
                        binsize     = 20,
                        paired      = TRUE,
                        min.mapq    = 30)
```

**Single-end reads from an Illumina export file.** `pileup` is the fragment length (200 when unknown). Export coordinates are 1-based.

```r
gtrack.import_mappedseq("atac.es",
                        description = "ATAC ES read coverage",
                        file        = "atac_es.txt.gz",
                        pileup      = 200,
                        binsize     = 20,
                        cols.order  = c(9, 11, 13, 14),
                        one.based   = TRUE,
                        remove.dups = TRUE)
```

**Per-fragment 2D contacts → 2D track.**

```r
gtrack.2d.import_contacts("hic.cell_a",
                          description = "Cell A Hi-C",
                          contacts    = "contacts.txt",
                          fends       = "redb.fends",
                          allow.duplicates = FALSE)
```

**Export a track to bigWig / bedGraph.** For UCSC browser uploads, GEO depositions, sharing with collaborators on non-misha stacks:

```r
gtrack.export_bigwig("epi.k27me3.es",
                     file      = "k27me3_es.bw",
                     intervals = gintervals.all(),
                     iterator  = 20)

gtrack.export_bedgraph("epi.k27me3.es",
                       file      = "k27me3_es.bg",
                       intervals = peaks,                       # subset to a region set
                       iterator  = 20,
                       name      = "K27me3 ES (peaks only)")    # track header line
```

`header = FALSE` leaves out the `track type=bedGraph` line, for tools that read plain 4-column bedGraph (`bedGraphToBigWig`, `bedtools`).

**Export a 2D contact track to cooler (`.cool` / `.mcool`).** For HiGlass, cooltools, or a collaborator's cooler pipeline; needs the hdf5r package (`install.packages("hdf5r")`):

```r
gtrack.2d.export_cool("hic.es", "hic_es.cool", 1e4)                   # one bin size
gtrack.2d.export_cool(c("hic.es.rep1", "hic.es.rep2"), "hic_es.mcool",  # tracks summed
                      c(1e3, 2e3, 5e3, 1e4, 2.5e4, 5e4, 1e5, 2.5e5, 5e5, 1e6))
```

A pixel is the sum of the point values in it (a `weighted.sum`), whole genome, cis and trans, upper triangle only: each contact of a `gtrack.2d.import_contacts` track counts once. Counts are int32 when every value is a whole number, float64 otherwise. A `.mcool` name gets HiGlass's `resolutions/<binsize>` layout; every bin size must be a multiple of the smallest. Balancing weights are not computed: run `cooler balance` on the result.

**Import a contact matrix from cooler.** One rectangle per non-zero pixel, cis and trans, both triangles; a 2D rectangles track, not points (needs hdf5r):

```r
gtrack.2d.import_cool("hic.es_10k", "ES Hi-C, 10 kb", "hic_es.mcool", binsize = 1e4)                  # counts
gtrack.2d.import_cool("hic.es_10k_bal", "ES Hi-C, 10 kb, balanced", "hic_es.mcool", binsize = 1e4,
                      balance = TRUE)               # count x weight x weight, as cooler gives it
```

`avg` over a pixel is its count. `weighted.sum` weights by area: divide it by `binsize^2` for the sum of the counts. Chromosomes the database does not have are an error unless `skip_unknown_chroms = TRUE`. `gpileup` and `gtrack.2d.export_cool` need points: when the read pairs are available, import the `.pairs` file with `gtrack.2d.import_contacts` instead. Convert a `.hic` file first: `hictk convert x.hic x.mcool`.

**Persist provenance at import.** Pass `attrs = list(source = ..., date = ...)` to `gtrack.import` (or `gtrack.attr.set` post-import) so the track survives someone trying to reproduce your analysis a year later.

**Copy a track between databases.** `gtrack.copy(src, dest = NULL, db = NULL, overwrite = FALSE)` copies a track from the *active* trackdb to `db` (another trackdb on disk), preserving indexed-format files, attributes, and metadata. `dest = NULL` keeps the same name in the destination; pass a vector of `src` names with `dest` as a namespace prefix to copy many at once. Useful for staging tracks from a personal trackdb to a shared one, or for promoting a derived track from a project-local trackdb (attached via `gdataset.load`) into the main `<GROOT>`. Distinct from `gsetroot` (which only switches which DB is *active*) and `gdataset.load` (which *attaches* a secondary DB read-only).

**Share part of a database.** To hand a collaborator or another machine some tracks and interval sets, use `gdb.subset(path, tracks = NULL, intervals = NULL, chroms = NULL, link = FALSE, verbose = TRUE)`, not a copy of the whole DB or a hand-picked `cp -r`: it writes a self-contained database (sequence and `chrom_sizes.txt` included) that opens with `gdb.init` on a machine that cannot see the source. `tracks` / `intervals` take names or shell patterns; `chroms` cuts Dense, Sparse and Array tracks to those chromosomes (2D tracks are refused with `chroms`).

```r
gdb.subset("/tmp/share_chr19", tracks = c("atac.*", "epi.k27me3.es"),
           intervals = "intervs.global.tss", chroms = "chr19")
```

**Avoid:**
- `gtrack.import` without `binsize` for a continuous-signal source - resulting bin grid may not align with the rest of your trackdb.
- `gtrack.import_mappedseq` without `remove.dups = TRUE` for ChIP / ATAC - PCR duplicates inflate per-bin counts.
- Per-chromosome `mclapply` + `rbind` + `gtrack.create_sparse` to build a coverage track from a BAM - `gtrack.create_dense(..., func = "coverage")` does it in one call.

## 6. Side topics (pointers)

These have full conventions outside this guide.

**Methylation tracks (WGBS / PBAT / RRBS).** The lab convention is a four-suffix family per sample - `<sample>.cov`, `.meth`, `.unmeth`, `.avg`. For per-region methylation, the rule is `sum(meth) / sum(cov)` from the *count* tracks - **never** `mean(.avg)`, which is biased by low-coverage CpGs and undefined where `cov = 0`. The `.avg` track is for per-CpG views (heatmaps, scatter plots), not region-level aggregation.

Build one `func = "sum"` vtrack per `.meth` and `.cov`, then `gextract(c("meth_v / cov_v", "cov_v"), ...)` with an explicit NA-fill on `.cov`.

**New genome bootstrap.** Three layers, from low-level to convenience:

- `gdb.create(groot, fasta, genes.file, annots.file, annots.names)` - write directory structure, index chromosomes from a FASTA, optionally seed annotation tracks from files you provide.
- `gdb.install_intervals(groot, source, sets, prefix, ...)` - install / refresh `intervs.global.*` annotation sets into an existing groot from an upstream source (UCSC, UCSC track hub, NCBI, local files, S3 backend). `sets =` is a whitelist (default `c("genes", "rmsk", "cgi", "cytoband")`); `prefix` lets you namespace alternative versions.
- `gdb.build_genome(name, path, registry, sets, ...)` - top-level convenience: builds an assembly end-to-end from a registry entry. Looks up the FASTA + annotation sources via `registry` (defaults to the lab `misha.yaml` registry) and runs `gdb.create` + `gdb.install_intervals` in one call.
- `gdb.install_gc_track(groot, track = "seq.G_or_C", overwrite = FALSE)` - the `seq.G_or_C` sparse track (1 at every G or C) from the database's own sequence; a `sum` vtrack over it counts GC in any window. It makes `groot` the current database and takes about 20 bytes per G/C base (~25 GB for hg38). `gdb.build_genome(..., gc_track = TRUE)` runs it after the build.

`naming = "tgdb"` (on `gdb.install_intervals` and `gdb.build_genome`) stores the sets under the lab names that scripts expect (`intervs.global.tss`, `intervs.global.exon`, `intervs.global.rmsk_line`, `ENCODE.blacklist`, ...); it cannot be combined with `prefix` or `gene_sets`. The ENCODE blacklist is the `"blacklist"` set, not installed by default: add it to `sets` (downloaded for hg19, hg38, mm10, dm3, dm6, ce10 and ce11 from a `ucsc` recipe) or pass `blacklist = <BED file or URL>`.

Registry / discovery helpers: `gdb.list_genomes(registry)` shows what's available; `gdb.genome_info("hg38")` returns the registry entry (FASTA URL, annotation sources, alias rules). The default `misha.yaml` chain points at canonical UCSC / NCBI sources; override with a project-local `misha.yaml` for custom assemblies.

Naming note: in current misha the annotation-set whitelist arg is `sets =` (renamed from `annotations =`); the canonical CpG-island set is `cgi` (renamed from `cpgIsland`). Older scripts may still reference the old names.

For multi-contig / fragmented assemblies (Zoonomia primates, draft genomes), use chrom-alias matching to map source-track chromosome names onto the new genome's contigs: `target_chroms`, `match_by_length`, `min_coverage` arguments on `gdb.install_intervals` control the heuristic. Pair with `gdb.convert_to_indexed()` after build so the resulting trackdb scales.

Parallelize over many species with `parallel::mclapply` (set `gmultitasking = FALSE` inside the worker - see §2 in misha-core).

**Cross-assembly liftover.** `gintervals.load_chain(file)` + `gintervals.liftover(intervs, chain)`; always follow with `gintervals.force_range()` (lifted intervals can extend past chromosome ends) and `gintervals.canonic()` (lifted intervals may overlap).

**Reentrant genome swap.** When a script must temporarily switch genomes, use `gwith.db`:

```r
other_tss <- gwith.db("/path/to/other_db", gintervals.load("intervs.global.tss"))
```

It returns the value of the code and then reopens the previous database with its working directory, loaded datasets and vtracks, also when the code fails. A bare `gsetroot` swap without a restore leaves a partially-completed run pointing at the wrong DB, and subsequent `gintervals.load` calls silently load against the wrong reference; `on.exit(gsetroot(cur_db))` restores the DB but not the datasets loaded with `gdataset.load`.

**Synthetic genomes via `gsynth`.** Train a k-th-order Markov sequence model on a real genome (optionally stratified by tracks such as GC content / CpG fraction), then sample synthetic sequence with matched per-base composition. Useful for ML background-distribution work.

- `gsynth.train(..., mask = NULL, intervals = NULL, iterator = NULL, k = 5, prior = "marginal")` - fit a k-th-order Markov model. The `...` slot takes zero or more stratification specs (each `list(expr = ..., breaks = ..., bin_merge = ...)` over an existing vtrack) so the model has per-stratum transition tables. With no `...`, fits a single global model. `mask =` is an intervals frame whose positions are skipped (e.g. repeats).
- `gsynth.save(model, file, compress = FALSE)` / `gsynth.load(file)` - canonical persistence (writes a `.gsm` directory, or a zip with `compress = TRUE`). `gsynth.load` also reads legacy `.rds` files.
- `gsynth.score(model, track, description = NULL, intervals = NULL, mask = NULL, resolution = NULL, ...)` - materialize the model's per-bin log-probability as a dense misha track (`track =` is the new track name; `resolution =` defaults to the model's training iterator). Always pass `description =` / `intervals =` by name - they're optional and easy to confuse if passed positionally.
- `gsynth.cell_merge(model, cell_merge, bin_merge = NULL)` - merge specified stratification cells *within* a single stratified model (not a multi-model combiner). `cell_merge` is a list of `list(from = c(...), to = c(...))` mappings.
- `gsynth.forbid_kmer(model, pattern)` - zero out transitions that would produce `pattern` (e.g. `"CG"` for a CpG-depleted background). `pattern` must be at most `k + 1` bases.
- `gsynth.sample(model, output_path, output_format = c("misha", "fasta", "vector"), intervals = NULL, n_samples = 1, preserve_n = TRUE, seed = NULL)` - emit synthetic sequence. Length is determined by `intervals` (defaults to the whole genome). `output_format = "fasta"` writes FASTA + `.fai` at `output_path`; `"misha"` writes a `.seq` binary at `output_path` (it does NOT create a named track in the current trackdb - load it separately if you need one); `"vector"` returns an R character vector.

Both `gsynth.train` and `gsynth.sample` handle scopes with more iterator bins than `gmax.data.size` by cutting the intervals into chunks of whole rows: `max_chunk_size` (bases per chunk; the default fits one extraction), `allow_parallel = TRUE` and `num_cores` (default `getOption("gmax.processes")`). The trained model does not depend on the chunks. A multi-chunk sample draws each chunk from its own seed derived from `seed`, so it is reproducible whatever the number of processes but differs from a one-chunk sample with the same seed.

**Sequence edits inside a query (`edits =`).** To score sequence with motifs implanted, deleted, shuffled or moved, there is no need to write an edited genome: a sequence vtrack (pwm, edit distance, kmer, masked, potts families) takes `edits =` and reads the genome with the edits applied, so one `gextract` returns the reference value next to the edited one.

```r
ko <- dplyr::bind_rows(
    gseq.edit.shuffle(motif_hits, k = 2, seed = 60427), # keep dinucleotide counts
    gseq.edit.implant(sites, "TGACTCA")                 # sites are 7 bp wide
)
gvtrack.create("ctcf_ref", NULL, "pwm.max", pssm = pssm)
gvtrack.create("ctcf_ko", NULL, "pwm.max", pssm = pssm, edits = ko)
gextract(c("ctcf_ref", "ctcf_ko"), peaks, iterator = peaks)
```

- Builders, one edit per interval: `gseq.edit.implant`, `gseq.edit.insert`, `gseq.edit.delete`, `gseq.edit.transplant` (copy of another interval), `gseq.edit.revcomp`, `gseq.edit.shuffle`. Join kinds with `dplyr::bind_rows`. Edits of one chromosome must not overlap.
- Insertions, deletions and transplants of another length change the length. `anchor = "center"` (default), `"left"` or `"right"` says which part of each piece read stays in place; `anchor = NULL` makes every edit keep the length (an insertion overwrites the bases after it).
- Give `gseq.edit.shuffle` a `seed` when several vtracks should read the same shuffled bases; without one each `gvtrack.create` draws its own and warns.
- A library of variants of the same loci: `lib <- gintervals.repeat(loci, n)`, then builders with `row =` (the 1-based row of `lib` each edit belongs to) and `gextract(expr, lib, iterator = lib)`; the values of row `r` have `intervalID == r`. Only `gextract` with the library as both intervals and iterator applies a row table.
- A function source with an `edits` parameter (`function(intervals, edits = NULL)`) takes `edits =` too and is called with the edits that meet its intervals as bases (`row`, `chrom`, `start`, `end`, `seq`); it applies them itself.

**Synthetic perturbation genomes (`ggenome.*`).** Build a derived FASTA by editing the source genome at chosen intervals, then optionally bootstrap a new trackdb on top of it for downstream extraction.

- `ggenome.implant(intervals, donor, output, create_trackdb = TRUE, trackdb_path = ...)` - replace `intervals` in the source genome with the corresponding donor sequences (one per row). Used for CRE-destroy / motif-shuffle ablations.
- `ggenome.transplant(intervals, source_genome, target_genome, output, ...)` - splice intervals from one assembly into another at matched positions (cross-species transplants).

Typical workflow: load the source genome, write the derived FASTA via `ggenome.implant`, point `gdb.create` or `gdb.build_genome` at it to make a new trackdb, then run your usual extract / vtrack analysis against the perturbed genome.
