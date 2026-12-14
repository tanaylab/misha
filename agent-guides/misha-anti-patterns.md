# misha - anti-patterns

The silent footguns - code runs, output looks plausible, downstream conclusions are subtly wrong. Inline `Avoid:` callouts in [`misha-core.md`](misha-core.md) and [`misha-advanced.md`](misha-advanced.md) reference entries here.

Entry ids are shared with pymisha's `pymisha-anti-patterns.md`: the same id is the same pitfall in both. A1 applies only to R; the ids missing here (A9c, A14f, A16) apply only to pymisha.

## Contents

- [Configuration](#configuration)
- [Virtual track lifecycle](#virtual-track-lifecycle)
- [Intervals](#intervals)
- [Extraction & expressions](#extraction--expressions)
- [Quantiles / thresholds](#quantiles--thresholds)
- [Aggregator choice](#aggregator-choice)

## Configuration

**A1. `options(gparam.type = 'string')` set in modern scripts.** A real switch in misha circa 2014 - bare track names required quoting only when this was set. Current misha accepts both quoted and bare forms transparently; setting the option is dead weight. Drop it from new code.

**A2. Mid-script `gsetroot` swap.** Switching genomes while in-memory intervals reference the previous genome silently corrupts coordinates - every subsequent `gintervals.load`, vtrack lookup, or sequence extract resolves against the new reference. If you must swap, run the code in `gwith.db(other_groot, ...)`, which reopens the previous database (with its datasets and vtracks) also when the code fails (see misha-advanced.md §6). `on.exit(gsetroot(.misha$GROOT))` does not do it: `on.exit` evaluates `.misha$GROOT` at exit, when it is already the new root.

**A3. `gmultitasking = TRUE` inside `mclapply` / forked workers.** Misha's multitasking forks worker processes to parallelize across chromosomes. When the misha call is *itself* inside a forked context (`mclapply`, `parallel::mcMap`, `gcluster.run` body), the nested forks deadlock or oversubscribe cores. Fix: set `options(gmultitasking = FALSE)` inside the inner body and let the outer layer own the parallelism. Symptom: hung workers that never make progress and don't error.

**A4. A large `gextract` result with `gmultitasking = TRUE` → `cannot allocate memory`.** With multitasking each process collects its rows in its own memory and then copies them to shared memory, which the parent turns into the result, so while the processes copy, a large result can take up to about twice its size. On a heavy genome-wide pull the resident set exceeds available RAM. `gmax.data.size` caps the result size of *each* `gextract`, all its processes together, but does not change how much memory a result under it takes: lowering it only makes the call fail early with a "Result size ... exceeded" error. Three fixes, pick by what's tightest: write the result to a file (`gextract(..., file = "x.tsv")` or `file = "x.parquet"`, which `gmax.data.size` does not limit), set `gmultitasking = FALSE` for the heavy call, or partition the query by chromosome and process the partitions serially.

## Virtual track lifecycle

**A5. Defensive `gvtrack.rm` before every `gvtrack.create`.** Boilerplate of the form `if (length(gvtrack.ls(n)) == 1) gvtrack.rm(n)` (or `try(gvtrack.rm(n), TRUE)`) before every `gvtrack.create` is dead weight - `gvtrack.create` silently overwrites on name clash with another vtrack. The error only fires when the name clashes with a *regular track* or *intervals set*, which the defensive `gvtrack.rm` doesn't fix anyway.

## Intervals

**A6. Iterating `gintervals.normalize` + `gintervals.canonic` in a `while` loop until "stable".** Old code does `repeat { x <- gintervals.canonic(gintervals.normalize(x, W)); if (...) break }` to "settle" overlapping peaks. A single pass suffices by construction: `gintervals.normalize` writes width-`W` intervals centered on the input midpoints, and `gintervals.canonic` then merges overlaps in one sort+merge. The second iteration changes nothing because the input is already fixed-width and sorted.

**A7. `(start + end) / 2` for the midpoint.** Float division yields a non-integer center; downstream operations round inconsistently (sometimes via `as.integer`, sometimes via `floor`, sometimes via `round`). Always integer-divide: `(start + end) %/% 2L`.

**A8. Reflexive `gintervals.canonic` after every `rbind`.** Canonicalizing destroys per-row identity - paired matched-control rows, per-sample replicate identity, parallel rows for downstream joins all collapse into the merged set. Run `gintervals.canonic` *only* when you actually want overlaps merged (typical: union-of-peak-sets across conditions). When the rows mean "distinct things at the same location", skip canonic.

**A9. Base `data.frame(chrom, start, end)` instead of `gintervals(...)`.** `gintervals(chrom, start, end)` checks the intervals against the active genome when you build them and gives integer-typed coordinates; a plain `data.frame` is checked only when a query reads it, which then stops with an error (unknown chromosome, end past the chromosome) far from the code that built it. Before R 4.0, or with `stringsAsFactors = TRUE`, its `chrom` is also a factor that keeps stale levels after subsetting. Exception: when the row order matters (rows aligned with another table, or file row numbers used as ids), derive the new frame from one that is already validated, e.g. `transform(peaks, start = ..., end = ...)` on the output of `gintervals.import_bed(..., keep_order = TRUE)`, because `gintervals()` sorts (A14b).

**A9b. Joining misha output with an external table by the chrom string.** misha resolves chromosome aliases on input (`chr1`, `1`, `NC_000001.11`, ...), but a `merge` / `%in%` / dplyr join between misha output and a table read from another source compares strings: `"1"` never equals `"chr1"`, and the join comes back silently empty. Bring the external table to the database's names first (`gintervals.force_range(ext)` returns them and keeps row order and extra columns), or do the join itself with `gintervals.neighbors` (overlaps: `mindist = 0, maxdist = 0`).

## Extraction & expressions

**A10. Looping `gextract` over track names.** Calling `gextract` once per track and joining on `chrom/start/end` is N× slower than one `gextract(c("track1", "track2", ...), ...)`. The C++ engine processes all expressions jointly in one genome pass; the merge step is unnecessary work and a source of join bugs (factor levels, NA-vs-missing-row).

**A11. Post-extract `prof[is.na(prof)] <- 0` instead of inside the expression.** Sparse tracks (and many dense tracks) return NA at unmeasured bins. Filling at extract time via `gextract("ifelse(is.na(track), 0, track)", ...)` keeps the NA handling inside the C++ engine; the post-hoc base-R fill works but is slower and easier to forget.

**A12. `iterator = peaks` when you meant per-bin resolution.** With `iterator = <intervals>`, gextract collapses to one row per interval (with vtrack aggregation). For a per-bin profile inside the same intervals, use `iterator = 20` (or another bin size). For interval-relative bin indices use `giterator.intervals(... interval_relative = TRUE)`.

**A13. `iterator = 20` and assuming bin offsets are interval-relative.** Integer iterators are *chromosome-relative* - two peaks at different chromosome offsets get *misaligned* bin grids. If you need bin indices anchored to each peak's start, use `giterator.intervals(... interval_relative = TRUE)` (with the caveat that dense source tracks still align to their stored bin grid).

**A14. Skipping `arrange(intervalID)` (or `order(.$intervalID)`) on gextract output.** `gextract` returns rows in genomic order (by chromosome, then start), not input order, with or without `gmultitasking`. If the downstream code indexes by row position into the original peaks frame, the result is silently shuffled. Always `arrange(intervalID) |> select(-intervalID)` or equivalent. If you want the input intervals' columns on every output row (the most common reason to need `intervalID`), use `gextract(..., intervals_join = "intervals")` instead - the C++ side attaches them inline, keyed by `intervalID`, with no R join.

**A14b. `order(intervalID)` back into a frame you built with `gintervals()`.** `gintervals()` sorts its input (it ends in a `gintervsort` call), so `intervalID` indexes the *sorted* frame, not the one you handed it. A9 and A14 therefore interact: build an intervals frame in a meaningful non-genomic order (sampled rows, paired controls, an order you intend to index positionally), pass it through `gintervals()`, then `cbind` `res$value[order(res$intervalID)]` back onto your original frame, and you get a silent row shuffle. A plain `data.frame` round-trips (its `intervalID`s come back permuted and `order()` undoes it); the `gintervals()` one does not. Either sort your own frame first so the two orders agree, or carry your own id column and join on it - never index positionally from `order(intervalID)` into a frame you did not sort yourself.

**A14c. Rebuilding a frame with `gintervals()` before `gseq.extract`.** `gseq.extract` on a plain data frame returns one sequence per row, in the input order, and reverse-complements rows with `strand == -1`. `gintervals(chrom, start, end)` sorts the rows and, without `strands =`, drops the strand, so sequences extracted from its result no longer line up with the original rows and all come from the + strand. Pass the data frame itself (with its `strand` column) to `gseq.extract`.

**A14d. One-hot encoding `gseq.extract` output as is.** Sequences keep the genome's soft mask: in a database built from a soft-masked FASTA (UCSC hg38, for one) repeat bases come back lowercase. An encoder that only knows `ACGT` turns them into zeros or `N` without a warning. Call `toupper()` first, unless you want the mask.

**A14e. `(a + b) / 2` for per-element averaging across two tracks.** `(a + b) / 2` propagates NA whenever *either* input is NA, so any position where one track has data and the other doesn't comes out as NA instead of the value you have. Base R has no `pmean`; use `tgutil::pmean(a, b, na.rm = TRUE)` inside the expression, or spell out the NA cases: `ifelse(is.na(a), b, ifelse(is.na(b), a, (a + b) / 2))`.

## Quantiles / thresholds

**A15. Hardcoded threshold values.** `gscreen("track > 1870", ...)` makes the analysis uninterpretable across datasets and silently breaks on retraining or track replacement. Derive the threshold from `gquantiles(track, percentiles = p, ...)` so the rule is "top p-percentile of the empirical distribution" - re-evaluable on any new track.

**A17. `gquantiles` on a track with many NAs assumed to include zeros.** `gquantiles` silently drops NA positions when computing percentiles. For "top 1% of covered positions" that's right; for "top 1% of all positions including zero-coverage", wrap with `ifelse(is.na(track), 0, track)` first.

## Aggregator choice

**A18. `func = "avg"` for count-like tracks.** ATAC reads, ChIP coverage, contact counts have meaningful magnitudes - `avg` divides by bin count and discards the count. For enrichment analyses you almost always want `sum` (1D) or `weighted.sum` (2D / sparse).

**A19. Aggregating a stored `pwm` (LSE) track with `func = "sum"`.** LSE does not compose under summation. Re-aggregating per-bin LSE values needs `func = "lse"` so the result is the LSE over the region's windows. `sum` over LSE values produces a number that has no probabilistic interpretation.

**A20. `bidirect = TRUE` when motif orientation matters.** Bidirectional PWM scoring combines the two strands per position with a log-sum-exp (not a max), and discards which strand won. For oriented-motif analyses (CTCF orientation, stranded peak calling), pair two vtracks with `strand = +1` and `strand = -1`, `bidirect = FALSE`, so the orientation survives.

**A21. Verifying a `pwm.max` hit by re-scoring a span that is not the vtrack's window set.** Since misha 5.12.0 `gseq.pwm(mode = "max")` and `pwm.max` take the same strand union - LSE per position, then max over positions - so they do agree, but only window-for-window. The vtrack's `extend = TRUE` (the default) pads the interval's **END** by `nrow(pssm) - 1`, so `gseq.extract(iv)` on its own is short by that much and silently drops the last `nrow(pssm) - 1` anchors. Extract `gintervals(chrom, start, end + nrow(pssm) - 1)` and score that with `extend = FALSE`, or re-score with the same vtrack under `extend = FALSE`. Same rule for `gseq.pwm(mode = "count")` against `pwm.count`. Before 5.12.0 the two also disagreed on the strand union itself, by up to `log 2` (exactly `log 2` on a palindrome), and `gseq.pwm(mode = "count")` counted a self-reverse-complementary window twice.
