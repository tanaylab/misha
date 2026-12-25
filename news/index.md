# Changelog

## misha (development version)

#### Features

- New
  [`gtrack.2d.gen_insu_track()`](https://tanaylab.github.io/misha/reference/gtrack.2d.gen_insu_track.md)
  creates a Dense insulation track from one or more 2D contact tracks.
- [`gtrack.2d.gen_insu_track()`](https://tanaylab.github.io/misha/reference/gtrack.2d.gen_insu_track.md)
  takes `ignore_below`, as the lab’s Hi-C scripts pass it.
- New
  [`gpileup()`](https://tanaylab.github.io/misha/reference/gpileup.md)
  sums the cis contacts of POINTS tracks on a grid around each anchor,
  as in PyMisha, without building a rectangle per anchor and cell.
  Replicate tracks can be pooled, anchors summed, and chromosomes run in
  parallel.
- [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  reads 4DN `.pairs` files (plain, gzipped or bgzipped) and gains
  `min.mapq`.
- [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  accepts `fends` with `.pairs` files: reads are assigned to restriction
  fragment ends.
- New
  [`gtrack.2d.export_cool()`](https://tanaylab.github.io/misha/reference/gtrack.2d.export_cool.md)
  writes 2D contact tracks to `.cool` and `.mcool` files, for cooler,
  cooltools and HiGlass (needs the hdf5r package).
- New
  [`gdb.install_redb()`](https://tanaylab.github.io/misha/reference/gdb.install_redb.md)
  creates the restriction fragment files and tracks of a genome and an
  enzyme, as umi4cPackage’s Perl scripts do.
- The Genomes vignette explains how to get a mappability track for a
  genome, for the `mapab_track` of
  [`gdb.install_redb()`](https://tanaylab.github.io/misha/reference/gdb.install_redb.md).
- New
  [`gtrack.2d.import_cool()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_cool.md)
  creates a 2D rectangles track from a `.cool` or `.mcool` contact
  matrix, counts or balanced values (needs the hdf5r package).
- New
  [`gtrack.prefetch()`](https://tanaylab.github.io/misha/reference/gtrack.prefetch.md)
  reads the files of tracks into the page cache ahead of use, so that
  scans of tracks on a network file system are faster.
- [`gextract.matrix()`](https://tanaylab.github.io/misha/reference/gextract.matrix.md)
  takes 2D intervals of one size with `iterator = c(w, h)` and `band`,
  and returns one matrix of cells per interval.
- [`gextract.matrix()`](https://tanaylab.github.io/misha/reference/gextract.matrix.md)
  gains `pad`: with `pad = TRUE` an interval may run past the ends of
  its chromosome, and its bins outside are NaN.
- Scans of 2D tracks use much less memory by default: option
  `gtrack.num.chunks` is now 1000 instead of 0 (unlimited). Set
  `options(gtrack.num.chunks = 0)` for the old behaviour.
- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  gains `keep_order`, which returns the rows in the order of the input
  intervals.
- [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  accepts `exists`, `size`, `first`, `last` and `sample` for 2D tracks.
- [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  accepts `quantile` for rectangles and points tracks: each contact in
  the interval counts once.

#### Fixes

- [`gtrack.export_bedgraph()`](https://tanaylab.github.io/misha/reference/gtrack.export_bedgraph.md)
  and
  [`gsynth.save()`](https://tanaylab.github.io/misha/reference/gsynth.save.md)
  report a failed write (a full disk, a quota) and leave what was at the
  path as it was; a truncated `.gz` file or model was left behind a call
  that returned normally.
- `gsynth.save(compress = TRUE)` saves to the name it is given; a name
  without an extension got `.zip` added.
- **Behavior fix:**
  [`gtrack.create_pwm_energy()`](https://tanaylab.github.io/misha/reference/gtrack.create_pwm_energy.md)
  reads the rows of a PSSM set’s `.data` file in any order; rows out of
  order gave the track of another motif. Text, negative values or
  positions, and a motif without data are errors.
- [`gdb.create()`](https://tanaylab.github.io/misha/reference/gdb.create.md)
  reads FASTA files with CR line ends, and refuses sequence before the
  first header and contig names over 1024 characters.
- An import of a bgzipped text file that does not end with the BGZF
  end-of-file block warns that the file may be cut short.
- [`gtrack.info()`](https://tanaylab.github.io/misha/reference/gtrack.info.md)
  of a track with a damaged index is an error.
- [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  refuses an empty coordinate in a tab-delimited file; an empty start
  was read as 0.
- [`gtrack.import_set()`](https://tanaylab.github.io/misha/reference/gtrack.import_set.md)
  reports a failed file that has the name of an imported file of another
  directory.
- The import, export and `file =` arguments accept paths that start with
  `~`.
- [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  takes an integer `spat.factor`, whose error left Ctrl-C disabled for
  the rest of the session, and refuses missing, infinite and negative
  factors.
- [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md),
  [`gseq.kmer()`](https://tanaylab.github.io/misha/reference/gseq.kmer.md)
  and
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md):
  `neutral_chars` and `gap_chars` may be in lower case, `spat.min`,
  `spat.max` and `extend` near the largest integer do not overflow,
  empty results have the columns of the others, and intervals named by a
  chromosome alias are clipped at the chromosome end.
- **Behavior fix:** `gseq.pwm(neutral_chars_policy = "na")` returns `NA`
  for a sequence with one of `neutral_chars` anywhere in a scanned
  window, as documented. After another character that is not scored
  (`"RAN"` with `neutral_chars = "N"`) the window was left out instead.
  The other policies and calls without `neutral_chars` do not change.
- [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  of a potts function accepts `e =` as an argument.
- [`gseq.kmer.dist()`](https://tanaylab.github.io/misha/reference/gseq.kmer.dist.md)
  counts the k-mers of intervals of 2^31 bases or more, and
  [`gintervals.to_mat()`](https://tanaylab.github.io/misha/reference/gintervals.to_mat.md)
  labels coordinates over 2^31.
- **Behavior fix:**
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md),
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  and
  [`gsynth.replace_kmer()`](https://tanaylab.github.io/misha/reference/gsynth.replace_kmer.md)
  with `output_format = "vector"` return the sequences in the order of
  the rows of `intervals`. Intervals not sorted by chromosome and start
  gave them in genome order
  ([`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  and
  [`gsynth.replace_kmer()`](https://tanaylab.github.io/misha/reference/gsynth.replace_kmer.md)
  over more than 1e9 bases excepted). Each interval gets the same
  sequence as before. Check earlier results that paired these sequences
  with the rows of unsorted intervals.
- **Behavior fix:**
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  and
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  do not draw a base of probability 0. The last base, T, was drawn about
  once in 3e7 bases whatever its probability; only these bases change
  for a given seed, with the few that follow them in
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md).
- [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  and
  [`gsynth.replace_kmer()`](https://tanaylab.github.io/misha/reference/gsynth.replace_kmer.md)
  with `output_format = "vector"` over more than 1e9 bases stop when a
  process fails; the text of the error was returned as a sequence, or a
  sequence was left out.
- The help of
  [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  and
  [`ggenome.transplant()`](https://tanaylab.github.io/misha/reference/ggenome.transplant.md)
  describes the `strand` column of the intervals: with a donor database,
  the sequence of a row with strand -1 is implanted reverse
  complemented.
- [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  and `gcor(method = "spearman")` work where `gmax.data.size` allows
  more values than shared memory can be allocated for, as its default
  does on a machine of 4 cores and 16 GB: they hold the values in half
  the RAM, and
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  samples beyond it, with a warning. They stopped with “Failed to
  allocate shared memory”. The same holds for
  `gcor(method = "spearman.exact")`,
  [`glookup()`](https://tanaylab.github.io/misha/reference/glookup.md)
  and
  [`gintervals.mapply()`](https://tanaylab.github.io/misha/reference/gintervals.mapply.md)
  with a small numeric iterator over a large scope.
- **Behavior fix:**
  [`gsegment()`](https://tanaylab.github.io/misha/reference/gsegment.md)
  no longer extends a segment over the gaps of the scope: each interval
  of `intervals` has segments of its own.
- **Behavior fix:**
  [`gintervals.summary()`](https://tanaylab.github.io/misha/reference/gintervals.summary.md)
  and
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  of a sparse track saved as a big intervals set no longer give the
  values of a whole chromosome to its first interval.
- [`gdist()`](https://tanaylab.github.io/misha/reference/gdist.md),
  [`gbins.summary()`](https://tanaylab.github.io/misha/reference/gbins.summary.md)
  and
  [`gbins.quantiles()`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md)
  stop when the breaks define more than 2^31 - 1 bins, instead of
  crashing.
- [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  over a 1D and 2D scope with a 2D iterator returns the 2D intervals
  also in one process.
- **Behavior fix:** `gintervals.liftover(canonic = TRUE)` with
  `value_col` no longer merges adjacent pieces of different values,
  which kept the first value and lost the others.
- [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  with `value_col` returns `NA` instead of -2147483648 as the `chain_id`
  of a piece with several chains.
- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  stops when a file of the source track is damaged or cannot be read,
  instead of leaving its chromosome out.
- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  aggregates both values where chains with the same id on two source
  chromosomes (joined chain files) land on one target; one was dropped.
- [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  by a chain that names none of the source track’s chromosomes warns and
  writes an empty track of the source’s type. The one of an indexed
  dense track had no bin size and ended the R session when it was read,
  a 2D one was a sparse track, and a source of one file per chromosome
  was an error.
- Reading a dense track without a bin size is an error instead of ending
  the R session.
- **Behavior fix:** a value equal to a break is always counted in the
  bin that ends at it, `(x1, x2]`. With evenly spaced breaks that have
  fractional steps or a fractional first break
  (`seq(0.1, 1, by = 0.1)`),
  [`gdist()`](https://tanaylab.github.io/misha/reference/gdist.md),
  [`gpartition()`](https://tanaylab.github.io/misha/reference/gpartition.md),
  [`glookup()`](https://tanaylab.github.io/misha/reference/glookup.md),
  [`gtrack.lookup()`](https://tanaylab.github.io/misha/reference/gtrack.lookup.md),
  [`gbins.summary()`](https://tanaylab.github.io/misha/reference/gbins.summary.md),
  [`gbins.quantiles()`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md),
  [`gcis_decay()`](https://tanaylab.github.io/misha/reference/gcis_decay.md)
  and `global.percentile` virtual tracks could count it in the next bin.
  With far outer breaks at equal distances (-1e9, 0.1, 1e9) a value next
  to a break, such as 0.1 as a track stores it, could be counted on the
  wrong side of it. Other values, whole-number breaks and unevenly
  spaced breaks were right.
- [`gintervals.import_gff()`](https://tanaylab.github.io/misha/reference/gintervals.import_gff.md)
  reads GFF3 files with strand `?` (loaded as 0) and with sequences
  after a `##FASTA` line; both were errors.
- **Behavior fix:** intervals with chromosome aliases (`1` for `chr1`)
  are no longer left out, without an error, where a function goes over a
  big intervals set or writes one
  ([`gintervals.intersect()`](https://tanaylab.github.io/misha/reference/gintervals.intersect.md),
  [`gintervals.diff()`](https://tanaylab.github.io/misha/reference/gintervals.diff.md),
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md),
  `intervals.set.out`).
- [`gintervals.load()`](https://tanaylab.github.io/misha/reference/gintervals.load.md)
  of an updated indexed big set of a loaded dataset returns the updated
  rows; it returned the old ones.
- Processes that update different chromosomes of one big intervals set
  at once with
  [`gintervals.update()`](https://tanaylab.github.io/misha/reference/gintervals.update.md)
  all keep their rows; those of one could be left out by
  [`gintervals.load()`](https://tanaylab.github.io/misha/reference/gintervals.load.md).
- A
  [`gintervals.update()`](https://tanaylab.github.io/misha/reference/gintervals.update.md)
  that fails to make a big intervals set small, or a small one big,
  keeps the set: in a directory the user cannot write to, its data were
  deleted. There the set now stays big.
- A 2D track file that was cut short or damaged is an error. It was read
  as a part of its contacts, or crashed R.
- A read error in the middle of an input file of
  [`gtrack.2d.import()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md),
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  and other text importers is an error; the rest of the file was left
  out of the track.
- 2D scopes no longer crash R in a genome of more than 65,535 contigs.
- **Behavior fix:** computed 2D tracks of expected contacts from
  fragment ends count the pairs inside a `band`, not those outside it.
- [`gtrack.2d.gen_insu_track()`](https://tanaylab.github.io/misha/reference/gtrack.2d.gen_insu_track.md):
  a contact of infinite value no longer removes the insulation of every
  later bin of its chromosome.
- **Behavior fix:**
  [`gintervals.import_bed()`](https://tanaylab.github.io/misha/reference/gintervals.import_bed.md)
  keeps names that look like numbers as they are (`0012` became `12`).
- [`gintervals.normalize()`](https://tanaylab.github.io/misha/reference/gintervals.normalize.md)
  takes the name of an intervals set with a vector of sizes.
- **Behavior fix:**
  [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  stops on a FASTA record whose header has no name (`> chr1`) or on
  bases before the first record; their bases were added to the record
  after them, which moved every coordinate of that chromosome.
- **Behavior fix:**
  [`gsynth.save()`](https://tanaylab.github.io/misha/reference/gsynth.save.md)
  writes the breaks of the model so that they read back exactly; breaks
  taken from track values (quantiles) moved, and bins of the loaded
  model held another stratum.
- **Behavior fix:**
  [`gsynth.score()`](https://tanaylab.github.io/misha/reference/gsynth.score.md)
  takes a bin as sparse only when it has no context at all; with
  `pseudocount = 0` one context the bin never saw made the whole bin
  sparse.
- `gsynth.score(overwrite = TRUE)` keeps the existing track if scoring
  its replacement fails.
- **Behavior fix:**
  [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  and
  [`ggenome.transplant()`](https://tanaylab.github.io/misha/reference/ggenome.transplant.md)
  refuse an output that is a file they read (the reference FASTA, the
  donor, their `.fai`) or a file of the current database; the reference
  was emptied and then deleted.
- [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  replaces its output, its `.fai` and an existing `trackdb_path` only
  once the new ones are complete, and reports a failed write (a full
  disk, a quota) instead of returning with a truncated FASTA.
- `gsynth.replace_kmer(output_format = "fasta")` reports a failed write
  instead of leaving a truncated file.
- **Behavior fix:**
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  of a model trained with `pseudocount = 0` draws the base after a
  context its bin never saw from the model’s base composition; it was
  always T.
- Converting one database, track or interval set to the indexed format
  in two sessions at once, or while
  [`gtrack.modify()`](https://tanaylab.github.io/misha/reference/gtrack.modify.md)
  or
  [`gintervals.update()`](https://tanaylab.github.io/misha/reference/gintervals.update.md)
  changes it, no longer loses its sequence, values or intervals: one
  session waits for the other. PyMisha takes the same locks.
- `gdb.install_intervals(overwrite = TRUE)` keeps the existing sets when
  the new ones cannot be saved, and stops on a gzip file cut short or a
  RepeatMasker file that is not one.
- `gdir.rm("link/", recursive = TRUE)` removes the link, not the files
  it leads to.
- [`gtrack.mv()`](https://tanaylab.github.io/misha/reference/gtrack.mv.md)
  no longer deletes a track that another session creates in the
  directory it leaves empty.
- The unfinished track of a session that still runs is no longer removed
  after 24 hours.
- [`gdb.create()`](https://tanaylab.github.io/misha/reference/gdb.create.md)
  keeps the chromosome aliases of the loaded database.
- [`gtrack.attr.import()`](https://tanaylab.github.io/misha/reference/gtrack.attr.import.md)
  removes an attribute whose value is `NA` instead of storing `"NA"`.
- A child process of a multitasked call that is ended by SIGTERM from
  outside is an error, as one ended by SIGKILL was;
  [`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  and [`gdist()`](https://tanaylab.github.io/misha/reference/gdist.md)
  returned wrong results.
- A misha call that finds no rows, made by a function in a track
  expression or by the function of
  [`gintervals.mapply()`](https://tanaylab.github.io/misha/reference/gintervals.mapply.md),
  no longer ends the child process that makes it, which lost that
  process’s results.
- The `sum` virtual track of a Dense track is right after a value over
  10^12 times larger than the others has left a sliding window; it
  stayed wrong to the end of the chromosome.
- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  with `options(gmultitasking.strategy = "tracks")` and no iterator
  takes the iterator from all the expressions; values could land on the
  wrong rows.
- **Behavior fix:** `max.pos.abs`, `max.pos.relative`, `min.pos.abs` and
  `min.pos.relative` virtual tracks with a filter that splits the
  interval return the right position on indexed tracks; they returned a
  wrong one or `NaN`.
- **Behavior fix:** `nearest` virtual tracks of a sparse or array track
  return the average of an interval that holds the first value of the
  chromosome also next to another virtual track of the same track; they
  returned that first value.
- **Behavior fix:** `quantile` virtual tracks with a filter weigh all
  the unmasked values equally also when they are more than
  `gmax.data.size` (10,000 for a data frame source); the result was far
  off.
- **Behavior fix:** `quantile` virtual tracks of a data frame source are
  exact up to `gmax.data.size` values in an interval, as for tracks, not
  up to 10,000.
- **Behavior fix:** a factor column of a data frame source of a virtual
  track is not taken as its values.
- `distance.edge` virtual tracks accept a data frame source with a
  numeric column, as `distance` does.
- Virtual tracks of a data frame source or of sequence that specify
  `dim` fail under a 1D iterator, as those of a track do; `dim` was
  ignored.
- **Wrong windows fixed:**
  [`gextract.windows()`](https://tanaylab.github.io/misha/reference/gextract.windows.md)
  of a list of interval sets of which some have a `strand` column and
  some do not (such as stranded peaks with an unstranded background)
  read the minus-strand rows as plus strand, in both `x` and `y`. It
  also did when one set gave the strand as numbers and another as labels
  (`"-"`). Now each row is read on its own strand. Extract again what
  such calls gave: models trained on it saw the minus-strand windows
  unreversed.
- **Behavior fix:** `pwm.edit_distance`, `pwm.edit_distance.pos` and
  `pwm.max.edit_distance` with `max_edits` of 5 or more count the
  windows that need 5 or more substitutions; most of them came back as
  `NA`. Calls with `max_indels` were right.
- **Behavior fix:** `pwm.edit_distance`, `pwm.edit_distance.pos` and
  `pwm.max.edit_distance` without `max_edits` are right for motifs of
  about 85 columns and more; their counts were too small.
- A very large `max_edits` in these virtual tracks (such as
  `.Machine$integer.max`) means no limit; it ended the R session.
- **Behavior fix:** `pwm.edit_distance.lse` and
  `pwm.edit_distance.lse.pos` with `direction = "below"` are right when
  the threshold is far below the score (about 30 log units or more, or a
  sharp PSSM with `prior = 0`); they returned `NA` or too few edits.
- **Behavior fix:** a `score.thresh` equal to the motif’s best possible
  score (its lowest, with `direction = "below"`) asks for the best base
  in every column, in the `pwm.edit_distance` virtual tracks,
  `pwm.n_mutations` and
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md).
  Rounding decided before: many windows were `NA`, and others with than
  without `max_edits`.
- Edits of sequence virtual tracks keep all their bases past the end of
  a sequence file shorter than its chromosome.
- **Behavior fix:** the 2D intervals cut to a `band` no longer include
  one base past its `d2` diagonal. Shifted 2D virtual tracks change
  slightly.
- `gdb.install_gc_track(overwrite = TRUE)` keeps the existing track if
  building its replacement fails.
- The `gseq.edit.*` builders and
  [`gtrack.writer()`](https://tanaylab.github.io/misha/reference/gtrack.writer.md)
  refuse fractional coordinates.
- **Behavior fix:** `pwm.edit_distance`, `pwm.edit_distance.pos`,
  `pwm.max.edit_distance` and
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md)
  with `direction = "below"` and `bidirect = TRUE` count the
  substitutions that bring both strands below the threshold together;
  they could return too few.
- Chromosome aliases of `chrom_aliases.tsv` are accepted wherever a
  chromosome is named, including interval data frames given to
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md),
  [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  and the set operations, and imported files.
- **Behavior fix:**
  [`gintervals.2d.union()`](https://tanaylab.github.io/misha/reference/gintervals.2d.union.md)
  and
  [`gintervals.2d.intersect()`](https://tanaylab.github.io/misha/reference/gintervals.2d.intersect.md)
  resolve chromosome aliases (`1` for `chr1`); they returned `NA`
  chromosomes or no rows.
- [`gseq.kmer.dist()`](https://tanaylab.github.io/misha/reference/gseq.kmer.dist.md)
  with a `mask` leaves out the masked bases of strand -1 intervals; it
  left out those at the mirrored positions.
- **Behavior fix:**
  [`gdb.build_genome()`](https://tanaylab.github.io/misha/reference/gdb.build_genome.md)
  from NCBI names the contigs of a GCA assembly by `chrom_naming` and
  writes valid aliases for them.
- Opening a database from many sessions at once no longer leaves its
  `.db.cache` marked dirty, which made every later session rescan.
- **Behavior fix:** `neighbor.count` virtual tracks count a source
  interval at distance exactly `params`, as `distance.edge` and
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md)
  report it.
- A `.db.cache` lock left by a killed session is recognised as stale
  also when the file server’s clock differs from the host’s.
- **Behavior fix:**
  [`gintervals.annotate()`](https://tanaylab.github.io/misha/reference/gintervals.annotate.md)
  saves its result to `intervals.set.out` also when no neighbor is
  found.
- **Behavior fix:** a quantile that falls on an infinite value is that
  infinity instead of `NaN`
  ([`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md),
  [`gbins.quantiles()`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md)
  and `quantile` virtual tracks).
- **Behavior fix:** the `utr5` and `utr3` sets of
  [`gintervals.import_genes()`](https://tanaylab.github.io/misha/reference/gintervals.import_genes.md)
  are the parts of the exons outside the coding region (they were 1 bp);
  sets created earlier need to be imported again.
- `gtrack.array.extract(intervals.set.out = )` no longer fails on an
  empty result.
- **Behavior fix:**
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  draws the bases without a k-mer context (the first `k` of an interval,
  those after an N) from the model’s base composition instead of
  uniformly.
- **Behavior fix:** the default `gmax.processes`, and the processes and
  threads of a call, count the CPUs the R session may use (its affinity
  mask and cgroup limit) instead of all the CPUs of the node.
- **Behavior fix:** in a session with a memory limit (a batch job, a
  container) the default `gmax.data.size` and `gmax.mem.usage` and the
  memory for the results of child processes follow the limit, not the
  RAM of the node.
- **Behavior fix:** in such a session a call that needs more memory than
  the limit leaves fails with an error, or samples in
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  instead of the session being killed.
- **Behavior fix:** a session that may use fewer CPUs than the node has
  (a batch job, a container) defaults to `gmax.processes` of all of
  them, at most 32, not 70%. With more than 70% of the node’s CPUs, the
  default `gmax.data.size` is divided by that count and is smaller.
- Scripts written for misha before 4.2.0 that pass `ALLGENOME`,
  `ALLGENOME[[1]]` or `ALLGENOME[[2]]` as the intervals of a function
  run again, with a deprecation warning; many functions failed with
  “object ‘ALLGENOME’ not found”.
- **Behavior fix:**
  [`gwilcox()`](https://tanaylab.github.io/misha/reference/gwilcox.md)
  returns chromosome coordinates also for a scope that does not start at
  0, its intervals end within the scope, and those of different scope
  intervals are not merged.
- `gwilcox(intervals.set.out = )` saves the intervals of all the scope
  intervals of a chromosome, not only of the last one.
- **Behavior fix:**
  [`gtrack.create_pwm_energy()`](https://tanaylab.github.io/misha/reference/gtrack.create_pwm_energy.md)
  divides each PSSM row by its sum before it adds the prior, so its
  values are those of the `pwm` virtual track also for rows that do not
  sum to 1.
- `gwilcox(intervals.set.out = )` saves a valid set when the last
  chromosome of the scope has no significant interval; such a set could
  not be loaded.
- `gtrack.info(validate = TRUE)` works on indexed 2D tracks.
- `gdb.install_intervals(overwrite = TRUE)` removes an existing set also
  when the source has no intervals for it.
- [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  and
  [`ggenome.transplant()`](https://tanaylab.github.io/misha/reference/ggenome.transplant.md)
  refuse a `trackdb_path` that is the output directory or one above it;
  with `overwrite = TRUE` that directory was deleted.
- Errors that name a track which is on disk but not known to the
  session, such as one another session created, say so and suggest
  [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md).
- **Behavior fix:**
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  skips the lines of a `.pairs` file that are marked as duplicates
  (`pair_type` DD) and reports their number.
- A failed write of track or interval set attributes, a track variable,
  the read-only attributes, the column names of an array track or an
  updated interval set
  ([`gintervals.update()`](https://tanaylab.github.io/misha/reference/gintervals.update.md))
  leaves the old file as it was. It was lost or cut off.
- [`gtrack.attr.set()`](https://tanaylab.github.io/misha/reference/gtrack.attr.set.md),
  [`gtrack.attr.import()`](https://tanaylab.github.io/misha/reference/gtrack.attr.import.md),
  [`gintervals.attr.set()`](https://tanaylab.github.io/misha/reference/gintervals.attr.set.md),
  [`gintervals.attr.import()`](https://tanaylab.github.io/misha/reference/gintervals.attr.import.md)
  and updates of small sets by
  [`gintervals.update()`](https://tanaylab.github.io/misha/reference/gintervals.update.md)
  from several processes at once are all kept; most were lost.
- Multitasked
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  and
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  are exact up to `gmax.data.size` values, as in one process; they
  sampled as soon as one process had more than its share.
- **Behavior fix:**
  [`gtrack.attr.import()`](https://tanaylab.github.io/misha/reference/gtrack.attr.import.md)
  checks the whole table first: one that changes a read-only attribute,
  or names a track that cannot be written, changes no track.
- **Behavior fix:**
  [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  of a BED file no longer stops at a row with more columns than the ones
  before it, which left the rest of the file out of the track.
- Ctrl-C is no longer lost when it comes as a call ends, or before a
  misha call that a track expression makes; a script used to carry on.
- Ctrl-C stops
  [`gdb.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gdb.convert_to_indexed.md);
  it was reported as a failure of one track and the conversion went on.
- The processes of a multitasked call end with the R process that made
  it (on Linux), such as a worker of
  [`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
  that is killed or interrupted; they ran on, and `mclapply()` could
  wait for them.
- `gintervals.ls(db = )` lists the sets of the database when no dataset
  is loaded; in a new session it returned none.
- `gdb.install_intervals(overwrite = TRUE)` removes the `rmsk_<class>`
  sets of repeat classes that the new source does not have.
- **Behavior fix:** a filtered virtual track of an intervals data frame
  counts the values of an unmasked part that holds both `Inf` and
  `-Inf`; it returned `NaN`, or 0 for `size` and `exists`.
- **Behavior fix:** for data frame sources `min` of infinite values is
  `Inf` and `max` of `-Inf` values is `-Inf`, not `NaN`.
- **Behavior fix:** with zeros in the PSSM and `prior = 0`,
  `gseq.pwm_edits(direction = "below")` counts one substitution to a
  base of probability 0 as enough; it returned too many edits or no row.
- **Behavior fix:** `pwm.n_mutations`, `pwm.edit_distance.lse` and
  `pwm.edit_distance.lse.pos` virtual tracks are right for such PSSMs
  too, in both directions.
- **Behavior fix:**
  [`gtrack.modify()`](https://tanaylab.github.io/misha/reference/gtrack.modify.md)
  calls of several processes on one track are all kept: a call waits for
  the one before it. In an indexed database modifications of different
  chromosomes were lost, in the per-chromosome format those of one
  chromosome.
- **Behavior fix:**
  [`gtrack.smooth()`](https://tanaylab.github.io/misha/reference/gtrack.smooth.md)
  of an expression with an infinite value, such as
  [`log2()`](https://rdrr.io/r/base/Log.html) of 0, changes only the
  bins whose window holds it; many bins outside the window were `NaN`
  too.
- [`gtrack.smooth()`](https://tanaylab.github.io/misha/reference/gtrack.smooth.md)
  reports a disk that fills while the last bins of a chromosome are
  written; it ended the R session.
- [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  reports an error of the file system that shows only when the copy is
  closed; it could leave a copy with wrong values.
- [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  without `overwrite = TRUE` is an error when another session creates
  the destination track during the copy; it replaced that track.
- A damaged count in the file of an array track is an error; it could
  end the R session.
- **Behavior fix:** virtual tracks of one indexed dense or sparse track
  projected with `gvtrack.iterator(dim = 1)` and `dim = 2` keep to their
  own chromosomes; a 2D scan over several chromosome pairs could read
  one of them from the wrong chromosome.
- `gextract(file = )` and `gtrack.array.extract(file = )` report a
  failed write, as on a full disk, also for a small file; it was lost.
- **Behavior fix:**
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  of the intervals of a 2D track with an iterator of rectangles returns
  in several processes the `intervalID` it returns in one; it counted
  from 1 in each process.
- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  with an iterator of rectangles and a `band` no longer runs forever
  when the scope is a 2D track or a big intervals set whose last
  interval is outside the band.
- `gextract(intervals_join = "intervals")` keeps the class of `Date`,
  `POSIXct` and other such columns.
- **Behavior fix:** a track expression that holds more than one R
  expression (`"a; b"`) is an error; only the first was evaluated.

#### Performance

- [`gtrack.attr.export()`](https://tanaylab.github.io/misha/reference/gtrack.attr.export.md)
  and
  [`gtrack.ls()`](https://tanaylab.github.io/misha/reference/gtrack.ls.md)
  with attribute filters read the attributes of many tracks on several
  threads: over 10 times faster for tracks on a network file system that
  were not read before.
- [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md),
  and
  [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  when it has to scan the database, list the directories of tracks on
  several threads: 2 to 3 times faster on a database of 68,000 tracks on
  a network file system.
- [`gintervals.rm()`](https://tanaylab.github.io/misha/reference/gintervals.rm.md)
  of a small interval set, and saving over one, no longer start a
  process to remove its file.
- Functions that take a named interval set
  ([`gintervals.load()`](https://tanaylab.github.io/misha/reference/gintervals.load.md),
  the set operations,
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  and others) no longer look up the names of the owner and the group of
  its file, which took about 0.5 ms per call where users are listed on a
  network server.
- [`gseq.kmer.dist()`](https://tanaylab.github.io/misha/reference/gseq.kmer.dist.md)
  is several times faster (the whole human genome at `k = 6` in 5 s
  instead of 37 s); results are unchanged.
- [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  starts only as many processes as its sequences are worth, and one for
  a small input: scoring up to tens of thousands of sequences, as in a
  loop over a motif library, is several times faster. Results are
  unchanged.
- Calls on dense tracks
  ([`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md),
  [`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  and others) and
  [`gtrack.info()`](https://tanaylab.github.io/misha/reference/gtrack.info.md)
  start 2-5 times faster in a genome with hundreds of contigs, such as
  hg38 with its 455.
- [`gtrack.exists()`](https://tanaylab.github.io/misha/reference/gtrack.exists.md),
  [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  and the other functions that take a track name look it up several
  times faster in a database of many tracks.
- Writes of track attributes, track variables and the other metadata
  files are 10-15% faster on a network file system.
- Calls that do little work (set operations on a few intervals,
  [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md),
  [`gtrack.info()`](https://tanaylab.github.io/misha/reference/gtrack.info.md))
  have less fixed overhead.
- Scattered intervals of dense tracks and of the sequence
  ([`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md),
  [`gextract.windows()`](https://tanaylab.github.io/misha/reference/gextract.windows.md),
  [`gseq.extract()`](https://tanaylab.github.io/misha/reference/gseq.extract.md),
  [`gseq.onehot()`](https://tanaylab.github.io/misha/reference/gseq.onehot.md))
  read several times faster when their files are not in the page cache,
  as on a network file system.
- A region of a 2D track is read without reading the rest of its
  chromosome pair, so extracting it takes less time and memory.
- 2D virtual tracks over a grid or many intervals,
  [`gextract.matrix()`](https://tanaylab.github.io/misha/reference/gextract.matrix.md),
  and a 2D track read at the contacts of another are 1.3 to 5 times
  faster.
- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  and the other scans of a 2D track over scattered 2D intervals read
  only the contacts the intervals reach, and are many times faster.
- Scans of a rectangles or points 2D track over its own contacts
  ([`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md),
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  [`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gcis_decay()`](https://tanaylab.github.io/misha/reference/gcis_decay.md))
  are several times faster.
- A 2D track read at the contacts of another 2D track, or through
  shifted 2D virtual tracks, takes up to a fifth less time.
- [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  reads, unzips and writes a file a block at a time: its memory no
  longer grows with the file, and compressed text is not unzipped to
  disk first.
- [`gvtrack.filter()`](https://tanaylab.github.io/misha/reference/gvtrack.filter.md)
  with the name of an intervals set reads the set once per session, not
  at every call, while its file is unchanged.
- `pwm.edit_distance.lse` and `pwm.edit_distance.lse.pos` virtual tracks
  are several times faster; the values are unchanged.
- `kmer.count`, `kmer.frac`, `masked.count` and `masked.frac` virtual
  tracks are 1.3 to 6 times faster; the values are unchanged.
- A single `avg`, `nearest`, `min` or `max` virtual track of a dense
  track with `sshift`/`eshift` wider than the iterator’s step is
  computed from the previous window instead of reading each window
  whole: 7 to 11 times faster for a 10 kb window over 20 bp bins; the
  values are unchanged.
- Multitasked scans
  ([`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gdist()`](https://tanaylab.github.io/misha/reference/gdist.md),
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  and others) are 15 to 25% faster; results are unchanged.
- `gextract(file = )` writes a tab-delimited file 1.5 to 4 times faster;
  the file is unchanged.

## misha 5.24.0

#### Features

- [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  gains `edits` and `anchor`, as in PyMisha 0.31.0: a sequence virtual
  track (pwm, edit distance, kmer, masked, potts) reads the genome with
  implants, insertions, deletions, transplants, reverse complements and
  shuffles applied. `anchor` says which part of each piece read stays in
  place when an edit changes the length; `anchor = NULL` makes every
  edit keep the length.
- New
  [`gseq.edit.implant()`](https://tanaylab.github.io/misha/reference/gseq.edit.md),
  [`gseq.edit.insert()`](https://tanaylab.github.io/misha/reference/gseq.edit.md),
  [`gseq.edit.delete()`](https://tanaylab.github.io/misha/reference/gseq.edit.md),
  [`gseq.edit.transplant()`](https://tanaylab.github.io/misha/reference/gseq.edit.md),
  [`gseq.edit.revcomp()`](https://tanaylab.github.io/misha/reference/gseq.edit.md)
  and
  [`gseq.edit.shuffle()`](https://tanaylab.github.io/misha/reference/gseq.edit.md)
  make the edits table from intervals, one edit per interval.
- New
  [`gintervals.repeat()`](https://tanaylab.github.io/misha/reference/gintervals.repeat.md)
  repeats intervals for libraries of edited copies. An edits table with
  a `row` column (the builders’ `row =`) gives each iterator row of
  `gextract(expr, lib, iterator = lib)` its own edits; rows are counted
  from 1, as `intervalID`.
- [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  takes a function as `src`: it gets the iterator intervals (after
  `sshift` and `eshift`) and returns one number per row. It works
  wherever a track expression does, with multitasking, and in
  [`gextract.variants()`](https://tanaylab.github.io/misha/reference/gextract.variants.md)
  for a function with a `variants` parameter. A function with an `edits`
  parameter takes `edits` and `anchor` and is called with the edits that
  meet its intervals.
- [`gextract.variants()`](https://tanaylab.github.io/misha/reference/gextract.variants.md)
  refuses virtual tracks that have edits.

#### Behavior fixes

- **Behavior fix:**
  [`gtrack.writer()`](https://tanaylab.github.io/misha/reference/gtrack.writer.md)
  and
  [`gintervals.save()`](https://tanaylab.github.io/misha/reference/gintervals.save.md)
  lock the tracks directory while they publish, so two processes
  publishing one name no longer lose each other’s tracks or both
  succeed. The lock is held for the name checks and the renames only.
  Another process waits up to 60 s, and a second publication from inside
  one is refused; a [`close()`](https://rdrr.io/r/base/connections.html)
  that does not get the lock leaves the writer open. A failed writer
  rolls back only the tracks it published, and an old track it cannot
  put back is kept under a hidden name that the error gives.

## misha 5.23.0

#### Features

- [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  and
  [`gdb.init()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  open a FASTA file with its `.fai` index as a read-only genome without
  tracks: sequence functions and sequence virtual tracks read it through
  the index, and creating tracks, interval sets or directories stops
  with an error. Chromosomes keep the names and the order of the `.fai`.
  The index is checked when the file is opened, and a read whose index
  does not match the file is an error.
- [`gseq.extract()`](https://tanaylab.github.io/misha/reference/gseq.extract.md)
  and
  [`gseq.onehot()`](https://tanaylab.github.io/misha/reference/gseq.onehot.md)
  gain `mask`: bases inside the given genome intervals come back as N
  (one-hot: all-zero columns), at the same genome positions on strand -1
  rows. Mask coordinates that are not whole numbers are rounded down.
- New
  [`gseq.pwm_sample()`](https://tanaylab.github.io/misha/reference/gseq.pwm_sample.md)
  draws sequences from a position weight matrix, each position
  independently.
- [`gdb.subset()`](https://tanaylab.github.io/misha/reference/gdb.subset.md)
  writes a self-contained database with chosen tracks (names or shell
  patterns), interval sets and chromosomes, with their sequence, to copy
  to a machine that cannot see the source. With `chroms`, Dense, Sparse
  and Array tracks are cut to the kept chromosomes.
- [`gwith.vtracks()`](https://tanaylab.github.io/misha/reference/gwith.vtracks.md)
  evaluates code and then undoes the virtual tracks it created, changed
  or removed;
  [`gwith.db()`](https://tanaylab.github.io/misha/reference/gwith.db.md)
  evaluates code with another database as the current one and then
  restores the session. Both restore also when the code fails.
- [`gdb.install_gc_track()`](https://tanaylab.github.io/misha/reference/gdb.install_gc_track.md)
  creates the `seq.G_or_C` track (1 at every G or C base) from a
  database’s sequence; `gdb.build_genome(gc_track = TRUE)` creates it
  after the build.
- [`gdb.install_intervals()`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md)
  and
  [`gdb.build_genome()`](https://tanaylab.github.io/misha/reference/gdb.build_genome.md)
  gain `naming = "tgdb"`, which stores the sets under the Tanay lab
  names (`intervs.global.tss`, `intervs.global.exon`,
  `intervs.global.rmsk_line`, `ENCODE.blacklist`, …), and a
  `"blacklist"` set, the ENCODE blacklist from `blacklist =` (a file or
  URL) or downloaded for hg19, hg38, mm10, dm3, dm6, ce10 and ce11. It
  is not installed by default.
- [`gtrack.writer()`](https://tanaylab.github.io/misha/reference/gtrack.writer.md)
  creates Dense tracks one chromosome at a time, for values computed per
  chromosome (such as model predictions with one column per output). The
  tracks appear together when the writer is closed; `overwrite = TRUE`
  keeps the old tracks if the write fails.
- [`gtrack.array.create()`](https://tanaylab.github.io/misha/reference/gtrack.array.create.md)
  creates an Array track from intervals and a matrix of values.
- [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  gains `func`, the per-bin aggregation of
  [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md),
  for Dense tracks from BED, WIG, bedGraph, bigWig and tab-delimited
  files (`func = "coverage"` on a BED file gives a pileup track).
- [`gtrack.export_bedgraph()`](https://tanaylab.github.io/misha/reference/gtrack.export_bedgraph.md)
  gains `header`; `header = FALSE` leaves out the `track type=bedGraph`
  line.
- [`gintervals.covered_bp()`](https://tanaylab.github.io/misha/reference/gintervals.covered_bp.md)
  gains `src`, to count only the bases inside another set of intervals.
- [`gtrack.2d.get_insu_doms()`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_doms.md),
  [`gtrack.2d.get_insu_borders()`](https://tanaylab.github.io/misha/reference/gtrack.2d.get_insu_borders.md)
  and
  [`gintervals.is_indexed()`](https://tanaylab.github.io/misha/reference/gintervals.is_indexed.md)
  are exported.
- [`gcor()`](https://tanaylab.github.io/misha/reference/gcor.md) without
  an iterator: when one-dimensional expressions do not all imply one
  iterator, each pair gets the iterator its own two expressions imply,
  so pairs of 1D tracks with different bin sizes or formats can be
  correlated in one call; a pair that implies no iterator by itself is
  then an error. Calls with a 2D track, a 2D scope or a band use one
  iterator for all the pairs, as before. When all the expressions imply
  one iterator, every pair is computed over it, as before. Calls that
  worked before return the same values.
- **Behavior fix:**
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  errors when `colnames` repeats a name, or names a column it adds
  itself (`chrom`, `start`, `end`, `chrom1` … `end2`, `intervalID`);
  `colnames = "intervalID"` used to return two columns named
  `intervalID`.
- [`gsynth.train()`](https://tanaylab.github.io/misha/reference/gsynth.train.md)
  and
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  work on scopes with more iterator bins than `gmax.data.size`: they
  process the intervals in chunks of whole rows, one after the other or
  in parallel, set by the new arguments `max_chunk_size`,
  `allow_parallel` and `num_cores`. A trained model does not depend on
  the chunks. A sample of several chunks draws each chunk from a seed of
  its own, drawn from `seed`, so it does not depend on the number of
  processes; calls that fit in one chunk, which includes every call that
  worked before, return the same sequences as before.
- **Behavior fix:**
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  keeps the CDF that
  [`gsynth.forbid_kmer()`](https://tanaylab.github.io/misha/reference/gsynth.forbid_kmer.md)
  rebuilt for a sparse bin (fewer than `min_obs` k-mers) instead of
  sampling it uniformly, so the forbidden k-mer no longer appears there.
  A sparse bin used only as a `cell_merge` target is now sampled
  uniformly too.
- [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  accepts `func = "mean"` for `"avg"` and `func = "std"` for `"stddev"`.
- [`gtrack.writer()`](https://tanaylab.github.io/misha/reference/gtrack.writer.md):
  closing a writer after
  [`gdir.cd()`](https://tanaylab.github.io/misha/reference/gdir.cd.md)
  to another directory creates the tracks it named, with their
  attributes, in the directory it was created in. A writer whose
  directory was removed can only be aborted. `write`, `close` and
  `abort` from another process (such as an `mclapply` worker) are
  errors.
- [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  in chunks leaves the same random state whatever `allow_parallel` and
  `num_cores` are, checks the output path before sampling, and writes
  its output as one chunk does (through symbolic links, to FIFOs and
  devices).
  [`gsynth.train()`](https://tanaylab.github.io/misha/reference/gsynth.train.md)
  and
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  report the lowest-numbered failing chunk with and without workers.
  Parallel chunk workers share `num_cores` between them, and with
  `options(gmultitasking = FALSE)` the chunks run one after the other.
- The blacklist BED of
  [`gdb.install_intervals()`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md)
  may have a header, track and browser lines and comments; a line that
  cannot be parsed stops the call before anything is downloaded or
  installed. `gene_sets = NULL` is refused before any download when the
  genes set is installed.
- [`gwith.db()`](https://tanaylab.github.io/misha/reference/gwith.db.md)
  on exit opens the previous database again, so its track and interval
  lists are those on disk, and warns about a dataset or working
  directory that is gone.
- On a FASTA genome, sequence virtual tracks (kmer, pwm, masked and
  potts families) stop with the same error as
  [`gseq.extract()`](https://tanaylab.github.io/misha/reference/gseq.extract.md)
  when the FASTA cannot be read, instead of returning 0 or NaN.
- [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  on a FASTA refuses chromosome names that are empty or contain
  whitespace, and reuses the private root of an unchanged FASTA instead
  of making a new one each call.
- A blacklist line with a negative start, an end before its start or a
  coordinate that is not finite is an error.
- [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  stops with “Failed to write …” when writing its FASTA output or `.fai`
  fails (a full disk, the file size limit), instead of returning with a
  truncated file and a full index, and removes the `.fai` of an earlier
  file at that path. A pipe or FIFO whose reader goes away gives the
  same error in
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  and
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md),
  instead of R’s “ignoring SIGPIPE signal” error with leaked file
  descriptors.
- **Behavior fix:** sequence virtual tracks (kmer, masked, pwm, edit
  distance, potts) on a per-chromosome database with a missing `.seq`
  file no longer crash R. Every row of that chromosome gives 0 for kmer
  counts and fractions and NaN for the others, instead of values read
  from another chromosome’s sequence.
- [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  and
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  writing FASTA in one chunk no longer leave the `.fai` of an earlier
  file next to a partly written output when they stop after opening it.
- **Behavior fix:**
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md),
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  and
  [`gsynth.replace_kmer()`](https://tanaylab.github.io/misha/reference/gsynth.replace_kmer.md)
  refuse an output path that is a file of the current database (one of
  its sequence files, the FASTA of a FASTA genome or its `.fai`, or
  `chrom_sizes.txt`), also through a link or another spelling of the
  path, instead of emptying it.

## misha 5.22.2

- [`gcluster.run()`](https://tanaylab.github.io/misha/reference/gcluster.run.md)
  no longer submits with `qsub -V`, which copied the whole environment
  of the session, tokens and passwords included, into the job record and
  the SGE spool files, where other users of the cluster can read it. The
  jobs now get only the variables named in the new argument `env.vars`
  (by default the search path, the library paths of R, the locale,
  `TMPDIR` and the thread variables), passed by name with `qsub -v`; add
  a name there for a job that needs another variable.

## misha 5.22.1

#### Behavior fixes

- **Behavior fix:**
  [`gtrack.modify()`](https://tanaylab.github.io/misha/reference/gtrack.modify.md)
  on a chromosome where an indexed dense track holds no data now fails;
  it used to overwrite another chromosome’s values.

#### Performance

- Faster `pwm`, `pwm.max`, `pwm.max.pos` and `pwm.count` virtual tracks:
  2.5x on a mix of typical scans and up to 11x on genome-wide `pwm.max`,
  at any `gmax.processes`; results are unchanged.

- Faster `pwm` virtual tracks with `strand = -1` and `bidirect = FALSE`
  over bins wider than one base (up to 17x); results are unchanged.

## misha 5.22.0

#### Features

- [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  gains `mode = "scores"`, the score of every window of a sequence: the
  same values as a `pwm` virtual track at `iterator = 1`, 2.5x to 4x
  faster than
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  there.

## misha 5.21.2

- Faster
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  on dense tracks and their virtual tracks, and on PWM virtual tracks
  over coarse bins, at any `gmax.processes`; results are unchanged.

- **Behavior fix:** with multitasking,
  [`gintervals.mapply()`](https://tanaylab.github.io/misha/reference/gintervals.mapply.md)
  could pass a minus-strand interval’s values in plus-strand order, and
  the other way round, when strands were mixed. Functions that ignore
  the order, such as `max` or `sum`, were not affected.

## misha 5.21.1

- The macOS conda package builds again; 5.20.0 and 5.21.0 could not be
  built with the current macOS conda toolchain (clang 23).

## misha 5.21.0

- New
  [`gintervals.promoters()`](https://tanaylab.github.io/misha/reference/gintervals.promoters.md):
  strand-aware promoter windows around the 5’ end of intervals, such as
  a TSS set. Strand 0 covers both directions.

- New
  [`gintervals.expand()`](https://tanaylab.github.io/misha/reference/gintervals.expand.md)
  widens intervals on both sides; new
  [`gintervals.remove_overlaps()`](https://tanaylab.github.io/misha/reference/gintervals.remove_overlaps.md)
  keeps one interval per overlap group. Both moved from misha.ext.

## misha 5.20.0

- **Behavior fix:**
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  rejects a truncated BAM (no end-of-file block) instead of importing
  part of it.

- New
  [`gextract.windows()`](https://tanaylab.github.io/misha/reference/gextract.windows.md)
  returns fixed-width windows around loci as arrays for sequence models:
  one-hot DNA (N x 4 x L) and track values (N x T x L’), with jitter
  margins, strand-aware reverse complement, exclusion intervals and
  count filters. New
  [`gseq.onehot()`](https://tanaylab.github.io/misha/reference/gseq.onehot.md)
  one-hot encodes intervals (read in C++ straight from the sequence
  files) or strings.

- New
  [`gseq.pwm_hits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_hits.md)
  and
  [`gintervals.pwm_hits()`](https://tanaylab.github.io/misha/reference/gintervals.pwm_hits.md)
  return the position, strand and score of every motif window that
  passes a threshold.

- New
  [`gseq.write_meme()`](https://tanaylab.github.io/misha/reference/gseq.write_meme.md),
  [`gseq.write_jaspar()`](https://tanaylab.github.io/misha/reference/gseq.write_jaspar.md)
  and
  [`gseq.write_homer()`](https://tanaylab.github.io/misha/reference/gseq.write_homer.md)
  write motifs in the formats the `gseq.read_*()` functions read, so
  motifs round-trip with their metadata (JASPAR counts are rounded to
  whole numbers unless `round_counts = FALSE`).

- New
  [`gseq.shuffle()`](https://tanaylab.github.io/misha/reference/gseq.shuffle.md)
  shuffles sequences keeping their exact k-mer (default dinucleotide)
  counts, drawn uniformly; the same seed gives the same sequences as
  PyMisha’s `gseq_shuffle()`.

- New
  [`gtrack.import_figwig()`](https://tanaylab.github.io/misha/reference/gtrack.import_figwig.md)
  imports the tracks of a figwig (`.fw`) multi-track file as sparse or
  binned tracks.

- [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  reads BAM files directly and no longer needs `samtools`. Results are
  unchanged and the import is about 3x faster.

- [`gtrack.export_bigwig()`](https://tanaylab.github.io/misha/reference/gtrack.export_bigwig.md)
  writes bigWig files directly; UCSC `bedGraphToBigWig` is no longer
  needed. An export that fails leaves a file already at the path
  unchanged.

- `pwm.count`, `pwm.max` and `pwm.max.pos` virtual tracks and
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  in `"count"`, `"max"` and `"pos"` modes skip windows that cannot reach
  the threshold or the best score so far: several times faster, with
  identical results.

## misha 5.19.0

- **Behavior fix:** `neighbor.count` virtual tracks count long source
  intervals correctly over overlapping intervals. This changes
  [`gintervals.summary()`](https://tanaylab.github.io/misha/reference/gintervals.summary.md)
  and
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  results over overlapping intervals.

- New
  [`gextract.matrix()`](https://tanaylab.github.io/misha/reference/gextract.matrix.md)
  returns track expression values over equal-width intervals as an
  intervals x bins matrix (an array for several expressions).

- New
  [`gintervals.import_bigwig()`](https://tanaylab.github.io/misha/reference/gintervals.import_bigwig.md)
  reads a bigWig’s records over a set of intervals without importing a
  track. The result can be used as a value-based virtual track source.

- [`gintervals.import_bed()`](https://tanaylab.github.io/misha/reference/gintervals.import_bed.md)
  reads bigBed files, gains `keep_order` to keep the file’s row order,
  and gives narrowPeak and broadPeak files their named columns
  (`format`).

- `neighbor.count` virtual tracks with `sshift`/`eshift` or a filter are
  faster.

- Multitasked `gcor(method = "spearman.exact")` applies `gmax.data.size`
  to each pair of expressions, as without multitasking.

- misha collects only the child processes it started:
  [`close()`](https://rdrr.io/r/base/connections.html) of a
  [`pipe()`](https://rdrr.io/r/base/connections.html) connection keeps
  the command’s exit status, and a call whose processes something else
  collects stops with an error instead of hanging.

## misha 5.18.1

- **Behavior fix:**
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  and
  [`gseq.kmer()`](https://tanaylab.github.io/misha/reference/gseq.kmer.md)
  scan to the end of sequences with non-ASCII characters.

- [`gextract.variants()`](https://tanaylab.github.io/misha/reference/gextract.variants.md)
  and
  [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  accept sequences with non-ASCII characters.

- [`gintervals.2d.intersect()`](https://tanaylab.github.io/misha/reference/gintervals.2d.intersect.md)
  gives a clear error for an `NA` or infinite coordinate.

- [`gdataset.ls()`](https://tanaylab.github.io/misha/reference/gdataset.ls.md)
  and
  [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md)
  no longer fail with “invalid connection” when a database cache file is
  unreadable.

## misha 5.18.0

- **Behavior fix:** the `"discard"` overlap policies of
  [`gintervals.load_chain()`](https://tanaylab.github.io/misha/reference/gintervals.load_chain.md),
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  and
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  drop only the overlapping bases, not whole chain intervals.

- New overlap policy `"discard_intervals"` drops every chain interval
  involved in an overlap.

- `tgt_overlap_policy = "auto*"` returns a winning minus-strand chain
  interval as one interval.

- **Behavior fix:**
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  and
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  resolve source overlaps before target overlaps, as
  [`gintervals.load_chain()`](https://tanaylab.github.io/misha/reference/gintervals.load_chain.md)
  does.

- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  of a sparse track aggregates each overlapping stretch separately.

- **Behavior fix:** liftover `multi_target_agg = "first"`, `"last"` and
  `"nth"` order pieces by position, not by value.

- **Behavior fix:** `gtrack.liftover(multi_target_agg = "count")` of a
  dense track gives 0, not `NaN`, where nothing maps.

- **Behavior fix:** 2D virtual tracks (`avg`, `min`, `max`,
  `weighted.sum`) and 2D track expressions skip NaN values.

- **Behavior fix:**
  [`gseq.kmer()`](https://tanaylab.github.io/misha/reference/gseq.kmer.md)
  and
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  match their virtual tracks: `gseq.kmer(strand = 0)` sums both strands,
  and `extend` runs past `end_pos` only.

- **Behavior fix:** `pwm.count` and `gseq.pwm(mode = "count")` give `NA`
  where no motif fits.

- **Behavior fix:**
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  and
  [`gseq.kmer()`](https://tanaylab.github.io/misha/reference/gseq.kmer.md)
  give `NA` for an `NA` sequence.

## misha 5.17.0

Fixes marked **Behavior fix** change results; recompute anything that
depends on them.

- **Behavior fix:** an indexed track read with two different shifts in
  one call (e.g. two virtual tracks with different `sshift`/`eshift`)
  gave wrong values for one of them.

- **Behavior fix:**
  [`gintervals.rbind()`](https://tanaylab.github.io/misha/reference/gintervals.rbind.md)
  no longer mixes up rows when the inputs’ factor levels differ.

- **Behavior fix:**
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md)
  breaks ties by coordinates and no longer returns a farther 2D
  neighbor.

- **Behavior fix:** 2D
  [`gintervals.annotate()`](https://tanaylab.github.io/misha/reference/gintervals.annotate.md)
  returns `dist1` and `dist2`; `max_dist` limits their sum.

- **Behavior fix:** filtered virtual tracks: `first`, `last`, `sample`
  and `nearest` use all unmasked values; `size` and `exists` are 0 when
  no unmasked value exists.

- **Behavior fix:** PWM edit distance with `max_indels > 0` no longer
  underestimates the edits; `score.min` and `score.max` apply with
  indels.

- **Behavior fix:** random draws
  ([`gsample()`](https://tanaylab.github.io/misha/reference/gsample.md),
  sampled quantiles, `sample` virtual tracks) follow
  [`set.seed()`](https://rdrr.io/r/base/Random.html).

- **Behavior fix:** gsynth: saved models keep their iterator,
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  follows `nuc_probs`, and overlapping or masked regions are counted
  correctly.

- **Behavior fix:** `gdb.create(format = "per-chromosome")` makes one
  chromosome per FASTA record.

- **Behavior fix:** `gextract(file = "*.parquet")` writes values as
  double.

- **Behavior fix:** a parallel
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  stops with an error when a worker dies, instead of dropping its
  columns.

- **Behavior fix:** all imports clip records that run past a chromosome
  end, with a warning.

- **Behavior fix:** changing `gmulticontig.2d.mode` takes effect when
  `gmulticontig.2d.cache = TRUE`.

- New `gseq.extract(pad = TRUE)`: fixed-width sequences past chromosome
  ends, padded with “N”.

- New virtual track function `weighted.sum`: values weighted by the
  overlapping bases.

- Track attributes are kept through Parquet export and import.

- PSSM input is checked: counts are accepted; log-odds, `NA` and
  all-zero rows are errors.

- `NA` logical arguments and `NA` or infinite coordinates are errors.

- An error inside a misha call no longer leaves the session running in
  one process.

- Database fixes: stale `.db.cache` locks, dataset re-loads, copies into
  datasets and failed overwrites.

- [`gtrack.export_bigwig()`](https://tanaylab.github.io/misha/reference/gtrack.export_bigwig.md)
  works on databases whose chromosome order is not alphabetical.

- `gtrack.2d.import_contacts(fends =)` uses less memory.

- Faster:
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  of many virtual tracks, dense tracks,
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md),
  [`gextract.variants()`](https://tanaylab.github.io/misha/reference/gextract.variants.md),
  Potts scans, bedGraph/WIG import and export, and intervals passed by
  value.

- Parallel runs over many contigs split the work evenly; sums can differ
  in the last digits.

- A warning when starting parallel processes from a large R session will
  be slow.

- Zero quantiles are 0, not -0.
  [`gseq.extract()`](https://tanaylab.github.io/misha/reference/gseq.extract.md)
  checks `gmax.data.size`. A worker thread that fails to start no longer
  aborts R.

## misha 5.16.1

- **Behavior fix:** a numeric `strand` other than -1, 0 or 1 is an
  error, as in
  [`gintervals()`](https://tanaylab.github.io/misha/reference/gintervals.md);
  functions that read intervals took 255 as -1
  (e.g. [`gseq.extract()`](https://tanaylab.github.io/misha/reference/gseq.extract.md)
  returned the reverse complement) and 2 as 1.

- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  and other track expressions that combine a sparse, array or 2D track
  with a sequence virtual track (`kmer`, `pwm`, `potts`, `masked`) no
  longer crash R when no iterator is given.

- [`gtrack.create()`](https://tanaylab.github.io/misha/reference/gtrack.create.md)
  and
  [`gtrack.lookup()`](https://tanaylab.github.io/misha/reference/gtrack.lookup.md)
  with a 2D iterator that gives no rectangles stop with an error; they
  created a track that could not be read.

- [`gtrack.import_parquet()`](https://tanaylab.github.io/misha/reference/gtrack.import_parquet.md)
  reads empty files written by arrow, pyarrow or pandas.

- A `gtrack.copy(overwrite = TRUE)` killed after putting the copy in
  place no longer leaves the track missing from other sessions until
  [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md).

## misha 5.16.0

Fixes marked **Behavior fix** change results; recompute anything that
depends on them.

- **Behavior fix:**
  [`gcor()`](https://tanaylab.github.io/misha/reference/gcor.md)
  computes standard deviations, covariance and correlation without
  cancellation; values far from zero relative to their spread gave NaN
  or wrong correlations, also in multitask runs.

- **Behavior fix:**
  [`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gintervals.summary()`](https://tanaylab.github.io/misha/reference/gintervals.summary.md)
  and
  [`gbins.summary()`](https://tanaylab.github.io/misha/reference/gbins.summary.md)
  give a NaN standard deviation when a value is infinite (was 0), and
  report `-Inf`/`Inf` as the minimum or maximum when all values are
  infinite (was +-1.8e308).

- **Behavior fix:** `first`, `last`, `sample`, `lse` and their `.pos`
  functions work on array tracks; they returned NA, and `lse` returned
  garbage.

- **Behavior fix:**
  [`gtrack.array.extract()`](https://tanaylab.github.io/misha/reference/gtrack.array.extract.md)
  no longer repeats the previous chromosome’s values after a chromosome
  with one interval.

- **Behavior fix:** multitasked computations no longer split one
  iterator bin into two rows.

- **Behavior fix:** `gseq.kmer.dist(mask =)` leaves out k-mers that
  overlap the mask, as documented; it left out only those starting in
  it.

- **Behavior fix:** `pwm` and `pwm.max` are NA at a chromosome end where
  no motif fits (were -Inf).

- **Behavior fix:**
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md)
  ties and
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md)
  tied edits no longer depend on the input order or the C++ library.

- **Behavior fix:**
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  returns NULL, with a warning, when no input chromosome is in the chain
  (was an error).

- **Behavior fix:**
  [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  of a tab-delimited file with a header and
  [`gtrack.array.import()`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md)
  no longer drop the last line when the file has no trailing newline.

- **Behavior fix:**
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  keeps all fragment ends when the fends file is not sorted by id. A
  negative, duplicated or too large fend id is an error; a negative or
  huge id used to crash R.

- **Behavior fix:**
  [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md)
  (and BED import with `binsize > 0`) gives `defval` the right weight
  where intervals overlap.

- **Behavior fix:**
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  resolves chromosome aliases (“1”, “MT”).

- **Behavior fix:**
  [`gtrack.export_bedgraph()`](https://tanaylab.github.io/misha/reference/gtrack.export_bedgraph.md)
  no longer writes overlapping records for overlapping intervals
  ([`gtrack.export_bigwig()`](https://tanaylab.github.io/misha/reference/gtrack.export_bigwig.md)
  failed on them).

- **Behavior fix:**
  [`gtrack.create_sparse()`](https://tanaylab.github.io/misha/reference/gtrack.create_sparse.md),
  [`gtrack.2d.create()`](https://tanaylab.github.io/misha/reference/gtrack.2d.create.md),
  [`glookup()`](https://tanaylab.github.io/misha/reference/glookup.md)
  and
  [`gtrack.lookup()`](https://tanaylab.github.io/misha/reference/gtrack.lookup.md)
  store an integer or logical `NA` as `NaN`; it was written as
  -2147483648. Recreate tracks made from integer values that contain NA.

- **Behavior fix:**
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md)
  treats `maxdist = Inf` and `mindist = -Inf` as no limit; they errored
  or returned NULL.

- **Behavior fix:** an `NA` in a logical argument (`include.lowest`,
  `force.binning`, `na.if.notfound`, `use_intervals1_strand`,
  `smooth_nans`, …) or an integer `NA` strand is an error; they were
  read as `TRUE`, `FALSE` or strand 0.

- **Behavior fix:**
  [`gintervals.save()`](https://tanaylab.github.io/misha/reference/gintervals.save.md)
  stores alias chromosome names (“1”, “MT”) under their canonical names;
  small sets got NA chromosomes and big sets dropped those rows.

- **Behavior fix:** a session no longer erases from `.db.cache` the
  tracks and interval sets that other sessions (e.g. parallel cluster
  jobs) created or removed; they were missing until
  [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md).
  Cache updates now take a short lock (`.db.cache.lock`).

- **Behavior fix:** a track or interval set that another session
  re-created is read with its current index; it gave wrong values or
  errors until R was restarted.

- **Behavior fix:** on databases with more than
  `gmulticontig.2d.threshold` contigs, a 2D computation over the
  whole-genome scope stops and points to
  `options(gmulticontig.2d.mode = "full")`;
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  and others silently used cis pairs only.
  [`gintervals.2d.all()`](https://tanaylab.github.io/misha/reference/gintervals.2d.all.md)
  warns that it returns cis pairs only. 1D
  [`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  and [`gdist()`](https://tanaylab.github.io/misha/reference/gdist.md)
  with the default scope work again on such databases, and in “full”
  mode the 2D scope is built only for 2D computations.

- **Behavior fix:** after
  [`gtrack.rm()`](https://tanaylab.github.io/misha/reference/gtrack.rm.md)
  or
  [`gintervals.rm()`](https://tanaylab.github.io/misha/reference/gintervals.rm.md)
  of a working-database copy, the dataset copy is visible at once, and
  it is the copy of the dataset loaded last, as after
  [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md).

- Sequence and value-based virtual tracks under a 2D iterator require
  `gvtrack.iterator(dim =)`; they gave NaN or 0, or crashed.

- [`gintervals.annotate()`](https://tanaylab.github.io/misha/reference/gintervals.annotate.md)
  with `tie_method` on 2D intervals gives a clear error.

- Bands wider than 2^31 are accepted; non-finite bands are an error.

- `pwm.edit_distance` no longer crashes on long motifs with `max_edits`.

- [`gtrack.smooth()`](https://tanaylab.github.io/misha/reference/gtrack.smooth.md)
  is much faster for large windows (same results), and
  [`gintervals.2d.intersect()`](https://tanaylab.github.io/misha/reference/gintervals.2d.intersect.md)
  uses bounded memory.

- [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md)
  rejects invalid intervals (negative start, start \>= end, NA, end past
  the chromosome) like
  [`gtrack.create_sparse()`](https://tanaylab.github.io/misha/reference/gtrack.create_sparse.md),
  and is no longer slow when a long interval spans many bins.

- BED import clips records that run past the chromosome end and drops
  empty records, with one warning; a file with nothing left to import is
  an error. Chromosomes missing from the database are skipped and
  reported, as in the other formats.

- WIG/bedGraph import skips UCSC “browser” lines; a chromosome block
  that resumes after an unknown chromosome is an error instead of being
  dropped.

- [`gtrack.2d.import()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md),
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  and
  [`gtrack.array.import()`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md)
  report skipped chromosomes, and fail without leaving a broken track
  when nothing can be imported.

- [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  and
  [`gtrack.array.import()`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md)
  write the indexed format on indexed databases.

- Track format conversion checks that its writes reached the disk before
  it replaces or removes the old files, and
  `gtrack.2d.convert_to_indexed(force = TRUE)` refuses, without changing
  anything, when only some pairs have a per-pair file (it lost the
  others).

- Integer arguments are accepted wherever a number is expected (breaks,
  percentiles, window sizes, `minsegment`, `mindist`/`maxdist`,
  `min_score`, a
  [`gintervals.mapply()`](https://tanaylab.github.io/misha/reference/gintervals.mapply.md)
  FUN or track expression that returns integers).

- A numeric chrom column (`chrom = 1`) is read as the chromosome name,
  through the aliases, as `gintervals(1, ...)` does. A chrom column of
  another type (a list, NA, a fraction) and invalid chain columns are
  clear errors; they used to leave the R session with Ctrl-C disabled,
  the umask changed and warnings silenced.

- `options(gmax.data.size = Inf)` (or unset) means no limit, also with
  multitasking: the shared memory is then bounded by half the RAM and
  `gmax.mem.usage`. A value below 1 counts as 1; a negative value or NA
  is an error. `gmax.mem.usage` NA or negative is an error.
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  crashed R with `Inf`, `2^64` or `0`.

- A misha call made inside a
  [`gintervals.mapply()`](https://tanaylab.github.io/misha/reference/gintervals.mapply.md)
  FUN or a track expression runs in a single process; with multitasking
  it crashed the worker or broke the session’s database.

- [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md),
  [`gintervals.annotate()`](https://tanaylab.github.io/misha/reference/gintervals.annotate.md)
  and
  [`gintervals.rbind()`](https://tanaylab.github.io/misha/reference/gintervals.rbind.md)
  accept data.tables and grouped tibbles.

- `options(gmultitasking = NA)`, NA/NaN/Inf `sshift`/`eshift`, NA
  percentiles, NaN breaks, and empty `maxdist` or `iterator` values are
  rejected with clear errors.

- [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  builds the copy in a staging directory: a copy killed partway no
  longer loses the track it was replacing.
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  and
  [`gtrack.mv()`](https://tanaylab.github.io/misha/reference/gtrack.mv.md)
  refuse the name of an interval set (the database could no longer be
  opened).

- `gintervals.convert_to_indexed(force = TRUE)` and its 2D version
  refuse, without changing anything, when the data is only in the index;
  they deleted it. Interval-set conversion stops on a write error
  instead of replacing the per-chromosome files with a short index.

- [`gintervals.update()`](https://tanaylab.github.io/misha/reference/gintervals.update.md)
  refuses an interval set of a loaded dataset (it wrote into the working
  database or failed), accepts a character chrom column and alias names,
  and keeps the set’s attributes when it moves between the small and big
  formats;
  [`gdataset.save()`](https://tanaylab.github.io/misha/reference/gdataset.save.md)
  copies the attributes of small sets.

- A big interval set saved from a character chrom column with
  `gmulticontig.indexed_format = TRUE` can be read per chromosome.

- [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md)
  refuses a dataset whose track names an interval set, or the reverse,
  before changing the session; the session was left empty.

- [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  and
  [`gdb.export_fasta()`](https://tanaylab.github.io/misha/reference/gdb.export_fasta.md)
  with another database keep the loaded datasets and working directory,
  and no longer leave the donor database loaded after an error.

- A failed track creation over the name of a dataset track no longer
  makes that track unreadable for the session.

- [`gdb.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gdb.convert_to_indexed.md)
  converts 1D interval sets over contigs with “-” in their names.

## misha 5.15.1

- [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  writes the same track files on every platform: it stores the contacts
  in coordinate order, which used to depend on the C++ library. It is
  also about twice as fast and needs about 20% less memory. Each contact
  keeps its value;
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  may list contacts in a different order than for a track imported by an
  earlier version, and a sum over many contacts may differ in
  floating-point rounding.

## misha 5.15.0

Fixes marked **Behavior fix** change results; recompute anything that
depends on them.

- **Behavior fix:** PWM scoring never uses a window that holds N or
  another non-ACGT base, in every function: the PWM virtual tracks
  (`pwm.max.pos` and spatially weighted `pwm`/`pwm.max` used to charge N
  the column mean and score IUPAC codes as perfect matches),
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md),
  the edit distance functions (`pwm.edit_distance*`,
  `pwm.max.edit_distance`, `pwm.n_mutations`,
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md))
  and
  [`gtrack.create_pwm_energy()`](https://tanaylab.github.io/misha/reference/gtrack.create_pwm_energy.md).
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  now defaults to `neutral_chars = character(0)`; pass
  `neutral_chars = c("N", "n", "*")` for the old scores. An interval
  with no scorable window gives NA (`gseq.pwm(mode = "pos")` used to
  return 1), and a
  [`gtrack.create_pwm_energy()`](https://tanaylab.github.io/misha/reference/gtrack.create_pwm_energy.md)
  bin with none is NaN.

- **Behavior fix:**
  [`gtrack.create_pwm_energy()`](https://tanaylab.github.io/misha/reference/gtrack.create_pwm_energy.md)
  scores the windows that start in each bin, as the `pwm` virtual track
  does; it also scored the window starting at the bin’s end.

- **Behavior fix:** with `bidirect = FALSE, strand = -1`,
  `spat_factor`/`spat_bin` and `spat_min`/`spat_max` count from the
  interval’s 5’ start, as with `strand = 1` and in
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md).

- **Behavior fix:** `pwm.edit_distance.lse` and
  `pwm.edit_distance.lse.pos` with `bidirect = TRUE` target the
  strand-combined score that the `pwm` virtual track returns; each
  substitution changes both strands.

- **Behavior fix:** virtual tracks with a filter count each value once,
  even when the filter splits its bin or interval. This changes `sum`,
  `size`, `lse` and `quantile`. `avg` is now the mean of the unmasked
  values (it was length-weighted by unmasked part), `stddev` is their
  sample standard deviation (it could be NaN or drop parts), and a
  value-based `quantile` uses every unmasked part, not just the first.

- **Behavior fix:** `*.pos` functions of sparse, value-based and array
  tracks clip to the start of the iterator interval, as dense tracks do,
  so `*.pos.relative` is never negative.

- **Behavior fix:**
  [`gsynth.train()`](https://tanaylab.github.io/misha/reference/gsynth.train.md)
  trained on only part of the data when the scope start was not a
  multiple of the iterator bin size. Retrain models built from such
  scopes.

- **Behavior fix:**
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  and
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  use the source strand of a chain: a
  [`gintervals.as_chain()`](https://tanaylab.github.io/misha/reference/gintervals.as_chain.md)
  row with `strandsrc = -1`, or a chain file whose reference strand is
  “-”, lifted in the wrong orientation.
  [`gintervals.load_chain()`](https://tanaylab.github.io/misha/reference/gintervals.load_chain.md)
  reports such blocks with the strands combined in `strand`, and
  `strandsrc` is always 1.

- **Behavior fix:**
  [`gintervals.as_chain()`](https://tanaylab.github.io/misha/reference/gintervals.as_chain.md)
  treats strand 0 as forward (it was lifted as minus). `min_score` of a
  pre-loaded chain (from
  [`gintervals.as_chain()`](https://tanaylab.github.io/misha/reference/gintervals.as_chain.md)
  or passed with it) is now applied by
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  and
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md),
  which ignored it; a chain row with an NA score is dropped.

- **Behavior fix:** `gintervals.neighbors(use_intervals1_strand = TRUE)`
  and
  [`gintervals.neighbors.upstream()`](https://tanaylab.github.io/misha/reference/directional-neighbors.md)/`.downstream()`
  read a factor strand column by its labels; every interval used to
  count as “+”.

- **Behavior fix:**
  [`gintervals.annotate()`](https://tanaylab.github.io/misha/reference/gintervals.annotate.md)
  returned the query’s own columns as the annotation or distance when
  column names were shared, and `max_dist` blanked the wrong column.
  With `keep_order = FALSE`, `tie_method` stopped with an error, and
  with stranded annotations it could put a farther neighbor first.

- **Behavior fix:** `giterator.intervals(interval_relative = TRUE)`
  gives the input row in `intervalID`; it gave the row’s position in
  sorted order.

- **Behavior fix:**
  [`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gintervals.summary()`](https://tanaylab.github.io/misha/reference/gintervals.summary.md),
  [`gbins.summary()`](https://tanaylab.github.io/misha/reference/gbins.summary.md)
  and the array `stddev` slice function compute the standard deviation
  accurately; it could be badly wrong (0, NA or off by orders of
  magnitude) when values were large relative to their spread.
  [`gbins.summary()`](https://tanaylab.github.io/misha/reference/gbins.summary.md)
  and
  [`gintervals.summary()`](https://tanaylab.github.io/misha/reference/gintervals.summary.md)
  with `intervals.set.out` keep values in double precision instead of
  float.

- **Behavior fix:**
  [`gintervals.random()`](https://tanaylab.github.io/misha/reference/gintervals.random.md)
  samples every valid start with the same chance. Without a filter,
  chromosomes were weighted by length rather than by number of starts,
  which oversampled short ones; the last start of a chromosome was never
  drawn; and with a filter it skipped the last `size` positions before
  each filter, gaps shorter than `2 * size`, and chromosomes with a
  single valid start.

- Dense tracks: `exists`, `size` and the `*.pos` functions no longer
  report a value for a NaN bin when the iterator interval lies inside
  one bin.

- Value-based virtual tracks (a data frame as source) give correct
  results when the data covers more than one chromosome; overlapping
  intervals could return NaN and `nearest` a value from another
  chromosome.

- `pwm.edit_distance.pos` and `pwm.edit_distance.lse.pos` with a filter
  report positions relative to the iterator interval when the filter
  leaves one unmasked part.

- [`gtrack.array.extract()`](https://tanaylab.github.io/misha/reference/gtrack.array.extract.md)
  returns correct values when slice columns are given in descending
  order, and `min.pos.abs`/`min.pos.relative` work on array tracks.

- Subsetting a
  [`gintervals.to_mat()`](https://tanaylab.github.io/misha/reference/gintervals.to_mat.md)
  matrix by row names no longer turns its intervals into NA.

- [`gintervals.force_range()`](https://tanaylab.github.io/misha/reference/gintervals.force_range.md)
  keeps intervals whose chromosome is an alias (e.g. “1” for chr1).

- `gintervals.neighbors(intervals.set.out =)` saves the same column
  names as the in-memory result.

- The docs of
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  and
  [`gbins.quantiles()`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md)
  say that values are kept with float precision (about 7 significant
  digits).

## misha 5.14.4

- 2D tracks written by a misha built with clang (the usual compiler on
  macOS) no longer carry uninitialized bytes in the padding of their
  quad-tree nodes, so the same input gives the same file. Values read
  from these tracks were never affected.

## misha 5.14.3

- `kmer.*` and `pwm.*` virtual tracks accept an integer `strand`, such
  as the loop variable of `for (s in -1:1)`, and `pwm.*` virtual tracks
  accept an integer `prior` or `spat_factor`. These used to stop with an
  error.

## misha 5.14.2

- **Behavior fix:** `kmer.frac` with `extend = TRUE` (the default) could
  exceed 1. It now divides by every start position in the interval, so
  values for k \> 1 drop by a factor of (L - k + 1) / L for an interval
  of length L.

- `kmer.frac` with
  [`gvtrack.filter()`](https://tanaylab.github.io/misha/reference/gvtrack.filter.md)
  now pools the unmasked parts (total count over total positions)
  instead of averaging their fractions by length.

- `kmer.count` and `kmer.frac` are faster in expressions that combine
  several sequence virtual tracks.

## misha 5.14.1

- **Behavior fix:** `kmer.count` and `kmer.frac` could be wrong near bin
  edges when an expression used 4 or more sequence virtual tracks; they
  now match the same virtual track used alone.

- **Behavior fix:** `pwm.count` with `spat_factor` ignored `spat_min`
  and `spat_max` in most intervals of a scan and counted the whole
  interval.

- **Behavior fix:**
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  ignored `spat.min` and `spat.max`; they now restrict the scan as in
  the PWM virtual tracks, counting from `start_pos`.

- PWM virtual tracks give NaN for an interval where no motif fits
  between `spat_min` and `spat_max`; they used to score positions
  outside that window.

- `pwm.max.pos` with `spat_factor` gave a position instead of NaN for
  intervals where no position could be scored.

- `spat_min`/`spat_max` below 1, or a window shorter than the motif, is
  now an error in PWM virtual tracks and
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md).

## misha 5.14.0

#### New features

- New
  [`gextract.variants()`](https://tanaylab.github.io/misha/reference/gextract.variants.md):
  the value of a track expression under each single-base substitution
  that can change it, or under the variants of a table such as
  [`gintervals.import_vcf()`](https://tanaylab.github.io/misha/reference/gintervals.import_vcf.md)
  output.

- `potts.max` virtual tracks accept `max_edits = 1`: the best score
  within one substitution.

- `gextract(file = "x.parquet")` writes a GZIP-compressed Parquet file
  (chrom, start, end and one float32 column per expression, all nullable
  as in arrow-written files), in parallel when `gmultitasking` is on.

- New
  [`gtrack.import_parquet()`](https://tanaylab.github.io/misha/reference/gtrack.import_parquet.md)
  imports the value columns of Parquet files as dense tracks, one track
  per column.
  [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  also reads a Parquet file with one value column.

#### Bug fixes

- `gextract(file = ...)` and `intervals.set.out` were ignored under
  `options(gmultitasking.strategy = "tracks")`: nothing was written and
  a data.frame was returned.

- **Behavior fix:**
  [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  keeps bigWig values at full precision (they were rounded to 6 digits).
  `options(misha.bigWigToWig)` is removed.

- Concurrent bigWig imports could fail or silently import only part of
  the file.

- A call that could not fully write a track or intervals set (full disk,
  quota, NFS error) reported success and left it truncated; it now
  fails.

#### Performance

- Importing a bigWig uses less memory.

## misha 5.13.3

- **Behavior fix:** track and big-set files named by a chromosome alias
  (`1`, `1-chr2`, as earlier pymisha wrote them) are used like
  canonically named ones; 2D tracks read as empty and big sets failed to
  load. Delete a stale `.meta` of such a 2D track.

- **Breaking:** two different alias-named files for one chromosome are
  an error; the indexed conversion stops at a file it cannot read or
  match to a chromosome.

- **Bug fix:** a failed `gtrack.copy(overwrite = TRUE)` no longer loses
  the existing destination.

- **Bug fix:**
  [`gintervals.load()`](https://tanaylab.github.io/misha/reference/gintervals.load.md)
  of an indexed big set returned chromosomes deleted with
  `gintervals.update(NULL)`.

- **Bug fix:** a failed forced
  [`gtrack.2d.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gtrack.2d.convert_to_indexed.md)
  could delete the track’s data; the track is now left as it was.

- **Breaking:**
  [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md)
  refuses an indexed dataset with an unreadable `seq/genome.idx` and a
  chromosome order different from the working database’s.

- Documentation:
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md)’s
  `dist` is unsigned when `intervals2` has no strand; with
  `use_intervals1_strand`, negative is upstream on both strands.

## misha 5.13.2

- **Behavior fix:** after
  [`gdir.cd()`](https://tanaylab.github.io/misha/reference/gdir.cd.md)
  into a subdirectory, tracks and interval sets there could be looked up
  at the top of the database instead (by
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  and the indexed-format conversion always, by other functions with a
  dataset loaded or once a track was created or copied). Reads failed or
  returned the top-level track of that name,
  [`gtrack.rm()`](https://tanaylab.github.io/misha/reference/gtrack.rm.md),
  `gtrack.copy(overwrite = TRUE)` and
  [`gtrack.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gtrack.convert_to_indexed.md)
  could delete, replace or empty it, and tracks could not be created
  there in an indexed database.

- **Breaking:** after
  [`gdir.cd()`](https://tanaylab.github.io/misha/reference/gdir.cd.md)
  into a subdirectory, `db = <working database>` in
  [`gtrack.rm()`](https://tanaylab.github.io/misha/reference/gtrack.rm.md),
  [`gintervals.rm()`](https://tanaylab.github.io/misha/reference/gintervals.rm.md)
  and
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  means the names listed there, as `db = NULL` does, not the top of its
  `tracks/`.

## misha 5.13.1

- **Behavior fix:**
  [`gdb.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gdb.convert_to_indexed.md),
  and
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  of an indexed track, could put data on the wrong chromosomes in a
  per-chromosome database whose `chrom_sizes.txt` is unsorted and lacks
  “chr”. Recreate indexed tracks and interval sets made that way.

- **Breaking:** such a database now numbers its chromosomes the same way
  in every session. A C locale or an R without ICU could number them
  differently: recreate indexed tracks and interval sets converted in
  such a session.

- **Breaking:**
  [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  stops when `seq/genome.idx` disagrees with `chrom_sizes.txt` in order
  or sizes (chromosomes read other chromosomes’ sequence), or when
  `chrom_sizes.txt` names one index contig twice, as `chr1` and `1`.

- **Breaking:**
  [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md)
  refuses a dataset with indexed tracks or interval sets when it finds
  that the dataset numbers its chromosomes differently from the working
  database, as these can read other chromosomes.

- **Behavior fix:**
  [`gdb.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gdb.convert_to_indexed.md)
  keeps the database readable when it fails or is interrupted, so it can
  be run again, and keeps the session (working directory, virtual
  tracks, unconverted datasets) where it can, instead of reloading.

- **Breaking:**
  [`gdb.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gdb.convert_to_indexed.md)
  stops instead of converting inexactly, e.g. for a `.seq` file whose
  length differs from `chrom_sizes.txt`, or a `seq/` that belongs to
  another database (convert that one).

- **Bug fix:** `gtrack.copy(overwrite = TRUE)` checks first, so it no
  longer deletes the existing track, or the source, when the copy cannot
  be made.

- **Breaking:**
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  stops into a database whose `seq/genome.idx` disagrees with its
  `chrom_sizes.txt`, and for a per-pair 2D track between databases whose
  names differ by “chr”;
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  stops for an indexed track from a database whose chromosome order
  cannot be read.

## misha 5.13.0

- [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  imports paired-end data with `paired = TRUE`: each proper pair adds
  its whole fragment to a dense track, instead of each mate being
  extended by `pileup`. Fragment files (e.g. a 10x `fragments.tsv.gz`)
  are read the same way, and the new `max.fraglen` (default 2000) drops
  longer fragments.

- New `min.mapq` argument of
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  drops SAM/BAM reads with a lower MAPQ (default 0: no filter).

- New `one.based` argument of
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  for tab-delimited files: `TRUE` reads 1-based coordinates, as in
  Illumina export files. The default keeps the previous placement.

- The statistics of
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  gain `total.filtered`, and `total` no longer counts duplicates twice.

- **Behavior fix:**
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  places SAM/BAM reads at their 0-based 5’ base. Reads sat 1bp to the
  right (2bp for reverse reads in sparse tracks), and reverse reads with
  soft clips, indels or splices were placed by their sequence length
  instead of their CIGAR. Re-import to get the corrected placement.

- **Behavior fix:**
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  skips unmapped, secondary, QC-failed and supplementary SAM/BAM
  records, and mapped records without a usable CIGAR. Unmapped mates and
  supplementary alignments used to be counted as reads.

- **Bug fix:**
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  could crash R when a reverse read ended past the end of a chromosome
  (e.g. chrM), and could write sparse points outside the chromosome.

- **Bug fix:**
  [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  hung when reading a named pipe (FIFO), as
  `misha.ext::gtrack.import_mappedseq_bam()` does. A pipe is read as SAM
  (pass `cols.order = NULL`) or text; BAM through a pipe gives an error.

- [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  reads bgzipped text and CRLF line endings, and warns when nothing was
  imported.

- Potts models score faster in the `potts` virtual tracks and
  [`gseq.potts()`](https://tanaylab.github.io/misha/reference/gseq.potts.md),
  most of all when their couplings link nearby positions, such as
  several models summed side by side; wide models with many scattered
  couplings keep their speed. Some models’ scores change in the last
  digits, so a score exactly at a threshold or tied with another can
  come out the other way.

## misha 5.12.1

- **Behavior fix:**
  [`gcluster.run()`](https://tanaylab.github.io/misha/reference/gcluster.run.md)
  jobs run against the caller’s database, working directory, datasets
  and virtual tracks, and load misha from the caller’s library. They had
  used the example database unless the job called
  [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  itself.

- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  could read an indexed source track from the wrong chromosomes, with no
  error: any 2D track, and 1D tracks in a per-chromosome database whose
  `chrom_sizes.txt` names lack the “chr” prefix. Re-lift such tracks. An
  indexed source track outside a database is now an error.

- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  of a 2D points track (e.g. Hi-C) writes a points track instead of 1bp
  rectangles, with memory bounded per chromosome pair
  (`gmax.data.size`), so genome-scale Hi-C tracks can be lifted.

- **Behavior fix:**
  [`gtrack.2d.import()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md)
  and
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  reject a negative `start2`. Such rows were silently dropped or moved.

- [`gtrack.2d.import()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md)
  and
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  run in parallel (up to `gmax.processes` workers) with identical
  output. A chromosome pair starts only when its estimated memory fits
  within `gmax.mem.usage`; its default is 80% of the machine’s RAM, so
  on a cluster set it to the job’s share. `gmultitasking = FALSE`
  restores the serial import.

- The 2D imports no longer crash R on an input file they cannot open or
  with `gmax.data.size` below 1.

- An integer `gmax.mem.usage` above about 2 GB (e.g. `4000000L`)
  overflowed; it is now read correctly.

## misha 5.12.0

- New `potts`, `potts.max`, `potts.max.pos` and `potts.count` virtual
  track functions, which score a pairwise (Potts) energy model across
  the genome, and
  [`gseq.potts()`](https://tanaylab.github.io/misha/reference/gseq.potts.md)
  to score sequences with one. A fitted model’s `e`, `J`, `pairs` and
  `intercept` can be passed to `gvtrack.create(params = )` as they are.

- **Breaking:**
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  refuses `strand = 0` when `bidirect = FALSE`, where exactly one strand
  is read and `0` cannot name it. The `strand` default is now `1`, so an
  ordinary `gseq.pwm(bidirect = FALSE)` call is unaffected. It had been
  honoured three ways: forward for `"lse"`, `"pos"` and `"count"`, both
  strands for `"max"`, and “both” in the documentation.

- **Behavior fix:** `pwm.max` returned wrong values with `strand = -1`
  over overlapping iterator intervals. Recompute anything derived from
  such a track.

- **Behavior fix:** `pwm.max.pos` reported an uninitialised position -
  around 1.8e19, differing run to run - when no anchor in the interval
  was scorable. It reports `NaN`.

- **Behavior fix:** a `spat_min` given without a `spat_max` silently
  reinstated the 1,000,001-anchor scan cap removed in 5.11.27. Recompute
  anything derived from a spatially-bounded scan over an interval larger
  than about 1 Mb.

- **Behavior fix:** `pwm.count` reports counts above 16,777,216 exactly;
  they had been accumulated in a float. A whole mm10 chr1 count reads
  191,908,855 rather than 191,908,848.

- **Behavior fix:** a Potts model passed to `gvtrack.create(params = )`
  had a field whose name merely *starts* with a parameter’s name read as
  that parameter - `bidirectional` as `bidirect`, say. Fields are read
  by exact name.

- **Behavior fix:** a `gvtrack.filter` on a `pwm` track combines the
  unmasked parts by log-sum-exp instead of summing them, and one on
  `pwm.max.pos` reports the position from the part with the highest
  single-strand score. Recompute anything derived from a filtered pwm
  track.

- **Behavior fix:** a `gvtrack.filter` on a `pwm`, `pwm.max`,
  `pwm.max.pos` or `pwm.count` track returned `NA` for the whole
  interval when the mask left a part narrower than the PSSM.

- **Behavior fix:**
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  combines the two strands the way the `pwm` virtual tracks do under
  `bidirect = TRUE`: `mode = "max"` log-sum-exps them rather than taking
  the larger.

- A `pwm` or `potts` scan no longer materialises a sliding-window cache
  it cannot reuse. A whole-chromosome iterator took `pwm` on mm10 chr1
  from 4.2 GB to 0.5 GB, and every multitasking process paid it
  separately. Values are unchanged.

## misha 5.11.27

### Bug fixes

- `pwm.max.pos` reported a position rounded to an even neighbour once it
  exceeded 16,777,216, because positions were carried as
  single-precision floats. Positions are exact now; scores are
  unchanged.

- The sliding log-sum-exp lost the window’s sum whenever the departing
  value was its maximum and the rest sat more than about 37 nats below
  it, so `pwm` (and any other running log-sum-exp over a sliding window)
  returned a silently wrong value, or a spurious `-Inf` that reads as
  “nothing was scorable”. Recompute anything derived from a `pwm` track
  scored over overlapping windows with a wide-dynamic-range PSSM.

- `pwm.max` and `pwm.max.pos` silently scanned only the first 1,000,001
  anchors of an interval, so a scan of anything longer than about 1 Mb
  answered from its first megabase and reported neither a warning nor an
  error. Recompute anything derived from either function over intervals
  larger than that - whole-chromosome iterators are the common case.

- Four source files used `drand48()`, `getenv()` or `atof()` without
  including `<stdlib.h>`, relying on it arriving indirectly. Nothing
  changes for users; it removes a build failure that appears when a
  compiler toolchain stops providing that header for free.

## misha 5.11.26

- PWM virtual tracks with `spat_factor` returned wrong values in every
  iterator bin after the first, affecting `pwm`, `pwm.max`,
  `pwm.max.pos` and `pwm.count`. Recompute anything derived from a
  spatially-weighted PWM track.

## misha 5.11.25

- `pwm.max.pos` and `pwm.edit_distance.pos` now report the 1-based start
  of the match in forward-strand coordinates for `strand = -1`, matching
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  and the forward-strand case. They previously returned positions
  shifted by one (`pwm.max.pos`) or in reverse-complemented coordinates
  (`pwm.edit_distance.pos`).
- `pwm.max.pos` with spatial weights no longer reports the wrong strand
  when the scan window size varies between iterator intervals.
- `strand` is now genuinely ignored when `bidirect = TRUE`, as
  documented; it previously inverted the strand sign reported by the
  `*.pos` funcs. If you combined `bidirect = TRUE` with `strand = -1`
  **and** spatial weights (`spat_factor`, `spat_min`, `spat_max`), this
  also changes `pwm`, `pwm.max` and `pwm.count` values: spatial
  positions were measured along the reverse-complemented scan target and
  are now measured from the forward 5’ end. Rebuild any stored track
  created with that combination.
- `pwm.edit_distance.lse.pos` now reports the correct position for
  reverse-strand matches under `bidirect = TRUE` as well as
  `strand = -1`.
- `pwm.max.pos` returns `NA` instead of a fabricated position when the
  fetched sequence is shorter than the PSSM, which happens at a
  chromosome end with `extend = TRUE`.

## misha 5.11.24

- Track creation and
  [`gtrack.modify()`](https://tanaylab.github.io/misha/reference/gtrack.modify.md)
  now flush the new files to disk before committing them, so a machine
  crash cannot leave a completed track name pointing at half-written
  data.

## misha 5.11.23

CRAN release: 2026-08-24

- Packaging fix for the CRAN submission; no user-visible changes.

## misha 5.11.22

- A track expression of `"NULL"` now errors instead of crashing a worker
  process.

- `NA` in a character column of an intervals set is no longer turned
  into the string `"NA"` by
  [`gintervals.rbind()`](https://tanaylab.github.io/misha/reference/gintervals.rbind.md)
  and
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md),
  which made [`is.na()`](https://rdrr.io/r/base/NA.html) report `FALSE`.

- misha’s C routines are now registered with R, so a call made with the
  wrong number of arguments is reported instead of silently running.

- An error while
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  or
  [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  recovers from a failed shared-memory allocation no longer breaks the
  rest of the session.

- [`gtrack.modify()`](https://tanaylab.github.io/misha/reference/gtrack.modify.md)
  now stages its writes, so an interrupted or failed modification leaves
  the track as it was instead of half-old and half-new.

- [`gtrack.array.import()`](https://tanaylab.github.io/misha/reference/gtrack.array.import.md)
  no longer aborts the R session when the disk fills up.

- [`gtrack.2d.import()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md)
  and `gtrack.import_contacts()` now report a failed write instead of
  creating a track that reads as empty.

- Partial track directories left behind by a killed writer are removed
  when misha next opens the database.

- Ctrl-C now stops indexed-format track conversions and
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md),
  [`gseq.kmer()`](https://tanaylab.github.io/misha/reference/gseq.kmer.md)
  and
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md),
  which used to run to completion regardless.

- An interrupted track expression now reports “Command interrupted!”
  instead of a blank error.

- An unusable `gbuf.size` option - too large, `NA`, or not a number - is
  now reported. It used to break the session’s Ctrl-C.

- `gbuf.size` may now be given as an integer
  (`options(gbuf.size = 5000L)`), which was previously ignored in favour
  of the default.

- [`gtrack.lookup()`](https://tanaylab.github.io/misha/reference/gtrack.lookup.md)
  errors raised before the first chromosome is written no longer carry a
  garbled file name.

- Writing an intervals set with `intervals.set.out` no longer fails with
  “protection stack overflow” on genomes with more than ~7,000 contigs.

- `gintervals.mapply(enable.gapply.intervals = TRUE)` no longer fails
  with “protection stack overflow” past ~8,300 intervals.

## misha 5.11.21

- `gtrack.attr.import(remove.others = TRUE)` no longer fails partway -
  leaving attributes applied to only the first track - when read-only
  attributes are set and several tracks are listed.
- Writing a 2D track no longer puts uninitialised bytes into each
  record, so the same input now produces identical files. Values read
  back were never affected.
- Track expressions are no longer evaluated once over uninitialised
  memory before each scan. Results were unaffected, but an expression
  could fail for reasons unrelated to your data.
- [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  no longer leaves the session uncleaned when an error occurs on its
  non-parallel fallback path.
- Reading a corrupt interval set no longer leaves one of misha’s own R
  objects exposed to garbage collection.
- **Behaviour change:** misha no longer changes your R session’s umask.
  It is applied only around misha’s own writes and restored immediately
  afterwards.
- New option `gpermissions.umask` (default `"0007"`): misha writes files
  as 660 and directories as 770. Set `"0002"` for the previous
  permissions, or `NULL` to follow your own umask.

## misha 5.11.20

- [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md)
  no longer leaks an R protection-stack slot on every call, and when it
  runs on several processes it reports a worker’s error instead of
  returning whatever the worker left behind.
- Reading a track after its database was rebuilt, or a track renamed,
  under the same path no longer fails with “Cannot open … track.dat”.
  Affects
  [`gtrack.mv()`](https://tanaylab.github.io/misha/reference/gtrack.mv.md),
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  and
  [`gintervals.update()`](https://tanaylab.github.io/misha/reference/gintervals.update.md)
  as well as
  [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md).
- [`gdataset.save()`](https://tanaylab.github.io/misha/reference/gdataset.save.md)
  errors instead of reporting success when a copy fails, and no longer
  mishandles namespaced names such as `"subdir.mytrack"`.
- [`gtrack.dataset()`](https://tanaylab.github.io/misha/reference/gtrack.dataset.md)
  and
  [`gintervals.dataset()`](https://tanaylab.github.io/misha/reference/gintervals.dataset.md)
  no longer return `NA` for tracks and interval sets that already
  existed.
- `intervals.set.out` arguments reject a non-string set name with a
  message naming the argument order.
- **Performance:** a scope that fits in one worker now runs in-process
  instead of forking a single child, and the worker start-up ramp is
  capped at 150 ms instead of growing with the fleet.
- **Behavior:** `gmax.processes` now auto-configures to at most 32
  workers. Raise it by hand for very large scans; hosts with fewer than
  46 cores are unaffected.
- The vignettes are now executed when the package is built, and the
  broken examples that exposed are fixed - including a reversed
  [`gintervals.save()`](https://tanaylab.github.io/misha/reference/gintervals.save.md)
  call and both cross-database copy recipes. Use
  `gtrack.copy(src, db = target)` to copy tracks between databases.
- `gtrack.export()` names an installable converter when
  `bedGraphToBigWig` is missing.
- Documentation: the query functions now document what each does with a
  `NaN` bin;
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)’s
  extra column is `intervalID`, not `columnID`; and
  [`gsample()`](https://tanaylab.github.io/misha/reference/gsample.md)/[`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  point at [`set.seed()`](https://rdrr.io/r/base/Random.html) rather
  than the long-removed `grnd.seed` option.

## misha 5.11.19

- **Crash fix:** catching a warning from
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md),
  [`gbins.quantiles()`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md),
  or from loading an intervals set that contains zero-length intervals -
  with `tryCatch(warning = )`, `options(warn = 2)`, or
  [`testthat::expect_warning()`](https://testthat.r-lib.org/reference/expect_error.html) -
  left the session broken: later multitasking calls failed, and the
  overlapping-iterator warning fell silent. The warnings themselves are
  unchanged.
- **Crash fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  of a 2D track (`rects`/`points`) into a database with more than
  `getOption("gmulticontig.2d.threshold", 100)` contigs - which includes
  hg38 with scaffolds - wrote past the end of an internal
  per-chromosome-pair buffer, crashing R or corrupting the track it was
  writing. Any 2D track produced by
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  into such a database before this release should be regenerated.
- **Bug fix:**
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  returned wrong values - zeros, and every percentile above them
  shifted - or aborted the session, when it ran across processes on a
  scope holding more values than `gmax.data.size` but fewer than
  `gquantile.edge.data.size` (100000 by default).
- **Bug fix:** 2D queries over an explicitly given 2D scope - a 2D
  track, or a 2D intervals set big enough to be stored as a big set -
  returned `NULL` on a database with more than
  `getOption("gmulticontig.2d.threshold", 100)` contigs while
  `gmultitasking` was on, and the correct result with it off. Every 2D
  entry point that multitasks was affected, including
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md),
  [`gsummary()`](https://tanaylab.github.io/misha/reference/gsummary.md),
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md),
  [`gdist()`](https://tanaylab.github.io/misha/reference/gdist.md),
  [`gcor()`](https://tanaylab.github.io/misha/reference/gcor.md),
  [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  and
  [`gintervals.mapply()`](https://tanaylab.github.io/misha/reference/gintervals.mapply.md).
- **Bug fix:**
  [`gcis_decay()`](https://tanaylab.github.io/misha/reference/gcis_decay.md)
  returned an all-zero decay curve on a database with more than
  `getOption("gmulticontig.2d.threshold", 100)` contigs - and `NULL`
  (surfacing as “attempt to set an attribute on NULL”) while
  `gmultitasking` was on - because it dropped every chromosome pair from
  its scope. Any cis-decay curve computed on such a database should be
  recomputed.
- **Behavior fix:** `score.thresh` is now mandatory for `pwm.count`
  virtual tracks and for `gseq.pwm(mode = "count")`, which also rejects
  a threshold vector instead of silently keeping its first element. The
  old default of 0 sits above the score range of any PSSM scored with a
  non-zero `prior`, so those calls counted nothing at all; pick a
  threshold from your own PSSM’s range, which `pwm.max` /
  `gseq.pwm(mode = "max")` reports. With `prior = 0` the default was a
  real exact-match threshold - pass `score.thresh = 0` explicitly and
  your results are unchanged. `pwm`, `pwm.max` and `pwm.max.pos` neither
  require nor use it.
- **Behavior fix:** the `pwm.edit_distance` family, `pwm.n_mutations`
  and
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md)
  take the same `score.thresh` values as `pwm.count`: a number, an
  integer, or the character or factor spelling of a number that a config
  file or a [`read.csv()`](https://rdrr.io/r/utils/read.table.html)
  column hands you. A missing (`NA`) threshold now errors: it used to
  return exactly what an out-of-reach threshold returns - an all-`NaN`
  column, or no rows at all from
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md) -
  so the two were indistinguishable.

## misha 5.11.18

- **Behavior fix:** passing overlapping intervals as a 1D iterator now
  warns that they were merged into wider blocks, naming one merged pair
  and the row it became. An interval nested inside another one counts as
  merged too: it widens no row, so it used to disappear silently. Exact
  duplicates stay silent - both copies come back as the same row, so no
  interval is missing from the output. Results are unchanged; to get one
  value per interval, call
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  with the same intervals as its scope and map the rows back with the
  `intervalID` column.
- **Crash fix:**
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  killed a worker process - failing the call and deleting the session
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html), with any database
  kept there - when it produced more than 64 rows per iterator interval,
  which is what a merged block of overlapping peaks typically does.
- **Behavior fix:**
  [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  errors when none of the chromosome names in a WIG / bedGraph / tab
  file exist in the genome database, instead of silently creating an
  all-NaN track. A partial match still imports the rest and now reports
  the names it skipped - as a message for scaffolds/contigs, or as a
  warning that aborts and leaves no track behind under
  `options(warn = 2)` when a skipped name looks like a primary
  chromosome.

## misha 5.11.17

- **Bug fix:** a virtual track whose
  [`gvtrack.iterator()`](https://tanaylab.github.io/misha/reference/gvtrack.iterator.md)
  `sshift`/`eshift` pushes the iterator interval off the chromosome now
  returns `NaN`, whatever the function. `pwm*`, `kmer*` and `masked*`
  returned `0` or `-Inf`, or a value that depended on the database
  format, and errored out (“start coordinate must be lesser than end
  coordinate”) when four or more sequence virtual tracks were extracted
  in one call; `coverage` and `neighbor.count` returned `0`,
  indistinguishable from a real answer. An interval that only partly
  leaves the chromosome is still clamped to it, as before.

## misha 5.11.15

- **Bug fix:**
  [`gintervals.import_bed()`](https://tanaylab.github.io/misha/reference/gintervals.import_bed.md),
  [`gintervals.import_gff()`](https://tanaylab.github.io/misha/reference/gintervals.import_gff.md)
  and
  [`gintervals.import_vcf()`](https://tanaylab.github.io/misha/reference/gintervals.import_vcf.md)
  now import gzipped files, and error on a truncated or corrupt `.gz`
  instead of importing whatever happened to decompress.
- **Behavior fix:**
  [`gvtrack.create()`](https://tanaylab.github.io/misha/reference/gvtrack.create.md)
  rejects parameter names that `func` does not accept, whether given in
  `params` or as named arguments, and rejects mixing the two in one
  call. A misspelled key was silently dropped and defaulted before, and
  `gvtrack.create("v", "trk", "avg", iterator = 10)` now errors instead
  of doing nothing. `masked.count`/`masked.frac` keep their existing
  warning.
- **Bug fix:**
  [`gbins.quantiles()`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md)
  and
  [`gbins.summary()`](https://tanaylab.github.io/misha/reference/gbins.summary.md)
  no longer drop the last `bin_expr`/`breaks` pair when `expr` is passed
  by name, which silently turned a 2-dimensional binning into a
  1-dimensional one.
- **Behavior fix:**
  [`gdist()`](https://tanaylab.github.io/misha/reference/gdist.md),
  [`gbins.quantiles()`](https://tanaylab.github.io/misha/reference/gbins.quantiles.md)
  and
  [`gbins.summary()`](https://tanaylab.github.io/misha/reference/gbins.summary.md)
  error when a scope (or `expr`, for the `gbins.*` functions) is given
  both positionally and by name; the named argument used to be discarded
  silently.
- [`gtrack.ls()`](https://tanaylab.github.io/misha/reference/gtrack.ls.md)
  accepts `pattern =` like its
  [`gintervals.ls()`](https://tanaylab.github.io/misha/reference/gintervals.ls.md)/[`gvtrack.ls()`](https://tanaylab.github.io/misha/reference/gvtrack.ls.md)
  siblings; as with `db`/`perl`/`fixed`, a track attribute of that name
  can no longer be filtered by name.

## misha 5.11.14

- **Database corruption fix:** creating or removing a track/interval set
  wrote the in-memory listing into `<groot>/.db.cache` without checking
  which database that listing came from. If `GROOT` and the listing had
  drifted apart -
  [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  interrupted with Ctrl-C mid-reload, or
  `misha.ext::gset_genome(force = FALSE)` restoring a memoized session -
  one database’s inventory was published into another’s cache, and every
  subsequent session on that database saw the wrong tracks until someone
  ran `gdb.reload(rescan = TRUE)`. The cache is now only written when
  the listing provably came from that database; otherwise it is marked
  dirty and rescanned.
- Ctrl-C during
  [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  is no longer swallowed: it unloads the session instead of returning as
  if it had succeeded.

## misha 5.11.13

- **Data corruption fix:**
  [`gtrack.create_pwm_energy()`](https://tanaylab.github.io/misha/reference/gtrack.create_pwm_energy.md)
  (and, for sequence-based virtual tracks,
  [`gtrack.smooth()`](https://tanaylab.github.io/misha/reference/gtrack.smooth.md),
  [`glookup()`](https://tanaylab.github.io/misha/reference/glookup.md)
  and
  [`gcis_decay()`](https://tanaylab.github.io/misha/reference/gcis_decay.md))
  opened the genome sequence before forking. Forked workers share the
  file offset of an inherited descriptor, so on an indexed database they
  read each other’s bytes - producing a small fraction of silently wrong
  values, varying run to run. Measured at 0.2% of bins on a 120 Mb
  scope.
- [`gseq.extract()`](https://tanaylab.github.io/misha/reference/gseq.extract.md)
  distributes large interval sets (500+) across processes when the
  sequence files are not already cached, which is where it spent nearly
  all of its time (19,000 intervals on an NFS database: ~200s -\> ~23s).
  Cached extractions and densely tiled interval sets stay in one
  process. Note it now forks like the other multitasking functions, and
  peak memory roughly doubles while the result is assembled;
  `gmultitasking = FALSE` restores the old behaviour.

## misha 5.11.12

- [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  no longer fails on non-Linux platforms: the bundled `bigWigToWig` is a
  Linux x86-64 binary, so macOS/Windows now use one found on `PATH` (or
  `options(misha.bigWigToWig = "...")`), with an actionable error if
  none is installed.
- [`gtrack.create_sparse()`](https://tanaylab.github.io/misha/reference/gtrack.create_sparse.md)
  can take the values from a `value` column of `intervals` when `values`
  is omitted, which rules out a values/intervals order mismatch.
  Documented that
  [`gintervals()`](https://tanaylab.github.io/misha/reference/gintervals.md)
  returns its rows sorted, so a separately held value vector must be
  reordered too.

## misha 5.11.11

- **Internal consistency:** `N`/`*` are now scored the same on both
  strands in the PWM energy routines (reverse used `log(0.25)`, forward
  used the column average; both now use the average). No behavior change
  for genomic scoring, where `N`-windows are masked to `-Inf`; keeps
  `DnaPSSM` in sync with the `prego` package.

## misha 5.11.10

- **Behavior fix:** non-multitask
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  (`options(gmultitasking = FALSE)`) no longer truncates the result to
  the first ~1000 intervals on a large scope; the streaming
  (`intervals.set.out=`) and in-memory results now match the
  multitasking output
  ([\#149](https://github.com/tanaylab/misha/issues/149)).

## misha 5.11.9

Fixes from a full source audit (see commit messages for details):

- **Behavior fix:**
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  /
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  no longer drop a mapping reachable only through a wider earlier chain
  when source chains overlap (`src_overlap_policy = "keep"`).
- **Behavior fix:**
  [`gtrack.export_bedgraph()`](https://tanaylab.github.io/misha/reference/gtrack.export_bedgraph.md)
  /
  [`gtrack.export_bigwig()`](https://tanaylab.github.io/misha/reference/gtrack.export_bigwig.md)
  write coordinates as plain integers; large round positions were
  previously emitted in scientific notation, corrupting the output.
- **Behavior fix:** track-parallel
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  (many tracks over an interval iterator) now returns value columns in
  the requested track order; worker scheduling could reorder them
  (column names were already correct).
- **Behavior fix:**
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  with multiple percentiles and `intervals.set.out=` no longer writes
  stale values for in-scope chromosomes the iterator does not cover (now
  correctly `NaN`).
- `pwm.edit_distance*` virtual tracks no longer read out of bounds for
  motifs longer than 64 bp.
- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  errors whose R message contains a `%` are reported cleanly instead of
  crashing the session.
- [`gtrack.create()`](https://tanaylab.github.io/misha/reference/gtrack.create.md)
  /
  [`gtrack.rm()`](https://tanaylab.github.io/misha/reference/gtrack.rm.md)
  run from a database subdirectory
  ([`gdir.cd()`](https://tanaylab.github.io/misha/reference/gdir.cd.md))
  no longer corrupt the root track listing cache for the next session.
- `gextract(..., file=)` with very many expressions no longer overflows
  its line buffer.
- **Behavior fix:**
  [`gintervals.canonic()`](https://tanaylab.github.io/misha/reference/gintervals.canonic.md)
  /
  [`gintervals.mark_overlaps()`](https://tanaylab.github.io/misha/reference/gintervals.mark_overlaps.md)
  return the correct `mapping` for 2D intervals (it was inverted,
  breaking the documented `tapply(..., mapping, ...)` pattern and 2D
  `mark_overlaps`).
- **Behavior fix:**
  [`gintervals.annotate()`](https://tanaylab.github.io/misha/reference/gintervals.annotate.md)
  fills `na_value` for query intervals that have no neighbor in range
  (previously left as `NA`).
- [`gtrack.convert()`](https://tanaylab.github.io/misha/reference/gtrack.convert.md)
  with an explicit target track now registers the new track (previously
  it was unusable, or trashed on an indexed database, until a reload).
- [`gtrack.import_set()`](https://tanaylab.github.io/misha/reference/gtrack.import_set.md)
  derives the track name from the file name only; a dot in a parent
  directory no longer truncates it (which silently collided imports).
- `gtrack.ls(db=...)` returns the tracks when only one database is
  loaded (previously `NULL`).
- [`gtrack.var.ls()`](https://tanaylab.github.io/misha/reference/gtrack.var.ls.md)
  accepts an expression (e.g. `tracks[i]`) as the track argument, like
  `gtrack.var.get/set/rm`.
- [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  leaves the current database loaded when the target’s `chrom_sizes.txt`
  is missing or malformed (previously it unloaded the session first).
- Fixed out-of-bounds memory accesses in
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  aggregation, strand-autocorrelation reads near contig ends, and
  indexed fixed-bin track validation; clearer “data size exceeded”
  message.
- Non-ASCII track attribute values no longer truncate when read back.
- [`gtrack.array.extract()`](https://tanaylab.github.io/misha/reference/gtrack.array.extract.md)
  rejects `NA` column indices instead of forwarding them.
- Fixed a 2D indexed-format writer that produced unreadable interval
  sets under `options(gmulticontig.indexed_format = TRUE)`.
- `created.by` provenance strings for
  [`gtrack.2d.create()`](https://tanaylab.github.io/misha/reference/gtrack.2d.create.md),
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md),
  and
  [`gtrack.modify()`](https://tanaylab.github.io/misha/reference/gtrack.modify.md)
  are now well-formed.
- `gmax.processes` is floored at 1 (was 0 on single-core /
  undetectable-core hosts).
- Internal hardening:
  [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  no longer leaks buffers on error paths; corrupt-file checks in the
  on-disk 2D quadtree.

## misha 5.11.8

- **Behavior fix:** 2D
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  now aggregates overlapping mapped rectangles instead of inserting them
  as overlapping objects (which corrupted read-back and double-counted).
  `multi_target_agg`, `na.rm`, and `min_n` now apply to 2D tracks too,
  matching the 1D path. Overlaps arise when a chain maps disjoint source
  rectangles onto overlapping target rectangles; lifted 2D track values
  change accordingly.

## misha 5.11.7

- **Behavior fix:**
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  no longer silently drops an interval whose start coincides with its
  leftmost overlapping chain when it is lifted in the same call after a
  wider interval (a `map_interval` slow-path miss; the carried hint had
  advanced past the chain). Affected multi-interval lifts under any
  target policy.
- [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  now rejects the cluster target-overlap policies
  (`best_source_cluster`, `best_cluster_union`, `best_cluster_sum`,
  `best_cluster_max`) with a clear error - they are implemented only for
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md);
  previously they failed with a confusing internal message.

## misha 5.11.6

- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  aggregation (`multi_target_agg`) now combines all distinct source bins
  that map to a target bin, instead of keeping only the first when
  several come from the same chain. Previously, with a chain whose
  blocks are not aligned to the bin grid (i.e. most real liftovers),
  `max`/`sum`/`mean`/`count` reflected only the first contributing
  source bin. (`gintervals.liftover` was already correct.) Lifted track
  values change accordingly.

## misha 5.11.5

- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  /
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  with a minus-strand chain that the target-overlap sweep truncates or
  splits (e.g. under `tgt_overlap_policy = "auto"`) now keep the correct
  reversed source coordinates for the surviving slice instead of the
  coordinates of the discarded half.
- **Behavior fix:**
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  /
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  no longer drop a chain’s finite contribution to a target locus when
  the same chain also maps a `NaN` source bin there with `na.rm = TRUE`;
  NaN pieces are now removed before the per-chain merge.
- **Behavior fix:** 2D
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  no longer drops rectangles when the chain has multiple blocks (the
  quadtree’s spatial iteration order defeated a carried mapping cursor).

## misha 5.11.4

- **Behavior fix:**
  [`gintervals.liftover()`](https://tanaylab.github.io/misha/reference/gintervals.liftover.md)
  /
  [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  no longer drop a mapping through a wider earlier source chain when
  source chains overlap (`src_overlap_policy = "keep"`). The
  `map_interval` fast path trusted a carried cursor as the leftmost
  overlap after checking only its immediate predecessor; it now confirms
  leftmost-ness via the per-chromosome prefix-max, falling back to the
  full search otherwise.

## misha 5.11.3

- **Behavior fix:** `gtrack.liftover(tgt_overlap_policy = "agg")` no
  longer drops a lifted contribution that spans a target bin boundary
  when an overlapping chain shares its interval. The per-bin sweep
  over-advanced its cursor, losing the spanning contribution for the
  next bin and producing spurious `NaN`s (or wrong aggregates) in bins
  fed by multiple overlapping chains.

## misha 5.11.2

- **Behavior fix:** `gintervals.load_chain(..., src_groot=)` no longer
  leaves the session pointing at the source database after validation.
  It now fully restores the active database - the working directory
  (`GWD`), loaded datasets and virtual tracks included, not just the
  genome root.

## misha 5.11.1

- **Behavior fix:**
  [`gquantiles()`](https://tanaylab.github.io/misha/reference/gquantiles.md)
  /
  [`gintervals.quantiles()`](https://tanaylab.github.io/misha/reference/gintervals.quantiles.md)
  name percentile columns with the shortest decimal that round-trips
  each percentile, so nearby percentiles no longer collapse to the same
  name - e.g. `0.123456789` and `0.1234567891` previously both became
  `"0.123457"`, and `0.9999999` became `"1"` (colliding with the `1.0`
  quantile). Common percentiles (`0.5`, `0.95`, …) are unchanged.

## misha 5.11.0

- **Breaking:**
  [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  no longer truncates auto-generated column names to 40 characters -
  columns are named after the full expression (the complete track name)
  instead of `<first 37 chars>...`. Long names that previously collapsed
  to the same truncated name, hiding a column, are now distinct. Pass
  `colnames=` to set names explicitly.

## misha 5.10.3

- **Behavior fix:** reading an indexed dense track on an empty
  (length-0) contig that follows a populated one in the same scan no
  longer returns the previous chromosome’s values. The mmap read path
  (added in 5.6.7) left its window pointing at the prior chrom on a
  length-0 entry, so `max.pos.*`/`min.pos.*`, mixed-function, and
  `avg`+`nearest` virtual tracks could read stale values for the empty
  contig instead of `NA`. Single-function `avg`/`sum`/`lse` tracks were
  unaffected.
- **Behavior fix:** `pwm.edit_distance` / `pwm.edit_distance.pos` /
  `pwm.max.edit_distance` with `direction = "below"` and `max_edits` set
  no longer skip N-containing windows. An N is not a mandatory edit when
  going below threshold, so an N-heavy window already scoring below
  threshold needs 0 edits; the N-count skip (added in 5.6.11) wrongly
  pruned such windows, returning `NA` or missing the true minimum. The
  skip is now restricted to `direction = "above"` substitutions-only,
  where it is exact.

## misha 5.10.2

- **Performance fix:** a single-function `lse` (or
  `sum`/`exists`/`size`) virtual track scanned over a sliding window
  (`gvtrack.iterator(sshift=, eshift=)`) genome-wide is fast again.
  Since 5.6.7 a single-function “fast path” recomputed the windowed
  reduction from scratch on every step, bypassing the incremental
  sliding-window path; the common motif-energy quantile workload
  (windowed `lse` + `gquantiles`/`gscreen`) was ~2.5x slower (worse with
  wider windows). Such single-function reducers now keep the
  sliding-window path. Output is unchanged.

## misha 5.10.1

- **Behavior fix:** indexed dense tracks whose first genome chrom has no
  data (typically produced by
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  when the destination DB has a leading chrom that was not in the
  source’s per-chrom files) no longer report `bin.size = 0` from
  [`gtrack.info()`](https://tanaylab.github.io/misha/reference/gtrack.info.md)
  and no longer SIGFPE on subsequent reads.
  `GenomeTrackFixedBin::init_read` now back-fills `m_bin_size` from the
  first non-empty index entry on a length-0 lookup, instead of leaving
  it at the constructor default.
- **Behavior fix:**
  [`gtrack.info()`](https://tanaylab.github.io/misha/reference/gtrack.info.md)
  on a per-chromosome dense track whose first genome chrom has no
  per-chrom file (an empty scaffold, or a partial track) now reports the
  correct `bin.size` instead of erroring with “No such file or
  directory”. This also unblocks
  [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  of such tracks, which calls
  [`gtrack.info()`](https://tanaylab.github.io/misha/reference/gtrack.info.md)
  on the source.

## misha 5.10.0

- [`gdb.install_intervals()`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md)
  /
  [`gdb.build_genome()`](https://tanaylab.github.io/misha/reference/gdb.build_genome.md)
  now attach `name` (transcript accession) and `geneName` (gene symbol)
  columns to the installed `tss`/`exons`/`utr3`/`utr5` sets, taken from
  the source annotation. Sources without symbols build cleanly with a
  blank `geneName`.

## misha 5.9.1

#### Bug fixes

- **Behavior fix:** the `distance`, `distance.edge`, and
  `distance.center` virtual-track functions now always return the true
  nearest source interval. With overlapping or nested sources
  (e.g. `intervs.global.rmsk`) the old scan could return a non-nearest
  interval - even a nonzero distance for a query that overlaps the
  source. `distance.edge` again matches `gintervals.neighbors` exactly.
- `distance.center` now accepts overlapping source intervals (a query
  center inside several resolves to the nearest center) instead of
  erroring at vtrack creation.

## misha 5.9.0

#### New features

- [`gintervals.2d.intersect()`](https://tanaylab.github.io/misha/reference/gintervals.2d.intersect.md)
  and
  [`gintervals.2d.union()`](https://tanaylab.github.io/misha/reference/gintervals.2d.union.md)
  for general 2D (rectangle) interval set operations, complementing the
  existing
  [`gintervals.2d.band_intersect()`](https://tanaylab.github.io/misha/reference/gintervals.2d.band_intersect.md).
  Intersection clips overlapping rectangles pairwise per chromosome
  pair; union concatenates without merging (the union of two rectangles
  is not a rectangle).
- [`gintervals.from_strings()`](https://tanaylab.github.io/misha/reference/gintervals.from_strings.md)
  builds 1D intervals from UCSC-style coordinate strings such as
  `"chr1:1000-2000"` (optional `:+`/`:-` strand; a bare `"chr1"` is the
  whole chromosome).
- [`gvtrack.clear()`](https://tanaylab.github.io/misha/reference/gvtrack.clear.md)
  removes all virtual tracks of the current working directory in one
  call.
- [`gdb.unload()`](https://tanaylab.github.io/misha/reference/gdb.unload.md)
  unloads the active genome database and resets the session to an
  uninitialized state.

## misha 5.8.1

#### Bug fixes

- [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  and the strand-autocorrelation importer now print a correct message
  (instead of a garbage value or a possible crash) when given a
  non-positive `cols.order` entry; the latter also reports the offending
  `maxread` rather than `binsize`.
- [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  validates the output trackdb destination before writing the FASTA, so
  a pre-existing trackdb with `overwrite = FALSE` no longer leaves an
  orphaned output file behind.

#### Performance

- [`gintervals.force_range()`](https://tanaylab.github.io/misha/reference/gintervals.force_range.md)
  is markedly faster when writing to an output set (or with big-set
  inputs) on genomes with many contigs: the per-chromosome
  chromosome-end lookup is computed once instead of being re-derived
  from the full genome on every chromosome.

## misha 5.8.0

- [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  now accepts BAM files directly: bgzip magic bytes are auto-detected
  and the file is streamed through `samtools view` into the existing
  parser. Requires `samtools` on `PATH` (declared in
  `SystemRequirements`); a clear error names the missing tool otherwise.
  For BAM input the function treats the default
  `cols.order = c(9, 11, 13, 14)` as SAM mode (i.e. `NULL`); explicitly
  passing a non-NULL `cols.order` with a BAM file is rejected with an
  error.
- [`gtrack.import_mappedseq()`](https://tanaylab.github.io/misha/reference/gtrack.import_mappedseq.md)
  also auto-detects plain gzipped SAM / TSV input (`.sam.gz`, `.tsv.gz`)
  via zlib. No user-facing API change.
- Progress reporting now caps at 100% (previously could overshoot when
  iterator step budgets were under-estimated).

## misha 5.7.4

#### Bug fixes

- **Behavior fix:**
  [`gintervals.load()`](https://tanaylab.github.io/misha/reference/gintervals.load.md)
  of a 1D/2D big intervals set whose meta-stats has exactly one row was
  returning the wrong slice (typo `meta$stat` -\> `meta$stats`).
- **Behavior fix:** `gtracksummary()` /
  [`gintervals.summary()`](https://tanaylab.github.io/misha/reference/gintervals.summary.md)
  standard deviation now returns 0 instead of NaN on nearly-constant
  input; same catastrophic-cancellation clamp applied in Spearman
  correlation.
- **Behavior fix:**
  [`gtrack.rm()`](https://tanaylab.github.io/misha/reference/gtrack.rm.md)
  /
  [`gintervals.rm()`](https://tanaylab.github.io/misha/reference/gintervals.rm.md)
  / [`gdir.rm()`](https://tanaylab.github.io/misha/reference/gdir.rm.md)
  in a non-interactive session without `force = TRUE` now stop with a
  clear message instead of crashing on `readLines(n = 1)` returning
  length-zero.
- **Behavior fix:**
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  rejects `nuc_probs` with duplicated or missing names (previously
  silently produced NaN probabilities).
- [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  accepts bedGraph from genomes whose contig names don’t start with
  `chr` (Ensembl-style, non-mammalian, scaffolded contigs).
- Plugged FILE-handle leaks on exception paths in big-intervals readers,
  `RSaneSerialize`/`RSaneUnserialize`, and
  `Computer2D::unserializeComputer2D`.
- Numerous correctness fixes in error messages (typos, missing `sprintf`
  args, broken format specifiers) and defensive emptiness handling
  (`1:length()` / `1:nrow()` -\>
  [`seq_along()`](https://rdrr.io/r/base/seq.html) /
  [`seq_len()`](https://rdrr.io/r/base/seq.html)).

#### Performance

- Removed O(N²) per-chromosome accumulator patterns in
  `.gintervals.apply` and the gintervals FUN closures (`gintervals.diff`
  / `.intersect` / `.union` / `.canonic` / `.normalize` / `.rbind` /
  `.neighbors` / `gintervals.mapply`). ~70× speedup at 5000+
  chromosomes; previously catastrophic on million-contig
  scHi-C-scaffolded genomes.
- [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md)
  chromosome-boundary clamp vectorized: O(N) instead of O(N ·
  scaffolds).

## misha 5.7.3

- [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md)
  now also clears the C++ track-index cache, so a track replaced
  out-of-process (sibling R session, manual rebuild from another script)
  is picked up by the running session without restarting R. Previously
  the cached track type could shadow the new on-disk track and surface
  as
  e.g. `function global.percentile.max is not supported by sparse tracks`
  after the track was already rebuilt as dense.

## misha 5.7.2

- [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  of a malformed WIG/CSV file now surfaces the underlying parser error
  (file name, line number, what was wrong) instead of the opaque
  `Unrecognized format of file ...`. Makes typical failure modes (e.g. a
  value line glued to a fixedStep header from a botched cat-style
  concatenation) diagnosable at a glance.

## misha 5.7.1

- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  gains an `intervals_join` argument with values `"id"` (default;
  current behavior), `"intervals"` (drop `intervalID`, attach the input
  intervals data frame’s columns to each output row), or `"none"` (drop
  `intervalID`). Built-in replacement for
  `misha.ext::gextract.left_join`, around 2x faster on wide-window
  workloads (e.g. TSS +/- 5kb at 50bp iterator).
- Fixed
  [`gtrack.import()`](https://tanaylab.github.io/misha/reference/gtrack.import.md)
  of BED files with `binsize` failing with
  `func argument is not a string`. The BED-to-dense path was not updated
  when
  [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md)
  gained the `func` argument in 5.6.31; it now passes the historical
  `"weighted.mean"` default.

## misha 5.7.0

- New
  [`gintervals.to_mat()`](https://tanaylab.github.io/misha/reference/gintervals.to_mat.md)
  and
  [`gintervals.from_mat()`](https://tanaylab.github.io/misha/reference/gintervals.from_mat.md)
  round-trip an intervals + values data.frame to a numeric matrix
  indexed by intervals. Pass `labels = FALSE` to skip rowname
  construction.

## misha 5.6.33

#### Performance

- Track-creation writes
  ([`gtrack.create_sparse()`](https://tanaylab.github.io/misha/reference/gtrack.create_sparse.md),
  [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md),
  [`gtrack.create()`](https://tanaylab.github.io/misha/reference/gtrack.create.md),
  [`gtrack.smooth()`](https://tanaylab.github.io/misha/reference/gtrack.smooth.md),
  [`gtrack.modify()`](https://tanaylab.github.io/misha/reference/gtrack.modify.md),
  [`gtrack.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gtrack.convert_to_indexed.md))
  coalesce into far fewer syscalls on networked filesystems by bumping
  the stdio buffer to 1 MiB on every misha-managed write file.
  Noticeable on NFS-mounted track DBs.
- [`gtrack.create_sparse()`](https://tanaylab.github.io/misha/reference/gtrack.create_sparse.md)
  on per-chromosome (non-indexed) DBs now creates the empty-chrom
  signature files in parallel via raw POSIX syscalls. Worker count is
  configurable via the `gtrack.create.threads` option (default 4,
  matching NFSv3 CREATE concurrency).

#### Bug fixes

- **Behavior fix:** `gtrack.rm("X")` followed by
  `gtrack.create_*("X", ...)` (and the analogous `gintervals.rm` +
  `gintervals.save` cycle) on the same indexed DB no longer breaks
  subsequent reads. The process-static index caches keyed by
  track/intervals directory path were never invalidated, so after
  rm-then-recreate readers could route to a stale layout and error with
  `Cannot open track.dat: No such file or directory` or silently return
  data from the prior lifecycle. Latent since v5.1.1 (1D tracks and
  interval sets) and v5.5.0 (2D tracks).

## misha 5.6.32

- Fixed
  [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md)
  returning wrong values (and `func = "coverage"` exploding to huge
  numbers) when overlapping intervals of mixed lengths fed into the same
  bin. Older callers using the default `func = "weighted.mean"` got
  plausible-looking but algebraically wrong means in affected bins.
- Additional cache-protection fixes covering tracks and intervals path
  lookups; closes the remaining same-family GC-safety gaps after the
  5.6.31 chromkey fix.

## misha 5.6.31

- [`gtrack.create_dense()`](https://tanaylab.github.io/misha/reference/gtrack.create_dense.md)
  gains a `func` argument selecting the per-bin aggregation over
  overlapping intervals: `"weighted.mean"` (default, unchanged from
  before), `"weighted.sum"`, `"max"`, `"min"`, `"median"`, `"count"`,
  and `"coverage"` (= `sum(v_i * ov_i) / binsize`, i.e. average per-base
  signal; with `values = rep(1, n)` this is a ChIP-seq-style pileup
  track in one call).
- Fixed crashes when calling misha functions after
  [`gdb.init_examples()`](https://tanaylab.github.io/misha/reference/gdb.init_examples.md)
  on some R installations.
- `gdb.install_intervals(..., sets = "genes")` from NCBI no longer
  aborts on a handful of unconvertible GFF records (typically the
  immunoglobulin loci in RefSeq human/mouse): `gff3ToGenePred` is now
  invoked with `-warnAndContinue`, so the offending transcripts are
  skipped with a warning and the rest of the genome is installed.

## misha 5.6.30

- [`gtrack.rm()`](https://tanaylab.github.io/misha/reference/gtrack.rm.md)
  (and
  [`gintervals.rm()`](https://tanaylab.github.io/misha/reference/gintervals.rm.md))
  now returns immediately even when the target directory contains
  millions of files; the actual filesystem cleanup runs in the
  background.
- Track creation
  ([`gtrack.create()`](https://tanaylab.github.io/misha/reference/gtrack.create.md)
  and friends) is now atomic on databases with many contigs: an
  interrupted create no longer leaves a partial track directory that
  blocks re-creation. Cleanup of failed creates runs in the background.
- On indexed databases,
  [`gtrack.create()`](https://tanaylab.github.io/misha/reference/gtrack.create.md)
  for dense (fixed-bin) and sparse tracks now writes the indexed format
  (`track.dat` + `track.idx`) directly instead of writing N
  per-chromosome files and then deleting them. Substantially faster on
  databases with \>1M contigs.
- 2D track / interval-set creation and meta builders no longer allocate
  `O(num_contigs^2)` per-pair entries. `gtrack.create_meta()` for 2D
  tracks uses `track.idx` (indexed) or a directory scan (legacy) to
  enumerate populated pairs instead of probing all N\*N. Enables 2D
  tracks on databases with \>1000 contigs without OOM or multi-day
  metadata scans.
- [`gdataset.info()`](https://tanaylab.github.io/misha/reference/gdataset.info.md)
  and `gdataset.ls(dataframe=TRUE)` now use a single C++ filesystem
  traversal (with FTS_SKIP) instead of two recursive R-level
  [`list.files()`](https://rdrr.io/r/base/list.files.html) calls. Faster
  on databases with many tracks/intervals when `.db.cache` is missing or
  stale.
- [`gtrack.liftover()`](https://tanaylab.github.io/misha/reference/gtrack.liftover.md)
  now writes the indexed format directly when the target database is
  indexed, avoiding ~1M per-chromosome empty-placeholder file creations
  when lifting onto a many-contig genome.
- `gdb.convert_to_indexed(convert_tracks = TRUE)` and
  `convert_intervals = TRUE` accept a new `threads` argument (default:
  `min(detectCores(), 8)`) and run per-track conversions in parallel via
  [`parallel::mclapply`](https://rdrr.io/r/parallel/mclapply.html).
  Per-track failures are reported as warnings without aborting the
  batch.
- `gtrack.create_meta()` for sparse/array tracks on indexed databases
  now consults `track.idx` to find populated chromosomes instead of
  stat’ing per-chromosome files that don’t exist. Drops a one-time
  O(N_contigs) syscall cost from the first use of a sparse/array track.
- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  / [`gscreen()`](https://tanaylab.github.io/misha/reference/gscreen.md)
  and other track-expression iterators now validate indexed 1D tracks
  via `track.idx` instead of stat’ing it once per chromosome. On a
  1.28M-contig database, `gextract` of 100 random 5 bp intervals from a
  dense indexed track drops from ~64 s to ~8 s (system time from ~52 s
  to ~2 s).
- Fixed
  [`gintervals.random()`](https://tanaylab.github.io/misha/reference/gintervals.random.md)
  rejecting chromosomes whose length exactly equals
  `size + 2*dist_from_edge` (where a single valid interval is available)
  and biasing sampling away from the right edge. The no-filter path now
  uses the same full-range semantics as the filter path.
- Most misha functions paid a fixed ~1.5 s setup cost on million-contig
  databases (rebuilding the chromosome table and the all-genome interval
  list on every call). Both are now cached. On a 1.28M-contig database,
  [`gtrack.info()`](https://tanaylab.github.io/misha/reference/gtrack.info.md)
  drops from ~1.4 s to \<1 ms and
  [`gseq.extract()`](https://tanaylab.github.io/misha/reference/gseq.extract.md)
  from ~14 s to ~0.4 s; smaller genomes are unaffected.
- [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
  is ~3x faster on million-contig databases (~13 s -\> ~5 s on a
  1.28M-contig DB).
- [`gextract()`](https://tanaylab.github.io/misha/reference/gextract.md)
  and other scan operations are faster on indexed tracks of databases
  with many chromosome aliases (skips a per-contig alias lookup that has
  no effect on indexed tracks).
- [`gdb.install_intervals()`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md)
  from `ncbi` now translates chrom names to the groot’s convention,
  fetches `genes` and `rmsk` from the NCBI FTP when the Datasets API
  doesn’t ship them (older / suppressed accessions like GRCm38.p6), and
  no longer downloads the FASTA.
- `min_coverage` is now checked after the alias rescue passes, so hybrid
  naming (e.g. UCSC-style chroms mixed with bare GenBank accessions)
  passes at the strict default.

## misha 5.6.29

- [`gdb.install_intervals()`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md)
  now errors if any requested set is unavailable from the source
  (previously skipped silently with a warning). Pass `force = TRUE` to
  demote the error to a summary warning and install the available sets.

## misha 5.6.28

- [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md)
  gained a `db` argument to copy tracks across databases, and an
  `overwrite` argument to replace existing destinations. Format
  conversion (per-chromosome \<-\> indexed) and chromosome-order remap
  are handled automatically. Multi-track input is also supported.

## misha 5.6.27

- Added `gdb.build_genome(name)` for build-from-source genome creation.
  Backends: `ucsc` (golden path), `ucsc-hub` (224/241 Zoonomia mammals),
  `ncbi` (Datasets API), `manual`, `local`, `s3`. `name` resolves
  through a registry chain (`misha.genome_registry` option,
  project-local `misha.yaml`, built-in `inst/genomes.yaml`), with a
  fallback to `ucsc-hub` for `GC[FA]_*` accessions. Companions:
  [`gdb.list_genomes()`](https://tanaylab.github.io/misha/reference/gdb.list_genomes.md),
  [`gdb.genome_info()`](https://tanaylab.github.io/misha/reference/gdb.genome_info.md).
- Added
  [`gdb.install_intervals()`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md)
  to layer gene / `rmsk` / `cgi` / cytoband sets onto an existing
  groot - useful for adding annotations to a private FASTA build or
  resuming a failed install without re-fetching. `rmsk` now also
  produces per-class subsets `rmsk_<class>` (e.g. `rmsk_sine`).
- Naming alignment to external schemes (e.g. HAL canonical names) via
  `target_chroms` / `target_lengths` / `match_by_length` (default
  `TRUE`) / `chrom_naming` / `min_coverage` arguments: misha picks the
  chromAlias column that best matches the target and falls back to
  per-row length pairing when a single column doesn’t cover everything.
  UCSC-hub builds also merge `<acc>_assembly_report.txt` when present to
  expose extra alias columns. Coverage is bp-weighted on the groot side,
  so small unmapped contigs (e.g. a 16 kb mitochondrion) don’t trip
  thresholds.
- Cheap pre-flight runs before any multi-GB download: UCSC-hub coverage
  is checked from ~190 KB of metadata; NCBI annotation availability is
  checked via the Datasets `dataset_report`. Missing-annotation builds
  drop `genes` with an actionable warning (suggesting a RefSeq companion
  if one exists). Post-pre-flight failures clean up the partial output
  directory.
- Added
  [`gdb.install_gff3_converter()`](https://tanaylab.github.io/misha/reference/gdb.install_gff3_converter.md)
  /
  [`gdb.install_gtf_converter()`](https://tanaylab.github.io/misha/reference/gdb.install_gtf_converter.md)
  to pre-install the UCSC `gff3ToGenePred` / `gtfToGenePred` binaries;
  override paths via `MISHA_GFF3_TO_GENEPRED` / `MISHA_GTF_TO_GENEPRED`.
  UCSC’s prebuilt binaries need glibc \>= 2.34; older systems can
  `conda install -c bioconda ucsc-gff3togenepred ucsc-gtftogenepred`.
- **Renames in
  [`gdb.build_genome()`](https://tanaylab.github.io/misha/reference/gdb.build_genome.md)**:
  argument `annotations` -\> `sets`; track `cpgIsland` -\> `cgi`.
- `gsetroot` is much faster on fragmented assemblies (e.g. ~93 s -\> ~11
  s on a 2.4M-contig genome).
  [`gdb.build_genome()`](https://tanaylab.github.io/misha/reference/gdb.build_genome.md)
  and
  [`gdb.install_intervals()`](https://tanaylab.github.io/misha/reference/gdb.install_intervals.md)
  are also substantially faster on large assemblies (vectorized
  chromAlias translation and RepeatMasker `.out` parsing, optional
  `data.table` for genePred I/O).

## misha 5.6.26

- Fixed `gpartition`, `gquantiles` and other consumers of `BinFinder`
  silently routing every value into the highest bin when the breaks
  vector contained both `-Inf` and `+Inf` (e.g. `c(-Inf, 0, Inf)`). The
  uniform-binsize fast path computed `Inf/Inf = NaN` whose cast to int
  is undefined behaviour. `BinFinder::init` now falls back to binary
  search when binsize is non-finite.

## misha 5.6.25

- [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  and
  [`gsynth.random()`](https://tanaylab.github.io/misha/reference/gsynth.random.md)
  now preserve `N` (and lowercase `n`) positions from the original
  reference by default. Previously, every position was filled with a
  sampled/random ACGT base, so reference gaps and centromeres came out
  as fabricated nucleotides. Pass `preserve_n = FALSE` to restore the
  legacy behavior.

## misha 5.6.24

- Fixed `gquantiles` (`gmultitasking = FALSE`) hanging for hours on the
  first `global.percentile.max` lookup of a fresh dense track
  (regression in the 5.6.20 single-process fast path). Above
  ~2\*log_2(N) target ranks the fast path now sorts the reservoir once
  and indexes; below it the suffix walk is preserved. Single-process and
  multitask results remain bit-identical.
- Fixed small-scope `gscreen` regression introduced in 5.6.7 by
  sub-chromosome range splitting: with `iterator=1` on a ~5 Mb scope,
  range-split forks were too small to amortise fork overhead. Added a
  500 kbp-per-kid floor; full-genome scans still cap at `gmax.processes`
  kids. Measured chr19:0-5 Mb gscreen: 1.47 s -\> 0.31 s.

## misha 5.6.23

- Improved error messages: “start exceeds or equals to end” now mentions
  misha’s 0-based half-open convention and the GFF/VCF 1-based hint;
  “chromosome does not exist” lists known chromosomes and points to
  `CHROM_ALIAS`.
- C++ converter now emits an R warning (“N intervals had start == end
  and were extended by 1bp”) when zero-length intervals from a loaded
  file are auto-bumped (previously silent).
- Added
  [`gintervals.import_bed()`](https://tanaylab.github.io/misha/reference/gintervals.import_bed.md),
  [`gintervals.import_gff()`](https://tanaylab.github.io/misha/reference/gintervals.import_gff.md),
  [`gintervals.import_vcf()`](https://tanaylab.github.io/misha/reference/gintervals.import_vcf.md)
  for direct import from common interval file formats. All three
  normalize chromosome names via `CHROM_ALIAS`, apply misha’s 0-based
  half-open convention (subtracting 1 from start for 1-based GFF/GTF/VCF
  inputs), and preserve common metadata columns (`name`/`score`/`strand`
  for BED; `type`/`source`/`score`/`attrs` for GFF;
  `id`/`ref`/`alt`/`qual`/`filter`/`info` for VCF).

## misha 5.6.22

- Intervals’ `strand` column now accepts character (`"+"`, `"-"`, `"."`,
  `"*"`, `""`) or factor input in addition to numeric `1`/`-1`/`0`.
  Strings are normalized to the numeric convention at the R-\>C++
  boundary; output stays numeric.

## misha 5.6.21

- Added `prior` argument to
  [`gsynth.train()`](https://tanaylab.github.io/misha/reference/gsynth.train.md)
  (default `"marginal"`). Per-bin Dirichlet priors are now learned from
  the trainer’s own counts by default, so unobserved (cell,
  k-mer-context) entries fall back to the cell’s empirical base
  composition instead of uniform 1/4. Other modes: `"global"`,
  `NULL`/`"uniform"`, length-4 numeric, and `n_bins x 4` matrix.
- CDF formula changed from `(N + alpha) / (sum_a N + 4*alpha)` to
  `(N + alpha * pi_a(b)) / (sum_a N + alpha)` (pi sums to 1). To
  reproduce the pre-5.6.21 Laplace-add-one behavior, pass
  `prior = NULL, pseudocount = 4`.
- `.gsm` metadata gains optional `prior`/`prior_mode` fields; older
  files load with `prior = uniform` (their on-disk CDF is the truth).

## misha 5.6.20

- Fixed `gquantiles` hanging for many minutes on dense `binsize=1`
  whole-genome scans. Kids now sort their samples buffer before packing
  and the parent does a heap-based k-way merge instead of a global
  single-thread sort; the single-process path uses `std::nth_element`
  per percentile rank. mm10 dense full-genome `gquantiles`: was hung,
  now ~75 s (multitask) / ~270 s (single-process).

## misha 5.6.19

- Fixed `gintervals.load` failing with “invalid columns definition”
  after `gintervals.save` of a bigset whose input had character `chrom`
  (e.g. a tibble from `dplyr`). On-disk per-chromosome files and the
  `.meta` zeroline now both store `chrom`/`chrom1`/`chrom2` as factor
  with full ALLGENOME levels, and the on-disk frame is normalized to
  plain `data.frame`.

## misha 5.6.18

- Added
  [`gsynth.score()`](https://tanaylab.github.io/misha/reference/gsynth.score.md):
  writes a misha fixed-bin dense track of summed natural-log conditional
  probability under a trained stratified Markov-k model. Two scored
  tracks subtracted at any resolution give a windowed log-Bayes-factor.
  `mask` argument NA-poisons positions inside the mask (e.g. repeats);
  predicted-base `N` is unconditional NA.
- [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  now looks up the stratum bin at `pos - k` to match
  [`gsynth.train()`](https://tanaylab.github.io/misha/reference/gsynth.train.md).
  Previously it queried the bin at the predicted-base position, which
  differed from training at the first `k` bp of every iter window.
  Cached `.gsm` models are unchanged; samples generated with earlier
  versions had a slight stratum-shift artifact at iter boundaries.
- Added `getOption("gmultitasking.strategy")` for `gextract` (default
  `"auto"`). For large many-track workloads (\>= 8 tracks, non-streaming
  iterator) `auto` routes to a track-parallel mode (each worker handles
  a track subset across all tiles) instead of the legacy tile-parallel
  mode. Realistic 3,110 motif tracks x 2.19M peaks: 57.6 min vs ~3.4 h
  projected (3.5x per-track speedup). Override with
  `options(gmultitasking.strategy = "tracks" | "tiles" | "auto")`.

## misha 5.6.17

- Fixed `gextract` over thousands of tracks failing with “Too many open
  files” (EMFILE). `BufferedFile` handles are now released once data is
  loaded (sparse) or mmapped (dense), so the open-FD count no longer
  scales with track count. Negligible perf cost.
- Fixed dense-track `gextract` regression introduced in v5.6.11 where
  calls over ~50 motif tracks became 10-20x slower. `MmapFile` no longer
  eagerly pages with `MAP_POPULATE`, and track-validation loops use a
  metadata-only path (stat for size, read `bin_size` once) instead of
  round-tripping `init_read()` per chromosome per track. Tamar’s
  51-motif workload: 22 s -\> 0.4 s.
- Added an opt-in performance regression test (`MISHA_PERF_TESTS=true`)
  covering many-track `gextract` setup overhead.

## misha 5.6.16

- [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  with `output_format = "fasta"` now writes a samtools-compatible `.fai`
  alongside the FASTA, removing the need to call `samtools faidx` by
  hand. Matches the convention already used by
  [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md).
- Added `cell_merge` argument to
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  and a companion exported utility
  [`gsynth.cell_merge()`](https://tanaylab.github.io/misha/reference/gsynth.cell_merge.md).
  Unlike `bin_merge` (which redirects bins independently along each
  dimension), `cell_merge` redirects specific per-joint-cell CDFs to
  other joint cells (e.g. `(GC=0.725, CG=0.05) -> (GC=0.70, CG=0.08)`).
  Intended for reassigning under-trained joint cells to a
  nearest-sufficient neighbor to avoid sequence leakage from tiny
  training sets.
- Added `gsynth.forbid_kmer(model, pattern)` returning a new
  `gsynth.model` whose samples are guaranteed pattern-free downstream of
  the seeding window (e.g. `gsynth.forbid_kmer(model, "CG")` for a
  CpG-null background). Pattern length is capped at `model$k + 1`.

#### Bug fixes

- Fixed
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md)
  silently falling back to uniform-random sampling for most positions
  inside any interval whose start was not aligned to `model$iterator`
  ([\#94](https://github.com/tanaylab/misha/issues/94)). Output k-mer
  statistics on unaligned intervals were wrong; composition was
  partially uniform.

## misha 5.6.15

- Fixed
  [`gsynth.train()`](https://tanaylab.github.io/misha/reference/gsynth.train.md),
  [`gsynth.sample()`](https://tanaylab.github.io/misha/reference/gsynth.sample.md),
  and `gsynth.random_seqs()` silently reading sequences from the wrong
  chromosome when `intervals` omitted one or more earlier chromosomes in
  the chromkey - the C++ side opened the wrong sequence (shifted by the
  number of earlier missing chromosomes), producing invalid models and
  corrupted sampled genomes without any error. Calls that passed
  `intervals = gintervals.all()` (or left it at the default) were not
  affected. Users who ran these functions on custom interval subsets
  should re-run them with this version.

## misha 5.6.14

- Fixed indexed tracks re-mmapping the entire `track.dat` for every
  chromosome during iterator init and chromosome transitions. Made
  indexed tracks unusable on genomes with many contigs
  (e.g. Pan_troglodytes with 4344 contigs).

## misha 5.6.13

- Fixed `pwm.max.pos` returning wrong strand sign. The direction
  (positive/negative) of the returned position was determined by the
  last scanned position in the interval rather than the position with
  the best score. Bug existed since `pwm.max.pos` was introduced
  (v4.3.0).

## misha 5.6.12

- Fixed child processes surviving `rexit()` due to R’s SIGTERM handler.
  All multitasked operations (`gmultitasking = TRUE`) were affected.
  Track-creating functions (`gtrack.create`, `gtrack.smooth`,
  `gtrack.create_pwm_energy`) could corrupt data on indexed databases
  because children ran `gtrack.convert_to_indexed` concurrently.
  Non-indexed track data and query functions (`gextract`, `gscreen`,
  `gdist`, `gquantiles`, …) were unaffected (data was written to shared
  memory before the failed exit).

## misha 5.6.11

- Added
  [`ggenome.implant()`](https://tanaylab.github.io/misha/reference/ggenome.implant.md)
  for replacing intervals in a reference genome with donor sequences and
  writing a new FASTA. Supports literal donor sequences or extraction
  from a misha database, with optional trackdb creation.
- Added
  [`ggenome.transplant()`](https://tanaylab.github.io/misha/reference/ggenome.transplant.md)
  as sugar for cross-genome sequence swaps - extracts from a source
  genome and implants into a target genome in a single call.

## misha 5.6.10

- Fixed `direction="below"` with `bidirect=TRUE` taking min across
  strands instead of max. A genomic substitution changes both strands,
  so disrupting a motif requires both strands to fall below the
  threshold.
- **Breaking**: removed the hidden default that set
  `score.min = score.thresh` when `direction = "below"`. `score.min` now
  defaults to NULL (no filter) for both directions. Set `score.min`
  explicitly to filter windows.
- Improved edit distance documentation: dedicated section with
  direction/strand semantics, parameter reference, and worked examples.

## misha 5.6.9

- Added `k` parameter to
  [`gsynth.train()`](https://tanaylab.github.io/misha/reference/gsynth.train.md)
  to configure the Markov order (1-8, default 5).
- 14-20x faster PWM scoring across all code paths (`gextract` with PWM
  vtracks, `gseq.pwm`, PWM edit distance). Replaced switch-statement DNA
  base encoding with O(1) lookup tables in the inner scoring loop.
- Fixed a typo in `DnaPSSM::integrate_energy` (`case 'h'` for
  `case 'g'`) on the reverse-complement scoring path. The affected
  function is dead code (all user-facing callers use
  `integrate_energy_logspat`), so no user-visible results were affected.

## misha 5.6.8

- Added `direction` parameter (“above”/“below”) to PWM edit distance
  functions for computing minimum edits to bring score below a threshold
  (motif disruption).

## misha 5.6.7

- Added PWM edit distance virtual track functions: `pwm.edit_distance`,
  `pwm.edit_distance.pos`, `pwm.max.edit_distance`,
  `pwm.edit_distance.lse`, and `pwm.edit_distance.lse.pos`. Compute
  minimum edit distance (substitutions and indels) to reach a PWM score
  threshold, with per-window (max) and aggregate (LSE) scoring modes.
- Added
  [`gseq.pwm_edits()`](https://tanaylab.github.io/misha/reference/gseq.pwm_edits.md)
  for retrieving detailed per-edit information (positions and
  replacement bases) from PWM edit distance computation.
- Enabled sub-chromosome range splitting for `gscreen` and `gextract`,
  improving parallel efficiency on genomes with large chromosomes.
- Fixed `gscreen` returning split intervals at sub-chromosome parallel
  boundaries instead of merged contiguous intervals.
- Enabled sub-chromosome range splitting for `gsummary`, `gdist`, and
  `gcor` (Pearson), improving parallel efficiency with explicit
  iterators.
- Multiple performance improvements for `gscreen` and `gextract` with
  dense iterators.

## misha 5.6.6

CRAN release: 2026-03-19

- Fixed CRAN check NOTE about non-standard top-level files.
- Fixed CRAN check WARNING about `pipe.Rd` documenting `%>%` with a
  `\usage` section.

## misha 5.6.5

- Replaced non-API C entry point `Rf_findVar` with `R_getVar` for R
  4.6.0 compatibility.

## misha 5.6.4

- Fixed
  [`gintervals.load()`](https://tanaylab.github.io/misha/reference/gintervals.load.md)
  failing with “Intervals set does not exist” for intervals from
  databases loaded via
  [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md).

## misha 5.6.3

- Fixed
  [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md)
  performance: loading a large database as a dataset is now fast
  regardless of call order. Previously,
  `gsetroot(small_db); gdataset.load(large_db)` was extremely slow
  because the dataset scan used R’s `list.files(recursive=TRUE)`, which
  lists every file in the tree. Replaced with a fast path that reads
  `.db.cache` or falls back to C++ `fts`-based scanning. Also changed
  [`gdb.reload()`](https://tanaylab.github.io/misha/reference/gdb.reload.md)
  calls in
  [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md)/[`gdataset.unload()`](https://tanaylab.github.io/misha/reference/gdataset.unload.md)
  to use `rescan=FALSE`, so existing databases use their cache instead
  of being rescanned.

- Fixed collision detection for hierarchical tracks in
  [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md):
  the R-level scan returned `/`-separated names while the dataset map
  uses `.`-separated names, causing collision detection to silently fail
  for tracks in subdirectories.

## misha 5.6.2

- Added motif format import functions:
  [`gseq.read_meme()`](https://tanaylab.github.io/misha/reference/gseq.read_meme.md),
  [`gseq.read_jaspar()`](https://tanaylab.github.io/misha/reference/gseq.read_jaspar.md),
  and
  [`gseq.read_homer()`](https://tanaylab.github.io/misha/reference/gseq.read_homer.md)
  for reading MEME, JASPAR PFM, and HOMER motif formats. Returns named
  lists of position probability matrices directly usable with
  [`gseq.pwm()`](https://tanaylab.github.io/misha/reference/gseq.pwm.md).
  All parsers are native with no new dependencies.

- Added track export functions:
  [`gtrack.export_bedgraph()`](https://tanaylab.github.io/misha/reference/gtrack.export_bedgraph.md)
  and
  [`gtrack.export_bigwig()`](https://tanaylab.github.io/misha/reference/gtrack.export_bigwig.md)
  for exporting tracks and track expressions to standard bedGraph and
  BigWig formats. Supports gzip compression, virtual tracks, track
  expressions, and custom iterators.

## misha 5.6.1

- [`gsynth.save()`](https://tanaylab.github.io/misha/reference/gsynth.save.md)
  and
  [`gsynth.load()`](https://tanaylab.github.io/misha/reference/gsynth.load.md)
  now use the cross-platform `.gsm` format (YAML metadata + binary
  arrays) instead of R-specific RDS. Models saved with pymisha can now
  be loaded in R and vice versa. Legacy RDS files are still supported
  for backward compatibility.

- Added `compress` parameter to
  [`gsynth.save()`](https://tanaylab.github.io/misha/reference/gsynth.save.md)
  to optionally save as a ZIP archive.

- Added
  [`gsynth.convert()`](https://tanaylab.github.io/misha/reference/gsynth.convert.md)
  to convert legacy RDS model files to the new `.gsm` format.

## misha 5.6.0

- Added
  [`gintervals.attr.get()`](https://tanaylab.github.io/misha/reference/gintervals.attr.get.md),
  [`gintervals.attr.set()`](https://tanaylab.github.io/misha/reference/gintervals.attr.set.md),
  [`gintervals.attr.export()`](https://tanaylab.github.io/misha/reference/gintervals.attr.export.md),
  and
  [`gintervals.attr.import()`](https://tanaylab.github.io/misha/reference/gintervals.attr.import.md)
  for managing interval set attributes. Attributes are stored as
  `.iattr` binary files (null-separated key/value pairs) next to
  `.interv` files for small interval sets, or inside the directory for
  big interval sets.

- [`gintervals.rm()`](https://tanaylab.github.io/misha/reference/gintervals.rm.md)
  now cleans up companion `.iattr` attribute files when deleting
  interval sets.

## misha 5.5.2

- Replaced the naive variance formula (E\[X²\]-E\[X\]²) with Welford’s
  numerically stable online algorithm for standard deviation computation
  in all track types (GenomeTrackFixedBin, GenomeTrackSparse,
  GenomeTrackInMemory, GenomeTrackArrays). The naive formula is prone to
  catastrophic cancellation when values are large or have small variance
  relative to their mean.

- Improved sum accumulation precision by using double-precision
  intermediate accumulators in all non-sliding sum paths. The
  `m_last_sum` member remains float for API compatibility, but
  per-interval accumulation now happens in double, eliminating
  float-\>float rounding errors for large sums.

- Fixed potential out-of-bounds access in SAMPLE/SAMPLE_POS functions
  when the random number generator returns exactly 1.0. Added bounds
  clamping (ported from pymisha).

- Fixed umask leak in `GenomeTrack::write_type()` and
  `GenomeTrackFixedBin::init_write()` - the old umask is now saved and
  restored immediately after
  [`open()`](https://rdrr.io/r/base/connections.html), preventing
  permanent process-wide umask changes.

- Improved header validation in `GenomeTrackFixedBin::init_read()` to
  use integer modulo instead of floating-point division, with an
  additional underflow guard.

- Added reusable scratch buffers (`m_scratch_all_values`,
  `m_scratch_all_positions`) to GenomeTrackFixedBin, avoiding per-call
  heap allocation for SAMPLE/SAMPLE_POS operations (ported from
  pymisha).

## misha 5.5.1

- Fixed floating-point precision drift in sliding window sum for
  fixed-bin virtual tracks. The incremental add/subtract pattern
  accumulated rounding errors (~1e-7 per step) that compounded to
  noticeable differences at genome-wide scale. Now uses Kahan
  compensated summation for bit-accurate results. The bug was introduced
  in version 5.4.3 (commit 7337ff30, 2026-02-09) as part of the
  fixed-bin sum optimization.

## misha 5.5.0

- Added indexed format support for 2D tracks (rectangles and points).
  Per-chromosome-pair files can now be consolidated into a single
  `track.dat` + `track.idx`, matching the indexed format already
  available for 1D tracks.

- New function
  [`gtrack.2d.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gtrack.2d.convert_to_indexed.md)
  converts existing 2D tracks to indexed format with optional removal of
  old per-pair files.

- [`gtrack.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gtrack.convert_to_indexed.md)
  now dispatches to 2D conversion automatically when given a rectangles
  or points track.

- [`gdb.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gdb.convert_to_indexed.md)
  with `convert_tracks = TRUE` now includes 2D tracks in batch
  conversion.

- 2D tracks created via
  [`gtrack.2d.create()`](https://tanaylab.github.io/misha/reference/gtrack.2d.create.md),
  [`gtrack.2d.import()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import.md),
  and
  [`gtrack.2d.import_contacts()`](https://tanaylab.github.io/misha/reference/gtrack.2d.import_contacts.md)
  are automatically converted to indexed format when the database is in
  indexed mode.

## misha 5.4.8

- Fixed NaN comparison bug in `distance.center` virtual track with
  iterator modifiers - used `!=` instead of `std::isnan()`, causing the
  guard condition to always be true under IEEE 754 semantics.

- Fixed `distance` virtual track returning NaN instead of a valid
  distance when one side of the sorted interval array has no intervals
  on the current chromosome (NaN-unsafe `min` in sequential path).

- Fixed `gtrack.smooth` MEAN algorithm producing spurious NaN values
  during periodic recalculation when NaN values are present in the
  smoothing window. The recalculation checked `isnan` on the accumulator
  instead of the incoming value, permanently poisoning the sum.

- Fixed incorrect standard deviation/variance computation in virtual
  tracks with filter/mask - the parallel variance formula used the
  already-incremented weight instead of the pre-increment value.

- Fixed `min.pos`/`max.pos` virtual track aggregation comparing genomic
  positions instead of signal values when combining sub-intervals,
  returning the leftmost/rightmost sub-interval position instead of the
  position of the actual min/max value.

- Fixed missing `out_of_range` check in `distance.center` virtual track
  with iterator modifiers, causing undefined behavior when all source
  intervals lie upstream of the query coordinate.

- Fixed copy-paste error in quantile track computation where
  `highest_vals` buffer was resized using `kid_lowest_vals_buf_size`
  instead of `kid_highest_vals_buf_size`.

- Fixed `int32` truncation of `int64_t` genomic coordinates in
  `gintervals.normalize` - could silently produce wrong results for
  chromosomes longer than ~2.1 Gbp.

- Fixed p-value transformation (`pv` function) being skipped when
  virtual track has both a filter and a p-value function active.

- Fixed `lse_accumulate` double overload producing NaN when both inputs
  are `-infinity` (missing `isinf` guards that the float overload had).

- Fixed `GInterval::dist2coord` treating `coord == end` as inside the
  interval, inconsistent with the half-open `[start, end)` convention
  used throughout the codebase.

## misha 5.4.7

- Fixed `distance.center` virtual track function returning incorrect
  values when `gextract` is called with overlapping input intervals. The
  sequential scanner could miss containing source intervals when
  processing bins that go backward in position between overlapping
  regions.

- Fixed `neighbor.count` virtual track function undercounting neighbors
  when `gextract` is called with overlapping input intervals. Same root
  cause as the `distance`/`distance.edge` fix in 5.4.6.

## misha 5.4.6

- Fixed `distance` and `distance.edge` virtual track functions returning
  incorrect values when `gextract` is called with overlapping input
  intervals. The sequential scanner could miss closer source intervals
  when processing bins that go backward in position between overlapping
  regions.

## misha 5.4.5

CRAN release: 2026-02-20

- Fixed devel compiler warnings in `GenomeTrackBinnedTransform.cpp` by
  avoiding arithmetic between distinct anonymous enum types.

## misha 5.4.4

- Added
  [`gdb.export_fasta()`](https://tanaylab.github.io/misha/reference/gdb.export_fasta.md)
  to export all contigs from a database to a multi-FASTA file,
  defaulting to the current gdb with optional `groot` override.

## misha 5.4.3

- Multiple performance optimizations for `gscreen` and `gextract` with
  dense iterators.

## misha 5.4.2

- Added `lse` virtual track function that computes the log-sum-exp of
  the values in the iterator interval.

## misha 5.4.1

- Added “fast-path” for intervals operations on data.frames in order to
  avoid per-chromosome calls in multi-contig databases.

## misha 5.4.0

CRAN release: 2026-01-27

- **Dataset API**: New dataset-based workflow for combining multiple
  data sources
  - **Working database + loaded datasets model**: Use
    [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
    for your primary writable database, then
    [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md)
    to add read-only datasets
  - **Collision handling**: By default, loading a dataset with tracks
    that already exist will error. Use `force=TRUE` to override (working
    db always wins)
  - New dataset management functions:
    - [`gdataset.load()`](https://tanaylab.github.io/misha/reference/gdataset.load.md):
      Load a dataset into the namespace (tracks and intervals become
      available)
    - [`gdataset.unload()`](https://tanaylab.github.io/misha/reference/gdataset.unload.md):
      Remove a dataset from the namespace
    - [`gdataset.save()`](https://tanaylab.github.io/misha/reference/gdataset.save.md):
      Create a new dataset from selected tracks/intervals
    - [`gdataset.ls()`](https://tanaylab.github.io/misha/reference/gdataset.ls.md):
      List working database and all loaded datasets
    - [`gdataset.info()`](https://tanaylab.github.io/misha/reference/gdataset.info.md):
      Show metadata and contents of a dataset
  - New track/interval source query functions:
    - [`gtrack.dataset()`](https://tanaylab.github.io/misha/reference/gtrack.dataset.md):
      Get the source path for a track (working db or dataset)
    - [`gtrack.dbs()`](https://tanaylab.github.io/misha/reference/gtrack.dbs.md):
      Get all paths where a track exists (for debugging shadowed tracks)
    - [`gintervals.dataset()`](https://tanaylab.github.io/misha/reference/gintervals.dataset.md):
      Get the source path for an interval set
    - [`gintervals.dbs()`](https://tanaylab.github.io/misha/reference/gintervals.dbs.md):
      Get all paths where an interval set exists
  - New `db` parameter for filtering by source:
    - `gtrack.ls(db = "/path/to/dataset")`: List tracks from a specific
      source
    - `gintervals.ls(db = "/path/to/dataset")`: List intervals from a
      specific source
  - **Cross-database operations**: Track expressions work seamlessly
    with tracks from different sources
  - All datasets must have identical `chrom_sizes.txt` files (same
    genome assembly)
  - Virtual tracks remain global (shared across all loaded sources)
  - Backward compatible: single database usage with
    [`gsetroot()`](https://tanaylab.github.io/misha/reference/gdb.init.md)
    works unchanged
- New track management functions:
  - [`gtrack.mv()`](https://tanaylab.github.io/misha/reference/gtrack.mv.md):
    Rename or move a track within the same database
  - [`gtrack.copy()`](https://tanaylab.github.io/misha/reference/gtrack.copy.md):
    Copy a track (can copy between databases when multiple are loaded)
- Added `gcor` function that computes correlation between two tracks, or
  between multiple pairs of tracks.
- Fix: `gextract` and `gscreen` almost always did not enable
  multitasking mode due to incorrect gating.

## misha 5.3.4

- Added `dataframe` and `names` parameters to `gdist` function that
  return a data frame instead of an N-dimensional vector.
- Added `gsynth.train`, `gsynth.sample` and `gsynth.save` functions that
  train a Markov model from a genome sequence and sample a synthetic
  genome from the model
- Added `gseq.kmer.dist` function that counts the number of occurrences
  of k-mers in genomic intervals.
- Fixed a bug in `gtrack.liftover` that created overlapping intervals
  when lifting sparse tracks.

## misha 5.3.3

- Allow a vector of sizes in `gintervals.normalize`.
- **BREAKING**: `gintervals.normalize` now returns +1bp for intervals
  with odd sizes:
  - Old: expansion = size/2; \[center-expansion, center+expansion\]
    (loses 1bp for odd sizes)
  - New: new_start = center - (size/2); new_end = new_start + size
    (exact size always)
- Added `interval_relative` parameter to
  [`giterator.intervals()`](https://tanaylab.github.io/misha/reference/giterator.intervals.md)
  for interval-aligned bin iteration.

## misha 5.3.2

CRAN release: 2025-12-14

- Fixed GCC-ASAN / LTO compilation warnings.

## misha 5.3.1

CRAN release: 2025-12-10

- Fixed a CRAN check warning about long lines in documentation.

## misha 5.3.0

- **Multi-contig support**: Added support for genomes with many contigs
  (100+) through new indexed database format
  - New indexed format (default): Uses unified `genome.seq` +
    `genome.idx` files instead of per-chromosome files
  - Dramatically reduces file descriptor usage for genomes with many
    contigs
  - Provides 4-14% performance improvement for large-scale analyses
  - Removes the requirement for “chr” prefix in chromosome names.
  - **Backward compatible**: Legacy per-chromosome format fully
    supported
  - Automatic format detection - no user action required
  - New functions:
    [`gdb.info()`](https://tanaylab.github.io/misha/reference/gdb.info.md),
    [`gdb.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gdb.convert_to_indexed.md),
    [`gtrack.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gtrack.convert_to_indexed.md),
    [`gintervals.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gintervals.convert_to_indexed.md),
    [`gintervals.2d.convert_to_indexed()`](https://tanaylab.github.io/misha/reference/gintervals.2d.convert_to_indexed.md)
  - Set `options(gmulticontig.indexed_format = FALSE)` to create
    databases in legacy format for compatibility with older misha
    versions
  - See
    [`vignette("Database-Formats")`](https://tanaylab.github.io/misha/articles/Database-Formats.md)
    for more details.
- **Auto-configuration**: Package now automatically configures itself
  based on system resources
  - `gmax.processes` automatically set to 70% of available CPU cores
  - `gmax.data.size` coordinated with process limits to ensure total
    memory usage \<= 70% of RAM (capped at 10GB per process)
  - Formula: `gmax.data.size = min((RAM * 0.7) / gmax.processes, 10GB)`
    ensures safe memory usage across all parallel processes
  - Dynamic auto-disable threshold: small datasets automatically use
    single-threaded mode to avoid fork overhead
  - Threshold scales with system: `gmax.processes * 1000 records` (e.g.,
    2K on laptops, 89K on 128-core servers)
  - Manual override still supported via
    [`options()`](https://rdrr.io/r/base/options.html)
  - See “Auto-Configuration” section in
    [`vignette("Manual")`](https://tanaylab.github.io/misha/articles/Manual.md)
    for details
- Added in-memory value-based virtual tracks (`gvtrack.create` with
  `src` parameter). These tracks behave exactly like regular sparse
  tracks, but are stored in memory and can be used in track expressions.
- Added `sshift`, `eshift` and `filter` parameters to `gvtrack.create`.
- Added
  [`gintervals.path()`](https://tanaylab.github.io/misha/reference/gintervals.path.md)
  and
  [`gtrack.path()`](https://tanaylab.github.io/misha/reference/gtrack.path.md)
  functions that return the actual file system paths for interval sets
  and tracks.
- Added `masked.count` and `masked.frac` virtual track functions that
  count and fraction masked base pairs (lowercase letters) in the
  current iterator interval.
- Added `distance.edge` virtual track function that computes
  edge-to-edge distance from the iterator interval to the closest source
  interval, using the same calculation as `gintervals.neighbors`.

## misha 5.2.2

- Fix: `gtrack.liftover` did not fill chromosomes missing the chain with
  NA values. This caused errors when trying to access the tracks
  afterwards.

## misha 5.2.1

- Added `gintervals.as_chain` function that converts a data frame to a
  chain object.
- Added value column aggregation support to `gintervals.liftover` via
  `value_col` and `multi_target_agg` parameters.

## misha 5.2.0

- Added `src_overlap_policy` and `tgt_overlap_policy` parameters to
  `gintervals.liftover`, `gintervals.load_chain`, and `gtrack.liftover`
  functions.
- Added target aggregation in `gtrack.liftover` via `multi_target_agg`
  parameter.
- `gintervals.load_chain` now returns valid misha intervals instead of a
  chain object.
- Added score-based liftover functionality matching UCSC liftOver
  behavior:
  - `gintervals.load_chain` now includes `score` and `chain_id` columns
    for all loaded chains
  - New `min_score` parameter in `gintervals.load_chain`,
    `gintervals.liftover`, and `gtrack.liftover` filters out low-quality
    chains
  - New `tgt_overlap_policy = "auto_score"` (or `"auto"`) selects the
    best chain mapping based on alignment score (highest score -\>
    longest span -\> lowest chain_id)
  - New `include_metadata` parameter in `gintervals.liftover` optionally
    returns score and chain_id for each mapping **BREAKING**: “auto” is
    now an alias for “auto_score”. For the old behavior, use
    `tgt_overlap_policy = "auto_first"`.
- Added `canonic` parameter to `gintervals.liftover` (default `FALSE`)
  to merge adjacent target intervals resulting from the same source
  interval and chain.
- Added three clustering strategies for liftover target overlap
  policies:
  - `tgt_overlap_policy = "best_cluster_union"` (default, aliased as
    `"best_source_cluster"`): Uses source union coverage
  - `tgt_overlap_policy = "best_cluster_sum"`: Uses sum of target
    lengths
  - `tgt_overlap_policy = "best_cluster_max"`: Uses longest single
    member

## misha 5.1.4

- Added new virtual track functions:
  - `max.pos.abs`, `max.pos.relative`, `min.pos.abs`,
    `min.pos.relative`: Returns the position of the maximum/minimum
    value in the iterator interval
  - `exists`: Returns 1 if any value exists (or specific vals if
    provided), 0 otherwise
  - `size`: Returns the number of non-NaN values in the iterator
    interval
  - `sample`: Returns a uniformly sampled source value from the iterator
    interval
  - `sample.pos.abs` and `sample.pos.relative`: Returns the position of
    a uniformly sampled value
  - `first` and `last`: Returns the first/last value in the iterator
    interval
  - `first.pos.abs`, `first.pos.relative`, `last.pos.abs`,
    `last.pos.relative`: Returns the position of the first/last value

## misha 5.1.3

- Fixed a bug in `gintervals.neighbors` when using
  `mindist=0, maxdist=0`: the function would miss zero-distance
  (touching) intervals when using `mindist=0, maxdist=0`.
- Fixed error reporting in multitasking mode: when a child process ends
  unexpectedly, the error message is now correctly reported to the
  parent process.
- Fixed `pwm.count` with spatial sliding windows double-counting
  bidirectional hits (forward + reverse) at the same genomic position;
  the sliding path now matches the baseline per-position union
  semantics.

## misha 5.1.2

- **BREAKING**: `gintervals.load_chain` now returns a data frame with 8
  columns instead of 7. Columns are: `chrom`, `start`, `end`, `strand`,
  `chromsrc`, `startsrc`, `endsrc`, `strandsrc`.
- Added `src_overlap_policy` and `tgt_overlap_policy` parameters to
  `gintervals.load_chain`, `gtrack.liftover` and `gintervals.liftover`
  functions.
- Added `neighbor.count` virtual track.
- Added `gintervals.mark_overlaps` function that marks overlapping
  intervals with a group ID.

## misha 5.1.1

- Allow data frames as input in `pssm` parameter of `gvtrack.create` and
  `gseq.pwm` functions.
- Implemented parallelism in `gseq.pwm` and added `neutral_chars_policy`
  parameter.
- Implemented sliding window optimization for PWM scoring modes (`pwm`,
  `pwm.max` and `pwm.count`) for dense iterators when spatial weighting
  is disabled, providing significant performance improvements for
  consecutive genomic intervals.
- **BREAKING**: `pwm.count(bidirect=TRUE)` now counts **per-position
  union** of strands (via log-sum-exp), aligning with `pwm`/`pwm.max`.
  Each position contributes at most 1 to the count. To reproduce the old
  per-strand-sum behavior, add the two strand-specific counts:
  `pwm.count(bidirect=FALSE, strand=1) + pwm.count(bidirect=FALSE, strand=-1)`.

## misha 5.1.0

- Added `gseq.pwm` and `gseq.kmer` functions that compute pwm and kmer
  scores on sequences without the need for a genome database.
- Added `gseq.rev` and `gseq.comp` functions that reverse and complement
  DNA sequences without the need for a genome database.
- Added `gseq.revcomp` alias for `grevcomp` function.
- Added `gintervals.random` function that generates random genome
  intervals.
- Added `gintervals.covered_bp` and `gintervals.coverage_fraction`
  functions that calculate the number of base pairs and the fraction of
  base pairs covered by a set of intervals.

## misha 5.0.0

- Added `gvtrack.filters`: per vtrack genomic masks.

## misha 4.3.14

- Added spatial factors to pwm virtual tracks.
- Added `pwm.count` virtual track function that counts the number of
  occurrences of a PWM in the current iterator interval.

## misha 4.3.13

- Added directional neighbor finding functions:
  - [`gintervals.neighbors.upstream()`](https://tanaylab.github.io/misha/reference/directional-neighbors.md) -
    Find upstream neighbors relative to query strand
  - [`gintervals.neighbors.downstream()`](https://tanaylab.github.io/misha/reference/directional-neighbors.md) -
    Find downstream neighbors relative to query strand  
  - [`gintervals.neighbors.directional()`](https://tanaylab.github.io/misha/reference/directional-neighbors.md) -
    Find both upstream and downstream neighbors
- Added `use_intervals1_strand` parameter to
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md)
  to use query intervals’ strand for distance directionality.
- Added `warn.ignored.strand` parameter to
  [`gintervals.neighbors()`](https://tanaylab.github.io/misha/reference/gintervals.neighbors.md)
  to control warnings when query strand is ignored.
- Fixed a bug in `gintervals.neighbors`: a stack imbalance in the C++
  code in very rare cases of 2D intervals.
- Fixed errors in regression tests of `gintervals.neighbors` due to
  unbalanced `rprotect` calls.

## misha 4.3.12

CRAN release: 2025-08-31

- Added `gintervals.normalize` and `gintervals.annotate` functions.
- Fixed errors in `m1-asan` build.

## misha 4.3.11

CRAN release: 2025-08-25

- Removed C++14 requirement.

## misha 4.3.9

- Fixed a bug in `pwm` and `kmer` virtual track functions: iterator
  shifts were not applied.
- Internal: address CRAN rchk notes and improve memory protection.

## misha 4.3.8

- Added `colnames` parameter to `gintervals.mapply` function.
- Added `attrs` parameter to `gtrack.import` function.
- Added `created.user` default attribute in track creation functions.
- Support BED files in `gtrack.import` function.

## misha 4.3.7

- Added `gtrack.create_dense` function - creates a dense track from an
  intervals and values.
- Fixed compilation error in old versions of macOS (`clock_gettime` is
  missing).
- Fixed a bug in `gtrack.import_bigwig`: `intern` argument was not
  passed to `system` calls.

## misha 4.3.6

CRAN release: 2025-03-06

- Fixed memory alignment issues in clang-UBSAN.

## misha 4.3.5

- Bug fix in “coverage” virtual track function: incorrect results on
  some cases when query intervals where from different chromosomes.

## misha 4.3.4

- Added “kmer.count” and “kmer.frac” virtual track functions that
  calculate the number of k-mers and the fraction of k-mers in the
  current iterator interval.

## misha 4.3.3

- Added “coverage” virtual track function that calculates the fraction
  that iterator intervals are covered by given source intervals.

## misha 4.3.2

- Added requirement for C++14 standard.

## misha 4.3.1

- Fixed compilation issue on Ubuntu devel.

## misha 4.3.0

- Added PWM functions: “pwm”, “pwm.max” and “pwm.max.pos” are new
  virtual track functions.
- Added `grevcomp` function (reverse complement of a DNA sequence).

## misha 4.2.14

- Better error message in `gvtrack.create`.

## misha 4.2.13

- Added `gdb.create_genome` function.
- removed non-API calls to R: `R_curErrorBuf`, `SET_TYPEOF`

## misha 4.2.12

- Fixed *noRemap* additional issue by adding `Rf_` prefix in the c++
  code.
- Removed non-API calls to R in the C++ code.

## misha 4.2.10

- Fixed a bug in `gtrack.import` from bigwig.

## misha 4.2.9

CRAN release: 2024-01-15

- Fixed compilation issues in M1 Mac.

## misha 4.2.8

CRAN release: 2023-12-05

- Fixed “mat string is not a string literal” warnings.

## misha 4.2.7

- Fixed gcc-UBSAN memory misalignment issues.

## misha 4.2.6

CRAN release: 2023-09-14

- `ALLGENOME` is now only soft deprecated in order to support old misha
  scripts.
- Fixed compilation issues with gcc-UBSAN and LTO.

## misha 4.2.3

CRAN release: 2023-09-05

- Added `gtrack.create_dirs` function.
- Fixed a bug in `gcluster.run`.
- Updated documentation of `gintervals.neighbors`.

## misha 4.2.2

- First CRAN release
- **Breaking change**: Moved global variables into a separate
  environment called `.misha`. Variables such as `ALLGENOME` can now be
  accessed as `.misha$ALLGENOME`. This change is not backwards
  compatible, please update your code accordingly.
- **Breaking change**: Repair names of the resulting data frame of
  `gintervals.neighbors` (same as `gintervals.neighbors1` from
  `misha.ext`). This means that instead of having two columns of
  ‘chrom’, ‘start’ and ‘end’, the resulting data frame would have
  ‘chrom1’, ‘start1’ and ‘end1’.
- Use roxygen2 for documentation
- Fixed compilation errors on MAC.
- Fixed many compilation warnings.
- `gwget` now uses `curl` in order to work on systems that do not have
  `ftp` installed.
- User manual was converted to `markdown` format.
- Added a new `Genomes` vignette that demonstrates how to create a new
  genome database.
- fix: wrong bins assignment in BinFinder.h (this code was never
  accessible from the R API)

## misha 4.1.0

- Bug fix (bug first appears in 4.0.8): virtual tracks based on
  “global.percentile”, “global.percentile.min” or
  “global.percentile.max” might occasionally return unexpected results
  and/or cause crashes due to faulty memory management.

## misha 4.0.11

- Fixed compilation errors on OSX.

## misha 4.0.10

- “unprotect_ptr: pointer not found” error in virtual tracks based on
  intervals.

## misha 4.0.9

- Fixed a minor resource leak.
- Redirect all messages and progress to stderr instead of stdout.

## misha 4.0.8

- Fixed a resource leak that might result in “protection stack overflow”
  error.

## misha 4.0.6

- Crash fix in gdb.create / gintervals.import.genes.

## misha 4.0.5

- Increase the maximal number of tracks allowed in a track expression to
  10.000.

## misha 4.0.4

- Bug fix: “child process ended unexpectedly” errors, crashes and hang
  ups whilst multitasking when running out of memory

## misha 4.0.3

- Fixed installation issues on some platforms

## misha 4.0.2

- Switched from custom random seed control (options(grnd.seed=…)) to R
  standard (set.seed)

## misha 4.0.1

- Bug fix in gsample: results differ on Linux vs. OSX even when the same
  random seed is used on both platforms

## misha 4.0.0

- OSX support
- Bug fix in all functions using 2D intervals set iterator: in
  multitasking mode some of the chromosome pairs might be skipped. In
  non-multitasking mode the scope might be considered as empty. This
  behavior is random and recurrent calls might suddenly return correct
  results.
- Bug fix in multitasking: occasional hang ups when memory usage of the
  child processes exceeds the limit gmax.mem.usage
- Bug fix in multitasking: all functions creating new files and
  reporting progress might create corrupted files (gtrack.create, ….)
- Bug fix in all functions using intervals.set.out parameter: small
  intervals set instead of big one might be created and vice versa. Also
  an error message “result size exceeded the maximum allowed” might be
  mistakenly generated
- Bug fix in gintervals.load applied to 1D big intervals: “Error in if
  (progress && percentage \< 100 && progress.percentage != percentage)”
- Bug fix in all functions returning 1D or 2D intervals: in rare random
  cases NULL or invalid intervals set is returned
- Bug fix in gcompute_strands_autocorr: internal buffer overflow and
  possible memory corruption
- gdb.reload: run-time improvements

## misha 3.7.1

- Bug fix in gintervals.liftover and gtrack.liftover: some intervals
  might fail to be translated
- Bug fix in gintervals.liftover: “object ‘f’ not found” error if chain
  intervals are used in “chain” parameter

## misha 3.7.0

- Ubuntu support (multitasking mode still not thoroughly tested)
- Bug fix: no progress report in multitasking mode
- Bug fix in gdb.create: temporary directory is created under the
  current GROOT instead of the new one

## misha 3.6.0

- Bug fix: occasional defunc processes AND/OR hanging in multitasking
  mode

## misha 3.5.6

- Run-time optimizations

## misha 3.5.5

- Avoid call to gdb.reload() (slow on large DB) in various functions:
  that create or remove tracks or intervals sets
- Bug fix in gintervals.neighbors: with 2D intervals the number of the
  returned neighbors might be less than “maxneighbors” parameter
- Bug fix in gintervals.neighbors: with 2D intervals NULL might be
  returned instead of NA if na.if.notfound=T

## misha 3.5.4

- Improved control over total maximal memory consumption in multitasking
  mode via gmax.mem.usage option.

## misha 3.5.3

- Run time optimizations when using several virtual tracks based on the
  same array track, differing only by slice

## misha 3.5.2

- Allow usage of sparse / arrays tracks in place of intervals
- Allow usage of big intervals sets in gintervals.diff,
  gintervals.intersect, gintervals.mapply, gintervals.union
- Run time optimizations when 1D big intervals set is used for scope
- Run time optimizations in various gintervals.\* functions when big
  intervals sets are used
- Bug fix: functions might get stuck or crash when array track / sparse
  track / 1D big intervals set iterator is used along with 1D big
  intervals scope
- Bug fix: functions might get stuck or crash when 2D big intervals set
  iterator is used along with 2D big intervals scope
- Bug fix in gintervals.neighbors and gintervals.intersect: result might
  be poorly sorted when big interval sets are used
- Bug fix in gintervals.load: on an empty set or chrom returns NULL for
  small intervals sets and an empty data frame for a big intervals set
- Bug fix: “100%…” or “100%” is sometimes printed as the only progress
  report
- Bug fix: multiple progress report in some functions

## misha 3.5.1

- Bug fix in various gintervals.\* functions: invalid output (except for
  the first row) when 2D track is used for intervals
- Bug fix in gextract: incorrect intervalID returned when 2D track is
  used for intervals

## misha 3.5.0

- Allow usage of 2D track in place of intervals
- Add progress report to gintervals.load
- Bug fix when using 2D big intervals: in some cases some or all
  chromosomes of the big intervals set might be skipped when big
  intervals set is used as a scope
- Big intervals set: before load verify that the size of a single
  chromosome (or chromosome pair) does not exceed gmax.data.size
- Bug fix in gcluster.run: clean up of running processes might not be
  completed if Ctr+C is pressed multiple times
- Bug fix in gintervals.load: returns all 2D intervals instead of a
  subset if one of chrom1/chrom2 is NULL and another one is not NULL
- Bug fix in gintervals.load: invalid row names if chrom / chrom1 /
  chrom2 parameter is used for a small intervals set

## misha 3.4.3

- Support intervals represented by tibbles

## misha 3.4.2

- New function: gsample; returns N random samples from the specified
  track expression
- Improved random seed when options(grnd.seed=0): so far two calls
  occurring within a second used identical random generators

## misha 3.4.1

- Fixed compilation errors on some platforms
- Run time improvement in gintervals.intersect when big intervals sets
  are used
- Bug fix in gintervals.neighbors: returns NULL if 2D big intervals sets
  are used
- Bug fix: a few point tracks in a track expression might be used
  without specifying an iterator

## misha 3.4.0

- Dynamically limit memory use in multitasking mode
- Bug fix: race condition and potential crash in multitasking mode when
  one of the child processes exits shortly after it is launched

## misha 3.3.18

- Bug fix in gintervals.force_range: error when intervals are out of
  range

## misha 3.3.17

- Run-time optimizations in track expression evaluation
- Run-time optimizations in gintervals.neighbors

## misha 3.3.16

- Run-time optimizations when working with large data frames of
  intervals in: gintervals.chrom_sizes, gintervals.force_range,
  gintervals.save
- Run-time optimizations when working with large data frames of
  intervals and using intervals.set.out parameter in all the functions
  that accept this parameter

## misha 3.3.15

- Run-time optimizations when working with big intervals sets in:
  gintervals.load, gintervals.diff, gintervals.force_range,
  gintervals.intersect, gintervals.mapply, gintervals.neighbors,
  gintervals.rbind, gintervals.update, gintervals.union
- Bug fix in gintervals.diff, gintervals.intersect,
  gintervals.neighbors, gintervals.rbind, gintervals.union: “object
  ‘intervals’ not found” error in some cases when big intervals sets are
  used
- Bug fix in gintervals.rbind: result does not preserve the original
  order if big intervals are used
- New undocumented function: .grbind

## misha 3.3.14

- gintervals.neighbors: run-time optimizations (the answer is entirely
  generated in C++)

## misha 3.3.13

- gintervals.neighbors: sort the output by original ids of intervals1,
  then \|distance\| (Manhattan distance for 2D), then ids of intervals2

## misha 3.3.12

- New version of gintervals.neighbors replaces both the old
  gintervals.neighbors and gintervals.annotate. By default
  gintervals.neighbors returns the closest neighbor
- gintervals.neighbors: support 2D intervals
- New parameters in gintervals.neighbors: maxneighbors, mindist1,
  maxdist1, mindist2, maxdist2, na.if.notfound
- gintervals.neighbors: columns renamed in the output
- Bug fix in gintervals.neighbors: in certain 1D cases some neighbors
  are not stated
- Check interrupts (Ctr+C) in gintervals.neighbors
- gintervals.annotate is removed

## misha 3.3.11

- gintervals.annotate: change the output format (instead of annotation
  id fully attach annotation interval)
- gintevals.annotate: support 2D intervals
- Bug fix: some jobs might return NA when run with gcluster.run

## misha 3.3.10

- gtrack.2d.import_contacts: support contacts files in interval-value
  format
- gtrack.2d.import_contacts: reduce the number of simultaneously opened
  files
- gtrack.2d.import: print out coordinates of duplicated object

## misha 3.3.9

- New function: gintervals.2d.import
- New option: gbig.intervals.size - controls the threshold when big
  intervals sets are created. Default value: 1000000
- Bug fix in gintervals.2d.import_contacts: utterly huge tracks might
  have missing areas of contacts
- Reduced the default value of gmax.processes option from 64 to 16
- Bug fix: incorrect progress report in gtrack.2d.import_contacts

## misha 3.3.8

- New function: gintervals.rbind. Runs rbind on intervals sets including
  big intervals sets on disk
- New “intervals.set.out” parameter added to: gtrack.array.extract,
  gwilcox
- Support big intervals sets in: gseq.extract, gtrack.array.extract,
  gtrack.modify
- Bug fix: gtrack.2d.import_contacts does not recognize chromosomes that
  have “chr” prefix

## misha 3.3.7

- Bug fix for all functions using 2D iterators: in some cases full
  chromosome pairs can be skipped. Bug first appeared in 3.3.0

## misha 3.3.6

- Bug fix in gdb.create: “Error in
  .gintervals.check_new_set(intervals.set.out)…”

## misha 3.3.5

- Added ‘opt.flags’ parameter to gcluster.run. Use this parameter to add
  restrictions to the machines that run submitted jobs: minimal RAM
  requirement, explicit hostnames list, etc. See man for qsub, “-l”
  flag.
- Support big intervals sets in the following functions: gpartition
- New “intervals.set.out” parameter added to: gpartition, gsegment
- Bug fix: invalid error recovery in glookup - traces from
  intervals.set.out might be left

## misha 3.3.4

- Interface change: gintervals.neighbors returns a data frame containing
  full intervals instead of their ids
- gintervals.neighbors: colnames parameter removed
- Support SAM files in gtrack.import_mappedseq
- Support big intervals sets in the following functions:
  gintervals.neighbors, glookup
- New “intervals.set.out” parameter added to: gintervals.neighbors,
  glookup
- Removed gintervals.merge function
- Runtime optimizations when big intervals sets are used in the
  following functions: gintervals.annotate, gintervals.diff,
  gintervals.force_range, gintervals.intersect, gintervals.mapply,
  gintervals.save, gintervals.union

## misha 3.3.3

- Bug fix in gquantiles, multitasking version (which is used by
  default): invalid quantiles might be returned if the number of
  iterator intervals exceeds gmax.data.size / number_of_child_processes.
  number_of_child_processes equals at most to the number of different
  chromosomes (or chromosome pairs for 2D) used in in “intervals”
  parameter
- Support big intervals sets in the following functions:
  gintervals.mapply
- New “intervals.set.out” parameter added to: gintervals.mapply

## misha 3.3.2

- Support big intervals sets in the following functions:
  gintervals.annotate, gintervals.diff, gintervals.intersect,
  gintervals.union, gsegment, gwilcox
- New “intervals.set.out” parameter added to: gintervals.annotate,
  gintervals.diff, gintervals.intersect, gintervals.union
- Added progress report to: gintervals.save, gintervals.force_range

## misha 3.3.1

- Support big intervals sets in the following functions: gcis_decay
  (only *intervals* parameter), gintervals.2d.band_intersect
- New “intervals.set.out” parameter added to:
  gintervals.2d.band_intersect
- Bug fix in gintervals.force_range: “Error in if (size \>
  max.data.size) { : argument is of length zero”

## misha 3.3.0

- New concept: big intervals sets
- Big intervals sets can be used for *iterator* parameter in all
  functions
- Big intervals sets can be used in *intervals* parameter in the
  following functions: gdist, gextract, gquantiles, gscreen, gsummary,
  gbins.quantiles, gbins.summary, gintervals.quantiles,
  gintervals.summary, giterator.intervals
- Interface change: gintervals.quantiles, gintervals.summary now return
  also the source intervals
- New functions: gintervals.is.bigset, gintervals.chrom_sizes,
  gintervals.update
- New “chrom”, “chrom1”, “chrom2”, parameters for gintervals.load
- New “intervals.set.out” parameter added to: gextract, gscreen,
  gintervals.force_range, gintervals.quantiles, gintervals.summary,
  giterator.intervals
- Restrict gintervals.quantiles and gintervals.mapply to work with only
  1D and Fixed Rectangle iterators
- Changed the position of “file” parameter in gextract
- Bug fix: gscreen on vtrack with global.percentile.max returns
  different number of intervals in each run
- Bug fix: in 2D iterators progress report can sometimes go backwards
- Bug fix: empty intervals set is ignored if used as an iterator
- Bug fix: crash if an empty intervals set is used for scope
- Bug fix: memory leak in giterator.cartesian_grid

## misha 3.2.8

- Bug fix in gintervals.save: “variable shadows the name of the
  intervals set” error can be generated even if auto-completion is
  turned off
- Bug fix in all functions that create a new track: “variable shadows
  the name of the new track” error can be generated even if
  auto-completion is turned off
- Bug fix in gdb.create, gtrack.var.set and while creating P-values
  table: insufficient permissions might be given to created directories

## misha 3.2.7

- Bug fix: no proper clean up if error is generated while P-values table
  is loaded

## misha 3.2.6

- New function: gcis_decay

## misha 3.2.5

- New format for tracks created by gtrack.2d.import. This format uses on
  average 30% less space. Old format can still be used
- Old computed tracks now require conversion
- Bug fix: crash reading computed tracks

## misha 3.2.4

- Changed format of 2D tracks (rectangles and computed). Use
  gtrack.convert to convert the old tracks
- Added undocumented function: .gdb.convert_tracks
- Support track files larger than 2 Gb on 32-bit platforms
- gtrack.2d.import_contacts: support creation of huge 2D tracks
  (practically unlimited size) whilst constant memory usage
- gtrack.2d.import_contacts: allow arbitrary order of contacts within
  contacts file or between several contacts files
- gtrack.2d.import_contacts: improved progress report
- Ensure binary consistency of 2D track files. Previously the files
  representing two identical 2D tracks could differ on binary level

## misha 3.2.3

- gtrack.2d.import_contacts: sum up duplicated contacts if
  ‘allow.duplicates’ is TRUE
- gtrack.2d.import_contacts: allow contacts to be passed in multiple
  files

## misha 3.2.2

- Virtual tracks are not created anymore as variables in R environment
  (dummy variables are created in autocompletion mode). Virtual tracks
  are stored inside GVTRACKS variable.
- Virtual tracks are not reset anymore on gsetroot or gdir.cd
- New function: gvtrack.info
- Removed functions: gvtrack.all.load, gvtrack.all.rm, gvtrack.all.save,
  gvtrack.import
- Bug fix: GERROR_EXPR variable reported but not set by functions
  supporting multitasking

## misha 3.2.1

- Bug fix in gcluster.run: on some systems a warning is generated “bash:
  module: line 1: syntax error: unexpected end of file: error importing
  function definition for \`module’”

## misha 3.2.0

- Track variables are referenced by two parameters: track, varname
  instead of “track.varname”
- Renamed and adopted for new track variable convention:  
  gvar.load =\> gtrack.var.get  
  gvar.save =\> gtrack.var.set  
  gvar.ls =\> gtrack.var.ls  
  gvar.rm =\> gtrack.var.rm
- Remove gvar.exists function
- New concept: track attributes. Use .gdb.convert_attrs() to convert old
  trackdb to the new format.
- New functions: gtrack.attr.get, gtrack.attr.set, gtrack.attr.export,
  gtrack.attr.import, gdb.get_readonly_attrs, gdb.set_readonly_attrs
- created.by and created.date are no longer track variables but rather
  read-only track attributes
- gtrack.ls: allow filtering by track attributes
- New obligatory “description” parameter in gtrack.2d.create,
  gtrack.2d.import_contacts, gtrack.array.import, gtrack.convert,
  gtrack.create, gtrack.create_pwm_energy, gtrack.create_sparse,
  gtrack.import, gtrack.import_mappedseq, gtrack.import_set,
  gtrack.liftover, gtrack.lookup, gtrack.smooth
- New function: gset_input_mode. This function replaces gparam.type
  option and controls auto-completion of track / intervals names
- By default interactive mode is switched off (equivalent to
  gparam.type=“string” in older version). Auto-completion is switched
  off as well.
- Check parameters correctness in giterator.cartesian_grid and not only
  when the iterator is actually used
- Bug fix in gcluster.run: distributed command resets GROOT and various
  package options
- Bug fix: in non-interactive input mode (“string” var mode)
  gvtrack.array.slice fails
- Bug fix: gsetroot, gdb.reload, gdb.cd leave traces in the environment
  if they stop on error
- Bug fix: gtrack.modify incorrectly sets created.by attribute
- Bug fix: invalid usage printed in gvtrack.all.load

## misha 3.1.11

- Changed the policy for multitasking job distribution

## misha 3.1.10

- Multitasking for glookup, gtrack.smooth, gintervals.quantiles
- Bug fix: memory corruption in gintervals.mapply when
  intervals==ALGENOME and multitasking is turned off

## misha 3.1.9

- Multitasking for gintervals.mapply
- Bug fix: invalid format of data frame returned by gintervals.mapply
  when intervals==ALGENOME
- Bug fix: error while preparing a track for percentiles queries

## misha 3.1.8

- Multitasking for gtrack.create

## misha 3.1.7

- Multitasking for gtrack.create_pwm_energy

## misha 3.1.6

- Multitasking for gquantiles

## misha 3.1.5

- Bug fix: some genomic intervals might be missing in
  gintervals.load_chain
- Bug fix: gintervals.liftover might incorrectly convert some genomic
  intervals to NULL
- Bug fix: gtrack.liftover might incorrectly set NA for some converted
  genomic intervals

## misha 3.1.4

- Bug fix: unreleased shared memory or/and named semaphore if R/misha
  crashes or is terminated with a signal
- Bug fix: in some cases 3 seconds delay in multitasked functions
- Bug fix: in some cases unresponsiveness on Ctrl+C in multitasked
  functions
- Bug fix: with non-default options gquantile could return incorrect
  value for extreme percentiles (close to 0 or to 1)

## misha 3.1.3

- Bug fix: deadlock in all multitasked functions (gsummary, gextract,
  gdist)

## misha 3.1.2

- Multitasking for gscreen, gsummary
- New R option for the package: gmax.processes, default: 64
- Bug fix: “child process ended unexpectedly” error in multitasked
  functions when evaluation of track expression fails
- Bug fix: Ctrl+C might stop working in R after evaluation of track
  expression fails

## misha 3.1.1

- Multitasking for gextract
- Bug fix: virtual tracks do not work in gdist
- Bug fix: potential crash and process table bloating in gdist
- Bug fix: potential freezing (deadlock) in gdist
- Bug fix: error “2D iterator is used along with 1D intervals” in gdist
  with 2D iterator and intervals==ALLGENOME

## misha 3.1.0

- Multitasking for gdist

## misha 3.0.4

- Bug fix: in gintervals.2d “Error in is.null(strands) : ‘strands’ is
  missing”

## misha 3.0.3

- Add strand parameter to gintervals

## misha 3.0.2

- New function: gtrack.import
- Allow tab-delimited files in gtrack.import_set
- gintervals.import_genes / gdb.init: add kgID column to annotations
- gintervals.import_genes / gdb.init: eliminate identical values in
  overlapping intervals’ annotation
- Bug fix: in tab-delimited files if end coordinate equals the chrom
  size an error is reported

## misha 3.0.1

- Bug fix: gintervals.import_genes / gdb.create switches between utr3
  and utr5

## misha 3.00

- New track type: array
- New functions: gtrack.array.import, gtrack.array.get_colnames,
  gtrack.array.set_colnames, gtrack.array.extract, gvtrack.array.slice
- Renamed:  
  gintervals.band.intersect =\> gintervals.2d.band_intersect  
  giterator.cartesian.grid =\> giterator.cartesian_grid  
  gsetroot.examples =\> gdb.init_examples  
  gtrack.create_2d =\> gtrack.2d.create  
  gtrack.import.2d_contacts =\> gtrack.2d.import_contacts  
  gtrack.import.mappedseq =\> gtrack.import_mappedseq  
  gtrack.import.wigs =\> gtrack.import_set
- gsetroot has a new alias: gdb.init
- gtrack.import_set: create a sparse track if binsize==0
- gextract: allow saving result in a tab-delimited file
- gintervals.force_range: eliminate intervals with non-existent
  chromosome
- gquantile / gintervals.quantile, quantile / global.percentile /
  global.percentile.min / global.percentile.max functions of a virtual
  track: use weighted average of nearest samples instead of picking up
  the closest sample
- Bug fix: sometimes using invalid value of quantile.edge.data.size
  option. Result: sub-optimal precision at the edges for quantile
  calculation OR memory bloating for quantile calculations on large sets
  of data.
- Bug fix: sometimes using invalid value for gtrack.chunk.size option.
  Result: sub-optimal performance for newly created 2D tracks + memory
  bloating while reading 2D tracks.
- Bug fix: sometimes using invalid value for gtrack.num.chunks option.
  Result: slow performance while reading 2D tracks OR memory bloating.
- Bug fix: gsetroot / gdb.reload / gdir.cd corrupts the database state
  if one of the names shadows a variable in R environment.

## misha 2.75

- giterator.cartesian.grid: replace ‘expansion’ parameter with
  ‘expansion1’ and ‘expansion2’ parameters for each axis
- giterator.cartesian.grid: changed the order of the parameters
- Bug fix: cartesian grid iterator incorrectly restricted the expansion
  between two neighbouring centers C1, C2 to be (C2-C1)/2

## misha 2.74

- New function: gdb.create
- gdbreload renamed to gdb.reload
- Added support of ftp and zipped files in gintervals.import_genes
- Documentation updates

## misha 2.73

- New function: gintervals.import_genes
- Documentation updates

## misha 2.72

- Added User Manual in PDF, Reference Manual in PDF and HTML.
- Updated functions documentation.

## misha 2.71

- Added documentation for each function from R
- Do not require libR.so for installation
- Added “maxread” parameter to gcompute_strands_autocorr()
- Do not unify overlapping intervals in gintervals
- gintervals.apply is replaced with gintervals.mappy. The function
  interface changes.
- Renamed: gvar.get() to gvar.load() and gvar.set() to gvar.save()
- Bug fix: gcluster.run() did not load the package
- Bug fix: gcluster.run() corrupted the return value
- Bug fix: track expression iterator might miss an interval if intervals
  are not canonic and the iterator type is intervals/sparse

## misha 2.70

- “misha” becomes an R package
- gversion() removed

## misha 2.60

- Bug fix: gdir.cd crashes

## misha 2.59

- Support 2D tracks (Rectangles type) in gtrack.liftover
- Support 2D intervals in gintervals.liftover
- Bug fix: gtrack.liftover does not remove temporary files

## misha 2.58

- Added gintervals.liftover function
- Bug fix: error while trying to access a 2D track.

## misha 2.57

- Added gtrack.liftover and gintervals.load_chain functions

## misha 2.56

- Cleaned up stdout field in the result of gcluster.run

## misha 2.55

- Bug fix: scope might be incorrectly applied while using cartesian
  iterator
- Bug fix: gtrack.import.2d_contacts crashes when fend is out of range

## misha 2.54

- New functions: gbins.quantiles and gbins.summary
- giterator.cartesian.grid: do not implicitly add zero expansion
- Add R parameter in gcluster.run
- Add support of bedGraph extension in gtrack.import.wigs
- Bug fix: overlapping 2D intervals are not reported correctly

## misha 2.53

- New function: gcluster.run

## misha 2.52

- Faster gsetroot using cached list of tracks and intervals.
- New rescan parameter for gsetroot and gdbreload.

## misha 2.51

- Added 2D intervals support in gintervals.apply.
- Bug fix: gtrack.import.mappedseq crash.

## misha 2.50

- Added band parameter to gdist, gextract, glookup, gpartition,
  gquantiles, gscreen, gsummary, gtrack.create, gtrack.lookup,
  gintervals.quantiles, gintervals.summary, giterator.intervals.
- New function: gintervals.band.intersect
- Removed min.band, max.band parameters from giterator.cartesian.grid

## misha 2.43

- Run-time optimizations for 2D queries

## misha 2.42

- Bug fix: crash if “preparing track for percentiles queries” is
  interrupted with CTRL-C

## misha 2.41

- New function: gdbreload
- gtrack.import.wigs: create tmp directory in GROOT/downloads rather
  than in /tmp
- gwget: by default use path == GROOT/downloads
- Bug fix in gtrack.import.wigs: do not proceed to import if one of the
  previous steps (ftp/unzip/convert to wig) failed or interrupted

## misha 2.40

- Support BigWig / BedGraph formats in gtrack.import.wigs
- Bug fixes in gtrack.import.wigs

## misha 2.39

- New functions: gwget, gtrack.import.wigs
- Allow to use unsorted intervals for gtrack.modify,
  gtrack.create_sparse
- Allow to use unsorted and overlapping intervals for
  gintervals.intersect, gintervals.union and gintervals.diff

## misha 2.38

- Run-time optimizations for 2D cartesian grid iterator
- Bug fix: progress report goes reports 100% before the actual
  completion of command

## misha 2.37

- Bug fix: 2D cartesian grid iterator skips some of the iterator
  intervals

## misha 2.36

- Bug fix: gtrack.convert does not correctly convert old (version 1)
  computed tracks

## misha 2.35

- Fix memory leaks when command exists on error or is interrupted by
  CTRL-C

## misha 2.34

- Added “sum” virtual track function
- Added “quantile” virtual track function
- Renamed “percentile*” virtual track functions to ”global.percentile*”
- Bug fix: when iterator interval does not intersect any intervals of
  sparse track “stddev” virtual track function returns last value
  instead of NaN

## misha 2.33

- Added “stddev” virtual track function

## misha 2.32

- Bug fix: memory corruption when the track expression contains more
  than one virtual track of “distance” or “distance.center” type.
- Bug fix: incorrect statistics in gsummary / gintervals.summary when
  the summary is done on 1 sample.

## misha 2.31

- Changed the format of computed 2D tracks
- Bug fixes in gtrack.convert
- Bug fixes in GenomeTrack::get_type
- New function: .gtrack.create_test_computer2d
- gintervals.2d.force_range removed (gintervals.force_range now works
  for both 1D and 2D intervals)

## misha 2.30

- Changed the format of 2D tracks, now using StatQuadTreeCached class
- Added gtrack.convert function
- gwrite.table, gread.table were removed

## misha 2.26

- Iterative algorithm in gtrack.smooth is reset once in a while to
  prevent loss of precision in floating point calculations
- Bug fix: giterator.cartesian.grid does not work correctly if
  min/max.band are NULL.

## misha 2.25

- Added gintervals.force_range and gintervals.2d.force_range

## misha 2.24

- Change the default of min/max.band in cartesian iterator to NULL
- Change the default of intervals2 in cartesian iterator to NULL
- Add min/max.band.idx to cartesian iterator

## misha 2.23

- Changed virtual track function “dist” to distance

## misha 2.22

- Added gtraceback

## misha 2.21

- Added 2D computed tracks

## misha 2.20

- Changed the format of 2D tracks
- Added “sum” and “area” functions to virtual tracks
- Bug fix: Error message “Cannot implicitly determine iterator policy”
  when used with two or more virtual tracks pointing to the same
  physical track

## misha 2.18

- Bug fix: gtrackimport_mappedseq, gcompute_strands_autocorr might skip
  the last portion of the input file
- Bug fix: gtrackimport_mappedseq, gcompute_strands_autocorr might skip
  the first row of the input file

## misha 2.17

- Added fixed rectangle iterator
- Added support of 2D in gpartition
- Added support of 2D in gtrack.lookup
- Added support of 2D in gintervals.canonic
- Added support of 2D in gintervals.intersect
- Added gvtrack.ls
- Check user interrupt in gseq.extract
- Removed: gtrack.cache
- Bug fix: incorrect error message in gwilcox when used with non
  fixed-bin iterator
- Bug fix: iterator=trackname produces an error
- Bug fix: gtrack.lookup produces an error
- Bug fix: gtrack.modify produces an error
- Bug fix: gvtrack.import incorrectly imports a track if called within a
  function
- Bug fix: gtrack.import.2d_contacts memory leak

## misha 2.16

- Add band control to cartesian grid iterator
- Bug fix: cartesian grid iterator might produce incorrect results while
  using scope

## misha 2.15

- Added new vtrack function: dist.center
- Bug fix: precision loss in gextract due to float / double conversion

## misha 2.14

- Bug fix: gintervals.\* might fail on overlapping intervals

## misha 2.13

- Run-time optimizations for gintervals and gintervals.2d
- Run-time optimizations when using GITERATOR.INTERVALS

## misha 2.12

- Added cartesian grid iterator

## misha 2.11

- Remove canonic / original property for 2D tracks

## misha 2.10

- Added virtual tracks

## misha 2.02

- Hide the chrom1/chrom2 swap in 2D intervals from the user

## misha 2.01

- Added support for 2D intervals in gtrack.create
- Added gtrack.info
- Removed gtrack.binsize
- Added gintervals.all
- Added gintervals.2d.all

## misha 2.00

- Added gintervals.2d
- Added gtrack.create_2d
- Added support for 2D intervals in gscreen, gextract, glookup,
  gsummary, gsummary.intervals, gquantiles, gintervals.quantiles, gdist,
  giterator.intervals
- Add unify_touching_intervals parameter to gintervals.canonic()

## misha 1.25

- Automatically build PV-table
- Remove gtrack.makepvals()

## misha 1.24

- Allow maximal precision of gquantiles / gintervals.quantiles near
  extreme probs (0 and 1)

## misha 1.23

- Allow gquantiles / gintervals.quantiles work on the whole genome (use
  random sampling)
- Allow using non-canonic intervals in gseq.extract()

## misha 1.22

- Added “.nearest” track function
- Bug fix: invalid error report when fixed-bin track size does not match
  chrom size

## misha 1.21

- Make .greloaddb faster (affect gsetroot, gdir.cd, …)
- Do not autocomplete tracks variables
- Add gvar.ls()
- Remove gvar.load()
- Added pattern matching for gtrack.ls(), gintervals.ls() and gvar.ls()
- Added gtrack.exists() and gintervals.exists()
- Print the track expression in various error messages

## misha 1.20

- Make .greloaddb faster (affect gsetroot, gdir.cd, …)
- Bug fix: in various functions: “Error, undefined gparam.type”

## misha 1.19

- Require all track directories to have an extension .track
- Forbid creation of tracks, intervals or directories inside track
  directories
- Forbid deletion of directories inside track directories
- Bug fix: gtrack.cache() sometimes creates tracks shorter by one sample
  than the chrom size

## misha 1.18

- Treat +/-Inf value in a track as NA
- Allow “dir” argument in gsetroot

## misha 1.17

- Add gtrack.import.mappedseq
- Add gcompute_strands_autocorr
- Support integer breaks in gdist()
- Suppress error report if force==TRUE and track/interv/dir do not exist
  in gtrack.rm / ginterv.rm / gdir.rm

## misha 1.16

- Maintain virtual working directory in gsetroot / gdir.cd. Do not
  change the shell working directory of the user.
- Add gdir.cwd

## misha 1.15

- Add gdir.create, gdir.rm, gdir.cd
- Remove gtrackset.*, gintervset.*

## misha 1.14

- Stop creating variables with tracksets/intervsets names for
  TAB-completion
- Before addition / removal of track/intervals variables check whether
  they already exist
- Bug: gtrack.cache overrides “created.by” and “created.date” variables

## misha 1.13

- Rename intervals files by adding them “.interv” extension

## misha 1.12

- Remove global/user attribute for tracksets/intervsets

## misha 1.11

- Add “iterator” parameter to the relevant functions
- Remove giterator.policy() function
- Remove gapply() function
- Bug in gtrack.create_pwm_energy(): Error in
  sprintf(“gtrack.create_pwm_energy(%s, %g, %s, %s, %g, track=%s)”, :
  invalid format ‘%g’; use format %s for character objects
- Add “breaks” attribute to gdist result

## misha 1.10

- Support sparse tracks and track expression iterators over intervals
- Added gversion()
- Check in giterator.intervals that the memory is not blown up
- Do not unify touching intervals in giterator.policy()
- error in gtrack.makepvals(): “Expression does not produce a numeric
  result”
- Allow GAPPLY.INTERVALS and GITERATOR.INTERVALS variables

## misha 1.02

- Stop supporting point intervals (start coordinate == end coordinate).
  Automatically convert old point intervals to (chrom, start, start+1).
- Bug fix: gtrack.modify() fails with “.created.by.intervs” error.

## misha 1.01

- Replace global variables with options: GMAX_DATA_SIZE =\>
  gmax.data.size, GBINSIZE =\> gstep, GBUFSIZE =\> gbuf.size
- Add an option “gparam.type” controlling the type of the arguments
  (“var” or “string”)
- gintervals.annotate produces incorrect results when annotation
  intervals contain overlapping intervals

## misha 1.00

- Fix an error when the expression is too long or something like that
  (Rami for details) Fixed by Amos 5/7/10 patched .Rprofile
- Fix gcreate crash
- If I have track names with a minus sign in them - they are built
  correctly - but I can’t do conditions on them. e.g. : rv \<- gscreen
  (GSE14097.ERG_AR_re_ChIP-7 \> 20 && TE.WT\_*Input \< 7). Resolve but
  blocking - signs in track names (and maybe other sensitive
  characters). Fixed: track names are not allowed to contain characters
  other than alphanumeric and* . The fix applies for gcreatetrack,
  gcachemultires, gsmooth.
- added support for writing multi resolution track binning
  (gcachemultires) - for use by tgbr.
- Misha: grmtrack does not remove the dataset directory when the last
  track is deleted
- Misha: add force delete command line option for grmtrack for track
  deletion without confirmation
- Misha: add grmdataset function to delete the whole dataset recursively
- Misha: eliminate use of the slow gsetroot() for track list refresh
  after track creation or removal The fix applies to grmtrack,
  gcreatetrack, gcachemultires, gsmooth.
- Rami: On failure to create a track - remove it. The fix applies for
  gcreatetrack, gcachemultires, gsmooth.
- Misha: allow a dot in the name of the track variable.
- should store the command that created a track in a track variable (For
  future reference), we should also save the date (in the future we may
  want to do something with dependencies). Each newly created track is
  assigned two track variables: created.by and created.date.
- Rami: Easier dump to text of info (current need to use sep=“ rownames
  = F, etc) Added gwrite.table() function.
- Summary statistics on tracks (a simplification of the distribution
  feature). We want to compute the total, average, stdev, min and max of
  a track, number of bins, number of NAN bins. All that without going
  through the distribution computation (maybe using R function that seat
  over the gdist function) New function added: gsummary.
- Change coordinate-\>bin function (should be int(coordinate/bin_size)
- Iterator protect/unprotect (eval_next_int, eval_next_bool etc)
- Misha: gsetroot() should undefine previous track variables
- Misha: mix of float and double in gdist() causes incorrect bin
  assignment for the values at the border.
- Misha: add smart progress report.
- Misha: end coordinate of the last segment of the chromosome was
  mistakenly extended by binsize.
- Misha: limit the range that intervals cover for gextract and
  gquantiles to prevent memory allocation failures.
- Misha: enhance gintervals() function to accept chroms as strings
  without “chr” prefix or as integers.
- eliminate gpath support.
- Allow various services (gscan, gdist) to be limited to a subset of the
  genome (defined by a give interval set). This will probably require
  changing the classes that iterate over chromosome such that all will
  use a common GenomeTrack interface.
- Misha: allow track expressions for gextract and gquantiles.
- Rami: Find out why you need to do ‘as.vector’ on output of gquantiles
  to get regular numbers. Misha: as designed. gquantiles returns a
  table, not a vector. The table is of NxM size where N is the number of
  intervals, and M is the number of quantiles.
- Return intervals as a dataframe from C code rather than a list that
  should be later converted to a dataframe. Misha: affects gscreen,
  gwilcox, gintervals.union, gsetroot. Improves run time for large sets
  of intervals.
- Misha: intervals returned by gwilcox should cover the whole area
  covered by the small window rather than just the center of the window.
- Why is the usage of: PeakIntervals_TE_AR_AR \<- gwilcox
  (TE.TE_AR_DHT\_\_AR, 100000, 1000, maxpval = 0.001) - giving me
  intervals with peak values of 0? Misha: added *what2find* option to
  gwilcox. This option controls whether peaks/lows or both should be
  searched by gwilcox.
- Implement operations on intervals. Union: generate a new interval set,
  which include an interval for each closure of the two given set.
  Intersection: returns an interval set with all the non empty
  intersections of intervals in the two sets. Difference: returns the
  intervals of set A such that intersection with interval from B are
  removed. Misha: added gintervals.union(), gintervals.intersect(),
  gintervals.diff() function
- Call R eval in bulks to boost run times. Misha: added “.bufsize=1”
  parameter to all functions that accept track expressions. Increase
  “bufsize” to boost the performance.
- Misha: allow command interruption by “ctrl-C” in various function such
  as gwilcox. (Check R event loop?)
- Misha: if “ctrl-C” is pressed whilst gcreate/gsmooth/gcachemult track
  directory is not removed.
- Add gintervals.annotate function
- Add auto-completion with TAB for annotations.
- Add gls.annots() function
- Add support for annotation function “annotation.dist” in the track
  expressions
- Misha: determine .bufsize parameter automatically based on the
  dimensions of the first evaluation + the interval size Misha: for now
  interval size is not checked
- Misha: fix error messages format Misha: fixed with an ugly hack
- Add gapply
- Allow TrackScanner to iterate over a few track expressions
- Bug: message “Error: GBINSIZE variable is undefined or not numeric” is
  printed when invalid trackname is used in track expression.
- Bug: invalid results whenever the same track is used in more than one
  track expression in gdist()
- Bug: incorrect pvals when the limits are falling on the maximum
- Bug: incorrect annot.dist when you also use intervals=something
- Bug: gscreen returns one bin less for each interval
- create all track dirs with group open permissions
- Provide quick gsetroot (for scripts - e.g. not set up of completion
  variables? focus on subset of dirs? lazy init of gsetroot?) Misha: the
  performance of the original gsetroot was optimized
- Take care of environment handling in various eval(parse()) constructs
- Allow string parameters for track_expr - if the parameter is a string,
  just avoid parse
- Reverse the convention of positive / negative distance between coord /
  interval and annotation
- Change DB directory structure: tracks/tracksets/tracknames,
  annots/annotsets/annotnames Misha: renamed functions: gls =\>
  gls.tracks, gcreatetrack =\> gcreate.track, grmtrack =\> grm.track,
  grmdataset =\> grm.trackset. Newly added functions: gls.annots,
  gls.annotsets, gls.tracksets, gcreate.annotset, grm.annotset.
- Add trackset / annotset manipulation functions + user / global flag
  support
- Bug: if ~ symbol is used in gsetroot, track files cannot be accessed
- Allow custom column names for gapply and gextract
- Regression tests
- make it easier to import intervals/annotations: add ginterval.import
  that will take non canonical intervals and will sort them and unify
  them to become disjoint. The function will return the canonical
  ginterval object plus a factor mapping ids in the original data frame
  to the new canonical gintervals. We can then use tapply to import
  meta-data.
- Merge annotations and intervals concepts. Misha: renamed functions:
  gls.annots =\> gls.intervs, gls.annotset =\> gls.intervsets,
  grm.annots =\> grm.intervs, grm.annotsets =\> grm.intervsets. Newly
  added functions: gintervals.load, gintervals.save.
- Effi: segmentation fault in gdist
- Buf fix: calling gprepare_pvals() twice on the same track fails
- need a simple way to merge data onto intervals, without reordering and
  invalidating the intervals (i.e. doing ginterval.import after merge is
  annoying. This may be solvable using standard r merge options, but we
  need to wrap it up nicely) Misha: Added gintervals.merge function
- More protective use of intervals: coerce fields as factors if needed
  and generally be aware of potential user changes to intervals.
- allow collection of pairs of interval within a maximal distance Misha:
  Added gintervals.neighbors function
- Bug fix: gcachemultires does not work
- Decide about the naming policy for the functions
- Restrict gdist to accept minval=2
- Add dist.XXX function
- check how many times gapply calls func1 in gapply(func1(x1), track,
  gintervals(1, 0, 100))
- gintervals.apply should reverse intervals of the minus strand
- bug: gintervals.neighbors(gintervals(1, 0, 2000, 1), gintervals(1,
  500, 1500, 1), 0, 0) produces an error
- added colnames parameter to gintervals.neighbors
- file descriptors are not closed properly in onexit() causing various
  *.create* functions to leave junk if interrupted
- chromo sequence and pwms to the trackdb directory: allow import of
  pwms to the library (using several sets of pwm, each defined by a
  file?)
- allow PWM energy computation (using the chromo sequence and a pwm)
- Create tracks from 4c sites and prof files
- BUG: The same interval.dist could not appear more than once in an
  expression - for example ,
  gdist(global.tss.dist+global.tss.dist,-1000,1000,100) produces “object
  ‘global.tss.dist’ not found”
- Provide the interval ID in the function provided to intervals.gapply
  Misha: GINTERVID variable is maintained while gapply
- add progress report for non-track expression functions Misha: added
  progress report to gintervals.annotate
- Allow to smooth NaN values in gtrack.smooth (add smooth_nans
  parameter)
- it might be useful to have a direct way get sets of intervals
  corresponding to division of the genome according to the values of
  some track. it would be best if gdist could return another extra value
  with intervals corresponding to each of the track combinations Misha:
  gpartition function was added
- Misha: avoid memory blow up when large vectors are returned by
  gquantile, etc.
- gseq.extract() should return reverse-complementary sequence for strand
  -1
- Bug fix: gpartition does not treat NaNs correctly
- Change gdist and gpartition to accept breaks rather than
  minval/maxval/numbins
- Bug: with equal bin size gdist crashes
- Bug: gquantiles crashes with error: unprotect_ptr: pointer not found
- Bug: gdist called from a function does not work Misha: deal with
  unevaluated (=promised) values
- In case of track expression result mismatch save the result of the
  last evaluation in GERROR_EXPR variable
- Bug: gtrack.make_pvals() does not work
- Bug: gsummary() max value is incorrect for negative values
- Added gvar.get() function
- Added gvar.exists() function
- gvar.rm() “warning: variable was not found” when variable exists but
  not loaded
- Added gtrack.binsize()
- Allow gintervals(chrom) which is equal to gintervals(chrom, 0, -1)
- Effi: if x contains a line of NA’s gintervals.import(x) causes
  segmentation fault
- Misha: optimize gextract to present chroms as factors rather than
  strings
- Misha: truncate long column names
- Added glookup() and gtrack.lookup() functions
- Renamed “origin” attribute of gintervals.import to “mapping”
- Allow regression tests to be invoked by the matching string
- Removed gvar.loadall() function
- Added gtrack.modify() function
- Misha: delete gvar.loadall() - as it might blow up the memory in large
  databases
- Misha: gvar.\* functions do not work when track variable X is loaded
  and passed unquoted
- Misha: read-only functions refuse to work with a track that does not
  have write permissions
- Allow overlaps all functions except gintervals.intersect,
  gintervals.diff, gintervals.union, dist.XXX
- Renamed gquantiles to gintervals.quantiles
- Renamed gintervals.import to gintervals.canonic
- Added gintervals.summary()
- Added gquantiles()
- Bug: gvar.load does not work when the variable is given unquoted
- Warning “is.na() applied to non-(list or vector) of type ‘NULL’” when
  gscreen(is.na(track)) is called
- Versioning and installation added
- Calling gintervals.canonic(i) when i is a dataframe without any rows
  causes R to crash Misha: other functions (gintervals.union, …) were
  fixed too
