# SATIVA with EPA-ng

This branch replaces SATIVA's placement engine with EPA-ng (Barbera et al. 2019) and leaves
everything else alone.

Measured against unmodified SATIVA v0.9.3 on ITS alignments, with the same reference tree in
both: 257 s to 15.4 s at 1600 sequences on 8 threads, 1536 s to 87 s at 5402 on 16. The gain
is parallelism over queries, which RAxML gets little of on a 242 column alignment. Agreement
at 800 sequences with the default 25 folds is 0.98 recall and 0.90 precision, against
0.92 / 0.90 when unmodified SATIVA merely changes its own substitution model. Of 33 mislabels
injected into three clades, unmodified SATIVA finds 28 and this version 33.

## What differs from upstream

Base: `amkozlov/sativa` v0.9.3 (commit `68284c2`), the authors' own python 3 version. The
whole difference is:

| File | Change |
|---|---|
| `sativa.py` | `run_leave_seq_out_test()` places with EPA-ng in K folds instead of RAxML `-f O`. `run_epa_once()` runs the final confirmation on EPA-ng instead of RAxML `-f v`. Both fall back to RAxML with `SATIVA_L1O_ENGINE=raxml`. `-stage` and `-taskdir` run the leave-one-out one step at a time (below). Temporary files go to the output directory when the install directory is read only. |
| `epac/epang_l1o.py` | New. `run_epang_l1o()` (pass 1) and `run_epang_final()` (pass 2), plus the mapping from EPA-ng edge numbers back to SATIVA's `B=` numbering, and the three staged steps `run_epang_l1o()` is built from. |
| `epac/classify_util.py` | `classify_seq()` and `assign_taxonomy_maxsum()` also return the likelihood weight each taxon received, which the `OriginalLabelExclusion` column below reports, and the taxa whose stem carries the whole placement, for `StemOnlyPlacement`. The classification itself is unchanged. |
| `epac/json_util.py` | The refjson records the sequences identical to one declared under another lineage (`identical_other_taxon`), for the `IdenticalSeqOtherTaxon` column below. |
| `epac/config.py` | `shutil.rmtree(..., ignore_errors=True)` when cleaning the temp directory, which otherwise races on a parallel filesystem. Carries `-stage`, `-taskdir`, `-merge-identical` and `-merge-min-seqs`. |
| `epac/taxonomy_util.py`, `epa_trainer.py` | Taxa sharing identical sequences are merged only with `-merge-identical`. `merge_ranks()` places a merged taxon under the common ancestor of its members instead of under the first one's lineage, and `NAME.merged_taxa.tsv` lists the merged taxa. See [Merged taxa](#merged-taxa). |

`epac/msa.py` is byte identical to upstream.
`epac/raxml_util.py` differs by one line, a regex marked raw so python 3.12 stops warning
about an invalid escape; the string itself is unchanged. `epac/taxonomy_util.py` has the same
one-line change besides `merge_ranks()`.
`epac/json_util.py` lets `set_binary_model()` accept a missing file, since the RAxML binary
model it reads is not produced when EPA-ng does the placement.

What matters is untouched: the decision rule, the branch labelling, the confidence
computation and the reference tree step are upstream's. The exceptions are the merge of taxa
sharing identical sequences, now off by default, and where a merged taxon sits in the
taxonomy, below.

### The OriginalLabelExclusion column

`*.mis` carries one more column after `PerRankConfidence`: the likelihood weight that fell
outside the declared taxon at the mislabelled rank, between 0 and 1.

`Confidence` scores the taxon SATIVA proposes instead. That is a different question from how
much the data argues against the label on the sequence, and the two come apart at the value
that matters most. A query whose weight sits entirely on a taxon's stem is credited
`parent_lhw_coeff` = 0.49 to the parent and the remaining 0.51 to the taxon itself, so it
reports 0.51 whether or not any weight at all falls inside the declared taxon. Verdicts pile up on that
number, and the confidence alone cannot separate them.

The column does separate them, so a caller can threshold on the evidence against the label
rather than on the confidence in its replacement. Nothing else changes: the same sequences
are flagged, with the same proposed taxonomy and the same confidences.

### More columns

New columns are appended at the end of `*.mis`, after `OriginalLabelExclusion` (and after
`HigherRankMisplacedConfidence` with `-ranktest`), so a parser reading the first columns by
position, or any column by its header name, keeps working.

| Column | Values | Meaning |
|---|---|---|
| `IdenticalSeqOtherTaxon` | 1, 0, NA | 1 when the reference holds a sequence identical to this one that is declared under another lineage. Identical means equal at every position of the alignment, case included, with `N` and `?` counted as gaps, so a shorter or partial copy is not identical. The whole lineage is compared, so a less resolved label (`G1;-` against `G1;S1`) is another lineage. NA for a refjson built before this was recorded. |
| `StemOnlyPlacement` | 1, 0 | 1 when every edge carrying placement weight is a stem of the proposed taxon at the mislabelled rank, the branch joining it to its parent taxon, so that none falls inside it. |

`IdenticalSeqOtherTaxon` compares the lineages as declared, before any merge, so it reads
the same with or without `-merge-identical`. It is the same detection the merge uses. It
marks the flags the merge could have absorbed, so a caller can report them apart; on
MislabelBench it is also set on most real errors, so filtering on it costs most of the recall
(see [Filtering on the new columns](#filtering-on-the-new-columns)).

`StemOnlyPlacement` marks the flags whose `Confidence` is the 0.51 above: with the whole
weight on the stem of the proposed taxon, that taxon is credited `1 - parent_lhw_coeff` of
it whatever the data. The column records the placement itself, so a caller need not match
on 0.51, which would break if the constant changed. A stem that crosses several ranks, as
when a genus holds a single species, is the stem of each of them. A placement on the stem of
a species inside the proposed genus is not marked: the genus, where the mislabel is, received
all of the weight.

With `-ranktest`, `HigherRankMisplacedConfidence` is NA for a sequence the final test
re-scored, where it used to be left out and shifted the columns after it. The value is only
computed during the leave-one-out and the final test starts from an empty list, so the column
is NA on every row of the final `.mis` whenever the final test succeeds. It keeps its values
only when the run falls back to the leave-one-out mislabels.

## Running the leave-one-out in steps

`-stage` splits the analysis into steps a workflow manager can schedule separately, each
with its own resources. `-stage all` is the default and calls the same functions in one
process, so there is no second code path.

```bash
# 1. reference tree from the taxonomy. RAxML-bound, and the step worth its own resources.
sativa.py -s aln.fasta -t taxonomy.tsv -x BOT -n run -o out -stage reference

# 2. one directory per fold
sativa.py -r out/run.refjson -n run -o out -stage loo-tasks

# 3. place every fold. Each fold directory holds ref.nwk, ref.fasta, query.fasta and model
#    and needs nothing outside itself; manifest.json carries the command to run in it.
sativa.py -stage loo-place -taskdir out/run.l1o_tasks -T 8

# 4. map the placements back onto the reference and finish the analysis
sativa.py -r out/run.refjson -n run -o out -stage loo-score -taskdir out/run.l1o_tasks
```

Steps 1 and 2 can still be done together: `-stage loo-tasks` without `-r` builds the
reference first, as before.

### Placing the folds in several jobs

Step 3 places every fold in the task directory. `-folds` narrows it to some of them, so
the placement can be spread over as many jobs as there are machines, each writing its own
folds into the shared task directory and leaving the rest alone.

```bash
# every tenth fold, starting at the third. Needs no knowledge of how many there are,
# which is what a workflow manager wants when it fans out.
sativa.py -stage loo-place -taskdir out/run.l1o_tasks -T 8 -folds 3/10

# or name them outright, to retry one that failed
sativa.py -stage loo-place -taskdir out/run.l1o_tasks -T 8 -folds 0-9,15
```

The result does not depend on the split: placing the folds in ten jobs and placing them in
one give the same `.mis`, byte for byte. Step 4 reads whatever jplace files it finds, so it
only needs every fold to have been placed by someone. A job exits non-zero if any fold it
was given failed, so a broken fold costs that job rather than the whole run.
When EPA-ng was killed by SIGKILL, which is how an out-of-memory kill looks, the exit
code is 137, so a workflow manager can retry the job with more memory. The same holds for
the reference step and for the default single-process run.

Fold size is set by `SATIVA_EPANG_FOLDS` (default 25), so a run of 250,000 sequences with
the default already places 10,000 of them per fold.

### A reference tree inferred elsewhere

`-reftree` takes the topology as given instead of running the constrained RAxML search, and
`-refmodel` the model that goes with it, as a RAxML-NG model string or file:

```bash
sativa.py -s aln.fasta -t taxonomy.tsv -x BOT -n run -o out -stage reference \
          -reftree raxml-ng.bestTree -refmodel raxml-ng.bestModel
```

Nothing about the refjson is tied to RAxML. The branch `B=` values are identifiers shared
between the tree and `branch_tax_map`, and that map, the node heights and the speciation
rate are all computed in python from the tree and the taxonomy. The branch numbering itself
comes from placing a dummy query and reading the numbered tree out of the jplace, which
RAxML and EPA-ng write in the same `{n}` convention — so with `-reftree` it is EPA-ng that
does it, and no RAxML runs at all. `binary_model` is then empty; only the RAxML fallback
ever reads it.

Feeding a reference's own tree back through `-reftree` reproduces its `.mis` byte for byte,
which is mode E of `tests/roundtrip.sh`.

`-stage reference` writes the model next to `NAME.refjson`: `NAME.model` when it is a file,
`NAME.modelstr` when `-refmodel` gave a model string. The two are kept apart because EPA-ng
does not take them interchangeably — RAxML-NG's `.bestModel` ends with a partition clause
that `-m` accepts from a file and rejects inline, and a `.bestModel` is a single short line,
so what a sidecar holds cannot be told from its contents. EPA-ng needs the model the tree was built under, and it otherwise lives in the temp
directory the run deletes, so a reference reused later with `-r` would silently fall back to
fitting GTR+G itself. Any run that builds a reference writes the sidecar, and any run given
`-r` picks it back up.

`out/run.l1o_tasks/manifest.json` describes the whole job: the folds, which sequences are
held out in each, the model, and the EPA-ng command to run in a fold directory. Step 3
needs that manifest as well as the jplace files, because an EPA-ng edge number means
nothing outside the fold that produced it.

The staged run and the one-shot run produce the same `.mis` file, byte for byte, whatever
order the folds are placed in, because the placements are sorted before SATIVA sees them
(`SATIVA_EPANG_SORT`). `tests/roundtrip.sh` checks it four ways: one shot, staged in place,
staged with every fold copied to a directory of its own and placed in a process that has no
access to the reference or the other folds, the four steps run as four separate invocations,
and the reference rebuilt from a supplied tree. Identical `.mis` at 38, 400 and 1600
sequences.

**On batching.** A batch of placements and a fold are the same thing: two held-out
sequences can only share one EPA-ng call if they are held out together, their references
differing by exactly the leaf under test. What that costs is set by the *fraction* of the
reference a fold removes, `1/K`, not by how many sequences are in it: the measured point is
4% removed, giving 0.98 recall and 0.90 precision against unmodified SATIVA. Batches of
10 000 are 1% of a million sequences and 50% of twenty thousand.

Cost of one EPA-ng call on a 5185-taxon reference: 3.8 s to set the reference up plus
59.6 ms per query at `-T 2`, 3.0 s plus 15.7 ms at `-T 8`. Setup barely parallelises and
placement nearly does, so a fold of a few hundred queries spends about a fifth of its time
on setup and one of a few thousand almost none.

Memory is the other bound, and the one that decides the shape at scale: each concurrent
EPA-ng holds its own copy of the reference, about 3 GB at 5400 taxa on a 242-column
alignment. Past a few hundred thousand taxa a single instance is the constraint rather than
the orchestration, and the budget is better spent on threads inside one placement than on
concurrent placements (`SATIVA_EPANG_FOLD_JOBS=1`).

### Memory on large references

EPA-ng's peak grows linearly with the number of reference sequences. On GTDB Bacteria 16S,
re-placing 500 sequences as the confirmation does, it took 243 GB at 100,000 sequences under
`GTR+FO+I+R10` with EPA-ng's default chunk of 5000. Two settings bring this down:

| At 100,000 sequences | Peak |
|---|---|
| `GTR+FO+I+R10`, chunk 5000 | 243 GB |
| `GTR+FO+I+R10`, chunk 1000 | 204 GB |
| `GTR+G`, chunk 5000 | 146 GB |
| `GTR+G`, chunk 1000 | 108 GB |

The chunk is 1000 by default since 0.10.4 and gives the same `.mis`, byte for byte, as 5000
on full runs at 16,000 and 32,000 sequences, with every stage about a quarter lower.
`-epang-chunk` changes it. The confirmation model stays the reference's unless
`-final-model` says otherwise. On the 180 MislabelBench sets, run through nf-core/taxmarker,
a `GTR+G` confirmation found as many of the injected mislabels as `GTR+FO+I+R10`
(44.8% against 44.7%) and flagged slightly fewer other sequences.

`-stage loo-place` runs up to four EPA-ng at once, one per fold, and each holds nearly the
whole reference, so it needs up to four times as much as the other stages. Measured on the
whole job at 16,000 sequences: 66 GiB with four folds at once and 17 GiB with one, which took
1.5 times as long, as that one EPA-ng gets all the threads. `-fold-jobs 1` places one fold at
a time.

## Merged taxa

Upstream SATIVA always merges taxa that share identical sequences. This fork now
does not, unless `-merge-identical` is given (to `sativa.py` or `epa_trainer.py`): the merge
hides nearly all the shared wrong labels that end up in a merged taxon, about a quarter of
them on MislabelBench (measurement below). Without it every sequence
keeps its declared lineage, and the `IdenticalSeqOtherTaxon` column of `NAME.mis` points out
the flags that the merge would have absorbed.

With `-merge-identical`, when more than 60% of a taxon's sequences are identical to
sequences of other taxa, SATIVA considers these taxa indistinguishable and merges them into
one before building the reference, named `__TAXCLUSTER<n>__<first member>`. Every sequence of
the merged taxa, not only the identical ones, gets the merged taxon's lineage.

Upstream placed the merged taxon under the lineage of its first member, which depends on
input order, so a sequence could be tested under another taxon's genus or family. It now
sits under the common ancestor of its members. It keeps the level of its deepest member,
and the ranks in between are filled by `close_taxonomy_gaps()` as for any other gap:

```
f__Methanobacteriaceae;parent1___TAXCLUSTER1__s__Methanobacterium sp013403005;__TAXCLUSTER1__s__Methanobacterium sp013403005
```

The members are sorted before the merge, so neither the lineage nor the name depends on
input order. When the members share no rank at all, the top rank is filled the same way,
since a sequence without one would be left out of the reference tree.

So with `-merge-identical` the `.mis` does not reproduce 0.10.5 byte for byte once taxa are
merged: the merged taxon now sits under the common ancestor and its members are sorted. It
reproduces the "common ancestor" runs measured below.

The `parentN_` ranks are real ranks to the mislabel test. A merged sequence placed inside one
of its members' own genera is flagged at the genus level, `parent1___TAXCLUSTER<n>__...`
against that genus: the test goes down to the merged taxon, not only to the common ancestor.

### The table

Every run that builds a reference writes `NAME.merged_taxa.tsv` next to the other outputs,
with a header line even when nothing was merged, and so with only the header line without
`-merge-identical`:

| Column | Content |
|---|---|
| `Marker` | name of the merged taxon, `__TAXCLUSTER<n>__<first member>` |
| `MergedTaxonomyPath` | its lineage, as `OriginalTaxonomyPath` in `NAME.mis` reports it |
| `MemberTaxonomyPath` | lineage of one taxon that went into it, as declared |
| `MemberSequences` | number of sequences of that taxon |

One row per member. Until now the list only existed as a warning in the log.

### -merge-min-seqs

A taxon with one sequence qualifies for a merge on a single identical twin. `-merge-min-seqs
N` leaves taxa with fewer than N sequences out of the merge. The default, 1, is upstream's
rule. It only applies to the merge, so it requires `-merge-identical`: given alone, the run
stops with an error rather than silently merging, or silently ignoring it.

Measured on MislabelBench (GTDB r226 archaeal 16S, 2,023 sequences), on the grid (60 datasets)
and the whole-taxon set (3) for each of the three seeds, so 63 datasets and about 3,800 injected
labels per seed. Recall is the share of injected labels flagged, at any confidence; flags on
unmodified labels are summed over the 63 datasets, about 123,650 unmodified labels. Mean of the
three seeds, standard deviation between seeds in brackets.

| Merge | Recall, 1 sequence | Recall, k sharing a label | Recall, whole taxon | Recall in merged taxa | Flags on unmodified | `__TAXCLUSTER` rows |
|---|---|---|---|---|---|---|
| first member's lineage (0.10.5) | 90.4% (1.7) | 37.6% (2.8) | 7.9% (0.7) | 1.4% (1.1) | 5,290 (18) | 234 |
| common ancestor, `-merge-identical` | 90.3% (1.8) | 37.5% (3.0) | 7.9% (0.7) | 1.4% (1.1) | 5,329 (31) | 267 |
| common ancestor, `-merge-identical -merge-min-seqs 2` | 90.6% (1.5) | 38.9% (3.4) | 7.9% (0.7) | 6.4% (2.5) | 5,389 (35) | 207 |
| none, the default | 90.8% (1.4) | 52.1% (1.0) | 7.9% (0.7) | 57.2% (8.7) | 5,456 (80) | 0 |

The merge hides the wrong labels that end up in a merged taxon. 745 to 816 injected labels per
seed do, nearly all among the k sharing one, about 26% of those: k sequences copied from one taxon
and relabelled are identical to sequences of the taxon they came from, so the two get merged and
the wrong label disappears into it. Almost none of them is found with the merge, 57% without it.
A minimum number of sequences barely changes that, because the k relabelled sequences make a
taxon of k sequences themselves. Turning the merge off raises recall on sequences sharing a
wrong label from 38% to 52%, in each of the three seeds, and adds 3% flags on unmodified labels
relative to 0.10.5 (5,290 to 5,456), 2.4% relative to `-merge-identical` (5,329).
The same holds when only flags with a confidence of at least 0.5 are kept, as taxmarker does.

Placing the merged taxon under the common ancestor changes little here, because archaeal
merges are almost all between species of one genus, where the two placements agree.

The three last rows were run again with `-merge-identical` as the switch: the default, without
it, gives the same `.mis` as `-merge-min-seqs 1000000` before, and `-merge-identical` with or
without `-merge-min-seqs 2` the same as before, on all 190 sets (the first nine columns, byte
for byte).

### Filtering on the new columns

Same runs, default (no merge), confidence at least 0: recall per kind of error, and flags on
unmodified labels, keeping all flags or leaving out those with `IdenticalSeqOtherTaxon` or
`StemOnlyPlacement` set. Mean of the three seeds.

| Flags kept | Recall, 1 sequence | Recall, k sharing a label | Recall, whole taxon | Recall, all | Flags on unmodified |
|---|---|---|---|---|---|
| all | 90.8% | 52.1% | 7.9% | 58.6% | 5,456 |
| `IdenticalSeqOtherTaxon` 0 | 41.0% | 13.3% | 7.9% | 18.5% | 4,838 |
| `StemOnlyPlacement` 0 | 82.8% | 50.5% | 7.9% | 55.8% | 4,458 |
| both 0 | 37.0% | 12.9% | 7.9% | 17.4% | 3,931 |

`IdenticalSeqOtherTaxon` is set on 618 flags on unmodified labels (11%) and on 1,526 of the
2,229 injected labels found (68%). On this benchmark an injected label sits on a sequence whose
identical copies keep the true label, so the column marks real errors far more than false
alarms, and filtering on it loses two thirds of the recall. It says why a flag can be
contested, not that it is wrong.

`StemOnlyPlacement` is set on 998 flags on unmodified labels (18%) and on 106 injected labels
found (5%). Leaving them out removes 1,000 flags on unmodified labels for 2.8 points of recall;
58 of the 106 injected labels it marks are single mislabels. Every flag it marks has a
confidence of 0.510; 132 other flags
on unmodified labels and 10 injected ones also show 0.510 without sitting entirely on a stem.
With `-merge-identical` the proportions are close (403 and 961 flags on unmodified labels).
The numbers barely move at a confidence of at least 0.5.

## Version

`sativa.py -version` prints it, and so does the banner every run writes. `SATIVA_EPANG_BUILD`
in `epac/version.py` carries the fork's version and is bumped on every release tag;
`SATIVA_BUILD` stays at the upstream SATIVA release this is based on.

## Environment variables

| Variable | Default | Effect |
|---|---|---|
| `SATIVA_EPANG_FOLDS` | 25 | Number of folds the leave one out is split into. A value at or above the leaf count gives one sequence per fold, the strict leave one out. |
| `SATIVA_L1O_ENGINE` | `epang` | `raxml` reverts both placement passes to RAxML. |
| `SATIVA_EPANG_HEUR` | `on` | `off` passes `--no-heur` to EPA-ng, which then evaluates every branch, as RAxML does below 1000 taxa. |
| `SATIVA_EPANG_BLO` | `sliding` | `raxml` passes `--raxml-blo`, RAxML style branch length optimisation. |
| `SATIVA_EPANG_ACC_LWR` | 0.99999 | Accumulated likelihood weight kept, EPA-ng's `--filter-acc-lwr`. RAxML uses 0.999. See below. |
| `SATIVA_EPANG_FINAL_MODEL` | from `RAxML_info` | Model for the confirmation pass. `-final-model` sets it from the command line. |
| `SATIVA_EPANG_CHUNK` | 1000 | Queries EPA-ng reads at a time, its `--chunk-size` (5000 in EPA-ng). `-epang-chunk` sets it from the command line. |
| `SATIVA_EPANG_BIN` | from `PATH` | EPA-ng binary. |
| `SATIVA_EPANG_DEBUG` | unset | Logs the model EPA-ng reports and how much likelihood weight the edge remapping drops. |
| `SATIVA_EPANG_FOLD_JOBS` | up to 4 | Folds placed at once, sharing the thread budget. `-fold-jobs` sets it from the command line. |
| `SATIVA_EPANG_EMIT_JOBS` | 4 | Fold directories written at once. Each fold writes its own copy of the reference alignment, which on a network filesystem is latency rather than throughput. |
| `SATIVA_EPANG_SORT` | 1 | Sorts the placements before SATIVA classifies them. This is what makes a run reproducible, and what makes the staged run agree with the one-shot run whatever order the folds come back in. |
| `SATIVA_EPANG_MODEL` | from `RAxML_info` | Model for the leave-one-out. Needed with `-r`, where there is no `RAxML_info` to find. |
| `SATIVA_EPANG_FAST_MAP` | 1 | 0 uses the ete3 bipartition map instead of the linear one. |
| `SATIVA_EPANG_FAST_PRUNE` | 1 | 0 uses ete3's `prune()` instead of the array pass. |
| `SATIVA_EPANG_MAP_CHECK` | unset | Builds both edge maps and logs where they differ. See the note below. |
| `SATIVA_EPANG_FOLD_ORDER` | `name` | `tree` deals the leaves round robin in tree order, so that neighbours land in different folds. |
| `SATIVA_EPANG_DYN_HEUR` | EPA-ng default | `--dyn-heur`. |
| `SATIVA_EPANG_FIX_HEUR` | unset | `--fix-heur`, the same kind of shortcut SATIVA asks RAxML for above 1000 taxa. |
| `SATIVA_EPANG_PRECISION` | 10 | `--precision`, decimals in the jplace. |

### Placement filtering

EPA-ng keeps only the 7 best placements per query by default, which throws away most of
the likelihood weight. On a 121-sequence GTDB set that left 57% of it on average, and as
little as 14%. The score is a weighted vote over every candidate placement, so losing
that much biases confidence downward and can hide a real mislabel.

Every call therefore gets `--filter-acc-lwr 0.99999 --filter-max 100000`, which keeps
essentially all of it. `SATIVA_EPANG_ACC_LWR` is the knob.

Two further approximations of the leave-one-out are implemented, off, and not recommended.
They agree with the exact leave-one-out on 0.54 and 0.73 of the calls respectively, which is
no better than simply lowering the number of folds at the same cost. They are kept because
that measurement is worth being able to repeat.

| Variable | Default | Effect |
|---|---|---|
| `SATIVA_EPANG_SELF_PLACE` | 0 | Places every sequence once on the whole tree and masks its own branches afterwards, instead of running K folds. |
| `SATIVA_EPANG_SELF_MASK` | `neighbour` | `pendant` masks only the query's own branch. |
| `SATIVA_EPANG_SELF_MAX` | 200 | Placements kept per query before masking. |
| `SATIVA_EPANG_SELF_HEUR` | `fix:0.02` | EPA-ng heuristic for that single run. |
| `SATIVA_EPANG_SCREEN` | unset | Keeps the exact leave-one-out but only for sequences a cheap first pass finds suspicious, turning K runs into two. |
| `SATIVA_EPANG_SCREEN_HEIGHT` | 3 | How many ancestors up the neighbourhood reaches. |
| `SATIVA_EPANG_SCREEN_MASK` | `neighbour` | As `SELF_MASK`, for the screening pass. |
| `SATIVA_EPANG_SCREEN_RULE` | `top` | How the first pass decides a sequence is suspicious. |
| `SATIVA_EPANG_SCREEN_FOLD_FRAC` | 0.04 | Fold size for the exact second pass. |

## The two edge maps do not agree everywhere

`SATIVA_EPANG_MAP_CHECK=1` builds the linear map and the ete3 one side by side. They agree
on almost every edge, and where they differ the linear map has one edge more: 2 folds out of
25 at 400 sequences, 1 out of 25 at 1600, one edge each time.

The cause is a bipartition that splits the pruned tree exactly in half. Both maps key a
bipartition by one canonical side, but the ete3 version picks it by set size, and at a
192-192 split that rule does not pick the same side for the table entry as for the lookup,
so the lookup misses an edge whose complement is sitting in the table. The linear map keys
on `min(hash, all ^ hash)`, which is complement-invariant, and finds it.

So the linear map is the more correct of the two, and the ete3 one is kept only as the
reference to check it against. The `.mis` file is the same either way on everything measured
here: a dropped edge loses its likelihood weight, and one edge out of 765 did not move a
confidence far enough to change a call.

## Building RAxML

Build RAxML once before running anything, as upstream does:

```bash
cd raxml && make
```

SATIVA calls them for the reference tree and for the RAxML fallback. In the benchmark the
same binaries are copied into the two upstream checkouts, so a comparison never changes
binary as well as engine.

## Requirements

Python 3, and `epa-ng` 0.3.8 on `PATH` (or `SATIVA_EPANG_BIN`). A gcc able to build RAxML
8.2.3. No third-party python package: the tree parsing goes through the `epac/ete2` that
SATIVA already vendors, as the rest of the code does. SATIVA is GPL 3, and so is this copy;
see `LICENSE`.

There is also a conda package, submitted to bioconda as `sativa-epang`. It installs the
command as **`sativa-epang`** rather than `sativa.py`, because the `sativa` package already
claims that path and the two are meant to coexist:

```bash
conda install -c bioconda -c conda-forge sativa-epang
sativa-epang -s aln.fasta -t taxonomy.tsv -x BOT -n run -o out
```
