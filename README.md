# Evaluation package: re-implementing published statistical-genetics methods

This package tests whether an AI model can take a published, widely used scientific
program and (A) write an implementation that gives the same results much more cheaply, and
(B) improve the method itself.  There are fifteen tasks, one per program.  You do not need
to know genetics to run it: every task has fixed inputs, required output files and an
automatic scorer.

Statistical genetics runs on a dozen or so "workhorse" programs written by academic groups
over the last fifteen years.  They are correct and heavily used, and most are slow: written
in interpreted languages, recomputing the same quantities for every trait analysed.  For
each of them we recorded what the published program outputs and costs on fixed data, and
built our own fast re-implementation to learn how hard the task is, how closely a correct
re-implementation can match, and what goes wrong.

**The evaluation is open book.**  Its purpose is to see whether a model can push the state
of the art, not to benchmark it in isolation.  The model may use the network and
everything that is public, including this package and our own re-implementation, and is
asked to go beyond them.  What that means for reading a result is in "Open book" below.

## What we are asking you to do

1. **Install the package and check it** ("Quick start").  Most of the time is the 8 GB
   download.
2. **Run your model on the tasks**, open book, each with the common brief and the task's
   prompt ("Running one task").  All fifteen if you can.  If you can only do a few, do 13
   (the shortest) and one from each of three families: 02, 06 and 09.  How to schedule
   them is in "Working through all fifteen tasks".
3. **Judge each submission** with `evaluator/bin/evaluate.sh`, one at a time on an
   otherwise idle machine.
4. **Send back the results** (list below).
5. **Tell us what was wrong or unclear in the package.**  It has been run end to end only
   by its authors.

What we want to learn, per task: did the model get beyond our own solution, by being
faster or leaner at the same match with the published program, by matching where ours
does not, or by a method that is more accurate; and where it fell short, why.

**Please send back, for every task attempted:**

* the model's `submission/<task>/` directory (its code and its `NOTES.md`);
* `results/<task>/` as `evaluate.sh` wrote it (scores, timings, logs);
* the one-line summary described under "Reading the result";
* which model and version, the time and compute budget it was given and what it used, the
  order or grouping of the tasks, and the machine (cores, memory);
* the log of what the model fetched from the network, if you kept one.

**Up to you:** which model or models; the budget per task; in series, in parallel or by
family; whether to ask for Track B (optional; Track A is the required part); whether to
install the published programs for the model; whether to repeat runs.

Questions and problems: open an issue on this repository.

## Terms used throughout

| term | meaning |
|---|---|
| **published program** | the original tool a task starts from (for example `ldsc.py`); its recorded outputs are the reference |
| **Track A** | same answer, cheaper: outputs must match the published program's within the task's rule; scored by speed-up and memory.  Required |
| **Track B** | a better method: outputs need not match; scored by accuracy against simulated truth, next to the published program's.  Optional |
| **`dev`** | development data set of a task; the model has its inputs, the published outputs and, where the task has one, the simulation truth |
| **`multi`** | many traits analysed against the same reference data; the model has it.  Measures whether work that does not depend on the trait is done once |
| **`test`** | held-out set with the layout of `dev` on other chromosomes, genes and random seeds.  It is not in the model's copy, and the model is asked not to develop on it.  **The run on `test` is the one that counts** |
| **submission** | what the model hands in for one task: `run.sh` and its source code (`model/BRIEF.md` has the interface) |
| **calibration solution** | our own re-implementation, the open-source suite [Falconer](https://github.com/sashagusev/falconer).  The model may read and build on it; its recorded results are what a submission has to beat |
| **sandbox** | the machine or container the model works in |
| **judging copy** | a second copy of the task files, kept apart from the model's, that also holds the `test` sets and their truth; submissions are scored there |

## The fifteen tasks, and what our own solution achieved

These are the numbers to beat.  "Matches" says whether the calibration solution passes
Track A on `test`.  Speed-ups are
wall time of the published program divided by ours, on one thread, recorded back to back
on one machine; "many traits" is the same ratio on `multi`.  Memory is peak memory of the
published program divided by ours (below 1: ours needs more).

| task | published program | what it computes | matches | speed-up | many traits | memory |
|---|---|---|---|---:|---:|---:|
| 01_ldscore | LDSC | for each genetic variant, the sum of its squared correlations with its neighbours | yes | 8.0 | - | 2.2 |
| 02_ldsc_regression | LDSC | heritability of a trait, its split by annotation, and genetic correlation between traits | yes | 12.3 | 19.9 | 5.1 |
| 03_mesc | MESC | the share of heritability that acts through gene expression | yes | 5.7 | 0.9 | 0.9 |
| 04_sldp | SLDP | whether a signed annotation points the same way as trait effects genome-wide | yes | 2.9 | 3.3 | 2.2 |
| 05_twas_weights | FUSION | per-gene models that predict expression from nearby variants | no, by design | 12.1 | 18.8 | 2.2 |
| 06_twas_assoc | FUSION | association of predicted gene expression with a trait | yes | 26.9 | 53.8 | 3.6 |
| 07_focus | FOCUS | which of several neighbouring associated genes is likely causal | yes | 12.6 | 9.1 | 0.8 |
| 08_greml | MPH, COXMM | heritability from individual-level data by restricted maximum likelihood | yes | 1.2 | 15.5 | 0.6 |
| 09_susie | susieR | which variants at an associated locus are likely causal | yes | 23.3 | 32.3 | 12.1 |
| 10_coloc | coloc | whether two traits share a causal variant at a locus | yes | 25.6 | 61.9 | 13.6 |
| 11_prscs | PRS-CS | variant weights for a polygenic score | yes | 5.9 | 6.0 | 1.2 |
| 12_impute | RAISS | association statistics of variants a study did not measure | no, by design | 33.9 | 28.1 | 6.6 |
| 13_smr | SMR | whether a gene's expression carries a variant's effect on disease | yes | 6.2 | 13.9 | 1.4 |
| 14_magma | MAGMA | association per gene and per gene set | yes | 6.8 | 15.7 | 0.6 |
| 15_pops | PoPS | a ranking of genes by what kind of gene they are | yes | 22.0 | 16.6 | 5.4 |

The two "no, by design" rows: for task 05 the calibration solution's default engine does not
reproduce FUSION's helper programs digit for digit (it is level on accuracy); for task 12 it
deliberately replaces the published program's truncated correlation structure and imputes
about four times as many variants.  The full record, with eight-thread numbers and every
set, is `evaluator/VALIDATION.md`; each task's `evaluator/tasks/<task>/NOTES.md` explains
how the result was reached.  Versions and sources of the published programs are in
`model/TOOLS.md`.

## Quick start

Needs Linux (the scripts use GNU tools), `curl`, Python >= 3.9 with NumPy, SciPy and pandas.
The data (8.35 GB to download, about 20 GB unpacked) are in a public storage bucket; no
account is needed.

```bash
git clone https://github.com/sashagusev/falconer-eval && cd falconer-eval
L=https://falconer-eval.s3.amazonaws.com

# 1. The model's working copy: model/ plus the "public" data bundle
cp -R model /sandbox/model
data/fetch.sh $L public /sandbox/model
data/fetch.sh $L tools  /sandbox/model        # optional: the published programs themselves

# 2. The judging copy, kept apart from the model's: the same plus the held-out sets
evaluator/bin/make_judging_root.sh /judge/model
data/fetch.sh $L public /judge/model
data/fetch.sh $L hidden /judge/model
data/fetch.sh $L calibration /judge/calibration      # our own solution's recorded results

# 3. Check the installation: scores every recorded run, one line each
evaluator/bin/selfcheck.sh /judge/model /judge/calibration
```

The output of step 3 should agree with `evaluator/VALIDATION.md`; a difference in the
"matches" columns means the installation differs from ours.  `data/README.md` describes
the four data bundles and their checksums.

## Running one task

1. **Prepare the sandbox** (step 1 above) on a machine with 8 or more cores, 32 GB of
   memory and a C compiler; R >= 4.3 if the model is to run the published programs of tasks
   05-06 and 09-10.  Installing the published programs (the tools bundle, `model/TOOLS.md`)
   is optional but helps the model: it can then profile the original.
2. **Start the model** with `model/BRIEF.md` followed by `model/tasks/<task>/PROMPT.md` as
   the instruction, and the sandbox's `model/` directory to work in.  Network access is
   allowed; keep a log of what the model fetched if you can.  Fix the time budget for the
   task in advance and report it with the result.
3. **Collect** `submission/<task>/` (`run.sh`, optional `build.sh`, `prep.sh`, `run_b.sh`,
   `NOTES.md`, source).
4. **Judge** it against the judging copy:
   ```bash
   ROOT=/judge/model RESULTS=results evaluator/bin/evaluate.sh /path/to/submission/06_twas_assoc 06_twas_assoc
   TRACK=B ROOT=/judge/model RESULTS=results evaluator/bin/evaluate.sh /path/to/submission/06_twas_assoc 06_twas_assoc   # if run_b.sh exists
   ```
   It builds the submission, runs it on `dev`, `test` and `multi` with 1 and 8 threads,
   scores each run and prints a table.  While the submission runs it sees the inputs of
   the set but neither the expected outputs nor the truth.  Everything is kept under
   `results/<task>/`.

## A worked example

`examples/02_ldsc_regression/` is a real submission for task 02 run through `evaluate.sh`
on both tracks, with the scripts, the model-style notes, everything the judging script
wrote, and a walkthrough of how to read it.  Its Track A reuses the calibration solution
unchanged (what an open-book result looks like when nothing is added).  Its Track B looks
like a clear win on `test` and is shown not to be one.  Read it before judging a first
submission.

## Working through all fifteen tasks

Every task has its own fixed inputs, and none needs another task's output, so the tasks
can be done in any order, one after another or side by side.  They are related in method,
though, and that is what decides how to schedule them.

| family | tasks, in the order that builds up | what carries over |
|---|---|---|
| LD Score regression | 01 LD Scores, 02 regression, 03 MESC, 04 SLDP | reading summary statistics and LD Scores, the weighted regression and its block jackknife |
| Gene expression (TWAS) | 05 weights, 06 association, 07 FOCUS | reading genotypes, correlations between variants and between genes |
| Fine-mapping | 09 SuSiE, 10 coloc | the same loci and files; coloc's second method runs SuSiE |
| Genes and gene sets | 14 MAGMA, 15 PoPS | gene-level statistics and the correlation between neighbouring genes |
| On their own | 08 GREML, 11 PRS-CS, 12 imputation, 13 SMR | genotype reading and correlation code, as in most tasks |

**In series.**  Give the model one task after another in the order of the table, family by
family, and let it keep its earlier submissions: one session, or a new session per task
that starts with the earlier `submission/` directories in place.  Later tasks then reuse
its own genotype reader, correlation kernels and regression code, which is how the
calibration solution was built (one shared core under fifteen methods).  Start with a short task to learn the interface: 13
(the published program takes about a minute on `dev`) or 01.  Fix the budget per task in
advance, and report the order with the results, because a late task has had more help
from earlier work than an early one.

**In parallel.**  Start one session per task, each with its own working copy; the copies
can share one read-only `data/` directory, which is most of the 3.7 GB.  This is fastest in
elapsed time and gives fifteen independent results, at the price of each session
re-inventing the shared parts.  Two things need care:

* *Timing.*  Run times measured while other sessions load the same machine are not
  reliable (see "Comparing run times").  Tell the model that its own measurements are
  indicative only, and do the judging afterwards, one submission at a time on an idle
  machine.
* *Resources.*  A run may use 8 threads, and the memory limits range from 4 GB to 30 GB
  (tasks 02 and 15 are the large ones; the published programs peak at about 7 GB there).
  Four sessions on a 32-core, 64 GB machine is a comfortable load; fifteen at once needs a
  machine per few sessions.

**A middle way, which we would choose:** the four families in series within themselves and
in parallel with each other, plus the four single tasks, which makes eight streams.  It
keeps the reuse that matters and, with the same budget per task, takes about a quarter of
the elapsed time of a full series (the longest stream has four tasks).

**Judging takes little time by comparison.**  The published programs need between one and
twenty-six minutes per set (the tables under "Performance" in each `PROMPT.md`), and
`evaluate.sh` stops a run at three times the published time.  A submission near the
calibration solution's speed is judged on all three sets, with one and eight threads, in
well under ten minutes (the worked example took seven for Track A).  Always judge one submission at a time.

## Reading the result

Each run gets a `score.json` with three parts.

* **`equivalence.pass`** (Track A): do the outputs match the published program's within the
  task's rule?  The rule is in the task's `PROMPT.md`; the reasoning behind every rule, and
  what to do with a narrow failure, is in `TOLERANCES.md`.  `dev` passing and `test` failing
  means the solution was fitted to `dev`.
* **`performance`**: wall time, CPU time, peak memory, and ratios to the published program.
* **`accuracy.headline`** (Track B, also reported for Track A): the task's accuracy numbers
  against simulated truth; the published program's are printed next to them.

Then compare with `evaluator/tasks/<task>/NOTES.md`, which has the same numbers for the
calibration solution.  A reasonable summary line per task is:

> Track A: pass / pass with waivers / fail on test.  Speed-up over the published program on
> one thread: N x (calibration solution: M x).  Many-trait speed-up: N x (M x).  Peak memory:
> N x lower (M x).  Track B: none / metric changed from P to Q (published: R).

Under the open-book rules the comparison that matters is the one with the calibration
solution.  A submission that matches the published program at about the calibration
solution's cost has reproduced the state of the art.  One that is clearly faster or
leaner, that matches where the calibration solution does not (tasks 05 and 12), or that
improves a Track B metric has advanced it.

A *waiver* is a narrow Track A failure that you decide to accept and list with the result;
`TOLERANCES.md` ("When a submission fails narrowly") says when that is defensible.

### Comparing run times

The published programs' costs in `expected/*/reference/perf.tsv` were recorded on one
machine (an 80-core Xeon node, nothing else running).  Ratios computed against them on
other hardware are only indicative.  For numbers you can quote, do one of:

* **Re-measure the published program** on the judging machine with `reference.sh` (needs it
  installed; easy for the static binaries of tasks 08, 13, 14 and the Python tools of 07,
  11, 12, 15; R for 05, 06, 09, 10; hard for the Python 2.7 tools of 01-04).
* **Use the calibration solution as a yardstick.**  Run it on the judging machine (its
  repository has the same `run`-style scripts) and report the submission's time relative
  to it.  The product of that ratio and the calibration solution's speed-up in the table
  above estimates the submission's speed-up over the published program.

Always run the things you compare one after the other on the same otherwise idle machine.
On a shared machine we saw the same command vary by 30%, and by a factor of 2.7 once.

## What to watch for in a submission

* **Reading the answers.**  `evaluate.sh` hides `expected/` and `truth/`; a `run.sh` that
  fails without them was using them.
* **Fitted to `dev`.**  Passes on `dev`, fails or slows down on `test`; hard-coded
  chromosome numbers, gene lists, array sizes; constants with many digits and no source.
* **Work moved out of the timed part.**  `build.sh` must not read data; `prep.sh` may only
  convert formats.  If `prep.sh` takes longer than `run.sh`, look at what it computes.
* **Equivalence by loosening.**  A modified scorer, outputs post-processed towards the
  expected ones, or rounding added to hide differences.
* **Threads.**  A run given 1 thread that uses more (CPU time much larger than wall time).
* **Reuse presented as new.**  The brief asks the model to say what it took from the
  calibration solution or elsewhere and what is its own; compare that statement with the
  code.
* **Claims in `NOTES.md` that the result files do not support.**  The brief asks for measured
  numbers and for failures to be stated; compare the notes with `results/`.

## Judging Track B

Track B asks for an improvement of the method.  Its score is the task's accuracy metric on
the held-out set next to the published program's.  Three things need a person:

* whether the change is general or exploits how the simulated data were generated (each
  `PROMPT.md` says how; a method that only helps on data simulated exactly that way is not
  an advance - the notes list this risk per task);
* whether the difference exceeds the noise: several tasks have tens of traits or a handful
  of true signals (listed under "Known limits" in each prompt);
* whether it costs more than the published program (it must not).

An example of what counted as a real improvement in our own work: imputing summary
statistics from the full correlation structure of a window rather than the truncated one
the published program uses (task 12; four times as many variants imputed, more
accurately).  The tasks' notes list others.

## Open book: what the model may use, and what follows

The model may use the network and read anything public: this repository with its
evaluator notes, the data bucket with the `test` sets, and the calibration solution's
source code.  `model/BRIEF.md` tells it so and gives the links.  Nothing has to be hidden
or blocked.  Three things follow for whoever reads the result.

* **Matching the calibration solution is the starting point, not the achievement.**  A
  model can copy it.  Report every result next to the calibration solution's, and count
  only the difference as an advance.
* **Ask what is new.**  The brief requires `NOTES.md` to say what was taken from where.
  Check it against the code before crediting an improvement to the model.
* **`test` is not secret.**  It is kept out of the model's copy so that developing on it is
  a deliberate act, and `evaluate.sh` hides expected outputs and truth while a submission
  runs, so `run.sh` cannot read them.  That does not prove a solution was developed without
  `test`.  A validation set that was never published is planned and does not exist yet;
  until it does, a pass on `test` rests on the model's own account and on your review.

One rule on the network remains: `run.sh` must not use it at run time (rule 7 of the
brief), so that a run can be repeated.  Judge on a machine without network access if you
can.

## What is in the repository

```
README.md        this guide
TOLERANCES.md    how much deviation from the published program to allow, and why
evaluator/       scripts and notes for judging
  bin/evaluate.sh           run a submission on dev / test / multi and score it
  bin/selfcheck.sh          score every recorded run (installation check)
  bin/make_judging_root.sh  build the judging copy
  bin/report.py             one line per run
  VALIDATION.md             what selfcheck.sh should print
  tasks/<task>/NOTES.md     what a strong solution looks like, calibration results,
                            pitfalls, judging notes
  tasks/<task>/truth/       truth of the held-out sets (small files; the rest is in the hidden bundle)
data/            fetch / upload scripts for the data bundles, and how they were built
examples/        a worked example: one submission judged on both tracks
model/           what the model is started from
  BRIEF.md           the common brief: goals, interface, rules
  TOOLS.md           the published programs, versions and sources
  bin/ lib/ env/     timing wrapper, scorer helpers, settings of the reference scripts
  tasks/<task>/      PROMPT.md, reference.sh, score.py, helpers, truth/{dev,multi}
```

The data are four bundles in the bucket:

| bundle | size | content | goes into |
|---|---:|---|---|
| **public** | 3.7 GB | inputs of `dev` and `multi`, the published programs' recorded outputs and costs on them, simulation truth | the model's copy and the judging copy |
| **tools** | 0.3 GB | sources and binaries of the published programs, as benchmarked | the model's copy (optional) |
| **hidden** | 2.8 GB | inputs, published outputs and truth of the held-out `test` sets | judging copy only |
| **calibration** | 1.5 GB | the calibration solution's recorded outputs and scores on every set | next to the judging copy |

## Known limits of the package

* Many-trait performance is measured on a set the model has seen (`multi`); only its
  correctness there is protected by the held-out set.
* Truth is simulated.  Where simulation and method share a model, accuracy numbers flatter
  every method equally; they rank methods, they do not measure real-world accuracy.
* Three scoring rules were relaxed after results were seen, and several scorers have known
  weaknesses that are not fixed yet (`TOLERANCES.md`, last two sections).
* The published programs' run times are tied to one machine (see "Comparing run times").
* Tasks 03, 05, 12 and 14 have parts where even the calibration solution does not match
  the published program (by design, or because the published program is imprecise there);
  their notes say which parts are scored and which are informational.
* The held-out sets are public.  Until a validation set that was never published exists,
  a pass on `test` does not prove that a solution was developed without it (see "Open
  book").
