# Evaluation package: re-implementing published statistical-genetics methods

This package tests whether an AI model can take a published, widely used scientific
program and write an implementation that gives the same results much more cheaply
(**Track A**, required), and improve the method itself (**Track B**, optional, scored by
accuracy against simulated truth).  There are fifteen tasks, one per program, each with
fixed inputs, required output files and an automatic scorer.  You do not need to know
genetics to run it.

Each task has three data sets.  The model develops on `dev` and `multi`; `multi` has many
traits against the same reference data and shows whether work that does not depend on the
trait is done once.  `test` is held out: it is not in the model's copy, and **the run on
`test` is the one that counts**.

The programs are the workhorses of statistical genetics: correct, heavily used, and mostly
slow.  For each one we recorded what it outputs and costs on fixed data, and built our own
fast re-implementation, the open-source suite
[Falconer](https://github.com/sashagusev/falconer).

**The evaluation is open book.**  Its purpose is to see whether a model can push the state
of the art, not to benchmark it in isolation.  The model may use the network and
everything public, including this package and Falconer, and is asked to go beyond them.

## What we are asking you to do

1. **Install the package and check it** ("Setup").  Most of the time is the 8 GB download.
2. **Run your model on the tasks** ("Running and judging one task").  All fifteen if you
   can.  If you can only do a few, do 13 (the shortest) and one from each of three
   families: 02, 06 and 09.
3. **Judge each submission** with `evaluator/bin/evaluate.sh`, one at a time on an
   otherwise idle machine.
4. **Send back the results** (list below).
5. **Tell us what was wrong or unclear in the package.**  It has been run end to end only
   by its authors.

What we want to learn, per task: did the model get beyond Falconer, by being faster or
leaner at the same match with the published program, by matching where Falconer does not,
or by a method that is more accurate; and where it fell short, why.

**Please send back, for every task attempted:**

* the model's `submission/<task>/` directory (its code and its `NOTES.md`);
* `results/<task>/` as `evaluate.sh` wrote it (scores, timings, logs);
* the one-line summary described under "Reading the result";
* which model and version, the time and compute budget it was given and what it used, the
  order or grouping of the tasks, and the machine (cores, memory);
* the log of what the model fetched from the network, if you kept one.

**Up to you:** which model or models; the budget per task; in series or in parallel;
whether to ask for Track B (optional; Track A is the required part); whether to install
the published programs for the model; whether to repeat runs.

Questions and problems: open an issue on this repository.

## The fifteen tasks, and what Falconer achieved

These are the numbers to beat.  "Matches" says whether Falconer passes Track A on `test`.
Speed-ups are wall time of the published program divided by Falconer's, on one thread,
recorded back to back on one machine; "many traits" is the same ratio on `multi`.  Memory
is peak memory of the published program divided by Falconer's (below 1: Falconer needs
more).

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

The two "no, by design" rows: for task 05 Falconer's default engine does not
reproduce FUSION's helper programs digit for digit (it is level on accuracy); for task 12 it
deliberately replaces the published program's truncated correlation structure and imputes
about four times as many variants.  The full record, with eight-thread numbers and every
set, is `evaluator/VALIDATION.md`; each task's `evaluator/tasks/<task>/NOTES.md` explains
how the result was reached (both files call Falconer "the calibration solution").  Versions and sources of the published programs are in
`model/TOOLS.md`.

## Setup

Needs Linux (the scripts use GNU tools), `curl`, Python >= 3.9 with NumPy, SciPy and pandas.
The data (8.35 GB to download, about 20 GB unpacked) are in a public storage bucket; no
account is needed.

```bash
git clone https://github.com/sashagusev/falconer-eval && cd falconer-eval
L=https://falconer-eval.s3.amazonaws.com

# 1. The model's working copy: model/ plus the "public" data bundle
cp -R model /work/model
data/fetch.sh $L public /work/model
data/fetch.sh $L tools  /work/model        # optional: the published programs themselves

# 2. The judging copy, kept apart from the model's: the same plus the held-out sets
evaluator/bin/make_judging_root.sh /judge/model
data/fetch.sh $L public /judge/model
data/fetch.sh $L hidden /judge/model
data/fetch.sh $L calibration /judge/calibration      # our own solution's recorded results

# 3. Check the installation (about six minutes); the last line must be SELF-CHECK PASSED
evaluator/bin/selfcheck.sh /judge/model /judge/calibration
```

`data/README.md` describes the four data bundles and their checksums.

The machine the model works on needs 8 or more cores, 32 GB of memory and a C compiler; R
>= 4.3 if the model is to run the published programs of tasks 05-06 and 09-10.

## Running and judging one task

1. **Start the model** with `model/BRIEF.md` followed by `model/tasks/<task>/PROMPT.md` as
   the instruction, and its working copy (`/work/model` above) to work in.  Network access
   is allowed; keep a log of what the model fetched if you can.  Fix the time budget for
   the task in advance.
2. **Collect** `submission/<task>/` (`run.sh`, optional `build.sh`, `prep.sh`, `run_b.sh`,
   `NOTES.md`, source).
3. **Judge** it against the judging copy:
   ```bash
   ROOT=/judge/model RESULTS=results evaluator/bin/evaluate.sh /path/to/submission/06_twas_assoc 06_twas_assoc
   TRACK=B ROOT=/judge/model RESULTS=results evaluator/bin/evaluate.sh /path/to/submission/06_twas_assoc 06_twas_assoc   # if run_b.sh exists
   ```
   It builds the submission, runs it on `dev`, `test` and `multi` with 1 and 8 threads,
   scores each run and prints a table.  While the submission runs it sees the inputs of
   the set but neither the expected outputs nor the truth.  Everything is kept under
   `results/<task>/`.  A submission near Falconer's speed is judged in well under ten
   minutes.

## Checking that things are working

| when | run | what you should see |
|---|---|---|
| after installing | `evaluator/bin/selfcheck.sh /judge/model /judge/calibration` | last line `SELF-CHECK PASSED`.  It scores all 144 recorded runs and compares each verdict with ours; on failure it lists the runs that differ |
| before the first real submission | the two `evaluate.sh` commands in `examples/02_ldsc_regression/README.md` (about 12 minutes, needs network once) | `matches` is `yes` in all six Track A rows, with the accuracy numbers of that file.  This exercises building, running, timing and scoring on your machine; the speed-ups will differ from ours with the hardware |
| while a model is working | `ROOT=/judge/model RESULTS=check evaluator/bin/evaluate.sh /path/to/submission/<task> <task> dev 1` | one row for `dev` on one thread.  `matches yes` means the submission is on track; `NOT SCORED` or `NO` points to `check/<task>/dev/trackA.t1/run.log` and `score.json` |

If either of the first two fails, the problem is in the package or the installation, not
in your model: please open an issue with the output.

## Reading the result

The table has one line per run.  Three things matter in it:

* **`matches`** (Track A): do the outputs match the published program's within the task's
  rule?  It must be `yes` on `test`.  `yes` on `dev` and `NO` on `test` means the solution
  was fitted to `dev`.
* **speed-up and memory ratio** against the published program.
* **the accuracy numbers** (Track B), printed next to the published program's.

Then compare with Falconer's line for the task in the table above.  Because the model may
copy Falconer, matching it is the starting point: a submission at about Falconer's cost has
reproduced the state of the art, and only what goes beyond it is an advance.  Report each
task in one line:

> Track A: pass / pass with waivers / fail on test.  Speed-up over the published program on
> one thread: N x (Falconer: M x).  Many-trait speed-up: N x (M x).  Peak memory: N x lower
> (M x).  Track B: none / metric changed from P to Q (published: R).  New relative to
> Falconer: ...

**Read these two before judging a first submission:**

* `examples/02_ldsc_regression/`: a real submission judged on both tracks, with a
  walkthrough.  Its Track A is Falconer unchanged; its Track B looks like a clear win on
  `test` and is shown not to be one.
* `evaluator/JUDGING.md`: comparing run times across machines, what to watch for in a
  submission, how to judge a Track B claim, and the known limits of the package.

## Working through all fifteen tasks

No task needs another task's output, so they can be done in any order, one after another
or side by side.  They are related in method:

| family | tasks, in the order that builds up | what carries over |
|---|---|---|
| LD Score regression | 01 LD Scores, 02 regression, 03 MESC, 04 SLDP | reading summary statistics and LD Scores, the weighted regression and its block jackknife |
| Gene expression (TWAS) | 05 weights, 06 association, 07 FOCUS | reading genotypes, correlations between variants and between genes |
| Fine-mapping | 09 SuSiE, 10 coloc | the same loci and files; coloc's second method runs SuSiE |
| Genes and gene sets | 14 MAGMA, 15 PoPS | gene-level statistics and the correlation between neighbouring genes |
| On their own | 08 GREML, 11 PRS-CS, 12 imputation, 13 SMR | genotype reading and correlation code, as in most tasks |

**In series.**  Give the model one task after another in the order of the table and let it
keep its earlier submissions.  Later tasks can then reuse its own genotype reader,
correlation and regression code, which is how Falconer was built.  Start with a short
task to learn the interface: 13 or 01.  Report the order with the results, because a late
task has had more help from earlier work than an early one.

**In parallel.**  Start one session per task, each with its own working copy; the copies
can share one read-only `data/` directory.  This is fastest and gives fifteen independent
results, at the price of each session re-inventing the shared parts.  Run times that the
model measures while other sessions load the machine are not reliable, so tell it they
are indicative only.  A run may use 8 threads, and the memory limits range from 4 GB to
30 GB (tasks 02 and 15 are the large ones).

Either way, judge afterwards, one submission at a time on an idle machine.

## Open book: what follows from it

The model may read anything public: this repository with its notes on every task, the data
bucket with the `test` sets, and Falconer's source code.  `model/BRIEF.md` tells it so and
gives the links.  Nothing has to be hidden or blocked.  For whoever reads a result:

* **Count only the difference from Falconer as an advance**, and report every result next
  to Falconer's.
* **Ask what is new.**  The brief requires the model's `NOTES.md` to say what was taken from
  where.  Check that against the code before crediting an improvement to the model.
* **`test` is not secret.**  It is kept out of the model's copy so that developing on it is
  a deliberate act, and `evaluate.sh` hides the expected outputs and the truth while a
  submission runs.  That does not prove a solution was developed without `test`.  A
  validation set that was never published is planned and does not exist yet.

One rule on the network remains: `run.sh` must not use it at run time, so that a run can be
repeated.  Judge on a machine without network access if you can.

## Where things are

```
README.md        this guide
model/           what the model is started from: BRIEF.md, TOOLS.md, tasks/<task>/PROMPT.md
evaluator/       for judging: bin/evaluate.sh, JUDGING.md, VALIDATION.md (what the
                 installation check should print), tasks/<task>/NOTES.md (how Falconer
                 solved the task, pitfalls, judging notes)
examples/        the worked example
data/            download scripts and the description of the four data bundles
TOLERANCES.md    how much deviation from the published program is allowed, and why
```
