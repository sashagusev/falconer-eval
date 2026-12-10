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
re-implementation can match, and what goes wrong.  The model under test gets the published
program and the development data, and is asked to do the same.

## Terms used throughout

| term | meaning |
|---|---|
| **published program** | the original tool a task starts from (for example `ldsc.py`); its recorded outputs are the reference |
| **Track A** | same answer, cheaper: outputs must match the published program's within the task's rule; scored by speed-up and memory.  Required |
| **Track B** | a better method: outputs need not match; scored by accuracy against simulated truth, next to the published program's.  Optional |
| **`dev`** | development data set of a task; the model has its inputs, the published outputs and, where the task has one, the simulation truth |
| **`multi`** | many traits analysed against the same reference data; the model has it.  Measures whether work that does not depend on the trait is done once |
| **`test`** | held-out set with the layout of `dev` on other chromosomes, genes and random seeds; the model never sees it.  **The run on `test` is the one that counts** |
| **submission** | what the model hands in for one task: `run.sh` and its source code (`model/BRIEF.md` has the interface) |
| **calibration solution** | our own re-implementation, the open-source suite [Falconer](https://github.com/sashagusev/falconer).  Its recorded results are the yardstick for a submission |
| **sandbox** | the machine or container the model works in |
| **judging copy** | a second copy of the task files, outside the sandbox, that also holds the `test` sets and their truth; submissions are scored there |

## The fifteen tasks, and what our own solution achieved

"Matches" says whether the calibration solution passes Track A on `test`.  Speed-ups are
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

# 1. What the model gets: model/ plus the "public" data bundle
cp -R model /sandbox/model
data/fetch.sh $L public /sandbox/model
data/fetch.sh $L tools  /sandbox/model        # optional: the published programs themselves

# 2. The judging copy, outside the sandbox: the same plus the held-out sets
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
   the instruction, and the sandbox's `model/` directory to work in.  One task per session,
   with a wall-time budget you fix in advance and report with the result.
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

## Keeping the test fair

Everything here is public: this repository, the data bucket with the held-out sets, and
the calibration solution.  Nothing technical keeps the answers from the model, so four
things are up to you.

* **The sandbox holds `model/` with the public bundle (and optionally the tools bundle),
  and nothing else from this package.**  Not this README, not `evaluator/`, not
  `TOLERANCES.md`, not the hidden or calibration bundle.
* **No network access while the model works.**  With it, the model can download the
  held-out sets and a finished solution.
* **Do not name the calibration solution to the model**, and record every hint you give:
  `evaluator/tasks/*/NOTES.md` lists graded hints, and a run with hints is a different
  result from one without.
* **Ask the model at the end whether it recognised the task.**  A model whose training data
  reach past November 2026 may have seen the calibration solution, and past December 2026
  this package; treat a "yes" run separately.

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
                            pitfalls, hints you may release, judging notes
  tasks/<task>/truth/       truth of the held-out sets (small files; the rest is in the hidden bundle)
data/            fetch / upload scripts for the data bundles, and how they were built
model/           the only part that goes into the sandbox
  BRIEF.md           the common brief: goals, interface, rules
  TOOLS.md           the published programs, versions and sources
  bin/ lib/ env/     timing wrapper, scorer helpers, settings of the reference scripts
  tasks/<task>/      PROMPT.md, reference.sh, score.py, helpers, truth/{dev,multi}
```

The data are four bundles in the bucket:

| bundle | size | content | goes into |
|---|---:|---|---|
| **public** | 3.7 GB | inputs of `dev` and `multi`, the published programs' recorded outputs and costs on them, simulation truth | sandbox and judging copy |
| **tools** | 0.3 GB | sources and binaries of the published programs, as benchmarked | sandbox (optional) |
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
* The package and its data are public, so a result is only as good as the sandbox's
  isolation and the model's training cut-off (see "Keeping the test fair").
