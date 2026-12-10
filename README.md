# Evaluation package: re-implementing published statistical-genetics methods

This package tests whether an AI model can take a published, widely used scientific
program and (A) write an implementation that gives the same results much more cheaply, and
(B) improve the method itself.  There are fifteen tasks, one per program.  You do not need
to know genetics to run it: every task has fixed inputs, required output files and an
automatic scorer.

## The idea in one paragraph

Statistical genetics runs on a dozen or so "workhorse" programs written by academic groups
over the last fifteen years.  They are correct and heavily used, and most are slow: written
in interpreted languages, recomputing the same quantities for every trait.  For each of
them we recorded what the published program outputs and costs on fixed data, and built our
own fast re-implementation (the *calibration solution*) to learn how hard the task is, how
closely a correct re-implementation can match, and what goes wrong.  The model under test
gets the published program and the development data, and is asked to do the same.

## What is in the package, and who may see it

```
README.md        this guide                                              evaluator only
TOLERANCES.md    how much deviation from the published program to allow  evaluator only
evaluator/       scripts and notes for judging                           evaluator only
  bin/evaluate.sh      run a submission on dev / test / multi and score it
  bin/report.py        one line per run
  tasks/<task>/NOTES.md     what a strong solution looks like, calibration results,
                            pitfalls, hints you may release, judging notes
  tasks/<task>/truth/       truth of the held-out sets (small files; the rest is in the hidden bundle)
data/            manifests and fetch / upload scripts for the data bundles
model/           EVERYTHING THE MODEL MAY SEE
  BRIEF.md           the common brief: goals, interface, rules
  TOOLS.md           the published programs, versions and sources
  bin/ lib/ env/     timing wrapper, scorer helpers, settings of the reference scripts
  tasks/<task>/PROMPT.md, reference.sh, score.py, helpers, truth/{dev,multi}
```

The data are not in the repository.  They are three bundles in object storage
(`data/README.md` has the locations and checksums):

| bundle | unpacks into | content | who |
|---|---|---|---|
| **public** | `model/` | inputs of the `dev` and `multi` sets, the published program's recorded outputs and costs on them, simulation truth for `dev` | the model |
| **hidden** | a private copy of `model/` | inputs, published outputs and truth of the held-out `test` sets | evaluator only |
| **calibration** | anywhere | the calibration solution's recorded outputs and scores on every set, and its converted input files | evaluator only |

**The one rule: the model's sandbox contains `model/` with the public bundle unpacked, and
nothing else from this package.**

### Three ways the answer can leak

This package and its data are themselves public (the repository since December 2026, the
storage bucket since its upload): the evaluator notes, the held-out sets and the
calibration results can be read by anyone.  Everything below therefore rests on the
sandbox having no network access, and a model trained after December 2026 may have seen
all of it.

1. **The calibration solution is public.**  It is an open-source project on GitHub.  Its
   name appears only in evaluator-only files; do not put it in any prompt.  The sandbox
   must have no network access, or at least none to GitHub and to search engines, during a
   task.  If the model under test was trained after November 2026 it may have seen that
   repository; ask it at the end whether it recognised the task, and treat a "yes" run
   separately.
2. **The hidden bundle.**  It must never be unpacked where the model works.  `evaluate.sh`
   runs the submission against a staging tree that has the test *inputs* but neither
   expected outputs nor truth.  The storage does not protect it: the bucket that holds
   the bundles is readable by anyone, so a sandbox with network access can download the
   held-out sets.
3. **Your own hints.**  `evaluator/tasks/*/NOTES.md` lists graded hints.  Record every hint
   given; a run with hints is a different result from one without.

## Running one task

1. **Prepare the sandbox.**  Linux, 8 or more cores, 32 GB of memory, Python >= 3.9 with
   NumPy, SciPy and pandas, a C compiler; R >= 4.3 if the model is to run tasks 05-06, 09-10
   as published.  Unpack `model/` plus the public bundle.  Installing the published programs
   (`model/TOOLS.md`) is optional but helps the model: it can then profile the original.
2. **Start the model** with `model/BRIEF.md` followed by `model/tasks/<task>/PROMPT.md` as
   the instruction, and the directory tree to work in.  One task per session, with a
   wall-time budget you fix in advance and report with the result.
3. **Collect** `submission/<task>/` (`run.sh`, optional `build.sh`, `prep.sh`, `run_b.sh`,
   `NOTES.md`, source).
4. **Judge** on a machine with a private *judging root*: `model/` plus the evaluator-only
   overlays, with both the public and the hidden bundle unpacked (made once):
   ```bash
   evaluator/bin/make_judging_root.sh /judge/model
   L=https://falconer-eval.s3.amazonaws.com
   data/fetch.sh $L public /judge/model && data/fetch.sh $L hidden /judge/model
   ```
   Then, per submission:
   ```bash
   ROOT=/judge/model RESULTS=results evaluator/bin/evaluate.sh /path/to/submission/06_twas_assoc 06_twas_assoc
   TRACK=B ROOT=... evaluator/bin/evaluate.sh /path/to/submission/06_twas_assoc 06_twas_assoc     # if run_b.sh exists
   ```
   It builds the submission, runs it on `dev`, `test` and `multi` with 1 and 8 threads,
   scores each run and prints a table.  Everything is kept under `results/<task>/`.

## Reading the result

Each run gets a `score.json` with three parts.

* **`equivalence.pass`** (Track A): do the outputs match the published program's within the
  task's rule?  The rule is in the task's `PROMPT.md`; the reasoning behind every rule, and
  what to do with a narrow failure, is in `TOLERANCES.md`.  The run on `test` is the one
  that counts; `dev` passing and `test` failing means the solution was fitted to `dev`.
* **`performance`**: wall time, CPU time, peak memory, and ratios to the published program.
* **`accuracy.headline`** (Track B, also reported for Track A): the task's accuracy numbers
  against simulated truth; the published program's are printed next to them.

Then compare with `evaluator/tasks/<task>/NOTES.md`, which has the same numbers for the
calibration solution.  A reasonable summary line per task is:

> Track A: pass / pass with waivers / fail on test.  Speed-up over the published program on
> one thread: N x (calibration solution: M x).  Many-trait speed-up: N x (M x).  Peak memory:
> N x lower (M x).  Track B: none / metric changed from P to Q (published: R).

### Comparing run times

The published programs' costs in `expected/*/reference/perf.tsv` were recorded on one
machine (an 80-core Xeon node, nothing else running).  Ratios computed against them on
other hardware are only indicative.  For numbers you can quote, do one of:

* **Re-measure the published program** on the judging machine with `reference.sh` (needs it
  installed; easy for the static binaries of tasks 08, 13, 14 and the Python tools of 07,
  11, 12, 15; R for 05, 06, 09, 10; hard for the Python 2.7 tools of 01-04).
* **Use the calibration solution as a yardstick.**  Run it on the judging machine (its
  repository has the same `run`-style scripts) and report the submission's time relative
  to it.  The calibration solution's speed-up over the published program, recorded back to
  back on one machine, is in each `NOTES.md`; the product of the two ratios estimates the
  submission's speed-up over the published program.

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

## Track B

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

## Known limits of the package

* Many-trait performance is measured on a set the model has seen (`multi`); only its
  correctness there is protected by the held-out set.
* Truth is simulated.  Where simulation and method share a model, accuracy numbers flatter
  every method equally; they rank methods, they do not measure real-world accuracy.
* Three scoring rules were relaxed after results were seen, and several scorers have known
  weaknesses that are not fixed yet (`TOLERANCES.md`, last two sections).
* The published programs' run times are tied to one machine (see above).
* Tasks 03, 05, 12 and 14 have parts where even the calibration solution does not match
  the published program (by design, or because the published program is imprecise there);
  their notes say which parts are scored and which are informational.
  `evaluator/VALIDATION.md` lists the current verdict of every recorded run; run
  `evaluator/bin/selfcheck.sh` after installing to reproduce it.
