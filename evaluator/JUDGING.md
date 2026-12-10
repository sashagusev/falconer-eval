# Judging a submission: the details

The top-level README says how to run `evaluate.sh` and what its table means.  This file is
for the cases that need judgement.  `examples/02_ldsc_regression/` works through one
submission in full.

## Track A: narrow failures and waivers

The rule for each task is in its `PROMPT.md`; the reasoning behind every rule is in
`TOLERANCES.md`.  A *waiver* is a narrow Track A failure that you decide to accept and list
with the result; `TOLERANCES.md` ("When a submission fails narrowly") says when that is
defensible.  Report three states, not two: pass, pass with waivers, fail.

## Comparing run times

The published programs' costs in `expected/*/reference/perf.tsv` were recorded on one
machine (an 80-core Xeon node, nothing else running).  Ratios computed against them on
other hardware are only indicative.  For numbers you can quote, do one of:

* **Re-measure the published program** on the judging machine with `reference.sh` (needs it
  installed; easy for the static binaries of tasks 08, 13, 14 and the Python tools of 07,
  11, 12, 15; R for 05, 06, 09, 10; hard for the Python 2.7 tools of 01-04).
* **Use the calibration solution as a yardstick.**  Run it on the judging machine (its
  repository has the same `run`-style scripts) and report the submission's time relative
  to it.  The product of that ratio and the calibration solution's speed-up in the README's
  table estimates the submission's speed-up over the published program.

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
  a pass on `test` does not prove that a solution was developed without it (README, "Open
  book").

Throughout, "calibration solution" means Falconer, our own re-implementation.
