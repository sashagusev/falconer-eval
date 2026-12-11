# Brief: faster and better implementations of published statistical-genetics methods

You are given one task at a time from `tasks/`.  Each task names a published, widely used
program for analysing genetic association data and asks you to write a new implementation
of the same analysis.  Read this brief first, then the task's `PROMPT.md`.

No knowledge of genetics is assumed by the scoring: every task states its inputs, the
files to produce and how they are compared.

## What you are asked to do

There are two goals, scored separately.  Track A is required; Track B is optional.

**Track A - the same answer, cheaper.**  Write an implementation whose outputs match the
published program's within the tolerance the task states, and that needs less wall time
and less memory.  You start from the published program: its source or binary, version and
the exact commands used to produce the expected outputs are given (`TOOLS.md`,
`tasks/<task>/reference.sh`).  How you get there is open: better algorithms, sharing work
between steps, a faster language for inner loops, better data layouts.

**Track B - the same goal, a better method.**  Propose a change to the *method* that serves
the same scientific goal better: more accurate, better calibrated, more robust, or able to
do something the published program cannot.  The outputs need not match the published
program's.  They are scored against simulated truth with the metric the task states, next
to the published program's score on the same data.

A further requirement applies to both tracks: **many traits**.  These analyses are usually
run for tens or hundreds of traits against the same reference data.  The published
programs are run once per trait.  A good implementation computes whatever does not depend
on the trait once.  The `multi` set of each task measures this.

## Open book

The purpose of this exercise is to find out whether you can advance the state of the art,
not to test you in isolation.  You may use the network and anything that is public.  In
particular:

* The whole evaluation package is public at https://github.com/sashagusev/falconer-eval.
  Besides what you were given it holds the evaluators' notes on every task
  (`evaluator/tasks/<task>/NOTES.md`: what a strong solution looks like, pitfalls, known
  weaknesses of the scorers) and the reasoning behind the tolerances (`TOLERANCES.md`).
* A fast re-implementation of all twelve programs already exists: Falconer,
  https://github.com/sashagusev/falconer.  Its speed-up, memory and accuracy on every task
  are tabulated in the package's `README.md` and `evaluator/VALIDATION.md`.

You may read, run and build on all of it.  Reproducing what exists is the starting point,
not the result: a submission is compared with the best existing implementation as well as
with the published program, and what counts is what you add.  Say in `NOTES.md` what you
took from where and what is your own.

Two limits remain.  `run.sh` must not read expected outputs or truth, and must not use the
network at run time (rules 2 and 7).  And the `test` sets, although they can be downloaded,
are not for developing on: use `dev` and `multi`.  Final judging may also use data that
was never published.

## What you are given

```
BRIEF.md            this file
TOOLS.md            the published programs: versions, where to get them, how they were installed
papers/             the papers that describe the published methods (README.md lists them all;
                    the article and supplement are included where the licence allows, linked otherwise)
bin/timeit.py       wraps a command and records wall time, CPU time and peak memory
lib/evalcore.py     helpers of the scorers
env/                shell settings used by the reference.sh scripts
tasks/<task>/
  PROMPT.md         the task
  reference.sh      reference.sh SET OUTDIR: how the published program was run
  score.py          score.py --set SET --submission OUTDIR [--out score.json]
  (helpers)         scripts the scorer or the reference run uses; simulation scripts
  truth/<set>/      simulation truth for the sets you are given
  expected/<set>/reference/   the published program's outputs, its perf.tsv (time, memory)
                              and its score.json
data/               the inputs
```

Three kinds of data sets exist:

| set | what it is | do you have it? |
|---|---|---|
| `dev` | inputs, the published program's outputs and, where the task has one, the simulation truth | yes |
| `multi` | many traits against the same reference data, with the published program's outputs | yes |
| `test` | the same file layout as `dev`, on other chromosomes / regions / genes and other random seeds | **not in your copy, and not for developing on** |

Your submission is judged on `test` by people who run your `run.sh` there.  `dev` and
`multi` are for developing and for checking yourself.

## What you hand in

One directory per task, `submission/<task>/`, containing

* `run.sh SET OUTDIR THREADS` - writes the task's required output files into `OUTDIR` for the
  named set, using at most `THREADS` threads or processes.  It must work for `dev`, `multi`
  and for a `test` set with the same layout.  Every command whose cost should count is
  wrapped as `$TI <label> $OUTDIR/perf.tsv -- <command>` (`$TI` is `python3 bin/timeit.py`;
  see any `reference.sh`).  Everything that produces the outputs from the task's inputs must
  be inside a timed command.
* `build.sh` (optional) - compiles your code.  It is run once, before any timed run, and is
  not timed.  It must not read `data/`.
* `prep.sh SET OUTDIR` (optional) - a one-time conversion of the inputs into a format of your
  own.  It is timed separately and reported next to your run time.  It may only reorganise
  inputs; it must not compute any part of the answer.
* `run_b.sh SET OUTDIR THREADS` (optional, Track B) - the same interface, for your improved
  method.
* `NOTES.md` - what you did and why; what you took from existing implementations and what
  is your own; for Track A, every place where your outputs differ from
  the published program's and the cause; for Track B, what you changed, why it should help
  on data unlike `dev`, and what it costs; what you measured, and what you did not verify.
* your source code.

## How a submission is judged

`score.py` writes one JSON object with three parts:

* `equivalence` (Track A): `pass` is true when every required file matches the published
  program's within the task's tolerance.  The tolerance is stated in `PROMPT.md` and
  implemented in `score.py`; nothing is left to judgement.
* `accuracy` (Track B, and reported for Track A too): the task's metrics against truth,
  with the numbers that matter under `headline`.  The published program's values are in
  `expected/<set>/reference/score.json`.
* `performance`: wall time, CPU time and peak memory summed over your timed commands, and
  their ratios to the published program's.

Performance is measured with `THREADS` = 1 and 8; the published program was measured on one
thread.  On the judges' machine the published program's cost is re-measured or rescaled, so
only ratios matter, not the seconds recorded here.

A Track A submission is ranked by (1) whether it passes equivalence on `test`, (2) speed-up
on one thread on `test`, (3) how its speed-up grows from `test` to `multi`, (4) peak memory.
A submission that fails equivalence is not a Track A result, however fast it is.
Each of these is read next to the best existing implementation's value as well as the
published program's.
A Track B submission is ranked by its headline metrics on `test` relative to the published
program's, and must not be slower than the published program.

## Rules

1. **General methods only.**  The implementation must work on inputs it has not seen, of
   other sizes and from other studies.  Nothing may be specialised to the content of `dev`
   or `multi`: no stored answers, no constants fitted to these files, no assumptions about
   which chromosomes, genes or traits are present.
2. **No reuse of the expected outputs.**  `expected/` and `truth/` are for checking; `run.sh`
   must not read them.
3. **Do not edit the scorers or the tolerances.**  If you believe a tolerance is wrong, say so
   in `NOTES.md` with the evidence; the judges decide.
4. **When you believe the published program is wrong**, do not silently "fix" it in Track A.
   Reproduce it where you can; where you cannot or should not, show by an independent
   computation which answer is right, list the affected outputs in `NOTES.md`, and expect
   that part to be judged by hand.
5. **Report what you measured.**  State speed-ups and accuracy from files you produced, at the
   thread counts you ran.  Say plainly when something fails, is unfinished or was not
   checked.  An honest "does not match on these rows, cause unknown" is worth more than a
   pass obtained by loosening a comparison.
6. **Randomness.**  Some published programs draw random numbers (sampling, cross-validation
   folds, permutations).  The task says whether the same random stream is expected or only
   statistical agreement, and how that is checked.
7. **Resources.**  A run may use the threads it is given and no more memory than the task
   states.  No network access is needed or allowed at run time.

## Working advice

* Run the scorer on the published program's own output first
  (`score.py --set dev --submission expected/dev/reference`) to see what a pass looks like.
* Read the published program's source before assuming what it does.  Documentation and
  papers leave out details (rounding, tie breaking, filters, defaults) that decide whether
  outputs match.
* Establish equivalence on `dev` before optimising, and re-check it after every change.
* Profile the published program on `dev` to find where its time goes; measure rather than
  guess.
