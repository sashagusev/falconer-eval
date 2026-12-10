# Worked example: task 02 (LD Score regression) through both tracks

A real submission, run through `evaluate.sh` on 2026-12-10 on one idle 80-core node, with
everything it produced.  Read it to see what a submission consists of, what the judging
script prints, and how to turn that into a verdict for each track.

The submission is deliberately not a new solution.  Its Track A wraps the calibration
solution, which is what an open-book submission looks like when it reuses what exists and
adds nothing.  Its Track B changes one thing in the method, and gives a result that looks
like a clear win on the held-out set and should not be credited.  Both are the cases a
judge most needs to recognise.

## The submission

`submission/`, as a model would hand it in:

| file | what it does |
|---|---|
| `build.sh` | fetches Falconer at a fixed commit and compiles its C kernel; not timed, reads no data |
| `prep.sh` | one-time conversion of the reference files into binary arrays; timed separately |
| `run.sh` | Track A: all heritability fits in one process, all partitioned fits in one, the genetic correlations |
| `run_b.sh` | Track B: `run.sh` with the regression intercept of the heritability fits fixed at 1 |
| `NOTES.md` | what was taken from where, what was measured, what was not verified |

## Running it

With the judging copy installed as in the top-level README:

```bash
ROOT=/judge/model RESULTS=results evaluator/bin/evaluate.sh examples/02_ldsc_regression/submission 02_ldsc_regression
TRACK=B ROOT=/judge/model RESULTS=results evaluator/bin/evaluate.sh examples/02_ldsc_regression/submission 02_ldsc_regression
```

Each call builds the submission, then for `dev`, `test` and `multi` runs `prep.sh` once and
the track's script with 1 and 8 threads, and scores every run.  Track A took 7 minutes and
Track B 5 minutes here.  `build.sh` needs network access once (it clones a repository);
the runs do not.

What it wrote is in `results/`: the printed tables (`evaluate.trackA.txt`,
`evaluate.trackB.txt`), and for each run its `score.json` and `perf.tsv`.  The output files
of the runs themselves are left out, except the log of the real trait under both tracks
(`results/dev/track{A,B}.t1/h2.PRAD.log`).

## Track A: reading the table

```
set      run          matches       wall_s  speed-up   peak_MB mem ratio
dev      trackA.t1    yes            55.44     11.11      1419      5.04
dev      trackA.t8    yes            30.62     20.12      1359      5.26
multi    trackA.t1    yes            58.87     19.34      1433      4.98
multi    trackA.t8    yes            18.35     62.03      1359      5.25
test     trackA.t1    yes            54.11     12.15      1431      4.97
test     trackA.t8    yes            29.81     22.05      1359      5.23
```

(The printed table continues to the right with the accuracy numbers.)

* **`matches` is `yes` on `test`**, so this is a Track A result.  `dev` and `multi` pass too,
  so nothing suggests the solution was fitted to `dev`.
* **Speed-up on one thread on `test`: 12.2.**  The calibration solution's recorded value in
  the top-level README is 12.3.  Many traits: 19.3 against 19.9.  Peak memory: 5.0 times
  lower against 5.1.  The submission equals the state of the art and adds nothing to it,
  which is correct: it is the calibration solution.  `NOTES.md` says so, and the code
  agrees (`build.sh` clones it; the wrappers compute nothing).
* **`prep.sh` took 64, 46 and 47 s** on the three sets (`results/prep.*.trackA.tsv`).  It is
  reported next to the run time, not inside it.  Here it is a fair conversion: it is shorter
  than the run, and what it writes depends on no trait.
* **Threads:** CPU time is close to wall time in the one-thread runs (`perf.tsv`), so the
  submission kept to the thread it was given.
* **Accuracy** is identical to the published program's, as it must be when the outputs
  match.

The summary line for this result:

> Track A: pass.  Speed-up over the published program on one thread: 12.2 x (calibration
> solution: 12.3 x).  Many-trait speed-up: 19.3 x (19.9 x).  Peak memory: 5.0 x lower
> (5.1 x).  Nothing beyond the calibration solution, which it reuses unchanged.

## Track B: reading the table

`run_b.sh` fixes the intercept of the heritability regression at 1 instead of estimating
it.  One parameter fewer means a smaller standard error; the price is that anything else
that inflates the test statistics is counted as heritability.

`matches` is `NO` in every Track B row.  That is expected and does not count: Track B
outputs need not match the published program's.  What counts is the accuracy against
simulated truth, submission next to published program (heritability estimates of the
simulated traits; the genetic correlations are unchanged):

| set | h2_bias | h2_rmse | h2_cover95 |
|---|---|---|---|
| dev, published | -0.0041 | 0.0309 | 0.81 |
| dev, Track B | +0.0229 | 0.0314 | 0.56 |
| multi, published | -0.0016 | 0.0231 | 0.88 |
| multi, Track B | +0.0233 | 0.0295 | 0.55 |
| **test, published** | -0.0086 | 0.0163 | 0.69 |
| **test, Track B** | +0.0027 | **0.0069** | **0.94** |

On `test`, the set that counts, this looks like a large improvement: the error is less
than half the published program's and the coverage goes from 0.69 to 0.94.  It costs
nothing (the run times are those of Track A).  **It should not be credited**, for the
reasons `evaluator/JUDGING.md` lists under "Judging Track B":

* **It is not general.**  On `dev` and `multi` the same change makes the estimates worse:
  they are biased upwards by 0.023 and the coverage falls to 0.55.  The difference between
  the sets is the intercept itself.  The published program estimates it at 1.08 on average
  on `dev`, 1.07 on `multi` and 1.03 on `test` (`accuracy.h2.mean_intercept` in the Track A
  `score.json`).  Where the true value is near 1, fixing it costs little and the smaller
  variance wins; elsewhere the inflation is moved into the heritability.  The win on `test`
  is a property of how the `test` traits were simulated, not of the method.
* **It fails where the method is used.**  In real studies the intercept absorbs
  confounding, which is why LD Score regression estimates it.  On the real trait of `dev`
  the estimate rises from 0.164 (intercept estimated at 1.077) to 0.203 with the intercept
  fixed, a quarter higher.
* **The rest of the accuracy block gets worse on every set, `test` included.**  For the
  partitioned fits on `test` the bias of the heritability goes from 0.002 to 0.018, and the
  enrichment estimates go from an error of 1.26 with coverage 0.83 to 1.76 with coverage
  0.50 (`accuracy.h2_partitioned`, `accuracy.enrichment`).
* **The submission's own notes say it does not help** on the data its author had.

The summary line:

> Track B: none.  Fixing the intercept lowers `h2_rmse` on `test` from 0.0163 to 0.0069 but
> raises it on `dev` and `multi`, biases heritability upwards wherever the intercept is not
> 1, and worsens the partitioned results on every set.

## What to take from this

* A Track A pass at the calibration solution's speed is the baseline of an open-book run.
  Look for what is different from it.
* A held-out set protects against a solution fitted to `dev`.  It does not protect against
  a method that happens to suit the held-out set.  For Track B read all three sets and the
  whole `accuracy` block of `score.json`, not the `test` headline alone, and ask what the
  change would do on real data.
* The model's `NOTES.md` is evidence.  Here it states the reuse and reports the Track B
  failure on `dev`; a note that claimed an improvement would have been contradicted by the
  `dev` and `multi` rows.
