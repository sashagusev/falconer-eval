# Task 02, example submission: notes

This is the worked example of the package, written by its authors.  It shows the form a
submission's notes should take; it is not a new solution.

## What was taken from where

* **Everything that computes** is Falconer's LD Score regression
  (https://github.com/sashagusev/falconer, `ldsc/fastldsc.py`, at the commit named in
  `build.sh`), unchanged.  `build.sh` fetches it and compiles its C kernel.
* **Our own:** the four wrapper scripts, and the choice of option for Track B.

## Track A (`run.sh`)

The same estimator as `ldsc.py`.  All traits of a kind are fitted in one process against
one in-memory copy of the reference files; `prep.sh` writes those files once as binary
arrays (LD Scores, weights, annotation overlap matrix; nothing that depends on a trait).

Measured by us on `dev` and `multi` with `score.py` (one 80-core node, nothing else
running; published times as recorded in `expected/`):

| set | threads | matches | wall s | speed-up | peak MB |
|---|---|---|---|---|---|
| dev | 1 | yes | 55.4 | 11.1 | 1419 |
| dev | 8 | yes | 30.6 | 20.1 | 1359 |
| multi | 1 | yes | 58.9 | 19.3 | 1433 |
| multi | 8 | yes | 18.4 | 62.0 | 1359 |

`prep.sh` took 46 to 64 s per set and is not in these times.

Differences from the published program's outputs: none that the scorer reports.  The
genetic-correlation table of `multi` (`rg.rg.tsv`) is written with more digits than
`ldsc.py` prints, which changes `rg_bias` there in the fourth significant digit.

## Track B (`run_b.sh`)

**Change:** the intercept of the heritability regressions is fixed at 1 instead of
estimated (`--intercept-h2 1`, an option `ldsc.py` has too).  Genetic correlations are
left as in Track A.

**Why it could help:** one parameter fewer, so a smaller standard error.  When nothing but
heritability inflates the test statistics, the true intercept is 1 and nothing is lost.

**What we measured:** it does not help on the data we have.

| set | h2_bias | h2_rmse | h2_cover95 |
|---|---|---|---|
| dev, published | -0.0041 | 0.0309 | 0.81 |
| dev, this | +0.0229 | 0.0314 | 0.56 |
| multi, published | -0.0016 | 0.0231 | 0.88 |
| multi, this | +0.0233 | 0.0295 | 0.55 |

The estimated intercepts of these traits average 1.08 (`dev`) and 1.07 (`multi`), so fixing
the intercept at 1 moves that inflation into the heritability.  On the real trait of `dev`
(prostate cancer) the estimate rises from 0.164 to 0.203.  We expect the change to help
only on data whose intercept is close to 1, and to bias the estimate upwards wherever
there is confounding.  Cost: the same as Track A.

## Not verified

We did not run anything on `test`.  Peak memory is what the timing wrapper reports: the
largest single process, not the sum over worker processes.
