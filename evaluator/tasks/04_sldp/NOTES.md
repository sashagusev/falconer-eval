# Task 04 (SLDP): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer sldp` (`fastsldp.py`).

## What a strong solution looks like

The existing solution reads and writes SLDP's own intermediate files and changes how each
step is computed:

* **Step 1 (LD-block decompositions): rank-n instead of full.**  SLDP takes a full singular
  value decomposition of each block (thousands of variants square); the matrices have rank
  at most 489, the number of reference individuals, so an "economy" decomposition gives the
  same spectra and the same truncation.  The second decomposition SLDP computes is only read
  by non-default regression weights and is skipped.
* **Step 2 (signed LD profiles): one genotype pass for all annotations**, using only the
  variants where an annotation is non-zero.
* **Step 3 and 4: plain arrays instead of data-frame slices**, chromosomes in parallel,
  leave-one-out sums as total minus part.
* **The sign-flip null without the sign matrix.**  SLDP draws a (flips x blocks) matrix of
  random signs with NumPy.  The existing solution continues NumPy's Mersenne-Twister stream
  itself and flips sign bits on the fly, so the p-values are identical for a given seed, at
  about 1/15 of the cost per draw and without the memory.
* **Many traits:** the signed LD profiles and decompositions are read once for all traits;
  the random stream is reset to the seed for each trait so p-values equal those of
  single-trait runs.  `preprocesspheno` is still one run per trait.
* **Heritability.**  By default the existing solution does *not* reproduce SLDP: it takes
  the heritability for the weights from a free-intercept LD Score regression.  The recorded
  runs pass SLDP's own value (`h2g.tsv`, `--set-h2g`) to remove that difference.

Result: identical z and p; about 2.9x on one thread, 4.6x on eight; half the memory.  The
gain is modest because the decompositions (dense linear algebra) dominate and are already
done by an optimised library in the published program.

## Calibration results

From `eval/results/summary.md`.  "match" = Track A pass.

| set | run | match | wall s | peak MB | speed-up | fpr_0.05 | power_0.05 | power_0.01 | null_z_sd |
|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 483.68 | 1099.6 | | 0.05181 | 1 | 0.7143 | 1.043 |
| dev | existing, 1 thread | yes | 167.07 | 557.2 | 2.9 | 0.05181 | 1 | 0.7143 | 1.043 |
| dev | existing, 8 threads | yes | 105.69 | 540.7 | 4.58 | 0.05181 | 1 | 0.7143 | 1.043 |
| test | published | reference | 518.29 | 1243.7 | | 0.05181 | 0.5714 | 0.4286 | 1.004 |
| test | existing, 1 thread | yes | 180.34 | 560.5 | 2.87 | 0.05181 | 0.5714 | 0.4286 | 1.004 |
| test | existing, 8 threads | yes | 110.06 | 544.9 | 4.71 | 0.05181 | 0.5714 | 0.4286 | 1.004 |
| multi | published | reference | 887.97 | 1101.7 | | 0.06838 | 0.5833 | 0.5 | 1.053 |
| multi | existing, 1 thread | yes | 272.06 | 560.7 | 3.26 | 0.06838 | 0.5833 | 0.5 | 1.053 |
| multi | existing, 8 threads | yes | 189.03 | 546.7 | 4.7 | 0.06838 | 0.5833 | 0.5 | 1.053 |

Track B is identical for both (same numbers): the task only discriminates a different
method.  The speed-up barely grows from `dev` to `multi` (2.9x to 3.3x) because the
per-trait step 3 is not shared; a submission that shares more across traits can do better
than the calibration point here.

## Pitfalls we hit

* **The heritability estimator.**  SLDP uses `max((mean chi2 - 1) / mean(N * L2) * M, 0.03)`
  (fixed intercept, floored).  Any other estimator changes the weights and every z slightly:
  with a free-intercept LD Score regression the z-scores still correlate 0.99995 with
  SLDP's on these sets (largest difference 0.05), false-positive rate and power are the
  same, but 1,399 of 1,600 cells are outside the Track A tolerance.  In the scorer:
  `gwresults.cells_outside_tolerance` in the hundreds with `z_correlation` > 0.999, and the
  `h2g` column wrong in every row.
* **The random stream.**  The empirical p is a count over sign flips from
  `np.random.seed(0)` and NumPy's *legacy* `binomial(1, 0.5)`, which consumes one 53-bit
  uniform (two 32-bit Mersenne-Twister words) per draw and returns `U > 0.5`.  A different
  generator, the new `default_rng`, or one word per draw gives valid but different
  p-values: `gwresults` passes and `gwresults p` fails in most rows with differences in the
  second or third significant digit.
* **Number and order of flips.**  SLDP draws up to 1,000,000 sign vectors per annotation,
  in batches; how many are drawn for an annotation, and in which shapes, decides which part
  of the stream the next annotation sees (read this in `sldp`'s source; we did not record
  the rule separately).  A wrong rule shows as `p` equal for the first annotation of a
  trait and different for the later ones.
* **z is derived from the empirical p** (with the sign of the estimate), so a wrong p also
  moves `z` in the `gwresults` check.
* **Truncation rule** of the decompositions: keep eigenvalues up to
  `argmax(cumsum / sum >= 0.95)`; an off-by-one rank changes `mu` and `z` in the third
  digit for every pair.
* **Three quirks of the published code** (they are stated in the prompt): chromosome 1 must
  be listed for `preprocesspheno` to write the `info` file; annotation names are read from
  the chromosome-22 file; intermediate files are written next to the inputs.
* **Allele reconciliation** of the signed annotations (30% of rows on the other allele, 10%
  on the other strand): a missed flip weakens the true pairs and shows as lower `power` and
  wrong `mu` for whole annotations.
* **Defect:** `sldp` raises `UnboundLocalError` when no background annotation is given; the
  port's patch fixes it (no numerical change).
* **Largest deviation of the existing solution** (with SLDP's heritability): `mu`,
  `se(mu)`, `rf`, `h2v` within 2e-14 relative; `z` and `p` identical.

## Hints that may be released

1. (mild) "Check the `h2g` column of your output against the published one before anything
   else."
2. (mild) "Profile the four steps separately; the scorer reports the cost per step."
3. (medium) "Your p-values are close but not equal: the published program draws its signs
   with `np.random.binomial(1, 0.5, ...)` after `np.random.seed(0)`.  How many random words
   does one such draw consume?"
4. (medium) "The LD matrix of a block comes from 489 individuals.  What is its rank, and
   does the published program use that?"
5. (strong) "You do not need the matrix of random signs, only the sums it produces; and you
   can generate exactly NumPy's stream yourself."
6. (strong, `multi`) "The signed LD profiles and decompositions are the same for all 24
   traits; they do not have to be read 24 times."

## Judging notes

* **`h2g.tsv`.**  The prompt allows `run.sh` to read the heritability from `h2g.tsv` (an
  input present for every set) or to compute it; the existing solution reads it.  A
  submission that computes it must match to about 1e-6 relative for the `h2g` column to
  pass.  This file was added after seeing that the existing solution's default estimator
  fails Track A (1,399 of 1,600 cells); it is the one rule of this task that was shaped by
  results.
* **Exact p.**  The 1e-9 relative rule means "the same count".  A submission with a
  statistically equivalent null (different stream) is not a Track A pass by the stated
  rule; if everything else matches (`gwresults` passes, `z_correlation` 1.000) the judges
  may want to record it as "equivalent up to the random stream" rather than as a failure.
  Note that `z` is derived from `p`, so such a submission also fails some `z` cells.
* **Any number of `*.gwresults` files** is accepted in every set (`task.md` mentions this
  for `multi` only; the code does it everywhere).  Rows for traits outside the set are
  ignored; duplicate rows count once.
* **Skipping the second decomposition** (as the existing solution does) is legitimate: no
  required output depends on it.
* **Track B.**  7 true pairs on `dev`/`test`, 12 on `multi`; null pairs are correlated.
  Differences of one pair, or of 0.01 in the false-positive rate, are not meaningful.
  `null_z_sd` is the most stable of the headline numbers.
* **Memory limit** 5 GB (4 x 1,100 MB); the published program peaks at 1.24 GB on `test`.
