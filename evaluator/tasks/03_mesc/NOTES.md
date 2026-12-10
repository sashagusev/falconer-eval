# Task 03 (MESC): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer mesc` (`fastmesc.py`).

## What a strong solution looks like

MESC's step 1 starts four programs and writes about ten files *per gene* (PLINK three
times, its GCTA binary once); step 2 is an LD Score regression with extra columns.

* **Step 1 in memory, no processes, no files.**  The existing solution does not emulate
  PLINK and GCTA digit for digit.  It uses one REML and one LASSO engine (shared with its
  TWAS weights tool, task 05): the cis kinship matrix is eigen-decomposed once per gene,
  after which the REML likelihood is a one-dimensional function that is cheap to evaluate;
  the LASSO is coordinate descent in C at the penalty PLINK would derive, with seeded
  random draws so that runs are reproducible.  The expression scores are then LD Scores
  with the squared, rescaled weights as annotations (the task 01 kernel).
* **Step 2 reproduces `--h2med` exactly** (same normal equations, jackknife from per-block
  cross-products).
* **It is a Track A solution for step 2 only.**  For step 1 it agrees statistically
  (cis-heritability correlation 0.999 with MESC's, `h2med` within 0.1 standard errors) but
  not digit for digit, by design.  An earlier version emulated GCTA and PLINK exactly
  (cis-heritabilities equal to 5 decimals for 97% of genes) and was replaced.
* **Many traits: nothing is shared.**  `--h2med` takes one trait per run and re-reads the LD
  Scores and expression scores each time.  On `multi` the existing solution is **slower**
  than MESC on one thread (0.91x) and only wins by running eight single-threaded traits at
  a time.  A submission that reads the reference files once for 200 traits should beat it
  easily: this is the one place in tasks 01-07 where the calibration point is weak.

## Calibration results

From `eval/results/summary.md`.  "match" = Track A pass (the `fixed.*` regressions only).

| set | run | match | wall s | peak MB | speed-up | h2med_rel_bias | h2med_rmse | prop_bias | prop_rmse |
|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 448.06 | 179.6 | | -0.4179 | 0.005006 | -0.04385 | 0.08214 |
| dev | existing, 1 thread | yes | 69.96 | 200.1 | 6.4 | -0.4249 | 0.005042 | -0.04581 | 0.08254 |
| dev | existing, 8 threads | yes | 59.65 | 213.2 | 7.51 | -0.4249 | 0.005042 | -0.04581 | 0.08254 |
| test | published | reference | 401.49 | 179.7 | | -0.3489 | 0.00428 | -0.0644 | 0.1732 |
| test | existing, 1 thread | yes | 70.03 | 204.7 | 5.73 | -0.3525 | 0.004265 | -0.0681 | 0.1709 |
| test | existing, 8 threads | yes | 59.29 | 206.2 | 6.77 | -0.3525 | 0.004265 | -0.0681 | 0.1709 |
| multi | published | reference | 251.1 | 162.0 | | -0.3581 | 0.005281 | -0.02664 | 0.1135 |
| multi | existing, 1 thread | yes | 277.25 | 146.7 | 0.91 | -0.3581 | 0.005281 | -0.02664 | 0.1135 |
| multi | existing, 8 threads | yes | 39.26 | 146.6 | 6.4 | -0.3581 | 0.005281 | -0.02664 | 0.1135 |

Track B on `dev`/`test` differs slightly between the two because each uses its own
expression scores; the differences (0.007 in relative bias) are noise.  On `multi` both use
the given expression scores, so Track B is identical.  The eight-thread peak memory on
`multi` is that of one of the parallel processes, not their sum.

## Pitfalls we hit

* **MESC does not reproduce its own step 1.**  PLINK chooses the LASSO penalty from
  permutations seeded by the clock; two MESC runs give LASSO weights that correlate 0.99999
  but are not equal.  In the scorer this is why step 1 is only in
  `own_expression_scores_vs_reference_informational` (correlations, not a pass flag).
* **The bundled `gcta_nr_robust` is not standard GCTA.**  It takes half Newton steps and
  stops up to about 1e-4 short of the REML optimum; its cis-heritability standard errors
  are 1/sqrt(2) of the conventional ones; it fails to converge for about 1% of genes, which
  MESC then drops.  Shows as `h2cis_max_abs_diff` of order 1e-3 to 1e-2, `h2cis_se` smaller
  than a correct implementation's by a factor 1.41, and `genes_submission` slightly larger
  than `genes_reference`.
* **Negative estimates.**  MESC keeps genes with estimated cis-heritability > 0 only; a
  constrained estimator reports 0 where GCTA reports a negative number (the scorer clips
  both at 0 before comparing).
* **Bin edges.**  Genes are split into five bins by quantiles of cis-heritability; a gene
  exactly on an edge can fall into the neighbouring bin depending on how the quantile is
  computed (old pandas in MESC).  One gene changing bin is visible in the `column_correlation`
  of that expression-score column on a chromosome with 247 genes (0.89-0.9997 across bins
  on the smallest chromosome in our genome-wide comparison).
* **File-name rule.**  In single-file mode MESC appends nothing; in the `-chr` forms it
  appends the chromosome after a `.` unless the prefix ends with one, which differs from
  LDSC's rule.  A wrong rule is a crash (missing file), not a wrong number.
* **Step 2 details** are those of task 02 (weights, jackknife blocks, merging), plus MESC's
  own handling of the expression-score columns; the regression is deterministic.  Largest
  deviation of the existing solution: `.all.h2med` / `.categories.h2med` within 1e-11
  absolute (1e-13 in the configuration of this task, without gene sets).
* **Defect not exercised here:** with `--gene-sets` MESC pairs genes and bins through the
  iteration order of a Python 2 set (effectively random).  Gene sets are not in the task.

## Hints that may be released

1. (mild) "Count how many processes the published program starts per gene and how long
   each takes."
2. (mild) "Step 1 of MESC is not reproducible between two runs of MESC itself.  Find out
   why before you try to match it digit for digit, and read how step 1 is scored."
3. (medium) "The two per-gene estimates of step 1 are a REML variance-component fit and a
   LASSO fit on a few hundred people and variants.  Both can be done in memory in
   milliseconds."
4. (medium) "For REML with one variance component, decompose the kinship matrix once; the
   likelihood then costs O(n) per evaluation."
5. (strong) "An expression score is an LD Score in which each variant's annotation value is
   its squared, rescaled eQTL weight, summed over the genes of a bin.  You already have an
   LD Score routine if you did task 01."
6. (strong, `multi`) "The LD Scores, weights, frequencies and expression scores are the same
   for all 200 traits."

## Judging notes

* **The scorer's `pass` covers step 2 only.**  A submission that skips step 1 (no
  `expscore.*` command, no `own.*` files) still gets `pass: true` and a large apparent
  speed-up, because most of the published time on `dev`/`test` is step 1.  Check by hand:
  `performance.steps` must contain `expscore`, `h2med.fixed` and `h2med.own`, the
  informational block must be populated, and `accuracy` must not be `null`.  The prompt says
  a submission without step 1 is incomplete.
* **Is step 1 "the same method"?**  Use the informational block.  The existing solution's
  values are the yardstick: cis-heritability correlation with MESC about 0.999,
  expression-score column correlations 0.98-0.99 (lower in a bin where one gene moved),
  `own_h2med_vs_reference.max_abs_diff_in_reference_se` around 0.1.  A submission far from
  these has changed the estimator and belongs in Track B.
* **Empty reference.**  If the reference directory lacks the `fixed.*` files the scorer
  compares nothing and reports `pass: true` (`files_compared: 0`).  Check `files_compared`
  (40 on `dev`/`test`, 400 on `multi`).
* **Track B is noisy and biased** (about -40% for every tool): only a clear change counts.
  A Track B submission may use its own expression scores; on `multi` Track B is computed
  from the given ones and therefore measures only a changed regression.
* **Loosened rules.**  Step 1 was made informational when it became clear that MESC cannot
  reproduce it and after the existing solution stopped emulating PLINK and GCTA; no numeric
  tolerance was changed.
* **Threads on `multi`.**  Running traits in parallel processes is allowed (the existing
  solution does it); memory then has to be judged as the sum over processes, which
  `timeit.py` does not report.
