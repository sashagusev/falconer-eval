# Task 10 (colocalisation): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's fine-mapping module (`falconer.coloc`,
`falconer.susie`).

## What a strong solution looks like

* **Most of the published program's time is fine-mapping, not colocalisation.**  In the
  recorded `multi` run its 943 s were 604 s of `runsusie` (64%), 180 s of `coloc.abf` (19%)
  and 154 s of `coloc.susie` (16%).  Everything in the notes of task 09 therefore applies:
  no p x p LD matrix when the panel has fewer individuals than the locus has variants, one
  matrix product per changed effect, the same prior-variance search compiled, tie-preserving
  products, all traits of a locus fitted together.
* **`runsusie` is not plain `susie_rss`.**  It calls `susie_rss(z, R, n = N, max_iter =
  100)` and repeats with 100 times the iterations until the fit has converged; the existing
  solution does the same for all traits at once and repeats only the traits that did not
  converge.
* **All credible-set pairs as one matrix product.**  `coloc.susie` loops over pairs of
  credible sets in R, building a data frame per pair.  The only pair-specific quantity is
  log sum over variants of exp(BF1 + BF2); for all pairs of all traits at once this is one
  matrix product of the stacked per-effect Bayes factors (after subtracting row maxima),
  with an exact fallback when two effects have no common support.  The posterior
  probabilities then follow from coloc's formulas, vectorised.
* **`coloc.abf` vectorised over the trait pairs** (closed form in the z-scores).

## Calibration results

From `eval/results/summary.md`.  Track B columns: fraction of truly shared pairs called H4,
of truly distinct pairs called H3, and of not-shared pairs called H4, for `coloc.abf` and
`coloc.susie`.

| set | run | match | wall s | peak MB | speed-up | abf shared H4 | abf distinct H3 | abf not-shared H4 | susie shared H4 | susie distinct H3 | susie not-shared H4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 250.05 | 3333.0 | | 0.3297 | 0.9663 | 0.0041 | 0.8571 | 0.9551 | 0.0286 |
| dev | existing, 1 thread | yes | 5.31 | 138.4 | 47.09 | same | | | | | |
| dev | existing, 8 threads | yes | 3.91 | 151.8 | 63.95 | same | | | | | |
| test | published | reference | 477.91 | 3539.1 | | 0.2282 | 0.9062 | 0.0033 | 0.7718 | 0.9018 | 0.0234 |
| test | existing, 1 thread | yes | 18.64 | 259.4 | 25.64 | same | | | | | |
| test | existing, 8 threads | yes | 9.72 | 266.1 | 49.17 | same | | | | | |
| multi | published | reference | 953.1 | 4372.3 | | 0.2902 | 0.95 | 0.0022 | 0.9012 | 0.9459 | 0.0074 |
| multi | existing, 1 thread | yes | 15.39 | 440.2 | 61.93 | same | | | | | |
| multi | existing, 8 threads | yes | 8.38 | 448.8 | 113.74 | same | | | | | |

The existing solution's Track B numbers are identical to coloc's on every set: it is a
Track A solution only.  Track B is open.

## Pitfalls we hit

* **Everything in the pitfalls of task 09** (the 1e-7 reproducibility of susieR's
  prior-variance search, ties between identical variants, 2.0.0 against CRAN defaults).
  Scorer: `<locus>.susie` `max_abs_diff`; the existing solution's largest difference over
  dev and test was 7.4e-9.
* **`runsusie`'s iteration rule** (`max_iter = 100`, then x100 until converged) differs from
  the `susie_rss` default of task 09.  A fit that needs more than 100 iterations but is cut
  off changes the credible sets.  Scorer: rows missing / extra in one locus's
  `coloc_susie` table.
* **Row keys are effect indices.**  `idx1`, `idx2` are the positions of the credible sets
  among the L = 10 single effects of each SuSiE fit (`sets$cs_index`), not 1, 2, 3 in order
  of appearance.  Scorer: `rows_missing` and `rows_extra` both non-zero with otherwise
  correct numbers.
* **`hit1` / `hit2` ties.**  The variant with the largest Bayes factor of an effect can be
  exactly tied between variants with identical genotypes.  Scorer: `lead_variants.equivalent`
  > 0 is a pass.
* **Different priors in the two calls**: `coloc.abf` uses p12 = 1e-5, `coloc.susie` uses
  p12 = 5e-6 (coloc's defaults).  Using one value for both shifts every PP of one file.
* **`coloc.susie` returns nothing for a trait pair in which either trait has no credible
  set**; such pairs have no rows and count as "not called" in Track B.
* **`nsnps`** is the number of variants in the comparison; it is compared like a number with
  tolerance 1e-6 / 1e-5, i.e. must be equal.

## Hints that may be released

1. (mild) Time the three parts of the published run on one locus: `coloc.abf`, `runsusie`,
   `coloc.susie`.  Where is the time?
2. (mild) Read `runsusie` in the coloc source: it is not `susie_rss` with default arguments.
3. (medium) Your work on task 09 applies to the largest part of this task unchanged.
4. (medium) For two fine-mapped traits, what does one pair of credible sets need beyond the
   two vectors of per-variant log Bayes factors?  Write the pair statistic for all pairs at
   once.
5. (strong) The pair statistic is log-sum-exp of (BF1 + BF2) over variants: for all pairs it
   is a matrix product of exponentiated, row-shifted Bayes-factor matrices; stack the
   effects of all traits and one product serves every trait pair.

## Judging notes

* The simulator of the loci is shipped to the model (`simulate_loci.R`, the same file as in
  task 09) with a shifted seed; see the judging notes of task 09 for the residual risk and
  how to regenerate the shipped loci.
* Nothing was loosened after seeing results.
* **Scorer gap 1:** `hit1` / `hit2` are compared only when the submission has both columns;
  a submission that omits them is not failed by the code, although the task requires them.
  Check by eye that the columns exist (`lead_variants.rows` > 0 in the score).
* **Scorer gap 2:** `compare_tables` treats an empty published table as a failure.  A locus
  in which no trait pair has two credible sets (a header-only `coloc_susie` file) would fail
  for any submission, including the published program scored against itself.  It does not
  occur in the recorded sets (the existing solution passes all of them), but would have to
  be judged by hand if a new set had such a locus.
* The `locus` column is ignored in Track A but used to join with the truth in Track B (the
  prompt says so).
* The group `t400` in `data/finemap/multi` belongs to task 09 only; `reference.sh` skips it
  by name and the prompt tells the model to do the same.  A submission that processes it
  anyway is not wrong (the scorer reads only the loci in `truth/multi/loci.tsv`), but pays
  for 79,800 extra pairs.
* Track B with a single method: the model is told to write the same calls into both files.
* `coloc.abf`'s low power for shared pairs (0.23-0.33) is the single-causal-variant
  assumption, not a defect of the run.
