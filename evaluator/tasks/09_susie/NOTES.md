# Task 09 (SuSiE fine-mapping): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's fine-mapping module (`falconer.susie`,
`finemap.py`).

## What a strong solution looks like

The existing solution shares no code with susieR and reproduces its PIPs to 1.4e-8.

* **Never form the LD matrix when the panel has fewer individuals than the locus has
  variants.**  The standardised genotypes X are a factor of the LD matrix (R = X'X), so
  "R times a vector" is computed as X'(X v).  This removes the published run's `ld` step
  and most of its memory (3.2 GB to 0.15 GB on `dev`).  susieR itself accepts genotypes
  (`susie_rss(z, X = X, n = N)`); the reference uses the standard `R` call.
* **One matrix product per effect that changed, none for null effects.**  susieR does
  3L + 1 products of the p x p matrix per iteration (remove an effect, add it back, and
  L + 1 for the objective).  Caching "R times each effect" turns removal into a subtraction
  and the objective into O(Lp) arithmetic.
* **The same prior-variance search, compiled.**  susieR uses R's `optim(method = "Brent")`
  on [-30, 15]; the existing solution ports R's own Brent minimiser with the same tolerance
  so that the search visits the same points, and evaluates the objective in one vectorised
  pass (with standardised predictors every variant has the same variance, so no per-variant
  logarithm is needed).
* **The LD matrix is used in place**: scaling is applied to vectors, not to copies of the
  matrix (susieR holds 4-5 p x p temporaries at peak).
* **Credible-set purity without copying, with early exit** for sets that will be discarded.
* **Tie-preserving products**: every element of "R times v" is accumulated in one fixed
  order, so variants with identical genotypes get bit-identical posterior weights and
  results do not depend on the thread count or the BLAS.
* **Many traits in lock-step** (`multi`): the genotypes are read and standardised once; at
  each (iteration, effect) step the single-effect regressions of all traits run in parallel
  and the products of all traits whose effect changed are computed in the same pass over
  the genotype factor.

## Calibration results

From `eval/results/summary.md`.  The published total includes its `ld` step.

| set | run | match | wall s | peak MB | speed-up | cs_coverage | cs_power | pip50_power | cs_mean_size | pip_calibration_error | pip90_false_discoveries |
|---|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 213.39 | 3246.4 | | 0.939 | 0.896 | 0.237 | 39.94 | 0.0245 | 0.0303 |
| dev | existing, 1 thread | yes | 6.29 | 145.9 | 33.93 | 0.939 | 0.896 | 0.237 | 39.94 | 0.0245 | 0.0303 |
| dev | existing, 8 threads | yes | 5.13 | 155.3 | 41.6 | same | | | | | |
| test | published | reference | 477.81 | 3138.0 | | 0.8806 | 0.8618 | 0.3527 | 14.29 | 0.0634 | 0.1364 |
| test | existing, 1 thread | yes | 20.55 | 260.4 | 23.25 | 0.8806 | 0.8618 | 0.3527 | 14.29 | 0.0634 | 0.1364 |
| test | existing, 8 threads | yes | 12.15 | 267.8 | 39.33 | same | | | | | |
| multi | published | reference | 1015.13 | 3085.5 | | 0.9461 | 0.9024 | 0.4164 | 15 | 0.0259 | 0.0259 |
| multi | existing, 1 thread | yes | 31.44 | 520.9 | 32.29 | 0.9452 | 0.9016 | 0.4164 | 15 | 0.0259 | 0.0259 |
| multi | existing, 8 threads | yes | 15.93 | 517.8 | 63.72 | 0.9452 | 0.9016 | 0.4164 | 15 | 0.0259 | 0.0259 |

On `multi` the existing solution passes Track A and still differs from susieR in two Track B
numbers in the fourth digit: its credible sets are *equivalent*, not identical, in a few
fits (it lists a different member of a group of identical variants), and a causal variant
counts only as itself.  This is expected and not a defect of either program.

The `test` numbers are visibly worse than `dev` (coverage 0.88, 14% false discoveries at
PIP >= 0.9) because `test` contains the `refpanel` group, where the LD panel is a random
half of the individuals that generated the z-scores.  That is where a Track B method can
gain; see `accuracy.by_group`.

## Pitfalls we hit

* **susieR's own reproducibility is about 1e-7.**  Its prior variance comes from Brent's
  method with tolerance sqrt(machine epsilon) = 1.5e-8 on a flat objective; the stopping
  point moves by about 1e-7 when the inputs change in the 16th digit (another BLAS, another
  summation order).  Scorer: `max_abs_diff` of the PIP tables around 1e-8 to 1e-7 is the
  floor; an implementation with a different optimiser (golden section, EM, Newton) lands
  near 1e-6 to 1e-4 and may fail the 1e-5 limit on a few variants.
* **Ties between variants with identical genotypes.**  A 95% credible set whose boundary
  falls inside such a group lists *some* of its members; in susieR which ones depends on
  BLAS rounding.  Scorer: `equivalent` > 0 with `different` = 0 is a pass.
* **The convergence test** is "ELBO increased by less than 1e-4", and susieR only stops when
  the last difference is non-negative; once a fit has stopped changing that difference is
  rounding noise of either sign, so one of two correct implementations occasionally runs one
  more iteration, with unchanged estimates.  Not visible in the scorer (iterations are not
  compared).
* **Defaults differ between susieR 2.0.0 and the CRAN 0.14.x releases** (iteration limit,
  tolerance, purity computed on a sample of variants in 0.14).  A model working from the
  paper or from the CRAN documentation gets credible-set purity and occasionally the number
  of sets wrong.  Scorer: `different` fits, or `credible_sets.max_abs_diff` near 1e-2.
* The next three are details of susieR that a new implementation has to get right; they are
  from our reading of susieR, not failures recorded in the scorer output.
  * `susie_rss` with `n` given rescales the z-scores (by sqrt((n - 1) / (z^2 + n - 2)) in the
    releases we read; check the 2.0.0 source) and works with `XtX = (n - 1) R`.  Leaving
    this out would show as many PIP cells outside tolerance at the strongest variants.
  * Null effects: the prior variance of an effect is set to zero when the optimum does not
    beat the null (`check_null_threshold`); this decides how many of the 10 effects exist
    and therefore the number of credible sets.
  * Purity is the minimum / mean / median absolute correlation over the pairs of a set; a
    set is kept when the minimum is at least 0.5.

## Hints that may be released

1. (mild) Time the published run's two steps separately.  Which is larger on a
   5,000-variant locus, and what is the peak memory due to?
2. (mild) Count how many times susieR multiplies the LD matrix by a vector per iteration,
   and for which of the 10 effects the result was already known.
3. (medium) To match PIPs to 1e-5 you need the same prior-variance optimum; read which
   optimiser, interval and tolerance susieR uses rather than writing your own.
4. (medium) If your credible sets differ only by variants in perfect LD, look at how ties in
   the posterior weights are ordered; make your matrix-vector product give identical
   results for identical rows.
5. (strong) The LD matrix is X'X for the standardised panel genotypes X, and the panel has
   far fewer individuals than a locus has variants.  You never need the p x p matrix.
6. (strong) For many traits at a locus, advance all traits together: one pass over the
   genotypes can serve every trait whose effect changed in that step.

## Judging notes

* Nothing was loosened after seeing results.  The 1e-5 tolerances were chosen with the
  existing solution's maximum difference (1.4e-8 over the 224 fits of dev and test) and
  susieR's own reproducibility (1e-7) in view, to leave room for an independent
  implementation.
* A submission that fails only by a handful of PIP cells between 1e-5 and 1e-4, with all
  credible sets identical or equivalent, almost certainly uses a different one-dimensional
  optimiser.  By the rules it is not a Track A pass; say so, and note that the result is
  scientifically indistinguishable.
* The scorer needs `truth/<set>/ldclass.tsv.gz` for Track A (the classes of identical
  variants); it is therefore shipped to the model for `dev` and `multi`.  It contains no
  information about causal variants.
* Track B: `causal.tsv` is given to the model for `dev` and `multi`.  Check that a Track B
  submission is not tuned to it (rule 1), e.g. by its behaviour on the `refpanel` and
  `n3000` groups of `test`, which have no counterpart in `dev`.  The prompt tells the model
  in one sentence that such groups exist.
* Performance: compare totals.  `steps.susie.speedup_vs_reference` (LD handed to susieR for
  free) is informational.
* **The simulator is shipped to the model** (`simulate_loci.R` in the task directories of 09
  and 10, added 2026-12-10): the simulation of `finemap/sim/simulate_loci.R` and the export
  step of `eval/setup/stage_finemap.sh` of the Falconer repository in one script without
  the Falconer R package.  The model's copy adds a constant to the seed (`SEED_SHIFT`,
  1000003), so that an ordinary seed cannot repeat a shipped or held-out locus.  This
  matters because the panel of chromosome 16 is in the public bundle (task 01 needs it) and
  the `insample` loci of `test` were made from it.  To regenerate shipped loci give the
  original seed minus the shift; checked for all of `dev` (68 files identical, data and
  truth of both tasks):
  `--bfile 1000G.EUR.QC.6 --seed -999997 --n-loci 6 --prefix chr6`, then
  `--bfile 1000G.EUR.QC.11 --seed -999992 --n-loci 6 --prefix chr11 --append 1`.
  Original seeds of the other sets are in `eval/setup/stage_finemap.sh` of that repository.
  Under the open-book rules the `test` loci can be downloaded anyway; the shift only
  keeps a model from making them by accident.
  Residual risk: a model that removes the shift and guesses the original seed of
  chromosome 16 would obtain 6 of the 16 `test` loci.  The `refpanel` loci (chromosome 3)
  and half of the `n3000` loci (chromosome 6) cannot be regenerated from the public bundle;
  if a Track B result is much better on the `insample` group of `test` than on `refpanel`
  (`accuracy.by_group`), look at what the submission was developed on.
