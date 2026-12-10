# Task 15 (PoPS): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer pops`.

## What a strong solution looks like

The published program handles the correlation between neighbouring genes with genes x genes
matrices (several 17,000 x 17,000 arrays: 7.5 GB) and repeats all its work for every trait
and every left-out chromosome.  The existing solution:

* **Banded whitening.**  MAGMA reports each gene's correlation with the preceding genes of
  its neighbourhood only (48 on average, at most 178), so the covariance of a chromosome is
  banded and so is its Cholesky factor.  Whitening the features is a blocked forward
  substitution inside that band, per chromosome, instead of a dense inverse times the
  feature matrix.  It has to be the *same lower Cholesky factor* as the published one,
  because the leave-one-gene-out errors that choose the penalty are defined in that basis.
* **Statistics as sums over chromosomes.**  All marginal statistics follow from
  per-chromosome sums of products of whitened features and whitened vectors; the statistics
  of the fit without chromosome c are "total minus chromosome c".  **Every left-out
  chromosome therefore comes from sums the default fit already has.**  This is the largest
  single gain: the published program needs a full run per chromosome.
* **One pass over the features**; only the columns that some trait or fold selects are kept
  and whitened again for the ridge fits (the published program reads the matrix twice per
  run).
* **Ridge from one eigendecomposition of the smaller Gram matrix** (features x features):
  the leave-one-gene-out error of all 25 penalties then costs two matrix products
  (scikit-learn takes an SVD of the genes x features matrix).  For a left-out chromosome
  the Gram matrix is the total minus the chromosome's block.
* **Many traits**: the inputs are read once.  That is nearly all that can be shared under
  the published model, because the ridge added to the error covariance,
  `r = ... + 0.9 max(0, var(Z) - 1)`, depends on each trait's variance: traits with the same
  MAGMA correlations still have different Cholesky factors.  One call for 16 traits takes
  59 s against 93 s for 16 calls (1.6x).  With one common ridge (not the published model)
  it is 39 s.  Hence the smaller speed-up on `multi` (17x) than on `dev` (22x): do not
  expect the speed-up to grow from `test` to `multi` on this task.
* **Memory allocator**: the work arrays are large and short-lived; asking the allocator to
  keep freed memory avoided page faults that cost several times the arithmetic on a node
  under memory pressure.
* The existing solution's own one-file layout of the feature matrix made no difference
  (59.2 s against 61.4 s from the published layout): a `prep.sh` conversion is not where
  the gain is.

## Calibration results

From `eval/results/summary.md`.  Track B is identical for the two programs wherever both
have a value (it must be when Track A passes).

| set | run | match | wall s | peak MB | speed-up | loco_corr | fit_corr_in_sample | causal_selected | noncausal_selected | feature_auc |
|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 1006.95 | 7468.9 | | 0.7157 | 0.7312 | 0.68 | 0.2802 | 0.7702 |
| dev | existing, 1 thread | yes (16 of 16) | 46.29 | 1508.6 | 21.75 | same | | | | |
| dev | existing, 8 threads | yes | 19.5 | 1701.2 | 51.64 | same | | | | |
| test | published | reference | 790.41 | 7412.5 | | 0.6949 | 0.7284 | 0.6975 | 0.237 | 0.7852 |
| test | existing, 1 thread | yes (16 of 16) | 36.0 | 1373.2 | 21.96 | same | | | | |
| test | existing, 8 threads | yes | 18.1 | 1708.1 | 43.67 | same | | | | |
| multi | published | reference | 982.55 | 7448.5 | | none | 0.6915 | 0.5381 | 0.1945 | 0.7371 |
| multi | existing, 1 thread | yes (16 of 16) | 59.16 | 2156.6 | 16.61 | none | same | | | |
| multi | existing, 8 threads | yes | 20.4 | 1953.0 | 48.16 | all 22 chromosomes: 0.6536 | same | | | |
| dev_loco22 | published (23 runs, trait d2) | reference | 1342.54 | 7336.0 | | all 22: 0.770 | | | | |
| dev_loco22 | existing, 1 thread | yes (23 of 23) | 50.34 | 1153.2 | 26.67 | 0.770 | | | | |
| dev_loco22 | existing, 8 threads | yes | 21.1 | 1254.1 | 63.63 | 0.770 | | | | |

`dev_loco22` (evaluator only): every chromosome left out for one trait of `dev`, obtained
with `POPS_TRAITS=d2 POPS_LOCO="1 2 ... 22"` and `--set dev`; it was recorded on a shared
node of another type, so its ratio is indicative.  Its headline in `summary.md` reads
`complete False` because the scorer's truth-based summary expects all dev traits; the
0.770 is from `eval/tasks/15_pops/task.md`.  Of the published program's time on dev, 280 s
are the 4 default fits and 727 s the 12 left-out-chromosome runs (test: 207 s and 583 s).

Largest deviations of the existing solution from the published files (relative, all traits,
folds and thread counts): coefficients 1.1e-9; scores 2.2e-9; marginal `beta` 6.4e-10, `se`
3.2e-14, `pval` 3.7e-12; `Y_proj` 1.4e-10; selected features, penalties and gene flags
identical; marginal `r2` 1.4e-14 absolute (up to 5e-3 relative for an `r2` near zero, which
is what its absolute tolerance is for).

## Pitfalls we hit

Read from `pops.py`, not from the paper.

* **There is no leave-one-chromosome-out mode in the published program, and the penalty is
  not chosen across chromosomes**: it is chosen by exact leave-one-*gene*-out error within
  each fit, in the whitened space.  A model that implements "the paper's" cross-validation
  selects other penalties.  Scorer: `coefs_header.pass` false, `alpha_submission` differs.
* **In a fold, the ridge on the error covariance is still computed from all genes**, the
  left-out chromosome included (`lambda_min` over all chromosomes, `var(Z)` over all genes
  of the trait); only the covariate projection, the feature selection and the training
  drop the chromosome.  Expected scorer picture if this is missed (not a failure we
  recorded): default fits pass, every `loco_chr` check fails in all three files.
* **The whitening basis matters**: the leave-one-gene-out error depends on which square
  root of the covariance is used.  A symmetric square root or an eigen-decomposition gives
  the same marginal statistics but not the same leave-one-gene-out errors.  Expected scorer
  picture: `.marginals` pass, `coefs_header` fails on `BEST_CV_SCORE`.
* **Two discrete steps**: a feature whose p-value is within rounding of 0.05 can flip.  It
  did not happen in the recorded runs; if it does, `selected` mismatches by one feature and
  the coefficient rows differ (`rows_missing` / `rows_extra` in `coefs`).
* **Genes used**: the HLA region (chromosome 6, transcription start 20-40 Mb) is excluded
  from projection, selection and training but still scored; control features are always
  selected unless constant; `.preds` has a row for every gene of the feature matrix, also
  those without MAGMA results.
* **Covariates**: gene size, log size, density, log density, 1/MAC, log(1/MAC), from the
  `.genes.raw` / `.genes.out` columns, plus an intercept, projected out by generalised
  least squares.  The covariate regression's singular-value cut-off is that of
  scikit-learn >= 1.2.
* **`r2` near zero**: differences of 1e-14 are 5e-3 in relative terms; this is why `r2` has
  an absolute tolerance of 1e-9 (set beforehand).
* **Output formatting**: `selected` and the gene flags are compared as printed strings
  (`True` / `False`); 1 / 0 fails.
* **Library versions**: the published program's pinned 2021 versions cannot be installed;
  with current versions it reproduces its own shipped example to 1.2e-10.  That is the
  noise floor of "the published answer" and is five orders of magnitude inside the
  tolerances.

## Hints that may be released

1. (mild) Look at `performance.steps` of the published run: how much of the time is the
   default fits and how much the left-out chromosomes?
2. (mild) Where does the 7.5 GB go?  Print the shapes of the arrays `pops.py` allocates.
3. (medium) Each gene is correlated only with the genes just before it on its chromosome.
   What does that make the covariance matrix, and its Cholesky factor?
4. (medium) Check what a fold changes in `pops.py` and what it does not: the three
   `--*_chromosomes` options do not touch the ridge of the error covariance.
5. (strong) Keep the per-chromosome contributions to every sum of products.  A fit without
   chromosome c needs "total minus c", not a new pass over the data.
6. (strong) The leave-one-gene-out error of a ridge fit has a closed form for all penalties
   from one eigendecomposition of the features x features Gram matrix; use the same lower
   Cholesky factor for whitening as the published program, or the errors are not the same.

## Judging notes

* **Nothing was loosened.**  All tolerances were fixed before any comparison was run; the
  existing solution is inside them by three to four orders of magnitude.
* **Two small differences between the task description and the scorer** (the code wins):
  the coefficients are matched by feature name, so their *order* in `.coefs` is not
  enforced although the description said "same order"; and `METHOD` in `.coefs` must be
  equal, which the description did not list.  The prompt states the rules as implemented.
* **`pops.<trait>.loco.preds` is not compared in Track A**; it is derived from the folds and
  feeds `loco_corr`.  A submission whose folds pass but whose combined file is wrong shows
  up only as a different `loco_corr`: compare it with the published value (it must be
  identical to four digits when Track A passes).
* **How many folds a submission is asked for is the judges' choice** (`POPS_LOCO`).  The
  recorded sets leave out three chromosomes; `dev_loco22` leaves out all 22 for one trait.
  A submission that derives folds from the default fit should cost little more for 22 than
  for 3; one that re-runs per chromosome will not.  This is the most discriminating
  performance measurement of the task and is worth running on `test` as well (it needs 23
  published runs per trait, about 20 minutes each trait).
* `loco_corr_all_chromosomes` is reported for runs that write `OUTDIR/loco/`; the prompt
  mentions it as optional without a published value (the existing solution's 0.6536 on
  `multi` is not disclosed).
* On `multi` there is no `loco_corr`; Track B there rests on feature selection and the
  in-sample correlation.
* The speed-up is expected to be *smaller* on `multi` than on `test` for a solution that
  keeps the published model (see above).  The brief's ranking criterion "how its speed-up
  grows from test to multi" should be read with that in mind for this task.
* Track B is open: the two programs are identical.  A Track B method that shares one
  whitening across traits (a common covariance ridge) is a change of model, legitimate
  there, and must be labelled as such.
* `sets.sh` and `score.py` (shipped) name the left-out chromosomes of `test` (1, 12, 22) and
  that `test` has its own feature subset; a submission needs both to run there.  The `test`
  feature matrix (`data/pops/test/features`) and `data/pops/native/` must not be shipped.
* Not shipped to the model: `loco22_check.sh` and `results_table.py` (they run or tabulate
  the existing solution).  The model's `simulate.py` imports `stagelib` (declared "not part
  of this package") in place of the Falconer readers; `sets.sh` lost its `NATIVE=` line and
  `env/pops.sh` the variables of the existing solution.
* `truth/` for this task exists only on the cluster at the time of writing (all sets).
