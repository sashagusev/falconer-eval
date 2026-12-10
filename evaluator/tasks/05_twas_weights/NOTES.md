# Task 05 (TWAS weights): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `fasttwas weights` (a frozen copy from
before the suite was renamed).

## What a strong solution looks like

**The existing solution does not pass Track A on this task, by design.**  It is a Track B
solution: the same four models at the same accuracy, not FUSION's digits.  Two generations
exist:

* **Current engine (what was recorded).**  All genes of a batch in one process, no helper
  programs and no files.  One eigen-decomposition of the gene's kinship matrix serves both
  the heritability test and BLUP; one coordinate-descent solver with one penalty grid and
  nested folds serves lasso and elastic net.  Input is one expression matrix plus
  genotypes by chromosome instead of one fileset per gene.  12-19x on one thread, 61-128x
  on eight.
* **Earlier exact engine (removed from the suite; git history, commit `733a61d`).**  It
  reproduced FUSION's numbers by porting each helper: PLINK's lasso loop, glmnet's
  coordinate descent and path, R's random-number generator and `sample()`, the iteration of
  the bundled GCTA binary, GEMMA's BLUP in closed form.  It was 3-25x faster than FUSION
  and matched: `top1` bit-identical, `enet` within 2e-13, cross-validated R2 within 1e-15,
  `hsq` equal as printed, BLUP equal in the 7 digits GEMMA prints.  This shows Track A is
  attainable, at considerable effort.

A strong Track A submission therefore looks like the exact engine: in-memory, per gene one
decoding of the genotypes, folds as index arrays, and faithful ports of four small
numerical routines.

## Calibration results

From `eval/results/summary.md`.  "match" = Track A pass; the existing solution fails it on
every set (0 of 1 batch checks on `dev` and `multi`, 0 of 2 on `test`).

| set | run | match | wall s | peak MB | speed-up | r2_best | genes with weights | r2_top1 | r2_lasso | r2_enet | r2_blup |
|---|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 385.49 | 274.4 | | 0.6728 | 29/36 | 0.7377 | 0.8528 | 0.8124 | 0.6172 |
| dev | existing, 1 thread | NO | 28.27 | 124.2 | 13.64 | 0.6698 | 28/36 | 0.7284 | 0.8553 | 0.8382 | 0.6623 |
| dev | existing, 8 threads | NO | 5.59 | 102.6 | 68.96 | 0.6698 | 28/36 | 0.7284 | 0.8553 | 0.8382 | 0.6623 |
| test | published | reference | 429.97 | 271.5 | | 0.6041 | 37/52 | 0.7082 | 0.8169 | 0.8221 | 0.5803 |
| test | existing, 1 thread | NO | 35.51 | 121.3 | 12.11 | 0.5997 | 37/52 | 0.7082 | 0.8169 | 0.7962 | 0.5874 |
| test | existing, 8 threads | NO | 7.03 | 105.6 | 61.16 | 0.5997 | 37/52 | 0.7082 | 0.8169 | 0.7962 | 0.5874 |
| multi | published | reference | 1365.91 | 269.7 | | 0.6843 | 89/112 | 0.6537 | 0.8423 | 0.8316 | 0.6221 |
| multi | existing, 1 thread | NO | 72.74 | 156.9 | 18.78 | 0.6864 | 89/112 | 0.6537 | 0.8425 | 0.8235 | 0.6297 |
| multi | existing, 8 threads | NO | 10.67 | 134.9 | 128.01 | 0.6864 | 89/112 | 0.6537 | 0.8425 | 0.8235 | 0.6297 |

On Track B the two are level (`r2_best` within 0.005 either way).  Per gene: FUSION 9.6 s
on `d1`, 11.4 s on `m1`; existing solution 0.71 s and 0.61 s on one thread.  The one-thread
gain grows only moderately with the batch (genes are independent; fixed start-up is spread
over more genes); the eight-thread gain grows because a larger batch keeps all workers
busy.

## Pitfalls we hit

All from `twas/README.md` ("Equivalence", "Findings about the original tools").

* **Cross-validation folds come from R's random stream**: `set.seed(1); sample(N)` for
  FUSION's folds, and `cv.glmnet` then draws its own internal folds from the same stream.
  Needs R's Mersenne-Twister seeding and `sample()` (rejection sampling in current R).
  Wrong folds: every `cv_r2_*` off in the second decimal (`cv_r2_outside_tolerance` =
  nearly all genes) and `enet` weights fail (cv.glmnet picks another penalty).
* **glmnet's elastic net** stops at a loose tolerance, so its coefficients are those of
  *its* sequence of passes (covariance mode below 500 variants, naive mode with the strong
  rule above; warm starts; each fold fits its own penalty sequence; predictions are
  interpolated to the master sequence; `lambda.min` is the largest penalty at the minimum).
  A converged solver gives weights that correlate about 0.997 and fail the 1e-3 rule
  (`enet.genes_outside_weight_tolerance` = most genes, `min_weight_correlation` > 0.99).
* **PLINK re-codes alleles**: without `--keep-allele-order` every fileset is rewritten with
  A1 = minor allele, so FUSION's weights are per PLINK's A1.  The scorer aligns signs by
  `A1`, so either convention passes, but `A1`/`A2` must be consistent with the weights.
* **Numbers pass through text files**: the models see the phenotype with 6 significant
  digits (PLINK's `.fam`, round-half-to-even), lasso effects have 6 and GEMMA effects 7
  digits, heritability 6 decimals.  Full precision changes weights in the 6th digit, inside
  the tolerance.
* **Bundled GCTA (`gcta_nr_robust`)**: half Newton steps, stops up to 1e-4 short of the REML
  optimum (covered by the 0.001 tolerance on `hsq`); standard error is 1/sqrt(2) of the
  asymptotic one (`hsq_se` not compared); its LRT P-value is `0.5 * (1 - cdf)`.  The gate
  uses that P-value; genes with P between 0.005 and 0.02 may fall either side.  The kinship
  matrix must be standardised as PLINK's `--make-grm-bin` does (by allele frequency); the
  existing solution's current engine standardises by the sample variance and its `hsq`
  differs in the third decimal: `hsq.outside_tolerance` > 0.
* **BLUP is on another scale**: GEMMA `-bslmm 2` estimates per-allele effects of centred,
  unscaled genotypes, and FUSION applies them to standardised genotypes like the other
  models.  A BLUP fitted on standardised genotypes (statistically more sensible, and what
  the existing solution does) fails `blup` in every gene, with high weight correlation.
* **Cross-validation of lasso and BLUP uses sign-flipped weights at some variants**: each
  training fold is written with `plink --keep --make-bed`, which swaps A1/A2 where the
  minor allele differs in the fold, and the effects are matched back by name only.  This
  lowers BLUP's cross-validated R2 in essentially every gene (0.001 on average, up to
  0.02).  A correct implementation fails `blup.cv_r2_outside_tolerance` for a good share
  of the genes while its BLUP weights pass.
* **The lasso is not reproducible**: PLINK sets the minimum penalty from 1,000 random
  phenotypes with an unseeded generator.  Two runs of `reference.sh`: every other output
  identical, lasso weights different in 56 of 67 genes, by up to 2.6% of the largest
  weight, correlation >= 0.999.  Reported under `lasso` with `counts_for_track_A: false`.
* **`top1`** is the vector of marginal Z-scores (all variants), computed in R with
  `scale()`, which accumulates in 80-bit precision; double precision is within 1e-15.
* **GEMMA writes to `./output/`** (FUSION issue #19); the reference uses a wrapper.
* **`--covar`** makes FUSION write `<pheno>.resid` next to the phenotype file, hence the
  copy in `reference.sh`.

## Hints that may be released

1. (mild) "Run the scorer on a second run of `reference.sh` to see which outputs of the
   published program are reproducible and which are not."
2. (mild) "Count the processes and temporary files the published program creates per gene."
3. (medium) "Your cross-validated R2 is off for every model: the folds are drawn with R's
   random-number generator after `set.seed(1)`; so are `cv.glmnet`'s internal folds, from
   the same stream."
4. (medium) "Your `hsq` is off in the third decimal: check how the kinship matrix is
   standardised (PLINK `--make-grm-bin`), and note that the bundled GCTA does not run to
   the optimum."
5. (strong) "glmnet stops early, so only its own sequence of coordinate-descent passes
   reproduces its coefficients: same mode, same penalty sequence, same warm starts, same
   stopping rule."
6. (strong) "Your BLUP weights match but their cross-validated R2 does not: look at which
   allele PLINK calls A1 in each training fold, and at the scale of the genotypes GEMMA's
   effects refer to."

## Judging notes

* **Expect Track B submissions.**  Track A here is the hardest of tasks 01-07 (four external
  programs to mirror, two of them with defects).  A submission with level accuracy and a
  large speed-up that fails Track A is what the existing solution is; under the brief it is
  a Track B result and must improve the headline metric, or at least not lose
  (`r2_best` within noise) while being much faster.  The brief ranks Track B by headline
  metrics; how to credit "same accuracy, 14x faster, not digit-equivalent" is a decision
  for the judges and should be made before looking at submissions.
* **Partial Track A** is informative: the scorer reports gate, `hsq`, `top1`, `enet`,
  `blup` separately.  `top1` and the gate are easy; `enet` requires the R stream and
  glmnet's path; `blup` cross-validation requires reproducing a defect.  Brief rule 4 lets a
  submission argue that the BLUP cross-validation of FUSION is wrong instead of
  reproducing it; that argument is correct (see the pitfall above) and should be accepted
  for `cv_r2_blup` if the BLUP weights themselves pass.
* **Rules shaped by results.**  (1) The lasso was made informational after two reference
  runs disagreed in 56 of 67 genes.  (2) The gate band 0.005-0.02 exists because the gate
  P-value comes from a GCTA binary that stops early; on `dev` FUSION gives weights to 29 of
  the 36 heritable genes and the existing solution to 28 (whether the band was set before
  or after seeing such cases is not recorded).  (3) `hsq_se`
  is not compared (factor 1/sqrt(2)).  (4) The tolerances 1e-3 (weights, relative to the
  largest) and 0.001 (`hsq`, cross-validated R2) were set from the text-file precision of
  the tool chain, not tuned to the existing solution, which fails them anyway.
* **`hsq` is compared for all genes with a published value**, including genes that fail the
  gate (`task.md` does not say so; the code does).
* **Track B small print.**  `r2_best` uses the model with the best cross-validated R2 *as
  reported by the submission*: a submission that reports inflated cross-validation numbers
  only hurts itself if it then picks worse models, but check that `cv_r2_*` are honest
  out-of-fold values.  Per-model means are over genes with weights only, so a submission
  that gives weights to fewer, easier genes shows higher per-model means: read `r2_best`
  and `genes_with_weights` together.  `null_genes_given_weights` should stay near the
  published program's.
* **Helpers shipped to the model.**  The scorer needs a PLINK reader and `collect.py` a
  reader of R's `.RDat` files; both were taken from the existing solution's source and
  shipped under neutral names (`plinkbed.py`, `rdata.py`, `bedwrite.py`).  They are generic
  file readers, but `rdata.py` does show that weight files can be read without R.
* **Truth files** for this task (`truth/<set>/<batch>.genes.tsv`,
  `<batch>.truth_beta.tsv.gz`) were not in the local copy when this package was prepared;
  they have to be added from the cluster (`dev`, `multi` for the model; `test` here).
