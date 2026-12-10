# Task 12 (summary-statistics imputation): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer impute`.

## The story of this task (read first)

The existing solution **fails Track A on every set, by design** ("0 of 5 checks" on dev).
It implements the same estimator as RAISS (conditional mean of a multivariate normal, with
RAISS's ridge, eigenvalue threshold, windows and quality filter as defaults) but not RAISS's
LD: RAISS's own tooling keeps only pairs of variants with r2 > 0.4 within 50 variants / 3 Mb
and within its LD blocks, and sets every other correlation to zero.  The existing solution
uses the full LD of each window, computed from the panel's genotypes.  Consequences:

* it imputes about four times as many of the hidden variants at the same quality threshold
  (74-79% against 17-18%), so the "same set of imputed variants" check fails at once;
* on the variants both programs impute, its conditional means differ from RAISS's by more
  than the tolerance, and they are slightly *more* accurate (correlation with the hidden Z
  0.970-0.979 against 0.967-0.972);
* its slope is closer to 1 (1.01-1.02 against 0.95-0.98).

RAISS could not be installed where the existing solution was developed, so its exact
behaviour (how the eigenvalue threshold is scaled, block handling, final rescaling) was
never matched.  **There is therefore no existing Track A solution for this task**: Track A
is defined by `score.py` on RAISS's actual output, truncation included, and a model that
passes it has done something we have not.  The existing solution is a Track B calibration
point (and a 26-34x speed calibration for the estimator), not a Track A one.

Because nobody has passed Track A here, the tolerances (0.02 on the conditional mean, 0.01
on R2) have never been exercised by an independent correct implementation.  If a submission
reproduces RAISS's truncated LD and still misses by a little, judge by hand (see below).

## What a strong solution looks like

For Track B and speed (the existing solution):

* **No stored LD.**  With standardised panel genotypes X (variants x people), the LD is
  X X' / (n - 1); every quantity needed is a product with X.  RAISS's precomputed LD files
  are large and slow to read back.
* **The smaller of two equivalent matrices.**  The decomposition of the measured-measured LD
  is taken from the (measured variants)^2 matrix when few variants are measured, and from
  the (people)^2 matrix otherwise (same non-zero eigenvalues): with a 489-person panel the
  latter is tiny.
* **Everything in the eigenbasis, so traits are almost free.**  Neither the projection nor
  the regularised inverse depends on the Z-scores; for T traits measured at the same
  variants the cost is two matrix products.
* **Traits grouped by what they measured.**  Within a window, traits with the same set of
  measured variants share the decomposition; the genotypes are decoded once per window for
  all groups.  On `multi` the 16 studies are measured at different variants, so only
  genotype decoding and the window's cross-product are shared: 45.1 s in one call against
  80.8 s as sixteen calls (1.8x).
* **Full LD of the window** is what raises coverage from 18% to 74-79% (see above).

For Track A (nobody has done it): reproduce RAISS's LD truncation exactly (PLINK `--r` with
`--ld-window 50 --ld-window-kb 3000 --ld-window-r2 0.4` per LD block of RAISS's region file,
PLINK's rounding of the printed r included), RAISS's window / buffer logic, its
pseudo-inverse with the eigenvalue threshold, and its output filter, while avoiding PLINK's
text output and RAISS's per-window pandas work.

## Calibration results

From `eval/results/summary.md`.  "existing" fails Track A by design.

| set | run | match | wall s | peak MB | speed-up | coverage | correlation | rmse | slope | r2_calibration_error |
|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 427.89 | 1910.7 | | 0.1776 | 0.9684 | 0.4492 | 0.9491 | 0.0561 |
| dev | existing, 1 thread | NO (0 of 5) | 16.64 | 250.5 | 25.71 | 0.7364 | 0.9526 | 0.4741 | 1.008 | 0.0511 |
| dev | existing, 8 threads | NO (0 of 5) | 8.95 | 188.3 | 47.81 | same | | | | |
| test | published | reference | 1620.52 | 3262.4 | | 0.1782 | 0.9673 | 0.3489 | 0.9557 | 0.0576 |
| test | existing, 1 thread | NO (0 of 3) | 47.81 | 497.0 | 33.9 | 0.7905 | 0.9376 | 0.4413 | 1.009 | 0.0277 |
| test | existing, 8 threads | NO (0 of 3) | 25.24 | 422.4 | 64.2 | same | | | | |
| multi | published | reference | 1268.92 | 1910.6 | | 0.1693 | 0.9717 | 0.4107 | 0.983 | 0.0515 |
| multi | existing, 1 thread | NO (0 of 16) | 45.14 | 356.2 | 28.11 | 0.7256 | 0.9534 | 0.4679 | 1.018 | 0.0503 |
| multi | existing, 8 threads | NO (0 of 16) | 26.15 | 323.7 | 48.52 | same | | | | |

How to read the Track B columns: the existing solution's pooled `correlation` and `rmse` are
*worse* than RAISS's because it imputes four times as many variants and the additional ones
are harder.  On the variants both impute (`accuracy.on_snps_imputed_by_both`) it is better:
0.979 / 0.970 / 0.979 against 0.968 / 0.967 / 0.972 on dev / test / multi.  Coverage and
accuracy must be read together, as the prompt says.

RAISS's time includes computing its LD files (24 s for chromosome 22).

## Pitfalls we hit

* **RAISS truncates its LD** (r2 > 0.4, 50 variants, 3 Mb, within LD blocks).  This is in
  RAISS's LD-generation routine, not in its paper's formula.  An implementation of the
  formula with full LD fails Track A the way the existing solution does.  Scorer:
  `imputed_submission` several times `imputed_reference`; `in_both` equal to
  `imputed_reference`; `max_abs_diff_mean` well above 0.02.
* **R2 convention.**  RAISS reports `imputation_R2` and rescales Z by the square root of
  `imputation_R2 + ridge`; the task's `R2` column is that sum (clipped to [0, 1], 4
  decimals), so that `Z x sqrt(R2)` is the conditional mean.  A submission that writes
  RAISS's raw `imputation_R2` is off by exactly 0.1 in every R2.  Scorer:
  `max_abs_diff_r2` = 0.1.
* **Alleles.**  The studies' files carry their own alleles; the outputs must be in the
  panel's orientation, and Track A does not re-align.  Scorer: `max_abs_diff_mean` of the
  size of 2|Z| on some variants while most agree.
* **Strand-ambiguous variants and variants not in the panel** are dropped before RAISS sees
  the data (`raiss_io.py prep`, untimed for RAISS).  A submission has to do the same
  filtering inside its timed command.
* **RAISS writes no sample size for imputed variants**; the reference output has `NA` in
  `N`.  Not scored.
* **Truth exists only for variants a study reported** (20% of them were hidden), so Track B
  says nothing about the panel's other variants.

## Hints that may be released

1. (mild) Read RAISS's LD-generation routine, not only the imputation formula: what exactly
   is in the LD matrices it reads back?
2. (mild) Split the published run's time into the LD step and the per-trait runs, and the
   per-trait run into reading LD, linear algebra and writing.
3. (medium) The `R2` column of the expected output is not RAISS's `imputation_R2`; see
   `raiss_io.py collect`.
4. (medium) Which parts of a window's computation depend on the Z-scores, and which only on
   the set of measured variants?
5. (strong, Track B) The panel has 489 people.  The LD of a window is a product of the
   genotype matrix with itself; the decomposition you need can be taken from a matrix whose
   size is the number of people, and no LD has to be stored.
6. (strong, Track B) Compare what RAISS can impute with truncated block-wise LD against the
   full LD of the window at the same quality threshold.

## Judging notes

* **Track A has no existing passing solution** (see the story above).  A failure here is the
  expected outcome and is not, by itself, evidence of a weak submission; a pass is evidence
  of a careful reading of RAISS.
* **Not loosened, but never exercised:** tolerances 0.02 (conditional mean) and 0.01 (R2)
  were set with the task and have not been tested by an independent implementation of
  RAISS's truncated LD.  PLINK prints r with limited digits and RAISS inverts with a
  thresholded pseudo-inverse, so a correct re-implementation could plausibly miss 0.02 on a
  few variants near the eigenvalue threshold.  If a submission has the identical set of
  imputed variants and a handful of cells outside tolerance, judge by hand: look at
  `max_abs_diff_mean`, at how many variants exceed it, and at the model's explanation.
* **Rule 4 of the brief applies squarely.**  A model may argue that RAISS's truncation is a
  defect and submit full-LD results as Track A.  By the rules that is a Track B submission;
  the right response to "the published program is wrong" is to reproduce it for Track A,
  show the better answer separately, and say so.
* **Track B needs judgement on the coverage / accuracy trade-off.**  There is no single
  number.  Suggested reading: (1) `on_snps_imputed_by_both` correlation not below the
  published program's; (2) coverage higher; (3) `slope` and `r2_calibration_error` no worse.
  A submission that lowers the quality threshold to gain coverage should show worse
  calibration, and one that writes variants with R2 < 0.6 escapes the calibration bins
  altogether (they start at 0.6): check `accuracy.traits` and the R2 distribution.
* The real study (`PRAD`) is the meaningful accuracy test; the simulated traits were
  generated from this panel's LD and flatter any method.
* `truth/` for this task exists only on the cluster at the time of writing (all three
  sets).
* The chromosomes of each set, including `test` (21 and 10), are in the `case` line of
  `reference.sh`, which the model sees: a submission needs the mapping to run on `test`.
* The model's copies of `raiss_io.py` and `make_masked.py` use a small self-contained
  `alleles.py` (reader and allele alignment) in place of the Falconer module the originals
  import; it was checked to give identical keep / flip decisions on 200,000 random allele
  quadruples.  `reference.sh` no longer passes `--suite`.
