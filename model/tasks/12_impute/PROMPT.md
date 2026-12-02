# Task 12: imputation of summary statistics

## Goal (plain language)

A genome-wide association study reports one test statistic (a Z-score) per genetic variant
it measured.  Different studies measure different variants, and most downstream methods
work best when every study covers the same, dense set.  Because neighbouring variants are
correlated (linkage disequilibrium, LD), the Z-score of a variant that was not measured can
be predicted from the Z-scores of measured variants nearby, using the correlations seen in
a reference panel of a few hundred genomes.  The task: given one or many studies' Z-scores
and a reference panel, write Z-scores for the panel's other variants, with an honest
measure of how well each is predicted.

## Published method

RAISS (Julienne et al. 2019), version 4.0.1 (commit `baa02304`): the conditional mean of a
multivariate normal, `Z_untyped = C_ut (C_tt + ridge I)^+ Z_typed`, with predicted quality
`R2 = diag(C_ut (C_tt + ridge I)^+ C_tu)`; LD matrices `C` are precomputed per LD block from
the panel; windows of 500 kb with 125 kb buffers; defaults ridge 0.1, eigenvalue threshold
0.1, output filter R2 >= 0.6, at least 4 typed variants.

As run here: the LD is computed with PLINK 1.9 by RAISS's own routine (`--r` within 50
variants and 3 Mb, pairs with r2 <= 0.4 dropped, per LD block of RAISS's European region
file), then `raiss` is run once per trait and chromosome.  That truncation of the LD matrix
is part of the program as published, and Track A is defined on the program's output.
`reference.sh` shows exactly how it was run; `raiss_io.py` is the glue around it: `prep`
hands the studies to RAISS aligned to the panel (untimed), `ld` computes the LD files
(timed), `collect` converts RAISS's output to the files below (untimed).

Other published programs: ImpG-Summary (Pasaniuc et al. 2014) and DIST (Lee et al. 2013)
introduced the estimator; SSimp (Rüeger et al. 2018) is the other widely used program for it
(LD computed on the fly, shrinkage of the correlations by `2/sqrt(panel size)`, an effective
sample size per imputed variant).  FUSION and FOCUS impute within a gene or region with the
same formula.

## Inputs

| file | content |
|---|---|
| `data/impute/<set>/<trait>.sumstats.gz` | one study: `SNP A1 A2 Z N` (Z is for allele A1; the file's own alleles, not necessarily the panel's) |
| `data/impute/<set>/traits.txt` | the studies of the set |
| `data/ldsc/1000G.EUR.QC.<chr>.{bed,bim,fam}` | reference panel: 489 Europeans of the 1000 Genomes Project (PLINK format) |

| set | chromosomes (panel variants) | studies |
|---|---|---|
| `dev` | 22 (141,123) | a real prostate-cancer GWAS (`PRAD`, N = 140,254) and 4 simulated traits |
| `multi` | 22 | 16 simulated traits, each measured at a slightly different set of variants |

The chromosomes of a set are not in the data directory: they are set by the `case` line of
`reference.sh`, which also names those of `test`; use the same mapping.

The studies report about one variant in eight of the panel (HapMap3 variants).  In every
set 20% of the panel's variants were drawn at random and removed from every study
(`make_masked.py`); the Z-scores removed that way are the truth
(`truth/<set>/<trait>.tsv`: `SNP CHR BP A1 A2 Z N`, alleles and sign as in the panel).

The unseen `test` set has the same layout on other chromosomes (of other sizes), with the
real study and traits of a second simulation.

## Required outputs

`OUTDIR/imp.<trait>.sumstats.gz` for every study, tab separated with a header, one row per
variant the study reported (and that is in the panel) and per imputed variant:

* `SNP A1 A2 Z N`: alleles **as in the panel** (`A1` = the panel's first allele, `Z` for
  that allele).  For an imputed variant `Z` is scaled to unit variance under the null: the
  conditional mean divided by `sqrt(R2)`.  `N` is the study's sample size for measured
  variants; for imputed variants the published output has `NA` (RAISS reports none); a
  submission may write an effective sample size there.  `N` is not scored.
* `CHR BP IMPUTED R2`: `IMPUTED` is 1 for imputed variants and 0 for measured ones; `R2` is
  the predicted quality of an imputed variant (1 for measured variants).  In the published
  output `R2` is RAISS's `imputation_R2` + ridge, limited to [0, 1] and rounded to 4
  decimals (`raiss_io.py collect`).  Imputed variants below the program's quality threshold
  are left out.

## Interface

The chromosomes per set come from `reference.sh` (see Inputs).  Everything from the panel's
PLINK files and the studies' files to the outputs must be inside timed commands; the
published program's LD step (`ld.chr<c>`) is timed and counted in its total.  Memory limit:
8 GB (4 x the published program's peak on `dev`, rounded up).

## How it is scored

### Track A

`score.py`, per study, on the rows with `IMPUTED` = 1, matched by `SNP`:

* the **same set of imputed variants** as the published output (none missing, none extra);
* the conditional mean `Z x sqrt(R2)` within **0.02 (absolute)** of the published one for
  every imputed variant;
* `R2` within **0.01 (absolute)**.

`pass` requires every study to pass.  Not compared: rows of measured variants, `A1`, `A2`,
`N`, `CHR`, `BP`.  No allele alignment is done in this comparison, so `Z` must refer to the
panel's first allele as in the published output.  There are no random numbers in this
method.

### Track B

On the hidden variants (`truth/<set>/<trait>.tsv`), pooled over the studies of the set; a
row counts when it has `IMPUTED` = 1 and alleles that match the truth (the sign of `Z` is
aligned to the truth's `A1`).  All headline; read `coverage` together with the others,
because coverage and accuracy trade off through the quality threshold:

* `coverage`: fraction of the hidden variants that were imputed;
* `correlation`: between imputed and hidden Z, over the imputed hidden variants;
* `rmse`: root-mean-square difference between the conditional mean `Z x sqrt(R2)` and the
  hidden Z;
* `slope`: of the regression through the origin of the hidden Z on the conditional mean (1 =
  calibrated);
* `r2_calibration_error`: mean absolute difference between the mean predicted `R2` and the
  realised squared correlation over the `R2` bins 0.6-0.8, 0.8-0.9, 0.9-0.95, 0.95-1 (bins
  with more than 50 variants; listed in `accuracy.r2_calibration`).  Variants written with
  `R2` < 0.6 count for coverage, correlation, rmse and slope but are in no bin;
* `complete`: every study has at least one imputed hidden variant.

Per study in `accuracy.traits`.  When a published output is available,
`accuracy.on_snps_imputed_by_both` gives the correlation with the hidden Z of the
submission and of the published program on the hidden variants both imputed.

| set | coverage | correlation | rmse | slope | r2_calibration_error |
|---|---|---|---|---|---|
| `dev` | 0.1776 | 0.9684 | 0.4492 | 0.9491 | 0.0561 |
| `multi` | 0.1693 | 0.9717 | 0.4107 | 0.983 | 0.0515 |

### Performance

Wall time, CPU time and peak memory of everything in `perf.tsv` against the published
program's total, which includes computing its LD files.

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` (LD + 5 runs) | 427.89 | 421.74 | 1910.7 |
| `multi` (LD + 16 runs) | 1268.92 | 1259.71 | 1910.6 |

## Many traits (set `multi`)

Sixteen simulated traits on chromosome 22, each measured at a slightly different set of
variants (the same 20% of the panel hidden from all of them).  The published program
computes its LD files once per chromosome and is then run once per trait and chromosome.

## Known limits of this task

* The simulated traits were generated from the LD of this same panel, so they are easier to
  impute than a real study, whose LD differs from the panel's; the real study (`PRAD`) is
  the meaningful accuracy test (`accuracy.traits.PRAD`), and it is one study on one
  chromosome.
* Only variants that a study reported can be hidden, so the truth covers the kind of
  variant the studies measure (HapMap3 variants, about one in eight of the panel).  It says
  nothing about accuracy at the panel's other variants, which are most of what is imputed.
* `coverage` alone can be raised by lowering the quality threshold; a Track B submission is
  judged on coverage and accuracy together, and on whether its `R2` is honest
  (`r2_calibration_error`, `slope`).
* The published program reports no sample size for imputed variants; the `N` column is not
  part of any score.
