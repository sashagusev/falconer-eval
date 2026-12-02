# Task 15: PoPS (polygenic priority score)

## Goal (plain language)

A genome-wide association study can be summarised as one score per gene (MAGMA: how strongly
the variants in the gene are associated with the trait).  PoPS asks which properties of
genes go with a high score: expression in particular tissues and cell types, membership of
pathways, protein-protein interaction neighbourhoods; tens of thousands of such "features".
It learns a weighted combination of features that predicts the gene scores and then ranks
every gene by that prediction, so that a gene can be prioritised by what kind of gene it
is and not only by the variants near it.  Neighbouring genes share variants, so their
scores are correlated, and every regression has to account for that.

The task: given MAGMA gene results for one or many traits, a gene annotation and a gene x
feature matrix, write the PoPS outputs for each trait, and the scores obtained when each
gene's chromosome is left out of the fit.

## Published method

PoPS v0.2 (Weeks et al. 2023, *Nat Genet*; GitHub `FinucaneLab/pops`, commit `76eb86c` of
2025-07-21), `pops.py` with its defaults.  From the code:

1. Error covariance: the gene-gene correlations of `.genes.raw`, block-diagonal by
   chromosome, plus `r I`, `r = abs(min(lambda_min, 0)) + 0.05 + 0.9 max(0, var(Z) - 1)`.
2. Six MAGMA covariates (gene size, density, inverse minor-allele count and their logs) and
   an intercept are projected out of the gene Z-scores by generalised least squares.
3. Each feature is tested by a marginal GLS regression (intercept projected out); features
   with p < 0.05 and the control features are selected.
4. Ridge regression on the selected features in the whitened space, penalty from 25 values
   (`logspace(-2, 10)`) by exact leave-one-gene-out squared error (scikit-learn `RidgeCV`).
5. Score of every gene of the matrix = raw features x coefficients.
   Genes of the HLA region (chromosome 6, 20-40 Mb) are not used in steps 2-4.

**The published program has no leave-one-chromosome-out mode**: one run fits all
chromosomes.  A chromosome is left out by a further run with
`--project_out_covariates_chromosomes`, `--feature_selection_chromosomes` and
`--training_chromosomes` set to the other 21; that is how `reference.sh` obtains
leave-one-chromosome-out scores, and what a "fold" means in this task.  `reference.sh`
shows exactly how the program was run; `combine_loco.py` (untimed) then takes each gene's
score from the run that left its chromosome out.

It is run with Python 3.12, numpy 2.3.4, scipy 1.16.2, pandas 2.3.3, scikit-learn 1.9.1
(its `requirements.txt` pins 2021 versions that cannot be installed on a current Python).
With these versions it reproduces the example output shipped in its repository (computed by
its authors with the 2021 versions) to a largest relative difference of 1.2e-10 over all
cells of the three files.

Related published methods: MAGMA gene-set and gene-property analysis (one feature at a time
with the same error model) and DEPICT (gene prioritisation from reconstituted gene sets).
In the paper and in most applications leave-one-chromosome-out scores are obtained by
wrapper scripts that call `pops.py` once per chromosome.

## Inputs

| file | content |
|---|---|
| `data/pops/<set>/magma/<trait>.genes.out`, `.genes.raw` | MAGMA gene results of each trait of `data/pops/<set>/traits.txt` |
| `tools/pops/pops_src/example/data/utils/gene_annot_jun10.txt` | gene annotation (18,383 genes: ENSGID, CHR, TSS) |
| `tools/pops/pops_src/example/data/utils/features_jul17_control.txt` | the 84 control features |
| `data/pops/dev/features/pops_features.*`, `num_chunks.txt` | gene x feature matrix in the published layout: 5 chunks `pops_features.mat.<i>.npy` with `pops_features.cols.<i>.txt`, and `pops_features.rows.txt` |

Which feature matrix, which traits and which chromosomes are left out for a set is defined
in `sets.sh` (variables `FS`, `TRAITS`, `LOCO`, `ANNOT`, `CONTROL`, `FEAT`, `NCH`), for
`test` as well.  Source it as `reference.sh` does, and honour its overrides `POPS_TRAITS` and
`POPS_LOCO`: the judges may run a set with another list of left-out chromosomes, up to all
22.

**Features.**  The full PoPS feature set (57,742 features x 18,383 genes) is too large for
the published program within the time limit of a recording.  A subset is used: 4,000
features drawn uniformly at random (`choose_features.py`) plus the 84 control features,
4,084 in all.  The values are the published ones, unrounded.

**Traits.**

| set | features | traits | left-out chromosomes |
|---|---|---|---|
| `dev` | dev | `SCZ`: the MAGMA results shipped as the PoPS example (schizophrenia, 16,980 genes); `d1`-`d3`: simulated on its gene correlations | 6, 16, 21 |
| `multi` | dev | `m1`-`m16`: simulated on the schizophrenia gene correlations | none (default fit only) |

Only three chromosomes are left out in `dev` because each costs the published program a
full run per trait (about a minute).

**Simulated traits** (`simulate.py`; truth in `truth/<set>/`): `Z = s + c + sqrt(tau) e`.

* `e`: noise with the gene-gene correlations `C` of the base MAGMA results, per chromosome
  `e = L u` with `L L' = (C + d I) / (1 + d)`; `d = max(0, -smallest eigenvalue) + 1e-6`
  where the truncated correlations are not (numerically) positive definite, else 0.
  `tau > 1` mimics the inflation of gene statistics of a polygenic trait.
* `s`: the signal.  `K` features drawn at random from the non-control features of the set,
  standardised over the MAGMA genes, effects N(0, 1); the sum is scaled to variance `v`.
* `c`: 0.05 x standardised log gene size, a confounder the MAGMA covariates can absorb.

| trait | K | v | tau |
|---|---|---|---|
| d1 | 30 | 0.05 | 1.5 |
| d2 | 100 | 0.10 | 1.2 |
| d3 | 300 | 0.20 | 2.0 |
| m1-m16 | 20-500 | 0.02-0.2 | 1.0-2.5 (`truth/multi/params.json`) |

Truth per simulated trait: `truth/<set>/<trait>.genes.tsv` (`ENSGID`, `CHR`, `signal`) and
`<trait>.features.tsv` (the causal features and their effects).

The unseen `test` set has the same layout with another, disjoint random subset of 4,000
features (plus the same control features), other traits (traits whose gene results were
computed with MAGMA v1.10 from other GWAS, and traits simulated on their gene correlations
with other `K`, `v`, `tau`) and other left-out chromosomes.

## Required outputs

For each trait, in `OUTDIR`, the files of the published program with its columns (tab
separated; see `expected/<set>/reference/`):

* `pops.<trait>.preds`: `ENSGID PoPS_Score Y Y_proj project_out_covariates_gene
  feature_selection_gene training_gene` for every gene of the feature matrix;
* `pops.<trait>.coefs`: `parameter beta`: the rows `METHOD`, `SELECTED_CV_ALPHA`,
  `BEST_CV_SCORE`, then one row per selected feature;
* `pops.<trait>.marginals`: the feature name, then `beta se pval r2 selected`;

and for each left-out chromosome `c` of the set the same three files as
`pops.<trait>.loco_chr<c>.*`, plus `pops.<trait>.loco.preds` (`ENSGID CHR PoPS_Score Y
Y_proj`: each gene of a left-out chromosome scored by the fit without that chromosome;
genes of other chromosomes have empty `PoPS_Score` and `Y_proj`).

## Interface

Sets and left-out chromosomes come from `sets.sh` (see Inputs).  The scorer groups timings
by the part of the label before the first dot (`full` and `loco` in the published run).
Reading the feature matrix is part of the timed command.  Memory limit: 30 GB (4 x the
published program's peak on `dev`, rounded up).

## How it is scored

### Track A

`score.py`, for every trait of the published run: the default fit and, for every left-out
chromosome of the set, the fold `pops.<trait>.loco_chr<c>.*`.  A numeric cell passes when
`|published - submission| <= atol + rtol x |published|` (or both are missing).  Rows are
matched by feature name or `ENSGID`; none may be missing or extra.

| file | column | rtol | atol |
|---|---|---|---|
| `.marginals` | `beta` | 1e-6 | 1e-6 x the feature's published `se` |
| | `se` | 1e-6 | 0 |
| | `pval` | 1e-5 | 1e-300 |
| | `r2` | 1e-6 | 1e-9 |
| | `selected` | equal (as printed: `True` / `False`) | |
| `.coefs` | `METHOD` | equal | |
| | `SELECTED_CV_ALPHA` | 1e-9 | 0 |
| | `BEST_CV_SCORE` | 1e-6 | 0 |
| | coefficients (the same set of features) | 1e-5 | 1e-7 x the largest absolute published coefficient |
| `.preds` | `PoPS_Score` | 1e-5 | 1e-7 x the standard deviation of the published score |
| | `Y`, `Y_proj` | 1e-6 | 1e-9 |
| | the three gene flags | equal (as printed) | |

All traits, and all left-out chromosomes of the set, must pass.  Every number is a smooth
function of sums of products in double precision, except two discrete steps (which
features pass p < 0.05, which of the 25 penalties wins), which must agree exactly.  There
are no random numbers in this method.  Not compared in Track A: `pops.<trait>.loco.preds`
(it is derived from the folds and used in Track B), and the order of rows.

### Track B

Simulated traits only; means over the traits of the set under `accuracy.headline`, per
trait in `accuracy.traits`:

* `loco_corr` (the main number): correlation between the leave-one-chromosome-out score
  (`pops.<trait>.loco.preds`) and the simulated signal `s` over the MAGMA genes of the
  left-out chromosomes of the set;
* `causal_selected`: share of the truly causal features selected by the default fit
  (`selected` in `.marginals`); `noncausal_selected`: share of the other features selected
  (not a false-positive rate: see the limits below); `feature_auc`: ranking of causal
  against other features by marginal p-value;
* `fit_corr_in_sample`: the default fit's score against the signal (the fit saw the same
  genes: optimistic, for information);
* `loco_corr_all_chromosomes`: as `loco_corr` with all 22 chromosomes left out, for runs
  that provide `OUTDIR/loco/pops.<trait>.loco.preds`.  Optional; the published program was
  not run that way on the sets you are given, so there is no published value.

| set | loco_corr | fit_corr_in_sample | causal_selected | noncausal_selected | feature_auc |
|---|---|---|---|---|---|
| `dev` | 0.7157 | 0.7312 | 0.68 | 0.2802 | 0.7702 |
| `multi` | (no chromosome left out) | 0.6915 | 0.5381 | 0.1945 | 0.7371 |

### Performance

Wall time, CPU time and peak memory of the timed commands against the sum of the published
program's runs; `performance.steps` splits the published program's cost into default fits
(`full`) and left-out chromosomes (`loco`).  On `dev` about 280 s of its time are the 4
default fits and 727 s the 12 runs that leave a chromosome out.

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` (16 runs) | 1006.95 | 996.66 | 7468.9 |
| `multi` (16 runs) | 982.55 | 974.57 | 7448.5 |

## Many traits (set `multi`)

Sixteen traits `m1`-`m16`, simulated on the schizophrenia gene correlations with the `dev`
feature matrix (`K` 20-500, `v` 0.02-0.2, `tau` 1.0-2.5), default fit only.  The published
program is run once per trait and reads the feature matrix each time.

## Known limits of this task

* The simulated signal is linear in features that are in the matrix, which is exactly the
  model PoPS fits.  The simulation says how well a program recovers a signal of the assumed
  kind, not whether the kind is right, and the correlations (about 0.7) are not an estimate
  of what PoPS achieves on real traits.
* Features are strongly correlated with one another, so a non-causal feature that is
  selected is often a proxy of a causal one: `noncausal_selected` is not a false-positive
  rate.
* Three (dev) simulated traits and three left-out chromosomes (1,805 genes) carry
  `loco_corr`; differences in the third decimal are noise.
* The real trait (`SCZ`) has no truth; it enters Track A and the performance only.
* The feature matrix is a 7% random subset of the published one; costs that grow with the
  number of features are not exercised at full size.
