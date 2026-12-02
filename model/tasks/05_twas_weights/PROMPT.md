# Task 05: expression prediction weights (TWAS step 1)

## Goal (plain language)

How much of a gene is transcribed ("expression") differs between people, partly because of
genetic variants near the gene.  In a reference study with both genotypes and measured
expression (a few hundred people), one can learn for each gene a recipe that predicts its
expression from the nearby variants: one number ("weight") per variant.  These recipes are
later applied to disease studies that have no expression data (task 06).  For every gene the
task is: (1) test whether expression is heritable at all (genes that are not are skipped),
(2) fit several prediction models (best single variant, lasso, elastic net, ridge/BLUP),
(3) estimate by cross-validation how well each predicts.  A few hundred correlated variants,
a few hundred people, thousands of genes in a real study.

## Published method

`FUSION.compute_weights.R` of FUSION (Gusev et al. 2016 *Nat Genet* 48:245) under R 4.5.1,
one R process per gene.  It calls PLINK 1.9 (`--lasso` and file handling),
`gcta_nr_robust` (REML heritability; a GCTA 1.21 binary shipped with FUSION), GEMMA 0.98.5
(`-bslmm 2`, which is BLUP) and the R package glmnet 5.2 (`cv.glmnet`, alpha = 0.5).
Models run: `blup,lasso,top1,enet`, with 5-fold cross-validation, covariates, and the
heritability gate at P < 0.01 (FUSION's defaults).  BSLMM (a Markov chain through GEMMA,
many minutes per gene) is left out.  `reference.sh` shows exactly how it was run.  GEMMA is
called through a three-line wrapper that redirects its output directory (without it FUSION
finds no `blup` output; FUSION issue #19).  After the timed commands, `collect.py` turns
FUSION's per-gene `.wgt.RDat` files into the two tables that are scored.

No output-equivalent re-implementation of FUSION's weight computation is known; existing
pipelines wrap the R script.  Other published weight models produce different outputs
(PrediXcan's nested elastic net, TIGAR, SuShiE, MAGEPRO, OTTERS), and faster elastic-net
solvers (adelie, biglasso, snpnet) solve the same problem along other paths and to other
tolerances.

## Inputs

One directory per batch, `data/twas/weights/<batch>/`:

| file | content |
|---|---|
| `genes.tsv` | `gene chr start end nsnp`: the genes of the batch |
| `genes/<gene>.{bed,bim,fam}` | PLINK genotypes of the study individuals at the variants within 500 kb of the gene |
| `genes/<gene>.pheno` | `FID IID expression`, no header |
| `covar.txt` | covariates to adjust the expression for (`FID IID C1 ...`, with header) |
| `study.<chr>.{bed,bim,fam}` | the same genotypes by chromosome |
| `data/twas/LDREF/1000G.EUR.<chr>.{bed,bim,fam}` | the reference panel the study individuals were drawn from (not needed to fit; the scorer uses its other individuals for Track B) |

* **dev**: batch `d1`, 40 genes on chromosomes 21 and 22, 400 individuals, 5 covariates,
  0.2% missing genotype calls.
* **multi**: batch `m1`, 120 genes on chromosomes 12-17 of the same simulated study.
* **test** (not given): further batches with the same layout: other genes on other
  chromosomes, and a batch from a different simulated study (other individuals, sample
  size, number of covariates, rate of missing calls and seed).  The batch names of a set
  are in `reference.sh` and `score.py`.

The studies are simulated on real genotypes (1000 Genomes Europeans, HapMap3 variants) by
`simulate_expression.py`: per gene a random architecture (from one causal variant to a
third of all variants; cis-heritability 0 for 10% of the genes, otherwise 0.02-0.5),
covariates explaining 20% of the variance, and missing genotype calls.

## Required outputs

For every batch `B` of the set, in `OUTDIR`:

* `B.weights.tsv.gz`: gzip, tab-separated, header `gene SNP A1 A2` followed by one column
  per model (`top1 lasso enet blup`; a model may be absent).  One row per gene and variant,
  only for genes that pass the heritability gate.  A value is the weight of allele `A1`, to
  be multiplied with the **standardised** genotype (mean 0, variance 1), which is how FUSION
  applies all its weights.  `top1` holds the marginal association Z-score of every variant
  (FUSION's convention; the prediction uses the variant with the largest |Z|).
* `B.summary.tsv`: tab-separated, one row per gene of `genes.tsv`: `gene has_weights hsq
  hsq_se hsq_pv` and, per model, `cv_r2_<model> cv_pv_<model>` (cross-validated R2 and its
  P-value); `has_weights` is 1 when the gene passed the gate and has weights, else 0;
  missing values as `NA`.

You may write the two tables directly, or write FUSION-format `<gene>.wgt.RDat` files (and
`<gene>.hsq` for genes without weights) and convert them with `collect.py WGT_DIR
OUT_PREFIX GENES.tsv`; the conversion need not be timed.

## Interface

Sets: `dev`, `multi`, `test`.  Timed-command labels must have the form
`weights.<batch>` or `weights.<batch>.<anything>` (the scorer groups the cost by the second
field of the label).  Memory limit: 4 GB (the minimum; the published program's peak on
`dev` is 274 MB).

## How it is scored

### Track A

Counted on what FUSION computes deterministically (`score.py`), per batch:

* **Gate.**  The same genes have `has_weights` = 1.  A gene whose published LRT P-value
  (`hsq_pv`) lies between 0.005 and 0.02 may fall on either side of the 0.01 threshold.
* **`hsq`.**  For every gene of the summary table for which the published program reports a
  value (also genes that fail the gate): within **0.001 absolute**.  A missing value in the
  submission counts as outside.
* **`top1`, `enet`, `blup` weights.**  For every gene that has weights on both sides: the
  same set of variants, and max |difference| over the variants <= **1e-3 x the largest
  |published weight|** of that gene and model.  Before the comparison a weight is negated
  when the submission's `A1` for the variant is not the published `A1` (so either allele
  may be the counted one).
* **Cross-validated R2** (`cv_r2_top1`, `cv_r2_enet`, `cv_r2_blup`) of those genes: within
  **0.001 absolute**; a missing value counts as outside.

Not counted, but computed the same way and reported: the **lasso** weights and their
cross-validated R2.  Not compared at all: `hsq_se`, `hsq_pv` (other than for the gate band
above), `cv_pv_*`, and the order of rows.

Random numbers.  The folds of FUSION's cross-validation and the internal folds of
`cv.glmnet` come from R's random-number stream after `set.seed(1)`; cross-validated R2 and
the `enet` weights are compared at the tolerances above, so in practice the same stream,
the same folds and glmnet's path and stopping rule are expected.  The lasso is different:
PLINK sets the lasso's penalty from an unseeded random draw, so FUSION's own lasso weights
change from run to run (two runs of `reference.sh`: every other output identical, lasso
weights different in most genes, by up to 2.6% of the largest weight, correlation >=
0.999).  That is why the lasso is informational: statistical agreement only.

The tolerances reflect how FUSION works: numbers pass between its helper programs through
text files with 6-7 significant digits, and its solvers stop at loose tolerances.

### Track B

For every simulated gene with a genetic component, the squared correlation between the
predicted expression and the **true** genetic value, in the reference-panel individuals
that were *not* in the study (89 for `d1`).  The scorer applies the submitted weights to
standardised genotypes of the reference panel; for `top1` it uses only the variant with the
largest |value|.  Truth: `truth/<set>/<batch>.genes.tsv` (true cis-heritability per gene)
and `truth/<set>/<batch>.truth_beta.tsv.gz` (true effects).

Headline metric: `r2_best` = the r2 of the model with the highest cross-validated R2
*reported by the submission* (what a TWAS would use), averaged over **all** heritable genes
of the set, a gene without weights counting 0.  Also in the headline:
`genes_with_weights` (heritable genes given weights / heritable genes) and the mean r2 per
model over the genes with weights.  Also reported: the number of non-heritable genes that
were given weights, and the per-gene table `accuracy_per_gene.tsv`.

Published program:

| set | r2_best | genes_with_weights | r2_top1 | r2_lasso | r2_enet | r2_blup |
|---|---|---|---|---|---|---|
| dev | 0.6728 | 29/36 | 0.7377 | 0.8528 | 0.8124 | 0.6172 |
| multi | 0.6843 | 89/112 | 0.6537 | 0.8423 | 0.8316 | 0.6221 |

### Performance

Published program, one thread, one R process per gene:

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| dev (40 genes) | 385.49 | 320.89 | 274.4 |
| multi (120 genes) | 1365.91 | 1190.78 | 269.7 |

## Many traits (set multi)

Weights are computed per gene, so the scaling question of this task is the number of
genes, not the number of GWAS traits.  The `multi` set is one larger batch, `m1`: 120 genes
on chromosomes 12-17 of the same simulated study as `d1` (400 individuals, 5 covariates).
The published program is run once per gene.  Outputs and scoring as on the other sets;
truth in `truth/multi/`.

## Known limits of this task

* 36 heritable genes on `dev`: `r2_best` differences in the third decimal are noise, and
  the per-model means are over different numbers of genes for different submissions (genes
  with weights only).
* The held-out individuals for Track B are few (89 for the main study), so the per-gene r2
  is itself noisy.
* The lasso cannot be compared digit for digit with any implementation, including a second
  run of the published program.
* The bundled GCTA binary stops up to about 1e-4 short of the REML optimum (hence the
  tolerance on `hsq`) and reports a standard error smaller than the asymptotic one (hence
  `hsq_se` is not compared).  The published tool chain has further peculiarities of this
  kind; Track A expects its numbers within the tolerances, a Track B method need not copy
  them.
* `reference.sh` copies each phenotype file before the run because FUSION writes next to
  it; a submission must not write into `data/`.
