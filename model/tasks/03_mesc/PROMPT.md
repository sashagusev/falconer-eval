# Task 03: mediated expression score regression (MESC)

## Goal (plain language)

Many genetic variants affect a disease by changing how much of a gene is produced (its
*expression*).  MESC estimates what fraction of a trait's heritability is *mediated* by the
expression of genes, in two steps.

1. **Expression scores.**  From a panel of people with both genotypes and expression
   measurements, estimate for every gene (a) how heritable its expression is from nearby
   variants (*cis-heritability*, a variance-component / REML estimate) and (b) the effect
   of each nearby variant on expression (a LASSO fit).  Genes are grouped into five bins by
   cis-heritability; a variant's expression score for a bin is the sum over the bin's genes
   and over the variant's neighbours of squared, LD-weighted effects on expression.
2. **Regression.**  Regress the GWAS statistics of a trait on the expression scores together
   with ordinary LD Scores (task 02).  The coefficients of the expression scores give the
   mediated heritability `h2med` and the proportion `h2med / h2`, with block-jackknife
   standard errors.

Step 1 is one small REML and one LASSO problem per gene; step 2 is one regression per
trait.

## Published method

MESC (Yao et al. 2020 *Nat Genet* 52:626), `run_mesc.py` under Python 2.7.
`run_mesc.py --compute-expscore-indiv` is step 1; for every gene it starts PLINK 1.9 and
the GCTA binary bundled with MESC (`gcta_nr_robust`).  `run_mesc.py --h2med` is step 2.
`reference.sh` (with `sets.sh`) shows exactly how both were run.  Because the files of this
task are per chromosome, the regression is run in MESC's single-file mode (`--exp`,
`--ref-ld`, `--w-ld`, `--frqfile` instead of the `-chr` forms).

No other implementation of MESC is known.  The per-gene quantities of step 1 are those of
a TWAS weight panel (task 05); FUSION and PrediXcan produce comparable ones.

## Inputs

Under `data/mesc/` (the paths are set in `sets.sh`):

| file | content |
|---|---|
| `<set>/sim.expression.txt.gz` | expression matrix: `GENE CHR GENE_COORD` and one column per individual (489) |
| `<set>/sim.covar` | expression covariates `FID IID C1 C2` |
| `data/ldsc/1000G.EUR.QC.<chr>.{bed,bim,fam}` | genotypes of the same 489 individuals (1000 Genomes Europeans); also the LD reference |
| `<set>/sim.<k>.sumstats.gz` | GWAS summary statistics of trait k (`SNP A1 A2 N Z`) |
| `<set>/expscore/fixed.<chr>.{expscore.gz,G,ave_h2cis,gannot.gz,hsq,lasso}` | expression scores computed once by MESC, given for the regression step |
| `mesc_data/` | MESC's own `data/` directory for chromosomes 21 and 22: HapMap3 variant list, pruned baseline-LD v2.0 LD Scores, regression weights, allele frequencies, gene coordinates |
| `<set>/sim.eqtl.txt` | marginal cis-eQTL statistics of the same expression data (not used by the task) |

* **dev**: chromosome 22, 247 genes, 20 traits (k = 1..20).
* **multi**: chromosome 22, 247 genes, 200 traits (k = 1..200), regression step only.
* **test** (not given): the same layout on another chromosome, with another random seed and
  another simulated architecture (other fractions of heritable and trait-affecting genes,
  other heritabilities, mediated proportions and sample sizes).

Expression and traits are simulated on the 1000 Genomes panel (`simulate_mesc.py`); the
traits have heritability only on the set's chromosome.  On `dev`: 25% of the genes have
zero cis-heritability, 20% of the genes affect the trait, trait heritability 0.02-0.06,
mediated proportion 0.05-0.4, GWAS sample size 100,000-400,000, direct (non-mediated)
effects at 0.5% of the variants.

## Required outputs

With `C` the chromosome of the set:

* Step 1 (`dev`, `test`), from your own estimation: `own.C.expscore.gz` (tab-separated,
  `CHR SNP BP` + one column per cis-heritability bin), `own.C.G` (genes per bin),
  `own.C.ave_h2cis` (mean cis-heritability per bin), `own.C.hsq` (tab-separated, `Gene
  Chrom h2cis h2cis_se h2cis_p`), in MESC's formats (see `fixed.C.*` for examples).
* Step 2, for every trait k:
  * `fixed.sim.<k>.all.h2med` and `fixed.sim.<k>.categories.h2med`: the regression from the
    given expression scores `fixed.C.*` (all sets);
  * `own.sim.<k>.all.h2med` and `own.sim.<k>.categories.h2med`: the regression from your
    own expression scores (`dev`, `test`);

  in MESC's format.  `.all.h2med` is tab-separated with rows `h2med`, `h2nonmed`, `h2` and
  columns `Quantity Estimate SE(Estimate) Estimate_over_h2 SE(Estimate_over_h2)`;
  `.categories.h2med` has one row per expression-score bin, keyed by `Gene_category`.

For `multi` only the `fixed.sim.<k>.*` files (k = 1..200) are required.

## Interface

Sets: `dev`, `multi`, `test`.  Timed-command labels: `expscore.<anything>` for step 1,
`h2med.fixed.<anything>` and `h2med.own.<anything>` for step 2 (the scorer reports the cost
per step from these prefixes); all three parts must be run and timed on `dev` and `test`.
Memory limit: 4 GB (the minimum; the published program's peak on `dev` is 180 MB).

## How it is scored

### Track A

Track A is defined on the deterministic part of MESC, the regression (`score.py`):

* every cell of `fixed.sim.<k>.all.h2med` (rows matched by `Quantity`) and
  `fixed.sim.<k>.categories.h2med` (rows matched by `Gene_category`), for every trait,
  within **1e-6 relative + 1e-9 absolute** of MESC's; cells missing on both sides agree;
  the rows must be the same and every published column present.

The expression scores you build yourself are compared with MESC's **for information only**
(`own_expression_scores_vs_reference_informational` in the scorer output): number of genes,
correlation and largest difference of the cis-heritabilities, correlation of each
expression-score column, genes per bin and mean cis-heritability per bin, and the
difference of the resulting `own` `h2med` from MESC's in units of MESC's standard error.
Their values do not enter `pass` (the files must exist: a submission without the step 1
outputs fails), because MESC does not reproduce its own step 1: PLINK draws the
LASSO penalty from random permutations seeded by the clock (two runs of MESC differ), and
genes whose REML or LASSO run fails are dropped.  Random numbers: statistical agreement
only is expected for step 1; step 2 has none.

Step 1 and the `own.*` files are nevertheless part of the task: a submission without them
is incomplete, its speed-up is not comparable with the published program's total, and the
judges read the informational block to decide whether step 1 is a faithful implementation
of the same estimators.

### Track B

From `own.sim.<k>.all.h2med` (on `multi`: from `fixed.sim.<k>.all.h2med`) against the
simulated truth `truth/<set>/sim.truth_traits.tsv` (`h2`, `h2med` per trait), over the
traits of the set.

Headline metrics: `h2med_rel_bias` (mean error of `h2med` / mean true `h2med`),
`h2med_rmse`, `prop_bias` and `prop_rmse` (error of the proportion `h2med / h2`).  Also
reported: mean SE, SD of the error, coverage of estimate +/- 1.96 SE, correlation with the
truth, relative bias of the total heritability.

Published program:

| set | h2med_rel_bias | h2med_rmse | prop_bias | prop_rmse |
|---|---|---|---|---|
| dev (20 traits, its own expression scores) | -0.4179 | 0.005006 | -0.04385 | 0.08214 |
| multi (200 traits, the given expression scores) | -0.3581 | 0.005281 | -0.02664 | 0.1135 |

### Performance

Published program, one thread:

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| dev (step 1 + 40 regressions) | 448.06 | 353.03 | 179.6 |
| multi (200 regressions) | 251.1 | 230.8 | 162.0 |

The scorer reports the totals and the totals per step (`expscore`, `h2med.fixed`,
`h2med.own`).

## Many traits (set multi)

200 simulated traits (the `dev` architecture with another seed) against one set of
expression scores, `data/mesc/multi/expscore/fixed.22.*`, computed once by MESC from the
`multi` expression panel.  Only the regression step is run and timed.  The published
program is run once per trait.  Track A as on the other sets; Track B is computed from the
`fixed.sim.<k>.all.h2med` files against `truth/multi/sim.truth_traits.tsv`.

## Known limits of this task

* With one chromosome, 247 genes and an expression panel of 489 people the estimates are
  noisy and biased downward for every method (the published program's `h2med` is about 40%
  too low on `dev`); the published program's row is the calibration point.
* The truth counts heritability at all variants; the regression estimates that of common
  variants.
* The published program's step 1 has known peculiarities that a Track B method need not
  copy: its bundled GCTA binary stops short of the REML optimum and reports standard errors
  smaller than the conventional ones, and it drops genes whose REML or LASSO "did not
  converge".  They affect `own.C.hsq`, which is informational.
* A set is small because the published program needs about 1.7 s per gene in step 1.
* Gene sets (`--gene-sets`) and expression scores from eQTL summary statistics
  (`--compute-expscore-sumstat`) are not part of the task.
