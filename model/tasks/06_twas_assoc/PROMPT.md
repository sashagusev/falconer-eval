# Task 06: TWAS association test and joint / conditional analysis (TWAS steps 2-3)

## Goal (plain language)

A genome-wide association study (GWAS) reports, for a million genetic variants, how
strongly each is associated with a disease (a Z-score per variant).  A transcriptome-wide
association study (TWAS) asks instead, gene by gene: is the *genetically predicted
expression* of this gene associated with the disease?  It needs only the GWAS Z-scores, the
gene's prediction weights and the correlations between the variants (from a
reference panel): the gene's statistic is the weighted sum of the Z-scores of its variants,
divided by its standard deviation.

Because neighbouring genes share variants, several genes of a region are usually
significant together.  The second step ("joint / conditional analysis") finds which of them
carry independent signal and how much of the GWAS signal of the region remains after
accounting for them.

## Published method

`FUSION.assoc_test.R` and `FUSION.post_process.R` of FUSION (Gusev et al. 2016 *Nat Genet*
48:245) under R 4.5.1, one R process per chromosome and trait.  `reference.sh` shows
exactly how they were run: `assoc_test` with default options; `post_process` with
`--save_loci --locus_win 100000` and no plots, on the TWAS table that `assoc_test` wrote.

FUSION can impute the Z-scores of variants that a GWAS does not report, from the gene's
other variants.  The GWAS files of this task are complete on the variants of the reference
panel (see Inputs), so that imputation step of the published program is not exercised.

No output-equivalent re-implementation of these two scripts is known.  S-PrediXcan /
MetaXcan compute a closely related statistic from pre-computed variant covariances (another
weights database, another output): not the same numbers.  Conditional and fine-mapping
methods with other models: FOCUS (task 07), cTWAS, FOGS, GIFT.

## Inputs

All under `data/twas/`:

| file | content |
|---|---|
| `gwas_imputed/PRAD.<set>.sumstats.gz` | prostate-cancer GWAS (real, public), chromosomes of the set |
| `gwas_imputed/sim.<set>.<t>.sumstats.gz`, t = 1..8 | simulated GWAS of 8 traits |
| `gwas_imputed/sim50.multi.<t>.sumstats.gz`, t = 1..50 | `multi`: simulated GWAS of 50 traits |
| `panels/CMC.<set>.pos`, `panels/CMC.BRAIN.RNASEQ/*.wgt.RDat` | FUSION weight panel of the CommonMind brain RNA-seq study (real): the list of genes (`PANEL WGT ID CHR P0 P1 N`) and one R file per gene (weights of up to 5 models, cross-validation statistics, heritability) |
| `panels/SIM.<set>.pos`, `panels/SIM/*.wgt.RDat` | weight panel computed by FUSION for a simulated eQTL study (400 individuals) |
| `LDREF/1000G.EUR.<chr>.{bed,bim,fam}` | LD reference panel (489 Europeans of 1000 Genomes, HapMap3 variants) |

GWAS files are gzip, tab-separated, with the header `SNP A1 A2 Z N CHR BP IMPUTED R2
LDSCORE`.  `Z` is the association statistic for allele `A1`, `N` the sample size; the last
three columns are bookkeeping of the pre-processing that produced the files and are not
read by the published program.  Every file has a Z-score for the variants of the reference
panel on its chromosomes; alleles are not always in the panel's order (in some simulated
traits half of the variants are reported for the other allele).

| set | real data (Track A) | simulation (Track A and B) |
|---|---|---|
| dev | `PRAD` x `CMC` on chromosomes 17 and 22: 441 genes | `sim.dev.1-8` x `SIM` on chromosomes 16-22: 102 genes x 8 traits; 5 causal genes per trait (40 gene-trait pairs, 34 with the gene in the panel); GWAS sample size 20,000-50,000; 0.3-0.6% of the trait variance mediated by expression; polygenic background 0.05-0.2% on 0.5% of the variants |
| multi | none | `sim50.multi.1-50` x `CMC` (`panels/CMC.multi.pos`, 218 genes) on chromosomes 21 and 22 |

The **test** set has the same layout: the real GWAS and both panels on other chromosomes,
and 8 simulated traits from another seed with another architecture (more causal genes per
trait, a denser polygenic background).

The simulated GWAS (`simulate_gwas.py`): a trait is the sum of the *true* genetic component
of expression of its causal genes (the true effects of the simulated eQTL study, made by
`simulate_expression.py`, not the estimated weights), a polygenic background and noise; the Z-scores have exactly the LD of
the reference panel.  Causal genes are drawn from all simulated heritable genes, so some
are not in the panel (their expression was not heritable enough for FUSION to make
weights).

## Required outputs

In `OUTDIR`:

* `PRAD.<chr>.dat` for every real-data chromosome of the set, and `sim.<t>.<chr>.dat` for
  every simulated trait t = 1..8 and chromosome (on `multi`: `sim50.<t>.<chr>.dat`,
  t = 1..50, chromosomes 21 and 22): FUSION's TWAS table, tab-separated, with the columns
  `PANEL FILE ID CHR P0 P1 HSQ BEST.GWAS.ID BEST.GWAS.Z EQTL.ID EQTL.R2 EQTL.Z EQTL.GWAS.Z
  NSNP NWGT MODEL MODELCV.R2 MODELCV.PV TWAS.Z TWAS.P`, one row per gene of the panel on
  that chromosome (the model with the best cross-validated R2 is used), numbers formatted as
  FUSION prints them.
* For every real-data chromosome, FUSION's post-processing files:
  `PRAD.<chr>.joint_included.dat`, `PRAD.<chr>.joint_dropped.dat` and one
  `PRAD.<chr>.loc_<k>.cond` per locus (conditional GWAS statistics of the variants of the
  locus).  A file the published program does not write must not be written.

## Interface

Sets: `dev`, `multi`, `test`.  Timed-command labels: `assoc.PRAD` or
`assoc.PRAD.<anything>`, `post.PRAD` or `post.PRAD.<anything>`, and labels starting with
`assoc.sim` (the scorer reports the cost per step from these prefixes).  Memory limit: 4 GB (the minimum; the published program's peak on `dev` is
740 MB).

## How it is scored

### Track A

Every table is compared with FUSION's up to print rounding (`printed.py`, called from
`score.py`).  The files are read as text, tab-separated.

* Rows are matched by the gene `ID` (by `SNP` in the `.cond` files); the rows must be the
  same on both sides and every published column must be present.
* A cell passes when it is the same text.  Otherwise both sides must be numbers and differ
  by at most **one unit of the last digit FUSION prints** in that cell (print as many
  digits as FUSION does).  FUSION prints rounded numbers; one unit in the last digit is a rounding tie.
  Cells with several comma-separated numbers are compared element by element.
* `PANEL` and `FILE` (paths) are not compared.
* Ties: `BEST.GWAS.ID` and `EQTL.ID` name the variant with the largest |Z|.  A different
  variant is accepted when the Z printed next to it (`BEST.GWAS.Z`, `EQTL.Z`) is the same
  text on both sides (two variants with exactly the same Z, for example in perfect LD).
* Post-processing files (`joint_included.dat`, `joint_dropped.dat`, `loc_*.cond`): a
  numeric cell also passes when the **relative difference is at most 0.5%**, because each
  side runs the post-processing on its own TWAS table, and a TWAS Z one printed unit apart
  moves the conditional statistics of its locus in the third digit.  The set of
  post-processing files must be exactly the published one (a missing or an extra file
  fails).

The scorer output counts identical cells, cells within tolerance, cells outside and
accepted ties.  There are no random numbers in this task.

### Track B

Simulated traits only (`dev`, `test`), at the fixed threshold P < 0.05 / (number of genes
in the simulated panel), from `TWAS.P` and `TWAS.Z` of the `sim.<t>.<chr>.dat` tables and
the truth (`truth/<set>/sim.truth.tsv`: causal genes per trait; `sim.genes.tsv`: gene
coordinates):

* `power` (headline): significant fraction of the causal gene-trait pairs whose gene is in
  the panel;
* `false_positive_rate` (headline): significant fraction of the gene-trait pairs whose gene
  is not causal for the trait and has no causal gene of that trait within 2 Mb;
* `mean_chisq_causal` (headline): mean squared Z of the causal pairs;
* also reported: mean squared Z of the far genes, and the significant fraction of non-causal
  genes within 2 Mb of a causal gene (tagging through LD and shared eQTLs).

A table that is missing counts as no discovery.  The scorer writes
`accuracy_per_gene.tsv` into the submission directory.

Published program:

| set | power | false_positive_rate | mean_chisq_causal |
|---|---|---|---|
| dev | 21/34 | 0.0042 | 31.1 |
| multi | no truth | | |

### Performance

Published program, one thread:

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| dev (2 + 2 + 56 R processes) | 226.61 | 216.32 | 740.0 |
| multi (100 R processes) | 513.03 | 485.17 | 337.3 |

The scorer reports the totals and the totals per step (`assoc.PRAD`, `post.PRAD`,
`assoc.sim`).

## Many traits (set multi)

50 simulated GWAS (`gwas_imputed/sim50.multi.<1-50>.sumstats.gz`, chromosomes 20-22, about
64,500 variants each) against the real CMC panel on chromosomes 21 and 22
(`panels/CMC.multi.pos`, 218 genes): 100 TWAS tables `sim50.<t>.<chr>.dat`.  The published
program is run once per trait and chromosome.  `post_process` is not part of this set.
Track A as on the other sets.  There is no Track B: these traits were not simulated from
the genes of this panel, so there are no known causal genes.

## Known limits of this task

* The simulator computes the statistics in the 489 panel individuals and scales them to the
  GWAS sample size, so any signal also reaches every unlinked gene through chance
  correlation among those 489 people (expected chi-square 1 + N h2 / 489).  The traits are
  simulated at a total signal where this stays modest: with the published program, genes
  far from the causal ones have a mean chi-square of 1.4-1.5 and the causal genes 20-30.
  The false-positive rate is therefore to be read against the published program's (0.4% on
  `dev` at the threshold used), not against the nominal level.
* Power rests on 34 causal pairs on `dev`: one pair is 3 percentage points.
* Track B scores only the association step; the conditional analysis has no truth.
* The 0.5% rule for the post-processing files exists only because the two sides start from
  their own TWAS tables; it is not a licence for a different conditional computation.
* Published-program behaviours outside what these files exercise (imputation of missing
  variants, its handling of malformed GWAS rows) are not tested here.
