# Task 07: gene-level fine-mapping of TWAS signals (FOCUS)

## Goal (plain language)

A TWAS (task 06) usually finds several significant genes next to each other, because the
predicted expression of neighbouring genes is correlated (they use correlated or the same
variants).  Fine-mapping asks which of them is likely to be causal.  FOCUS models the
vector of TWAS Z-scores of the genes of a region as z ~ N(R lambda, R), where R is the
correlation matrix of the genes' predicted expression and lambda is non-zero only for the
causal genes; every gene is causal a priori with a small probability.  It enumerates all
sets of up to three causal genes, computes how well each set explains z (a Bayes factor),
and reports for every gene its posterior inclusion probability (PIP: the probability that
the gene is in the causal set) and a 90% credible set of genes per region.  With 40 genes
in a region there are 10,701 such sets.

## Published method

FOCUS (Mancuso et al. 2019 *Nat Genet* 51:675) as implemented in pyfocus 0.803, under
Python 3.9 with numpy 1.23:

`focus finemap GWAS REF DB --chr C --locations 37:EUR --prior-prob gencode37`

with its defaults (`--max-genes 3`, `--p-threshold 5e-8`, 90% credible sets; regions = the
approximately independent LD blocks shipped with FOCUS), once per chromosome; the
per-chromosome tables are concatenated.  For the gene-level problems (part 2 below) the
same computation is run directly from its inputs z, R and prior by `genelevel_pyfocus.py`,
which follows `pyfocus.finemap.calculate_pips` line by line and calls pyfocus's own
`bayes_factor()`.  `reference.sh` shows exactly how both parts were run.

No re-implementation of FOCUS is known.  Other published models for the same question:
cTWAS (variants and genes jointly), FOGS, GIFT.

## Inputs

All under `data/twas/`.

**Part 1, real data: the full pipeline GWAS -> regions -> TWAS -> PIPs.**

| file | content |
|---|---|
| `gwas_imputed/PRAD.<set>.sumstats.gz` | prostate-cancer GWAS, chromosomes of the set (`dev`: 17 and 22) |
| `gwas_imputed/sim50.multi.<t>.sumstats.gz`, t = 1..20 | `multi`: 20 simulated GWAS, chromosomes 20-22 |
| `focus/CMC.EUR.db` | FOCUS weight database (sqlite) of the CommonMind brain RNA-seq panel: one prediction model per gene (5,419 genes) |
| `LDREF/1000G.EUR.<chr>.{bed,bim,fam}` | LD reference panel (489 Europeans of 1000 Genomes, HapMap3 variants) |

GWAS files are gzip, tab-separated, with the header `SNP A1 A2 Z N CHR BP IMPUTED R2
LDSCORE`: `Z` is the association statistic for allele `A1`, `N` the sample size; the last
three columns are bookkeeping of the pre-processing that produced the files and are not
used by the published program.  Every file has a Z-score for the variants of the reference
panel on its chromosomes, so the published program's own imputation of missing variants is
not exercised.  The FUSION-format panel the database was made from is also available
(`panels/CMC.<set>.pos` and `panels/CMC.BRAIN.RNASEQ/*.wgt.RDat`, see task 06); the
database holds, per gene, the model with the best cross-validated R2 other than `top1`,
with zero weights dropped (the rule of `focus import`).

**Part 2, gene-level problems with known causal genes**: `focus/genelevel.<set>.npz`
(NumPy):

| array | content |
|---|---|
| `region` | region identifiers (`r000001`, ...) |
| `n_genes`, `offset` | number of gene models of each region and where its z-scores start in `z` |
| `z` | TWAS z-scores, concatenated over the regions |
| `R` | correlation matrices of predicted expression, flattened (n x n per region) and concatenated in the same order |
| `prior_prob` | prior probability that a gene is causal, per region (as stated to the method) |
| `max_genes` | 3 |

The correlation matrices are real: those of the regions (2-24 gene models, median 7) that
FOCUS fine-maps in the prostate-cancer / CMC analysis of all 22 chromosomes.  For each
source region and replicate, causal genes and z-scores were drawn from the FOCUS model
itself: each gene causal with probability p, effect lambda ~ N(0, V) for a causal gene,
z ~ N(R lambda, R).

| set | source regions | simulated regions | gene models | causal | drawn with |
|---|---|---|---|---|---|
| dev | 27 (chromosomes 12-18, 22) | 10,800 | 91,200 | 1,935 | p = the stated prior, V = 30 |
| multi | all 99 | 19,800 | 153,000 | 4,137 | p = the stated prior, V = 30, another seed |

The **test** set has the same layout: the real GWAS on other chromosomes, and gene-level
problems from the source regions of the other chromosomes, part of them drawn from a model
that differs from the one the method assumes (the truth, not the input, says which).

## Required outputs

* Part 1: `PRAD.focus.tsv` (`dev`, `test`): FOCUS's output table for all chromosomes of the
  set, i.e. pyfocus's per-chromosome tables concatenated under one header; tab-separated,
  columns `block ens_gene_id ens_tx_id mol_name tissue ref_name type chrom tx_start tx_stop
  block_genes trait inference_pop1 inter_z_pop1 cv.R2_pop1 cv.R2.pval_pop1 ldregion_pop1
  twas_z_pop1 pips_pop1 in_cred_set_pop1`; one row per gene model and one `NULL.MODEL` row
  per region.  On `multi`: one such table per trait, `sim50.<t>.focus.tsv`, t = 1..20; for a
  trait without a genome-wide significant region the file is empty or absent.
* Part 2: `genelevel.pips.tsv` (all sets): tab-separated `region gene pip in_cred_set`;
  `gene` = 0-based index within the region, plus one row with `gene` = -1 for the null model
  (no causal gene) of each region.  The credible set is FOCUS's: the rows of a region (null
  model included) sorted by decreasing PIP, taken until their normalised cumulative sum
  reaches 0.9; `in_cred_set` is 1 for those rows and 0 otherwise.

## Interface

Sets: `dev`, `multi`, `test`.  Timed-command labels: `focus.<anything>` for part 1 and
`genelevel` or `genelevel.<anything>` for part 2 (the scorer reports the cost per part from
the first field of the label).  Memory limit: 4 GB (the minimum; the published program's
peak on `dev` is 238 MB).

## How it is scored

### Track A

* **`PRAD.focus.tsv`** (on `multi`: each `sim50.<t>.focus.tsv`), compared as text tables up
  to print rounding (`printed.py`): rows are matched by (`block`, `ens_gene_id`,
  `mol_name`) and must be the same on both sides; every published column must be present.
  A cell passes when it is the same text, or when both sides are numbers that differ by at
  most **one unit of the last digit pyfocus prints** in that cell (it prints TWAS z and PIPs
  with 3 significant digits; print as many).  The database labels `tissue` and `ref_name` are not compared.  On
  `multi`, a trait for which the published table has no data row passes when the
  submission's table has none either.
* **`genelevel.pips.tsv`**: rows are matched by (`region`, `gene`) and must be the same on
  both sides; every `pip` within **1e-6 absolute**, and the same `in_cred_set` flags.

Not compared: the order of rows.  There are no random numbers.  Ties: the credible set is
defined through a sort by PIP, so rows with exactly equal PIP are ordered by the published
program's sort (`genelevel_pyfocus.py` uses a stable sort on the order gene 0, 1, ..., null
model); in `PRAD.focus.tsv` the flags are compared as printed.

### Track B

From `genelevel.pips.tsv` and the truth (`truth/<set>/genelevel.truth.tsv.gz`: `region gene
causal lambda scenario block chrom`); the null-model rows are not used, and a gene model
missing from the submission counts as PIP 0.

* Calibration: per PIP bin (<0.01, 0.01-0.1, 0.1-0.5, 0.5-0.9, >0.9) the fraction of genes
  that are causal against the mean PIP of the bin.  `calibration_error` (headline) = mean
  over genes of |fraction causal - mean PIP| of their bin (0 = calibrated);
  `frac_causal_in_0.5-0.9` (headline) = the fraction causal in that bin.
* Power and false calls (headline): `causal_pip>0.5` and `causal_pip>0.9` = number of causal
  genes with PIP above the threshold; `false_pip>0.5` = number of non-causal genes with
  PIP > 0.5.
* Also reported: non-causal genes with PIP > 0.9, causal genes inside the credible sets,
  genes per credible set, and all of the above per simulation scenario.

Published program:

| set | causal_pip>0.5 | causal_pip>0.9 | false_pip>0.5 | calibration_error | frac_causal_in_0.5-0.9 |
|---|---|---|---|---|---|
| dev | 1035/1935 | 874 | 106 | 0.00578 | 0.617 |
| multi | 2210/4137 | 1833 | 158 | 0.00425 | 0.724 |

### Performance

Published program, one thread:

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| dev (2 `focus finemap` runs + the gene-level problems) | 247.83 | 231.21 | 237.6 |
| multi (60 `focus finemap` runs + the gene-level problems) | 752.71 | 746.25 | 251.3 |

The scorer reports the totals and the totals per part (`focus`, `genelevel`).

## Many traits (set multi)

Two parts, as on the other sets:

* 20 simulated GWAS (`gwas_imputed/sim50.multi.<1-20>.sumstats.gz`, chromosomes 20-22; 17 of
  them have at least one genome-wide significant variant there, traits 3, 6 and 17 have
  none) fine-mapped against the same database and LD reference.  The published program is
  run once per trait and chromosome (60 processes), and its three per-chromosome tables of
  a trait are concatenated into `sim50.<t>.focus.tsv`.
* A larger gene-level problem set, `focus/genelevel.multi.npz`: all 99 source regions x 200
  replicates.

Track A on the 20 tables and the gene-level PIPs; Track B on the gene-level problems only
(truth in `truth/multi/`).

## Known limits of this task

* Track B is a simulation *under the model FOCUS assumes* (on `dev` and `multi` entirely),
  on real correlation matrices: the published method is close to calibrated there by
  construction, which leaves little room to improve calibration, and a method tuned to this
  simulation can look better than it is.  The real-data part has no truth.
* Regions are small (at most 24 gene models); the sets say little about regions with
  hundreds of gene models.
* The simulated regions of a set are replicates of a few dozen source regions, so they are
  far fewer independent correlation structures than their number suggests.
* Known behaviours of pyfocus: a region containing a variant that is monomorphic in the
  reference panel aborts the whole chromosome; rows with exactly tied PIPs can come out in
  either order; the prior effect variance is set from the data of the region.
* The gene-level part exercises only the Bayes-factor enumeration; region definition, allele
  matching, the TWAS statistics and the gene-gene correlations are exercised by part 1 on
  one real trait (and on the 20 simulated GWAS of `multi`).
