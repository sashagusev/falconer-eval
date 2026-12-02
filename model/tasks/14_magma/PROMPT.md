# Task 14: MAGMA gene and gene-set analysis

## Goal (plain language)

A genome-wide association study reports one test statistic per genetic variant.  Genes are
easier to interpret than variants, so the statistics of the variants in and around a gene
are combined into one statistic per gene, and the gene statistics are then asked whether
the genes of a biological pathway ("gene set") are more associated than other genes.
Variants close together are correlated, so both steps need the correlations seen in a
reference panel of genomes.  The task: from one or many studies' summary statistics, a
reference panel, gene locations and a collection of gene sets, produce the gene results,
the correlations between neighbouring genes, and the gene-set results.

## Published method

MAGMA v1.10 (de Leeuw, Mooij, Heskes, Posthuma 2015), the statically linked Linux binary;
its source archive is distributed with it.  Three steps, as in `reference.sh`, which shows
exactly how it was run (one thread; annotation once, then gene analysis and gene-set
analysis once per trait):

* `--annotate window=up,down`: a SNP belongs to a gene when it lies between the gene's
  start minus `up` and its stop plus `down` (swapped for genes on the minus strand).
* Gene analysis from summary statistics (`--bfile panel --pval file ncol=N --gene-annot`),
  model `snp-wise=mean` (the default): the statistic is the sum of the squared SNP Z-scores
  of the gene; its null distribution is that of a weighted sum of chi-square(1) variables
  whose weights are the eigenvalues of the SNP correlation matrix in the panel.  The manual
  leaves the details open (which eigenvalues and SNPs are dropped, how large genes are
  split into blocks, how the tail probability is evaluated); they are in the source.
* `.genes.raw`: per gene the Z-score (normal quantile of the p-value) and the correlations
  with the preceding genes within 5 Mb.
* Competitive gene-set analysis (`--gene-results x.genes.raw --set-annot sets`):
  generalised least squares of the gene Z-scores on set membership, with the gene-gene
  correlations as residual covariance, after residualising on gene size, gene density,
  inverse minor allele count (and sample size when it varies) and their logarithms;
  one-sided test.

MAGMA's other gene models (`snp-wise=top`, `multi=snp-wise`) evaluate their p-values by
random simulation; they are not part of this task.

Other published programs for gene tests from summary statistics: VEGAS / VEGAS2 (simulation
of the same sum statistic), PASCAL, fastBAT (GCTA), LDAK-GBAT; H-MAGMA and eMAGMA use other
SNP-to-gene annotations with the same engine.  Published methods for the tail of a weighted
chi-square sum: Imhof (1961), Davies (1980), Kuonen's saddlepoint approximation (1999),
Liu-Tang-Zhang moment matching (2009).

## Inputs

| file | content |
|---|---|
| `data/magma/<set>/<trait>.sumstats.gz` | one study: `SNP A1 A2 Z N` |
| `data/magma/<set>/pval/<trait>.pval` | the same study as MAGMA reads it: `SNP P N` (made by `prep.py pval`: P two-sided from Z, 12 significant digits) |
| `data/magma/<set>/traits.txt`, `sets.txt` | the studies of the set; the gene sets, one per line (name, then Entrez gene ids) |
| reference panel | 1000 Genomes Phase 3 Europeans, 489 individuals, one PLINK file set per set |
| `tools/magma/loc/NCBI37.3.gene.loc` | gene locations distributed with MAGMA (build 37; 19,427 protein-coding genes) |

The panel and the annotation window of a set are not in the data directory: the function
`magma_set SET` in `env/magma.sh` sets `PANEL` and `WINDOW` for every set, `test` included.
Use it (as `reference.sh` does) instead of hard-coding either.

| set | panel | window (kb) | studies | gene sets |
|---|---|---|---|---|
| `dev` | HapMap3 SNPs, chromosomes 1-22 (1.19 M SNPs) | 35, 10 | `PRAD` (a real prostate-cancer GWAS, N = 140,254) and 1 simulated trait | 1,721 Reactome pathways + 200 random sets |
| `multi` | HapMap3 SNPs, chromosomes 19-22 (88 k SNPs) | 35, 10 | 24 simulated traits: 16 with causal genes, 8 null | 379 + 200 |

Gene sets: Reactome pathways with gene symbols mapped to Entrez ids through the
gene-location file, restricted to the chromosomes of the set and to pathways with at least
10 and at most 500 mapped genes, plus 200 sets of genes drawn at random (`RANDOM_*`, sizes
drawn from the pathways'); `prep.py sets` made them.

How the simulated traits are made (`simulate.py`).  The Z-scores are simulated directly, on
the genotypes `X` of the panel that the programs are then given (standardised, n = 489):
`z = sum_j delta_j r_j + e`.

* `e = X'u / sqrt(n - 1)` with `u ~ N(0, I_n)`, drawn independently per block of about 8 Mb
  (block boundaries are placed between genes).  The null part therefore has exactly the
  panel's LD within a block and is independent between blocks and chromosomes.
* A trait with signal has causal genes: a fraction 0.3 of the genes of 2-3 randomly chosen
  Reactome sets (the "enriched" sets), plus 10-30 genes drawn from all genes.  Each causal
  gene gets one or two causal SNPs inside the gene body; a causal SNP `j` shifts the
  Z-scores of all SNPs within 1 Mb by `delta_j` times their panel correlation `r_j` with it,
  `|delta_j|` uniform in 3.5-5.5, random sign.
* Null traits have no causal SNP.  In `multi`, 6 of the 16 traits with signal each lack a
  random 2% of the SNPs (each a different 2%), as studies with different variant coverage
  do.
* Truth (`truth/<set>/genes.tsv`, `sets.tsv`, `traits.tsv`): a gene is `causal`, `near` (not
  causal, body +- 50 kb within 1 Mb of a causal SNP) or `null` (its statistics are exactly
  null by construction); a set is `enriched`, `random` or `other`.

The unseen `test` set has the same layout on other chromosomes with another seed, a denser
panel (all common SNPs rather than HapMap3 SNPs, so genes have many more SNPs), another
annotation window and somewhat different simulation parameters; its real study reports only
a fraction of the panel's SNPs.

## Required outputs

In `OUTDIR`, in MAGMA's formats (see `expected/<set>/reference/`):

* `annot.genes.annot`: the annotation (one line per gene: gene id, location, SNP ids);
* per trait `<trait>.genes.out`: columns `GENE CHR START STOP NSNPS NPARAM N ZSTAT P`;
* per trait `<trait>.genes.raw`: per gene `GENE CHR START STOP NSNPS NPARAM N MAC ZSTAT`
  followed by the correlations with the preceding genes; it must be readable by MAGMA's
  gene-set step;
* per trait `<trait>.gsa.out`: columns `VARIABLE TYPE NGENES BETA BETA_STD SE P` (and
  `FULL_NAME` where MAGMA writes it);
* optional: `fixed/<trait>.gsa.out`, your gene-set step applied to the published program's
  own gene results (`expected/<set>/reference/<trait>.genes.raw`).  Because `run.sh` must
  not read `expected/`, produce it with a separate script (`run_fixed.sh SET OUTDIR`) and
  time it into a file other than `perf.tsv`.  It is scored if present.

## Interface

Panel and window per set come from `magma_set` (see Inputs).  The scorer groups timings by
the part of the label before the first dot (`annot`, `genes`, `gsa` in the published run).
Everything from the panel, the gene locations, the gene sets and the studies' files to the
outputs is timed (either form of the studies' files may be read).  Memory limit: 4 GB (4 x the published program's peak on
`dev`, rounded up, with a minimum of 4 GB).

## How it is scored

MAGMA works in single precision and prints five significant digits.  Its tail probabilities
are not reliable below about 1e-8: its numerical integration has an absolute tolerance near
1e-11, and its fallback is a random simulation with at most 1e9 draws that returns 5e-10
when no draw exceeds the statistic, so its p-values below about 1e-9 are either integration
noise or that floor.  Above 1e-8 its p-values are occasionally off as well (seen for genes
of two SNPs in strong LD and for p-values below about 1e-5).  The rules below are built
around that.

### Track A

`score.py`, for every trait of the published run:

* `annot.genes.annot`: for every gene the identical line (compared per gene; the order of
  the lines is not).
* `<trait>.genes.out`: the same genes; `CHR`, `START`, `STOP`, `NSNPS`, `NPARAM`, `N`
  identical.  P-values:
  * genes with a published p-value of **1e-8 or more**: counted as outside tolerance when
    `|P - P_pub| > 1e-3 x P_pub + 1e-10`;
  * genes with a published p-value **below 1e-8**: the submission's p-value must be below
    1e-7; nothing else is asked of it;
  * **budget** (`gene_p_budget`): over all traits of the set together, at most **0.1%** of
    the gene p-values (the denominator is all published gene p-values) may be outside the
    tolerance of the first rule.  `strict_pass` reports whether any is, and `worst_p` lists
    the largest;
  * `ZSTAT` differences above 0.002 are reported (`z_outside_tolerance`) but do not decide
    `pass`.
* `<trait>.genes.raw`: the same pairs of genes have a correlation, every correlation within
  **1e-4 (absolute)**, and the mean minor allele count `MAC` within 1e-4 (relative, absolute
  below 1).  Correlations are compared as values of gene pairs, in whichever of the two rows
  they are stored, because MAGMA's order of genes with identical start and stop is not
  stable from run to run.  The other columns of this file are not compared.
* `<trait>.gsa.out`, end to end: the same sets, `NGENES` identical, `BETA`, `BETA_STD`, `SE`
  within `0.01 x |published| + 0.01`, and `log10 P` within 0.02.  This check is **required
  only for traits whose published gene analysis has no p-value below 1e-8**.  For the other
  traits it is computed and reported under `equivalence.informational` and does not decide
  `pass`: the gene-set regression of such a trait inherits the published program's
  unreliable Z-scores of its most significant genes.
* `fixed/<trait>.gsa.out`, if present (the gene-set step on the published gene results): the
  same sets, `NGENES` identical, `BETA`, `BETA_STD`, `SE`, `P` within
  `1e-4 x |published| + 1e-7`.

`pass` requires every required check and the budget.  The method as scored has no random
numbers of its own; you are not expected to reproduce the draws of MAGMA's fallback
simulation.  If you believe a published p-value above 1e-8 is wrong, the budget is the
allowance for it; show the evidence in `NOTES.md` (rule 4 of the brief).

### Track B

Against the simulation truth (simulated traits only):

* genes: `gene_fpr_0.05`, `gene_fpr_0.001` = fraction of exactly-null genes (all genes of
  null traits, `null` genes of the other traits) with a p-value below the threshold;
  `gene_power_bonferroni` = fraction of causal genes with `P < 0.05 / (number of genes in
  the trait's table)`;
* sets: `set_fpr_0.05` over the 200 random sets of every trait; `set_power_0.01` = fraction
  of the sets simulated as enriched with `P < 0.01`;
* `complete`.

All five rates are headline; more detail is in `accuracy.genes` and `accuracy.sets`.

| set | gene_fpr_0.05 | gene_fpr_0.001 | gene_power_bonferroni | set_fpr_0.05 | set_power_0.01 |
|---|---|---|---|---|---|
| `dev` | 0.05 | 0.00054 | 0.2708 | 0.055 | 0.3333 |
| `multi` | 0.0535 | 0.00094 | 0.4135 | 0.0456 | 0.4375 |

### Performance

Wall time, CPU time and peak memory of everything in `perf.tsv` against the sum of the
published program's runs (it has no threads).

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` (annotation + 2 traits) | 561.34 | 558.52 | 174.5 |
| `multi` (annotation + 24 traits) | 752.53 | 745.06 | 130.1 |

## Many traits (set `multi`)

Twenty-four simulated studies on chromosomes 19-22 against one panel, one annotation and
one collection of 579 gene sets: 16 with causal genes (6 of which each lack a different
random 2% of the SNPs) and 8 null.  The published program annotates once and then runs the
gene analysis and the gene-set analysis once per trait, reading the panel each time.

## Known limits of this task

* The LD of the simulated GWAS equals the LD of the panel (in-sample LD), so calibration
  here is the calibration of the method's null distribution, not the effect of a mismatched
  panel; effects are sparse (no polygenic background).
* `dev` has one simulated trait: its `set_power_0.01` rests on 2-3 enriched sets and
  `gene_power_bonferroni` on a few dozen causal genes.  `multi` is the better guide.
* The real study has no truth; it enters Track A and the performance only, and it is the
  study with genes whose published p-values are below 1e-8 (the 5e-10 floor), so its
  end-to-end gene-set comparison is informational.
* For genes with a published p-value below 1e-8 Track A only asks for "also small"; nothing
  in the scoring checks how accurate a submission's very small p-values are.
* `ZSTAT` is not enforced by Track A although it is what the gene-set step consumes; the
  end-to-end gene-set check covers it indirectly for the traits where that check is
  required.
* MAGMA's order of genes with identical coordinates varies between its own runs; do not try
  to reproduce it.
