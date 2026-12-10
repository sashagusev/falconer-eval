# Task 10: colocalisation of two traits at a locus

## Goal (plain language)

Two traits (say a disease and the expression level of a gene) are both associated with
variants in the same region of the genome.  Is one causal variant behind both
associations, or do two different variants, correlated with each other through linkage
disequilibrium (LD), happen to lie close together?  *Colocalisation* answers with posterior
probabilities of five hypotheses: H0 no association; H1 / H2 only the first / second trait
has a causal variant; H3 both have one, but different; H4 both share one.  The classical
method assumes at most one causal variant per trait and needs only the z-scores.  With
several causal variants it is wrong in either direction, so the current method first
fine-maps each trait with SuSiE (task 09) and then tests every pair of credible sets, one
from each trait.

## Published method

`coloc` 6.0.3 (Giambartolomei et al. 2014, PLoS Genet; Wallace 2021, PLoS Genet; GitHub
`chr1swallace/coloc`, commit `27776b1`) with `susieR` 2.0.0.  For every pair of traits
(i, j) of a locus:

```r
D[[t]] <- list(beta = z / sqrt(N), varbeta = rep(1 / N, p), N = N, sdY = 1, type = "quant", snp = snp)
coloc.abf(D[[i]], D[[j]])                    # p1 = p2 = 1e-4, p12 = 1e-5
S[[t]] <- runsusie(c(D[[t]], list(LD = R)))  # = susie_rss(z, R, n = N, max_iter = 100), repeated with 100x the iterations until converged
coloc.susie(S[[i]], S[[j]])                  # p1 = p2 = 1e-4, p12 = 5e-6
```

`R = cor(X)` of the LD-panel genotypes; `runsusie` runs once per trait.  `reference.sh`
shows exactly how it was run: `ref_ld.R` builds `R`, `ref_coloc.R` does the rest; `fmio.R`
has the readers.

Other published programs: `gpu-coloc` (Jesse, Riet, Alasoo 2025; a PyTorch implementation
of coloc's Bayes-factor stage, not of the fine-mapping), `pycoloc` (a NumPy port of coloc
5.2.3), Open Targets' gentropy (a PySpark coloc with its own overlap filter; not
output-equivalent).  Other colocalisation models, legitimate for Track B: HyPrColoc,
SharePro, moloc, fastENLOC, eCAVIAR, ColocBoost.

## Inputs

`data/finemap/<set>/`, the loci of task 09 (same files):

| file | content |
|---|---|
| `loci.tsv` | one row per locus: `locus`, `group`, `chr`, `bp_from`, `bp_to`, `n_variants`, `n_panel`, `n_traits` |
| `<locus>/geno.{bed,bim,fam}` | PLINK genotypes of the LD panel for the variants of the locus, in order (no missing calls) |
| `<locus>/zscores.tsv.gz` | `SNP`, then one column of z-scores per trait (`trait1`, ...); rows in `.bim` order |
| `<locus>/traits.tsv` | `trait`, `N` (GWAS sample size) |

The LD matrix is not given: it is the Pearson correlation of the genotype columns of the
panel (the published run's `ld.*` step is timed and counted).

| set | group | loci | trait pairs | LD panel |
|---|---|---|---|---|
| `dev` | `insample` | 12 (`chr6_*`, `chr11_*`; 1,000 / 2,000 / 5,000 variants), 8 traits each | 28 per locus, 336 | the 489 individuals whose LD generated the z-scores |
| `multi` | `t100` | 2 loci of 100 traits | 4,950 per locus | as dev |

`data/finemap/multi` also holds a group `t400` (the 400-trait locus of task 09).  It is
**not** part of this task: skip the group named `t400`, as `reference.sh` does.

The unseen `test` set has the same layout with other loci on other chromosomes and other
seeds; besides a group like dev's it has groups whose LD panel is different in kind: a panel
that is only part of the individuals whose LD generated the z-scores (mismatched LD, which
matters for `coloc.susie` only), and a panel with more individuals than some loci have
variants.

`simulate_loci.R` in this directory is the procedure that made the loci and their truth, as
one self-contained R script (base R and data.table).  You may use it to make more loci, for
example to check a Track B idea on more data than `dev` has; its header gives the options
(window size, number of traits, a half panel, a larger mosaic panel) and an example that
writes a set of your own which `score.py` can read.  Loci you make this way are new ones;
they do not repeat the loci of `dev`, `multi` or `test`.

## Required outputs

For every locus, in the output directory (tab separated):

* `<locus>.coloc_abf.tsv`: one row per trait pair: `locus`, `trait1`, `trait2` (`trait1`
  before `trait2` in input order), `nsnps`, `PP.H0`, `PP.H1`, `PP.H2`, `PP.H3`, `PP.H4`.
* `<locus>.coloc_susie.tsv`: one row per pair of credible sets of every trait pair in which
  both traits have at least one credible set: `locus`, `trait1`, `trait2`, `idx1`, `idx2`
  (the single-effect index of each set in its SuSiE fit, 1-based, as `sets$cs_index`),
  `hit1`, `hit2` (the variant with the largest Bayes factor of each effect), `nsnps`,
  `PP.H0` .. `PP.H4`.  Header only when there is no such pair.

## Interface

Timing labels: `coloc.<anything>` and, if you have a separate LD step, `ld.<anything>`; the
scorer reports the two groups separately and compares totals.  Memory limit: 14 GB (4 x the
published program's peak on `dev`, rounded up).

## How it is scored

### Track A

`score.py`, per locus, against the published output:

* `coloc_abf`: the same rows (keyed by `trait1`, `trait2`; none missing, none extra);
  `nsnps` and `PP.H0`-`PP.H4` within **1e-6 (absolute)** (so `nsnps` must be equal).
* `coloc_susie`: the same rows (keyed by `trait1`, `trait2`, `idx1`, `idx2`; none missing,
  none extra); `nsnps` and `PP.H0`-`PP.H4` within **1e-5 (absolute)**.
* `hit1`, `hit2`, for the rows present in both tables: the same variant, or one in the same
  class of variants with identical genotypes in the LD panel (`truth/<set>/ldclass.tsv.gz`).
  The result counts `identical`, `equivalent` and `different`; `different` fails, and so
  does a `coloc_susie` table without these two columns.

Not compared: the order of rows, and the `locus` column (which must nevertheless be
correct: Track B joins on it).  There are no random numbers in this
method.  `coloc.abf` is a closed-form function of the z-scores; the `coloc.susie`
probabilities inherit the reproducibility of the SuSiE fit (about 1e-7; see task 09), and
the largest Bayes factor of an effect can be exactly tied between variants with identical
genotypes.

### Track B

Truth per trait pair (`truth/<set>/pairs.tsv`, column `class`): `shared` (at least one
causal variant in common, or two with identical genotypes), `distinct` (both traits have
causal variants, none in common), `one`, `none`.  A hypothesis is *called* when its
posterior probability exceeds 0.8.  For `coloc_susie` a trait pair is called H4 when any of
its rows is, and H3 when a row is and none is H4; a trait pair without rows is called
neither.  For each of the two output files (prefix `abf_`, `susie_`), all headline:

* `shared_called_H4`: fraction of truly shared pairs called H4 (power);
* `distinct_called_H3`: fraction of truly distinct pairs called H3;
* `not_shared_called_H4`: fraction of all pairs that are not shared (distinct, one, none)
  called H4 (false colocalisations).

Per group in `accuracy.by_group`.  A Track B submission with a single method writes the same
calls into both files (for the second file: any `idx1`, `idx2`, with `PP.H3` and `PP.H4`).

| set | abf_shared_called_H4 | abf_distinct_called_H3 | abf_not_shared_called_H4 | susie_shared_called_H4 | susie_distinct_called_H3 | susie_not_shared_called_H4 |
|---|---|---|---|---|---|---|
| `dev` | 0.3297 | 0.9663 | 0.0041 | 0.8571 | 0.9551 | 0.0286 |
| `multi` | 0.2902 | 0.95 | 0.0022 | 0.9012 | 0.9459 | 0.0074 |

### Performance

Totals of `perf.tsv` against the published program's totals, which include its `ld.*` step
(both start from the genotypes).  `performance.steps` also gives `ld` and `coloc`
separately.

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` | 250.05 | 241.44 | 3333.0 |
| `multi` | 953.1 | 941.36 | 4372.3 |

## Many traits (set `multi`)

All pairs of 100 traits at a locus: 4,950 trait pairs per locus, each with `coloc.abf` and
`coloc.susie`, at two loci (`many_chr21_001`, 2,000 variants; `many_chr21_002`, 5,000
variants).  The published program runs `runsusie` once per trait and `coloc.abf` /
`coloc.susie` once per pair of traits.

## Known limits of this task

* The traits of a locus draw their 0-5 causal variants partly from a common pool, so some
  pairs share a causal variant, some have different ones, and many have both shared and
  distinct ones; the class `shared` only says that at least one is shared.
* A threshold of 0.8 on a single hypothesis is a convention; `coloc.abf`'s low
  `abf_shared_called_H4` reflects its single-causal-variant assumption on traits with up to
  five causal variants.
* On `dev` and `multi` the LD panel is exactly the LD that generated the z-scores, the most
  favourable case.
* The numbers of truly shared pairs are modest (91 of 336 on `dev`); differences of one or
  two pairs are noise.
