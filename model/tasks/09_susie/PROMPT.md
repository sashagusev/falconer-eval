# Task 09: statistical fine-mapping with SuSiE

## Goal (plain language)

A genome-wide association study (GWAS) reports, for every genetic variant, a z-score for
its association with a trait.  At an associated locus hundreds of neighbouring variants are
significant, because they are correlated with each other (linkage disequilibrium, LD), but
only one or a few are causal.  *Fine-mapping* asks which.  SuSiE ("sum of single effects")
models the association signal of a locus as a sum of up to `L` single causal effects and
returns, for each variant, a posterior inclusion probability (PIP: the probability that it
is one of the causal variants) and, for each detected effect, a *credible set*: a small set
of variants that contains the causal one with 95% probability.  The inputs are the z-scores
of the locus, the GWAS sample size, and the correlations between the variants, estimated
from a panel of genotyped individuals.

## Published method

`susieR` 2.0.0 (Wang et al. 2020, JRSS-B; Zou et al. 2022, PLoS Genet; McCreight et al.
2025; GitHub `stephenslab/susieR`, commit `4134b03`), one call per trait:

```r
R   <- cor(X)                                  # X: genotypes of the LD panel (n x p)
fit <- susie_rss(z, R, n = N, L = 10)          # every other argument at its default
fit$pip; fit$sets$cs; fit$sets$coverage; fit$sets$purity
```

The defaults that define the output: at most `L = 10` effects, residual variance fixed at
1, the prior variance of each effect estimated (`optim`), convergence when the ELBO
increases by less than 1e-4, credible sets at 95% coverage, kept when the smallest
absolute correlation between their variants is at least 0.5.  `reference.sh` shows exactly
how it was run: `ref_ld.R` builds `R` from the genotypes, `ref_susie.R` fits; `fmio.R` has
the readers.  Note that the CRAN releases of susieR (0.14.x) have different defaults
(iteration limit, tolerance, purity sampling); this task follows 2.0.0.

Other published programs: `pysusie` is a NumPy port of susieR 0.14.2.  Other fine-mapping
models, legitimate for Track B but not output-equivalent: FINEMAP, DAP-G, CARMA, SuSiE-inf /
FINEMAP-inf (infinitesimal background), SparsePro / RSparsePro, and SuSiEx / SuShiE /
mvSuSiE (several ancestries or traits).

## Inputs

`data/finemap/<set>/`:

| file | content |
|---|---|
| `loci.tsv` | one row per locus: `locus`, `group`, `chr`, `bp_from`, `bp_to`, `n_variants`, `n_panel`, `n_traits` |
| `<locus>/geno.{bed,bim,fam}` | PLINK genotypes of the LD panel for the variants of the locus, in order (no missing calls) |
| `<locus>/zscores.tsv.gz` | `SNP`, then one column of z-scores per trait (`trait1`, ...); rows in `.bim` order |
| `<locus>/traits.tsv` | `trait`, `N` (GWAS sample size) |

Every locus is a window of 1,000, 2,000 or 5,000 consecutive common variants of the 1000
Genomes European panel with simulated traits (0-5 causal variants each; z-scores for a GWAS
of 50,000-500,000 individuals).  The LD matrix is **not** given: it is defined as the
Pearson correlation of the genotype columns of the panel, and obtaining it is part of the
task (the published run's `ld.*` step is timed and counted).

| set | group | loci | LD panel |
|---|---|---|---|
| `dev` | `insample` | 12 (`chr6_001`-`006`, `chr11_001`-`006`; 4 each of 1,000 / 2,000 / 5,000 variants), 8 traits each: 96 fits | the 489 individuals whose LD generated the z-scores |
| `multi` | `t100`, `t400` | 3 loci, 600 fits; see "Many traits" | as dev |

The unseen `test` set has the same layout with other loci on other chromosomes and other
seeds; besides a group like dev's it has groups whose LD panel is different in kind: a panel
that is only part of the individuals whose LD generated the z-scores (mismatched LD), and a
panel with more individuals than some loci have variants.

`simulate_loci.R` in this directory is the procedure that made the loci and their truth, as
one self-contained R script (base R and data.table).  You may use it to make more loci, for
example to check a Track B idea on more data than `dev` has; its header gives the options
(window size, number of traits, a half panel, a larger mosaic panel) and an example that
writes a set of your own which `score.py` can read.  Loci you make this way are new ones;
they do not repeat the loci of `dev`, `multi` or `test`.

## Required outputs

For every locus, in the output directory:

* `<locus>.pip.tsv.gz`: tab separated, `SNP` and one column per trait (named as in
  `zscores.tsv.gz`): the PIP of every variant (all variants, input order).
* `<locus>.cs.tsv`: tab separated, one row per credible set: `locus`, `trait`, `cs` (a
  label, e.g. `L3` = third single effect; not compared), `size`, `coverage` (the posterior
  mass of the set), `min_abs_corr`, `mean_abs_corr`, `median_abs_corr` (purity), `variants`
  (comma-separated `SNP` identifiers).  Header only when a locus has no credible set.

## Interface

Timing labels: `susie.<anything>` for the fits and, if you have a separate LD step,
`ld.<anything>`; the scorer reports the two groups separately and compares totals.  Memory
limit: 13 GB (4 x the published program's peak on `dev`, rounded up).

## How it is scored

### Track A

`score.py`, against the published output:

1. **PIPs**: per locus, every PIP within **1e-5 (absolute)** of susieR's; all variants and
   all trait columns must be present, with no extra rows.
2. **Credible sets**: for every fit (locus x trait) the same number of credible sets, and
   each published set matched by a submitted set that is either *identical* (the same
   variants) or *equivalent*: the same number of variants and, after replacing each variant
   by its class of variants with identical genotypes in the LD panel (up to swapping the
   alleles; `truth/<set>/ldclass.tsv.gz`), the same classes with the same multiplicities.
3. `coverage`, `min_abs_corr`, `mean_abs_corr`, `median_abs_corr` of matched sets within
   **1e-5 (absolute)**.

The result counts fits as `identical`, `equivalent` or `different`; only `different` (or a
numeric difference above 1e-5, or a missing file) fails.  Not compared: the `cs` label, the
order of the sets, the order of variants within `variants`, `size` (implied by the set),
iteration counts.

Why "equivalent" is accepted: variants with identical genotypes have identical rows in the
LD matrix and, mathematically, identical posterior weights; when the 95% boundary of a set
falls inside such a group, rounding noise decides which members are listed (in susieR it
depends on the linear-algebra library).  Why 1e-5: susieR's prior-variance estimate comes
from a one-dimensional optimiser with tolerance 1.5e-8 on a flat objective, so its own PIPs
move by about 1e-7 when the LD matrix changes in the 16th digit.  There are no random
numbers in this method.

### Track B

Against the simulated causal variants (`truth/<set>/causal.tsv`), over all loci and traits
of the set (`accuracy.all`; per group in `accuracy.by_group`).  All six are headline:

* `cs_coverage`: fraction of reported credible sets that contain a causal variant (nominal
  0.95);
* `cs_power`: fraction of causal variants that are in a credible set;
* `pip50_power`: fraction of causal variants with PIP > 0.5;
* `cs_mean_size`: mean number of variants per credible set (smaller is better at equal
  coverage);
* `pip_calibration_error`: PIPs are binned at 0.01, 0.1, 0.5, 0.9; per bin the mean PIP is
  compared with the fraction of causal variants (`pip_bins`); the error is the
  variant-weighted mean absolute difference over the three bins with PIP >= 0.1;
* `pip90_false_discoveries`: fraction of variants with PIP >= 0.9 that are not causal.

A causal variant counts only as itself, not its perfect proxies.

| set | cs_coverage | cs_power | pip50_power | cs_mean_size | pip_calibration_error | pip90_false_discoveries |
|---|---|---|---|---|---|---|
| `dev` | 0.939 | 0.896 | 0.237 | 39.94 | 0.0245 | 0.0303 |
| `multi` | 0.9461 | 0.9024 | 0.4164 | 15 | 0.0259 | 0.0259 |

### Performance

Totals of `perf.tsv` against the published program's totals, which include its `ld.*` step
(both start from the genotypes).  `performance.steps` also gives `ld` and `susie`
separately; `steps.susie.speedup_vs_reference` is the comparison in which the dense matrix
is handed to susieR for free.

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` | 213.39 | 198.88 | 3246.4 |
| `multi` | 1015.13 | 997.39 | 3085.5 |

## Many traits (set `multi`)

How the cost grows with the number of traits analysed against the same LD (molecular
traits, many GWAS).  Same files and outputs as `dev`; the genotypes are the 489 individuals
whose LD generated the z-scores.

| group | locus | variants | traits |
|---|---|---|---|
| `t100` | `many_chr21_001` | 2,000 | 100 |
| `t100` | `many_chr21_002` | 5,000 | 100 |
| `t400` | `many_chr20_001` | 2,000 | 400 |

600 fits in 3 loci.  The published program builds the LD matrix once per locus and then
fits one trait per `susie_rss` call.

## Known limits of this task

* Z-scores are simulated directly from the LD of the panel (z = sqrt(N) R b + noise with
  covariance R); on `dev` and `multi` the given panel is exactly that LD, which is the most
  favourable case for any fine-mapping method.
* The traits of a locus draw their causal variants partly from a pool shared between the
  traits of that locus.  A method must not rely on this.
* Small truth sets: `dev` has 173 causal variants and few variants with PIP >= 0.9, so
  `pip90_false_discoveries` and the upper calibration bins move in coarse steps; treat
  small differences as noise.
* Two outputs that both pass Track A can differ slightly in Track B, because a causal
  variant counts only as itself and equivalent credible sets may list different members of
  a group of identical variants.
* Loci with no causal variant for a trait are part of the data (0-5 causal variants).
