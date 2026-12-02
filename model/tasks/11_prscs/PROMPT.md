# Task 11: polygenic scores by PRS-CS

## Goal (plain language)

A genome-wide association study (GWAS) reports, for each genetic variant separately, how
strongly it is associated with a trait.  A *polygenic score* predicts the trait of a new
person as a weighted sum of their variants.  The per-variant GWAS effects are poor weights:
neighbouring variants are correlated ("linkage disequilibrium", LD), so one causal variant
shows up at many, and most effects are noise.  PRS-CS computes better weights from the GWAS
summary statistics and an LD reference panel alone: a Bayesian regression in which every
variant has its own shrinkage ("continuous shrinkage" prior), fitted by a Markov chain Monte
Carlo (Gibbs) sampler that works through the genome in blocks of a few hundred to 1,500
correlated variants.  The output is the posterior mean effect of every variant.

## Published method

PRS-CS, Ge et al., *Nat Commun* 2019; program `PRScs.py` (GitHub `getian107/PRScs`, commit
`fbc9ec0`), run with Python 3.12.12, NumPy 2.3.4, SciPy 1.16.2, h5py 3.16.0, one BLAS
thread, default settings (`a = 1`, `b = 0.5`, global shrinkage `phi` learnt from the data,
1,000 iterations, 500 burn-in, thinning 5) and `--seed=1`, one run per trait.
`reference.sh` shows exactly how it was run.

Other published programs: PolygenicRiskScores.jl (Faucon et al. 2022) is a Julia port of the
same estimator (statistically equivalent, not output-identical).  Different estimators for
the same goal, which is what Track B is for: LDpred2, lassosum, SBayesR / SBayesRC, SDPR,
VIPRS, PRS-Bridge, DBSLMM, MegaPRS.  None of them was run on these sets.

## Inputs

`data/prscs/`:

| file | content |
|---|---|
| `ldblk_1kg_eur/ldblk_1kg_chr{21,22}.hdf5`, `ldblk_1kg_eur/snpinfo_1kg_hm3` | the official PRS-CS LD reference panel (1000 Genomes Phase 3 Europeans, HapMap3 variants), two chromosomes; one LD matrix per block |
| `<set>/target.bim` | the variants of the target data set (PLINK `.bim`; passed as `--bim_prefix=<set>/target`) |
| `<set>/<trait>.txt` | GWAS summary statistics of one trait in one of PRS-CS's layouts (`SNP A1 A2`, then `BETA` or `OR`, then `SE` or `P`) |
| `<set>/traits.tsv` | `trait chrom n_gwas sumstats`: the traits of the set, their chromosome, GWAS sample size and file |

| set | region | variants (target / in the LD panel) | traits: regional h2, GWAS N, causal fraction, layout, variants missing |
|---|---|---|---|
| `dev` | chromosome 22, LD blocks 1-6 of the panel (16.5-25.0 Mb) | 3,368 / 3,118 | `d1` 0.010, 200k, 1%, BETA+SE; `d2` 0.005, 100k, 10%, BETA+P; `d3` 0.020, 50k, 0.3%, OR+SE; `d4` 0.010, 500k, 100%, BETA+SE, 3% missing |
| `multi` | as dev (other seed) | 3,368 / 3,118 | 10 traits `m01`-`m10`; see "Many traits" |

The sets are defined in `design.py` and simulated by `simulate.py`.  The summary statistics
are simulated on the genotypes of 489 Europeans of 1000 Genomes (HapMap3 variants; not the
same files as the LD panel): marginal effects with mean `R b` and covariance `R / N`, `R` the
LD of those genotypes across the whole region, `b` sparse with frequency-dependent variance.
30% of the variants of every file have their two alleles swapped relative to `target.bim`.
The heritabilities, causal fractions and causal effects are in `truth/<set>/`
(`traits.tsv`, `effects.tsv`).  Held-out individuals, used by the scorer only
(`truth/<set>/target.npz`): 2,000 simulated people, each a mosaic of the 489 (every 0.5-cM
segment copied from a random one of them), with their true genetic values.

A region instead of a genome keeps the published program at about two minutes per trait;
the sampler treats LD blocks independently, so nothing about the method changes with the
number of blocks.

The unseen `test` set has the same layout on a region of another chromosome of the panel,
with other seeds and traits with other heritabilities, sample sizes, causal fractions,
layouts and missingness.

## Required outputs

For every trait `T` of the set (chromosome `C` from `traits.tsv`), PRS-CS's own file:

* `T_pst_eff_a1_b0.5_phiauto_chrC.txt`: tab separated, no header, columns
  `CHR SNP BP A1 A2 effect`, one line per variant present in the summary statistics, the
  target `.bim` and the LD panel.  `effect` is the posterior mean per-allele effect of `A1`
  (printed by PRS-CS with 7 significant digits).

## Interface

Reading the inputs is part of the timed command.  Memory limit: 4 GB (4 x the published
program's peak on `dev`, rounded up, with a minimum of 4 GB).

## How it is scored

### Track A

PRS-CS is a random algorithm: two correct runs with different random numbers give different
weights (on these sets the weights of two seeds of `PRScs.py` correlate 0.74-0.99 depending
on the trait, the resulting scores 0.98-0.999).  A trait passes at **either** of two levels,
and `equivalence` reports which; the task passes when every trait passes.

1. **Same chain** (`same_chain`): the same variants (none missing, none extra) and every
   column equal to that of `PRScs.py --seed=1`: `CHR`, `BP` and `effect` within
   |difference| <= 1e-12 + 1e-6 x |published value|, `A1` and `A2` as strings.  This needs
   NumPy's legacy random stream consumed in the same order and floating-point arithmetic
   that takes the same accept / reject decisions.  `byte_identical` is reported too, for
   information.
2. **Statistically the same sampler** (`statistical`), judged against independent chains of
   the published program: seed 1 (`expected/<set>/reference`) and seeds 2-4
   (`calib/<set>/seed<k>/`, produced by `calib.sh`; at least three chains in total are
   needed for this level to be evaluated).  Weight vectors are aligned to the alleles of the
   held-out data (sign flipped when `A1` is its second allele, zero for a variant without a
   weight or with other alleles); `PRS` is the score in the 2,000 held-out individuals.
   With K chains:
   * (a) the mean correlation of the submission's PRS with the K published PRS is at least
     `2 x min - max` of their K(K-1)/2 pairwise correlations (the smallest, lowered by the
     range they span);
   * (b) the same for the weight vectors;
   * (c) the slope of the regression through the origin of the submission's PRS on the mean
     of the K published PRS differs from 1 by no more than twice the largest such deviation
     of a published chain regressed on the mean of the other K - 1.

Either level is a full Track A pass.  `equivalence.same_chain_all` says whether every trait
passed at level 1.

### Track B

For each trait, `r2_relative` = squared correlation between the polygenic score and the true
genetic value in the held-out individuals (the fraction of the best achievable prediction; 1
= the true effects), and `r2` = `r2_relative` x regional h2 (the variance of the trait
explained).  Variants without a weight count as zero; a missing trait counts as zero.
Headline: the means over the traits of the set, `r2_relative_mean` and `r2_mean`.

| set | r2_relative_mean | r2_mean |
|---|---|---|
| `dev` | 0.5767 | 0.006934 |
| `multi` | 0.5789 | 0.007462 |

For orientation, on `dev` the four chains of the published program differ in `r2_relative`
by up to about 0.01 for a trait.

### Performance

Wall time, CPU time and peak memory of everything in `perf.tsv` against the sum of the
published program's runs.

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` (4 runs) | 463.15 | 459.31 | 253.9 |
| `multi` (10 runs) | 1139.84 | 1134.57 | 254.7 |

## Many traits (set `multi`)

Ten traits on the region of `dev` (chromosome 22, LD blocks 1-6), with other causal effects
and other held-out individuals: regional h2 0.003-0.03, GWAS N 30k-1M, 0.3%-100% of the
variants causal, all four file layouts, 0-10% of the variants missing (`design.py`).  The
published program has no multi-trait mode and is run once per trait.  Scoring is that of
`dev` (Track A per trait at the same two levels, with calibration chains in `calib/multi`;
Track B means over the ten traits).

## Known limits of this task

* The headline rests on 4 traits (`dev`) or 10 (`multi`); chain-to-chain variation of the
  published program is about 0.01 in `r2_relative` per trait, so smaller differences are
  noise.
* The held-out individuals are mosaics of the same 489 people the summary statistics were
  simulated on, so the LD of the target matches the LD behind the GWAS; the LD reference
  panel is a different sample.  Real target data are less favourable.
* The region is a few megabases of one chromosome.  `r2` values are therefore small in
  absolute terms (regional h2 of 0.3%-3%).
* Level 2 of Track A depends on the calibration chains: with only four published chains the
  thresholds themselves are noisy, and they are different for every trait.
