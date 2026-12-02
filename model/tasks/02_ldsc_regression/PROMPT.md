# Task 02: LD Score regression (heritability, enrichment, genetic correlation)

## Goal (plain language)

A genome-wide association study (GWAS) reports, for each of about a million genetic
variants, a test statistic for its association with a trait.  Because neighbouring variants
are correlated, a variant's statistic also reflects the effects of its neighbours: variants
with more correlated neighbours (a higher *LD Score*, task 01) have larger statistics on
average.  LD Score regression fits that relationship: the slope gives the *heritability*
(the fraction of trait variation explained by all common variants together), the intercept
absorbs confounding.  With one LD Score per functional annotation the same regression splits
the heritability by annotation (*partitioned heritability*, *enrichment*); with the product
of two traits' statistics it gives their *genetic correlation*.  Standard errors come from a
block jackknife (the fit is repeated with each of 200 blocks of the genome left out).

The inputs are text tables of about a million rows per trait and per reference file.

## Published method

`ldsc.py --h2` and `ldsc.py --rg` of LDSC version 1.0.1 under Python 2.7 (Bulik-Sullivan et
al. 2015 *Nat Genet* 47:291 and 47:1236; Finucane et al. 2015 *Nat Genet* 47:1228).
`reference.sh` (with `sets.sh`) shows exactly how it was run:

* univariate heritability: `--h2 <trait> --ref-ld-chr eur_w_ld_chr/ --w-ld-chr eur_w_ld_chr/`
* partitioned heritability: `--h2 <trait> --ref-ld-chr baselineLD. --w-ld-chr
  weights.hm3_noMHC. --overlap-annot --frqfile-chr 1000G.EUR.QC. --print-coefficients`
* genetic correlation: `--rg <trait1>,<trait2>,...` (the first trait against each of the
  others) with the univariate reference files.

CBIIT maintains a Python 3 port of `ldsc.py`.  Related estimators exist that are not
drop-in replacements because they use other weights, windows or likelihoods and give other
numbers (PLINK 2's `ldsc` utility, ldsc-rs, GenomicSEM `ldsc()`, bigsnpr `snp_ldsc`, LDAK
SumHer, HDL).

## Inputs

Reference files, `data/ldsc/`, all 22 autosomes (public LDSC reference data):

| file | content |
|---|---|
| `eur_w_ld_chr/<chr>.l2.ldscore.gz`, `.l2.M_5_50` | one LD Score per HapMap3 variant (European), number of common variants |
| `baselineLD.<chr>.l2.ldscore.gz`, `.l2.M`, `.l2.M_5_50`, `.annot.gz` | baseline-LD v2.2: 97 annotation LD Scores, annotation sums, the annotations themselves |
| `weights.hm3_noMHC.<chr>.l2.ldscore.gz` | regression weights (LD Scores among the regression variants) |
| `1000G.EUR.QC.<chr>.frq` | allele frequencies of the reference panel |

Summary statistics, `data/ldsc/sumstats/<set>/<trait>.sumstats.gz`: tab-separated `SNP A1 A2
N Z` as written by LDSC's `munge_sumstats.py`.  Some traits have swapped alleles, alleles
given on the other strand, missing rows, rows with empty fields and a sample size `N` that
varies between variants.

What is run on each set is defined in `sets.sh`:

| | dev | multi |
|---|---|---|
| trait files | `sim.1` ... `sim.20` (simulated), `PRAD` (prostate cancer GWAS, Schumacher et al. 2018) | `sim.1` ... `sim.40` (simulated; 1-20 are the dev files) |
| univariate heritability (`h2`) | `sim.1`-`sim.16`, `PRAD` | `sim.1`-`sim.40` |
| partitioned heritability (`part`) | `sim.1`, `PRAD` | `sim.1`, `sim.2`, `sim.3` |
| genetic correlation (`rg`) | 3 runs, first trait against 7 others: `sim.1` vs `sim.2-8`; `sim.9` vs `sim.10-16`; `sim.5` vs `sim.9-15` | all 45 pairs of `sim.1`-`sim.10` |

The simulated traits were generated from the 1000 Genomes European panel itself
(`simulate_sumstats.py`): heritability 0.05-0.6, GWAS sample size 30,000-500,000, 0.05%-5%
of the variants causal, effect variance proportional to [2p(1-p)]^-0.38 per allele,
coding variants x8, conserved x6 and enhancer x3 enriched, three shared genetic factors
(which give the genetic correlations) and correlated noise between traits (sample
overlap, correlation 0-0.3).

The **test** set has the same layout and the same runs on simulated traits from another
random seed and another genetic architecture (other ranges of heritability, sample size
and polygenicity, other enriched annotations), without a real trait.

## Required outputs

In `OUTDIR`, in the formats `ldsc.py` writes:

* `h2.<trait>.log` for every univariate trait.  The scorer reads the lines
  `Total Observed scale h2: X (SE)`, `Lambda GC: X`, `Mean Chi^2: X`, `Intercept: X (SE)`,
  `Ratio: X (SE)`.
* `part.<trait>.log` (the same lines) and `part.<trait>.results` (tab-separated, one row per
  annotation: `Category Prop._SNPs Prop._h2 Prop._h2_std_error Enrichment
  Enrichment_std_error Enrichment_p Coefficient Coefficient_std_error Coefficient_z-score`)
  for every partitioned trait.
* Genetic correlations, in either of two forms (both are read in every set; a pair given
  twice counts once):
  * `rg.<i>.log` for run i = 1, 2, ...: the scorer reads the table after the line
    `Summary of Genetic Correlation Results` (header `p1 p2 rg se z p h2_obs h2_obs_se h2_int
    h2_int_se gcov_int gcov_int_se`, one row per pair, up to the first line that does not
    have as many fields as the header);
  * one tab-separated table `rg.rg.tsv` with the same columns.

  `p1` / `p2` are the summary-statistic file names (the directory and the endings
  `.sumstats`, `.gz`, `.bz2` are ignored) and must be in the same order as the published
  program writes them: `p1` is the first trait of the run.

## Interface

Sets: `dev`, `multi`, `test`.  Timed-command labels must start with `h2.`, `part.` or `rg.`
(the scorer reports the cost per kind from the first field of the label); traits may be
processed in any grouping.  Memory limit: 28 GB (4 x the published program's peak on `dev`,
7,055 MB, rounded up).

## How it is scored

### Track A

Implemented in `score.py`; a numeric cell passes when |submission - published| <= absolute
tolerance + relative tolerance x |published|, or when it is missing on both sides.

| output | rows matched by | tolerance |
|---|---|---|
| `h2.*.log`: `h2`, its SE, `Lambda GC`, `Mean Chi^2`, intercept, its SE, ratio, its SE | trait | 1.5e-4 absolute (the values are printed with four decimals: one unit of the last digit) |
| `part.*.log`: the same eight values | trait | 1.5e-4 absolute |
| rg tables: `rg se z h2_obs h2_obs_se h2_int h2_int_se gcov_int gcov_int_se` | (`p1`, `p2`) | 1.5e-4 absolute + 2e-4 relative |
| rg tables: `p` | (`p1`, `p2`) | 1.5e-3 relative (printed in scientific notation with four decimals when the column holds a value below 1e-4) |
| `part.<trait>.results`: every column | `Category` | 1e-5 relative + 1e-7 absolute |

Each table must have exactly the published rows (no trait, pair or category missing or
extra).  A log without a parsable `Total Observed scale h2` line counts as a missing trait.
A value the published program does not print as a number (for example the ratio when the
mean chi-square is below 1) must be absent or non-numeric in the submission too.

Not compared: every other line of the logs, the order of rows, which run a pair was
computed in, and files `ldsc.py` writes only on request (`.cov`, `.delete`, ...).  There are
no random numbers and no ties.

### Track B

Simulated traits only; the real trait enters Track A only.  Truth
(`truth/<set>/sim.{h2,rg,enrichment}.tsv`, computed by `make_truth.py`): the expected
heritability of the variants with minor-allele frequency > 5% (`h2_common`: what LDSC
estimates with `.l2.M_5_50`), the expected enrichment of each annotation among those
variants, and the genetic correlation implied by the correlation of the shared effects and
the overlap of the causal variants.

Headline metrics: `h2_bias` (mean of estimate - truth over the univariate traits),
`h2_rmse`, `h2_cover95` (fraction of traits whose estimate +/- 1.96 SE covers the truth),
and `rg_bias`, `rg_rmse`, `rg_cover95` over the trait pairs.  Also reported: mean SE against
the empirical SD of the error (`se_over_sd`), relative bias, mean intercept, bias of the
cross-trait intercept against the simulated noise correlation, the same for the partitioned
fits, and bias / coverage of the enrichment of the three simulated annotations.

Published program:

| set | h2_bias | h2_rmse | h2_cover95 | rg_bias | rg_rmse | rg_cover95 |
|---|---|---|---|---|---|---|
| dev (16 traits, 21 pairs) | -0.004087 | 0.03089 | 0.8125 | -0.007124 | 0.02828 | 0.9524 |
| multi (40 traits, 45 pairs) | -0.001579 | 0.02306 | 0.875 | 0.0004605 | 0.03367 | 0.9556 |

### Performance

Published program, one thread, one process per `--h2` trait and per `--rg` run:

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| dev | 615.95 | 590.78 | 7152.5 |
| multi | 1138.31 | 1130.3 | 7132.5 |

The scorer reports the totals and the totals per kind (`h2`, `part`, `rg`).

## Many traits (set multi)

40 simulated traits against the same reference files: univariate heritability for all 40,
partitioned heritability (baseline-LD) for `sim.1`-`sim.3`, and the genetic correlation of
all 45 pairs of `sim.1`-`sim.10`.  The published program is run as it is designed: once per
trait for `--h2`, and for the pairs once per anchor trait (`--rg` of trait i against the
traits after it: 9 runs, written to `rg.1.log` ... `rg.9.log`).  Outputs, tolerances and
metrics are those of the other sets; truth is in `truth/multi/`.

## Known limits of this task

* The simulated statistics have exactly the in-sample LD of the 489 panel individuals,
  which the reference LD Scores (bias-corrected, 1 cM window) do not describe exactly.
  Estimates are therefore slightly biased for every method; the published program's Track B
  row is the calibration point, not zero bias and 95% coverage.
* Track B rests on 16 traits and 21 pairs on `dev`: coverage moves in steps of 0.06 and
  0.05, and the enrichment metrics rest on the simulated partitioned traits only (one on
  `dev`): they are informational.
* Trait pairs share traits, so the pairs are not independent.
* The real trait has no truth; it is there to exercise real-data file content in Track A.
* The published program stops with an error in some situations (for example incompatible
  alleles between two traits) instead of skipping data; the sets contain no such case, but
  a Track A implementation is expected to behave like the published program there too.
