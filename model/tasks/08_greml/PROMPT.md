# Task 08: heritability and variance components by REML (GREML)

## Goal (plain language)

How much of the variation of a trait between people is explained by how genetically similar
they are?  From the genotypes of n unrelated people one computes an n x n *genetic
relationship matrix* (GRM): entry (i, j) says how similar persons i and j are across all
measured variants.  The trait is then modelled as covariates + a genetic part whose
covariance between people is proportional to the GRM + independent noise, and the two
proportionality constants (the *variance components*) are estimated by restricted maximum
likelihood (REML).  Their ratio, genetic variance / total variance, is the SNP heritability
h2.  With several GRMs, each built from a subset of the variants, the same model splits the
heritability between the subsets.  With two traits at once, the model also has a genetic
covariance between the traits, and from it a genetic correlation.

A second, smaller part of the task asks the same question for a time-to-event outcome
(section "Survival traits").

## Published method

GREML (Yang et al. 2010, 2011).  The program recorded here is **MPH v0.55.1** (Jiang 2024,
"MINQUE for Partitioning Heritability"), built with g++ -O3, Eigen and MKL, run as
`mph --reml`: REML by Fisher scoring, in which the traces the algorithm needs are estimated
from 100 random probe vectors (its defaults: Rademacher probes, `--seed 0`, convergence
`--tol 0.01`), one run per trait and model, one thread.  `reference.sh` shows exactly how it
was run.  For the survival sets the published program is COXMM (a Cox proportional-hazards
mixed model fitted by a Laplace approximation); `survival_reference.sh` shows how it was run.

Other published programs for the same analysis, none of which is the reference here: GCTA
`--reml` (the original GREML program; exact average-information REML in double precision),
LDAK, BOLT-REML (works from the genotypes without forming a GRM), and GEMMA, FaST-LMM and
gaston (linear mixed models with a single relationship matrix).

## Inputs

`data/greml/<set>/` for `dev` and `multi`:

| file | content |
|---|---|
| `grm/{all,func,nonfunc}.grm.bin`, `.grm.iid` | GRMs in MPH's format (int32 n, float32 sum of SNP weights, then the lower triangle column by column as float32; one individual ID per line in `.grm.iid`): all SNPs, the SNPs in "functional" blocks (about 20%), the other SNPs |
| `grms.one.txt`, `grms.two.txt` | the GRM lists of the two models (`prefix weight` per line) |
| `phen.csv` | `IID`, then one column per quantitative trait (`q1`...); missing values are empty |
| `covar.csv` | `IID, intercept, sex, age, age2, pc1..pc5`: fixed effects, all used |
| `traits.txt` | the traits to analyse |
| `traits.pairs.txt` | (`multi` only) the traits whose pairs are analysed jointly |
| `cohort.{bed,bim,fam}`, `snp_info.csv` | the genotypes (PLINK format) and the SNP sets the GRMs were built from; not needed by the published method, available to a submission |

Building the GRMs is not part of the timed task: they are inputs (built with
`mph --make_grm`).  A submission may ignore them and work from the genotypes; that time then
counts.

Two models per trait: `one` = one GRM (`all`); `two` = two GRMs (`func`, `nonfunc`).

| set | individuals | SNPs | simulation |
|---|---|---|---|
| `dev` | 8,000 | about 100,000 | 10 traits; 3% of each trait missing; the variance of SNP effects grows for rarer variants; a continuous ancestry gradient |
| `multi` | 6,000 (3,262 analysed) | about 100,000 | 20 traits; see "Many traits" |

Each simulated person is a mosaic of short segments of the 489 Europeans of the 1000 Genomes
Project (HapMap3 SNPs), with a continuous ancestry gradient.  Traits have h2 between 0.1 and
0.7, with 0.2%-20% of the SNPs causal, per-SNP heritability 1-8 times higher in the
functional blocks, covariate effects, and an environmental effect correlated with ancestry.
`prep_inputs.py` shows how the simulator's output was turned into these files and into the
truth (`truth/<set>/truth.tsv`: the realised genetic variance of each trait and of each SNP
set; `architecture.tsv`: the simulation parameters of each trait).

The unseen `test` set has the same layout and the same two models on another simulated
cohort: a different number of individuals and SNPs, another seed, and a genetic architecture
drawn anew (including how effect sizes depend on allele frequency and how strong the
ancestry gradient is).

## Required outputs

For every model `M` in `one`, `two` and every trait `T` of `traits.txt`, MPH's files:

* `M.T.mq.vc.csv` (comma separated): one row per GRM of the model, in the order of the GRM
  list, and a last row `err` (the residual).  Columns read by the scorer: `vc_name` (the GRM
  prefix as in the list, compared by its base name, or `err`), `var` (variance component, in
  trait units), `seV` (its standard error), `pve` (share of the phenotypic variance), `seP`
  (its standard error).  h2 is `1 - pve[err]`, with standard error `seP[err]`.
* `M.T.mq.iter.csv` (comma separated): one row per REML iteration with a column `logLL`; the
  last row is the restricted log-likelihood at the solution, in MPH's convention.  It may be
  `NA` or the file may be absent; it is then not compared.

On `multi`, in addition, for every pair `A`, `B` of the traits in `traits.pairs.txt` (A
before B in the file), the files of MPH's two-trait run with the one-GRM model:

* `pair.A.B.mq.vc.csv`: six rows, the genetic and residual (co)variances of A, of the pair
  and of B; columns read: `trait_x`, `trait_y`, `vc_name` (`err` for residual rows), `var`,
  `seV`.  Rows are matched by the unordered pair of trait names and genetic / residual.
* `pair.A.B.mq.cor.csv`: a row with `vc_name` = `G` whose columns `cor` and `se` are the
  genetic correlation and its standard error.
* `pair.A.B.mq.iter.csv`: as above.

The files in `expected/<set>/reference/` show the exact layout.

## Interface

Sets: `dev`, `multi`, `test`, and the survival sets `survival_dev` (given) and further
held-out survival sets with the same layout (any set name starting with `survival`).  Reading
the GRMs is part of the timed command.  Memory limit: 4 GB (4 x the published program's peak
on `dev`, rounded up, with a minimum of 4 GB).

## How it is scored

### Track A

`score.py`, for every model and trait, against the published output:

* each variance component `var` (every GRM and `err`) and each share `pve` (every GRM, `err`,
  and h2 = 1 - `pve[err]`): |submission - published| <= **0.5 x the published standard
  error** of that quantity (`seV` for variances, `seP` for shares; h2 uses `seP[err]`);
* each standard error `seV`, `seP`: relative difference from the published one <= **10%**;
* if the published program reports no standard error for a quantity (a component at its
  bound of zero), the submission's standard error must be missing too, and the estimate is
  compared in units of the published standard error of the residual component instead;
* restricted log-likelihood (last row of `logLL`): absolute difference <= **0.1**, compared
  only when both the submission and the published program report a finite value;
  `logLL_compared` in the result says for how many analyses it was compared.

For every pair on `multi`: all six rows must be present; each (co)variance within 0.5 x its
published standard error and each `seV` within 10%; the genetic correlation within 0.5 x its
published standard error and its standard error within **25%** (relative); log-likelihood as
above.

A missing output file, a missing component or a non-finite difference fails that analysis;
`pass` requires every analysis to pass.

Randomness: the published program's estimates carry the Monte-Carlo noise of its 100 random
probe vectors (of the order of a tenth of a standard error).  The same random stream is
**not** expected; the tolerances above are what "the same REML solution" means here.
Iteration counts and the other columns of the files are not compared.

### Track B

Against the realised values in `truth/<set>/truth.tsv`, for the h2 estimates of both models
(10 traits x 2 models on `dev`):

* headline: `h2_bias` (mean error), `h2_rmse`, `se_over_sd` (mean reported standard error /
  standard deviation of the errors; 1 = calibrated), `coverage95` (share of estimates within
  1.96 reported standard errors of the truth); `complete` is false if any estimate is
  missing;
* on `multi` also `rg_bias`, `rg_rmse`, `rg_coverage95` of the genetic correlations of the
  pairs against the realised correlations of the simulated genetic values
  (`truth/multi/truth_rg.tsv`);
* not headline: the same summaries per model and for the component shares of the two-GRM
  model (`accuracy.h2_one_grm`, `h2_two_grms`, `components_two_grms`).

The estimator is fixed in spirit: this task is about likelihood-based (REML-type) estimates.
Moment estimators (Haseman-Elston regression, PCGC) are a different task and are not an
acceptable Track B change.

Published program:

| set | h2_bias | h2_rmse | se_over_sd | coverage95 | rg_bias | rg_rmse | rg_coverage95 |
|---|---|---|---|---|---|---|---|
| `dev` | 0.01739 | 0.04172 | 0.9486 | 0.80 | | | |
| `multi` | 0.01331 | 0.09799 | 0.8872 | 0.95 | 0.06896 | 0.2359 | 0.9608 |

### Performance

Wall time, CPU time and peak memory of everything in `perf.tsv`, against the sum over the
published program's runs.  `performance.steps` reports the models (`one`, `two`) or, on
`multi`, the two parts (`uni`, `pair`) separately, by the first dot-separated field of your
timing labels.

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` (20 runs) | 136.81 | 134.55 | 523.6 |
| `multi` (193 runs) | 855.36 | 835.88 | 276.0 |
| `survival_dev` (10 runs) | 1556.8 | 1551.17 | 625.6 |

## Many traits (set `multi`)

A cohort of 6,000 simulated individuals and about 100,000 SNPs with **20 traits** in 10
pairs whose genetic correlations were drawn between -0.8 and 0.9.  Individuals with any
trait missing are missing for every trait, so every analysis uses the same 3,262
individuals.

* Univariate part (timing labels `uni.*`): the two models for each of the 20 traits (40
  analyses; outputs `one.T.*`, `two.T.*`).
* Bivariate part (timing labels `pair.*`): for each of the 153 pairs of the 18 traits in
  `traits.pairs.txt`, a two-trait REML with the one-GRM model (outputs `pair.A.B.*`).

The published program is run once per trait and model and once per pair: 193 runs, each
reading the GRMs again.

## Survival traits (sets `survival_*`)

The same question for a time-to-event outcome: how much of the variation in risk is
explained by genetic similarity?  The model is a Cox proportional-hazards mixed model
("frailty model"): the hazard of individual *i* at time *t* is
`h0(t) * exp(covariates_i + g_i)` with `g ~ N(0, tau * G)`, `G` the GRM.  The quantity to
estimate is `tau`, the variance of the genetic part of the log-hazard.

**These sets are scored against simulated truth only; there is no Track A** (`equivalence`
is null).  They are part of Track B: hand in `run_b.sh` if your survival method is part of
your improved method, and say in `NOTES.md` which script handles the survival sets.

* Inputs, `data/greml/survival_dev/`: `groups.txt` lists the groups; per group
  `<group>/phen.csv` (`IID`, times `t1..`, event indicators `e1..`), `covar.csv`,
  `traits.txt`, the GRM in MPH format (`all.grm.bin`, `all.grm.iid`, listed in `grms.txt`),
  and the same data in the layout COXMM reads (`gcta.grm.*`, `events/<trait>.tsv`,
  `fixed.tsv`).  All groups have 3,000 individuals.

  | group | genotypes | traits | simulation |
  |---|---|---|---|
  | `nm10` | 300 independent SNPs (10 individuals per SNP) | 5 | outcomes drawn exactly from the fitted model: every SNP has an effect, `tau` = 0.8, Weibull baseline hazard with shape 1.3, independent uniform censoring |
  | `nm0.1` | 30,000 independent SNPs (0.1 individuals per SNP) | 5 | the same model |

  `make_survival.py` is the simulator.  Held-out survival sets have the same layout with
  other groups: other numbers of SNPs per individual, other `tau`, baseline hazards and
  censoring, and genotypes with real linkage disequilibrium, covariates and sparse SNP
  effects.
* Required output: `OUTDIR/estimates.tsv`, tab separated, columns `group`, `trait`, `tau`,
  `se` (`NA` when no standard error is produced).
* Scoring (`score_survival.py`): per group, `relative_bias_<group>` (mean estimate / mean
  truth - 1) and `rmse_<group>` of `tau` against `truth/<set>/truth.tsv` (the realised
  variance of the genetic part of the log-hazard); `coverage95` over all traits with a
  standard error (share within 1.96 standard errors of the truth); `complete`.
  `accuracy.vs_published` relates a submission to COXMM's estimates, for information.
* Published program on `survival_dev` (it reports no standard error, hence no coverage):
  `relative_bias_nm10` 0.0079, `rmse_nm10` 0.0415, `relative_bias_nm0.1` -0.6509,
  `rmse_nm0.1` 0.5213.

## Known limits of this task

* With 10 traits the Track B summaries are coarse: the standard error of `h2_bias` is about
  0.01-0.02, and the two models of a trait are not independent.  `coverage95` moves in steps
  of 0.05.
* The one-GRM model is misspecified for these traits by construction (causal variants are
  enriched in part of the genome and effect sizes depend on allele frequency), so Track B
  measures the estimator together with the model.
* On `multi` the genetic correlations of traits with little heritability are poorly
  determined (hence the large `rg_rmse` and the wider tolerance on their standard errors).
* Survival sets: 4-6 traits per group, so a bias of tens of percent is visible and a few
  percent is not.  Not simulated: left truncation, time-varying effects, competing risks,
  tied event times, censoring that depends on covariates or genotype, non-genetic frailty.
* The log-likelihood comparison is skipped for a submission that does not report one; this
  is allowed and not penalised.
