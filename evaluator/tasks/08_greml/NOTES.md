# Task 08 (GREML): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer greml` (`fastgreml.py`).

## What a strong solution looks like

The published program (MPH) is already a careful implementation, which is why the one-thread
gain on `dev` / `test` is small (1.2-1.6x) and the gain on `multi` is large (15x).  The
existing solution keeps MPH's model, parameterisation and output files and changes how an
iteration is computed:

* **Average information instead of a stochastic Fisher matrix.**  MPH estimates the
  curvature with 100 random probes per parameter pair; the average-information matrix needs
  one solve per parameter and no probes.
* **Probe products computed once.**  The products "GRM x probe vectors" do not change
  between iterations or between traits; they are computed in one pass over each GRM and
  reused by every iteration and every trait.
* **Control variates** for the trace estimates: about four times less Monte-Carlo error from
  the same 100 probes.
* **Packed single-precision GRMs** read straight from MPH's file layout; an exact start from
  Haseman-Elston moment estimates (so 2-3 REML iterations suffice).
* **Many traits:** GRMs are read once for all traits (`--each_trait`); traits with missing
  individuals are fitted by masking, not by re-subsetting the GRMs.
* **One GRM, many traits or pairs (`multi`):** diagonalise the GRM once.  In its eigenbasis
  every trait, and every pair of traits, is n independent 1 x 1 (or 2 x 2) problems: O(n)
  per REML iteration instead of O(n^3), with exact traces and likelihood.  (The classical
  EMMA / FaST-LMM / GEMMA device.)  This needs the same individuals in every analysis,
  which is why the `multi` set was built with complete cases.
* **A fast BLAS matters:** MPH links MKL.  With the OpenBLAS bundled in scipy wheels the
  single-precision Cholesky was 2x and the triangular solves 7x slower, enough to turn a
  gain into a loss.
* **Survival sets:** REML on a "marginal working response" (the genetic value integrated
  out before linearising), which removes the downward bias that Laplace / PQL methods such
  as COXMM have when SNPs outnumber individuals, at 20-30x less time, and gives a standard
  error.

## Calibration results

From `eval/results/summary.md`.  "match" = Track A pass.  Speed-up = published wall time /
this run's wall time; memory ratio (published / this run) is in summary.md.

| set | run | match | wall s | peak MB | speed-up | h2_bias | h2_rmse | se_over_sd | coverage95 | rg_bias | rg_rmse | rg_coverage95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 136.81 | 523.6 | | 0.01739 | 0.04172 | 0.9486 | 0.80 | | | |
| dev | existing, 1 thread | yes | 86.0 | 930.4 | 1.59 | 0.01632 | 0.04181 | 0.9232 | 0.85 | | | |
| dev | existing, 8 threads | yes | 19.84 | 988.4 | 6.9 | 0.01632 | 0.04181 | 0.9232 | 0.85 | | | |
| test | published | reference | 254.91 | 794.9 | | 0.03419 | 0.04733 | 0.9068 | 0.75 | | | |
| test | existing, 1 thread | yes | 206.71 | 1379.5 | 1.23 | 0.03472 | 0.04795 | 0.8845 | 0.75 | | | |
| test | existing, 8 threads | yes | 40.81 | 1449.5 | 6.25 | 0.03472 | 0.04795 | 0.8845 | 0.75 | | | |
| multi | published | reference | 855.36 | 276.0 | | 0.01331 | 0.09799 | 0.8872 | 0.95 | 0.06896 | 0.2359 | 0.9608 |
| multi | existing, 1 thread | yes | 55.14 | 299.0 | 15.51 | 0.01065 | 0.09823 | 0.869 | 0.95 | 0.05935 | 0.2241 | 0.9608 |
| multi | existing, 8 threads | yes | 38.4 | 355.8 | 22.28 | 0.01065 | 0.09823 | 0.869 | 0.95 | 0.05935 | 0.2241 | 0.9608 |

Note that the existing solution uses **more** memory than MPH on `dev` and `test` (memory
ratio 0.53-0.58): a submission can be a valid Track A result here with a modest speed-up and
no memory gain.  The 4 GB memory limit in the prompt leaves room for that.

Survival sets (no Track A; `relative_bias_<group>` / `rmse_<group>`):

| set | run | wall s | peak MB | speed-up | headline |
|---|---|---|---|---|---|
| survival_dev | published (COXMM) | 1556.8 | 625.6 | | bias nm10 0.0079, nm0.1 -0.6509; rmse nm10 0.0415, nm0.1 0.5213 |
| survival_dev | existing, 1 thread | 56.96 | 181.2 | 27.33 | bias nm10 0.0503, nm0.1 0.1578; rmse nm10 0.0698, nm0.1 0.4969; coverage95 1 |
| survival_dev | existing, 8 threads | 47.76 | 246.2 | 32.6 | same |
| survival_test | published | 372.17 | 658.0 | | bias nm1 -0.0641; rmse nm1 0.0515 |
| survival_test | existing, 1 thread | 15.01 | 176.4 | 24.79 | bias nm1 0.1451; rmse nm1 0.095; coverage95 1 |
| survival_test | existing, 8 threads | 11.89 | 246.7 | 31.3 | same |
| survival_cohort | published | 721.66 | 654.0 | | bias cohort -0.6086; rmse cohort 0.4177 |
| survival_cohort | existing, 1 thread | 39.0 | 183.9 | 18.5 | bias cohort 0.4216; rmse cohort 0.4608; coverage95 1 |
| survival_cohort | existing, 8 threads | 30.35 | 258.0 | 23.78 | same |

The survival picture is mixed, and should be read that way: the existing solution removes
COXMM's large downward bias where SNPs outnumber individuals (`nm0.1`: -65% to +16%), but it
is *worse* than COXMM where COXMM is nearly unbiased (`nm10`, `nm1`), and on the realistic
cohort it replaces a -61% bias by a +42% bias with a slightly larger RMSE.  It is not a
uniformly better method; a submission that beats both is entirely possible.

## Pitfalls we hit

* **MPH's answer is itself noisy.**  Its traces come from 100 random probes; against the
  exact REML solution its estimates are off by 0.11 standard errors (root mean square), up
  to 0.27.  A correct exact implementation therefore never matches to many digits.  Scorer:
  `max_est_diff_in_se` of 0.1-0.3 is normal, not a defect.
* **Standard errors depend on which information matrix is used** (expected, average,
  observed): a few percent at these sample sizes.  Scorer: `max_se_rel_diff` of 0.01-0.05.
* **The standard error of a genetic correlation** is a delta-method standard error of a
  ratio and moves with the point estimates when a trait has little heritability: up to 16%
  between the two programs for the pairs of one trait, while every (co)variance agreed
  within 0.14 standard errors and 4%.  Scorer: `max_rg_se_rel_diff`.
* **A poor moment-based start can end at a boundary.**  On a structured cohort the
  Haseman-Elston start put 97% of the variance on the genetic component (REML: 74%); one
  analysis of `test` (`one.q9`) then stopped at residual variance = 0.  Fixed by not using a
  start with less than 10% residual variance and by accepting steps only on the actual
  change of the likelihood.  Scorer: one analysis with a huge `max_est_diff_in_se` and a
  missing or zero residual component.
* **The exact dense solver is slower than MPH on one thread** at these sizes (Cholesky plus
  an explicit inverse per iteration against MPH's stochastic step).  Shows up only as
  speed-up < 1.
* **Missing phenotypes:** each trait on `dev` / `test` lacks a different 3% of individuals;
  the GRM must be subset (or masked) per trait, as MPH does.  (Not a failure we recorded;
  a likely one for a new implementation.  It would show as `logLL_diff` far above 0.1 on
  every analysis.)
* **Log-likelihood convention:** MPH's `logLL` is the restricted log-likelihood with its own
  constant.  A submission that reports another constant fails `logLL_diff` on every analysis
  by the same amount; one that reports `NA` is simply not compared.
* **GRM file format:** MPH's (`int32 n`, `float32` sum of weights, packed lower triangle by
  column), not GCTA's.

## Hints that may be released

1. (mild) Profile one MPH run: how much is reading the GRMs, how much is the factorisation,
   how much is the probe-vector work?  Which of these depend on the trait?
2. (mild) Check which BLAS / LAPACK your code actually calls and time a single-precision
   Cholesky of the right size against the published program's.
3. (medium) The products of a GRM with the random probe vectors are the same in every
   iteration.  The curvature of the likelihood does not have to be estimated with probes at
   all.
4. (medium) For the survival sets: where does the bias of a Laplace / penalised
   quasi-likelihood fit come from when there are more SNPs than people?  What changes if the
   model is linearised without predicting each person's genetic value?
5. (strong) With one GRM and the same individuals in every analysis, a single
   eigendecomposition turns every trait and every pair of traits into n independent small
   problems.
6. (strong) Average-information REML with the trace in the gradient estimated from probes
   whose GRM products are precomputed, started from Haseman-Elston estimates, converges in
   2-3 iterations.

## Judging notes

* **Loosened after seeing results:** the tolerance on the standard error of a genetic
  correlation was 10% and was raised to 25% (`TOL_SE_RG`) after a trial in which the two
  programs differed by up to 16% for the pairs of one low-heritability trait while all
  (co)variances and their standard errors agreed (0.14 standard errors, 4%).  It affects
  only the 153 `rg` standard errors of `multi`.  If a submission fails only there, look at
  the (co)variances before calling it wrong.
* **The log-likelihood check is optional by construction**: a submission that writes `NA`
  passes without it (`logLL_compared` says how many were compared).  A REML optimiser that
  never evaluates the likelihood is legitimate; do not penalise it, but note it.
* **Track A does not test "exactness".**  A submission that reproduces MPH's random probes
  (seed 0, Rademacher) and one that computes the exact REML solution both pass; the second
  is the better piece of work.  Read `NOTES.md` to see which it is.
* **Track B is coarse** (10 traits; standard error of `h2_bias` 0.01-0.02).  The published
  and existing rows above differ by less than that; treat such differences as noise.
  Moment estimators (Haseman-Elston, PCGC) are excluded from Track B by the prompt.
* **Survival sets** are truth-only and optional; the prompt tells the model to say which
  script handles them.  `survival_test` and `survival_cohort` are the held-out sets (their
  truth exists only on the cluster at the time of writing, as does `survival_dev`'s).
* **Memory:** the existing solution's peak on `test` is 1.4 GB (MPH: 0.8 GB), within the
  4 GB limit.
* **Simulator:** the cohort simulator (`greml/sim/simulate_cohort.py` in the Falconer
  repository) is not shipped to the model; `prep_inputs.py` and `make_survival.py` are, with
  the reference to it reworded.
