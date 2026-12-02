# How much deviation from the published program to allow

For the evaluator.  The model sees each task's rule in its `PROMPT.md` and in `score.py`;
it does not see this file.

A new implementation of a numerical method never reproduces the old one bit for bit, and it
should not be asked to.  The question for Track A is whether a difference is one of the
harmless kinds below or a sign that something different is being computed.  The rules here
come from building a complete set of re-implementations of these fifteen programs and
comparing roughly a million output cells against the originals.

## The short version

1. Compare the way the published program *reports*: printed numbers as printed, sets as
   sets, estimates relative to their own uncertainty.
2. A harmless difference is small, unsystematic, has a nameable cause, and changes no
   decision.  A harmful one is systematic, grows with problem size, or changes which rows,
   models or variants are reported.
3. Fix the rule before looking at results.  If a rule has to change afterwards, write down
   which, why, and how many cells it affects, apply it to every submission and to the
   calibration solution alike, and keep the strict result next to the relaxed one.
4. Never accept "close" for things that are discrete: which files exist, which rows, which
   model was selected, signs, counts, identifiers (except exact ties, below).

## Kinds of legitimate deviation, and the tolerance that fits each

| cause | what it looks like | rule that worked | seen in practice |
|---|---|---|---|
| **Rounding of printed numbers.** The published program prints 4-6 significant digits. | a cell differs by one in its last printed digit, a handful of cells per hundred thousand | equal as strings, or within **one unit of the last printed digit** of the published value; no relative tolerance | TWAS association: 11 of 161,637 cells one unit apart, none further; LD Scores and LDSC regression logs: identical as printed |
| **Order of floating-point operations** (different summation order, another linear-algebra library, eigendecomposition instead of SVD). | relative differences of 1e-12 to 1e-8 everywhere, no pattern | relative **1e-6** (1e-9 where the output is a plain sum), with an absolute floor for values near zero | PoPS scores 2e-9; colocalization posteriors 7e-9; partitioned heritability 2e-8; a marginal r2 near zero needed the absolute floor |
| **Single-precision arithmetic inside the published program.** | agreement to 5-7 digits only, however carefully the new code is written | relative **1e-5**, or absolute **1e-4** for correlations | MAGMA gene-gene correlations: largest difference 1e-5; SMR: 5e-7 |
| **Iterative solvers and searches** that stop at a threshold (likelihood maximisation, variational fits, root searches). | both stop near the same optimum at slightly different points | a tolerance tied to the solver's stopping rule, 100 to 1,000 times it | fine-mapping probabilities (optimiser tolerance 1.5e-8): largest difference 1.4e-8 against a rule of 1e-5; SMR's HEIDI p-value (root search stopping at 1e-8): 4e-6 relative against 1e-4 |
| **Randomised approximations inside the published program** (traces or likelihoods estimated from random probes). | the published estimate itself is noisy; an exact computation differs from it by a fraction of its standard error | estimates within a **fraction of the published standard error** (we used one half), standard errors within 10%, the objective value within a stated absolute amount | variance components (MPH estimates traces from 100 random probes): 0.14 standard errors on the many-trait set, 0.27 at most elsewhere |
| **Exact ties.** Two variants in perfect correlation have identical statistics; either can be "the top one". Order of equal items is unspecified. | a different identifier with an identical value next to it; the same sets in another order | accept a different identifier **only when the tied value is identical on both sides** or the two items are provably interchangeable (variants in perfect correlation); compare unordered things as sets | TWAS: 1 cell in 193,752; fine-mapping credible sets (equivalent, never different); MAGMA orders genes with equal position differently between its own runs |
| **Random numbers, reproducible.** The program is seeded and its generator can be reproduced. | identical or last-digit differences | same rule as the non-random outputs | permutation nulls of SLDP; PRS-CS with the same generator |
| **Random numbers, not reproducible** (another generator, parallel streams). | differences of the size of the Monte-Carlo error | agreement **within the published program's own run-to-run spread**: run it with several seeds, and require the submission to agree with those runs at least as well as they agree with each other | PRS-CS has this rule as a fall-back; the calibration solution did not need it (same stream, byte-identical) |
| **The published program does not reproduce itself** (unseeded randomness, results depending on thread count or run). | two runs of the published program differ | that output is **informational**: report the difference next to the published program's own run-to-run difference; do not gate on it | PLINK's lasso penalty in FUSION weights; MESC's individual-level step; MAGMA's simulation fallback |
| **The published program is wrong or imprecise there.** | a few cells far apart, concentrated in an extreme regime (very small p-values, degenerate inputs) | do not require reproducing the error, but require **proof**: an independent computation (other algorithm, higher precision, brute-force sampling) agreeing with the submission; score those cells separately and keep the rest strict | MAGMA tail probabilities below about 1e-8 (it prints 5e-10 for a p-value of 3e-46); FUSION reusing the previous gene's heritability when a field is missing |
| **A design choice of the published program, not of the method** (a truncation or filter that makes it cheaper). | many cells differ moderately | this is **not Track A**: a submission that drops the choice is a Track B result and is judged on accuracy | RAISS keeps only correlations above 0.4 within blocks; dropping that imputes four times as many variants more accurately, and fails equivalence by construction |

## What is never tolerated

* Missing or extra output files or rows; different columns.
* A different discrete choice: selected model, selected features, number of variants used,
  credible-set membership (beyond exact ties), convergence flags.
* Sign flips.
* A bias: differences that are mostly of one sign, or that grow with sample size, number
  of variants or number of traits.  Check `dev` against `multi` and `test`: a harmless
  difference stays at the same relative size.
* Agreement that holds for 1 thread but not 8, or for one trait at a time but not for many
  in one call, beyond the floating-point level.  Parallel and many-trait runs are the same
  computation and must give the same answer.
* Differences explained only by "numerical noise" without a mechanism.

## When a submission fails narrowly

Work through these in order and record the answers in the result:

1. **How many and how far?**  A handful of cells just outside the rule is a different
   situation from a tenth of them.  As a guide, we considered a waiver only below 0.1% of
   the compared cells of a file.
2. **Is there a mechanism?**  Each waived group of cells needs a stated cause from the table
   above, ideally demonstrated (for a tie: show the tied values; for the published
   program's error: the independent computation).
3. **Does any decision change?**  Count the cells where the difference moves a result across
   the thresholds users apply (p = 0.05, 5e-8 or the task's multiple-testing threshold;
   posterior 0.5, 0.9, 0.95).  Differences that flip calls deserve a look even when small.
4. **Is it the same on the held-out set?**  A cause that is real shows up on `test` at the
   same rate.

Report three states, not two: **strict pass**, **pass with waivers** (list them), **fail**.

## What we got wrong or had to revise

* Three rules were relaxed after results were seen (they are marked in the tasks'
  `evaluator/tasks/*/NOTES.md`): acceptance of a different lead-variant identifier when the
  printed statistic is identical (TWAS); the tolerance of the standard error of a genetic
  correlation, 10% to 25% (variance components, many-trait set); and for MAGMA a 0.1% budget
  of gene p-values plus making end-to-end gene-set agreement mandatory only for traits
  without extreme p-values.  Each has a mechanism, but none was fixed in advance, so treat
  those three as the least certain rules here.
* Tolerances that are relative only fail on quantities that pass through zero; every
  relative rule needs an absolute floor.
* The converse: an absolute tolerance does not constrain a quantity that spans orders of
  magnitude.  With 1.5e-4 absolute on p-values, a program that prints 0.0000 for every
  p-value below 5e-5 passed (task 02; our own solution did this for 10 of 21 p-values).
  Give p-values, and anything else read on a log scale, a relative rule.
* A scorer must fail when there is nothing to compare (an empty or all-missing reference
  table once passed silently).
* The first timed run of a program that compiles on first use measures the compiler.

## Per-task rules

The exact rule for every compared output, with the reason and the largest deviation our own
implementation showed, is in the table below.  `score.py` of each task is the
authoritative implementation.

| task | output / quantity | rule in `score.py` | why a correct implementation legitimately differs | largest deviation of the calibration solution |
|---|---|---|---|---|
| 01 | `.l2.ldscore.gz`: every numeric cell, rows by SNP, same row set | absolute 0.0015 | files are printed with 3 decimals; one unit of the last digit is a rounding tie | byte-identical |
| 01 | `.l2.M`, `.l2.M_5_50` | relative 1e-9 plus absolute 1e-9, same length | summation order for sums of continuous annotations | byte-identical |
| 02 | heritability logs: h2, its SE, lambda GC, mean chi-square, intercept, ratio (and SEs); rows by trait | absolute 1.5e-4 | printed with 4 decimals: one unit of the last digit | identical as printed |
| 02 | genetic-correlation summary rows; key (trait 1, trait 2) | absolute 1.5e-4 plus relative 2e-4; p-values: relative 1.5e-3 | 4 decimals; a column holding a value below 1e-4 (p) is printed in scientific notation with 4 decimals | identical as printed |
| 02 | partitioned-heritability `.results`: every column, key Category | relative 1e-5 plus absolute 1e-7 | summation order in the regression and the jackknife | 2e-8 relative |
| 03 | mediated heritability from fixed expression scores (`fixed.*.h2med`): every cell | relative 1e-6 plus absolute 1e-9 | summation order, linear-solver rounding | 1e-11 absolute |
| 03 | step 1 (expression scores from individual-level data) and results built on it | informational, not part of `pass` | the published program does not reproduce itself (clock-seeded PLINK lasso penalty; bundled GCTA stops early and drops genes) | cis-heritability correlation 0.999; expression-score columns 0.98-0.99; mediated heritability within 0.1 SE |
| 04 | `.gwresults`: z, mu, se, h2g, rf, h2v and ratios; key (trait, annotation) | relative 1e-6 plus absolute 1e-12 | decomposition and summation rounding | 2e-14; z identical |
| 04 | `.gwresults`: empirical p | equal (relative 1e-9) | none: requires NumPy's legacy random stream as the published program uses it | identical |
| 05 | which genes pass the heritability gate | equal, except genes whose published gate p-value is within [0.005, 0.02] | the gate p-value comes from a GCTA binary that stops early | exact mode: same genes; default engine: 28 vs 29 of 36 on dev (fails) |
| 05 | heritability estimate, all genes with a published value | absolute 1e-3 | bundled GCTA stops up to 1e-4 short of the optimum; 6-decimal text files | exact mode: equal as printed; default engine: third-decimal differences (fails) |
| 05 | top1, elastic-net and BLUP weights per gene (sign aligned, same variants) | largest absolute difference <= 1e-3 of the largest published weight | numbers pass through 6-7 digit text files; solvers stop at loose tolerances | exact mode: top1 identical, elastic net 2e-13, BLUP equal in 7 digits |
| 05 | cross-validated r2 of top1, elastic net, BLUP | absolute 1e-3 | text-file precision; folds follow R's random stream after `set.seed(1)` | exact mode: 1e-15 relative |
| 05 | lasso weights and their cross-validated r2 | reported, not counted | PLINK's lasso penalty is an unseeded random draw: two runs of the published program differ in 56 of 67 genes by up to 2.6% | correlation with FUSION >= 0.9997 |
| 05 | SE and p-value of heritability (beyond the gate band), cross-validation p-values | not compared | the bundled GCTA's SE is 1/sqrt(2) of the asymptotic one | - |
| 06 | TWAS tables (`.dat`); key gene ID; path columns ignored | text equal, or numeric within one unit of the last digit the published program prints | R's `format()` rounding; 80-bit accumulation in R's `scale()` | genome-wide real panel: 97,502 cells identical, 40 rounding ties, none beyond |
| 06 | identifier of the top GWAS / eQTL variant | a different identifier is accepted when the statistic printed next to it is the same text | arg-max among exactly tied variants | 1 cell in 193,752 |
| 06 | joint / conditional files; file set must be equal | one printed unit, or relative 5e-3 | each side post-processes its own TWAS table; a Z one printed unit apart moves conditional statistics in the third digit | with the same input tables: 1 tie in 1.13 million cells |
| 07 | FOCUS tables; key (region, gene, model) | text equal, or one unit of the last printed digit (3 significant digits) | printed precision; another matrix factorisation | identical (874 rows genome-wide) |
| 07 | gene-level posterior probabilities and credible-set flags | absolute 1e-6 | factorisation and log-sum-exp order | passes |
| 08 | variance components, their shares, heritability | within 0.5 of the published standard error | the published program estimates matrix traces from 100 random probes, so its own estimate is noisy at this level | pair (co)variances 0.14 SE on the many-trait set; published vs exact REML elsewhere: 0.11 SE typical, 0.27 SE largest |
| 08 | standard errors of the above | relative 10% | expected vs average vs observed information matrix | 4% on the many-trait set |
| 08 | component estimated at its bound (no published SE) | submission's SE also missing; estimate within 0.5 of the published SE of the residual | boundary solution | - |
| 08 | final log-likelihood | absolute 0.1, when both report one | stochastic vs exact likelihood | - |
| 08 | genetic correlation (many-trait set) | within 0.5 of its published SE | ratio of noisy estimates | - |
| 08 | SE of the genetic correlation | relative 25% (**was 10%, relaxed after results**) | delta-method SE of a ratio moves with the point estimates when heritability is low | up to 16% for the pairs of one trait |
| 08 | survival sets | no Track A | the published program is biased when variants outnumber people; scored against truth only | - |
| 09 | posterior inclusion probabilities | absolute 1e-5 | one-dimensional optimiser with tolerance 1.5e-8 on a flat objective; summation order | 1.4e-8 over 224 fits |
| 09 | credible sets | same number per fit; each identical or equivalent (same size, variants in perfect LD with the published ones) | ties between identical genotypes are broken by library rounding in the published program | equivalent, never different |
| 09 | coverage and purity of matched sets | absolute 1e-5 | as for the probabilities | within 1.4e-8 |
| 10 | `coloc.abf` posteriors H0-H4, number of variants | absolute 1e-6, same rows | closed form, rounding only | within tolerance |
| 10 | `coloc.susie` posteriors, number of variants | absolute 1e-5, same rows | inherits the fine-mapping reproducibility | 7.4e-9 |
| 10 | lead variants of the pair | same variant or one in perfect LD with it | exactly tied Bayes factors | identical or equivalent |
| 11 | posterior effects, same random stream | absolute 1e-12 plus relative 1e-6; identifiers equal; same rows | 7 printed digits | byte-identical (311 of 311 files) |
| 11 | posterior effects, another random stream | agreement with K chains of the published program at least as good as their agreement with each other (correlation of scores and of weights; slope of scores within twice the chains' own largest deviation) | Monte-Carlo error of the sampler | not needed (passes the stricter rule) |
| 12 | set of imputed variants | identical | none: it follows from the published program's truncated LD | fails by design: about four times as many imputed |
| 12 | conditional mean | absolute 0.02 | PLINK's printed correlations; thresholded pseudo-inverse | fails by design |
| 12 | predicted r2 | absolute 0.01 | printed to 4 decimals | fails by design |
| 13 | which probes are reported; text columns (including the instrument variant) | identical | none (tie rules decide the instrument) | identical on 23,408 rows |
| 13 | numeric columns except the HEIDI p-value | relative 1e-5 | 6-7 printed digits; single-precision steps | 6e-7 |
| 13 | HEIDI p-value | relative 1e-4 | root search stops at 1e-8; single-precision result; another eigen-solver | 4e-6 |
| 14 | gene annotation; gene position, SNP count, parameter count, N | identical | none | identical |
| 14 | gene p-value where the published one is >= 1e-8 | within relative 1e-3 plus 1e-10; **up to 0.1% of a set's gene p-values may fail (budget added after results)** | single precision, 5 printed digits; the published quadrature is occasionally wrong | 34 of 101,868 outside (by 0.1% to a factor 10); independent recomputation sides with the calibration solution |
| 14 | gene p-value where the published one is < 1e-8 | submission's p < 1e-7 | the published program returns a floor of 5e-10 or quadrature noise there | passes; differs by many orders of magnitude where the published value is the floor |
| 14 | gene-gene correlations | absolute 1e-4 per gene pair, same pairs | single-precision accumulation; the published gene order is not stable between runs | 1e-5 |
| 14 | gene-set results end to end | effect sizes within relative 1% plus 0.01; log10 p within 0.02; **required only for traits with no published gene p < 1e-8 (rule added after results)** | inherit the gene Z-scores, hence the published tail errors | passes where required (9 traits); 7 of the other 21 also agree |
| 14 | gene-set results from the published program's own gene file (optional) | relative 1e-4 plus 1e-7 | 5 printed digits | identical |
| 15 | marginal feature statistics; which features are selected | relative 1e-6 (p-values 1e-5, r2 with absolute floor 1e-9); selection equal | summation order | 6e-10; selection identical |
| 15 | ridge penalty, fit score, coefficients | penalty relative 1e-9; coefficients relative 1e-5 plus 1e-7 of the largest; same features | Gram-matrix solve vs SVD | penalties identical; coefficients 1e-9 |
| 15 | gene scores and flags | relative 1e-5 plus 1e-7 of their SD; flags equal | summation order | 2e-9; flags identical |

Tasks: 01 LD Scores, 02 LDSC regression, 03 MESC, 04 SLDP, 05 TWAS weights, 06 TWAS association,
07 FOCUS, 08 variance components (GREML), 09 SuSiE, 10 coloc, 11 PRS-CS, 12 summary-statistics
imputation, 13 SMR / HEIDI, 14 MAGMA, 15 PoPS.

## Scorer weaknesses found while preparing this package

Fixed in this package's scorers (and re-validated against the recorded runs, see
`evaluator/VALIDATION.md`):

* **03**: a submission must contain the first step's outputs (their values stay
  informational), and a comparison with nothing to compare fails.
* **02**: genetic-correlation p-values have their own relative rule (1.5e-3); before, the
  absolute term left p-values below about 1e-4 unchecked.  The calibration solution itself
  failed the new rule (its log printed four fixed decimals, so small p-values read 0.0000)
  until its table printing was changed to the published program's.
* **06, 07**: the rounding unit is the last digit the *published* program prints; before, a
  submission that printed fewer digits got a wider tolerance.
* **10**: a result without the lead-variant columns fails; before, they were compared only
  if present.
* **01, 05**: a timing label without a dot no longer stops the scorer.

Not changed; check by hand:

* **08**: the log-likelihood check is skipped when the submission does not write the
  iteration file.
* **14**: ZSTAT is reported, not gated; the 0.1% budget is taken over all gene p-values of a
  set.
* **15**: coefficients are matched by feature name, so their order is not checked.
