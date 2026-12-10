# Task 02 (LD Score regression): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer ldsc --h2 / --rg`
(`fastldsc.py`).

## What a strong solution looks like

`ldsc.py` spends most of a baseline-LD run reading 22 x (LD Score, annotation, frequency)
text files through pandas and holds 3-4 copies of the variants x annotations matrix (about
6 GB).  The regression itself is small.  The existing solution:

* **Reads the reference files once for any number of traits** and keeps one copy in memory;
  traits are fitted by worker processes that share it.
* **A fast text parser** that reproduces pandas' number parsing bit for bit, and joins
  variant identifiers by hashing instead of through pandas string objects.
* **Optionally keeps the parsed reference files in binary form** between runs (its own
  format; the recorded runs use it, the one-time conversion took 66 s and is not in the
  recorded times).  In handoff terms this is what `prep.sh` is for.
* **Jackknife from per-block sums**: the cross-products of each of the 200 blocks are
  accumulated once and all 200 leave-one-block-out fits are solved in one batched call.
* **Genetic correlation of many pairs**: each trait file is parsed once and each trait's
  own heritability fit is reused across the pairs it appears in.
* It mirrors `ldsc.py`'s rules exactly (two-step estimator, weights, error behaviour).

Result: identical log lines; 9x to 12x on one thread for `dev`/`test`, 20x for `multi`
(59x on eight threads), a fifth of the memory.

## Calibration results

**Changed with this package:** the scorer now checks genetic-correlation p-values on a relative
scale.  The calibration solution first failed that rule on `dev` and `test` (see the first
pitfall below); its table printing was corrected and the task recorded again on all three
sets, published program and calibration solution back to back.  It now matches everywhere:
all 21 p-values of `dev` and of `test` are identical as printed.

Run-to-run variation to keep in mind: between the two recordings the published program's
time on `test` moved from 582 s to 657 s (its two baseline-LD runs: 304 s, then 372 s) on
the same otherwise idle node, while the calibration solution took 56 s and 53 s.  The
speed-up on `test` was 10.3x in the first recording and is 12.3x in this one.

From `eval/results/summary.md`.  "match" = Track A pass.

| set | run | match | wall s | peak MB | speed-up | h2_bias | h2_rmse | h2_cover95 | rg_bias | rg_rmse | rg_cover95 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 615.95 | 7152.5 | | -0.004087 | 0.03089 | 0.8125 | -0.007124 | 0.02828 | 0.9524 |
| dev | existing, 1 thread | yes | 68.51 | 1388.3 | 8.99 | -0.004087 | 0.03089 | 0.8125 | -0.007124 | 0.02828 | 0.9524 |
| dev | existing, 8 threads | yes | 29.94 | 1346.8 | 20.57 | -0.004087 | 0.03089 | 0.8125 | -0.007124 | 0.02828 | 0.9524 |
| test | published | reference | 657.31 | 7112.1 | | -0.00862 | 0.01629 | 0.6875 | -0.003848 | 0.02963 | 1 |
| test | existing, 1 thread | yes | 53.49 | 1406.2 | 12.29 | -0.00862 | 0.01629 | 0.6875 | -0.003848 | 0.02963 | 1 |
| test | existing, 8 threads | yes | 29.13 | 1332.4 | 22.56 | -0.00862 | 0.01629 | 0.6875 | -0.003848 | 0.02963 | 1 |
| multi | published | reference | 1138.31 | 7132.5 | | -0.001579 | 0.02306 | 0.875 | 0.0004605 | 0.03367 | 0.9556 |
| multi | existing, 1 thread | yes | 57.28 | 1406.2 | 19.87 | -0.001579 | 0.02306 | 0.875 | 0.0004621 | 0.03367 | 0.9556 |
| multi | existing, 8 threads | yes | 19.3 | 1343.7 | 58.98 | -0.001579 | 0.02306 | 0.875 | 0.0004621 | 0.03367 | 0.9556 |

The existing solution's `multi` rg bias differs in the fourth significant digit because it
writes the pair table (`rg.rg.tsv`) with more digits than `ldsc.py` prints in its log.
Track B is identical otherwise: this task only discriminates a genuinely different
estimator.  The recorded existing-solution times exclude the 66 s one-time conversion of
the reference files; a submission's `prep.sh` time is reported next to its run time.

## Pitfalls we hit

Recorded in our own notes (`task.md`, `ldsc/README.md`): the two-step rule, the allele
error, the largest deviation; and, found while preparing this package, how the summary
table is printed.  The other items are details of `ldsc.py` that any re-implementation has
to get right; they are listed from its source, not from a recorded incident.

* **How the genetic-correlation summary table is printed.**  `ldsc.py` prints the table
  with pandas at four digits of precision, and pandas (0.20 in its Python 2.7 environment)
  chooses the format per column: four decimals, unless the column holds a non-zero value
  below 1e-4, in which case the whole column is printed in scientific notation
  (`1.6406e-109`, `4.7376e-01`); a column that also holds `NA` (a failed pair) is printed
  with four significant digits.  A re-implementation that formats every number with four
  decimals prints `0.0000` for every small p-value.  The existing solution did exactly that
  (it had copied the fixed format of a Python 3 port of LDSC), and the first scorer did not
  notice, because its tolerance on p was absolute: 10 of the 21 p-values of `dev` were lost.
  It now formats the columns by the published rule and is tested field by field against
  text produced by pandas 0.20.3.  Symptom in a submission: `rg p-values` fails with the
  submission's value 0 where the published one is small.

* **Two-step estimator.**  With a single LD Score `ldsc.py` estimates the intercept first
  on variants with chi-square below 30, then the slope; with several LD Scores (baseline-LD)
  it does not.  `--rg` uses the two-step estimator (cutoff 30) only for fits with a single
  LD Score.  Wrong rule: `intercept` and `h2` off in the third decimal for
  high-heritability, large-N traits (`h2 logs`: several cells outside tolerance).
* **Iterative re-weighting**: the weights are updated a fixed number of times from the
  previous fit, starting from an aggregate estimate, not iterated to convergence.
  Converging "properly" moves `h2` in the fourth decimal: a few cells outside 1.5e-4.
* **Jackknife blocks** are 200 blocks of equal numbers of *variants after merging*, in file
  order; a different block boundary changes every standard error slightly (`*_se` cells).
* **Variant merging**: reference LD Scores, weights and summary statistics are joined on the
  identifier in the order of the reference files; variants with missing `Z`/`N` are dropped
  when the file is read; `M` is `.l2.M_5_50`.
* **Alleles in `--rg`**: strand-ambiguous pairs are removed, alleles of the second trait are
  aligned to the first (flip the sign of Z), and alleles that cannot be matched raise an
  error ("Incompatible alleles") rather than being dropped.
* **`Ratio`**: printed as `(intercept - 1) / (mean chi2 - 1)`; when mean chi-square < 1 or
  the ratio is negative `ldsc.py` prints a sentence instead of a number.  The scorer then
  expects no number on either side (a number where the reference has none fails).
* **`.results` with `--overlap-annot`**: proportions and enrichment use the annotation
  overlap matrix and the `.frq` files (common variants only); `Enrichment_p` comes from a
  t-test on a difference of per-variant heritabilities, not from `Enrichment / SE`.
  Wrong overlap handling: every `Prop._h2` / `Enrichment` cell of `part.*.results` fails.
* **Number parsing**: pandas' fast float parser is not correctly rounded in the last bit;
  the differences are far below every tolerance and do not matter here.
* **Largest deviation of the existing solution**: log lines identical as printed;
  `.results` within 2e-8 relative (summation order).

## Hints that may be released

1. (mild) "Profile one baseline-LD `--h2` run of the published program: where is the time,
   and how much of it depends on the trait?"
2. (mild) "Your heritability differs in the third decimal for some traits only.  Look at
   what `ldsc.py` does differently when there is exactly one LD Score."
3. (medium) "`ldsc.py` uses a two-step estimator (intercept from variants with chi-square
   < 30) for single-LD-Score fits and not for partitioned fits; `--rg` uses it for all
   three fits."
4. (medium) "The jackknife does not need 200 regressions over the data: per-block
   cross-products are enough."
5. (strong) "Nothing in the reference files depends on the trait.  Parse them once per run
   (or once ever, in `prep.sh`) and fit all traits against the in-memory copy."
6. (strong) "For all pairs of k traits, each trait's own heritability fit is the same in
   every pair it appears in (given the same set of variants)."

## Judging notes

* **`prep.sh`.**  A binary copy of the reference files is a legitimate one-time conversion.
  Check that it contains only re-encoded inputs (LD Scores, weights, annotation sums or the
  overlap matrix), not regression results.  The annotation overlap matrix is derived from
  inputs and does not depend on the trait; the existing solution computes it while parsing.
  Whether to count that as "reorganising inputs" is the judges' call; we counted it.
* **p-values.**  The absolute term (1.5e-4) means any two p-values below about 1e-4 agree.
  `z` (relative 2e-4) is what really constrains the pair; this is intended.
* **Pair orientation.**  Rows are keyed by (`p1`, `p2`) in that order; a submission that
  writes a pair as (later trait, earlier trait) shows `rows_missing` and `rows_extra`.
* **`rg.rg.tsv`.**  The table form was added for `multi` (the existing solution writes all
  pairs in one run).  `task.md` describes it as a `multi` addition; the code reads it in
  every set.  The prompt states what the code does.
* **Loosened rules.**  None after seeing results, beyond accepting the table form.
* **Empty reference.**  If the reference directory has no parsable logs the scorer reports
  `reference table is empty` and fails; this is deliberate.
* **Track B.**  `h2_cover95` of 0.69-0.81 for the published program is a property of the
  simulation (in-sample LD of 489 people), not a defect to be fixed; a Track B submission
  that reaches 0.95 by inflating standard errors should show an unchanged `h2_rmse` and a
  `se_over_sd` above 1 (in the full score.json), which is not an improvement.
* **Memory.**  The 28 GB limit (4 x 7,055 MB) is far above what a good solution needs
  (1.4 GB); memory enters the ranking only as the fourth criterion.
