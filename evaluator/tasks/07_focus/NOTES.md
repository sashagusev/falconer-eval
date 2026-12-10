# Task 07 (FOCUS): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer twas focus` (formerly
`fasttwas focus`).

## What a strong solution looks like

pyfocus enumerates every set of up to three genes of a region in Python and takes a
singular value decomposition of a small matrix for each set.

* **The same enumeration in C**, with a k x k Cholesky factorisation (k <= 3) on the stack
  per gene set instead of an SVD, and the running log-sums kept in the loop.  This is the
  whole gain of the gene-level part (13.5x).
* **Weights from a packed panel** (its own format, converted once in 5-7 s, not in the
  recorded times) instead of the sqlite database; the model-selection rule of `focus
  import` is applied on the fly.  All chromosomes in one process.
* **TWAS statistics and gene-gene correlations** computed as in task 06 (predicted
  expression of the reference individuals, no variants x variants LD matrix kept).
* **No thread option**: the one- and eight-thread rows are the same computation.
* **Many traits: nothing is shared.**  It takes one trait per run and loads the panel and
  the LD reference again each time (about 3 s per trait, mostly start-up).  The gain does
  **not** grow with the number of traits (9x on `multi` against 20x on `dev`).  A
  submission that loads once and computes each region's gene-gene correlation matrix once
  for all traits significant there should beat the calibration point on `multi`.
* **Track B candidate that exists**: the same model fitted by SuSiE over genes (up to 10
  causal genes, cost linear in the number of genes).  In a simulation like this one it was
  conservative (genes with PIP 0.5-0.9 causal 87% of the time), with fewer false calls (52
  vs 167 non-causal genes above 0.5) and fewer causal genes above 0.5 (2,083 vs 2,233): not
  better on these region sizes.

## Calibration results

From `eval/results/summary.md`.  "match" = Track A pass.

| set | run | match | wall s | peak MB | speed-up | causal PIP>0.5 | causal PIP>0.9 | false PIP>0.5 | calibration_error | frac causal in 0.5-0.9 |
|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 247.83 | 237.6 | | 1035/1935 | 874 | 106 | 0.00578 | 0.617 |
| dev | existing, 1 thread | yes | 12.5 | 283.1 | 19.83 | 1035/1935 | 874 | 106 | 0.00578 | 0.617 |
| dev | existing, 8 threads | yes | 12.17 | 283.2 | 20.36 | 1035/1935 | 874 | 106 | 0.00578 | 0.617 |
| test | published | reference | 221.79 | 242.0 | | 3281/5407 | 2874 | 131 | 0.00513 | 0.774 |
| test | existing, 1 thread | yes | 17.59 | 287.4 | 12.61 | 3281/5407 | 2874 | 131 | 0.00513 | 0.774 |
| test | existing, 8 threads | yes | 17.54 | 289.0 | 12.64 | 3281/5407 | 2874 | 131 | 0.00513 | 0.774 |
| multi | published | reference | 752.71 | 251.3 | | 2210/4137 | 1833 | 158 | 0.00425 | 0.724 |
| multi | existing, 1 thread | yes | 82.76 | 285.8 | 9.1 | 2210/4137 | 1833 | 158 | 0.00425 | 0.724 |
| multi | existing, 8 threads | yes | 78.63 | 290.5 | 9.57 | 2210/4137 | 1833 | 158 | 0.00425 | 0.724 |

The existing solution uses slightly **more** memory than pyfocus (memory ratio 0.84-0.88).
On `multi`, by part: the 20 traits 446 s vs 60 s (7.4x), the gene-level problems 307 s vs
23 s (13.5x).

## Pitfalls we hit

From `twas/README.md` and `task.md`; the items on regions, the `gencode37` prior and the
pseudo-inverse are from reading pyfocus, not from a recorded incident, and should be checked
against its source before a hint built on them is released.

* **The prior effect variance is set from the data of the region**: `z' R^+ z` (a
  least-squares solve with the correlation matrix), divided by the number of genes in the
  set.  Using a fixed prior variance gives PIPs that correlate highly but fail the 1e-6
  rule in every region (`genelevel.pips.tsv`: most cells outside tolerance).
* **Pseudo-inverse behaviour.**  pyfocus's Bayes factor uses an SVD of the sub-matrix; for
  nearly singular gene sets (two models of the same gene, correlation ~1) a Cholesky
  factorisation and the SVD route can differ.  The existing solution's Cholesky version
  stays within 1e-6 on all recorded sets; a submission that fails in a handful of regions
  with near-duplicate gene models has hit this.
* **Null model in the credible set.**  The credible set is taken over the genes *and* the
  null model, sorted by PIP, cumulative sum normalised by the total, until 0.9 is reached
  (the row that crosses 0.9 is included).  Leaving the null model out changes
  `in_cred_set` in many regions while every `pip` passes.
* **Tied PIPs.**  Rows with exactly equal PIPs can come out in either order in pyfocus's
  table.  The scorer matches rows by key, so order does not matter, but the credible-set
  flag of two tied rows at the 0.9 boundary can swap: a text cell outside tolerance in
  `PRAD.focus.tsv`, in 0-2 rows.
* **Model selection from the panel.**  The FOCUS database holds, per gene, the non-`top1`
  model with the best cross-validated R2, with zero weights dropped (`focus import`).  A
  submission working from the `.wgt.RDat` files must apply the same rule or its
  `twas_z_pop1` differs for the genes where FUSION's best model is `top1`.
* **Regions and significance.**  Only LD blocks containing a GWAS variant with P < 5e-8 are
  fine-mapped; block boundaries come from the file shipped with pyfocus (`37:EUR`).  One
  region more or fewer shows as `rows_missing` / `rows_extra`.
* **Prior probability `gencode37`** = 1 / (number of genes in the block according to the
  gene annotation shipped with pyfocus), not 1 / (number of gene models in the panel).
* **Printing**: TWAS z and PIPs with 3 significant digits; the scorer allows one unit of
  the last digit.
* **Labels not compared.**  `tissue` and `ref_name` are labels stored in the database; a
  tool that reads the panel from another format prints other labels.  They were excluded
  from the comparison, presumably for that reason (see Judging notes).
* **Defect:** a region containing a variant that is monomorphic in the reference panel
  aborts the whole chromosome in pyfocus.  Not triggered by the task's files as far as the
  recorded runs show (all tables match); a submission that continues where pyfocus aborts
  would have extra rows.
* **Largest deviation of the existing solution**: real-data tables identical (874 rows
  genome-wide in our comparison; with two populations, two rows with tied PIP in swapped
  order); gene-level PIPs within the 1e-6 rule (the exact maximum is in the `score.json`
  files on the cluster, not in the local records).

## Hints that may be released

1. (mild) "Time the two parts separately.  In the gene-level part, how many gene sets does a
   region of 24 gene models have?"
2. (mild) "Your PIPs are close but not within 1e-6: check how the published program sets
   the prior variance of the causal effects.  It is not a constant."
3. (medium) "Your PIPs match and your credible sets do not: the null model is a row of the
   credible-set computation."
4. (medium) "Each gene set needs the inverse and determinant of a matrix of size at most
   3 x 3.  That does not need a general SVD routine or a Python-level loop."
5. (strong) "Move the enumeration into compiled code: a k x k Cholesky per set, log-sum-exp
   accumulation per gene, no allocation inside the loop."
6. (strong, `multi`) "For 20 traits against one database and one LD reference, what is
   recomputed 20 times although it does not depend on the trait?"

## Judging notes

* **Track B has little headroom by construction** on `dev` and `multi` (data simulated from
  the model FOCUS assumes).  The `test` set contains a second scenario (`dense`: three times
  the stated prior, larger effects, sometimes more than three causal genes) on which a more
  flexible method can do better; `accuracy.by_scenario` in the score.json shows it.  The
  prompt tells the model that part of `test` is drawn from a different model without saying
  how.
* **Reading Track B.**  More causal genes above 0.5 with more false calls is not an
  improvement; use `calibration_error` and the 0.5-0.9 bin together with the counts.  A
  submission that reports only high-confidence genes (conservative PIPs) lowers false calls
  and power together, as the SuSiE variant does.
* **Excluded columns.**  `tissue` and `ref_name` are excluded (`score.py`: "labels of the
  weight database, not results").  The existing solution reads the panel from another
  format, so this rule was most likely shaped by it (2 of 20 columns, every row).  A submission reading the sqlite database
  can reproduce them, but is not required to.
* **Empty tables on `multi`.**  Traits 3, 6 and 17 have no significant region; the scorer
  accepts a missing or header-only file there and fails a submission that reports rows.
* **Tied PIPs** at the credible-set boundary (see pitfalls) can cost a pass through one
  cell.  If the only cells outside tolerance are `in_cred_set_pop1` of rows with equal
  `pips_pop1`, treat it as a pass.
* **Threads.**  The enumeration over regions parallelises trivially; the existing solution
  does not do it, so an eight-thread submission can exceed its numbers without any new
  idea.
* **Imputed inputs**: as in task 06, pyfocus's own imputation of missing variants is not
  exercised.
* **`make_genelevel.py` was not shipped to the model**: it runs the existing solution to
  capture the real correlation matrices.  The prompt describes the simulation in words
  (the model, the prior, V = 30).
* **Truth file** (`truth/<set>/genelevel.truth.tsv.gz`) was not in the local copy when this
  package was prepared; add it from the cluster (`dev`, `multi` for the model; `test`
  here).  Without it `score.py` stops with an error after Track A.
