# Task 14 (MAGMA): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer magma`.

## What a strong solution looks like

* **One pass over the panel per gene.**  Genotypes are decoded for the gene's SNPs, scaled
  once so that a dot product of two rows is MAGMA's correlation, and kept (subsampled, single
  precision) while the gene is within 5 Mb of later genes.
* **All neighbours in one product.**  The correlations of a gene with every gene of its 5 Mb
  neighbourhood come from one matrix product, followed by sums over row and column segments.
* **A tail probability that is accurate everywhere.**  MAGMA evaluates the weighted
  chi-square tail with Imhof's formula by adaptive quadrature and falls back to simulation
  (up to 1e9 draws; 5e-10 when none exceeds the statistic); the genes that hit the fallback
  take most of its run time.  The existing solution takes the same integral along the
  vertical line through the saddle point of the cumulant generating function, where the
  integrand is of order one: the same relative accuracy at 0.5 and at 1e-250, and no
  simulation.  This is both the largest speed gain on real data and the reason its small
  p-values differ from MAGMA's.
* **Many traits: nothing but the statistic depends on the trait.**  The annotation, the
  decoding of the panel, the eigenvalues of every gene (or block), `NPARAM` and the
  gene-gene correlations depend only on which SNPs a study reports.  Per gene, traits are
  grouped by the SNPs they report in it; a group shares everything, and per trait there
  remain a sum of squares per block and one tail probability.  When traits report different
  SNPs in a gene, each distinct SNP set gets its own eigenvalues, but the product with the
  neighbours is still done once on the union.  One more study reporting the same SNPs costs
  about 0.4 s where a separate run costs 9.6 s.
* **Gene sets**: every block of linked genes is factorised once for all traits and all
  sets; the gene results are used from memory, not read back.
* It uses **more memory than MAGMA** (618 MB against 175 MB on dev), within the 4 GB limit.

## Calibration results

From `eval/results/summary.md`.  Track B is identical for the two programs on dev and test
and differs in one digit of one number on multi.

| set | run | match | wall s | peak MB | speed-up | gene_fpr_0.05 | gene_fpr_0.001 | gene_power_bonferroni | set_fpr_0.05 | set_power_0.01 |
|---|---|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 561.34 | 174.5 | | 0.05 | 0.00054 | 0.2708 | 0.055 | 0.3333 |
| dev | existing, 1 thread | yes | 82.57 | 618.2 | 6.8 | 0.05 | 0.00054 | 0.2708 | 0.055 | 0.3333 |
| dev | existing, 8 threads | yes | 36.72 | 614.4 | 15.29 | same | | | | |
| test | published | reference | 213.99 | 223.6 | | 0.0506 | 0.00036 | 0.2368 | 0.0567 | 0.5 |
| test | existing, 1 thread | yes | 31.53 | 401.4 | 6.79 | 0.0506 | 0.00036 | 0.2368 | 0.0567 | 0.5 |
| test | existing, 8 threads | yes | 15.62 | 357.6 | 13.7 | same | | | | |
| multi | published | reference | 752.53 | 130.1 | | 0.0535 | 0.00094 | 0.4135 | 0.0456 | 0.4375 |
| multi | existing, 1 thread | yes | 47.85 | 259.1 | 15.73 | 0.0535 | 0.00094 | 0.4135 | 0.0454 | 0.4375 |
| multi | existing, 8 threads | yes | 19.34 | 258.0 | 38.91 | same as 1 thread | | | | |

"yes" here means a pass **under the loosened rules** described in the judging notes; the
existing solution does not pass the rules as first written.

## Pitfalls we hit

Read from MAGMA's source and confirmed against the binary; the manual specifies none of it.

* **SNPs used**: in the annotation, the panel and the GWAS file; a SNP listed twice in the
  GWAS file is dropped altogether; `N < 50` dropped; panel SNPs with more than 5% missing
  calls, no minor allele or variance below 1e-8 dropped.  Alleles are not used.  Scorer:
  `nsnps_different`.
* **Eigenvalues** below 1e-4 times their mean are dropped.  **`NPARAM`** is
  `round(1 + prop (k - 1))` with `prop` from the sum of squared eigenvalues between its
  values for complete and for no LD.  Scorer: `nparam_different`.
* **Large genes**: more SNPs than min(panel size / 2, 1000) are cut into equal blocks of
  consecutive SNPs whose p-values are combined by Brown's method.  With a 489-person panel
  the limit is 244 SNPs, so this is common on the dense panel of `test` and rare on dev.
  Scorer: p-values of large genes outside tolerance on `test` only.
* **`N`** is the mean of the SNPs' sample sizes, rounded.  Scorer: `n_different` on the
  traits of `multi` that lack 2% of the SNPs.
* **Gene statistic from a p-value file**: MAGMA converts each SNP's p-value back to a
  chi-square quantile; `prep.py` prints p with 12 digits and writes 1e-300 where it
  underflows.  Working from Z directly gives the same statistic except for those rows.
* **Gene-gene correlations**: genes within 5 Mb (as long as the first gene of MAGMA's queue
  is within 5 Mb); genes or blocks of 100 or more SNPs use every s-th SNP, s = min(k / 50,
  5).  A quirk of the binary has to be reproduced or `.genes.raw` differs: the correlation
  between a gene analysed in blocks and one that is not is divided once more by the
  within-gene sqrt(sum r^2) of the latter.  Scorer: `correlations_outside_tolerance`,
  concentrated on pairs involving large genes.
* **Gene order is not stable in MAGMA**: genes with the same start and stop come out in
  different orders in different runs of the binary (it differs between the two traits of
  dev).  The scorer therefore compares correlations per gene pair; `genes_in_other_order`
  is informational.
* **Missing calls in the panel**: means over observed calls, missing set to the mean,
  products rescaled by n / (n - missing).  The 1000 Genomes panels here have none.
* **Gene sets**: Z truncated at -3 and at mean + 6 standard deviations; correlations to the
  power 1.1; eigenvalues below 0.1 dropped per block of linked genes; residualisation on
  gene size, density, inverse minor allele count, sample size when it varies, and their
  logs; "effective genes - 2" degrees of freedom; sets with fewer than 2 analysed genes
  dropped; a set whose indicator keeps less than 2.5% of its variance after the intercept
  is skipped; set names of 30 or more characters are abbreviated in `VARIABLE`.  Scorer:
  `gsa_fixed` isolates this step from the gene analysis.
* **MAGMA's tail probability is the defect of the published program in this task.**  Below
  about 1e-9 its p-values are the floor 5e-10 or quadrature noise (in the prostate-cancer
  GWAS: 5e-10 for genes whose p-value is 3e-46 and 6e-34).  Above 1e-8 it is occasionally
  off by up to a few percent, rarely more (genes of two SNPs in almost complete LD; p-values
  below about 1e-5).  Scorer: `genes_reference_p_below_1e8`,
  `genes_reference_p_at_floor_5e10`, `gene_p_budget.outside_tolerance`, `worst_p`.

## Hints that may be released

1. (mild) Time the three steps of the published run per trait, and within the gene analysis
   look at which genes take the time on the real study.
2. (mild) Score the published output against itself and read `genes_reference_p_below_1e8`
   and `genes_reference_p_at_floor_5e10`: what does MAGMA do for very significant genes?
3. (medium) The manual does not say which SNPs and eigenvalues are dropped, how `NPARAM` is
   computed, or when a gene is split into blocks; the source does.  Get `NSNPS` and `NPARAM`
   identical before looking at p-values.
4. (medium) The correlations in `.genes.raw` are computed on a subsample of the SNPs of
   large genes, and one normalisation differs for genes analysed in blocks.  Compare your
   correlations with the published ones separately for pairs with and without a large gene.
5. (strong) The tail of a weighted chi-square sum can be integrated accurately at any
   significance if the path of integration is moved to the saddle point; no simulation is
   needed.
6. (strong, many traits) Eigenvalues, blocks, `NPARAM` and gene-gene correlations depend on
   which SNPs a study reports, not on its statistics.

## Judging notes

**Two rules were loosened after seeing results.**  The prompt states them neutrally as
rules; the history is this.

1. **The 0.1% budget on gene p-values** (`P_EXCEPTIONS = 1e-3`, `gene_p_budget`).  As first
   written, every gene with a published p-value of 1e-8 or more had to satisfy
   `|P - P_pub| <= 1e-3 P_pub + 1e-10`.  The first comparison showed 18 of 36,253 such
   p-values on dev and 16 of 61,320 on multi outside it (none on test; 34 of 101,868 over
   the three sets), by 0.1% to a factor of ten.  For the largest differences the tail
   probability was recomputed independently, by importance sampling (4e6 draws under
   exponential tilting) and, for genes with two components, by numerical convolution
   (`eval/tasks/14_magma/check_tail.py`, not shipped to the model): every one agreed with
   the existing solution and not with MAGMA.  The budget was added so that a correct
   implementation is not failed for MAGMA's errors.  `strict_pass` in the score still
   reports the rule as first written.  The budget allows 36 cells on dev and 61 on multi;
   the existing solution uses half of it on dev.
2. **End-to-end gene-set agreement only for traits without a published gene p-value below
   1e-8.**  Written after seeing that the end-to-end comparison on the real study (which
   has 40-odd such genes) cannot hold under any tolerance: the gene-set regression takes
   the gene Z-scores as input, MAGMA's Z-scores for its most significant genes come from
   the 5e-10 floor or from noise, and a submission with correct small p-values has different
   Z-scores for exactly those genes (the truncation at 6 standard deviations limits but does
   not remove the effect).  For such traits the comparison is reported under
   `equivalence.informational`.

The other tolerances (identity of `NSNPS` / `NPARAM` / `N`, 1e-4 on correlations, 1e-4 on
`fixed/` gene-set results, the split at 1e-8 with "also below 1e-7") were fixed beforehand
from MAGMA's source.

Further points for the judge:

* **Both loosened rules favour a submission that is more accurate than MAGMA, and they also
  let a less accurate one through.**  A submission whose p-values are *wrong* for up to 0.1%
  of the genes passes the budget just as well.  When `gene_p_budget.outside_tolerance` is
  not zero, look at `worst_p` and ask which side is right; `check_tail.py` (adapt its
  `kernel` column to the submission) decides it for single-block genes.  A model that
  follows rule 4 of the brief will have shown this itself.
* **Very small p-values are unchecked.**  For published p < 1e-8 the only requirement is
  "below 1e-7".  A submission that reproduces MAGMA's 5e-10 floor and one that computes
  1e-46 both pass; the second is the better work.  Compare a few against an independent
  computation if it matters.
* **`ZSTAT` is not enforced by the code** (see the disagreements listed in the hand-off
  report): `z_outside_tolerance` is reported only.  It follows from P, so a correct P with a
  wrong Z would be a formatting bug; check that it is zero or explained.
* **`fixed/` is optional and scored if present.**  It is the cleanest test of the gene-set
  model (existing solution: all traits pass at 1e-4).  Because `run.sh` may not read
  `expected/`, the prompt asks for a separate `run_fixed.sh`; on `test` you have to supply
  the published `.genes.raw` files to it.  If a submission's required end-to-end checks are
  few (most traits informational), ask for `fixed/`.
* On `dev` the end-to-end check is informational for the real study and required for the
  simulated trait only if that trait has no published p-value below 1e-8; read
  `summary.gsa_end_to_end_required_pass` ("k/n") to see how many traits were actually
  required.  If n is 0 for a set, Track A's gene-set part rests on `fixed/` alone.
* `env/magma.sh` (shipped) names the panel and window of `test`: a submission needs them to
  run there.  It reveals that `test` uses a dense panel of chromosomes 20-22 and a 10 kb
  window.
* `data/magma/multi/traits_same_snps.txt` lists the traits that report identical SNP sets;
  it exists for one of the existing solution's side measurements and is a hint.  Do not
  ship it.  `score.py` reads it only when a run has `perf_extra.tsv`.
* `score.py` still contains the logic for the existing solution's extra timing files
  (`perf_single.tsv`, `perf_extra.tsv`); it is inert for a submission that does not write
  them.
* `truth/` for this task exists only on the cluster at the time of writing (all three
  sets).
* The model's `simulate.py` imports `stagelib` (declared "not part of this package") in
  place of the Falconer PLINK reader.
