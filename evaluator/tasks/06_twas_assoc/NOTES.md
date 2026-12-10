# Task 06 (TWAS association and conditional analysis): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer twas assoc` / `post`
(formerly `fasttwas`).

## What a strong solution looks like

FUSION starts one R process per chromosome and trait, loads one compressed R file per gene,
and builds a variants x variants LD matrix for every gene.

* **A packed weight panel.**  The existing solution converts the panel once (its own
  format: one uncompressed file with all weight matrices, integer-coded variant names and
  alleles, every number the same 64-bit value) and reads it in a fraction of a second.
  Conversion took 5.5 s (`dev`) and is not in the recorded times; in handoff terms this is
  `prep.sh`.  It reads R's file format without R.
* **No LD matrix for the statistic.**  The denominator of the TWAS Z-score, w' LD w, is the
  variance of the predicted expression of the reference individuals: one matrix-vector
  product (people x variants) instead of a variants x variants matrix.
* **Everything that does not depend on the trait is done once**: process start, panel and
  reference loading, allele matching, decoding and standardising each gene's genotypes, the
  predicted expression of the reference individuals.  A further trait costs parsing its
  file and one dot product per gene.  GWAS files are parsed once for all chromosomes.
* **Exact output formatting**: a re-implementation of R's `format()` for data frames, and
  sums accumulated in 80-bit precision as R's `scale()` does, so that printed digits agree.
* **It does not impute.**  FUSION imputes Z-scores of variants a GWAS does not report
  (gene by gene); the existing solution leaves imputation to a separate pre-processing tool
  (task 12).  That is why the GWAS of tasks 06 and 07 were imputed beforehand
  (`data/twas/gwas_imputed`): both tools then see complete files and FUSION's imputation
  step never runs.  With incomplete files the existing solution gives different numbers for
  the affected genes.

Result: all tables equal to FUSION's up to print rounding; 23-27x on one thread for
`dev`/`test`, 54x for `multi` (171x on eight threads).

## Calibration results

From `eval/results/summary.md`.  "match" = Track A pass.  No Track B on `multi`.

| set | run | match | wall s | peak MB | speed-up | power | false_positive_rate | mean_chisq_causal |
|---|---|---|---|---|---|---|---|---|
| dev | published | reference | 226.61 | 740.0 | | 21/34 | 0.0042 | 31.1 |
| dev | existing, 1 thread | yes | 9.9 | 198.5 | 22.89 | 21/34 | 0.0042 | 31.1 |
| dev | existing, 8 threads | yes | 6.41 | 188.4 | 35.35 | 21/34 | 0.0042 | 31.1 |
| test | published | reference | 337.14 | 1111.4 | | 22/51 | 0.0013 | 20.8 |
| test | existing, 1 thread | yes | 12.55 | 311.0 | 26.86 | 22/51 | 0.0013 | 20.8 |
| test | existing, 8 threads | yes | 7.78 | 271.0 | 43.33 | 22/51 | 0.0013 | 20.8 |
| multi | published | reference | 513.03 | 337.3 | | | | |
| multi | existing, 1 thread | yes | 9.54 | 164.5 | 53.78 | | | |
| multi | existing, 8 threads | yes | 3.0 | 172.0 | 171.01 | | | |

Track B is identical for both; the task only discriminates a different statistic.  The
recorded existing-solution times exclude the one-time panel conversion (2-7 s per panel).

## Pitfalls we hit

All from `twas/README.md` ("Equivalence", "Findings") and `task.md`.

* **R's number formatting.**  FUSION writes with `write.table(format(...))`: R picks the
  number of significant digits, fixed or scientific notation, and a common format per
  column.  A `%g`-style printer gives the right value in another form.  In the scorer the
  comparison is numeric (one unit of the coarser side's last digit), so a different but
  equally precise format passes as `cells_within_tolerance`; printing *fewer* digits than
  FUSION passes too, as long as the value is within one unit of the coarser print.  See
  Judging notes.
* **80-bit sums in `scale()`.**  R standardises genotypes with long-double accumulation;
  plain double precision changes the last bits of a Z-score and, rarely, the last printed
  digit: a handful of `cells_within_tolerance`, none outside.
* **Allele matching.**  GWAS, panel and reference alleles are matched, flipped where
  swapped, and strand-ambiguous variants are dropped.  A missed flip gives a wrong `TWAS.Z`
  for whole traits (the simulated traits with half the variants on the other allele):
  hundreds of cells outside tolerance in `sim.<t>.*.dat`.
* **Model choice.**  The model with the best cross-validated R2 is used; `top1` uses only
  the single best variant, the other models all their weights.  `MODELCV.R2`, `MODELCV.PV`,
  `NWGT` depend on it.
* **Ties in `BEST.GWAS.ID` / `EQTL.ID`.**  The variant with the largest |Z| is not unique
  when two variants have exactly the same Z (frequent after imputation, for variants in
  perfect LD).  R's `which.max` takes the first; another order of the variants gives the
  other.  Counted as `id_ties` and accepted when the Z printed next to it is the same.
* **Imputation inside FUSION** (ImpG with a 0.1 ridge, when at most half of the weight is
  missing, `--max_impute 0.5`, `--min_r2pred 0.7`) is not exercised by the files of this
  task.
* **Defect:** a weight file without `hsq` inherits the heritability of the previous gene in
  FUSION's output (`HSQ` column).  A correct implementation prints `NA` there: a text cell
  outside tolerance.  Reproduce or flag under brief rule 4.
* **FUSION stops on GWAS files with empty fields**; not exercised here.
* **Conditional analysis runs on each side's own TWAS table.**  A TWAS Z one printed unit
  apart (-1.266 / -1.267) moves the conditional Z of its locus in the third decimal; hence
  the 0.5% rule for the post-processing files.  Very small conditional P-values (below
  1e-322) differ in their last digit between R and other arithmetic.
* **Largest deviation of the existing solution** (our own genome-wide comparisons, not this
  task's files): TWAS, real panel: 97,502 cells identical, 40 rounding ties, 0 beyond.
  Conditional analysis from the same TWAS tables: 1.13 M cells, 1 tie, 1 P-value 3.0e-323
  vs 2.5e-323; from each side's own tables on a simulated panel: 688 of 703 files agree
  without the 0.5% rule.

## Hints that may be released

1. (mild) "How long does the published program take for one chromosome with zero genes?
   Start-up and loading are part of its cost."
2. (mild) "Your tables differ in the last printed digit of a few cells: that is within the
   rule.  If they differ in format (scientific versus fixed), read R's `format()`."
3. (medium) "The simulated traits where half of the variants are reported for the other
   allele are a good test of your allele matching."
4. (medium) "The denominator w' LD w does not require the LD matrix: think about what
   X w is, for the reference genotypes X."
5. (strong) "Nothing about the panel, the reference genotypes or their standardisation
   depends on the GWAS.  For 50 traits, do all of it once."
6. (strong) "The `.wgt.RDat` files are ordinary R serialisations: they can be converted
   once (`prep.sh`) into something that loads instantly."

## Judging notes

* **Rules loosened after seeing results** (both are in the prompt):
  1. *Post-processing files: relative difference up to 0.5% accepted.*  Added because each
     side runs `post_process` on its own TWAS table; in our simulated comparison 15 of 703
     files needed it.  The number of cells that needed it on this task's sets is not in
     the local records; read `cells_within_tolerance` and `max_rel_diff_within_tolerance`
     of the `PRAD.*` post files in the existing solution's `score.json` on the cluster.
  2. *`BEST.GWAS.ID` / `EQTL.ID` ties.*  Added with the `multi` set; in our comparison of 2
     of the 50 traits it was 1 cell in 193,752.  Reported as `id_ties`.
* **The 0.5% rule could hide a slightly different conditional computation.**  A submission
  whose post files show many cells within tolerance but few identical deserves a second
  run with the published TWAS tables as input to the submission's post step (then the
  agreement should be to print rounding).
* **Fewer printed digits.**  `printed.py` measures the unit from the coarser of the two
  prints, so a submission that prints, say, 3 significant digits everywhere would pass
  with a tolerance of one unit of *its* last digit.  `cells_identical` versus
  `cells_within_tolerance` exposes this: the existing solution has a few dozen
  within-tolerance cells per 100,000.  Treat a large within-tolerance share as a failure of
  "numbers formatted as FUSION prints them".
* **Imputed inputs.**  The published program's imputation is not tested.  A submission that
  implements it gets no credit from the scorer and one that omits it is not penalised;
  note in the report which it is.  The files carry three extra columns (`IMPUTED R2
  LDSCORE`) that neither tool reads.
* **`multi` has no post-processing and no truth**; it measures cost only.
* **Track B.**  The false-positive rate is only meaningful relative to FUSION's on the same
  set (the simulator leaks signal to distant genes).  34 and 51 causal pairs: one pair is
  2-3 percentage points of power.
* **Truth files** (`truth/<set>/sim.truth.tsv`, `sim.genes.tsv`) were not in the local copy
  when this package was prepared; add them from the cluster.  Without them `score.py`
  stops with an error on `dev` and `test` after Track A.
* **Helpers shipped to the model**: `printed.py`, `simulate_gwas.py` and a generic PLINK
  reader (`plinkbed.py`, taken from the existing solution's source under a neutral name).
