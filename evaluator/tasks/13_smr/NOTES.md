# Task 13 (SMR / HEIDI): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer smr`.

## What a strong solution looks like

The existing solution reproduces all 23,408 rows of the 45 recorded tables (same probe, top
SNP and number of HEIDI SNPs; other numeric columns within a relative 6e-7, the 23,276
HEIDI p-values within 4e-6).

* **Work per set of SNPs, not per trait.**  Which SNPs are shared by the eQTL data, the
  panel and the GWAS, each probe's top eQTL, the SNPs of its HEIDI test and their LD do not
  depend on the GWAS values.  Traits are grouped by the eQTL SNPs they can use (after the
  allele and frequency checks); per group and probe all of that is computed once.  Per
  trait there remains reading its file and, per probe, a covariance matrix of at most 20
  SNPs, its eigenvalues and one tail probability.
* **Probes screened in one pass**: the largest cis |z| of every probe is found with array
  operations over all entries of the sparse eQTL file; only probes that can pass the 5e-8
  threshold are visited.
* **Genotypes stay packed**: the panel is memory-mapped, allele frequencies are counted on
  the packed bytes, dosages are decoded only for the (at most 500) SNPs of a probe's HEIDI
  test.  The published program holds the genotypes of all shared SNPs in memory.
* **The tail probability reproduced as the program computes it** (see pitfalls), in C.
* **Threads** over GWAS files and probes.
* Not fast: it is Python.  Start-up, parsing a GWAS file of a million rows and a
  millisecond of interpreter overhead per probe make one thread only 1.3-1.8x faster than
  the published program on the small real-data analysis; the gain comes with dense SNP sets
  and with the number of traits (30 traits one call each: 73.6 s; one call: 13.0 s).  A
  compiled implementation should beat it comfortably.
* The existing solution's own eQTL file layout brought nothing for sparse data (12.2 s on
  the BESD files against 13.0 s on its own layout on `multi`).  A `prep.sh` conversion is
  not where the gain is.

## Calibration results

From `eval/results/summary.md`.  Track B is identical for the two programs (identical
tables), so it is given once per set.

| set | run | match | wall s | peak MB | speed-up |
|---|---|---|---|---|---|
| dev | published (1.3.1) | reference | 71.31 | 441.0 | |
| dev | existing, 1 thread | yes | 10.87 | 379.7 | 6.56 |
| dev | existing, 8 threads | yes | 5.62 | 354.8 | 12.69 |
| test | published (1.3.1) | reference | 111.89 | 885.8 | |
| test | existing, 1 thread | yes | 17.96 | 630.9 | 6.23 |
| test | existing, 8 threads | yes | 10.76 | 649.7 | 10.4 |
| multi | published (1.3.1) | reference | 180.27 | 247.6 | |
| multi | existing, 1 thread | yes | 12.96 | 372.2 | 13.91 |
| multi | existing, 8 threads | yes | 4.57 | 423.1 | 39.45 |

| set | power_causal | heidi_reject_causal | heidi_reject_linkage | smr_fpr_null_at_0_05 | called_causal | called_linkage | called_null |
|---|---|---|---|---|---|---|---|
| dev | 0.6034 | 0.0175 | 0.3111 | 0.0556 | 0.5862 | 0.3261 | 0 |
| test | 0.7742 | 0.0556 | 0.3373 | 0.0421 | 0.7204 | 0.2471 | 0 |
| multi | 0.7568 | 0.0272 | 0.3385 | 0.0407 | 0.7297 | 0.3435 | 0 |

SMR 1.4.3, for information: 39.5 s / 63.0 s / 102.6 s on dev / test / multi.  Against it
the existing solution's one-thread speed-ups are 3.6x / 3.5x / 7.9x, and on the two
real-data analyses 1.4.3 is level with or faster than the existing solution on one thread.
Memory is about that of the published program, not lower (on `multi` the existing solution
uses 1.5x more).

Track B is open: HEIDI rejects only a third of the linkage pairs in this simulation, so a
method that separates linkage from causality better has room.

## Pitfalls we hit

Established from SMR's source and checked against the 1.3.1 binary.  Each shows in the
scorer as a `topSNP` text mismatch, an `nsnp_HEIDI` mismatch (both count as
`cells_outside_tolerance`), or `heidi_outside_tolerance`.

* **Top SNP ties.**  The top SNP is the largest eQTL |z| among the probe's cis SNPs that are
  in all three data sets (so it depends on which SNPs the GWAS reports); among values within
  1e-6 of each other the **last** one in the order of the data wins.  The order is that of
  the file for sparse BESD and that of the panel for dense BESD.  Shows as: `topSNP`
  differs on a few probes, with everything else on those rows off.
* **`--peqtl-heidi` is 1.5654e-3 in the program** (its documentation says 1.57e-3), and the
  program turns it into a chi-square threshold by step halving (10.0000027), not by an
  exact quantile.  Shows as: `nsnp_HEIDI` off by one on a few probes.
* **HEIDI SNP selection**: z² above that threshold; if more than 500, the 500 with the
  largest |z|; LD with the top SNP from the panel, with missing calls set to the SNP's mean
  and the top SNP's sums passing through single precision; SNPs with r² with the top SNP
  outside (0.05, 0.9) removed; pairwise pruning in which, of each pair with |r| > sqrt(0.9),
  the SNP that is in more such pairs is removed (the earlier one when equal); then the 20
  with the largest |z|, exact ties in favour of the **later** SNP.  Shows as: `nsnp_HEIDI`
  equal but `p_HEIDI` off by percent, or `nsnp_HEIDI` different.
* **p_HEIDI is an approximation, and has to be the same approximation.**  The tail of the
  weighted sum of chi-squares is a saddle-point approximation (Kuonen 1999) whose root is
  found by Brent's method to 1e-8, with a five-term polynomial for the normal tail
  (Abramowitz and Stegun 26.2.17), a Satterthwaite approximation when the saddle point
  fails, and the result rounded to single precision.  A more accurate tail probability
  (Davies, Imhof) differs from the program in the third or fourth digit.  Shows as:
  `heidi_outside_tolerance` on most rows with `heidi_max_rel_diff` around 1e-3.
* **Alleles**: compared as upper-case strings, equal to the eQTL data's in the same or the
  swapped order; no strand flips; other SNPs are dropped.  The reported `Freq` is the
  panel's frequency of the eQTL effect allele.  The frequency check uses the panel's
  frequency and whichever of the GWAS and `.esi` frequencies are given (the Westra data
  have none); a trait is stopped when more than 5% of the SNPs fail.
* **Output formatting**: six significant digits for effects, `%e` for p-values; `p_GWAS` is
  the p-value column of the `.ma` file as given, not recomputed.
* **Version.**  SMR 1.4.3 differs from 1.3.1 in some HEIDI p-values: 6 of 4,382 rows on
  dev, 1,105 of 9,724 on test (median difference 0.3%; 4 calls change at p = 0.01), 13 of
  9,170 on multi, none on the real data.  The pattern fits one cause: 1.4.3 keeps different
  SNPs among those with *exactly* equal eQTL |z| when it takes the 500 or 20 largest.  Such
  ties are SNPs with identical genotypes in the simulated-from sample; they are common in
  statistics simulated from a few hundred genomes and absent from real data.  The source on
  GitHub behaves like 1.3.1.  Reversing the tie order reproduces some of the 1.4.3 cases
  and breaks others, so 1.4.3's rule is not known.

## Hints that may be released

1. (mild) Check which version your reading of the source corresponds to; the reference is
   the 1.3.1 binary.
2. (mild) When a table differs in `topSNP` on a few probes, look for SNPs with exactly equal
   eQTL z-scores in that probe.
3. (medium) The HEIDI p-value is an approximation with a specific root search and a specific
   normal-tail formula; an exact method will not match to 1e-4.  Find `pchisqsum` in the
   source.
4. (medium) The default of `--peqtl-heidi` in the binary is not the number in the
   documentation, and the program converts it to a chi-square threshold in its own way.
5. (strong) Tie rules: top SNP, the last among values within 1e-6; the 20 HEIDI SNPs, exact
   ties in favour of the later SNP; pruning removes the SNP that is in more high-LD pairs,
   the earlier one when equal.
6. (strong, many traits) Nothing about a probe's top SNP, HEIDI SNPs or their LD depends on
   the GWAS values, only on which SNPs the GWAS reports.

## Judging notes

* **Nothing was loosened.**  The tolerances were fixed before any comparison was run, from
  what the program prints.
* **The reference is 1.3.1.**  A model that (reasonably) builds from the newest release, or
  reads the newest source, may match 1.4.3 where the two differ.  On `test` that is about a
  tenth of the HEIDI p-values, so it fails Track A there while nearly passing on `dev`
  (6 rows).  The prompt states the version and the dev / multi counts; it does not state
  the cause.  A submission that demonstrably matches 1.4.3 instead (score it with
  `--reference expected/<set>/reference/v143`) has done equivalent work against the other
  version: record it as such and judge by hand.
* `expected/<set>/reference/v143` and `perf_v143.tsv` are published-program outputs; they
  are part of what the model may see for `dev` and `multi`.
* **A stray `.smr` file in the output directory fails Track A** ("unexpected files"); the
  prompt says so.  If a submission fails only for that reason, remove the file and re-score.
* **Scorer gap:** a published table with no rows would fail any submission
  (`compare_tables` refuses an empty reference).  It does not occur in the recorded sets.
* `power_causal` uses a Bonferroni threshold over the probes in the submission's own table;
  a Track B method that tests fewer probes gets a more lenient threshold.  Compare the
  number of rows with the published program's before reading power.
* The `test` set differs from `dev` in two ways the model is told about in one sentence: the
  reference panel is the other half of the individuals (LD mismatch), and one analysis uses
  a dense BESD file (where the order that decides top-SNP ties is the panel's, not the
  file's).  A submission that handles only sparse BESD fails `test` on that analysis.
* `analyses.tsv` in the data has a third column with the path of the existing solution's own
  eQTL file (`native/*.npz`).  The model's `reference.sh` and `env/smr.sh` call it "a column
  that is not used"; the column should be blanked (a placeholder such as `-`, so that the
  field count stays the same) and `data/smr/native/` must not be shipped.
* Not shipped to the model: `edge_cases.sh`, `compare_smr.py`, `make_edge.py` (they run the
  existing solution next to the published program on 18 irregular inputs and non-default
  options: wrong or missing frequencies, unknown alleles, lower case, missing standard
  errors, duplicated SNPs, missing genotype calls, every option).  They remain in
  `eval/tasks/13_smr/` and can be adapted to probe a submission's generality (rule 1): the
  held-out sets use default options and clean files only.
* The model's copies of `simulate_smr.py` and `make_ma.py` import a module `stagelib` that
  is declared "not part of this package" in place of the Falconer modules the originals
  use (PLINK reader, BESD writer, chi-square tail); they document how the data were made
  and are not runnable as shipped.
