# Task 01 (LD Score estimation): evaluator notes

Written for the evaluator; the evaluation is open book, so the model may read it too.
The existing solution is Falconer's `falconer ldsc --l2` (`fastldsc.py`).

## What a strong solution looks like

`ldsc.py` decodes genotypes through Python lists, correlates 50 variants at a time in
double precision, and multiplies every correlation with a dense annotation matrix.  The
existing solution keeps the statistic and changes how it is computed:

* **Integer dot products.**  Genotypes are kept as one byte (0/1/2).  The dot product of two
  byte vectors is exact in integers and is done 32-64 people per CPU instruction; the
  correlation follows from the integer sum with one multiplication per variant pair.
* **The same pairs of variants as `ldsc.py`.**  `ldsc.py`'s window is not "everything within
  1 cM": it walks the chromosome in chunks of 50 variants, and which neighbours a variant
  gets depends on its chunk.  The existing solution replays that walk exactly.
* **Sparse annotations.**  Most annotation values are zero; only non-zero entries are
  accumulated, so 97 annotations cost little more than one.
* **Threads with a fixed work plan**, so results are bit-identical for any thread count.
* **Fast text output** that rounds exactly as pandas' `%.3f` does.

Result: byte-identical files, 7-8x faster on one thread, 20-30x on eight, about half the
memory.

## Calibration results

From `eval/results/summary.md`.  "match" = Track A pass.  No Track B for this task, and no
`multi` set.

| set | run | match | wall s | peak MB | speed-up |
|---|---|---|---|---|---|
| dev | published | reference | 128.14 | 1221.0 | |
| dev | existing, 1 thread | yes | 17.26 | 661.5 | 7.42 |
| dev | existing, 8 threads | yes | 6.21 | 827.6 | 20.63 |
| test | published | reference | 686.8 | 4245.5 | |
| test | existing, 1 thread | yes | 85.53 | 1939.0 | 8.03 |
| test | existing, 8 threads | yes | 21.63 | 2182.9 | 31.75 |

The memory limit in the prompt is 5 GB (4 x the published peak on `dev`).  The published
program itself needs 4.2 GB on `test`, so the limit is not generous there: a submission that
holds a whole large chromosome as 8-byte numbers will exceed it.

## Pitfalls we hit

* **The window is defined by `ldsc.py`'s chunked traversal (`--chunk-size 50`), not by
  distance alone.**  A "correct" exact 1 cM window gives different numbers for almost every
  variant (PLINK 2 `--ld-score`: 97.7% of the variants of chromosome 22 differ).  In the
  scorer: tens of thousands of `cells_outside_tolerance`, `max_abs_diff` far above 0.0015,
  `values_identical_as_printed` well below 1.
* **The estimator is the bias-adjusted r2**, `r2 - (1 - r2) / (n - 2)`, not plain r2.  Shows
  as a systematic offset in every LD Score.
* **Missing genotypes are mean-imputed** before standardising (not exercised much by this
  panel, but part of the method).
* **Rounding of the printed value** (pandas `%.3f`).  A different rounding rule shows as a
  small fraction of cells differing by exactly 0.001: these pass (tolerance 0.0015), and
  `values_identical_as_printed` drops slightly below 1.
* **`.l2.M` of continuous annotations** depends on summation order in the last digits; the
  1e-9 tolerance covers it.  `.l2.M_5_50` uses minor-allele frequency > 5% computed from the
  panel; a `>=` instead of `>` shows as `same.l2.M_5_50: false`.
* **`--print-snps`** restricts the rows written, not the variants that enter the sums.

## Hints that may be released

1. (mild) "Read how `ldsc.py` decides which variants are in the window of a given variant;
   it is not only the 1 cM distance."
2. (mild) "Compare your LD Scores with the published ones for the first and last few
   hundred variants of the chromosome separately from the middle."
3. (medium) "The window of a variant depends on the block of 50 variants (`--chunk-size`)
   it is processed in.  Reproduce the traversal, not the definition in the paper."
4. (medium) "Most of the published program's time is not in the correlation itself: profile
   genotype decoding and the annotation products."
5. (strong) "Genotypes are small integers.  Sums of products of small integers are exact,
   need no floating point, and vectorise very well; the correlation can be recovered from
   the integer sum and per-variant means and norms."
6. (strong) "The annotation matrix is mostly zeros; accumulate only over its non-zero
   entries."

## Judging notes

* Nothing here needs judgement in the normal case: the existing solution is byte-identical,
  so `values_identical_as_printed` should be 1.0 or very close.  A pass with, say, 5% of
  values one unit off deserves a look at the cause (different window logic that happens to
  stay within 0.0015 is not plausible; a float32 computation is).
* No rule of this task was loosened after seeing results.
* The scorer compares `CHR` and `BP` as numbers with the same 0.0015 tolerance (harmless).
* Row order and extra columns are not checked; a submission that writes extra columns still
  passes.
* The scorer takes the per-mode cost from the second field of the label; a label without a
  dot makes `score.py` stop with an error.  The prompt states the label form.
* `task.md` says `.l2.M` must agree to a relative 1e-9; the code uses 1e-9 relative plus
  1e-9 absolute.  The prompt states what the code does.
