# Task 01: LD Score estimation

## Goal (plain language)

Genetic variants that sit close together on a chromosome are correlated ("linkage
disequilibrium", LD).  The *LD Score* of a variant is the sum of its squared correlations
with all variants within a window around it; with functional annotations there is one sum
per annotation (each neighbour counted with its annotation value).  LD Scores are the input
of LD Score regression (task 02).  Computing them means correlating every variant with
thousands of neighbours across a reference panel of a few hundred people, for millions of
variants.

## Published method

`ldsc.py --l2` of LDSC (Bulik-Sullivan et al. 2015 *Nat Genet* 47:291; Finucane et al. 2015
*Nat Genet* 47:1228), run under Python 2.7 with a window of 1 cM on each side
(`--ld-wind-cm 1`) and its other options at their defaults.  `reference.sh` shows exactly
how it was run: each chromosome twice, once without annotations (`plain`, one LD Score per
variant) and once with the 97 annotations (`annot`).

Other published programs compute a closely related statistic (PLINK 2 `--ld-score`, LDAK)
but not the same numbers: with PLINK 2 most variants of chromosome 22 differ from
`ldsc.py` in the printed digits.  A Python 3 port of LDSC is maintained by CBIIT.

## Inputs

All under `data/ldsc/`:

| file | content |
|---|---|
| `1000G.EUR.QC.<chr>.{bed,bim,fam}` | PLINK genotypes of 489 Europeans (1000 Genomes Phase 3); the `.bim` carries the genetic positions (cM) |
| `baselineLD.<chr>.annot.gz` | 97 annotations per variant (baseline-LD v2.2), tab-separated: `CHR BP SNP CM` then one column per annotation |
| `print_snps.txt` | the variants to report (HapMap3), one identifier per line |

* **dev**: chromosome 22 (141,123 variants).
* **multi**: this task has no `multi` set (LD Scores do not depend on a trait).
* **test** (not given): the same files for other, larger chromosomes; `reference.sh` and
  `score.py` show how the chromosomes of a set are named.

## Required outputs

For every chromosome `C` of the set and each mode `M` in `plain`, `annot`, in `OUTDIR`:

* `M.C.l2.ldscore.gz`: gzip, tab-separated, header `CHR SNP BP` followed by one LD Score
  column per annotation (`L2` for `plain`; `<annotation>L2` for `annot`, as `ldsc.py` names
  them), three decimals, restricted to the variants of `print_snps.txt`.
* `M.C.l2.M` and `M.C.l2.M_5_50`: one line of whitespace-separated numbers, the sum of each
  annotation over all variants / over the variants with minor-allele frequency > 5%
  (for `plain`: the number of variants).

## Interface

Sets: `dev` and `test`.  Timed-command labels must have the form `l2.<mode>.<anything>`
with `<mode>` = `plain` or `annot` (the scorer groups the cost by the second field of the
label); all work that reads the genotypes or annotations and writes the files above must be
timed.  Memory limit: 5 GB (4 x the published program's peak on `dev`, rounded up).

## How it is scored

### Track A

Per chromosome and mode (`score.py`):

* `.l2.ldscore.gz`: rows are matched by `SNP`; the same set of variants must be present
  (none missing, none extra) and every column of the published file must exist under the
  same name.  Every numeric cell (the LD Scores, and `CHR`, `BP`) must be within **0.0015
  absolute** of the published value.  The files are rounded to three decimals, so this
  allows a difference of one unit in the last printed digit and nothing more.
* `.l2.M` and `.l2.M_5_50`: the same number of values, each within **1e-9 relative + 1e-9
  absolute** (sums of continuous annotations depend on the order of summation in the last
  digits).
* Not compared: the order of the rows, extra columns, the `.log` file, the `.annot` outputs.
  The scorer also reports the fraction of LD Scores that are identical as printed
  (`values_identical_as_printed`); it is informational.

There are no random numbers and no ties in this task.

### Track B

Not applicable: the statistic is defined by the published method.  A different estimator of
LD Scores is judged by the heritability estimates it produces (task 02).

### Performance

Published program, one thread:

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| dev | 128.14 | 126.65 | 1221.0 |

The scorer reports the total and the totals per mode.

## Many traits (set multi)

Not applicable: there is no `multi` set for this task.  How the cost grows is measured
instead by the larger chromosomes of `test`.

## Known limits of this task

* `dev` is one of the smallest chromosomes; memory and time on `test` are several times
  larger, and the memory limit applies there too.
* Only one window definition and the default options are exercised; an implementation is
  still expected to be a general replacement of `ldsc.py --l2` for this kind of input
  (rule 1 of the brief).
* The tolerance of one printed unit exists for rounding ties only.  A submission in which a
  noticeable fraction of the values differs by one unit computes something slightly
  different from the published program, and the judges may look at it by hand.
