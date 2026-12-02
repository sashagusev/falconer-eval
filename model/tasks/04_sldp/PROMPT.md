# Task 04: signed LD profile regression (SLDP)

## Goal (plain language)

A *signed* functional annotation gives, for each genetic variant, a predicted direction and
size of a molecular effect, for example how much the variant strengthens or weakens the
binding of a transcription factor.  SLDP asks whether, genome-wide, the variants' effects on
a trait go in the same direction as the annotation: a systematic positive (or negative)
correlation means the molecular mechanism raises (lowers) the trait.

GWAS statistics are blurred by LD, so the annotation is blurred the same way: its *signed LD
profile* is `R v`, the LD matrix times the annotation.  The GWAS effects are regressed on
the profile with weights that account for LD and for the trait's heritability; these
weights need, for each approximately independent LD block of the genome, a truncated
eigen-decomposition of the block's LD matrix.  Significance comes from an empirical null:
the per-block contributions get random signs, up to a million times.

Four steps: (1) decompose the reference panel's LD blocks, (2) signed LD profiles of the
annotations, (3) weighted GWAS statistics per trait, (4) regression and sign-flip test for
every annotation-trait pair.

## Published method

SLDP (Reshef et al. 2018 *Nat Genet* 50:1483), with its companion packages `gprim` and
`ypy`.  The upstream code runs under neither Python 2 nor Python 3 as it is; what was
benchmarked is a Python 3 port made by a small patch that changes no numerical result (the
port and the patch are described in `TOOLS.md`).  Programs, one per step:
`preprocessrefpanel`, `preprocessannot`, `preprocesspheno`, `sldp --seed 0`.
`reference.sh` (with `sets.sh`) shows exactly how they were run.

Three properties of the published code shape the runs:

* `preprocesspheno` writes a trait's `info` file only when chromosome 1 is among `--chroms`,
  so chromosome 1 is listed (only its `.bim` is read: the LD-block file has no block there);
* `sldp` reads the annotation names from the chromosome-22 annotation file, so a set that
  does not include chromosome 22 carries an all-zero placeholder annotation file for it,
  which is preprocessed but not analysed;
* SLDP writes its intermediate files next to its inputs, so `sets.sh` links the inputs into
  `OUTDIR/work` first.

No other implementation of SLDP is known.

## Inputs

Under `data/sldp/` unless a full path is given (the paths are set in `sets.sh`):

| file | content |
|---|---|
| `data/ldsc/1000G.EUR.QC.<chr>.{bed,bim,fam,frq}` | reference panel: 489 Europeans (1000 Genomes Phase 3) |
| `ref/print_snps.txt` | HapMap3 variants: profiles and weights are computed for these |
| `<set>/ldblocks.bed` | approximately independent LD blocks (Berisa & Pickrell) of the set's chromosomes |
| `reg/1000G.EUR.QC.hm3_noMHC.<chr>.bim` | regression variants |
| `data/ldsc/eur_w_ld_chr/` | genome-wide LD Scores, read by `preprocesspheno` for the heritability |
| `<set>/sim.annot.<chr>.sannot.gz` | 20 signed annotations, tab-separated `SNP A1 A2 TF1 ... TF20` (sparse; 30% of the rows are given for the other allele, 10% on the other strand) |
| `<set>/sim.<k>.sumstats.gz` | GWAS summary statistics of trait k (`SNP A1 A2 N Z`) |
| `<set>/h2g.tsv` | `trait h2g mean_chi2 n_snps`: the heritability value the published program computes for each trait (see below) |
| `multi/prep/svd/`, `multi/prep/annot/` | `multi` only: the outputs of `preprocessrefpanel` and `preprocessannot` of the published program for this set |

* **dev**: chromosomes 19-22 (125 LD blocks), 20 annotations, 10 traits.
* **multi**: chromosomes 19-22, the same kind of 20 annotations, 24 traits.
* **test** (not given): the same layout on other chromosomes, with another random seed and
  another simulated architecture.

Annotations and traits are simulated on those chromosomes (`simulate_sldp.py`).  On `dev`,
traits 1-7 have a directional effect of annotation TF1..TF7 respectively (7 true
annotation-trait pairs, signed correlation 0.07); the other 193 pairs are null.
Heritability on the chromosomes 0.01-0.03, GWAS sample size 100,000-400,000, 1% of the
variants causal for the non-directional part, annotations non-zero at 0.2%-2% of the
variants.

**Heritability.**  SLDP's regression weights use
`h2g = max((mean chi2 - 1) / mean(N * L2) * M, 0.03)` (LD Score regression with the
intercept fixed at 1; `M` counted genome-wide), which `preprocesspheno` computes itself.
`h2g.tsv` holds that value for each trait with 17 significant digits (`make_h2g.py`
documents the computation).  Track A requires the published program's value; `run.sh` may
compute it or read it from `h2g.tsv`, which is an input and exists for every set.  Because
the traits are simulated on a few chromosomes and `M` is genome-wide, the value is a
per-variant scale, not the trait's heritability.

## Required outputs

`*.gwresults` files in `OUTDIR`, tab-separated, which together hold one row per trait and
annotation with the columns `pheno annot z p mu se(mu) h2g rf h2v/h2g h2v supp(v)/M` as
written by `sldp --seed 0`: `pheno` = `sim.<k>`, `annot` = `TF<j>.R`, `p` the empirical
two-sided p-value from up to 1,000,000 sign flips, `z` the corresponding z-score with the
sign of the estimate.  The published program writes one file per trait,
`sim.<k>.gwresults`; the scorer reads every `*.gwresults` file of the directory, in any
number and under any name, and keeps the rows whose `pheno` is a trait of the set.

## Interface

Sets: `dev`, `multi`, `test`.  Timed-command labels: `refpanel`, `annot`, `pheno.<k>` or
`pheno.<anything>`, `sldp.<anything>` (the scorer reports the cost per step from the first
field of the label).  On `dev` and `test` all four steps must be run and timed; on `multi`
the first two are given (`multi/prep/`) and only steps 3 and 4 are run.  Memory limit: 5 GB
(4 x the published program's peak on `dev`, 1,100 MB, rounded up).

## How it is scored

### Track A

Rows are matched by (`pheno`, `annot`); the rows must be exactly the published ones
(`score.py`).

* `z`, `mu`, `se(mu)`, `h2g`, `rf`, `h2v/h2g`, `h2v`, `supp(v)/M`: within **1e-6 relative +
  1e-12 absolute** of the published value.
* `p`: within **1e-9 relative**, i.e. equal.  The empirical p-value is a count over random
  sign flips, so equality requires the same random sign sequence as the published program
  with `--seed 0`: the stream of NumPy's legacy generator after `np.random.seed(0)`, drawn
  as `np.random.binomial(1, 0.5, ...)` in the order and shapes `sldp` uses.  The same random
  stream is expected, not statistical agreement.
* The scorer also reports the correlation and the largest difference of `z` between the
  submission and the published program; these are informational.

Not compared: the intermediate files of steps 1-3 and the order of rows.

### Track B

From the `p` and `z` of the `*.gwresults` rows against `truth/<set>/sim.truth.tsv` (which
annotation, if any, has a directional effect on each trait).

Headline metrics: `fpr_0.05` = fraction of the null pairs with p < 0.05; `power_0.05` and
`power_0.01` = fraction of the true pairs with p below the threshold; `null_z_sd` = standard
deviation of z over the null pairs (1 when calibrated).  Also reported: false-positive rate
at 0.01, power at the Bonferroni threshold, mean z over the null pairs, mean z and fraction
with the correct sign over the true pairs, and the number of missing pairs.

Published program:

| set | fpr_0.05 | power_0.05 | power_0.01 | null_z_sd |
|---|---|---|---|---|
| dev (193 null, 7 true pairs) | 0.05181 | 1 | 0.7143 | 1.043 |
| multi (468 null, 12 true pairs) | 0.06838 | 0.5833 | 0.5 | 1.053 |

### Performance

Published program, one thread:

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| dev (4 steps, 10 traits) | 483.68 | 449.31 | 1099.6 |
| multi (steps 3 and 4, 24 traits) | 887.97 | 840.46 | 1101.7 |

The scorer reports the totals and the totals per step.

## Many traits (set multi)

24 traits against 20 signed annotations on chromosomes 19-22 (the `dev` architecture with
another seed; traits 1-12 have a directional effect of TF1..TF12: 12 true pairs, 468 null
pairs).  The outputs of the first two steps, computed once by the published program, are
given in `data/sldp/multi/prep/` (`sets.sh` points the configuration at them; the time they
took is in `prep/prep.tsv`) and are not part of the timed work.  The published program then
runs `preprocesspheno` and `sldp` once per trait.  Required output: the same rows as on the
other sets, for traits `sim.1` ... `sim.24`.  Track A and Track B as on the other sets.

## Known limits of this task

* 7 true pairs make power coarse (steps of 0.14 on `dev`): a difference of one pair is not
  meaningful.
* The null pairs are not independent (the 20 annotations are shared by all traits), so the
  false-positive rate has more spread than its count of pairs suggests.
* The sets cover three or four chromosomes because genome-wide preprocessing takes the
  published program about half an hour plus several minutes per trait; a real analysis has
  about 1,700 LD blocks.
* Track A fixes the heritability estimator and the seed.  A different heritability
  estimator changes every `z` slightly and is a Track B matter.
* The published `sldp` stops with an error when no background annotation is given; this is
  repaired in the benchmarked port and is not a behaviour to reproduce.
