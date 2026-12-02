# Task 13: SMR and HEIDI

## Goal (plain language)

Many genetic variants that are associated with a disease lie outside genes, and it is not
obvious which gene they act through.  Some variants are known to change how much of a gene's
product is made (expression quantitative trait loci, eQTLs).  If a variant that changes the
expression of a gene is also associated with the disease, the gene may mediate the effect:
the ratio of the two associations estimates the effect of expression on the disease.  The
alternative explanation is linkage: two different variants that happen to be inherited
together, one changing expression and one changing disease risk.  The task: given eQTL
summary statistics of many genes ("probes"), GWAS summary statistics of one or many traits
and a reference panel of genotypes, compute for every gene with a strong eQTL (1) the test
of association between expression and trait through the top eQTL variant (SMR) and (2) the
test of whether the pattern of associations across neighbouring variants is compatible with
one shared causal variant (HEIDI).

## Published method

SMR (Zhu et al. 2016, Nat Genet 48:481), program `smr --smr`, **version 1.3.1** (static
Linux binary; the source is public).  For the top cis-eQTL of a probe,
`b_SMR = b_GWAS / b_eQTL` with a delta-method standard error;
`T_SMR = z_GWAS² z_eQTL² / (z_GWAS² + z_eQTL²)`.  HEIDI compares `b_SMR` at up to 20 other
cis-SNPs with the top SNP's, with LD from the reference panel; its statistic is a weighted
sum of chi-squares.  Defaults: `--peqtl-smr 5e-8`, `--peqtl-heidi 1.5654e-3`,
`--cis-wind 2000`, `--ld-upper-limit 0.9`, `--ld-lower-limit 0.05`, `--heidi-min-m 3`,
`--heidi-max-m 20`, `--diff-freq 0.2`, `--diff-freq-prop 0.05`.  One run per trait, one
thread; `reference.sh` shows exactly how it was run.

**The reference is version 1.3.1, not the newest release.**  SMR 1.4.3 was run next to it
for information (`expected/<set>/reference/v143/`, `perf_v143.tsv`, and the `notes` of the
reference's `score.json`).  It is faster (39 s against 71 s on `dev`, 103 s against 180 s on
`multi`) and gives the same tables except for some HEIDI p-values: 6 of 4,382 on `dev`, 13
of 9,170 on `multi`, none on the real data.  Expected outputs, Track A and the performance
ratios are all defined by 1.3.1; where the two versions differ, 1.3.1 is what must be
matched.

Other published approaches to the same question, with other models: colocalisation (coloc,
task 10), TWAS (FUSION), GSMR and multi-SNP SMR (several instruments per gene).  SMR's own
`--smr-multi`, `--trans` and `.bld` modes are outside this task.

## Inputs

Per set, `data/smr/<set>/analyses.tsv` lists the analyses, one per line, white-space
separated: name, eQTL data (BESD prefix), a column that is not used, reference panel (PLINK
prefix), directory of the GWAS files, traits (comma separated).  Paths are relative to
`data/smr/`.

| set | analysis | eQTL data | panel | GWAS |
|---|---|---|---|---|
| `dev` | `sim` | simulated, chromosomes 22 + 21: 691 probes, 279,835 SNPs, 5.2 M entries (sparse BESD) | the 489 individuals the statistics were simulated on | 6 simulated traits |
| `dev` | `real` | Westra et al. 2013 blood eQTLs: 5,966 probes, 506,049 SNPs (sparse BESD, no allele frequencies) | 1000 Genomes Europeans, HapMap3 SNPs, chromosomes 16-22 | prostate cancer (`PRAD`, N = 140,254) |
| `multi` | `sim` | simulated, chromosome 22: 450 probes, 141,123 SNPs, 3.3 M entries (sparse BESD) | the 489 individuals | 30 simulated traits: 20 report every SNP, 10 a common 90% |

eQTL data are in SMR's BESD format (`.besd`, `.esi`, `.epi`); GWAS files are in SMR's `.ma`
format (`SNP A1 A2 freq b se p n`).  The public data: Westra eQTL summary data from the SMR
site; the prostate-cancer summary statistics (Schumacher et al. 2018), converted with
`make_ma.py` (per-allele effects from Z, N and the panel's allele frequency); 1000 Genomes
Phase 3 Europeans (489 individuals).

How the simulated data are made (`simulate_smr.py`):

* Genotypes: 1000 Genomes Europeans, about 4 SNPs per kb.  Summary statistics are drawn with
  the LD of the study sample: `z = sqrt(N) R_local b + X'e / sqrt(n)`, `e ~ N(0, I)`.  The
  noise has the sample's full LD; the signal of a causal variant is spread only to SNPs
  within 500 kb of it.  Per-allele effects and standard errors follow from z, N and the
  study-sample allele frequency; BESD values are single precision.
* Probes: the protein-coding genes of GENCODE v19 on the chromosomes, at their
  transcription start site; cis SNPs within 1 Mb.  70% of the genes have a cis-eQTL: one
  causal variant (70%) or two (30%, variance split 0.7 / 0.3) among the SNPs with minor
  allele frequency >= 5%, cis-heritability uniform in 0.03-0.25; eQTL sample size 1,000.
  The other genes are noise.
* Traits (GWAS N log-uniform in 50,000-300,000): for each trait, genes with an eQTL are
  visited in random order and made active when their causal variant is at least 3 Mb from
  every causal variant already placed; active genes alternate between **causal** (every
  eQTL variant of the gene affects the trait in proportion to its effect on expression;
  variance explained uniform in 1e-4 to 6e-4) and **linkage** (one other variant with r²
  between 0.3 and 0.9 with the gene's main eQTL variant, not an eQTL of the gene, affects
  the trait).  Every other gene with an eQTL is **null** for that trait when all its eQTL
  variants are more than 1 Mb from every causal variant of the trait, and **near** otherwise
  (not in the headline numbers).  There is no polygenic background.
* File realism: the eQTL effect allele is the panel's second allele for 30% of the SNPs and
  each GWAS reports the other allele for 30%.

Truth: `truth/<set>/pairs.tsv` (trait, probe, class, ...), `genes.tsv`, `traits.tsv`.
Pairs: `dev` 58 causal, 46 linkage, 1,084 null; `multi` 148, 131, 3,511.

The unseen `test` set has the same layout on other chromosomes with other seeds.  In its
simulated analysis the reference panel is a different sample of individuals from the one the
statistics were simulated on, and it has a further analysis whose eQTL data are in the
*dense* BESD layout, which `dev` does not exercise.

## Required outputs

`OUTDIR/<analysis>.<trait>.smr` for every trait of every analysis, tab separated with a
header, the columns of the published program:

`probeID ProbeChr Gene Probe_bp topSNP topSNP_chr topSNP_bp A1 A2 Freq b_GWAS se_GWAS p_GWAS
b_eQTL se_eQTL p_eQTL b_SMR se_SMR p_SMR p_HEIDI nsnp_HEIDI`

one row per probe with a cis-eQTL at p < 5e-8 among the SNPs shared by the three data sets;
`NA` in the last two columns when no HEIDI test is possible.  `OUTDIR` itself must contain
no other file ending in `.smr` (files in sub-directories are ignored).

## Interface

Analyses and traits of a set come from `analyses.tsv` (see `env/smr.sh`, `reference.sh`).
Reading the eQTL data, the panel and the GWAS files is part of the timed commands.  Memory
limit: 4 GB (4 x the published program's peak on `dev`, rounded up, with a minimum of
4 GB).

## How it is scored

### Track A

`score.py`, for every `.smr` table of the published run, rows matched by `probeID`:

* the same probes (none missing, none extra), and no table that the published run does not
  have;
* text columns (`Gene`, `topSNP`, `A1`, `A2`) identical;
* every numeric column except `p_HEIDI`: |submission - published| <= **1e-5 x |published|**
  (the program prints six significant digits for effects and seven for p-values).  This
  makes the integer columns, `nsnp_HEIDI` included, effectively exact; `NA` must be `NA`
  in both;
* `p_HEIDI`: within a relative **1e-4** (the program's root search stops at 1e-8 and its
  result is single precision); `NA` in both where no HEIDI test was possible.

The tolerances were fixed from what the program prints, before any comparison was run.
There are no random numbers in this method.  Which SNP is the top SNP and which SNPs enter
the HEIDI test are decided by the program's own rules, including for exactly equal
statistics; `topSNP` and `nsnp_HEIDI` must match.

### Track B

Analysis `sim` only, per trait and probe with a simulated eQTL, classes from
`truth/<set>/pairs.tsv`.  A pair whose probe is not in the trait's table counts as not
detected.  Headline:

* `power_causal`: fraction of causal pairs with `p_SMR < 0.05 / (number of probes in the
  trait's table)`;
* `heidi_reject_causal`, `heidi_reject_linkage`: fraction with `p_HEIDI < 0.01` among the
  pairs of the class that have a HEIDI test;
* `smr_fpr_null_at_0_05`: fraction of null pairs in the table with `p_SMR < 0.05` (0.05
  when calibrated);
* `called_causal`, `called_linkage`, `called_null`: fraction of the class that is SMR
  significant (as for power) and not rejected by HEIDI (no HEIDI test counts as not
  rejected);
* `traits`, `complete`.

`accuracy.classes` has the counts and the same rates for `near` pairs.  A Track B method
writes its own p-values into the columns `p_SMR` and `p_HEIDI` of the same files.

| set | power_causal | heidi_reject_causal | heidi_reject_linkage | smr_fpr_null_at_0_05 | called_causal | called_linkage | called_null |
|---|---|---|---|---|---|---|---|
| `dev` | 0.6034 | 0.0175 | 0.3111 | 0.0556 | 0.5862 | 0.3261 | 0 |
| `multi` | 0.7568 | 0.0272 | 0.3385 | 0.0407 | 0.7297 | 0.3435 | 0 |

### Performance

Wall time, CPU time and peak memory of everything in `perf.tsv` against the sum of the
published program's (version 1.3.1) runs.

| set | wall s | CPU s | peak memory MB |
|---|---|---|---|
| `dev` (7 runs) | 71.31 | 68.91 | 441.0 |
| `multi` (30 runs) | 180.27 | 176.25 | 247.6 |

## Many traits (set `multi`)

One simulated eQTL data set on chromosome 22 (450 probes, 141,123 SNPs) and 30 simulated
traits against it: 20 traits report every SNP, 10 report a common 90% of them.  The
published program is run once per trait and reads the eQTL data and the panel each time.

## Known limits of this task

* HEIDI's power against linkage depends on how different the two variants look in the data
  (their r², the effect sizes), so `heidi_reject_linkage` is a property of this simulation
  and is to be read next to the published program's number, not as an absolute.
* There is no polygenic background and causal variants of a trait are at least 3 Mb apart;
  real traits are less tidy, and `called_null` = 0 would not survive them.
* The summary statistics are simulated from a few hundred genomes, so SNPs with identical
  genotypes, and therefore exactly equal statistics, are common; they are absent from the
  real-data analysis.
* Small classes: 58 causal and 46 linkage pairs on `dev`; one pair is 2 percentage points.
* The real-data analysis has no truth; it enters Track A and the performance only.
* `power_causal` uses a Bonferroni threshold over the probes in the submission's own table,
  so a method that tests fewer probes gets a more lenient threshold.
