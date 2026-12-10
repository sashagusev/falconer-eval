# Validation record

What the scorers of this package give for the recorded runs, computed from the data bundles
exactly as an evaluator installs them (`make_judging_root.sh`, `fetch.sh public`, `fetch.sh hidden`,
calibration bundle unpacked separately; then `evaluator/bin/selfcheck.sh`).  Run the same
command after installing: it compares its verdicts with ours (`selfcheck.expected.tsv`) and
ends with `SELF-CHECK PASSED` or with the list of runs that differ.

* **published**: the published program's recorded outputs scored against themselves (must be
  "yes"; "no rule" where the set has no Track A).
* **calibration, 1 / 8 threads**: the calibration solution's recorded outputs: does it match the
  published program, and its speed-up and peak-memory ratio (published / calibration) as
  recorded back to back on one machine.

| task | set | published | calibration matches | speed-up, 1 thread | speed-up, 8 threads | memory ratio, 1 thread |
|---|---|---|---|---:|---:|---:|
| 01_ldscore | dev | yes | yes | 7.42 | 20.63 | 1.85 |
| 01_ldscore | test | yes | yes | 8.03 | 31.75 | 2.19 |
| 02_ldsc_regression | dev | yes | yes | 8.99 | 20.57 | 5.15 |
| 02_ldsc_regression | multi | yes | yes | 19.87 | 58.98 | 5.07 |
| 02_ldsc_regression | test | yes | yes | 12.29 | 22.56 | 5.06 |
| 03_mesc | dev | yes | yes | 6.4 | 7.51 | 0.9 |
| 03_mesc | multi | yes | yes | 0.91 | 6.4 | 1.1 |
| 03_mesc | test | yes | yes | 5.73 | 6.77 | 0.88 |
| 04_sldp | dev | yes | yes | 2.9 | 4.58 | 1.97 |
| 04_sldp | multi | yes | yes | 3.26 | 4.7 | 1.96 |
| 04_sldp | test | yes | yes | 2.87 | 4.71 | 2.22 |
| 05_twas_weights | dev | yes | NO | 13.64 | 68.96 | 2.21 |
| 05_twas_weights | multi | yes | NO | 18.78 | 128 | 1.72 |
| 05_twas_weights | test | yes | NO | 12.11 | 61.16 | 2.24 |
| 06_twas_assoc | dev | yes | yes | 22.89 | 35.35 | 3.73 |
| 06_twas_assoc | multi | yes | yes | 53.78 | 171 | 2.05 |
| 06_twas_assoc | test | yes | yes | 26.86 | 43.33 | 3.57 |
| 07_focus | dev | yes | yes | 19.83 | 20.36 | 0.84 |
| 07_focus | multi | yes | yes | 9.1 | 9.57 | 0.88 |
| 07_focus | test | yes | yes | 12.61 | 12.64 | 0.84 |
| 08_greml | dev | yes | yes | 1.59 | 6.9 | 0.56 |
| 08_greml | multi | yes | yes | 15.51 | 22.28 | 0.92 |
| 08_greml | survival_cohort | no rule | no rule | 18.5 | 23.78 | 3.56 |
| 08_greml | survival_dev | no rule | no rule | 27.33 | 32.6 | 3.45 |
| 08_greml | survival_test | no rule | no rule | 24.79 | 31.3 | 3.73 |
| 08_greml | test | yes | yes | 1.23 | 6.25 | 0.58 |
| 09_susie | dev | yes | yes | 33.93 | 41.6 | 22.25 |
| 09_susie | multi | yes | yes | 32.29 | 63.72 | 5.92 |
| 09_susie | test | yes | yes | 23.25 | 39.33 | 12.05 |
| 10_coloc | dev | yes | yes | 47.09 | 63.95 | 24.08 |
| 10_coloc | multi | yes | yes | 61.93 | 113.7 | 9.93 |
| 10_coloc | test | yes | yes | 25.64 | 49.17 | 13.64 |
| 11_prscs | dev | yes | yes | 5.69 | 32.87 | 1.52 |
| 11_prscs | multi | yes | yes | 5.99 | 37.89 | 1.21 |
| 11_prscs | test | yes | yes | 5.85 | 32.81 | 1.21 |
| 12_impute | dev | yes | NO | 25.71 | 47.81 | 7.63 |
| 12_impute | multi | yes | NO | 28.11 | 48.52 | 5.36 |
| 12_impute | test | yes | NO | 33.9 | 64.2 | 6.56 |
| 13_smr | dev | yes | yes | 6.56 | 12.69 | 1.16 |
| 13_smr | multi | yes | yes | 13.91 | 39.45 | 0.67 |
| 13_smr | test | yes | yes | 6.23 | 10.4 | 1.4 |
| 14_magma | dev | yes | yes | 6.8 | 15.29 | 0.28 |
| 14_magma | multi | yes | yes | 15.73 | 38.91 | 0.5 |
| 14_magma | test | yes | yes | 6.79 | 13.7 | 0.56 |
| 15_pops | dev | yes | yes | 21.75 | 51.64 | 4.95 |
| 15_pops | dev_loco22 | yes | yes | 26.67 | 63.63 | 6.36 |
| 15_pops | multi | yes | yes | 16.61 | 48.16 | 3.45 |
| 15_pops | test | yes | yes | 21.96 | 43.67 | 5.4 |

144 scored runs (48 task-set pairs); no scorer stopped with an error.  Last run on
2026-12-02, after every task archive was rebuilt (see "Other checks made").

## Where the calibration solution does not match, and why

* **05_twas_weights (all sets)**: by design.  The calibration solution's default engine no
  longer reproduces FUSION's helper programs digit for digit; it is level on accuracy.
* **12_impute (all sets)**: by design.  It does not reproduce the published program's truncated
  correlation structure and imputes about four times as many variants.

## Other checks made

* Two mock submissions (copies of the calibration outputs for 06_twas_assoc and 13_smr) were run
  through `evaluate.sh` on dev, test and multi and scored as the calibration solution does;
  while they ran, neither `expected/` nor `truth/` of the task was visible to them.
* An empty submission on a held-out set is scored as not matching.
* No text file in any bundle contains a path or host name of the machine the runs were
  recorded on; input files that list other inputs by absolute path are rewritten by `fetch.sh`
  to the place they are unpacked.
* The `score.json` files shipped in the bundles were written with the current rules: all
  recorded runs of the tasks whose scorers changed were scored again, every task archive was
  rebuilt (the data archives were not touched), and the task files in the archives were
  compared with the judging and calibration copies that this record was computed from.
* The scorers that were changed for this package (02, 03, 06, 07, 10; see `TOLERANCES.md`)
  give the same verdicts as before on every recorded run, except 02: under its stricter
  rule for p-values the calibration solution first failed on `dev` and `test`, because its
  log printed four fixed decimals where the published program prints scientific notation
  (10 of 21 p-values on `dev` read 0.0000).  The calibration solution was corrected and task
  02 recorded again, published program and calibration solution back to back; the rows of
  task 02 above are from that recording, scored from the rebuilt archives.  The published
  program's own time on `test` differed by 13% between the two recordings (582 s, then
  657 s), which moves the speed-up there from 10.3 to 12.3.
