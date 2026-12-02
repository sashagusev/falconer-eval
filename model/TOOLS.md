# The published programs

These are the programs the tasks start from, at the versions used to produce
`tasks/<task>/expected/*/reference`.  The expected outputs are already recorded, so nothing
here has to be installed to *score* a submission; install a program when you want to read
its code, profile it, or re-measure its cost on your machine.  `tasks/<task>/reference.sh`
is the exact command line; `env/*.sh` names the variables those scripts expect (set the
machine-specific ones in `env/site.sh`).

| task | program, version | source | runs with |
|---|---|---|---|
| 01, 02 | LD Score regression `ldsc.py` v1.0.1 | https://github.com/bulik/ldsc | Python 2.7; numpy, scipy, pandas, bitarray |
| 03 | MESC | https://github.com/douglasyao/mesc | Python 2.7 (as ldsc); calls PLINK 1.9 and its bundled `gcta_nr_robust` |
| 04 | SLDP (with its libraries gprim and ypy) | https://github.com/yakirr/sldp | written for Python 2; run here after a mechanical port to Python 3.9 (numpy, scipy, pandas, pysnptools) |
| 05, 06 | FUSION (`FUSION.compute_weights.R`, `FUSION.assoc_test.R`, `FUSION.post_process.R`) | https://github.com/gusevlab/fusion_twas | R 4.5 with optparse, glmnet 5.2; calls PLINK 1.90b7, `gcta_nr_robust` (GCTA 1.21), GEMMA 0.98.5 |
| 07 | FOCUS, `pyfocus` 0.803 | https://github.com/mancusolab/ma-focus | Python 3.9 |
| 08 | MPH 0.55.1 (REML); COXMM for the survival sets | https://github.com/jiang18/mph ; COXMM: the source as benchmarked is in the tools bundle (`tools/COXMM`) | C++ with Eigen and MKL; Python 3.12 with numpy, scipy, pandas, pybobyqa |
| 09 | susieR 2.0.0 (commit 4134b03) | https://github.com/stephenslab/susieR | R >= 4.3 |
| 10 | coloc 6.0.3 (commit 27776b1) | https://github.com/chr1swallace/coloc | R >= 4.3, with susieR |
| 11 | PRS-CS `PRScs.py` (commit fbc9ec0) | https://github.com/getian107/PRScs | Python 3.12; numpy 2.3, scipy 1.16, h5py 3.16 |
| 12 | RAISS 4.0.1 (commit baa02304) | https://gitlab.pasteur.fr/statistical-genetics/raiss | Python 3.12; numpy, scipy, pandas, joblib; calls PLINK 1.9 |
| 13 | SMR 1.3.1 | https://yanglab.westlake.edu.cn/software/smr/ ; source https://github.com/jianyangqt/smr | static Linux binary |
| 14 | MAGMA v1.10 | https://cncr.nl/research/magma/ (binary, source archive, gene locations NCBI37.3) | static Linux binary |
| 15 | PoPS v0.2 (commit 76eb86c) | https://github.com/FinucaneLab/pops | Python 3.12; numpy 2.3, scipy 1.16, pandas 2.3, scikit-learn 1.9 (its 2021 version pins no longer install) |

PLINK 1.9: https://www.cog-genomics.org/plink/ .

Versions matter.  Several tasks compare printed numbers digit for digit, and newer releases
of some programs give different numbers (for example SMR 1.4.3 differs from 1.3.1 in some
HEIDI p-values).  The reference for a task is always the version in this table.

Where a published program needs an interpreter that is no longer maintained (Python 2.7),
its recorded outputs remain the reference; you do not need to run it to take part.
