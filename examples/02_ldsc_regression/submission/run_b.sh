#!/bin/bash
# Track B: the same program with the regression intercept of the heritability fits fixed at 1
# (ldsc.py's own option --intercept-h2 1) instead of estimated.  Genetic correlations are
# unchanged.   usage: run_b.sh SET OUTDIR THREADS
EXTRA_H2="--intercept-h2 1" exec bash "$(dirname "${BASH_SOURCE[0]}")/run.sh" "$@"
