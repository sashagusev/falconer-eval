#!/bin/bash
# One-time conversion of the reference files into binary arrays.   usage: prep.sh SET OUTDIR
# Writes OUTDIR/cache: the LD Scores, regression weights and the annotation overlap matrix,
# re-encoded.  Nothing in it depends on a trait.  The implementation fills its cache as a
# side effect of a run, so three throwaway fits of the set's first trait are made here and
# their results discarded (OUTDIR/log).  evaluate.sh times this script as a whole.
SET=$1; OUT=$2
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$EVAL/env/cluster.sh"; use_py312; threads 1
source "$EVAL/tasks/02_ldsc_regression/sets.sh" $SET
F="python3 $HERE/falconer/ldsc/fastldsc.py --n-threads 1 --cache-dir $OUT/cache"
mkdir -p "$OUT/cache" "$OUT/log"
$F --h2 $SS/sim.1.sumstats.gz $UNI --out $OUT/log/uni
$F --h2 $SS/sim.1.sumstats.gz $BASE --out $OUT/log/base
$F --rg $SS/sim.1.sumstats.gz,$SS/sim.2.sumstats.gz $UNI --out $OUT/log/rg
