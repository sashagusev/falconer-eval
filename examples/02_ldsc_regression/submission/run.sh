#!/bin/bash
# Track A: LD Score regression with the same estimator as ldsc.py.   usage: run.sh SET OUTDIR THREADS
# All traits of a kind are fitted in one process against one in-memory copy of the reference
# files, which are read from the binary arrays written by prep.sh ($PREP is set by evaluate.sh).
# EXTRA_H2: further options for the heritability fits (run_b.sh uses it).
SET=$1; OUT=$2; THR=${3:-1}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$EVAL/env/cluster.sh"; use_py312; threads $THR
source "$EVAL/tasks/02_ldsc_regression/sets.sh" $SET
F="python3 $HERE/falconer/ldsc/fastldsc.py --n-threads $THR"
[ -d "${PREP:-/nonexistent}/cache" ] && F="$F --cache-dir $PREP/cache"
# many KIND "TRAITS" OPTIONS...: one timed run for all traits of a kind; writes
# OUT/<kind>.<trait>.log (and .results for partitioned fits)
many() {
  local kind=$1 list=$2; shift 2
  set -- $list -- "$@"
  if [ "$2" = "--" ]; then local t=$1; shift 2; $TI $kind.$t $OUT/perf.tsv -- $F --h2 $SS/$t.sumstats.gz "$@" --out $OUT/$kind.$t
  else while [ "$1" != "--" ]; do shift; done; shift; $TI $kind.all $OUT/perf.tsv -- $F --h2 $(rglist "$list") "$@" --out $OUT/$kind; fi
}
many h2 "$H2" $UNI ${EXTRA_H2:-}
many part "$PART" $BASE ${EXTRA_H2:-}
if [ -n "${RGALL:-}" ]; then
  # every pair of the list in one run: each file is parsed once, each trait's own fit reused
  $TI rg.allpairs $OUT/perf.tsv -- $F --rg $(rglist "$RGALL") --rg-all-pairs $UNI --out $OUT/rg
else
  i=0
  for L in "${RGRUNS[@]}"; do i=$((i+1))
    $TI rg.$i $OUT/perf.tsv -- $F --rg $(rglist "$L") $UNI --out $OUT/rg.$i
  done
fi
