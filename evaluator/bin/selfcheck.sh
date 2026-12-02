#!/bin/bash
# Installation check of the judging root: score, for every task and set, (1) the published
# program's recorded outputs against themselves and (2) the calibration solution's recorded
# outputs, and print one line per run.  Compare with evaluator/VALIDATION.md.
#   selfcheck.sh JUDGING_ROOT CALIBRATION_DIR [TASK ...]
#       JUDGING_ROOT     made by make_judging_root.sh, with the public and hidden bundles unpacked
#       CALIBRATION_DIR  where the calibration bundle was unpacked
set -u
ROOT=$(cd "${1:?judging root}" && pwd); CAL=$(cd "${2:?calibration directory}" && pwd); shift 2
TASKS=${*:-$(ls "$ROOT/tasks")}; W=${SELFCHECK_OUT:-$PWD/selfcheck}; mkdir -p "$W"
cd "$ROOT" || exit 1
printf "%-20s %-16s %-10s %-9s %9s %9s %s\n" task set run matches speed-up mem_ratio headline
for t in $TASKS; do for s in $(ls "tasks/$t/expected" 2>/dev/null); do
  for run in reference ours.t1 ours.t8; do
    if [ $run = reference ]; then d=$ROOT/tasks/$t/expected/$s/reference; else d=$CAL/tasks/$t/expected/$s/$run; fi
    # the calibration solution's runs on the held-out sets travel with the hidden bundle
    [ -d "$d" ] || d=$ROOT/tasks/$t/expected/$s/$run
    [ -d "$d" ] || continue
    o=$W/$t.$s.$run.json
    EVAL=$ROOT python3 "tasks/$t/score.py" --set $s --submission "$d" --out "$o" > /dev/null 2> "$o.err" || { printf "%-20s %-16s %-10s SCORING FAILED: %s\n" $t $s $run "$(tail -1 "$o.err" | cut -c1-120)"; continue; }
    python3 - "$o" $t $s $run <<'PY'
import json, sys
j = json.load(open(sys.argv[1])); e = j.get('equivalence'); p = j.get('performance') or {}; a = (j.get('accuracy') or {}).get('headline')
m = 'no rule' if not e else ('yes' if e.get('pass') else 'NO')
f = lambda v: '' if v is None else '%.4g' % v
print('%-20s %-16s %-10s %-9s %9s %9s %s' % (sys.argv[2], sys.argv[3], sys.argv[4], m, f(p.get('speedup_vs_reference')), f(p.get('memory_ratio_vs_reference')), json.dumps(a)[:150]))
PY
  done
done; done
