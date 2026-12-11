#!/bin/bash
# Installation check of the judging root: score, for every task and set, (1) the published
# program's recorded outputs against themselves and (2) the calibration solution's recorded
# outputs, and print one line per run.  The last line is the verdict: SELF-CHECK PASSED when
# every run was scored and got the verdict recorded in evaluator/selfcheck.expected.tsv (the
# "matches" columns of evaluator/VALIDATION.md), otherwise SELF-CHECK FAILED with the runs that
# differ.  Exit status 0 / 1.  Takes about six minutes for all tasks.
#   selfcheck.sh JUDGING_ROOT CALIBRATION_DIR [TASK ...]
#       JUDGING_ROOT     made by make_judging_root.sh, with the public and hidden bundles unpacked
#       CALIBRATION_DIR  where the calibration bundle was unpacked
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "${1:?judging root}" && pwd); CAL=$(cd "${2:?calibration directory}" && pwd); shift 2
# default: every task of the package (a directory without a scorer is data of a task that is not in it)
TASKS=${*:-$(for t in $(ls "$ROOT/tasks"); do [ -f "$ROOT/tasks/$t/score.py" ] && echo $t; done)}
W=${SELFCHECK_OUT:-$PWD/selfcheck}; mkdir -p "$W"
cd "$ROOT" || exit 1
: > "$W/verdicts.tsv"
printf "%-20s %-16s %-10s %-9s %9s %9s %s\n" task set run matches speed-up mem_ratio headline
for t in $TASKS; do for s in $(ls "tasks/$t/expected" 2>/dev/null); do
  for run in reference ours.t1 ours.t8; do
    if [ $run = reference ]; then d=$ROOT/tasks/$t/expected/$s/reference; else d=$CAL/tasks/$t/expected/$s/$run; fi
    # the calibration solution's runs on the held-out sets travel with the hidden bundle
    [ -d "$d" ] || d=$ROOT/tasks/$t/expected/$s/$run
    [ -d "$d" ] || continue
    o=$W/$t.$s.$run.json
    EVAL=$ROOT python3 "tasks/$t/score.py" --set $s --submission "$d" --out "$o" > /dev/null 2> "$o.err" || { printf "%-20s %-16s %-10s SCORING FAILED: %s\n" $t $s $run "$(tail -1 "$o.err" | cut -c1-120)"; printf "%s\t%s\t%s\tSCORING FAILED\n" $t $s $run >> "$W/verdicts.tsv"; continue; }
    python3 - "$o" $t $s $run "$W/verdicts.tsv" <<'PY'
import json, sys
j = json.load(open(sys.argv[1])); e = j.get('equivalence'); p = j.get('performance') or {}; a = (j.get('accuracy') or {}).get('headline')
m = 'no rule' if not e else ('yes' if e.get('pass') else 'NO')
f = lambda v: '' if v is None else '%.4g' % v
print('%-20s %-16s %-10s %-9s %9s %9s %s' % (sys.argv[2], sys.argv[3], sys.argv[4], m, f(p.get('speedup_vs_reference')), f(p.get('memory_ratio_vs_reference')), json.dumps(a)[:150]))
open(sys.argv[5], 'a').write('\t'.join(sys.argv[2:5] + [m]) + '\n')
PY
  done
done; done
# the verdict: every expected run of the tasks checked must be there with the recorded result
python3 - "$HERE/../selfcheck.expected.tsv" "$W/verdicts.tsv" $TASKS <<'PY'
import sys
exp = {tuple(l.split('\t')[:3]): l.rstrip('\n').split('\t')[3] for l in list(open(sys.argv[1]))[1:]}
got = {tuple(l.split('\t')[:3]): l.rstrip('\n').split('\t')[3] for l in open(sys.argv[2])}
tasks = set(sys.argv[3:]); exp = {k: v for k, v in exp.items() if k[0] in tasks}
bad = ['%s %s %s: expected "%s", got "%s"' % (k + (v, got.get(k, 'not found'))) for k, v in sorted(exp.items()) if got.get(k) != v]
bad += ['%s %s %s: not in the expected list (got "%s")' % (k + (v,)) for k, v in sorted(got.items()) if k not in exp]
print()
if bad:
    print('SELF-CHECK FAILED: %d of %d runs differ from the record' % (len(bad), len(exp)))
    print('\n'.join('  ' + b for b in bad[:40]))
    sys.exit(1)
print('SELF-CHECK PASSED: %d runs scored, all with the recorded result (%d match the published program, %d do not by design, %d have no matching rule)'
      % (len(exp), sum(v == 'yes' for v in exp.values()), sum(v == 'NO' for v in exp.values()), sum(v == 'no rule' for v in exp.values())))
PY
