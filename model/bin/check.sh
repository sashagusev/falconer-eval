#!/bin/bash
# Run your submission on a set you have and score it.
#   check.sh SUBMISSION_DIR TASK [SET=dev] [THREADS=1]
SUB=$(cd "${1:?submission directory}" && pwd); TASK=${2:?task}; SET=${3:-dev}; THR=${4:-1}
export EVAL=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); export TI="python3 $EVAL/bin/timeit.py"
OUT=${OUT:-$SUB/out/$SET.t$THR}; mkdir -p "$OUT"; : > "$OUT/perf.tsv"
( cd "$SUB" && bash run.sh $SET "$OUT" $THR ) > "$OUT/run.log" 2>&1; echo "run.sh exit code $?  (log: $OUT/run.log)"
python3 "$EVAL/tasks/$TASK/score.py" --set $SET --submission "$OUT" --out "$OUT/score.json" > /dev/null && python3 - "$OUT/score.json" <<'PY'
import json, sys
s = json.load(open(sys.argv[1]))
e = s.get('equivalence'); print('Track A:', 'no rule for this set' if not e else ('PASS' if e.get('pass') else 'FAIL'))
print('accuracy headline:', json.dumps((s.get('accuracy') or {}).get('headline')))
p = s.get('performance') or {}; print('performance:', json.dumps({k: v for k, v in p.items() if not isinstance(v, (dict, list))}))
PY
