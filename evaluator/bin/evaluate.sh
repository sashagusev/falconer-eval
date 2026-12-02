#!/bin/bash
# Run one submission on the sets of a task and score it.
#
#   evaluate.sh SUBMISSION_DIR TASK [SETS] [THREADS]
#       SUBMISSION_DIR  the model's submission/<task>/ directory (run.sh, optional build.sh, prep.sh, run_b.sh)
#       TASK            e.g. 06_twas_assoc
#       SETS            default "dev test multi"
#       THREADS         default "1 8"
#   environment:  ROOT     the full package root: model/ with the public AND the hidden bundle unpacked into it
#                          (default: ../../model relative to this script)
#                 RESULTS  where outputs and scores go (default: ./results)
#                 TIME_FACTOR  a run is stopped after TIME_FACTOR x the published program's recorded wall
#                          time on that set (default 3; raise it on a slower machine)
#                 TRACK    A (run.sh, default) or B (run_b.sh)
#
# The submission never sees expected outputs or truth: it runs against a staging copy of the
# package root that links bin/, lib/, env/, data/ and the task's scripts, but has no
# expected/ and no truth/.  Scoring is done afterwards against the full root.
set -u
SUB=$(cd "${1:?submission directory}" && pwd); TASK=${2:?task}; SETS=${3:-"dev test multi"}; THREADS=${4:-"1 8"}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "${ROOT:-$HERE/../../model}" && pwd); RESULTS=${RESULTS:-$PWD/results}; TRACK=${TRACK:-A}
[ -d "$ROOT/tasks/$TASK" ] || { echo "no such task under $ROOT: $TASK" >&2; exit 1; }
RUN=sh; [ "$TRACK" = B ] && RUN=run_b.sh || RUN=run.sh
[ -f "$SUB/$RUN" ] || { echo "$SUB has no $RUN" >&2; exit 1; }
mkdir -p "$RESULTS/$TASK"; RES=$(cd "$RESULTS/$TASK" && pwd)

# staging root without expected/ and truth/
STAGE=$RES/stage; mkdir -p "$STAGE/tasks/$TASK"
for d in bin lib env data tools BRIEF.md TOOLS.md; do [ -e "$ROOT/$d" ] && ln -sfn "$ROOT/$d" "$STAGE/$d"; done
for f in "$ROOT/tasks/$TASK"/*; do
  b=$(basename "$f"); case $b in expected|truth) continue;; esac
  ln -sfn "$f" "$STAGE/tasks/$TASK/$b"
done
export EVAL=$STAGE TI="python3 $STAGE/bin/timeit.py"

cd "$SUB" || exit 1
if [ -f build.sh ]; then echo "== build"; bash build.sh > "$RES/build.log" 2>&1 || echo "BUILD FAILED (see $RES/build.log)"; fi
for set in $SETS; do
  ref=$ROOT/tasks/$TASK/expected/$set/reference
  [ -d "$ref" ] || { echo "== $set: no recorded reference under $ROOT (hidden bundle not unpacked?), skipped"; continue; }
  limit=$(awk -F'\t' -v f="${TIME_FACTOR:-3}" 'NR>1 || $2+0>0 {s+=$2} END{printf "%d", (s>0 ? s*f : 3600)+60}' "$ref/perf.tsv" 2>/dev/null); limit=${limit:-3660}
  if [ -f prep.sh ]; then
    mkdir -p "$RES/$set/prep"; : > "$RES/$set/prep/perf.tsv"
    $TI prep "$RES/$set/prep/perf.tsv" -- bash prep.sh $set "$RES/$set/prep" > "$RES/$set/prep/run.log" 2>&1
  fi
  for t in $THREADS; do
    out=$RES/$set/track$TRACK.t$t; mkdir -p "$out"; : > "$out/perf.tsv"
    echo "== $TASK $set, $t thread(s), limit ${limit}s"
    PREP=$RES/$set/prep timeout "$limit" bash $RUN $set "$out" $t > "$out/run.log" 2>&1; rc=$?
    echo "$rc" > "$out/exit_code"; [ $rc = 124 ] && echo "   stopped at the time limit"
    ( cd "$ROOT" && EVAL=$ROOT python3 "tasks/$TASK/score.py" --set $set --submission "$out" --out "$out/score.json" > /dev/null 2> "$out/score.err" ) \
        || echo "   scoring failed: $(tail -1 "$out/score.err")"
  done
done
python3 "$HERE/report.py" "$RES" "$ROOT/tasks/$TASK"
