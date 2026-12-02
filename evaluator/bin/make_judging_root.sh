#!/bin/bash
# Build the private judging copy of the package root: model/ plus the evaluator-only pieces a
# scorer needs for the held-out sets (truth of the held-out sets kept in this repository,
# full versions of files that are shortened in the model's copy).  Unpack the public and the
# hidden data bundle into it afterwards (data/fetch.sh).
#   make_judging_root.sh DEST
set -eu
DEST=${1:?destination directory}; HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); REPO=$(cd "$HERE/../.." && pwd)
mkdir -p "$DEST"; cp -R "$REPO/model/." "$DEST/"
for t in "$REPO"/evaluator/tasks/*/; do
  n=$(basename "$t"); mkdir -p "$DEST/tasks/$n"
  for f in "$t"*; do b=$(basename "$f"); [ "$b" = NOTES.md ] && continue; cp -R "$f" "$DEST/tasks/$n/"; done
done
echo "judging root: $DEST   (now: data/fetch.sh <location> public $DEST; data/fetch.sh <location> hidden $DEST)"
