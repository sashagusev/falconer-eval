#!/bin/bash
# Fetch the implementation this example wraps, at a fixed commit, and compile its C kernel.
# Run once by evaluate.sh before any timed run; reads no data.
set -e
REPO=https://github.com/sashagusev/falconer
COMMIT=0bb1a44d3b1254e2d317ef0d4af2503a29232c7c
[ -d falconer/.git ] || git clone -q $REPO falconer
git -C falconer checkout -q $COMMIT
source "$EVAL/env/cluster.sh"; use_py312
python3 -c "import sys; sys.path.insert(0, 'falconer/ldsc'); from fastldsc import kernel; kernel.load(); print('kernel built')"
