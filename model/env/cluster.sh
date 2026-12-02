# Common settings of the reference.sh scripts.  Everything is relative to $EVAL, the package
# root (the directory that holds BRIEF.md, bin/, tasks/ and data/).
export EVAL=${EVAL:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
# Where the published programs are installed is a property of the machine: env/site.sh
# (written by whoever installs them; see TOOLS.md) sets WORK_DIR, REF_DATA and PLINK19.
[ -f "$EVAL/env/site.sh" ] && source "$EVAL/env/site.sh"
export WORK_DIR=${WORK_DIR:-$(dirname "$EVAL")}       # interpreters and libraries of the published programs (envs/)
export REF_DATA=${REF_DATA:-$WORK_DIR/ref}             # public reference data used only when staging inputs
export PLINK19=${PLINK19:-plink}
FM=$WORK_DIR
export DATA=$EVAL/data
export TI="python3 $EVAL/bin/timeit.py"
use_py312() { command -v module >/dev/null 2>&1 && module load Python/3.12.12-gfbf-2024a-Bundle >/dev/null 2>&1; true; }
threads() { export OPENBLAS_NUM_THREADS=$1 OMP_NUM_THREADS=$1 MKL_NUM_THREADS=$1; }
# published tools (sources under $EVAL/tools; interpreters are installed per machine)
export LDSC_PY2="$FM/envs/py27/bin/python -s $EVAL/tools/ldsc/ldsc.py"
