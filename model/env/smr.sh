# Site configuration for the SMR / HEIDI task (13).  Sourced after env/cluster.sh.
# Published tool: SMR 1.3.1, static Linux binary from https://yanglab.westlake.edu.cn/software/smr/
# (download/smr-1.3.1-linux-x86_64.zip; MIT licence; source https://github.com/jianyangqt/smr, kept in
# $EVAL/tools/smr/src for reference).
export SMR_BIN=$EVAL/tools/smr/smr-1.3.1-linux-x86_64/smr
# SMR 1.4.3 (download/smr-1.4.3-linux-x86_64.zip, built September 2026) is run next to it for information:
# reference.sh records its time and output under <outdir>/v143 (not part of the run's totals).
export SMR_BIN_NEW=$EVAL/tools/smr/smr-1.4.3-linux-x86_64/smr
export SMR_DATA=$DATA/smr
# Analyses of a set: $SMR_DATA/<set>/analyses.tsv, one line per analysis:
#   name  BESD prefix  (a column that is not used)  panel prefix  directory of the .ma files  traits (comma separated)
# (paths relative to $SMR_DATA)
smr_analyses() { grep -v '^#' "$SMR_DATA/$1/analyses.tsv"; }
