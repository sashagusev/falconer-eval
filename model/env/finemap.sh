# Fine-mapping family (tasks 09_susie, 10_coloc): site configuration.  Source after cluster.sh.
#
# Published tools: R 4.5.1 (site module; an Apptainer image that sees the work and
# reference-data directories but not the host /tmp: set TMPDIR to a directory under the output directory)
# with the R library $FM/finemap/Rlib:
#   susieR 2.0.0 (GitHub stephenslab/susieR 4134b03), coloc 6.0.3 (chr1swallace/coloc 27776b1),
#   data.table; dependencies Rcpp, RcppArmadillo, cpp11armadillo, mixsqp, irlba, matrixStats,
#   Rfast, reshape, plyr, viridis, gridExtra.   Exact versions: $EVAL/tools/finemap/VERSIONS.txt
# To run elsewhere: any R >= 4.3 with those two packages at those commits.
use_R_finemap() {
  module load R/4.5.1 >/dev/null 2>&1
  export R_LIBS=$FM/finemap/Rlib R_LIBS_USER=$FM/finemap/Rlib
}
