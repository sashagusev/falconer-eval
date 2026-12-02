# Site configuration for the GREML task (08).  Sourced after env/cluster.sh.
# Published tool: MPH v0.55.1 (https://github.com/jiang18/mph), built from source with
# g++ -O3 + Eigen + MKL; source and the binary as benchmarked are in $EVAL/tools/mph.
export MPH=$EVAL/tools/mph/mph_gcc_mkl
# numpy / scipy / pandas come from the Python module (use_py312).
# staging only: 1000 Genomes EUR, HapMap3 SNPs without the MHC
export GREML_SIM_PANEL=$REF_DATA/LDSC/WGT/1000G.EUR.QC.hm3_noMHC.
# survival sets: COXMM (source in $EVAL/tools/COXMM as benchmarked) runs in the
# greml312 environment (numpy, scipy, pandas, pybobyqa)
export COXMM=$EVAL/tools/COXMM/coxmm.py
export COXMM_PY=$FM/envs/greml312/bin/python
