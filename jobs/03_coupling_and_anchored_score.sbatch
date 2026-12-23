#!/bin/bash
#SBATCH -J agonal_coupling
#SBATCH -N 1
#SBATCH -n 128
#SBATCH -t 4-00:00:00
#SBATCH -o results/%x_%j.out
#SBATCH -e results/%x_%j.err
# Add the partition and account of your cluster if required (#SBATCH -p ..., #SBATCH -A ...).
# Submit from the repository root:  sbatch jobs/03_coupling_and_anchored_score.sbatch
#
# 43 share of the transcriptome-metabolome coupling carried by the agonal state; technical covariates;
#    anchored metabolic score; signature without composition covariates
# 21 cellular origin, re-run with the anchored metabolic score as a third measure of the metabolic state
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate agonal-state-brain
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# parallel R workers each use single-threaded BLAS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p results
step() { echo; echo "=================== $1  $(date)"; }
mkdir -p results/run5
step "43 coupling share and anchored score";  Rscript code/43_strengthen.R
step "21 cellular origin (anchored score)";   Rscript code/21_cellular_origin.R
mkdir -p results/run5/cellular_origin && cp -r results/run2a/cellular_origin/. results/run5/cellular_origin/
step "done"
