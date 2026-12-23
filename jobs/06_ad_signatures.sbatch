#!/bin/bash
#SBATCH -J agonal_ad
#SBATCH -N 1
#SBATCH -n 128
#SBATCH -t 2-00:00:00
#SBATCH -o results/%x_%j.out
#SBATCH -e results/%x_%j.err
# Add the partition and account of your cluster if required (#SBATCH -p ..., #SBATCH -A ...).
# Submit from the repository root:  sbatch jobs/06_ad_signatures.sbatch
#
# Separating the agonal state from Alzheimer's disease:
#   41_unmasking.R  six cohort-region sets: agreement, meta-analysis, unmasked genes and gene sets, mechanism,
#                   single-nucleus location, MayoRNAseq metabolome; 200 random signatures as controls
#   42_benchmark.R  classification before and after adjustment (LR, RF, SVM, XGB; 5 x 10-fold CV),
#                   cross-cohort transfer, full-data replication of unmasked genes
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate agonal-state-brain
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# parallel R workers each use single-threaded BLAS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p results
step() { echo; echo "=================== $1  $(date)"; }
step "41 AD signatures with random-signature controls";  Rscript code/41_unmasking.R 200
step "42 classification benchmark";                      Rscript code/42_benchmark.R 5 10
step "done"
