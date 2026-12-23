#!/bin/bash
#SBATCH -J agonal_blood
#SBATCH -N 1
#SBATCH -n 128
#SBATCH -t 2-00:00:00
#SBATCH -o results/%x_%j.out
#SBATCH -e results/%x_%j.err
# Add the partition and account of your cluster if required (#SBATCH -p ..., #SBATCH -A ...).
# Submit from the repository root:  sbatch jobs/05_blood_content.sbatch
#
# 40_revision.R: blood content of the brain samples (haemoglobin score) and the acylcarnitine signal,
# with metabolite-wide models; 200 random signatures for the exploratory AD modules.
# Optional: GTEX_PROTECTED_PHENO=/path/to/GTEx_Subject_Phenotypes.txt.gz (dbGaP) enables the steroid module.
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate agonal-state-brain
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# parallel R workers each use single-threaded BLAS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p results
step() { echo; echo "=================== $1  $(date)"; }
step "40 blood content";  Rscript code/40_revision.R 200
step "done"
