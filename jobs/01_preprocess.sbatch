#!/bin/bash
#SBATCH -J agonal_preprocess
#SBATCH -N 1
#SBATCH -n 128
#SBATCH -t 2-00:00:00
#SBATCH -o results/%x_%j.out
#SBATCH -e results/%x_%j.err
# Add the partition and account of your cluster if required (#SBATCH -p ..., #SBATCH -A ...).
# Submit from the repository root:  sbatch jobs/01_preprocess.sbatch
#
# Data assembly and preprocessing: raw data inventory, counts and sample tables with sample QC,
# outcome-blind gene filtering and TMM, exclusion diagnostics, single-nucleus pseudobulk, gene identifier
# mapping and marker-gene-profile composition scores.
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate agonal-state-brain
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# parallel R workers each use single-threaded BLAS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p results
step() { echo; echo "=================== $1  $(date)"; }
step "00 inventory";                      python -u code/00_inventory.py
step "01 assemble";                       python -u code/01_assemble.py
step "01b normalize";                     Rscript code/01b_normalize.R
step "01c exclusion diagnostics";         python -u code/01c_qc_diagnostics.py
step "02 single-nucleus pseudobulk";      python -u code/02_snrna_pseudobulk.py
step "03a gene mapping";                  python -u code/03a_gene_mapping.py
step "03c composition scores (MGP)";      Rscript code/03c_mgp_scores.R
step "done"
