#!/bin/bash
#SBATCH -J agonal_genesets
#SBATCH -N 1
#SBATCH -n 128
#SBATCH -t 2-00:00:00
#SBATCH -o results/%x_%j.out
#SBATCH -e results/%x_%j.err
# Add the partition and account of your cluster if required (#SBATCH -p ..., #SBATCH -A ...).
# Submit from the repository root:  sbatch jobs/04_standard_genesets.sbatch
#
# 31 body tissues, re-run to save per-tissue t statistics (results unchanged)
# 44 competitive gene-set tests with MSigDB Hallmark and GO biological-process sets
# MSigDB v2024.1 files must be present (compute nodes may have no internet access):
#   mkdir -p data/genes/msigdb && cd data/genes/msigdb
#   wget https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt
#   wget https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/c5.go.bp.v2024.1.Hs.symbols.gmt
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate agonal-state-brain
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# parallel R workers each use single-threaded BLAS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p results
step() { echo; echo "=================== $1  $(date)"; }
for f in data/genes/msigdb/h.all.v2024.1.Hs.symbols.gmt data/genes/msigdb/c5.go.bp.v2024.1.Hs.symbols.gmt; do
  [ -s "$f" ] || { echo "missing $f (see the header of this file)"; exit 1; }; done
mkdir -p results/run6
step "31 body tissues (per-tissue t)";  Rscript code/31_gtex_body.R
step "44 standard gene sets";           Rscript code/44_standard_genesets.R
step "done"
