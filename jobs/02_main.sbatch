#!/bin/bash
#SBATCH -J agonal_main
#SBATCH -N 1
#SBATCH -n 128
#SBATCH -t 10-00:00:00
#SBATCH -o results/%x_%j.out
#SBATCH -e results/%x_%j.err
# Add the partition and account of your cluster if required (#SBATCH -p ..., #SBATCH -A ...).
# Submit from the repository root:  sbatch jobs/02_main.sbatch
#
# Main analyses, with 1,000 permutations wherever a permutation null is used:
#   05 metabolome preparation   10 metabolite prediction   13 prediction sensitivity   14 QC (PCA)
#   11 shared axes (PLS)        12 GTEx slow-death signature
#   20 GTEx composition and sex-chromosome checks           21 cellular origin (single-nucleus)
#   30 dose-response, time after death, within-person consistency, further axes
#   31 GTEx body tissues        32 ventilator donors        40 disease analyses
#   41 Human-GEM enzymes        42 decomposition of the shared axis
# Usage: sbatch jobs/02_main.sbatch [first_step]   e.g. 'sbatch jobs/02_main.sbatch 11' resumes at step 11
# Human-GEM model: raw/Human-GEM.xml (or HUMANGEM=/path/Human-GEM.xml sbatch jobs/02_main.sbatch)
set -euo pipefail
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate agonal-state-brain
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# parallel R workers each use single-threaded BLAS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p results
step() { echo; echo "=================== $1  $(date)"; }
NPERM=1000
STEPS=(05 10 13 14 11 12 20 21 30 31 32 40 41 42)
START=${1:-05}
idx=-1; for i in "${!STEPS[@]}"; do [ "${STEPS[$i]}" = "$START" ] && idx=$i; done
[ "$idx" -ge 0 ] || { echo "unknown first step '$START'; steps in order: ${STEPS[*]}"; exit 1; }
mkdir -p results/run1 results/run2a results/run2b results/run3 results/run4
run_step() {
  case "$1" in
    05) step "05 metabolome preparation";              python -u code/05_metabolome_prepare.py ;;
    10) step "10 metabolite prediction ($NPERM permutations)"; Rscript code/10_S1_prediction.R $NPERM ;;
    13) step "13 prediction sensitivity";              Rscript code/13_S1_sensitivity.R ;;
    14) step "14 QC PCA";                              Rscript code/14_qc_pca.R ;;
    11) step "11 shared axes ($NPERM permutations)";  Rscript code/11_S2A_shared_axis.R $NPERM ;;
    12) step "12 GTEx slow-death signature ($NPERM permutations)"; Rscript code/12_S2B_gtex.R $NPERM ;;
    20) step "20 GTEx checks";                         Rscript code/20_gtex_checks.R ;;
    21) step "21 cellular origin";                     Rscript code/21_cellular_origin.R ;;
    30) step "30 robustness";                          Rscript code/30_robustness.R ;;
    31) step "31 body tissues";                        Rscript code/31_gtex_body.R ;;
    32) step "32 ventilator";                          Rscript code/32_ventilator.R ;;
    40) step "40 disease";                             Rscript code/40_disease.R ;;
    41) step "41a Human-GEM";                          python code/41a_humangem_enzymes.py ${HUMANGEM:-}
        step "41 enzymes";                             Rscript code/41_enzymes.R ;;
    42) step "42 axis decomposition";                  Rscript code/42_axis_decomposition.R ;;
  esac
}
for ((i = idx; i < ${#STEPS[@]}; i++)); do run_step "${STEPS[$i]}"; done
step "done"
