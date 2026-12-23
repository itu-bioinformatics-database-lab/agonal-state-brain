# agonal-state-brain

Analysis code for:

> Kara K, Cakmak A. *Dying leaves a body-wide stress-metabolic signature in the post-mortem human brain.*

The study measures the agonal state, the physiological state of a person during the final phase of life, in post-mortem human brain. Two independent routes are used: an axis of gene–metabolite covariation in transcriptomes and metabolomes measured in the same cortical samples (ROSMAP and MayoRNAseq), and a slow-versus-sudden-death signature learned from GTEx donors with a recorded mode of death. The code also covers the single-nucleus, multi-region and body-wide analyses, and the separation of the agonal state from Alzheimer's disease in ROSMAP, MayoRNAseq and MSBB.

## Repository layout

```
code/      analysis scripts, numbered in the order in which they are run
jobs/      SLURM job files that run the scripts in that order
figures/   plotting script for Figure 6
env/       R session information of the analysis environment
environment.yml   conda environment (Python 3.11, R 4.3.3, Bioconductor)
```

All scripts are run from the repository root. They read raw data from `raw/`, write processed data to `data/` and write aggregate results to `results/`. None of these folders is part of the repository.

## Data

The data are available from their providers under the respective data-use agreements and are not redistributed here.

| Data | Source | Expected location |
|---|---|---|
| ROSMAP, MayoRNAseq and MSBB RNA-seq, RNAseq Harmonization study (syn21241740) | AD Knowledge Portal | `raw/synapse/harmonization/` |
| ROSMAP, MayoRNAseq and MSBB clinical and biospecimen metadata (syn3219045, syn5550404, syn3159438) | AD Knowledge Portal | `raw/synapse/{rosmap,mayo,msbb}_meta/` |
| ROSMAP brain metabolomics, re-curated release (syn25985690) | AD Knowledge Portal | `raw/synapse/rosmap_metab/` |
| Mayo Clinic Brain Bank brain metabolomics (syn26401311) | AD Knowledge Portal | `raw/synapse/batra_bundle/` |
| ROSMAP single-nucleus RNA-seq, DLPFC (syn53366818) | AD Knowledge Portal | `raw/synapse/snrnaseq/` |
| GTEx v8 gene read counts, sample and subject annotations | GTEx Portal | `raw/GTEx/` |
| Human-GEM 2.0 (`Human-GEM.xml`) | github.com/SysBioChalmers/Human-GEM | `raw/Human-GEM.xml` |
| MSigDB v2024.1 Hallmark and GO:BP gene sets | gsea-msigdb.org | `data/genes/msigdb/` |

`code/00_inventory.py` lists every raw file that the pipeline finds and its structure, without looking at any outcome; run it first to check the layout.

## Environment

```bash
conda env create -f environment.yml
conda activate agonal-state-brain
```

The analyses were run on a Linux cluster (128 cores per node) with the versions listed in `environment.yml` and `env/R_sessionInfo.txt`. Random seeds are fixed in every script.

## Running the analyses

```bash
mkdir -p results
sbatch jobs/01_preprocess.sbatch
sbatch jobs/02_main.sbatch
sbatch jobs/03_coupling_and_anchored_score.sbatch
sbatch jobs/04_standard_genesets.sbatch
sbatch jobs/05_blood_content.sbatch
sbatch jobs/06_ad_signatures.sbatch
python figures/figure6_ad_signatures.py
```

Each job waits for the outputs of the previous one, so submit them in this order (or chain them with `--dependency=afterok`). Without SLURM, the same commands can be run directly with `bash jobs/<job>.sbatch`. `jobs/02_main.sbatch` takes a first step as argument to resume an interrupted run, for example `sbatch jobs/02_main.sbatch 11`. With 1,000 permutations the main job takes several days on one node.

Every script writes a `report.txt` with all numbers it reports, together with tab-separated tables, to its folder in `results/`. Only aggregate results are written; no individual-level data leave `data/`.

## Scripts

| Script | Analysis | Paper |
|---|---|---|
| `00_inventory.py` | structure of the raw data | – |
| `01_assemble.py` | counts and sample tables per cohort and tissue; sample QC | Methods |
| `01b_normalize.R` | outcome-blind gene filtering and TMM normalization | Methods |
| `01c_qc_diagnostics.py` | is sample exclusion independent of mode of death and diagnosis? | Methods |
| `02_snrna_pseudobulk.py` | single-nucleus pseudobulk counts and measured cell proportions | Fig. 7 |
| `03a_gene_mapping.py` | gene identifier mapping across data sets | Methods |
| `03b_composition.R`, `03b_deconvolution.R` | comparison of composition methods that led to the marker-gene-profile scores | – |
| `03c_mgp_scores.R` | cell-composition scores (marker gene profiles) | Methods |
| `05_metabolome_prepare.py` | metabolome processing (PQN, filtering, imputation) and cross-cohort matching | Methods |
| `10_S1_prediction.R` | prediction of each metabolite from gene expression; transfer between cohorts | Fig. 2a–d |
| `13_S1_sensitivity.R` | sensitivity of the prediction to outliers | Fig. 2f, Suppl. Table 1 |
| `14_qc_pca.R` | principal component quality control | Suppl. Fig. 4 |
| `11_S2A_shared_axis.R` | shared gene–metabolite axes (PLS) | Fig. 3a,b,e; Suppl. Table 4 |
| `12_S2B_gtex.R` | GTEx slow-death signature | Fig. 3c,f,g |
| `20_gtex_checks.R` | composition scores and sex-chromosome genes in GTEx | Suppl. Fig. 1; Suppl. Section 10 |
| `21_cellular_origin.R` | the programme within cell types and cell proportions | Fig. 7; Suppl. Tables 20, 21 |
| `30_robustness.R` | dose–response, time after death, consistency across regions, further axes | Fig. 3d, 4a; Suppl. Tables 5, 10 |
| `31_gtex_body.R` | the brain signature in 21 GTEx body tissues | Fig. 4b,c; Suppl. Table 9 |
| `32_ventilator.R` | ventilator donors across GTEx tissues | Suppl. Fig. 3; Suppl. Table 22 |
| `40_disease.R` | metabolic state and AD; AD differential expression under alternative adjustments | Suppl. Tables 11, 14; Suppl. Fig. 2 |
| `41a_humangem_enzymes.py`, `41_enzymes.R` | each metabolite's own enzyme genes versus matched random genes | Fig. 2e; Suppl. Table 2 |
| `42_axis_decomposition.R` | decomposition of the shared axis; anchored metabolic score | Fig. 5; Suppl. Tables 12, 13 |
| `43_strengthen.R` | share of the coupling carried by the agonal state; technical factors; anchored score for single-nucleus data | Suppl. Tables 3, 8 |
| `44_standard_genesets.R` | MSigDB Hallmark and GO gene sets | Suppl. Table 6 |
| `40_revision.R` | blood content of the samples and the acylcarnitine signal | Suppl. Table 7; Suppl. Section 11 |
| `41_unmasking.R` | AD signatures across six sets with random-signature controls | Fig. 6a–c; Suppl. Tables 15–18 |
| `42_benchmark.R` | classification and cross-cohort transfer before and after adjustment | Fig. 6d–f; Suppl. Table 19 |
| `lib_r1.R` | shared R functions | – |

Scripts with the same number belong to different stages (for example `40_disease.R` in the main analyses and `40_revision.R` in the later analyses); the job files list the exact order.

## Citation

If you use this code, please cite the article above. Citation details will be added on publication.

## License

MIT License, see `LICENSE`.

## Contact

Ali Cakmak, Istanbul Technical University (ali.cakmak@itu.edu.tr)
