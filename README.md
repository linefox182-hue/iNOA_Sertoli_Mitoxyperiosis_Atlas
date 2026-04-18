# iNOA Sertoli Mitoxyperiosis Atlas

Reproducible analysis skeleton for the manuscript on cross-space inflammatory signaling, Sertoli-cell terminal exhaustion, and virtual knockout modeling in idiopathic non-obstructive azoospermia (iNOA).

## Overview

This repository contains the final analysis scripts and lightweight result tables used to reproduce the main and supplementary figures of the study. The project integrates:

- adult strict cohort curation from public single-cell data
- macro-atlas annotation and marker validation
- data-driven PPI module discovery
- internal maturity deviation modeling
- targeted macrophage-to-Sertoli communication analysis
- cross-space PPI network assembly
- patient-level pseudobulk validation
- injury trajectory modeling
- external cohort replication
- cross-scale concordance analysis
- CellOracle-based virtual knockout simulation

## Public datasets used

- `GSE149512`: primary human testis single-cell RNA-seq dataset used for the main discovery analyses
- `GSE145467`: external bulk transcriptomic cohort used for directed replication

## Repository layout

- `scripts/main_figures/`
  Final scripts used to generate the core figure panels and intermediate discovery outputs.
- `scripts/validation/`
  Scripts used for pseudobulk validation, injury trajectory, external replication, concordance analyses, and supplementary figure assembly.
- `scripts/virtual_ko/`
  Scripts used for CellOracle input export, virtual knockout simulation, and shift visualization.
- `results_tables/`
  Lightweight CSV outputs supporting figure regeneration and manuscript reporting.
- `04_Results/Restart_Analysis/`
  Mirrored location for lightweight derived tables expected by several scripts.
- `03_ProcessedData/`
  Placeholder directory for large intermediate objects required by some scripts. Large `.rds` / `.h5ad` files are intentionally not stored in GitHub.
- `environment/`
  R session info and conda environment exports.
- `docs/figure_manifest.csv`
  Figure-to-script mapping.

## How to reproduce the figures

The most relevant entry points are:

- `Figure 1`: `scripts/main_figures/Assemble_Figure1_Macro_Atlas.R`
- `Figure 2`: `scripts/main_figures/Assemble_Figure2_Pathology_Modules.R`
- `Figure 3`: `scripts/main_figures/Assemble_Figure3_Maturity_Stress.R`
- `Figure 4`: `scripts/main_figures/Assemble_Figure4_Macrophage_Communication.R`
- `Figure 5`: `scripts/main_figures/Assemble_Figure5_CrossSpace_PPI.py`
- `Supplementary Figure 1`: `scripts/main_figures/Step02_Fig1A_SingleR_Annotation.R`
- `Supplementary Figure 2`: `scripts/validation/Step12_Pseudobulk_Sertoli_Validation.R`
- `Supplementary Figure 3`: `scripts/validation/Step13_Sertoli_Injury_Trajectory.R`
- `Supplementary Figure 4`: `scripts/validation/Step14_External_Mechanism_Replication.R`
- `Supplementary Figure 5`: `scripts/validation/Step16_SC_vs_Pseudobulk_Consistency.R`
- `Supplementary Figure 6`: `scripts/virtual_ko/Step17a_CellOracle_Export_CurrentModel.R`, `scripts/virtual_ko/Step17b_CellOracle_VKO.py`, `scripts/virtual_ko/Step17c_CellOracle_ShiftPlot.py`

See `docs/figure_manifest.csv` for the full mapping.

## Required large inputs

This GitHub repository does **not** include large intermediate single-cell objects. To rerun the full pipeline, place the required processed inputs under `03_ProcessedData/` and `04_Results/Restart_Analysis/` following the file names referenced in the scripts. Typical missing large files include:

- processed Seurat objects (`.rds`)
- CellChat objects
- Monocle3 objects
- dense or sparse intermediate matrices too large for GitHub storage

These should be provided via GEO reprocessing, an external archive such as Zenodo/Figshare, or upon reasonable request from the corresponding author.

## Environments

- R packages used for the final analysis are summarized in `environment/R_sessionInfo.txt`
- Python / CellOracle environments are exported as:
  - `environment/celloracle_py310_environment.yml`
  - `environment/scrna-py_environment.yml`

## Notes on reproducibility

- Scripts were cleaned to remove machine-specific absolute paths and now resolve the repository root dynamically.
- Only the final figure-generating and validation scripts were retained in this repository skeleton.
- Lightweight processed tables are included so figure panels and manuscript statistics can be checked without re-running the entire upstream single-cell preprocessing pipeline.

## Citation

If you use the code or derived resources in this repository, please cite the corresponding manuscript and the original public datasets:

- Guo J, et al. *Nature Communications* (2020). DOI: `10.1038/s41467-020-19414-4`
- External cohort GEO accession: `GSE145467`
