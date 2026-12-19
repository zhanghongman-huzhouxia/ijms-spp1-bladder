# ijms-spp1-bladder

Analysis code for: SPP1 Is Localized to the Epithelial-Stromal Junction, Forming a Spatially Segregated Ligand-Receptor Arrangement with CD44 in the Bladder Cancer Microenvironment (bladder cancer; submitted to IJMS).

## Overview

Pipelines for single-cell, spatial transcriptomic, and bulk RNA-seq analyses of bladder cancer, focusing on the spatial organization of the SPP1-CD44 ligand-receptor pair.

## Data sources

All data are publicly available and de-identified:

- GEO: GSE135337 (single-cell RNA-seq), GSE285715 (spatial transcriptomics)
- TCGA-BLCA: bulk RNA-seq and clinical data (https://portal.gdc.cancer.gov/)

No new human participants were recruited; no additional ethics approval or informed consent was required.

## Repository structure

- analysis/ : analysis scripts (R)
- data/ : data descriptors / download pointers (raw data not stored)
- env/ : session info
- README.md

## Scripts

- 01_single_cell_clustering_annotation.R : scRNA-seq processing, clustering, annotation
- 02_spatial_transcriptomics.R : spatial transcriptomics processing and visualization
- 03_immune_infiltration_SPP1.R : immune infiltration and SPP1-related analysis
- 04_TCGA_BLCA_SPP1_survival.R : TCGA-BLCA bulk validation and survival
- 05_spatial_boundary_distance.R : distance-to-boundary quantification
- 06_SPP1_spatial_association.R : SPP1 spatial association analysis

Run in numeric order (01 to 06).

## Environment

See env/session_info.txt for the exact R session and package versions.

## Data availability

Raw data: GEO and TCGA-BLCA (see above). Processed data and code: available from the corresponding author upon reasonable request.

## Citation

If you use this code, please cite the associated manuscript.

## Contact

[Corresponding author] - [email]