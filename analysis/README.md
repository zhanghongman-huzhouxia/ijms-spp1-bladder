# Analysis scripts

R scripts for the SPP1 spatial niche study in bladder cancer.
Six scripts, numbered in analysis order.

## Scripts

| File | Description |
|---|---|
| 01_single_cell_clustering_annotation.R | Single-cell RNA-seq analysis |
| 02_spatial_transcriptomics.R | Spatial transcriptomics analysis |
| 03_immune_infiltration_SPP1.R | CIBERSORT immune deconvolution (LM22), immune cell correlation heatmap, SPP1-high vs -low immune comparison |
| 04_TCGA_BLCA_SPP1_survival.R | TCGA-BLCA SPP1 stratification, immune/stromal/M2/fibroblast signature scores, correlation and Kaplan-Meier survival analysis |
| 05_spatial_boundary_distance.R | Visium data loading , epithelial score, expression-defined boundary and distance to boundary for each spot |
| 06_SPP1_spatial_association.R | SPP1 near vs distal comparison, per-sample boxplots, SPP1-stromal correlation, spatial expression maps and panel figures |

## Data

- GSE135337 (single-cell RNA-seq, bladder cancer): GEO
- GSE285715 (10x Visium, bladder cancer T1-T3): GEO
- TCGA-BLCA expression and survival: GDC / UCSC Xena
- CIBERSORT source code and LM22 matrix: not redistributed, obtain from the original authors
- Raw data, intermediate R objects and generated figures are not included

## Methods

Methods are described in the manuscript.

## Note

These scripts are provided for reference. They depend on raw data, external
CIBERSORT files and intermediate R objects, and are not guaranteed to run
end-to-end.