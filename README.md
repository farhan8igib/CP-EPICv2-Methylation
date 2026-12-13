# Epigenome-wide DNA methylation profiling of peripheral blood in children with cerebral palsy

This repository contains the R scripts used for the analyses reported in:

Bakir H.A., Farooqui A., Qannan A., Korayem M., Thornton L., El-Haj N., Mohammad F. (2026). Epigenome-wide DNA methylation profiling of peripheral blood in children with cerebral palsy and their unaffected siblings. *European Journal of Medical Research* (under review).

Peripheral-blood DNA methylation was measured on the Illumina Infinium MethylationEPIC v2.0 BeadChip in 58 children with cerebral palsy (CP) and 36 unaffected sibling controls. The scripts cover data import, quality control and normalisation, differential methylation at the CpG and region level, sensitivity analyses for batch and cell-composition adjustment, gene-set enrichment, epigenetic clocks, co-methylation network analysis, and exploratory clinical and genetic subgroup analyses.

## Scripts

| Script | Purpose |
|---|---|
| `scripts/Primary_run1_CP_RnBeads_AF.R` | RnBeads pipeline: IDAT import, quality control, probe filtering, normalisation and surrogate variable analysis |
| `scripts/CP-RnBeads analysis.R` | Main EPIC v2 analysis with RnBeads and limma, including the alternative adjustment strategies and methylGSA enrichment |
| `scripts/DMP_DMR analysis.R` | Differentially methylated positions (limma) and regions (DMRcate), with cell-composition estimation (EpiDISH) |
| `scripts/Covariates vs methylation PC1_PC10.R` | Association of clinical and perinatal factors with methylation principal components 1 to 10 |
| `scripts/MethylGSM.R` | Pathway enrichment (GO, KEGG, Reactome) using the native EPIC v2 annotation |
| `scripts/Epigenetic_Clock.R` | Epigenetic age and age acceleration (Wu, Horvath and Horvath Skin & Blood clocks) |
| `scripts/WGCNA.R` | Weighted gene co-expression network analysis of methylation data |
| `scripts/Clinical_Genetic_Associations.R` | Exploratory associations of candidate CpGs with clinical, perinatal and genetic-diagnostic variables |
| `scripts/Supplementary_Figure_S1.R` | Volcano and Manhattan plots, and PCA diagnostics (Supplementary Figure S1) |

## Requirements

The analyses were run in R with Bioconductor. The main packages are RnBeads, RnBeads.hg38, minfi, ENmix, limma, sva, DMRcate, EpiDISH, FlowSorted.Blood.EPIC, missMethyl, methylGSA, methylclock, WGCNA, IlluminaHumanMethylationEPICv2anno.20a1.hg38 and IlluminaHumanMethylationEPICv2manifest, together with tidyverse and plotting packages (ggplot2, ggrepel, pheatmap, patchwork, viridis). Each script loads the packages it needs at the top of the file.

## Data

The individual-level methylation data and the clinical and phenotypic data are not included in this repository. They were generated from children recruited at Sidra Medicine and are protected under data privacy laws, and the Institutional Review Board of Hamad Bin Khalifa University (HBKU) has not approved their deposition in public databases. Access can be requested through a project request to the HBKU Institutional Review Board (https://research.hbku.edu.qa/research/compliance/irb), subject to approval.

File paths in the scripts have been replaced with the placeholder `PATH_TO_PROJECT_DIRECTORY`. Set this to the local project folder before running the scripts.

## Contact

Farhan Mohammad (corresponding author): farhan8igib@gmail.com

## License

The code is released under the MIT License (see `LICENSE`).
