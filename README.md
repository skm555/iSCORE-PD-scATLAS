# iSCORE-PD-scATLAS
Analysis code for the iSCORE-PD single-cell atlas of familial Parkinson's disease variants in human stem cell-derived dopamine neurons.

# iSCORE-PD single-cell atlas

**An isogenic single-cell atlas of pathogenic familial Parkinson's disease variants reveals convergent changes in dopamine neurons**
**Khaja Mohieddin Syed**, Jesse Dunnack, Sarah Paatz, Krishna Ajjarapu, Atehsa Sahagun, Donald C. Rio, Frank Soldner, Helen S. Bateup and Dirk Hockemeyer.

Preprint: [bioRxiv (2026)](https://doi.org/10.64898/2026.05.04.722458)

## Workflow overview
This repository contains the analysis code accompanying the manuscript above. The study examines transcriptional changes associated with 14 familial Parkinson's disease variants using single-cell RNA sequencing of human embryonic stem cell-derived midbrain cultures from the iSCORE-PD collection.

The `scripts/` directory contains R and shell scripts used for data processing, statistical analyses and figure generation. Scripts are numbered according to the analysis workflow.

| Scripts | Analysis |
|---|---|
| 00–02 | Data preprocessing, integration and cell-type annotation |
| 03–08 | Dataset characterization and quality control |
| 09A–10 | Augur cell-type prioritization |
| 11–15 | Transcription factor activity and variance analysis |
| 16–19 | Single-gene AUC and directional consistency |
| 20–23 | Gene module activity |
| 24–28 | Pseudobulk differential expression and pathway enrichment |
| 29–32 | PD GWAS gene enrichment and cross-genotype convergence |
| 33–38 | Comparison with sporadic PD (Kamath et al., 2022) |
| 39–41 | Neuropsychiatric risk-gene enrichment |
| 42 | MJFF Targets to Therapies analysis |
| 43 | Iron and lipid-redox pathway genes and transcription factor regulons |
| 44 | XIST and chromosome X expression |
| 45–47 | Subclone and cross-batch reproducibility |

Input and output paths are specified within individual scripts and may need to be adapted to the local environment.

## Data availability
Sequencing data and processed single-cell datasets have been deposited in the Gene Expression Omnibus (GEO) under accession [GSE329807](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329807).

This repository contains analysis code only. Input datasets and intermediate analysis files are not included.

External datasets and resources used in the analyses include:
- Kamath et al. (2022), human substantia nigra snRNA-seq ([GSE178265](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178265); Single Cell Portal: SCP1768)
- Open Targets Platform, PD GWAS-associated genes
- SFARI Gene, 2025 Q4 release
- DisGeNET, schizophrenia and bipolar disorder gene sets (GDA score ≥ 0.6)
- MJFF Targets to Therapies, top 59 targets (April 29, 2026)
- DoRothEA regulons, confidence levels A–C, obtained through decoupleR and OmniPath
- WikiPathways ferroptosis pathway ([WP4313](https://www.wikipathways.org/pathways/WP4313))

Additional details on these resources are provided in the Methods and supplemental data tables of the manuscript.

## System requirements
### Operating system
macOS 26.6 (Apple silicon, aarch64)

### Dependencies
- R 4.4.1
- Seurat 5.0.1 (data integration and annotation)
- Seurat, DESeq2, edgeR, ashr, Augur, pROC, fgsea, decoupleR, ComplexHeatmap and ggplot2 (downstream analyses)

Additional R package dependencies are specified in the individual scripts.

The shell script for pseudobulk count aggregation requires Bash, gzip and awk.

## Citation
Please cite the accompanying manuscript if you use this code.

## License
This code is distributed under the MIT License. See the LICENSE file for details.

## Contact
For questions regarding the analysis code, please contact Khaja Mohieddin Syed (khajasmo@gmail.com).
