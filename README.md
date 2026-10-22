# pipeline-transcriptome-AR-UFBA

Code for the analyses of a study on the prediction of response to TNF inhibitors in rheumatoid arthritis from
public pre-treatment transcriptomes. Methods are described in the accompanying article.

## Scripts

Run from the repository root, in order:

| Script | Step |
|---|---|
| `R/00_setup.R` | Configuration and helper functions |
| `R/01_preprocessing.R` | Discovery cohorts: processing, integration and train/test split |
| `R/02_descriptive_analyses.R` | Descriptive analyses (limma, GSEA, WGCNA) |
| `R/03_feature_selection.R` | Feature selection |
| `R/04_ml_arena_reduction.R` | Machine-learning models and panel reduction |
| `R/05_external_preprocessing.R` | External cohorts: processing |
| `R/06_external_validation.R` | External validation |
| `R/07_spearman_correlation.R` | Spearman correlation among panel genes and with response |

## Data

Data are downloaded automatically from public sources (GEO, Human Protein Atlas). 

## Requirements

R 4.4 with Bioconductor 3.20; packages are loaded at the top of each script. `xgboost` 1.7.x is required.

## License

MIT (see `LICENSE`).
