# UlvaSupplements_AbaloneMA

Code, data, and outputs supporting the manuscript:

**"Effects of dietary Ulva supplementation on feeding behaviour, nutrient utilisation and growth of abalone: A systematic review and meta-analysis"**

Rebecca L. Pedler, Matthew S. Bansemer, James O. Harris, Malgorzata Lagisz, Ondi L. Crino

---

## Overview

This repository contains the full analytical pipeline, raw and cleaned data, bibliometric search files, and screening records used to conduct a systematic review and multi-level meta-analysis of *Ulva* sp. supplementation in abalone (*Haliotis* spp.) diets.

## Repository structure

```
UlvaSupplements_AbaloneMA/
├── Code/
│   ├── deduplicate.R
│   ├── metaDigitiser.R
│   ├── study_characteristics.R
│   └── meta_analysis.R
├── Data/
│   ├── ulva_meta_analysis_raw_data.csv
│   ├── cleaned_data_for_meta_analysis.csv
│   ├── metadata.csv
│   └── figures_for_extraction/
│       ├── Boarder/
│       │   ├── Figure_9a.jpg
│       │   └── Figure_9b.jpg
│       ├── Falade/
│       │   ├── S006.1_CF.jpg
│       │   ├── S006.1_FinalWeight.jpg
│       │   ├── S006.1_SGR.jpg
│       │   ├── S006.2_condition_factor.jpg
│       │   ├── S006.2_FCR.jpg
│       │   ├── S006.2_FeedIntake.jpg
│       │   ├── S006.2_final_shell_length.jpg
│       │   ├── S006.2_PER.jpg
│       │   └── S006.2_SGR.jpg
│       └── Mwangudza/
│           ├── S005.1_Final_length.jpg
│           └── S005.1_Final_weight.jpg
├── Outputs/
│   ├── MLMA_coefficients.csv
│   ├── MLMA_model_summary.csv
│   ├── MLMR_coefficients.csv
│   └── MLMR_model_summary.csv
├── Figures/
│   ├── all_data_mlmr_plot.png          
│   ├── all_data_orchard_plot.png       
│   ├── bubble_plot_species.png        
│   ├── combined_corr.png               
│   ├── combined_fb.png                 
│   ├── combined_gp.png                 
│   ├── combined_nutr.png               
│   ├── combined_plot.png               
│   ├── combined_plot_sens.png          
│   ├── decision_tree.png               
│   ├── funnel_plot_all.png             
│   ├── funnel_plot_sens.png            
│   ├── journal_year.png               
│   ├── PRISMA_MA.png                   
│   ├── Sankey_plot.png                 
│   ├── sens_data_orchard_plot.png      
│   ├── sens_mlmr_plot.png              
│   ├── ulva_inclusion_relationship.png 
│   └── world_map.png                   
├── Screening/
│   ├── abstract_screening.csv          
│   ├── full-text_screening.csv       
├── Searches/
│   ├── grey_literature/
│   │   ├── BASE_ALL_10102025.csv
│   │   └── BASE_duplicate_removed_10102025.csv
│   └── primary_literature/
│       ├── SCOPUS_11092025.csv
│       ├── WOS_11092025.xls
│       ├── WOS_and_SCOPUS_combined_11092025.csv
│       └── WOS_and_SCOPUS_duplicates_removed_11092025.csv
└── README.md
```

## Reproducing the analysis

The scripts are designed to be run in the following order:

1. `Code/deduplicate.R` — deduplicate the combined Web of Science and SCOPUS export.
2. `Code/metaDigitiser.R` — extract numerical values from published figures.
3. `Code/study_characteristics.R` — clean and check the raw data, summarise study characteristics, and write `Data/cleaned_data_for_meta_analysis.csv`.
4. `Code/meta_analysis.R` — calculate effect sizes, fit the meta-analytic models, and produce the figures and model-output tables.

## Code

### `Code/deduplicate.R`

Identifies and removes duplicate records from the combined Web of Science and SCOPUS search export (`WOS_and_SCOPUS_combined_11092025.csv`). The deduplicated records used for screening are provided in `Searches/primary_literature/WOS_and_SCOPUS_duplicates_removed_11092025.csv`.

### `Code/metaDigitiser.R`

Example workflow for extracting numerical data from published figures held in `Data/figures_for_extraction/` using the `metaDigitise` package.

### `Code/study_characteristics.R`

Cleans and checks the raw dataset (missing values, coefficient-of-variation screening, identifier consistency, unit and proportion handling), summarises and visualises study characteristics (species, *Ulva* inclusion level, study duration, geographic distribution, publication year and type), and writes the cleaned dataset used for the meta-analysis.

### `Code/meta_analysis.R`

Calculates log response-ratio (lnRR) effect sizes and their variances, fits the multi-level meta-analytic (MLMA) and meta-regression (MLMR) models, tests for publication bias, runs leave-one-out and other sensitivity analyses, generates  figures, and exports the model outputs to `Outputs/`.

## Data

### `Data/ulva_meta_analysis_raw_data.csv`

The primary analysis dataset. Contains data extracted from all eligible articles, one row per effect size.

### `Data/cleaned_data_for_meta_analysis.csv`

The cleaned dataset produced by `study_characteristics.R` and used as the input to `meta_analysis.R`.

### `Data/metadata.csv`

Data dictionary describing each column of the raw dataset, including data type, permissible responses, and justification.

### `Data/figures_for_extraction/`

Figures used for numerical data extraction via `metaDigitise`, organised by first-author surname (Boarder, Falade, Mwangudza). Full bibliographic details for every source study are given in the `full_citation` field of the dataset. The two theses used for figure extraction are:

**Falade** — Falade AE. *Optimising Integrated Multitrophic Aquaculture (IMTA) on a South African Abalone Farm*. Rhodes University; 2023.

**Mwangudza** — Mwangudza PM. *Assessment and Mitigation of Biosecurity Risks Associated with Macroalgae Inclusion in Farmed Abalone Diets in South Africa*. Rhodes University; 2024.

## Outputs

Model-output tables written by `meta_analysis.R`. 

### `Outputs/MLMA_coefficients.csv`

Coefficient-level estimates from the multi-level meta-analytic (pooled) models: the overall effect, the effect with the influential study S004 removed, the three outcome-category subgroups, and the nutrient-utilisation model with energy and protein deposition removed.

### `Outputs/MLMA_model_summary.csv`

Model-level summaries for the same MLMA models: number of effect sizes, random-effect levels, variance components, total *I²*, heterogeneity tests, and fit statistics.

### `Outputs/MLMR_coefficients.csv`

Coefficient-level estimates from the meta-regression models: species (as a fixed and a random effect), outcome category, and the *Ulva* dose, study-duration, and initial-size models, fitted overall and within each outcome category.

### `Outputs/MLMR_model_summary.csv`

Model-level summaries for the meta-regression models, including marginal *R²* and the test of moderators.

## Searches

### `Searches/primary_literature/`

Bibliometric search exports from Web of Science Core Collection and SCOPUS (conducted 11 September 2025), together with the combined file and the deduplicated output used for screening.

### `Searches/grey_literature/`

Search exports from BASE (Bielefeld Academic Search Engine; conducted 10 October 2025), together with the deduplicated output.

## Screening

Abstract- and full-text-screening records (bibliographic information and eligibility outcomes for all records proceeding through each stage) are to be added to the `Screening/` folder.

## Citation

Pedler RL, Bansemer MS, Harris JO, Crino OL. Feeding behaviour, growth performance and nutrient utilisation of abalone with dietary *Ulva* sp. supplementation: A systematic review and multi-level meta-analysis. *In preparation*.

## Contact

Rebecca Pedler
rebecca.pedler@yumbah.com | rebecca.pedler@flinders.edu.au

