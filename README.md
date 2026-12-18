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

## Computational environment and reproducibility

The study characteristics and meta-analysis scripts were executed using R version 4.6.2 (2026-10-29 ucrt) on Windows 11 (64-bit).

To facilitate computational reproducibility, the R version, operating system, attached packages and package dependencies were recorded after script execution using the following function:

```r
sessionInfo()
```

The recorded session information is provided at the end of the corresponding R scripts and reproduced below.

<details>
<summary>Session information: 03_study_characteristics.R</summary>

```text
R version 4.6.2 (2026-10-29 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 11 x64 (build 26200)

Matrix products: default
LAPACK version 3.12.1

locale:
[1] LC_COLLATE=English_Australia.utf8
    LC_CTYPE=English_Australia.utf8
    LC_MONETARY=English_Australia.utf8
    LC_NUMERIC=C
    LC_TIME=English_Australia.utf8

time zone: Australia/Adelaide
tzcode source: internal

attached base packages:
[1] grid      stats     graphics  grDevices utils
[6] datasets  methods   base

other attached packages:
 [1] systemfonts_1.3.2       ragg_1.5.2
 [3] ggsankey_0.0.99999      patchwork_1.3.2
 [5] sf_1.1-4                rnaturalearthdata_1.0.0
 [7] rnaturalearth_1.2.0     lubridate_1.9.5
 [9] forcats_1.0.1           stringr_1.6.0
[11] purrr_1.2.2             readr_2.2.0
[13] tibble_3.3.1            ggplot2_4.0.5
[15] tidyverse_2.0.0         tidyr_1.3.2
[17] dplyr_1.2.1             here_1.0.2

loaded via a namespace (and not attached):
 [1] gtable_0.3.6        xfun_0.57
 [3] devtools_2.5.1      remotes_2.5.0
 [5] tzdb_0.5.0          vctrs_0.7.3
 [7] tools_4.6.2         generics_0.1.4
 [9] parallel_4.6.2      curl_7.1.0
[11] proxy_0.4-29        pkgconfig_2.0.3
[13] KernSmooth_2.23-27  RColorBrewer_1.1-3
[15] S7_0.2.2            lifecycle_1.0.5
[17] compiler_4.6.2      farver_2.1.2
[19] textshaping_1.0.5   litedown_0.9
[21] usethis_3.2.1       class_7.3-24
[23] pillar_1.11.1       crayon_1.5.3
[25] ellipsis_0.3.3      classInt_0.4-11
[27] cachem_1.1.0        sessioninfo_1.2.3
[29] commonmark_2.0.0    tidyselect_1.2.1
[31] stringi_1.8.7       labeling_0.4.3
[33] rprojroot_2.1.1     fastmap_1.2.0
[35] cli_3.6.6           magrittr_2.0.5
[37] utf8_1.2.6          pkgbuild_1.4.8
[39] e1071_1.7-17        withr_3.0.2
[41] scales_1.4.0        bit64_4.8.0
[43] timechange_0.4.0    ggtext_0.2.0
[45] bit_4.6.0           otel_0.2.0
[47] hms_1.1.4           memoise_2.0.1
[49] markdown_2.0        rlang_1.2.0
[51] gridtext_0.1.6      Rcpp_1.1.1-1.1
[53] glue_1.8.1          DBI_1.3.0
[55] xml2_1.5.2          pkgload_1.5.2
[57] vroom_1.7.1         R6_2.6.1
[59] fs_2.1.0            units_1.0-1
```

</details>

<details>
<summary>Session information: 04_meta_analysis.R</summary>

```text
R version 4.6.2 (2026-10-29 ucrt)
Platform: x86_64-w64-mingw32/x64
Running under: Windows 11 x64 (build 26200)

Matrix products: default
LAPACK version 3.12.1

locale:
[1] LC_COLLATE=English_Australia.utf8
    LC_CTYPE=English_Australia.utf8
    LC_MONETARY=English_Australia.utf8
    LC_NUMERIC=C
    LC_TIME=English_Australia.utf8

time zone: Australia/Adelaide
tzcode source: internal

attached base packages:
[1] grid      stats     graphics  grDevices utils
[6] datasets  methods   base

other attached packages:
 [1] orchaRd_2.2.0           ggtext_0.2.0
 [3] devtools_2.5.1          usethis_3.2.1
 [5] car_3.1-5               carData_3.0-6
 [7] ggcorrplot_0.3.0        metafor_5.0-1
 [9] numDeriv_2016.8-1.1     metadat_1.4-0
[11] Matrix_1.7-6            systemfonts_1.3.2
[13] ragg_1.5.2              ggsankey_0.0.99999
[15] patchwork_1.3.2         sf_1.1-4
[17] rnaturalearthdata_1.0.0 rnaturalearth_1.2.0
[19] lubridate_1.9.5         forcats_1.0.1
[21] stringr_1.6.0           purrr_1.2.2
[23] readr_2.2.0             tibble_3.3.1
[25] ggplot2_4.0.5           tidyverse_2.0.0
[27] tidyr_1.3.2             dplyr_1.2.1
[29] here_1.0.2

loaded via a namespace (and not attached):
 [1] DBI_1.3.0           remotes_2.5.0
 [3] sandwich_3.1-1      rlang_1.2.0
 [5] magrittr_2.0.5      multcomp_1.4-30
 [7] otel_0.2.0          e1071_1.7-17
 [9] compiler_4.6.2      mgcv_1.9-4
[11] reshape2_1.4.5      vctrs_0.7.3
[13] pkgconfig_2.0.3     crayon_1.5.3
[15] fastmap_1.2.0       ellipsis_0.3.3
[17] labeling_0.4.3      utf8_1.2.6
[19] markdown_2.0        sessioninfo_1.2.3
[21] tzdb_0.5.0          ggbeeswarm_0.7.3
[23] bit_4.6.0           xfun_0.57
[25] cachem_1.1.0        litedown_0.9
[27] parallel_4.6.2      R6_2.6.1
[29] stringi_1.8.7       RColorBrewer_1.1-3
[31] pkgload_1.5.2       estimability_1.5.1
[33] Rcpp_1.1.1-1.1      zoo_1.8-15
[35] splines_4.6.2       timechange_0.4.0
[37] tidyselect_1.2.1    abind_1.4-8
[39] codetools_0.2-20    curl_7.1.0
[41] pkgbuild_1.4.8      plyr_1.8.9
[43] lattice_0.23-1      withr_3.0.2
[45] S7_0.2.2            coda_0.19-4.1
[47] survival_3.8-12     units_1.0-1
[49] proxy_0.4-29        xml2_1.5.2
[51] pillar_1.11.1       KernSmooth_2.23-27
[53] generics_0.1.4      vroom_1.7.1
[55] rprojroot_2.1.1     mathjaxr_2.0-0
[57] hms_1.1.4           commonmark_2.0.0
[59] scales_1.4.0        xtable_1.8-8
[61] class_7.3-24        glue_1.8.1
[63] emmeans_2.0.4       tools_4.6.2
[65] fs_2.1.0            mvtnorm_1.3-7
[67] nlme_3.1-170        beeswarm_0.4.0
[69] vipor_0.4.7         latex2exp_0.9.8
[71] Formula_1.2-5       cli_3.6.6
[73] textshaping_1.0.5   gtable_0.3.6
[75] digest_0.6.39       classInt_0.4-11
[77] TH.data_1.1-5       farver_2.1.2
[79] memoise_2.0.1       lifecycle_1.0.5
[81] gridtext_0.1.6      bit64_4.8.0
[83] MASS_7.3-65
```

</details>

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

Pedler RL, Bansemer MS, Harris JO, Lagisz, M, Crino OL. Effect of dietary *Ulva* supplementation on feeding behaviour, nutrient utilisation, and growth of abalone: A systematic review and multi-level meta-analysis. *In preparation*.

## Contact

Rebecca Pedler
rebecca.pedler@yumbah.com | rebecca.pedler@flinders.edu.au

