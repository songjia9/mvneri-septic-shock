# mVNERi trajectories in septic shock

This repository contains the analysis code for a multicenter retrospective study of vasopressor responsiveness in adults with septic shock. We used the modified vascular norepinephrine responsiveness index (mVNERi) to characterize the first 24 hours after vasopressor initiation. The index combines diastolic arterial pressure, heart rate, and norepinephrine-equivalent dose. We identified six trajectory classes in MIMIC-IV (4,863 patients) and evaluated their transportability in eICU-CRD (609 patients) and HiRID (1,877 ICU admissions). The analyses examine mortality after the 24-hour landmark, incremental prognostic value, and exploratory associations with intravenous fluids and corticosteroids.

## Code by analysis

| Folder | What it does | Manuscript outputs |
| --- | --- | --- |
| 01–02 | Build the three cohorts, reconstruct active infusions, calculate hourly mVNERi, and create two-hour windows. Start with `09_calculate_active_infusion_mvneri.R` and the eICU-specific `10_calculate_eicu_mvneri_carry_forward_120min.R` for the index calculation. | Fig. 1, Tables S1 and S7 |
| 03 | Fit candidate latent class mixed models in MIMIC-IV, transport the frozen six-class model, and recalibrate intercepts locally. See `01_fit_mimic_2_to_7_classes_and_frozen_transfer.R` and `04_fit_layer2_intercept_only.R`. | Figs. 2 and 6, Tables S6 and S15–S17 |
| 04–05 | Generate cohort and class summaries, describe organ-support pathways, and prepare and impute landmark covariates. | Table 1, Fig. 5, Tables S3–S5 and S14 |
| 06 | Fit mortality regressions and check model assumptions. This folder also contains the Fine–Gray, restricted mean survival time, and restricted mean time lost analyses. | Figs. 3–4 and S4, Tables S8–S12 and S18–S23 |
| 07 | Assess incremental prognostic value using cross-validation, compare C2 with C3, and evaluate simpler trajectory benchmarks. | Tables S13 and S31 |
| 08 | Model associations of fluid intake and time-varying intravenous corticosteroid exposure with ICU mortality. See `14_fit_fluid_and_steroid_primary_cox.R` for the primary Cox analyses and `17_fit_piecewise_cox_and_competing_outcome_risk.R` for the complementary time-varying and competing-outcome analyses. | Fig. S9, Table S33 |
| 09–10 | Evaluate cohort selection, hospital clustering, external and clinical subgroups, and the robustness of the primary trajectories and mortality associations. | Fig. S8, Tables S2, S24–S30, and S32 |
| 11–12 | Generate the figures and provide the variable dictionary, frozen model parameters, posterior assignment code, and verification scripts. | Main and supplementary figures, Table S15 |

See the [script inventory](script_inventory.csv) for file-level descriptions and the [figure and table index](v16_figure_table_index.csv) for the exact V16 numbering.

## Data and software

The study used MIMIC-IV v3.1, eICU-CRD v2.0, and HiRID v1.1.1. The repository contains code and aggregate verification outputs. Reproduction requires authorized access to the source databases. The scripts preserve the original analysis stages. Use the script inventory to locate stage dependencies and set input and output paths for your environment. Placeholder paths include `/path/to/VNERi`, `/path/to/physionet-data`, and `/path/to/author-exports`. The verification scripts reference the corresponding manuscript and intermediate outputs. Data extraction uses DuckDB SQL and Python. Statistical analysis and plotting use R.
