# Multimodal Integration of Female Vocal and Facial Signals in First Impression Formation

This repository contains the R script and the prepared input data for reproducing the audiovisual analyses in Anabell Hacker's manuscript. It covers the linear mixed-effects models for the seven judgement dimensions, the quadratic model for conscientiousness, the ordinal sensitivity analyses, and the audiovisual interrater reliability estimates.

## Files

| File | Purpose |
| --- | --- |
| `02_Reproduce_Frontiers_Results.R` | Runs the analyses and writes the result tables and figures. |
| `Frontiers_model_data.csv` | Contains the audiovisual ratings and the standardised face-only and voice-only predictor scores used in the models. |

Keep both files in the same folder. No additional files are needed.

## Run the analyses

The reference run used **R 4.6.0**. Install the required packages once if needed:

```r
install.packages(c("lme4", "lmerTest", "ordinal", "irrNA", "ggplot2"))
```

**In RStudio**

1. Open `02_Reproduce_Frontiers_Results.R` in a fresh R session.
2. Select **Session → Set Working Directory → To Source File Location**.
3. Click **Source** in the script editor to run the entire file. The ordinal models may take several minutes.

**From a terminal**, in the folder containing the two files:

```sh
Rscript --vanilla 02_Reproduce_Frontiers_Results.R
```

## Find the results

The script creates a `reproduction_results/` folder next to the input files. Key outputs include:

| Output | Contents |
| --- | --- |
| `linear_contrasts.csv` | Face and voice coefficients, face-minus-voice contrasts, 95% confidence intervals and Holm-adjusted p-values. |
| `conscientiousness_likelihood_ratio_tests.csv` and `conscientiousness_lmm_intervals.csv` | Quadratic model comparisons and interval contrasts for conscientiousness. |
| `ordinal_sensitivity_comparison.csv` and `conscientiousness_ordinal_intervals.csv` | Ordinal sensitivity results, including the quadratic interval contrasts. |
| `audiovisual_interrater_reliability.csv` | Audiovisual ICCs. Use `icc_from_export` for the newly computed values; the dissertation values are included separately for comparison. |
| `conscientiousness_curves.pdf`, `conscientiousness_curves.png` and `residual_diagnostics.pdf` | The conscientiousness prediction curves and model diagnostic plots. |
| `numerical_checks.csv` and `session_info.txt` | Comparisons against reference model results and the R and package versions used for the run. |

As a quick check, the linear face-minus-voice contrast for attractiveness should be approximately **0.4464**. To reproduce the audiovisual ICCs computed with `oneG = FALSE`, verify that this option is set in the script's `irrNA::iccNA()` call. The conscientiousness ICC should then be approximately **0.8668**. The checks in `numerical_checks.csv` cover the model results, not the ICC setting.

## Data structure and scope

The CSV contains 2,826 ratings per dimension from 118 raters across 25 face–voice pairings. Each row represents one observed rating for a rater, pairing and judgement dimension. The `rater_id`, `pair_id`, `face_id` and `voice_id` columns use reassigned identifiers.

The `rating` column contains the final audiovisual score; each Big Five score averages two items. The `face_z` and `voice_z` columns contain the already standardised unimodal predictors. Do not standardise them again or reverse the neuroticism scores. Missing audiovisual ratings are not imputed.

The CSV does not include raw unimodal ratings, individual questionnaire-item responses, photographs or recordings. It therefore cannot be used to recompute the unimodal ICCs, reconstruct the original item scoring or derive the adjusted unimodal stimulus means.

## Licence

- **Analysis code:** The R reproduction script is licensed under the MIT Licence (see [LICENSE](LICENSE)).
- **Research data:** The dataset `Frontiers_model_data.csv` is licensed under the [Creative Commons Attribution-NonCommercial 4.0 International Licence (CC BY-NC 4.0)](https://creativecommons.org/licenses/by-nc/4.0/) (see [LICENSE-DATA.md](LICENSE-DATA.md)).

Please cite the associated research article when using the code or data in academic work.
