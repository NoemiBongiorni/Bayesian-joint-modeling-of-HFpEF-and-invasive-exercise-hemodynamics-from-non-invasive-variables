# Bayesian joint modeling of HFpEF and invasive exercise hemodynamics from non invasive variables

Code for the MSc thesis (Politecnico di Milano): a Bayesian joint model in Stan that predicts HFpEF status and invasive exercise hemodynamics (PAWP, RAP, CO, PVR) from non-invasive clinical variables, with shrinkage priors and uncertainty quantification. R preprocessing, Stan models and diagnostics. **No patient data included.**

**Author:** Noemi Bongiorni  
**Supervisor:** Prof. Alessandra Guglielmi  
**Co-advisors:** Dr. Claudia Baratto, Dr. Sergio Caravita  
**Data source:** Istituto Auxologico Italiano, San Luca Hospital (Milan)

---

## Overview

Heart failure with preserved ejection fraction (HFpEF) is diagnosed with right heart catheterization (RHC), an invasive exam available only in a few centers. This project asks whether non-invasive clinical information can help estimate the invasive exercise hemodynamics and predict the diagnosis.

The proposed Bayesian model has two stages:

1. **Regression stage:** the four invasive exercise variables `Z` (ex_mPAWP, ex_mRAP, ex_CO, ex_PVR) are modeled as a multivariate Gaussian regression on eight non-invasive covariates `x`.
2. **Classification stage:** HFpEF status `Y` is modeled with a logistic regression on `Z` and `x`.

For a new patient with only non-invasive variables, the invasive variables are integrated out, so the model returns both a probability of HFpEF and a predictive distribution of the four invasive variables.

The repository also contains the frequentist analyses (logistic regression and LASSO) used as preliminary work and as a benchmark as well as preliminary considerations on another dataset.

---

## Repository structure

| Folder / file | Content |
|---|---|
| `EDA & Frequentist 132/` | Preprocessing, exploratory analysis and frequentist models on the 132-patient dataset (complete clinical dataset). Produces the train/test sets used by the Bayesian models. |
| `EDA & Frequentist 80/` | Earlier preliminary analysis on a smaller dataset (80 patients), described in an appendix of the thesis. |
| `Bayesian 132/` | Transformations of the invasive variables, Stan models, fitting and analysis scripts for all Bayesian models. |
| `Images/` | Figures. |
| `Executive Summary.pdf` | Executive summary of the thesis. |

---

## Data

**No patient data is included in this repository.** The scripts expect the following input files, which must be placed in the working directory of each folder:

- `EDA & Frequentist 132/`: `Complete_dataset.xlsx` (132 patients, 276 variables).
- `EDA & Frequentist 80/`: `dataset_patients_binar.txt`, `dataset_patients_cont.txt`, `datasetextra.txt`.
- `Bayesian 132/`: `data_aba.csv`, `invasive_train_imputed.csv`, `invasive_test_imputed.csv`, `noninvasive_train_imputed.csv`, `noninvasive_test_imputed.csv`. These are produced by the scripts of `EDA & Frequentist 132/` and have to be copied into `Bayesian 132/`.

Scripts use relative paths: set the working directory to the folder of the script before running it. File names are case-sensitive on Linux.

---

## Requirements

- **R** (>= 4.2 recommended)
- **CmdStan** and the R package **cmdstanr** (Stan models are compiled automatically the first time they are used, which requires a working C++ toolchain)
- R packages:
  - Data handling and plotting: `readxl`, `dplyr`, `tidyr`, `tidyverse`, `ggplot2`, `GGally`, `patchwork`, `stringr`
  - Imputation and frequentist models: `mice`, `glmnet`, `caret`
  - Evaluation: `pROC`, `PRROC`
  - Bayesian analysis: `cmdstanr`, `posterior`, `loo`, `bayesplot`, `salso`
  - Distributional checks: `MVN`, `car`

Install the CRAN packages with:

```r
install.packages(c("readxl", "dplyr", "tidyr", "tidyverse", "ggplot2", "GGally",
                   "patchwork", "stringr", "mice", "glmnet", "caret", "pROC",
                   "PRROC", "posterior", "loo", "bayesplot", "salso", "MVN", "car"))
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

---

## How to run

Each folder contains scripts that must be run in the order given below.

### `EDA & Frequentist 132/`

| Step | Script | Description |
|---|---|---|
| 1 | `EDA_complete.R` | Preprocessing of the complete dataset. |
| 2 | `EDA_invasive.R` | EDA of the invasive dataset and final cleaning. |
| 3 | `EDA_noninvasive.R` | EDA of the non-invasive dataset and final cleaning. |
| 4 | `Freq_models_invasive.R` | Frequentist regression models on the invasive variables, with evaluation on the test set. |
| 5 | `Freq_models_noninvasive.R` | Frequentist regression models on the non-invasive variables, with evaluation on the test set. |

| File | Produced by | Content | Dimension |
|---|---|---|---|
| `Complete_dataset.xlsx` | Input | Original clinical dataset | 132 x 276 |
| `data_aba.csv` | Step 1 | `ID`, `HFPEF` and ABA score, kept apart for the final comparison | 132 x 3 |
| `data_invasive.csv` | Step 1 | Invasive dataset before `EDA_invasive.R` | 132 x 10 |
| `data_noninvasive.csv` | Step 1 | Non-invasive dataset before `EDA_noninvasive.R` | 132 x 10 |
| `data_invasive_clean.csv` | Step 2 | Cleaned invasive dataset (patient ID 68 removed) | 131 x 6 |
| `data_noninvasive_clean.csv` | Step 3 | Cleaned non-invasive dataset (patient ID 68 removed) | 131 x 10 |
| `invasive_train_imputed.csv`, `invasive_test_imputed.csv` | Step 4 | Training and test sets of the invasive data | 105 x 6, 26 x 6 |
| `noninvasive_train_imputed.csv`, `noninvasive_test_imputed.csv` | Step 5 | Training and test sets of the non-invasive data after imputation | 105 x 10, 26 x 10 |

### `EDA & Frequentist 80/`

| Step | Script | Description |
|---|---|---|
| 1 | `EDA_complete.R` | EDA and preprocessing of the complete dataset. |
| 2 | `Freq_models_noninvasive.R` | Frequentist regression models on the non-invasive variables, with evaluation on the test set. |

| File | Produced by | Content | Dimension |
|---|---|---|---|
| `dataset_patients_binar.txt` | Input | Binary invasive variables and HFpEF target | 88 x 27 |
| `dataset_patients_cont.txt` | Input | Continuous invasive variables | 80 x 38 |
| `datasetextra.txt` | Input | Non-invasive variables | 80 x 29 |
| `data_invasive.csv` | Step 1 | Invasive dataset after `EDA_complete.R` | 79 x 45 |
| `data_noninvasive.csv` | Step 1 | Non-invasive dataset after `EDA_complete.R` | 79 x 35 |

### `Bayesian 132/`

| Step | Script | Description |
|---|---|---|
| 1 | `Assumptions.R` | Transformations of the invasive variables and normality diagnostics. |
| 2 | `Model_mixed.R` | Bayesian joint models fitted on the mixed-transformed invasive variables (Models 1 to 4). |
| 3 | `Results_mixed.R` | Analysis of the models of Step 2, with evaluation on the test set. |
| 4 | `Divergences_diagnostics.R` | MCMC diagnostics and traceplots of the models of Step 2. |
| 5 | `Posterior.R` | Posterior distribution of the individual HFpEF probabilities for the reference model (Model 1). |
| 6 | `Model_mixed_interactions.R` | Bayesian joint models with pairwise interactions. |
| 7 | `Results_mixed_interactions.R` | Analysis of the models of Step 6. |
| 8 | `Model_mixed_RE_gauss.R` | Bayesian joint models with Gaussian random intercepts on all subsets of components. |
| 9 | `Results_mixed_RE_gauss.R` | Analysis and comparison of the models of Step 8. |
| 10 | `Model_mixed_RE_DP.R` | Bayesian joint models with Dirichlet-process random effects. |
| 11 | `Results_mixed_RE_DP.R` | Analysis of the models of Step 10, with posterior clustering. |

| File | Produced by | Content | Dimension |
|---|---|---|---|
| `data_aba.csv` | Input | `ID`, `HFPEF` and ABA score | 132 x 3 |
| `invasive_train_imputed.csv`, `invasive_test_imputed.csv` | Input | Training and test sets of the invasive data | 105 x 6, 26 x 6 |
| `noninvasive_train_imputed.csv`, `noninvasive_test_imputed.csv` | Input | Training and test sets of the non-invasive data | 105 x 10, 26 x 10 |
| `dataset_invasive_mixed_train.csv`, `dataset_invasive_mixed_test.csv` | Step 1 | Invasive training and test sets, mixed transformation (square root for ex_mPAWP and ex_mRAP, logarithm for ex_CO and ex_PVR) | 105 x 6, 26 x 6 |

---

## Models

Numbering follows the thesis.

### Bayesian joint models

| Model | Stan files | Used by | Description |
|---|---|---|---|
| Model 1 | `joint_model_noshrink.stan`, `pred_model_noshrink.stan` | Step 2 | Gaussian prior on `B` (no shrinkage), regularized horseshoe on the classification slopes, inverse-Wishart on `Sigma`. |
| Model 2 | `joint_model.stan`, `pred_model.stan` | Steps 2, 6 | Horseshoe on both `B` and the classification slopes, inverse-Wishart on `Sigma`. |
| Model 3 | `joint_model_reghs.stan`, `pred_model_reghs.stan` | Steps 2, 6 | Regularized horseshoe on both `B` and the classification slopes, inverse-Wishart on `Sigma`. |
| Model 4 | `joint_model_lkj.stan`, `pred_model_lkj.stan` | Steps 2, 6 | Horseshoe on `B` and the classification slopes, LKJ prior on the correlation of `Sigma`. |

Models 5 to 7 are Models 2, 3 and 4 with all pairwise interactions among the non-invasive covariates (Step 6, same Stan files as Models 2 to 4).

### Random-effects extensions

| Stan files | Used by | Description |
|---|---|---|
| `joint_model_noshrink_random_gauss.stan`, `pred_model_noshrink_random_gauss.stan` | Step 8 | Model 1 with Gaussian random intercepts; all 31 non-empty subsets of the five components (four invasive variables and the logit of `Y`) are fitted. |
| `joint_model_DP_LIO_RE_12345.stan`, `pred_model_DP_LIO_RE_12345.stan` | Step 10 | Model 8: Dirichlet-process random intercepts on all five components. |
| `joint_model_DP_LIO_RE_1234.stan`, `pred_model_DP_LIO_RE_1234.stan` | Step 10 | Model 9: Dirichlet-process random intercepts on the four invasive variables. |
| `joint_model_DP_LIO_RE_15.stan`, `pred_model_DP_LIO_RE_15.stan` | Step 10 | Model 10: Dirichlet-process random intercepts on ex_mPAWP and on the logit of `Y`. |

### Frequentist models

| Model | Script | Description |
|---|---|---|
| Model 11 | `Freq_models_invasive.R` | Full logistic regression on the four invasive variables. |
| Model 12 | `Freq_models_invasive.R` | LASSO logistic regression on the four invasive variables. |
| Model 13 | `Freq_models_noninvasive.R` | Full logistic regression on the eight non-invasive covariates. |
| Model 14 | `Freq_models_noninvasive.R` | LASSO logistic regression on the non-invasive covariates (main effects). |
| Model 15 | `Freq_models_noninvasive.R` | LASSO logistic regression with all pairwise interactions. |

Each `joint_model_*.stan` file is the fitting model; the matching `pred_model_*.stan` file generates predictions for new patients from the non-invasive covariates only. The parameters of a prediction model must be identical to those of the corresponding fitted model.

---

## Main results

Test set of 26 patients (13 with and 13 without HFpEF), non-invasive variables only at prediction time.

| Model | Test AUC | Notes |
|---|---|---|
| Model 1 | 0.728 | Selected for detailed analysis |
| Model 2 | 0.740 | Selected for detailed analysis |
| Frequentist, non-invasive (Models 13 to 15) | 0.69 to 0.71 | Benchmark |
| Frequentist, invasive (Models 11, 12) | 0.89 to 0.91 | Invasive variables available |
| Model 1, observed `Z` | 0.959 | Uncertainty analysis, not a deployable setting |

- Exercise wedge pressure (positive effect) and exercise pulmonary vascular resistance (negative effect, conditional on wedge pressure) are the main drivers of classification, consistently across priors.
- The reconstruction of the invasive variables improves on the training-mean baseline for all four variables; the gain is largest for cardiac output.
- Pairwise interactions and Gaussian random intercepts do not improve the model. The Dirichlet-process extension is exploratory, with unresolved convergence issues.

With only 26 test patients, differences between models correspond to one or two patients and should not be over-interpreted. See the thesis for the full analysis.

---

## Reproducibility notes

- MCMC settings: four chains, 1000 warm-up and 1000 sampling iterations, `adapt_delta = 0.99`.
- Seeds are set in the scripts (`set.seed` and Stan `seed`); results can still change slightly with different CmdStan versions.
- All standardizations and imputation models use training-set information only.
- Compiled Stan executables are not versioned: they are generated on the first run.

---

## Disclaimer

This is research code for a thesis. The model is a complementary tool for clinical assessment and is not a substitute for right heart catheterization or for clinical judgment.
