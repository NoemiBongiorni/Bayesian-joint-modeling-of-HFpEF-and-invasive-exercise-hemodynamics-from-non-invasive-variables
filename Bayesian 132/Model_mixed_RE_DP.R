# Purpose: fit joint models for the invasive variables Z (mixed
# transformation) and the HFpEF outcome Y, with random effects modeled by a
# Dirichlet process (truncated stick-breaking with K = 30 clusters), following LIO prior, 
# on three subsets of the five components (1-4 = ex_mPAWP, ex_mRAP, ex_CO,
# ex_PVR; 5 = Y): {1,2,3,4,5}, {1,2,3,4}, {1,5}.
#
# Main steps:
#   1. Import of the imputed non-invasive sets and of the mixed-transformed
#      invasive sets; alignment of patients by ID.
#   2. Standardization of continuous X and of Z (training mean/SD).
#   3. Calibration of the scales of the random effects (s_re) from the
#      residuals of one linear regression per invasive variable (LIO).
#   4. Calibration of the hyperparameters from the dimension d of the
#      random effects, and MCMC fit with cmdstanr for each configuration.
#   5. Export of fits and of data/metadata for each model.
#
# Input:  dataset_invasive_mixed_train.csv, dataset_invasive_mixed_test.csv,
#         noninvasive_train_imputed.csv, noninvasive_test_imputed.csv,
#         joint_model_DP_LIO_RE_*.stan
# Output: saved_results_<model>/ (fit_<model>.RDS, data_and_meta.RDS, csv_fit/)
# =============================================================================
rm(list = ls())

# Import libraries
library(cmdstanr)

# Mixed-transformed invasive variables and imputed non-invasive variables, train and test
inv_train <- read.csv("dataset_invasive_mixed_train.csv")
inv_test  <- read.csv("dataset_invasive_mixed_test.csv")
ni_train  <- read.csv("noninvasive_train_imputed.csv")
ni_test   <- read.csv("noninvasive_test_imputed.csv")

# Keep only patients present in both files and put rows in the same order (by ID), 
# for train and test separately
id_train <- intersect(inv_train$ID, ni_train$ID)
id_test  <- intersect(inv_test$ID,  ni_test$ID)
ni_train  <- ni_train[match(id_train, ni_train$ID), ]
inv_train <- inv_train[match(id_train, inv_train$ID), ]
ni_test   <- ni_test[match(id_test, ni_test$ID), ]
inv_test  <- inv_test[match(id_test, inv_test$ID), ]

covariate_names <- c("SEX", "AGE", "BSA", "proBNP", "AF",
                     "VO2.PICCO..ML.KG.MIN.", "VE.VCO2.slope", "AT..")
Z_names <- c("ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR")
binary_vars     <- c("SEX", "AF")
continuous_vars <- setdiff(covariate_names, binary_vars)
target_var <- "HFPEF"

# Scale continuous X (train statistics applied to test)
X <- as.matrix(ni_train[, covariate_names])
X_cont <- scale(X[, continuous_vars])
X[, continuous_vars] <- X_cont
X_center <- setNames(rep(NA_real_, length(covariate_names)), covariate_names)
X_scale  <- setNames(rep(NA_real_, length(covariate_names)), covariate_names)
X_center[continuous_vars] <- attr(X_cont, "scaled:center")
X_scale[continuous_vars]  <- attr(X_cont, "scaled:scale")

X_test <- as.matrix(ni_test[, covariate_names])
X_test[, continuous_vars] <- scale(X_test[, continuous_vars],
                                   center = X_center[continuous_vars],
                                   scale  = X_scale[continuous_vars])

# Scale Z
Z <- scale(as.matrix(inv_train[, Z_names]))
Z_center <- attr(Z, "scaled:center")
Z_scale  <- attr(Z, "scaled:scale")
Z_test <- scale(as.matrix(inv_test[, Z_names]), center = Z_center, scale = Z_scale)

Y      <- as.integer(ni_train[[target_var]])
Y_test <- as.integer(ni_test[[target_var]])

L0_Sigma <- t(chol(cov(Z)))

# Linear regression of each standardized invasive variable on all covariates X 
# (used only to calibrate the scale of the random effects)
regression_models <- lapply(seq_along(Z_names), function(j) {
  regression_data <- data.frame(response = Z[, j], X)
  lm(response ~ ., data = regression_data)})

names(regression_models) <- Z_names

# Extract regression residuals
residuals_Z <- sapply(regression_models, residuals)
colnames(residuals_Z) <- Z_names

# Compute median and 95th percentile of signed residuals
residual_medians <- apply(
  residuals_Z, 2, median, na.rm = TRUE)

residual_q95 <- apply(
  residuals_Z, 2, quantile,
  probs = 0.95, na.rm = TRUE)

# LIO scaling factors: (95th percentile - median) / 2
s_re_invasive <- (residual_q95 - residual_medians) / 2

# Inspect calibration results
scaling_results <- data.frame(
  Variable = Z_names,
  Median_residual = residual_medians,
  Q95_residual = residual_q95,
  s_re = s_re_invasive
)

print(scaling_results)

stopifnot(all(is.finite(s_re_invasive)))
stopifnot(all(s_re_invasive > 0))

# Three configurations: random effects on all five components (d = 5), 
# on the four invasive variables only (d = 4), on PAWP and Y only (d = 2). 
# re_idx = components with random effect, d = their number, s_re = their scales 
# (1-4 from calibration, 1 for Y)
models_config <- list(
  joint_model_DP_LIO_RE_12345 = list(
    stan_file = "joint_model_DP_LIO_RE_12345.stan",
    d = 5,
    re_idx = c(1, 2, 3, 4, 5),
    s_re = c(s_re_invasive, 1)
  ),
  joint_model_DP_LIO_RE_1234 = list(
    stan_file = "joint_model_DP_LIO_RE_1234.stan",
    d = 4,
    re_idx = c(1, 2, 3, 4),
    s_re = s_re_invasive
  ),
  joint_model_DP_LIO_RE_15 = list(
    stan_file = "joint_model_DP_LIO_RE_15.stan",
    d = 2,
    re_idx = c(1, 5),
    s_re = c(s_re_invasive[1], 1)
  )
)

# Truncation level of the Dirichlet process (maximum number of clusters)
K_clusters <- 30

# Loop to fit and save all models
for (model_name in names(models_config)) {
  cat("\nRunning model:", model_name, "\n")
  
  cfg <- models_config[[model_name]]
  out_dir <- paste0("saved_results_", model_name)
  dir.create(out_dir, showWarnings = FALSE)
  
  # Hyperparameters calibration based on dimension d (p_re)
  p_re     <- cfg$d
  pi_lio   <- 0.99
  v2       <- (p_re / (qchisq(pi_lio, p_re) * (1 - pi_lio))) * ((nrow(X) - 1) / nrow(X))
  a_lambda <- 3 / 2
  
  hyper <- list(
    d        = cfg$d,
    re_idx   = cfg$re_idx,
    s_re     = cfg$s_re,
    a_lambda = a_lambda,
    b_lambda = v2 * (a_lambda - 1),
    k_T      = p_re + 2,
    k_psi    = p_re,
    S_psi    = diag(1 / p_re, p_re)
  )
  
  stan_data <- list(
    N = nrow(X),
    p = ncol(X),
    X = X,
    Z = Z,
    Y = Y,
    L0_Sigma = L0_Sigma,
    K = K_clusters
  )
  stan_data <- c(stan_data, hyper)
  
  # Fit
  model <- cmdstan_model(cfg$stan_file)
  csv_fit <- file.path(out_dir, "csv_fit")
  dir.create(csv_fit, showWarnings = FALSE)
  
  fit <- model$sample(
    data = stan_data, seed = 1234,
    chains = 4, parallel_chains = 4,
    iter_warmup = 1000, iter_sampling = 1000,
    adapt_delta = 0.99,
    output_dir = csv_fit
  )
  
  # Save results
  fit$save_object(file.path(out_dir, paste0("fit_", model_name, ".RDS")))
  
  saveRDS(
    list(
      model_type = model_name,
      model_name = model_name,
      stan_file = cfg$stan_file,
      hyper = hyper,
      X_train = X, X_test = X_test,
      Z_train = Z, Z_test = Z_test,
      Y_train = Y, Y_test = Y_test,
      X_center = X_center, X_scale = X_scale,
      Z_center = Z_center, Z_scale = Z_scale,
      covariate_names = covariate_names,
      Z_names = Z_names,
      id_train = id_train,
      id_test = id_test,
      stan_data = stan_data
    ),
    file.path(out_dir, "data_and_meta.RDS")
  )
  
  cat("Successfully saved results in directory:", out_dir, "\n")
}
