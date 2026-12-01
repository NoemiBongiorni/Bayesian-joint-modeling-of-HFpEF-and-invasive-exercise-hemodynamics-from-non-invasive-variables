# Purpose: fit five variants of a Bayesian joint model in which the invasive
# variables Z (mixed-transformed) are modeled conditionally on the
# non-invasive covariates X, and the HFpEF outcome Y is modeled through X
# and Z. Predictions on the test set use only the non-invasive variables.
#
# Main steps:
#   1. Import of the imputed non-invasive sets and of the mixed-transformed
#      invasive sets; alignment of patients by ID.
#   2. Standardization of continuous X and of Z (training mean/SD, applied
#      identically to the test set).
#   3. Fit of four Stan models (MCMC with cmdstanr) and diagnostics
#      (R-hat, ESS, WAIC on the conditional log-likelihood of Y).
#   4. Test evaluation: posterior predictive probabilities, ROC-AUC with CI,
#      Youden threshold from the training set, accuracy and confusion
#      matrices at 0.5 and at the Youden threshold.
#   5. Export of fits, predictions, results and data/metadata.
#
# Input:  dataset_invasive_mixed_train.csv, dataset_invasive_mixed_test.csv,
#         noninvasive_train_imputed.csv, noninvasive_test_imputed.csv,
#         Stan files (joint_model*.stan, pred_model*.stan)
# Output: saved_results_mixed/ (fit_*.RDS, predictions_*.RDS,
#         results_light.RDS, data_and_meta.RDS, csv_pred_*/)
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)
library(loo)
library(pROC)

# Set seed for reproducibility
set.seed(42)

# Import mixed transformed datasets
dataset_inv_mixed_train <- read.csv("dataset_invasive_mixed_train.csv")
dataset_inv_mixed_test  <- read.csv("dataset_invasive_mixed_test.csv")
dataset_not_inv_train   <- read.csv("noninvasive_train_imputed.csv")
dataset_not_inv_test    <- read.csv("noninvasive_test_imputed.csv")

# Keep only patients present in both files and put rows in the same order (by ID), 
# for train and test separately
train_ids <- intersect(dataset_inv_mixed_train$ID, dataset_not_inv_train$ID)
test_ids  <- intersect(dataset_inv_mixed_test$ID, dataset_not_inv_test$ID)

dataset_not_inv_train   <- dataset_not_inv_train[match(train_ids, dataset_not_inv_train$ID), ]
dataset_inv_mixed_train <- dataset_inv_mixed_train[match(train_ids, dataset_inv_mixed_train$ID), ]
dataset_not_inv_test    <- dataset_not_inv_test[match(test_ids, dataset_not_inv_test$ID), ]
dataset_inv_mixed_test  <- dataset_inv_mixed_test[match(test_ids, dataset_inv_mixed_test$ID), ]

rownames(dataset_inv_mixed_train) <- dataset_inv_mixed_train$ID
rownames(dataset_inv_mixed_test)  <- dataset_inv_mixed_test$ID

covariates_X <- c(
  "SEX", "AGE", "BSA", "proBNP", "AF",
  "VO2.PICCO..ML.KG.MIN.", "VE.VCO2.slope", "AT.."
)

# Invasive exercise variables Z (mixed transformation: sqrt for PAWP/RAP, log for CO/PVR)
vars_invasive <- c("ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR")

# Binary covariates are not scaled; numerical covariates are standardized
binary_vars <- c("SEX", "AF")
continuous_vars <- setdiff(covariates_X, binary_vars)

target_var <- "HFPEF"

# Standardize numerical X with training mean/SD; binary variables are left unchanged
X <- as.matrix(dataset_not_inv_train[, covariates_X])
X_cont <- scale(X[, continuous_vars])
X[, continuous_vars] <- X_cont

X_center <- setNames(rep(NA_real_, length(covariates_X)), covariates_X)
X_scale  <- setNames(rep(NA_real_, length(covariates_X)), covariates_X)
X_center[continuous_vars] <- attr(X_cont, "scaled:center")
X_scale[continuous_vars]  <- attr(X_cont, "scaled:scale")

# Standardize the invasive variables Z with training mean/SD
Z <- scale(as.matrix(dataset_inv_mixed_train[, vars_invasive]))
Z_center <- attr(Z, "scaled:center")
Z_scale  <- attr(Z, "scaled:scale")

# Target as integer 0/1
Y <- as.integer(dataset_not_inv_train[[target_var]])

# Test set standardized with the training parameters (no leakage)
X_test <- as.matrix(dataset_not_inv_test[, covariates_X])
X_test[, continuous_vars] <- scale(
  X_test[, continuous_vars],
  center = X_center[continuous_vars],
  scale = X_scale[continuous_vars]
)

Z_test <- scale(
  as.matrix(dataset_inv_mixed_test[, vars_invasive]),
  center = Z_center,
  scale = Z_scale
)

Y_test <- as.integer(dataset_not_inv_test[[target_var]])

# Stan data
L0_Sigma <- t(chol(cov(Z)))

# N = patients, p = number of covariates, X = covariates, Z = invasive variables, Y = outcome
stan_data <- list(
  N = nrow(X),
  p = ncol(X),
  X = X,
  Z = Z,
  Y = Y,
  L0_Sigma = L0_Sigma
)

# Model fitting
fit_and_diagnose <- function(stan_file, stan_data, seed = 42) {
  
  mod <- cmdstan_model(stan_file)
  
  fit <- mod$sample(
    data = stan_data,
    seed = seed,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 1000,
    adapt_delta = 0.99
  )
  
  s <- fit$summary(variables = NULL, "mean", "sd", "mcse_mean", "ess_bulk", "ess_tail", "rhat")
  
  # Parameters with R-hat > 1.01 (convergence issues)
  bad_rhat <- s[!is.na(s$rhat) & s$rhat > 1.01, ]

  # WAIC based on the conditional log-likelihood of Y given X and Z (log_lik_Y_cond), 
  # used to compare the five model variants
  waic_Y <- waic(fit$draws("log_lik_Y_cond", format = "matrix"))
  
  list(
    fit = fit,
    summary = s,
    bad_rhat = bad_rhat,
    waic_Y = waic_Y
  )
}

# Generates posterior predictive probabilities of Y for the training and test sets 
# from the fitted parameters (Stan generated quantities), computes the Youden threshold 
# on the training set and evaluates on the test set
evaluate_on_test <- function(pred_stan_file, fit, X, X_test, Y, Y_test,
                             seed = 42, out_dir = NULL, model_name = NULL) {
  
  # Prediction model: needs only the non-invasive covariates X [the invasive variables 
  # are marginalized/predicted: specify, e.g. Z_pred is generated and Y_prob uses it]
  pred_mod <- cmdstan_model(pred_stan_file)
  
  pred_csv_dir_train <- file.path(out_dir, paste0("csv_pred_", model_name), "train")
  pred_csv_dir_test  <- file.path(out_dir, paste0("csv_pred_", model_name), "test")
  
  dir.create(pred_csv_dir_train, showWarnings = FALSE, recursive = TRUE)
  dir.create(pred_csv_dir_test,  showWarnings = FALSE, recursive = TRUE)
  
  gq_train <- pred_mod$generate_quantities(
    fitted_params = fit,
    data = list(
      N_test = nrow(X),
      p = ncol(X),
      X_test = X
    ),
    seed = seed,
    output_dir = pred_csv_dir_train
  )
  
  p_hat_train <- colMeans(
    gq_train$draws("Y_prob", format = "matrix")
  )
  
  roc_train <- roc(Y, p_hat_train, quiet = TRUE)
  youden_thresh <- coords(roc_train, "best", best.method = "youden")$threshold
  
  gq_test <- pred_mod$generate_quantities(
    fitted_params = fit,
    data = list(
      N_test = nrow(X_test),
      p = ncol(X_test),
      X_test = X_test
    ),
    seed = seed,
    output_dir = pred_csv_dir_test
  )
  
  Y_prob <- gq_test$draws("Y_prob", format = "matrix")
  Z_pred <- gq_test$draws("Z_pred", format = "matrix")
  
  p_hat <- colMeans(Y_prob)
  roc_test <- roc(Y_test, p_hat, quiet = TRUE)
  
  # Save permanent posterior draws
  saveRDS(
    list(
      Y_prob = Y_prob,
      Z_pred = Z_pred
    ),
    file.path(out_dir, paste0("predictions_", model_name, ".RDS"))
  )
  
  list(
    p_hat = p_hat,
    roc_test = roc_test,
    auc = as.numeric(auc(roc_test)),
    ci_auc = as.numeric(ci.auc(roc_test)),
    youden_thresh = youden_thresh,
    acc_05 = mean(as.integer(p_hat > 0.5) == Y_test),
    acc_youden = mean(as.integer(p_hat > youden_thresh) == Y_test),
    confusion_05 = table(
      predicted = as.integer(p_hat > 0.5),
      observed = Y_test
    ),
    confusion_youden = table(
      predicted = as.integer(p_hat > youden_thresh),
      observed = Y_test
    )
  )
}

# Output directory
out_dir <- "saved_results_mixed"
dir.create(out_dir, showWarnings = FALSE)

# Models
model_variants <- list(
  horseshoe_iw   = list(stan = "joint_model.stan",         pred = "pred_model.stan"),
  reg_horseshoe  = list(stan = "joint_model_reghs.stan",    pred = "pred_model_reghs.stan"),
  lkj_sigma      = list(stan = "joint_model_lkj.stan",      pred = "pred_model_lkj.stan"),
  noshrink       = list(stan = "joint_model_noshrink.stan", pred = "pred_model_noshrink.stan")
)

# Fit and evaluate
results <- list()

for (name in names(model_variants)) {
  
  cat("Fitting:", name, "\n")
  
  res_fit <- fit_and_diagnose(
    model_variants[[name]]$stan,
    stan_data
  )
  
  res_eval <- evaluate_on_test(
    model_variants[[name]]$pred,
    res_fit$fit,
    X, X_test, Y, Y_test,
    out_dir = out_dir,
    model_name = name
  )
  
  results[[name]] <- list(
    fit_diag = res_fit,
    eval = res_eval
  )
}

# Save full fits
for (name in names(results)) {
  results[[name]]$fit_diag$fit$save_object(
    file = file.path(out_dir, paste0("fit_", name, ".RDS"))
  )
}

# Save light results
results_light <- lapply(results, function(r) {
  r$fit_diag$fit <- NULL
  r
})

saveRDS(
  results_light,
  file.path(out_dir, "results_light.RDS")
)

# Save data and metadata
saveRDS(
  list(
    X = X,
    Z = Z,
    Y = Y,
    X_test = X_test,
    Z_test = Z_test,
    Y_test = Y_test,
    X_center = X_center,
    X_scale = X_scale,
    Z_center = Z_center,
    Z_scale = Z_scale,
    covariate_names = covariates_X,
    binary_vars = binary_vars,
    continuous_vars = continuous_vars,
    Z_names = vars_invasive,
    stan_data = stan_data
  ),
  file.path(out_dir, "data_and_meta.RDS")
)

cat("Finished fitting and saving results in:", out_dir, "\n")