# Purpose: fit a joint model (no shrinkage, Gaussian random intercepts) for
# the invasive variables Z (mixed transformation) and the HFpEF outcome Y,
# in which a patient random intercept
# is added to every non-empty subset of the five components
# (ex_mPAWP, ex_mRAP, ex_CO, ex_PVR, Y), i.e. 2^5 - 1 = 31 models.
#
# Main steps:
#   1. Import of the imputed non-invasive sets and of the mixed-transformed
#      invasive sets; alignment of patients by ID.
#   2. Standardization of continuous X and of Z (training mean/SD).
#   3. Enumeration of the 31 subsets of random intercepts.
#   4. For each subset: MCMC fit with cmdstanr, convergence diagnostics,
#      parameter summary and PSIS-LOO on the joint log-likelihood of (Y,Z).
#   5. Export of data/metadata and, for each model, diagnostics, summary,
#      LOO and fit object (completed models are skipped on re-run).
#
# Input:  dataset_invasive_mixed_train.csv, dataset_invasive_mixed_test.csv,
#         noninvasive_train_imputed.csv, noninvasive_test_imputed.csv,
#         joint_model_noshrink_random_gauss.stan
# Output: saved_results_subset_re/ (data_and_meta.RDS and, for each model
#         re_<subset>/: diagnostics.RDS, parameter_summary.csv, loo_YZ.RDS,
#         fit.RDS, csv_fit/)
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)
library(loo)

# Settings
stan_file <- "joint_model_noshrink_random_gauss.stan"
out_dir   <- "saved_results_subset_re"

# Set seed for reproducibility
seed      <- 1234
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Mixed-transformed invasive variables (with the HFPEF target) 
# and imputed non-invasive variables, train and test
inv_train <- read.csv("dataset_invasive_mixed_train.csv")
inv_test  <- read.csv("dataset_invasive_mixed_test.csv")
X_train   <- read.csv("noninvasive_train_imputed.csv")
X_test    <- read.csv("noninvasive_test_imputed.csv")

id_train <- inv_train$ID
id_test  <- inv_test$ID

# Reorder the non-invasive sets to follow the invasive ones by ID
X_train <- X_train[match(id_train, X_train$ID), ]
X_test  <- X_test[match(id_test, X_test$ID), ]

stopifnot(
  !anyNA(X_train$ID), !anyNA(X_test$ID),
  identical(X_train$ID, id_train),
  identical(X_test$ID, id_test)
)

# Non-invasive covariates; 
# invasive variables (mixed transformation: sqrt for PAWP/RAP, log for CO/PVR); 
# binary covariates are not scaled
xvars <- c("SEX", "AGE", "BSA", "proBNP", "AF",
           "VO2.PICCO..ML.KG.MIN.", "VE.VCO2.slope", "AT..")
zvars <- c("ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR")

binary_vars     <- c("SEX", "AF")
continuous_vars <- setdiff(xvars, binary_vars)

# Numeric matrices: X0/X1 covariates (train/test), 
# Z0/Z1 invasive variables, Y0/Y1 outcome. Suffix 0 = train, 1 = test
X0 <- as.matrix(X_train[, xvars])
X1 <- as.matrix(X_test[, xvars])
Z0 <- as.matrix(inv_train[, zvars])
Z1 <- as.matrix(inv_test[, zvars])
Y0 <- as.integer(inv_train$HFPEF)
Y1 <- as.integer(inv_test$HFPEF)

storage.mode(X0) <- "double"
storage.mode(X1) <- "double"
storage.mode(Z0) <- "double"
storage.mode(Z1) <- "double"

stopifnot(
  all(Y0 %in% 0:1), all(Y1 %in% 0:1),
  !anyNA(X0), !anyNA(X1), !anyNA(Z0), !anyNA(Z1)
)

# Scale numerical non-invasive variables (training statistics)
X_mean <- colMeans(X0[, continuous_vars, drop = FALSE])
X_sd   <- apply(X0[, continuous_vars, drop = FALSE], 2, sd)

X_s  <- X0
X_ts <- X1
X_s[, continuous_vars]  <- sweep(sweep(X0[, continuous_vars, drop = FALSE], 2, X_mean), 2, X_sd, "/")
X_ts[, continuous_vars] <- sweep(sweep(X1[, continuous_vars, drop = FALSE], 2, X_mean), 2, X_sd, "/")

# Standardize Z (already sqrt/log-transformed) with training mean/SD; 
# same parameters applied to the test set
Z_mean <- colMeans(Z0)
Z_sd   <- apply(Z0, 2, sd)
Z_s    <- sweep(sweep(Z0, 2, Z_mean), 2, Z_sd, "/")
Z_ts   <- sweep(sweep(Z1, 2, Z_mean), 2, Z_sd, "/")
colnames(Z_s) <- colnames(Z_ts) <- zvars

L0_Sigma <- t(chol(cov(Z_s)))

# Random-intercept labels and all 31 subsets
re_names <- c(zvars, "Y")

re_subsets <- c(unlist(lapply(1:5, function(m) combn(1:5, m, simplify = FALSE)), recursive = FALSE))
stopifnot(length(re_subsets) == 31)

# Save results
saveRDS(
  list(
    X_train = X_s,  X_test = X_ts,
    Z_train = Z_s,  Z_test = Z_ts,
    Y_train = Y0,   Y_test = Y1,
    Z_mean = Z_mean, Z_sd = Z_sd,
    id_train = id_train, id_test = id_test,
    xvars = xvars, zvars = zvars, re_names = re_names
  ),
  file.path(out_dir, "data_and_meta.RDS")
)

# Compile the Stan model once and fit one model for each subset of random intercepts
model <- cmdstan_model(stan_file)

for (s in seq_along(re_subsets)) {
  
  # re_idx = components with a random intercept
  re_idx <- re_subsets[[s]]
  M <- length(re_idx)
  current_name <- paste0("re_", paste(re_idx, collapse = "_"))
  
  model_dir <- file.path(out_dir, current_name)
  fit_path  <- file.path(model_dir, "fit.RDS")
  
  cat("\nModel", s, "of", length(re_subsets), "-", current_name, "\n")
  
  if (file.exists(fit_path)) {
    cat("Already done, skipping\n")
    next
  }
  
  dir.create(file.path(model_dir, "csv_fit"), showWarnings = FALSE, recursive = TRUE)
  
  stan_data <- list(
    N = nrow(X_s),
    p = ncol(X_s),
    X = X_s,
    Z = Z_s,
    Y = Y0,
    L0_Sigma = L0_Sigma,
    M = M,
    re_idx = as.array(as.integer(re_idx))   # needed for M = 1
  )
  
  fit <- tryCatch(
    model$sample(
      data = stan_data,
      seed = seed,
      chains = 4,
      parallel_chains = 4,
      iter_warmup = 1000,
      iter_sampling = 1000,
      adapt_delta = 0.99,
      output_dir = file.path(model_dir, "csv_fit"),
      refresh = 100
    ),
    error = function(e) {
      message("FAILED: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(fit)) next
  
  # Diagnostics and summary on the parameters of interest only
  pars <- c("B0", "B", "Sigma", "gamma0", "gamma", "tau_gamma", "c2_gamma")
  pars <- c(pars, "tau_re")
  
  summ <- fit$summary(variables = pars)
  diag <- fit$diagnostic_summary(quiet = TRUE)
  
  saveRDS(
    data.frame(
      model = current_name,
      M = M,
      re_idx = paste(re_idx, collapse = ","),
      n_div = sum(diag$num_divergent),
      n_maxtd = sum(diag$num_max_treedepth),
      min_ebfmi = min(diag$ebfmi),
      max_rhat = max(summ$rhat, na.rm = TRUE),
      min_ess_bulk = min(summ$ess_bulk, na.rm = TRUE)
    ),
    file.path(model_dir, "diagnostics.RDS")
  )
  write.csv(summ, file.path(model_dir, "parameter_summary.csv"), row.names = FALSE)
  
  # PSIS-LOO on log_lik_YZ, the joint log-likelihood of (Y,Z) with the random effects marginalized
  # so that all 31 models are comparable on the same quantity
  loo_YZ <- fit$loo(variables = "log_lik_YZ", cores = 4)
  saveRDS(loo_YZ, file.path(model_dir, "loo_YZ.RDS"))
  
  # Fit saved last: its existence marks the model as completed
  fit$save_object(file = fit_path)
  
  rm(fit, summ, diag, loo_YZ)
  gc()
}

cat("\nDone. Results in:", out_dir, "\n")