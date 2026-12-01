# Purpose: same as the fitting script for the mixed transformation, but the
# non-invasive covariates X are extended with all pairwise interactions.
# Only the three variants with shrinkage priors are fitted, since the
# interactions make the number of predictors large relative to N.
#
# Main steps:
#   1. Import of the imputed non-invasive sets and of the mixed-transformed
#      invasive sets; alignment of patients by ID.
#   2. Standardization of continuous X (training mean/SD), construction of
#      all pairwise interactions of the standardized covariates, and
#      standardization of Z.
#   3. Fit of three Stan models (horseshoe_iw, reg_horseshoe, lkj_sigma) and
#      diagnostics (R-hat, ESS, WAIC on the conditional log-likelihood of Y).
#   4. Test evaluation: ROC-AUC with CI, Youden threshold from the training
#      set, accuracy and confusion matrices at 0.5 and at the Youden threshold.
#   5. Export of fits, results, data/metadata and posterior predictive plots
#      of Z for each test patient.
#
# Input:  dataset_invasive_mixed_train.csv, dataset_invasive_mixed_test.csv,
#         noninvasive_train_imputed.csv, noninvasive_test_imputed.csv,
#         Stan files (joint_model*.stan, pred_model*.stan)
# Output: saved_results_mixed_int/ (fit_*.RDS, results_light.RDS,
#         data_and_meta.RDS, csv_fits/, patient_plots/)
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)
library(loo)
library(pROC)

# Set seed for reproducibility
set.seed(42)

# Mixed-transformed invasive variables and imputed non-invasive variables, train and test
dataset_inv_mixed_train <- read.csv("dataset_invasive_mixed_train.csv")
dataset_inv_mixed_test  <- read.csv("dataset_invasive_mixed_test.csv")
dataset_not_inv_train   <- read.csv("noninvasive_train_imputed.csv")
dataset_not_inv_test    <- read.csv("noninvasive_test_imputed.csv")

# Align datasets by patient ID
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

vars_invasive <- c("ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR")
binary_vars <- c("SEX", "AF")
continuous_vars <- setdiff(covariates_X, binary_vars)

target_var <- "HFPEF"

# Build base matrices
X_raw_train <- as.matrix(dataset_not_inv_train[, covariates_X])
X_raw_test  <- as.matrix(dataset_not_inv_test[, covariates_X])

# Scale numerical variables using training data
X <- X_raw_train
X_cont_train <- scale(X[, continuous_vars, drop = FALSE])
X[, continuous_vars] <- X_cont_train

X_center <- setNames(rep(NA_real_, length(covariates_X)), covariates_X)
X_scale  <- setNames(rep(NA_real_, length(covariates_X)), covariates_X)

X_center[continuous_vars] <- attr(X_cont_train, "scaled:center")
X_scale[continuous_vars]  <- attr(X_cont_train, "scaled:scale")

X_test <- X_raw_test
X_test[, continuous_vars] <- scale(
  X_test[, continuous_vars, drop = FALSE],
  center = X_center[continuous_vars],
  scale = X_scale[continuous_vars]
)

# Add pairwise interactions
# Interactions are products of the already standardized columns 
# (binary variables unscaled), computed identically on train and test
interaction_pairs <- combn(covariates_X, 2, simplify = FALSE)

interaction_names <- vapply(
  interaction_pairs,
  function(pair) paste(pair, collapse = ":"),
  character(1)
)

X_main_train <- X
X_main_test  <- X_test

X_inter_train <- sapply(interaction_pairs, function(pair) {
  X_main_train[, pair[1]] * X_main_train[, pair[2]]
})

X_inter_test <- sapply(interaction_pairs, function(pair) {
  X_main_test[, pair[1]] * X_main_test[, pair[2]]
})

colnames(X_inter_train) <- interaction_names
colnames(X_inter_test)  <- interaction_names

X <- cbind(X_main_train, X_inter_train)
X_test <- cbind(X_main_test, X_inter_test)

covariate_names <- colnames(X)

# Scale invasive variables
Z <- as.matrix(dataset_inv_mixed_train[, vars_invasive])
Z <- scale(Z)

Z_center <- attr(Z, "scaled:center")
Z_scale  <- attr(Z, "scaled:scale")

Z_test <- as.matrix(dataset_inv_mixed_test[, vars_invasive])
Z_test <- scale(Z_test, center = Z_center, scale = Z_scale)

Y <- as.integer(dataset_not_inv_train[[target_var]])
Y_test <- as.integer(dataset_not_inv_test[[target_var]])

# Compute sample covariance matrix
Sigma_hat <- cov(Z)
L0_Sigma  <- t(chol(Sigma_hat))

# Data passed to Stan: N patients, p = 36 predictors, X, Z, Y, L0_Sigma
stan_data <- list(
  N = nrow(X),
  p = ncol(X),
  X = X,
  Z = Z,
  Y = Y,
  L0_Sigma = L0_Sigma
)

# Fit Stan model and compute diagnostics
fit_and_diagnose <- function(stan_file, stan_data, seed = 42, out_dir, model_name) {
  mod <- cmdstan_model(stan_file)
  
  csv_dir <- file.path(out_dir, "csv_fits", model_name)
  dir.create(csv_dir, showWarnings = FALSE, recursive = TRUE)
  
  fit <- mod$sample(
    data = stan_data,
    seed = seed,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 1000,
    adapt_delta = 0.99,
    output_dir = csv_dir
  )
  
  s <- fit$summary(
    variables = NULL,
    c("mean", "sd", "mcse_mean", "ess_bulk", "ess_tail", "rhat")
  )
  
  bad_rhat <- s[!is.na(s$rhat) & s$rhat > 1.01, ]
  
  waic_Y <- waic(
    fit$draws("log_lik_Y_cond", format = "matrix")
  )
  
  list(
    fit = fit,
    summary = s,
    bad_rhat = bad_rhat,
    waic_Y = waic_Y
  )
}

# Generates posterior predictive probabilities of Y for train and test (only X as input), 
# computes the Youden threshold on the training set and evaluates on the test set
evaluate_on_test <- function(pred_stan_file, fit, X, X_test, Y, Y_test, seed = 42) {
  
  pred_mod <- cmdstan_model(pred_stan_file)
  
  gq_train <- pred_mod$generate_quantities(
    fitted_params = fit,
    data = list(
      N_test = nrow(X),
      p = ncol(X),
      X_test = X
    ),
    seed = seed
  )
  
  p_hat_train <- colMeans(
    gq_train$draws("Y_prob", format = "matrix")
  )
  
  roc_train <- roc(Y, p_hat_train, quiet = TRUE)
  
  youden_thresh <- coords(
    roc_train,
    "best",
    best.method = "youden"
  )$threshold
  
  gq_test <- pred_mod$generate_quantities(
    fitted_params = fit,
    data = list(
      N_test = nrow(X_test),
      p = ncol(X_test),
      X_test = X_test
    ),
    seed = seed
  )
  
  p_hat <- colMeans(
    gq_test$draws("Y_prob", format = "matrix")
  )
  
  roc_test <- roc(Y_test, p_hat, quiet = TRUE)
  
  list(
    gq_train = gq_train,
    gq_test = gq_test,
    p_hat_train = p_hat_train,
    roc_train = roc_train,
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

# Set output directory
out_dir <- "saved_results_mixed_int"
dir.create(out_dir, showWarnings = FALSE)

# Model configurations (just the ones with shrinkage)
model_variants <- list(
  horseshoe_iw = list(
    stan = "joint_model.stan",
    pred = "pred_model.stan"
  ),
  reg_horseshoe = list(
    stan = "joint_model_reghs.stan",
    pred = "pred_model_reghs.stan"
  ),
  lkj_sigma = list(
    stan = "joint_model_lkj.stan",
    pred = "pred_model_lkj.stan"
  )
)

# Fit and evaluate all models
results <- list()

for (name in names(model_variants)) {
  cat("Fitting:", name, "\n")
  
  res_fit <- fit_and_diagnose(
    model_variants[[name]]$stan,
    stan_data,
    out_dir = out_dir,
    model_name = name
  )
  
  res_eval <- evaluate_on_test(
    model_variants[[name]]$pred,
    res_fit$fit,
    X,
    X_test,
    Y,
    Y_test
  )
  
  results[[name]] <- list(
    fit_diag = res_fit,
    eval = res_eval
  )
}

# Save Stan fits
for (name in names(results)) {
  results[[name]]$fit_diag$fit$save_object(
    file = file.path(out_dir, paste0("fit_", name, ".RDS"))
  )
}

# Save results
results_light <- lapply(results, function(r) {
  r$fit_diag$fit <- NULL
  r
})

saveRDS(results_light, file.path(out_dir, "results_light.RDS"))

# Save preprocessed data and metadata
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
    covariate_names = covariate_names,
    main_effect_names = covariates_X,
    interaction_names = interaction_names,
    interaction_pairs = interaction_pairs,
    binary_vars = binary_vars,
    continuous_vars = continuous_vars,
    Z_names = vars_invasive,
    stan_data = stan_data
  ),
  file.path(out_dir, "data_and_meta.RDS")
)

# Generate posterior predictive plots for test patients
n_test_patients <- nrow(dataset_inv_mixed_test)
base_plots_dir <- file.path(out_dir, "patient_plots")
dir.create(base_plots_dir, showWarnings = FALSE)

for (mod_name in names(results)) {
  cat("Generating plots for model:", mod_name, "\n")
  
  mod_plots_dir <- file.path(base_plots_dir, mod_name)
  dir.create(mod_plots_dir, showWarnings = FALSE)
  
  gq_test_draws <- results[[mod_name]]$eval$gq_test$draws(format = "matrix")
  
  for (patient_idx in 1:n_test_patients) {
    patient_id <- rownames(dataset_inv_mixed_test)[patient_idx]
    
    png_filename <- file.path(
      mod_plots_dir,
      paste0(
        "posterior_ystar_patient_",
        patient_idx,
        "_",
        patient_id,
        ".png"
      )
    )
    
    png(filename = png_filename, width = 2600, height = 2200, res = 300)
    par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1.5), oma = c(0, 0, 3, 0))
    
    for (k in 1:4) {
      var_name <- vars_invasive[k]
      param_name <- paste0("Z_pred[", patient_idx, ",", k, "]")
      
      z_star_samples <- gq_test_draws[, param_name]
      z_obs <- Z_test[patient_idx, k]
      
      med_val <- median(z_star_samples)
      ci_95 <- quantile(z_star_samples, probs = c(0.025, 0.975))
      
      hist(
        z_star_samples,
        breaks = 40,
        freq = FALSE,
        col = "grey85",
        border = "black",
        xlab = "Value",
        ylab = "Density",
        main = paste("Posterior of", var_name),
        cex.lab = 1.0,
        cex.axis = 0.95,
        cex.main = 1.15
      )
      
      lines(density(z_star_samples), col = "blue", lwd = 2)
      abline(v = med_val, col = "red", lwd = 2)
      abline(v = ci_95[1], col = "red", lwd = 2, lty = 2)
      abline(v = ci_95[2], col = "red", lwd = 2, lty = 2)
      abline(v = z_obs, col = "magenta", lwd = 2)
      abline(h = 0, col = "blue", lwd = 1.2)
      
      if (k == 1) {
        legend(
          "topright",
          legend = c(
            "Posterior Median",
            "95% Credible Bounds",
            "Kernel Density Smoother",
            "Observed Value"
          ),
          col = c("red", "red", "blue", "magenta"),
          lty = c(1, 2, 1, 1),
          lwd = c(2, 2, 2, 2),
          bg = "white",
          box.lwd = 0.8,
          cex = 0.75
        )
      }
    }
    
    mtext(
      paste0(
        "[", mod_name,
        "] Out-of-sample Posterior Predictive Distributions — Patient ID: ",
        patient_id
      ),
      outer = TRUE,
      cex = 1.2,
      font = 2
    )
    
    dev.off()
  }
}

cat("Finished fitting and saving results in:", out_dir, "\n")
cat("Generated all plots for all models in:", base_plots_dir, "\n")