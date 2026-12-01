# Purpose: load the fitted models with interactions (mixed transformation of
# the invasive variables), compare their convergence, WAIC and PSIS-LOO, and
# analyse in detail the available models among noshrink and horseshoe_iw:
# coefficients B and gamma, posterior predictive check on Y and test ROC.
#
# Main steps:
#   1. Load fits, results and metadata saved by the fitting script.
#   2. Model comparison: R-hat, divergences, treedepth, WAIC and PSIS-LOO
#      for Y, Z and (Y,Z), Pareto-k diagnostics, worst bulk ESS.
#   3. Detailed analysis: B (effects of X on Z), B0, gamma (effects of Z and
#      X on Y), classification intercept, posterior predictive check.
#   4. ROC comparison on the test set.
#
# Input:  saved_results_mixed_int/ (data_and_meta.RDS, results_light.RDS,
#         fit_*.RDS), dataset_invasive_mixed_test.csv,
#         noninvasive_test_imputed.csv
# Output: B coefficient plots (.png) in saved_results_mixed_int/, tables and
#         plots printed to console
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)
library(loo)
library(bayesplot)
library(pROC)
library(ggplot2)

out_dir <- "saved_results_mixed_int"

# Load standardized data, scaling parameters and variable names 
# (including interactions) saved by the fitting script, and the light results
meta <- readRDS(file.path(out_dir, "data_and_meta.RDS"))
list2env(meta, envir = .GlobalEnv)
results <- readRDS(file.path(out_dir, "results_light.RDS"))

# Test patient IDs in the same order as the fitting script
test_ids <- intersect(
  read.csv("dataset_invasive_mixed_test.csv")$ID,
  read.csv("noninvasive_test_imputed.csv")$ID
)
stopifnot(length(test_ids) == length(Y_test))

# Load fits
for (name in names(results)) {
  results[[name]]$fit_diag$fit <- readRDS(
    file.path(out_dir, paste0("fit_", name, ".RDS"))
  )
}

# Variable names
Z_names <- c("ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR")
covariate_names <- colnames(X)
if (is.null(covariate_names)) stop("X must have column names, including interactions.")

p <- ncol(X)
q <- 4 + p
stopifnot(ncol(X_test) == p)

# Helper function
fmt_bad <- function(idx, k) {
  if (length(idx) == 0) return("none")
  idx <- idx[order(k[idx], decreasing = TRUE)]
  paste(sprintf("%d (k = %.2f)", idx, k[idx]), collapse = ", ")
}

# Formats problematic patients as "row (k = value)" 
# (row index within the training set, not patient ID)
for (name in names(results)) {
  fit_diag <- results[[name]]$fit_diag
  fit_obj <- fit_diag$fit
  d_summary <- fit_obj$diagnostic_summary()
  
  bad_rhat_count <- nrow(fit_diag$bad_rhat)
  num_div <- sum(d_summary$num_divergent)
  num_treedepth <- sum(d_summary$num_max_treedepth)
  
  # Log-likelihood matrices (S x N)
  ll_Y <- fit_obj$draws("log_lik_Y_cond", format = "matrix")
  ll_Z <- fit_obj$draws("log_lik_Z", format = "matrix")
  ll_joint <- ll_Y + ll_Z   # Joint log-likelihood per patient: log p(Y|Z,X) + log p(Z|X)
  
  # WAIC and p_waic (Y)
  waic_Y_val <- fit_diag$waic_Y$estimates["waic", "Estimate"]
  se_waic_Y  <- fit_diag$waic_Y$estimates["waic", "SE"]
  pwaic_Y    <- fit_diag$waic_Y$estimates["p_waic", "Estimate"]
  se_pwaic_Y <- fit_diag$waic_Y$estimates["p_waic", "SE"]
  n_high_Y   <- sum(fit_diag$waic_Y$pointwise[, "p_waic"] > 0.4)
  
  # WAIC and p_waic (Z)
  waic_Z_obj <- waic(ll_Z)
  waic_Z_val <- waic_Z_obj$estimates["waic", "Estimate"]
  se_waic_Z  <- waic_Z_obj$estimates["waic", "SE"]
  pwaic_Z    <- waic_Z_obj$estimates["p_waic", "Estimate"]
  se_pwaic_Z <- waic_Z_obj$estimates["p_waic", "SE"]
  n_high_Z   <- sum(waic_Z_obj$pointwise[, "p_waic"] > 0.4)
  
  # WAIC and p_waic (joint)
  waic_J_obj <- waic(ll_joint)
  waic_J_val <- waic_J_obj$estimates["waic", "Estimate"]
  se_waic_J  <- waic_J_obj$estimates["waic", "SE"]
  pwaic_J    <- waic_J_obj$estimates["p_waic", "Estimate"]
  se_pwaic_J <- waic_J_obj$estimates["p_waic", "SE"]
  n_high_J   <- sum(waic_J_obj$pointwise[, "p_waic"] > 0.4)
  
  # elpd PSIS-LOO (Y, Z, joint)
  loo_Y <- loo(ll_Y)
  loo_Z <- loo(ll_Z)
  loo_J <- loo(ll_joint)
  elpd_psis_Y    <- loo_Y$estimates["elpd_loo", "Estimate"]
  se_elpd_psis_Y <- loo_Y$estimates["elpd_loo", "SE"]
  elpd_psis_Z    <- loo_Z$estimates["elpd_loo", "Estimate"]
  se_elpd_psis_Z <- loo_Z$estimates["elpd_loo", "SE"]
  elpd_psis_J    <- loo_J$estimates["elpd_loo", "Estimate"]
  se_elpd_psis_J <- loo_J$estimates["elpd_loo", "SE"]
  
  # Pareto-k
  k_Y <- loo_Y$diagnostics$pareto_k
  k_Z <- loo_Z$diagnostics$pareto_k
  k_J <- loo_J$diagnostics$pareto_k
  bad_idx_Y <- which(k_Y > 0.7)
  bad_idx_Z <- which(k_Z > 0.7)
  bad_idx_J <- which(k_J > 0.7)
  
  # Worst bulk-ESS over all variables
  param_summary <- fit_obj$summary(variables = NULL, c("ess_bulk", "rhat"))
  worst_row <- param_summary[which.min(param_summary$ess_bulk), ]
  
  cat(sprintf("\nModel: %s\n", name))
  cat(sprintf("  - Bad R-hat (> 1.01): %d\n", bad_rhat_count))
  cat(sprintf("  - Divergences:        %d\n", num_div))
  cat(sprintf("  - Max Treedepth hits: %d\n", num_treedepth))
  cat(sprintf("  - WAIC (Y):           %.2f (SE: %.2f)\n", waic_Y_val, se_waic_Y))
  cat(sprintf("  - p_waic (Y):         %.2f (SE: %.2f)\n", pwaic_Y, se_pwaic_Y))
  cat(sprintf("  - Patients p_waic > 0.4 (Y): %d / %d\n", n_high_Y, nrow(fit_diag$waic_Y$pointwise)))
  cat(sprintf("  - elpd_psis-loo (Y):  %.2f (SE: %.2f)\n", elpd_psis_Y, se_elpd_psis_Y))
  cat(sprintf("  - Pareto-k > 0.7 (Y): %d / %d (> 0.5: %d, max k: %.2f)\n", length(bad_idx_Y), length(k_Y), sum(k_Y > 0.5), max(k_Y)))
  cat(sprintf("      Patients (index row) and values k (Y): %s\n", fmt_bad(bad_idx_Y, k_Y)))
  cat(sprintf("  - WAIC (Z):           %.2f (SE: %.2f)\n", waic_Z_val, se_waic_Z))
  cat(sprintf("  - p_waic (Z):         %.2f (SE: %.2f)\n", pwaic_Z, se_pwaic_Z))
  cat(sprintf("  - Patients p_waic > 0.4 (Z): %d / %d\n", n_high_Z, nrow(waic_Z_obj$pointwise)))
  cat(sprintf("  - elpd_psis-loo (Z):  %.2f (SE: %.2f)\n", elpd_psis_Z, se_elpd_psis_Z))
  cat(sprintf("  - Pareto-k > 0.7 (Z): %d / %d (> 0.5: %d, max k: %.2f)\n", length(bad_idx_Z), length(k_Z), sum(k_Z > 0.5), max(k_Z)))
  cat(sprintf("      Patients (index row) and values k (Z): %s\n", fmt_bad(bad_idx_Z, k_Z)))
  cat(sprintf("  - WAIC (Y,Z):         %.2f (SE: %.2f)\n", waic_J_val, se_waic_J))
  cat(sprintf("  - p_waic (Y,Z):       %.2f (SE: %.2f)\n", pwaic_J, se_pwaic_J))
  cat(sprintf("  - Patients p_waic > 0.4 (Y,Z): %d / %d\n", n_high_J, nrow(waic_J_obj$pointwise)))
  cat(sprintf("  - elpd_psis-loo (Y,Z): %.2f (SE: %.2f)\n", elpd_psis_J, se_elpd_psis_J))
  cat(sprintf("  - Pareto-k > 0.7 (Y,Z): %d / %d (> 0.5: %d, max k: %.2f)\n", length(bad_idx_J), length(k_J), sum(k_J > 0.5), max(k_J)))
  cat(sprintf("      Patients (index row) and values k (Y,Z): %s\n", fmt_bad(bad_idx_J, k_J)))
  cat(sprintf("  - Worst Bulk-ESS:     %.1f (parameter: %s)\n", worst_row$ess_bulk, worst_row$variable))
}

# Models for the detailed analysis
models_inspect <- intersect(c("reg_horseshoe", "horseshoe_iw", "lkj_sigma"), names(results))
if (length(models_inspect) < 2)
  warning("Missing models in results: ", paste(setdiff(c("reg_horseshoe", "horseshoe_iw", "lkj_sigma"), names(results)), collapse = ", "))

# Detailed models analysis
for (inspect_name in models_inspect) {
  
  cat("\n\n ", inspect_name, " \n")
  
  fit <- results[[inspect_name]]$fit_diag$fit
  eval_res <- results[[inspect_name]]$eval
  
  # B coefficients
  B <- fit$draws("B", format = "matrix")
  
  B_table <- do.call(rbind, lapply(1:4, function(k) {
    do.call(rbind, lapply(1:p, function(j) {
      d <- B[, paste0("B[", j, ",", k, "]")]
      ci <- quantile(d, c(.05, .95))
      data.frame(
        Z_variable = Z_names[k],
        covariate = covariate_names[j],
        mean = mean(d), sd = sd(d),
        ci_lower = ci[1], ci_upper = ci[2],
        excludes_zero = ci[1] > 0 | ci[2] < 0
      )
    }))
  }))
  
  rownames(B_table) <- NULL
  B_table <- B_table[order(B_table$Z_variable, -abs(B_table$mean)), ]
  
  print(B_table, digits = 3, row.names = FALSE)
  cat("\nNon-zero B:\n")
  print(subset(B_table, excludes_zero), digits = 3, row.names = FALSE)
  
  # Intercepts of the model for Z B0
  B0 <- fit$draws("B0", format = "matrix")
  B0_table <- do.call(rbind, lapply(1:4, function(k) {
    d <- B0[, paste0("B0[", k, "]")]
    ci <- quantile(d, c(.05, .95))
    data.frame(
      Z_variable = Z_names[k],
      mean = mean(d), sd = sd(d),
      ci_lower = ci[1], ci_upper = ci[2],
      excludes_zero = ci[1] > 0 | ci[2] < 0
    )
  }))
  cat("\nB0 intercepts:\n")
  print(B0_table, digits = 3, row.names = FALSE)
  
  # Plot B coefficients
  for (k in 1:4) {
    plot_data <- B[, paste0("B[", 1:p, ",", k, "]"), drop = FALSE]
    colnames(plot_data) <- covariate_names
    
    p_B <- mcmc_intervals(plot_data, prob = .5, prob_outer = .9) +
      labs(title = paste("B coefficients for", Z_names[k], "-", inspect_name)) +
      theme_bw(base_size = 12)
    
    print(p_B)
    ggsave(file.path(out_dir, paste0("B_", inspect_name, "_", Z_names[k], ".png")),
           p_B, width = 8, height = max(5, 0.25 * p), dpi = 300, bg = "white")
  }
  
  # Effects of Z and X (including interactions) on the outcome Y (log-odds scale, standardized predictors,
  # interactions are products of standardized columns)
  gamma <- fit$draws("gamma", format = "matrix")
  gamma_labels <- c("intercept", Z_names, covariate_names)
  
  gamma_table <- do.call(rbind, lapply(seq_along(gamma_labels), function(k) {
    d <- gamma[, paste0("gamma[", k, "]")]
    ci <- quantile(d, c(.05, .95))
    data.frame(
      predictor = gamma_labels[k],
      mean = mean(d), sd = sd(d),
      ci_lower = ci[1], ci_upper = ci[2],
      prob_negative = mean(d < 0),
      excludes_zero = ci[1] > 0 | ci[2] < 0
    )
  }))
  
  gamma_table <- gamma_table[order(-abs(gamma_table$mean)), ]
  
  cat("\nGamma coefficients:\n")
  print(gamma_table, digits = 3, row.names = FALSE)
  
  cat("\nNon-zero gamma:\n")
  print(subset(gamma_table, excludes_zero & predictor != "intercept"),
        digits = 3, row.names = FALSE)
  
  # Classification intercept gamma0
  gamma0 <- fit$draws("gamma0", format = "matrix")[, 1]
  ci <- quantile(gamma0, c(.05, .95))
  
  gamma0_table <- data.frame(
    predictor = "intercept",
    mean = mean(gamma0), sd = sd(gamma0),
    ci_lower = ci[1], ci_upper = ci[2],
    prob_negative = mean(gamma0 < 0),
    excludes_zero = ci[1] > 0 | ci[2] < 0
  )
  
  cat("\nClassification intercept:\n")
  print(gamma0_table, digits = 3, row.names = FALSE)
  
  # Posterior predictive check
  Y_rep_draws <- fit$draws("Y_rep", format = "matrix")
  print(ppc_bars(y = Y, yrep = Y_rep_draws[1:min(200, nrow(Y_rep_draws)), , drop = FALSE]))
}

# ROC comparison
roc_list <- lapply(models_inspect, function(name) results[[name]]$eval$roc_test)
names(roc_list) <- sapply(seq_along(models_inspect), function(i)
  sprintf("%s (AUC = %.3f)", models_inspect[i], as.numeric(auc(roc_list[[i]]))))

p_roc <- ggroc(roc_list, legacy.axes = TRUE, linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  labs(x = "1 - Specificity", y = "Sensitivity", color = NULL,
       title = "Test-set ROC: Mixed dataset with interactions") +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom", legend.direction = "vertical",
        plot.title = element_text(hjust = 0.5))

print(p_roc)