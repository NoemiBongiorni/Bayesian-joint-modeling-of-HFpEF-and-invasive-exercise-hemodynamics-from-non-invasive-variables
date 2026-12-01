# Purpose: load the fitted Bayesian models on the mixed dataset, compare them (convergence
# diagnostics, WAIC, PSIS-LOO), and analyse in detail two of them
# (horseshoe_iw and noshrink): coefficients, prediction of the invasive
# variables Z on the test set (standardized and original units), agreement
# with clinical thresholds, classification performance and misclassified
# patients (with ABA score).
#
# Main steps:
#   1. Load fits, results and metadata saved by the fitting script.
#   2. Helper functions: extraction of posterior draws, error metrics for Z,
#      back-transformation to original units, tables and plots.
#   3. Model comparison: R-hat, divergences, treedepth, ESS, WAIC and
#      PSIS-LOO for Y, Z and (Y,Z); Pareto-k diagnostics.
#   4. Detailed analysis of horseshoe_iw and noshrink: B and gamma
#      coefficients, RMSE/MAE/R2 and 90% coverage for Z, classification
#      metrics, FP/FN patients, plots.
#   5. Final tables and ABA score of misclassified patients.
#
# Input:  saved_results_mixed/ (data_and_meta.RDS, results_light.RDS,
#         fit_*.RDS, predictions_*.RDS), dataset_invasive_mixed_train.csv,
#         dataset_invasive_mixed_test.csv, noninvasive_test_imputed.csv,
#         data_aba.csv
# Output: plots (.png) in saved_results_mixed/ and tables printed to console
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)

out_dir <- "saved_results_mixed"

# Load standardized data, scaling parameters and variable names 
# saved by the fitting script, and the light results (summaries, WAIC, test metrics)
meta <- readRDS(file.path(out_dir, "data_and_meta.RDS"))

# Copies X, Z, Y, X_test, Z_test, Y_test, Z_names, ... into the global environment
list2env(meta, envir = .GlobalEnv)
results <- readRDS(file.path(out_dir, "results_light.RDS"))

# Test patient IDs, in the same order as the fitting script
test_ids <- intersect(
  read.csv("dataset_invasive_mixed_test.csv")$ID,
  read.csv("noninvasive_test_imputed.csv")$ID
)
stopifnot(length(test_ids) == length(Y_test))

# Reattach the full fit objects (not stored in results_light.RDS)
for (name in names(results))
  results[[name]]$fit_diag$fit <- readRDS(
    file.path(out_dir, paste0("fit_", name, ".RDS")))

# Helper functions
# For a Stan matrix parameter (e.g. Z_pred[n,k]): for each of the n = 4 
# columns k, select the draws, order them by patient index and apply fun 
# (default: posterior mean). Returns an N x 4 matrix
extract_matrix <- function(draws, var, n = 4, fun = colMeans) {
  out <- lapply(1:n, function(k) {
    cols <- grep(
      paste0("^", var, "\\[[0-9]+,", k, "\\]$"),
      colnames(draws)
    )
    idx <- as.integer(sub(
      paste0("^", var, "\\[([0-9]+),.*"),
      "\\1",
      colnames(draws)[cols]
    ))
    fun(draws[, cols[order(idx)], drop = FALSE])
  })
  if (length(out[[1]]) == 1) out <- unlist(out) else out <- do.call(cbind, out)
  out
}

# RMSE, MAE and R2 for each invasive variable
metrics_Z <- function(obs, pred) {
  res <- sapply(1:ncol(obs), function(k) {
    e <- obs[, k] - pred[, k]
    c(
      RMSE = sqrt(mean(e^2)),
      MAE = mean(abs(e)),
      R2 = 1 - sum(e^2) / sum((obs[, k] - mean(obs[, k]))^2)
    )
  })
  colnames(res) <- Z_names
  res
}

# Names of the covariates, in the same order as the columns of X
covariate_names <- c(
  "SEX", "AGE", "BSA", "proBNP", "AF",
  "VO2_PICCO", "VE_VCO2_slope", "AT"
)

Z_names <- c("ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR")
p <- length(covariate_names)

# Back-transformation to the original scale: needed to report errors in clinical units
# Z was transformed (sqrt/log), then standardized with the training mean/SD
train_mixed <- read.csv("dataset_invasive_mixed_train.csv")
stopifnot(all(Z_names %in% names(train_mixed)), nrow(train_mixed) == nrow(Z))

mu_tr <- colMeans(train_mixed[, Z_names])
sd_tr <- apply(train_mixed[, Z_names], 2, sd)

# Inverse transforms (sqrt for mPAWP and mRAP, log for CO and PVR)
inv_fun <- list(
  function(u) pmax(u, 0)^2,   # ex_mPAWP: mmHg (pmax avoids squaring negative draws)
  function(u) pmax(u, 0)^2,   # ex_mRAP: mmHg
  exp,                        # ex_CO: L/min
  exp                         # ex_PVR: mmHg * min/L
)
units <- c(ex_mPAWP = "mmHg", ex_mRAP = "mmHg", ex_CO = "L/min", ex_PVR = "mmHg*min/L")

# Standardized -> transformed -> original units for variable k
to_orig <- function(z, k) inv_fun[[k]](z * sd_tr[k] + mu_tr[k])

# Draws (S x N) of the k-th variable
draws_k <- function(draws, var, k) {
  cols <- grep(paste0("^", var, "\\[[0-9]+,", k, "\\]$"), colnames(draws))
  idx  <- as.integer(sub(paste0("^", var, "\\[([0-9]+),.*"), "\\1", colnames(draws)[cols]))
  draws[, cols[order(idx)], drop = FALSE]
}

# Clinical thresholds
pawp_thr <- 25   # mmHg
pvr_thr  <- 2    # mmHg * min/L

# Table in original units + threshold agreement
table_orig <- function(Z_pred, Z_test, model_name, point = "median") {
  rows <- list(); clin <- list(); long <- list()
  for (k in 1:4) {
    v   <- Z_names[k]
    dr  <- to_orig(draws_k(Z_pred, "Z_pred", k), k)    # S x N, original units
    obs <- to_orig(Z_test[, k], k)                     # observed, original units
    hat <- if (point == "median") apply(dr, 2, median) else colMeans(dr)
    lo  <- apply(dr, 2, quantile, .05)
    hi  <- apply(dr, 2, quantile, .95)
    base <- to_orig(0, k)   # baseline = back-transformed training mean
    
    rows[[v]] <- data.frame(
      Model = model_name, Variable = v, Unit = unname(units[v]),
      RMSE = sqrt(mean((obs - hat)^2)),
      MAE  = mean(abs(obs - hat)),
      RMSE_baseline = sqrt(mean((obs - base)^2)),
      MAE_baseline  = mean(abs(obs - base)),
      SD_obs_test = sd(obs),
      Width90 = mean(hi - lo),                          # mean 90% interval width
      Coverage90 = mean(obs >= lo & obs <= hi)          # same as on standardized scale
    )
    long[[v]] <- data.frame(Variable = paste0(v, " (", units[v], ")"),
                            obs = obs, hat = hat, lo = lo, hi = hi)
    
    # # Observed vs predicted classification above/below the threshold (PAWP and PVR only)
    thr <- c(ex_mPAWP = pawp_thr, ex_PVR = pvr_thr)[v]
    if (!is.na(thr)) {
      obs_pos <- obs >= thr
      hat_pos <- hat >= thr
      p_pos   <- colMeans(dr >= thr)
      tb <- table(factor(obs_pos, c(FALSE, TRUE)), factor(hat_pos, c(FALSE, TRUE)))
      auc_p <- tryCatch(
        as.numeric(pROC::auc(pROC::roc(obs_pos, p_pos, levels = c(FALSE, TRUE),
                                       direction = "<", quiet = TRUE))),
        error = function(e) NA_real_)
      clin[[v]] <- data.frame(
        Model = model_name, Variable = v, Threshold = unname(thr),
        N_obs_above = sum(obs_pos), N_pred_above = sum(hat_pos),
        N_same_side = sum(obs_pos == hat_pos), N = length(obs),
        Sensitivity = tb[2, 2] / sum(tb[2, ]),
        Specificity = tb[1, 1] / sum(tb[1, ]),
        AUC_prob = auc_p
      )
    }
  }
  list(table = do.call(rbind, rows), clin = do.call(rbind, clin), long = long)
}

# Predicted vs observed plot (original units) with thresholds
plot_pred_obs <- function(long, model_name, file) {
  d <- do.call(rbind, long)
  thr_df <- data.frame(
    Variable = c(paste0("ex_mPAWP (", units["ex_mPAWP"], ")"),
                 paste0("ex_PVR (",   units["ex_PVR"],   ")")),
    thr = c(pawp_thr, pvr_thr))
  g <- ggplot(d, aes(obs, hat)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey50") +
    geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.3) +
    geom_hline(data = thr_df, aes(yintercept = thr), linetype = "dashed", colour = "red") +
    geom_vline(data = thr_df, aes(xintercept = thr), linetype = "dashed", colour = "red") +
    facet_wrap(~Variable, scales = "free") +
    labs(x = "Observed", y = "Predicted (median, 90% interval)",
         title = paste("Test set:", model_name)) +
    theme_bw(base_size = 12)
  ggsave(file, g, width = 8, height = 6, dpi = 300, bg = "white")
}

# One density plot per test patient showing the posterior predictive distribution 
# of each invasive variable (original units), with the observed value as a red line
plot_posterior_distributions <- function(Z_pred, Z_test, model_name, out_dir) {
  
  for (k in 1:4) {
    
    v <- Z_names[k]
    
    # Draws (S x 26) in original units
    dr <- to_orig(draws_k(Z_pred, "Z_pred", k), k)
    
    # Observed values, original units
    obs <- to_orig(Z_test[, k], k)
    
    # Draws data frame
    df_draws <- data.frame(
      Patient = rep(test_ids, each = nrow(dr)),
      Value = as.vector(dr)
    )
    
    # Observed data frame
    df_obs <- data.frame(
      Patient = test_ids,
      Observed = obs
    )
    
    df_draws$Patient <- factor(df_draws$Patient, levels = test_ids)
    df_obs$Patient <- factor(df_obs$Patient, levels = test_ids)
    
    # Plot
    g <- ggplot(df_draws, aes(x = Value)) +
      geom_density(
        fill = "lightblue",
        alpha = 0.7,
        colour = "steelblue",
        linewidth = 0.4
      ) +
      geom_vline(
        data = df_obs,
        aes(xintercept = Observed),
        colour = "red",
        linewidth = 0.6
      ) +
      facet_wrap(~Patient, scales = "free", ncol = 5) +
      labs(
        title = paste(v, "-", model_name),
        subtitle = "Posterior predictive distributions for the test patients",
        x = paste0(v, " (", units[v], ")"),
        y = "Density",
        caption = "Red vertical line: observed value"
      ) +
      theme_bw(base_size = 11) +
      theme(
        strip.text = element_text(size = 8),
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
    
    ggsave(
      file.path(out_dir, paste0("posterior_distributions_", v, "_", model_name, ".png")),
      g,
      width = 14,
      height = 10,
      dpi = 300,
      bg = "white"
    )
  }
}

tab_all <- list(); clin_all <- list()

# Model summary
for (name in names(results)) {
  fit_diag <- results[[name]]$fit_diag
  fit_obj <- fit_diag$fit
  d_summary <- fit_obj$diagnostic_summary()
  
  bad_rhat_count <- nrow(fit_diag$bad_rhat)
  num_div <- sum(d_summary$num_divergent)
  num_treedepth <- sum(d_summary$num_max_treedepth)
  
  # Pointwise log-likelihood matrices (S x N); joint log-lik = log p(Y|Z,X) + log p(Z|X)
  ll_Y <- fit_obj$draws("log_lik_Y_cond", format = "matrix")
  ll_Z <- fit_obj$draws("log_lik_Z", format = "matrix")
  ll_joint <- ll_Y + ll_Z   # joint: log p(Y|Z,X) + log p(Z|X)
  
  # WAIC for Y, Z and (Y,Z): estimate, SE, effective parameters p_waic and number 
  # of patients with p_waic > 0.4 (indicates unreliable WAIC)
  # WAIC (Y)
  waic_Y_val <- fit_diag$waic_Y$estimates["waic", "Estimate"]
  se_waic_Y  <- fit_diag$waic_Y$estimates["waic", "SE"]
  pwaic_Y    <- fit_diag$waic_Y$estimates["p_waic", "Estimate"]
  se_pwaic_Y <- fit_diag$waic_Y$estimates["p_waic", "SE"]
  n_high_Y   <- sum(fit_diag$waic_Y$pointwise[, "p_waic"] > 0.4)
  
  # WAIC (Z)
  waic_Z_obj <- waic(ll_Z)
  waic_Z_val <- waic_Z_obj$estimates["waic", "Estimate"]
  se_waic_Z  <- waic_Z_obj$estimates["waic", "SE"]
  pwaic_Z    <- waic_Z_obj$estimates["p_waic", "Estimate"]
  se_pwaic_Z <- waic_Z_obj$estimates["p_waic", "SE"]
  n_high_Z   <- sum(waic_Z_obj$pointwise[, "p_waic"] > 0.4)
  
  # WAIC (Y,Z)
  waic_J_obj <- waic(ll_joint)
  waic_J_val <- waic_J_obj$estimates["waic", "Estimate"]
  se_waic_J  <- waic_J_obj$estimates["waic", "SE"]
  pwaic_J    <- waic_J_obj$estimates["p_waic", "Estimate"]
  se_pwaic_J <- waic_J_obj$estimates["p_waic", "SE"]
  n_high_J   <- sum(waic_J_obj$pointwise[, "p_waic"] > 0.4)
  
  # PSIS-LOO elpd (Y, Z, joint)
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
  
  # Formats the problematic patients as "row (k = value)"
  fmt_bad <- function(idx, k) {
    if (length(idx) == 0) return("none")
    idx <- idx[order(k[idx], decreasing = TRUE)]
    paste(sprintf("%d (k = %.2f)", idx, k[idx]), collapse = ", ")
  }
  
  # Parameter with the lowest bulk ESS
  param_summary <- fit_obj$summary(variables = NULL, c("ess_bulk", "rhat"))
  worst_row <- param_summary[which.min(param_summary$ess_bulk), ]
  
  cat(sprintf("Model: %s\n", name))
  cat(sprintf("  - Bad R-hat (> 1.01): %d\n", bad_rhat_count))
  cat(sprintf("  - Divergences:        %d\n", num_div))
  cat(sprintf("  - Max Treedepth hits: %d\n", num_treedepth))
  cat(sprintf("  - WAIC (Y):           %.2f (SE: %.2f)\n", waic_Y_val, se_waic_Y))
  cat(sprintf("  - p_waic (Y):         %.2f (SE: %.2f)\n", pwaic_Y, se_pwaic_Y))
  cat(sprintf("  - Pazienti p_waic > 0.4 (Y): %d / %d\n", n_high_Y, nrow(fit_diag$waic_Y$pointwise)))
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
  cat(sprintf("  - Peggior Bulk-ESS:   %.1f (sul parametro: %s)\n", worst_row$ess_bulk, worst_row$variable))
}

# Detailed analysis of two variants: horseshoe_iw and noshrink, for comparison
for (inspect_name in c("horseshoe_iw", "noshrink")) {
  
  cat("\n ", inspect_name, " \n")
  
  fit <- results[[inspect_name]]$fit_diag$fit
  eval_res <- results[[inspect_name]]$eval
  
  # Posterior summary of B (effect of covariate j on invasive variable k): 
  # mean, SD, 90% interval; excludes_zero = interval does not contain 0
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
  
  if (inspect_name == "noshrink") {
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
  }
  
  if (inspect_name == "horseshoe_iw") {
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
  }
  
  # Posterior predictive mean of Z on the test set (standardized scale) and error metrics
  pred <- readRDS(file.path(out_dir, paste0("predictions_", inspect_name, ".RDS")))
  
  Z_pred <- pred$Z_pred
  Z_hat <- extract_matrix(Z_pred, "Z_pred")
  colnames(Z_hat) <- Z_names
  
  cat("\nTest metrics:\n")
  test_metrics <- metrics_Z(Z_test, Z_hat)
  print(test_metrics, digits = 3)
  
  # Train predictions
  Z_rep <- fit$draws("Z_rep", format = "matrix")
  Z_fitted <- extract_matrix(Z_rep, "Z_rep")
  colnames(Z_fitted) <- Z_names
  
  cat("\nTrain metrics:\n")
  train_metrics <- metrics_Z(Z, Z_fitted)
  print(train_metrics, digits = 3)
  
  # Baseline: predict the training mean for every patient. RMSE of the model should be lower than the baseline
  baseline_train <- sapply(1:4, function(k) sqrt(mean((Z[, k] - mean(Z[, k]))^2)))
  baseline_test <- sapply(1:4, function(k) sqrt(mean((Z_test[, k] - mean(Z[, k]))^2)))
  names(baseline_train) <- names(baseline_test) <- Z_names
  
  cat("\nRMSE vs baseline:\n")
  print(rbind(
    model_train = train_metrics["RMSE", ],
    baseline_train = baseline_train,
    model_test = test_metrics["RMSE", ],
    baseline_test = baseline_test
  ), digits = 3)
  
  # Proportion of test observations falling inside the 90% predictive interval
  lower <- extract_matrix(Z_pred, "Z_pred", fun = function(x) apply(x, 2, quantile, .05))
  upper <- extract_matrix(Z_pred, "Z_pred", fun = function(x) apply(x, 2, quantile, .95))
  colnames(lower) <- colnames(upper) <- Z_names
  
  coverage <- sapply(1:4, function(k)
    mean(Z_test[, k] >= lower[, k] & Z_test[, k] <= upper[, k]))
  names(coverage) <- Z_names
  
  cat("\n90% coverage:\n")
  print(coverage)
  
  # Original-unit errors + clinical thresholds
  t16 <- table_orig(Z_pred, Z_test, inspect_name)
  
  cat("\nTest metrics, ORIGINAL units:\n")
  print(t16$table, digits = 3, row.names = FALSE)
  cat("\nAgreement with clinical thresholds (test set):\n")
  print(t16$clin, digits = 3, row.names = FALSE)
  
  plot_pred_obs(t16$long, inspect_name,
                file.path(out_dir, paste0("pred_vs_obs_original_", inspect_name, ".png")))
  
  # Plot of posterior predictive distributions, only for noshrink
  if (inspect_name=='noshrink') {
    plot_posterior_distributions(
      Z_pred = Z_pred,
      Z_test = Z_test,
      model_name = "Model 1",
      out_dir = out_dir
    )}
  
  tab_all[[inspect_name]] <- t16$table
  clin_all[[inspect_name]]  <- t16$clin
  
  # Effects of Z and X on the outcome Y (log-odds scale, standardized predictors): 
  # mean, SD, 90% interval, posterior probability of a negative effect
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
  
  # Test-set AUC with 95% CI, Youden threshold (from training), 
  # accuracy and confusion matrices (rows = predicted, columns = observed)
  cat("\nClassification:\n")
  cat("AUC:", round(eval_res$auc, 3),
      "| 95% CI:", round(eval_res$ci_auc[1], 3), "-", round(eval_res$ci_auc[3], 3), "\n")
  cat("Youden threshold:", round(eval_res$youden_thresh, 3), "\n")
  cat("Accuracy (0.5):", round(eval_res$acc_05, 3), "\n")
  print(eval_res$confusion_05)
  cat("Accuracy (Youden):", round(eval_res$acc_youden, 3), "\n")
  print(eval_res$confusion_youden)
  
  # FP and FN IDs on test
  p_hat <- eval_res$p_hat
  
  # Lists false positives and false negatives (patient ID and predicted probability) at a given threshold
  print_errors <- function(thr, label) {
    pred <- as.integer(p_hat > thr)
    fp <- which(pred == 1 & Y_test == 0)   # predicted HFpEF, actually control
    fn <- which(pred == 0 & Y_test == 1)   # predicted control, actually HFpEF
    
    fmt <- function(idx) {
      if (length(idx) == 0) return("none")
      paste(sprintf("%s (p = %.2f)", test_ids[idx], p_hat[idx]), collapse = ", ")
    }
    
    cat(sprintf("\n%s (threshold = %.3f)\n", label, thr))
    cat(sprintf("  FP (%d): %s\n", length(fp), fmt(fp)))
    cat(sprintf("  FN (%d): %s\n", length(fn), fmt(fn)))
  }
  
  print_errors(0.5, "Misclassified patients, fixed threshold")
  print_errors(eval_res$youden_thresh, "Misclassified patients, Youden threshold")
  
  # Forest plot of gamma slopes (50% and 90% intervals) and trace plots of selected 
  # parameters (gamma[1], gamma[2], gamma[5], lp__) for noshrink
  if (inspect_name == "noshrink") {
    gamma_slopes <- gamma[, paste0("gamma[", 2:(1 + 4 + p), "]")]
    colnames(gamma_slopes) <- c(Z_names, covariate_names)
    
    p_gamma <- mcmc_intervals(gamma_slopes, prob = .5, prob_outer = .9) +
      labs(title = "Effect of Z and X on Y (noshrink)") +
      theme_bw(base_size = 13)
    
    ggsave(file.path(out_dir, "gamma_forest_noshrink.png"), p_gamma,
           width = 6, height = 5, dpi = 300, bg = "white")
    
    p_trace <- mcmc_trace(
      fit$draws(c("gamma[1]", "gamma[2]", "gamma[5]", "lp__")),
      facet_args = list(nrow = 2)
    ) +
      theme_bw(base_size = 12) +
      labs(title = "Trace plots: noshrink")
    
    ggsave(file.path(out_dir, "trace_noshrink.png"), p_trace,
           width = 7, height = 5, dpi = 300, bg = "white")
  }
}

# Final tables
tab16_final <- do.call(rbind, tab_all); rownames(tab16_final) <- NULL
clin_final  <- do.call(rbind, clin_all);  rownames(clin_final)  <- NULL

print(tab16_final, digits = 3, row.names = FALSE)
print(clin_final,  digits = 3, row.names = FALSE)

# ABA score of misclassified patients
aba <- read.csv("data_aba.csv")
aba$ABA.SCORE <- suppressWarnings(as.numeric(as.character(aba$ABA.SCORE)))

aba_of <- function(ids) aba$ABA.SCORE[match(ids, aba$ID)]

print_errors_aba <- function(p_hat, thr, label) {
  pred <- as.integer(p_hat > thr)
  fp <- which(pred == 1 & Y_test == 0)   # predicted HFpEF, actually control
  fn <- which(pred == 0 & Y_test == 1)   # predicted control, actually HFpEF
  
  fmt <- function(idx) {
    if (length(idx) == 0) return("none")
    paste(
      sprintf("%s (p = %.2f, ABA = %s)",
              test_ids[idx], p_hat[idx],
              ifelse(is.na(aba_of(test_ids[idx])), "NA",
                     format(aba_of(test_ids[idx])))),
      collapse = ", "
    )
  }
  
  cat(sprintf("\n%s (threshold = %.3f)\n", label, thr))
  cat(sprintf("  FP (%d): %s\n", length(fp), fmt(fp)))
  cat(sprintf("  FN (%d): %s\n", length(fn), fmt(fn)))
}

# Misclassified patients with ABA score, for each analysed model, at 0.5 and at the Youden threshold
for (inspect_name in c("horseshoe_iw", "noshrink")) {
  eval_res <- results[[inspect_name]]$eval
  cat("\n", inspect_name, "\n")
  print_errors_aba(eval_res$p_hat, 0.5, "Misclassified patients, fixed threshold")
  print_errors_aba(eval_res$p_hat, eval_res$youden_thresh,
                   "Misclassified patients, Youden threshold")
}