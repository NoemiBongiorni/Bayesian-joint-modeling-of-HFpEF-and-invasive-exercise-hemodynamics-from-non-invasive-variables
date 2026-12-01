# Purpose: evaluate the three DP-LIO models (random effects on {1,2,3,4,5},
# {1,2,3,4}, {1,5}), compare them, and analyse in detail the model with
# random effects on the four invasive variables (RE_1234).
#
# Main steps:
#   1. For each model: MCMC diagnostics, WAIC and PSIS-LOO for Y, Z and
#      (Y,Z), posterior predictions on train and test, classification
#      metrics (AUC, Youden threshold, accuracy) and errors on Z.
#   2. Posterior clustering of the training patients (Binder and VI losses
#      with SALSO) and distribution of the number of occupied clusters.
#   3. Only for RE_1234: detailed diagnostics, coefficients excluding zero,
#      reconstruction of Z on the original clinical scale, agreement with
#      clinical thresholds, cluster profiles (HFpEF, invasive and
#      non-invasive variables).
#   4. Final comparison table across models.
#
# Input:  saved_results_<model>/ (fit_<model>.RDS, data_and_meta.RDS),
#         pred_model_DP_LIO_RE_*.stan
# Output: per model: results_light.RDS, summary_table.csv,
#         re_and_clusters.RDS; for RE_1234: reconstruction_original_scale.csv,
#         clinical_thresholds.csv, pred_vs_obs_original_scale.png;
#         final_comparison_summary_table.csv
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)
library(loo)
library(pROC)
library(ggplot2)
library(salso)

# Models to analyze
models_to_analyze <- c(
  "joint_model_DP_LIO_RE_12345",
  "joint_model_DP_LIO_RE_1234",
  "joint_model_DP_LIO_RE_15"
)

# Global lists for final comparison
all_summaries <- list()
all_results   <- list()

# Back-transformation of Z to the original clinical scale: inverse of standardization 
# (training mean/SD), then inverse of the transformation (square for sqrt-transformed PAWP/RAP, 
# exp for log-transformed CO/PVR; pmax avoids squaring negative draws)
Z_names_original <- c("ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR")

units <- c(
  ex_mPAWP = "mmHg",
  ex_mRAP  = "mmHg",
  ex_CO    = "L/min",
  ex_PVR   = "mmHg*min/L"
)

# Inverse transformations
inv_fun <- list(
  function(u) pmax(u, 0)^2,  # mPAWP: sqrt -> original scale
  function(u) pmax(u, 0)^2,  # mRAP: sqrt -> original scale
  exp,                       # CO: log -> original scale
  exp                        # PVR: log -> original scale
)

# Standardized transformed scale -> original clinical scale
to_orig <- function(z, k, center, scale) {
  u <- z * scale[k] + center[k]
  inv_fun[[k]](u)
}

# Posterior draws for one invasive variable (S x N)
draws_k <- function(draws, var, k) {
  
  cols <- grep(
    paste0("^", var, "\\[[0-9]+,", k, "\\]$"),
    colnames(draws)
  )
  
  idx <- as.integer(sub(
    paste0("^", var, "\\[([0-9]+),.*"),
    "\\1",
    colnames(draws)[cols]
  ))
  
  draws[, cols[order(idx)], drop = FALSE]
}

# Clinical thresholds
pawp_thr <- 25  # mmHg
pvr_thr  <- 2   # mmHg * min/L

for (model_name in models_to_analyze) {
  cat("\nAnalyzing model:", model_name, "\n")
  
  out_dir <- paste0("saved_results_", model_name)
  
  if (!dir.exists(out_dir)) {
    cat("Directory", out_dir, "not found\n")
    next
  }
  
  fit_file_path <- file.path(out_dir, paste0("fit_", model_name, ".RDS"))
  meta_file_path <- file.path(out_dir, "data_and_meta.RDS")
  
  if (!file.exists(fit_file_path) || !file.exists(meta_file_path)) {
    cat("File fit not found for", model_name, "\n")
    next
  }
  
  fit  <- readRDS(fit_file_path)
  meta <- readRDS(meta_file_path)
  
  X_train <- meta$X_train
  X_test  <- meta$X_test
  Z_train <- meta$Z_train
  Z_test  <- meta$Z_test
  Y_train <- meta$Y_train
  Y_test  <- meta$Y_test
  id_train <- meta$id_train
  id_test  <- meta$id_test
  covariate_names <- meta$covariate_names
  Z_names <- meta$Z_names
  stan_data <- meta$stan_data
  
  N <- nrow(X_train)
  p <- ncol(X_train)
  K <- stan_data$K
  
  # Stan prediction file per model
  pred_file <- switch(model_name,
                      "joint_model_DP_LIO_RE_12345" = "pred_model_DP_LIO_RE_12345.stan",
                      "joint_model_DP_LIO_RE_1234"  = "pred_model_DP_LIO_RE_1234.stan",
                      "joint_model_DP_LIO_RE_15"    = "pred_model_DP_LIO_RE_15.stan"
  )
  
  if (!file.exists(pred_file)) {
    stop(paste("Stan prediction file", pred_file, "does not exist in the current working directory"))
  }
  
  # MCMC diagnostics
  s <- fit$summary()
  nonstruct_regex <- paste0("^(lp__|log_lik|Z_rep|Y_rep|Y_prob|re\\[|z\\[|w\\[|z_P0|z_mu|",
                            "theta_k|mu_k|pi_dp|log_pi|v_stick|n_clusters|Sigma_k|L_k)")
  bad_rhat <- s[!is.na(s$rhat) & s$rhat > 1.01 & !grepl(nonstruct_regex, s$variable), ]
  
  diag_sum <- fit$diagnostic_summary(quiet = TRUE)
  sdiag    <- fit$sampler_diagnostics(format = "df")
  sampling_diag <- list(
    n_divergent             = sum(diag_sum$num_divergent),
    n_max_treedepth         = sum(diag_sum$num_max_treedepth),
    mean_treedepth          = mean(sdiag$treedepth__),
    max_treedepth_reached   = max(sdiag$treedepth__),
    ebfmi                   = diag_sum$ebfmi
  )
  
  # Detailed MCMC diagnostics (selected model)
  if (model_name == "joint_model_DP_LIO_RE_1234") {
    
    cat("\nDetailed MCMC diagnostics - DP-LIO RE 1234\n")
    
    # General diagnostics
    # Divergences, treedepth, E-BFMI
    cat("\nSampling diagnostics\n")
    cat("Total divergences:", sampling_diag$n_divergent, "\n")
    cat("Maximum treedepth hits:", sampling_diag$n_max_treedepth, "\n")
    cat("Mean treedepth:", round(sampling_diag$mean_treedepth, 2), "\n")
    cat("Maximum treedepth reached:", sampling_diag$max_treedepth_reached, "\n")
    cat("E-BFMI by chain:\n")
    print(sampling_diag$ebfmi)
    
    # Rhat and ESS
    cat("\nR_hat and ESS\n")
    
    # Exclude auxiliary and latent quantities
    diagnostic_vars <- s[
      !grepl(nonstruct_regex, s$variable),
    ]
    
    cat("Maximum Rhat:", max(diagnostic_vars$rhat, na.rm = TRUE), "\n")
    cat("Number of parameters with Rhat > 1.01:",
        sum(diagnostic_vars$rhat > 1.01, na.rm = TRUE), "\n")
    
    cat("Minimum bulk ESS:",
        min(diagnostic_vars$ess_bulk, na.rm = TRUE), "\n")
    cat("Minimum tail ESS:",
        min(diagnostic_vars$ess_tail, na.rm = TRUE), "\n")
    
    cat("\nParameters with Rhat > 1.01:\n")
    print(diagnostic_vars[
      !is.na(diagnostic_vars$rhat) & diagnostic_vars$rhat > 1.01,
      c("variable", "mean", "sd", "rhat", "ess_bulk", "ess_tail")
    ], row.names = FALSE)
    
    # Random intercepts and scales
    cat("\nRandom intercepts parameters\n")
    
    re_vars <- s[grepl(
      "re|sigma|sd_re|tau|intercept",
      s$variable,
      ignore.case = TRUE
    ), ]
    
    print(re_vars[
      , c("variable", "mean", "sd", "q5", "q95",
          "rhat", "ess_bulk", "ess_tail")
    ], row.names = FALSE)
    
  }
  
  # WAIC + LOO on marginal log-likelihoods
  compute_ic <- function(fit_obj, var) {
    ll_arr <- unclass(fit_obj$draws(var, format = "array"))
    ll_mat <- fit_obj$draws(var, format = "matrix")
    r_eff  <- relative_eff(exp(ll_arr - max(ll_arr)))
    list(waic = waic(ll_mat), loo = loo(ll_arr, r_eff = r_eff))
  }
  ic <- list(
    Y  = compute_ic(fit, "log_lik_Y"),
    Z  = compute_ic(fit, "log_lik_Z"),
    YZ = compute_ic(fit, "log_lik_YZ")
  )
  
  # Pareto k
  cat("\n--- LOO PARETO-K DIAGNOSTICS ---\n")
  
  k_values <- loo::pareto_k_values(ic$YZ$loo)
  
  cat("Maximum Pareto k:", max(k_values, na.rm = TRUE), "\n")
  cat("Number of observations with k > 0.7:",
      sum(k_values > 0.7, na.rm = TRUE), "\n")
  cat("Number of observations with k > 1:",
      sum(k_values > 1, na.rm = TRUE), "\n")
  
  cat("\nPareto k distribution:\n")
  print(summary(k_values))
  
  # Predictions (train and test), model-specific s_re from meta
  pred_model <- cmdstan_model(pred_file)
  csv_pred <- file.path(out_dir, "csv_pred")
  dir.create(csv_pred, showWarnings = FALSE)
  
  pred_extra <- list(
    N = N,
    K = K,
    s_re = stan_data$s_re  # model-specific
  )
  
  gq_train <- pred_model$generate_quantities(
    fitted_params = fit,
    data = c(list(N_test = N, p = p, X_test = X_train), pred_extra),
    seed = 1234, output_dir = csv_pred
  )
  
  gq_test <- pred_model$generate_quantities(
    fitted_params = fit,
    data = c(list(N_test = nrow(X_test), p = p, X_test = X_test), pred_extra),
    seed = 5678, output_dir = csv_pred
  )
  
  # Classification evaluation (Y)
  prob_train <- colMeans(gq_train$draws("Y_prob", format = "matrix"))
  threshold  <- coords(roc(Y_train, prob_train, quiet = TRUE), "best",
                       best.method = "youden", ret = "threshold")[[1]]
  prob_test <- colMeans(gq_test$draws("Y_prob", format = "matrix"))
  roc_test  <- roc(Y_test, prob_test, quiet = TRUE)
  
  eval <- list(
    gq_test          = gq_test,
    youden_thresh    = threshold,
    auc              = as.numeric(auc(roc_test)),
    auc_ci           = as.numeric(ci.auc(roc_test)),
    acc_05           = mean(as.integer(prob_test > 0.5) == Y_test),
    acc_youden       = mean(as.integer(prob_test > threshold) == Y_test),
    confusion_05     = table(Observed = Y_test, Predicted = as.integer(prob_test >= 0.5)),
    confusion_youden = table(Observed = Y_test, Predicted = as.integer(prob_test >= threshold))
  )
  
  results <- list()
  results[[model_name]] <- list(
    fit_diag = list(fit = fit, summary = s, bad_rhat = bad_rhat,
                    sampling_diag = sampling_diag, ic = ic),
    eval = eval
  )
  
  all_results[[model_name]] <- results[[model_name]]
  
  results_light <- results
  results_light[[model_name]]$fit_diag$fit <- NULL
  saveRDS(results_light, file.path(out_dir, "results_light.RDS"))
  
  # Z matrix extraction helper
  extract_var_matrix <- function(draws, var, n_vars = 4)
    sapply(1:n_vars, function(k) {
      cols <- grep(paste0("^", var, "\\[[0-9]+,", k, "\\]$"), colnames(draws))
      idx <- as.integer(sub(paste0("^", var, "\\[([0-9]+),.*"), "\\1", colnames(draws)[cols]))
      colMeans(draws[, cols[order(idx)], drop = FALSE])
    })
  
  fixed_regex <- "^(B0\\[|B\\[|gamma0$|gamma_slopes\\[)"
  
  r   <- results[[model_name]]$fit_diag
  ic  <- r$ic
  sdg <- r$sampling_diag
  fixed <- r$summary[grepl(fixed_regex, r$summary$variable), ]
  k_bad <- function(l) sum(loo::pareto_k_values(l) > 0.7)
  
  summary_row <- data.frame(
    model                = model_name,
    waic_Y               = ic$Y$waic$estimates["waic", "Estimate"],
    waic_Z               = ic$Z$waic$estimates["waic", "Estimate"],
    waic_YZ              = ic$YZ$waic$estimates["waic", "Estimate"],
    p_waic_Y             = ic$Y$waic$estimates["p_waic", "Estimate"],
    p_waic_Z             = ic$Z$waic$estimates["p_waic", "Estimate"],
    p_waic_YZ            = ic$YZ$waic$estimates["p_waic", "Estimate"],
    elpd_Y               = ic$Y$loo$estimates["elpd_loo", "Estimate"],
    elpd_Y_se            = ic$Y$loo$estimates["elpd_loo", "SE"],
    elpd_Z               = ic$Z$loo$estimates["elpd_loo", "Estimate"],
    elpd_Z_se            = ic$Z$loo$estimates["elpd_loo", "SE"],
    elpd_YZ              = ic$YZ$loo$estimates["elpd_loo", "Estimate"],
    elpd_YZ_se           = ic$YZ$loo$estimates["elpd_loo", "SE"],
    pareto_k_bad_YZ      = k_bad(ic$YZ$loo),
    n_bad_rhat           = nrow(r$bad_rhat),
    min_ess_bulk         = min(fixed$ess_bulk, na.rm = TRUE),
    min_ess_tail         = min(fixed$ess_tail, na.rm = TRUE),
    divergences          = sdg$n_divergent,
    max_treedepth_hits   = sdg$n_max_treedepth,
    mean_treedepth       = sdg$mean_treedepth,
    auc_test             = results[[model_name]]$eval$auc,
    auc_ci_low           = results[[model_name]]$eval$auc_ci[1],
    auc_ci_high          = results[[model_name]]$eval$auc_ci[3],
    acc_05               = results[[model_name]]$eval$acc_05,
    acc_youden           = results[[model_name]]$eval$acc_youden
  )
  
  all_summaries[[model_name]] <- summary_row
  write.csv(summary_row, file.path(out_dir, "summary_table.csv"), row.names = FALSE)
  
  # DP and clusters
  cat("\nDP hyperparameters and number of occupied clusters\n")
  print(fit$summary(variables = c("nu_dp", "lambda", "n_clusters"))[,
                                                                    c("variable", "mean", "median", "sd", "q5", "q95", "rhat", "ess_bulk")], row.names = FALSE)
  
  nc_df <- as.data.frame(fit$draws("n_clusters", format = "df"))
  nc <- nc_df$n_clusters
  nc_table <- data.frame(table(n_clusters = factor(nc, levels = sort(unique(nc)))))
  colnames(nc_table) <- c("n_clusters", "n_draws")
  nc_table$prob <- nc_table$n_draws / length(nc)
  print(nc_table, row.names = FALSE)
  
  # Z test performance
  Z_pred_draws <- gq_test$draws("Z_pred", format = "matrix")
  Z_hat <- extract_var_matrix(Z_pred_draws, "Z_pred")
  colnames(Z_hat) <- Z_names
  
  metrics_test <- sapply(1:4, function(k) {
    err <- Z_test[, k] - Z_hat[, k]
    c(RMSE = sqrt(mean(err^2)), MAE = mean(abs(err)),
      R2 = 1 - sum(err^2) / sum((Z_test[, k] - mean(Z_test[, k]))^2))
  })
  colnames(metrics_test) <- Z_names
  cat("\nZ test metrics\n"); print(metrics_test)
  
  # Posterior clustering (SALSO)
  z_mat <- as.matrix(fit$draws("z", format = "matrix"))
  PSM <- psm(z_mat)
  rownames(PSM) <- colnames(PSM) <- id_train
  
  cluster_binder <- salso(PSM, loss = "binder.psm")
  cluster_vi <- salso(z_mat, loss = "VI")
  
  cat("\nTraining patients per cluster (Binder):", length(unique(cluster_binder)), "\n")
  
  saveRDS(list(cluster_binder = cluster_binder, cluster_vi = cluster_vi),
          file.path(out_dir, "re_and_clusters.RDS"))
  
  if (model_name == "joint_model_DP_LIO_RE_1234") {
    
    s <- fit$summary()
    s <- s[grepl("^(B0\\[|B\\[|gamma0$|gamma_slopes\\[)", s$variable), ]
    print(s[s$q5 > 0 | s$q95 < 0, ])
    
    # Classification on test set
    pred05 <- as.integer(prob_test >= 0.5)
    predY <- as.integer(prob_test >= threshold)
    
    cat("\nClassification: test set\n")
    print(data.frame(
      AUC = eval$auc, AUC_CI_low = eval$auc_ci[1],
      AUC_CI_high = eval$auc_ci[3],
      Accuracy_05 = mean(pred05 == Y_test),
      Accuracy_Youden = mean(predY == Y_test),
      Youden_threshold = threshold
    ))
    cat("\nConfusion matrix (threshold 0.5):\n")
    print(table(Observed = factor(Y_test, levels = 0:1),
                Predicted = factor(pred05, levels = 0:1)))
    cat("\nConfusion matrix (Youden threshold):\n")
    print(table(Observed = factor(Y_test, levels = 0:1),
                Predicted = factor(predY, levels = 0:1)))
    
    # Invasive variables on test set
    Z_draws <- gq_test$draws("Z_pred", format = "matrix")
    Z_hat <- extract_var_matrix(Z_draws, "Z_pred")
    colnames(Z_hat) <- Z_names
    
    invasive_metrics <- t(sapply(1:4, function(k) {
      e <- Z_test[, k] - Z_hat[, k]
      c(RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)),
        R2 = 1 - sum(e^2) / sum((Z_test[, k] - mean(Z_test[, k]))^2))
    }))
    rownames(invasive_metrics) <- Z_names
    cat("\nInvasive variables: test set\n")
    print(round(invasive_metrics, 3))
    
    # Errors in original units (posterior median as point prediction), 
    # width and coverage of the 90% predictive interval, baseline errors; 
    # agreement with clinical thresholds for PAWP and PVR (sensitivity, 
    # specificity, AUC of the posterior probability of exceeding the threshold)
    
    # Training standardization parameters
    Z_center <- meta$Z_center
    Z_scale  <- meta$Z_scale
    
    # Posterior predictive draws
    Z_draws <- gq_test$draws("Z_pred", format = "matrix")
    
    # Results containers
    original_rows <- list()
    clinical_rows <- list()
    original_long <- list()
    
    for (k in 1:4) {
      
      v <- Z_names[k]
      
      # Draws, original scale
      dr <- to_orig(
        draws_k(Z_draws, "Z_pred", k),
        k, Z_center, Z_scale
      )
      
      # Observed, original scale
      obs <- to_orig(
        Z_test[, k],
        k, Z_center, Z_scale
      )
      
      # Point predictions and 90% intervals
      hat <- apply(dr, 2, median)
      lo  <- apply(dr, 2, quantile, 0.05)
      hi  <- apply(dr, 2, quantile, 0.95)
      
      # Baseline: training mean
      base <- to_orig(0, k, Z_center, Z_scale)
      
      # Metrics
      original_rows[[v]] <- data.frame(
        Variable = v,
        Unit = unname(units[v]),
        RMSE = sqrt(mean((obs - hat)^2)),
        MAE = mean(abs(obs - hat)),
        RMSE_baseline = sqrt(mean((obs - base)^2)),
        MAE_baseline = mean(abs(obs - base)),
        SD_obs_test = sd(obs),
        Width90 = mean(hi - lo),
        Coverage90 = mean(obs >= lo & obs <= hi)
      )
      
      original_long[[v]] <- data.frame(
        Variable = paste0(v, " (", units[v], ")"),
        obs = obs,
        hat = hat,
        lo = lo,
        hi = hi
      )
      
      # Threshold agreement: PAWP and PVR
      thr <- c(
        ex_mPAWP = pawp_thr,
        ex_PVR = pvr_thr
      )[v]
      
      if (!is.na(thr)) {
        
        obs_pos <- obs >= thr
        hat_pos <- hat >= thr
        
        # P(value >= threshold)
        p_pos <- colMeans(dr >= thr)
        
        tb <- table(
          factor(obs_pos, levels = c(FALSE, TRUE)),
          factor(hat_pos, levels = c(FALSE, TRUE))
        )
        
        auc_p <- tryCatch(
          as.numeric(
            pROC::auc(
              pROC::roc(
                obs_pos, p_pos,
                levels = c(FALSE, TRUE),
                direction = "<",
                quiet = TRUE
              )
            )
          ),
          error = function(e) NA_real_
        )
        
        clinical_rows[[v]] <- data.frame(
          Variable = v,
          Threshold = unname(thr),
          N_obs_above = sum(obs_pos),
          N_pred_above = sum(hat_pos),
          N_same_side = sum(obs_pos == hat_pos),
          N = length(obs),
          Sensitivity = if (sum(tb[2, ]) > 0)
            tb[2, 2] / sum(tb[2, ]) else NA_real_,
          Specificity = if (sum(tb[1, ]) > 0)
            tb[1, 1] / sum(tb[1, ]) else NA_real_,
          AUC_prob = auc_p
        )
      }
    }
    
    # Combine
    original_table <- do.call(rbind, original_rows)
    clinical_table <- do.call(rbind, clinical_rows)
    
    cat("\n Reconstruction on the original scale\n")
    
    cat("\nTest performance: original units\n")
    print(original_table[, c(
      "Variable",
      "RMSE",
      "MAE",
      "Coverage90"
    )], digits = 3, row.names = FALSE)
    
    cat("\nAgreement with clinical threshold\n")
    print(clinical_table, digits = 3, row.names = FALSE)
    
    # Save tables
    write.csv(
      original_table,
      file.path(out_dir, "reconstruction_original_scale.csv"),
      row.names = FALSE
    )
    
    write.csv(
      clinical_table,
      file.path(out_dir, "clinical_thresholds.csv"),
      row.names = FALSE
    )
    
    # Predicted vs observed plot (original clinical scale)
    plot_data <- do.call(rbind, original_long)
    
    thr_df <- data.frame(
      Variable = c(
        "ex_mPAWP (mmHg)",
        "ex_PVR (mmHg*min/L)"
      ),
      thr = c(pawp_thr, pvr_thr)
    )
    
    p_original <- ggplot(plot_data, aes(x = obs, y = hat)) +
      geom_abline(
        slope = 1, intercept = 0,
        colour = "grey50"
      ) +
      geom_pointrange(
        aes(ymin = lo, ymax = hi),
        size = 0.3
      ) +
      geom_hline(
        data = thr_df,
        aes(yintercept = thr),
        inherit.aes = FALSE,
        linetype = "dashed",
        colour = "red"
      ) +
      geom_vline(
        data = thr_df,
        aes(xintercept = thr),
        inherit.aes = FALSE,
        linetype = "dashed",
        colour = "red"
      ) +
      facet_wrap(~Variable, scales = "free") +
      labs(
        x = "Observed",
        y = "Predicted (median, 90% predictive interval)",
        title = "Test set: Model with random intercepts 1, 2, 3, 4"
      ) +
      theme_bw(base_size = 12)
    
    ggsave(
      file.path(out_dir, "pred_vs_obs_original_scale.png"),
      p_original,
      width = 8,
      height = 6,
      dpi = 300,
      bg = "white"
    )
    
    # Occupied clusters per iteration
    z_draws <- fit$draws("z", format = "matrix")
    n_occ <- apply(z_draws, 1, function(z) length(unique(z)))
    
    cat("\nOccupied clusters per iteration\n")
    print(table(n_occ))
    cat("Mean:", mean(n_occ), "| Median:", median(n_occ),
        "| Range:", range(n_occ), "\n")
    
    cat("\nPosterior probabilities of number of clusters\n")
    
    cluster_prob <- prop.table(table(n_occ))
    
    print(data.frame(
      n_clusters = as.integer(names(cluster_prob)),
      posterior_probability = as.numeric(cluster_prob)
    ), row.names = FALSE)
    
    cat("\n95% posterior interval for occupied clusters:\n")
    print(quantile(n_occ, c(0.025, 0.5, 0.975)))
    
    # Binder and VI clustering
    PSM <- psm(z_draws)
    clusters <- list(
      Binder = salso(PSM, loss = "binder.psm"),
      VI = salso(z_draws, loss = "VI")
    )
    
    # Training invasive variables
    # Inverse standardization
    Z_train_original <- sweep(
      sweep(as.matrix(Z_train), 2, meta$Z_scale, "*"),
      2, meta$Z_center, "+"
    )
    
    colnames(Z_train_original) <- Z_names
    
    # Inverse transformations
    for (j in seq_along(Z_names)) {
      
      if (Z_names[j] %in% c("ex_mPAWP", "ex_mRAP")) {
        Z_train_original[, j] <- Z_train_original[, j]^2
        
      } else if (Z_names[j] %in% c("ex_CO", "ex_PVR")) {
        Z_train_original[, j] <- exp(Z_train_original[, j])
      }
    }
    
    Z_train_df <- as.data.frame(Z_train_original)
    
    # Training non-invasive variables
    # Inverse standardization (SEX and AF already on original scale)
    
    X_train_original <- as.matrix(X_train)
    
    X_center <- meta$X_center[covariate_names]
    X_scale  <- meta$X_scale[covariate_names]
    
    scaled_idx <- !is.na(X_center) & !is.na(X_scale)
    
    X_train_original[, scaled_idx] <- sweep(
      sweep(
        X_train_original[, scaled_idx, drop = FALSE],
        2, X_scale[scaled_idx], "*"
      ),
      2, X_center[scaled_idx], "+"
    )
    
    colnames(X_train_original) <- covariate_names
    
    X_train_df <- as.data.frame(X_train_original)
    
    for (method in names(clusters)) {
      
      cl <- as.integer(clusters[[method]])
      
      cat("\n", method, "Clustering\n")
      
      cat("Number of clusters:", length(unique(cl)), "\n")
      
      # Patient assignments
      patient_assignments <- data.frame(
        Patient_ID = id_train,
        Cluster = cl
      )
      
      for (k in sort(unique(cl))) {
        
        patients_k <- patient_assignments$Patient_ID[
          patient_assignments$Cluster == k
        ]
        
        cat("\nCluster", k, "- Number of patients:", length(patients_k), "\n")
        cat("Patient IDs:\n")
        print(patients_k)
      }
      
      # Cluster sizes
      cluster_sizes <- as.data.frame(table(Cluster = cl))
      cluster_sizes$Cluster <- as.integer(as.character(cluster_sizes$Cluster))
      colnames(cluster_sizes)[2] <- "N_patients"
      
      # HFpEF by cluster
      cluster_hfpef <- aggregate(
        Y_train,
        by = list(Cluster = cl),
        FUN = function(x) sum(x == 1)
      )
      
      cluster_no_hfpef <- aggregate(
        Y_train,
        by = list(Cluster = cl),
        FUN = function(x) sum(x == 0)
      )
      
      cluster_summary <- data.frame(
        Cluster = cluster_sizes$Cluster,
        N_patients = cluster_sizes$N_patients,
        HFpEF_1 = cluster_hfpef$x[
          match(cluster_sizes$Cluster, cluster_hfpef$Cluster)
        ],
        HFpEF_0 = cluster_no_hfpef$x[
          match(cluster_sizes$Cluster, cluster_no_hfpef$Cluster)
        ]
      )
      
      cat("\nHFpEF distribution by cluster\n")
      print(cluster_summary, row.names = FALSE)

      # Mean invasive variables by cluster
      cluster_data <- cbind(
        Cluster = cl,
        Z_train_df
      )
      
      cluster_means <- aggregate(
        . ~ Cluster,
        data = cluster_data,
        FUN = mean
      )
      
      cluster_means$N_patients <- cluster_sizes$N_patients[
        match(cluster_means$Cluster, cluster_sizes$Cluster)
      ]
      
      cluster_means <- cluster_means[
        , c("Cluster", "N_patients", Z_names)
      ]
      
      cat("\nMean invasive variables by cluster\n")
      cat("(Original clinical scale)\n")
      print(round(cluster_means, 3), row.names = FALSE)
      
      # Mean non-invasive variables by cluster
      cluster_data_X <- cbind(
        Cluster = cl,
        X_train_df
      )
      
      cluster_means_X <- aggregate(
        . ~ Cluster,
        data = cluster_data_X,
        FUN = mean
      )
      
      cluster_means_X$N_patients <- cluster_sizes$N_patients[
        match(cluster_means_X$Cluster, cluster_sizes$Cluster)
      ]
      
      cluster_means_X <- cluster_means_X[
        , c("Cluster", "N_patients", covariate_names)
      ]
      
      cat("\nMean non-invasive variables by cluster\n")
      cat("(Original scale)\n")
      print(round(cluster_means_X, 3), row.names = FALSE)
    }
  }
  
  cat("Completed processing for:", model_name, "\n\n")
}

# Final model comparison table
if (length(all_summaries) > 0) {
  final_summary_table <- do.call(rbind, all_summaries)
  cat("\nFinal comparison across models\n")
  print(final_summary_table[, c("model", "waic_YZ", "elpd_YZ", "auc_test", "acc_youden", "divergences")])
  write.csv(final_summary_table, "final_comparison_summary_table.csv", row.names = FALSE)
}