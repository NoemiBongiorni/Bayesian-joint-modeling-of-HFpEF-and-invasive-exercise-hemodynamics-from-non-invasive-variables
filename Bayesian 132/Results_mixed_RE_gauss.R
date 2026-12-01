# Purpose: evaluate and compare the models fitted with all non-empty subsets
# of random intercepts on the five components (1-4 = ex_mPAWP, ex_mRAP,
# ex_CO, ex_PVR; 5 = Y), using information criteria, predictive performance
# on the test set and the posterior of the random-intercept scales (tau_re).
#
# Main steps:
#   1. Load data/metadata and the prediction Stan model.
#   2. For each model (cached in analysis_results.RDS): MCMC diagnostics,
#      WAIC and PSIS-LOO for Y|Z, Z and (Y,Z), posterior predictions on
#      train and test, classification metrics (AUC, Youden threshold,
#      accuracy) and error metrics/coverage for Z.
#   3. Comparison table with differences in elpd versus the full model
#      (all five random intercepts), reliability flag and noise floor.
#   4. Paired marginal effect of each random intercept.
#   5. loo_compare on the joint log-likelihood.
#
# Input:  saved_results_subset_re/ (data_and_meta.RDS, re_*/fit.RDS,
#         re_*/parameter_summary.csv), pred_model_noshrink_random_gauss.stan
# Output: analysis_results.RDS (per model), model_comparison.csv,
#         tau_re_posterior.csv, paired_effects.csv, marginal_effects.csv
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)
library(loo)
library(pROC)

# Settings
base_dir  <- "saved_results_subset_re"
pred_file <- "pred_model_noshrink_random_gauss.stan"
CACHE_VERSION <- "subset_re_no_empty_v1"

meta <- readRDS(file.path(base_dir, "data_and_meta.RDS"))
X_train <- meta$X_train; X_test <- meta$X_test
Z_train <- meta$Z_train; Z_test <- meta$Z_test
Y_train <- meta$Y_train; Y_test <- meta$Y_test

stopifnot(
  !is.null(Z_train), !is.null(Z_test),
  nrow(Z_train) == nrow(X_train), nrow(Z_test) == nrow(X_test),
  file.exists(pred_file)
)

# Names of the invasive variables, in the order of the columns of Z
Z_names <- colnames(Z_train)

pred_model <- cmdstan_model(pred_file)
csv_pred <- file.path(base_dir, "csv_pred")
dir.create(csv_pred, showWarnings = FALSE, recursive = TRUE)

# Helper functions
get_re_idx <- function(model_name) {
  if (!grepl("^re_[1-5](_[1-5])*$", model_name))
    stop("Unexpected model name: ", model_name)
  idx <- as.integer(strsplit(sub("^re_", "", model_name), "_")[[1]])
  if (anyDuplicated(idx)) stop("Duplicate indices in: ", model_name)
  sort(idx)
}

compute_ic <- function(fit, variable) {
  d <- fit$draws(variable, format = "array")
  ll_array <- array(as.numeric(d), dim = dim(d))
  ll_matrix <- matrix(ll_array, nrow = dim(d)[1] * dim(d)[2], ncol = dim(d)[3])
  max_ll <- apply(ll_array, 3, max)
  lik <- exp(sweep(ll_array, 3, max_ll, "-"))
  list(
    waic = waic(ll_matrix),
    loo  = loo(ll_array, r_eff = relative_eff(lik))
  )
}

col_matrix <- function(v, n) matrix(v, nrow = n, ncol = 4)

# Paired pointwise elpd difference (sum and SE)
elpd_diff <- function(loo_m, loo_ref) {
  d <- loo_m$pointwise[, "elpd_loo"] - loo_ref$pointwise[, "elpd_loo"]
  c(diff = sum(d), se = sqrt(length(d) * var(d)))
}

n_bad_k <- function(l) sum(pareto_k_values(l) > 0.7)
ratio   <- function(d, se) unname(ifelse(se > 0, d / se, NA_real_))

# Evaluate one model function
evaluate_model <- function(model_name) {
  
  cat("\nModel:", model_name, "\n")
  model_dir <- file.path(base_dir, model_name)
  out_path  <- file.path(model_dir, "analysis_results.RDS")
  
  if (file.exists(out_path)) {
    old <- readRDS(out_path)
    if (identical(old$version, CACHE_VERSION)) {
      cat("Already analysed, loading\n")
      return(old)
    }
    cat("Stale cache, recomputing\n")
  }
  
  fit_path <- file.path(model_dir, "fit.RDS")
  if (!file.exists(fit_path)) stop("Fit not found: ", fit_path)
  fit <- readRDS(fit_path)
  
  re_idx <- get_re_idx(model_name)
  M <- length(re_idx)
  re_arg <- as.array(as.integer(re_idx))
  
  # MCMC diagnostics
  pars <- c("B0", "B", "Sigma", "gamma0", "gamma", "tau_gamma", "c2_gamma")
  pars <- c(pars, "tau_re")
  s <- fit$summary(variables = pars)
  
  diag_sum <- fit$diagnostic_summary(quiet = TRUE)
  sdiag <- fit$sampler_diagnostics(format = "df")
  sampling_diag <- list(
    n_divergent = sum(diag_sum$num_divergent),
    n_max_treedepth = sum(diag_sum$num_max_treedepth),
    mean_treedepth = mean(sdiag$treedepth__),
    min_ebfmi = min(diag_sum$ebfmi),
    n_bad_rhat = sum(!is.na(s$rhat) & s$rhat > 1.01),
    min_ess_bulk = min(s$ess_bulk, na.rm = TRUE)
  )
  
  # WAIC and PSIS-LOO for Y given Z (log_lik_Y_cond), Z (log_lik_Z) and the joint (Y,Z) 
  # (log_lik_YZ); random effects marginalized
  ic <- list(
    Y  = compute_ic(fit, "log_lik_Y_cond"),   # Y | Z observed
    Z  = compute_ic(fit, "log_lik_Z"),
    YZ = compute_ic(fit, "log_lik_YZ")
  )
  
  # Posterior predictions
  train_dir <- file.path(csv_pred, model_name, "train")
  test_dir  <- file.path(csv_pred, model_name, "test")
  dir.create(train_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(test_dir,  showWarnings = FALSE, recursive = TRUE)
  
  gq_train <- pred_model$generate_quantities(
    fitted_params = fit,
    data = list(N = nrow(X_train), N_test = nrow(X_train), p = ncol(X_train),
                X_test = X_train, M = M, re_idx = re_arg),
    seed = 1234, output_dir = train_dir
  )
  gq_test <- pred_model$generate_quantities(
    fitted_params = fit,
    data = list(N = nrow(X_train), N_test = nrow(X_test), p = ncol(X_test),
                X_test = X_test, M = M, re_idx = re_arg),
    seed = 5678, output_dir = test_dir
  )
  
  # Classification
  prob_train <- colMeans(gq_train$draws("Y_prob", format = "matrix"))
  prob_test  <- colMeans(gq_test$draws("Y_prob",  format = "matrix"))
  
  roc_train <- roc(Y_train, prob_train, levels = c(0, 1), direction = "<", quiet = TRUE)
  threshold <- coords(roc_train, x = "best", best.method = "youden",
                      ret = "threshold")$threshold[1]
  
  roc_test <- roc(Y_test, prob_test, levels = c(0, 1), direction = "<", quiet = TRUE)
  auc_ci <- as.numeric(ci.auc(roc_test))
  
  pred05 <- as.integer(prob_test > 0.5)
  predY  <- as.integer(prob_test > threshold)
  
  eval <- list(
    auc = as.numeric(auc(roc_test)),
    auc_ci = auc_ci,
    youden_thresh = threshold,
    acc_05 = mean(pred05 == Y_test),
    acc_youden = mean(predY == Y_test),
    confusion_05 = table(Observed = factor(Y_test, 0:1), Predicted = factor(pred05, 0:1)),
    confusion_youden = table(Observed = factor(Y_test, 0:1), Predicted = factor(predY, 0:1)),
    prob_train = prob_train,
    prob_test = prob_test
  )
  
  # Continuous outcomes
  n_te <- nrow(Z_test)
  Zd <- gq_test$draws("Z_pred", format = "matrix")
  
  Z_hat <- col_matrix(colMeans(Zd), n_te)
  lower <- col_matrix(apply(Zd, 2, quantile, probs = 0.05), n_te)
  upper <- col_matrix(apply(Zd, 2, quantile, probs = 0.95), n_te)
  colnames(Z_hat) <- Z_names
  
  metrics_Z <- sapply(seq_len(ncol(Z_test)), function(k) {
    r <- Z_test[, k] - Z_hat[, k]
    c(RMSE = sqrt(mean(r^2)),
      MAE  = mean(abs(r)),
      R2   = 1 - sum(r^2) / sum((Z_test[, k] - mean(Z_test[, k]))^2))
  })
  colnames(metrics_Z) <- Z_names
  
  baseline_rmse <- sapply(seq_len(ncol(Z_test)), function(k)
    sqrt(mean((Z_test[, k] - mean(Z_train[, k]))^2)))
  names(baseline_rmse) <- Z_names
  
  coverage_Z <- sapply(seq_len(ncol(Z_test)), function(k)
    mean(Z_test[, k] >= lower[, k] & Z_test[, k] <= upper[, k]))
  names(coverage_Z) <- Z_names
  
  # Compact results
  result <- list(
    version = CACHE_VERSION,
    model_name = model_name, re_idx = re_idx, M = M,
    sampling_diag = sampling_diag, ic = ic, eval = eval,
    metrics_Z = metrics_Z, baseline_rmse = baseline_rmse,
    coverage_Z = coverage_Z, Z_hat = Z_hat
  )
  saveRDS(result, out_path)
  
  cat("AUC test:", round(eval$auc, 3),
      "| elpd_YZ:", round(ic$YZ$loo$estimates["elpd_loo", "Estimate"], 2),
      "| div:", sampling_diag$n_divergent, "\n")
  
  rm(fit, gq_train, gq_test, Zd)
  invisible(gc())
  result
}

# List the model folders (31 expected) and analyse each one
model_dirs <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)
model_dirs <- model_dirs[grepl("^re_[1-5](_[1-5])*$", model_dirs)]

stopifnot(length(model_dirs) == 31)

results <- setNames(vector("list", length(model_dirs)), model_dirs)
for (nm in model_dirs) results[[nm]] <- evaluate_model(nm)

# Reference model: all five random intercepts (the most flexible); 
# differences in elpd are computed against it
ref_name <- "re_1_2_3_4_5"

# Information criteria of the reference model 
ref_ic <- results[[ref_name]]$ic

# tau_re posterior
tau_long <- do.call(rbind, lapply(names(results), function(nm) {
  r <- results[[nm]]
  s <- read.csv(file.path(base_dir, nm, "parameter_summary.csv"))
  s <- s[grepl("^tau_re\\[", s$variable), ]
  s <- s[order(as.integer(sub("^tau_re\\[(\\d+)\\]$", "\\1", s$variable))), ]
  stopifnot(nrow(s) == r$M)
  data.frame(model = nm, re = r$re_idx,
             tau_median = s$median, tau_q5 = s$q5, tau_q95 = s$q95,
             rhat = s$rhat, ess_bulk = s$ess_bulk,
             row.names = NULL, stringsAsFactors = FALSE)
}))
write.csv(tau_long, file.path(base_dir, "tau_re_posterior.csv"), row.names = FALSE)

# Main comparison table (one row per model)
summary_table <- do.call(rbind, lapply(names(results), function(nm) {
  r <- results[[nm]]; ic <- r$ic; sdg <- r$sampling_diag
  dY  <- elpd_diff(ic$Y$loo,  ref_ic$Y$loo)
  dZ  <- elpd_diff(ic$Z$loo,  ref_ic$Z$loo)
  dYZ <- elpd_diff(ic$YZ$loo, ref_ic$YZ$loo)
  
  data.frame(
    model = nm,
    n_random_intercepts = r$M,
    random_intercepts = paste(r$re_idx, collapse = ","),
    re1 = as.integer(1 %in% r$re_idx),
    re2 = as.integer(2 %in% r$re_idx),
    re3 = as.integer(3 %in% r$re_idx),
    re4 = as.integer(4 %in% r$re_idx),
    re5 = as.integer(5 %in% r$re_idx),
    
    elpd_Z  = ic$Z$loo$estimates["elpd_loo", "Estimate"],
    elpd_Y  = ic$Y$loo$estimates["elpd_loo", "Estimate"],
    elpd_YZ = ic$YZ$loo$estimates["elpd_loo", "Estimate"],
    waic_YZ = ic$YZ$waic$estimates["waic", "Estimate"],
    
    d_elpd_Z  = unname(dZ["diff"]),  se_d_Z  = unname(dZ["se"]),
    d_elpd_Y  = unname(dY["diff"]),  se_d_Y  = unname(dY["se"]),
    d_elpd_YZ = unname(dYZ["diff"]), se_d_YZ = unname(dYZ["se"]),
    z_d_Z  = ratio(dZ["diff"],  dZ["se"]),
    z_d_Y  = ratio(dY["diff"],  dY["se"]),
    z_d_YZ = ratio(dYZ["diff"], dYZ["se"]),
    
    p_loo_Z  = ic$Z$loo$estimates["p_loo", "Estimate"],
    p_loo_Y  = ic$Y$loo$estimates["p_loo", "Estimate"],
    p_loo_YZ = ic$YZ$loo$estimates["p_loo", "Estimate"],
    k_bad_Z  = n_bad_k(ic$Z$loo),
    k_bad_Y  = n_bad_k(ic$Y$loo),
    k_bad_YZ = n_bad_k(ic$YZ$loo),
    
    n_bad_rhat = sdg$n_bad_rhat,
    min_ess_bulk = sdg$min_ess_bulk,
    divergences = sdg$n_divergent,
    max_treedepth_hits = sdg$n_max_treedepth,
    mean_treedepth = sdg$mean_treedepth,
    min_ebfmi = sdg$min_ebfmi,
    
    auc_test = r$eval$auc,
    auc_ci_low = r$eval$auc_ci[1],
    auc_ci_high = r$eval$auc_ci[3],
    acc_05 = r$eval$acc_05,
    acc_youden = r$eval$acc_youden,
    RMSE_mPAWP = unname(r$metrics_Z["RMSE", "ex_mPAWP"]),
    RMSE_mRAP  = unname(r$metrics_Z["RMSE", "ex_mRAP"]),
    RMSE_CO    = unname(r$metrics_Z["RMSE", "ex_CO"]),
    RMSE_PVR   = unname(r$metrics_Z["RMSE", "ex_PVR"]),
    cov90_mPAWP = unname(r$coverage_Z["ex_mPAWP"]),
    cov90_mRAP  = unname(r$coverage_Z["ex_mRAP"]),
    cov90_CO    = unname(r$coverage_Z["ex_CO"]),
    cov90_PVR   = unname(r$coverage_Z["ex_PVR"]),
    
    row.names = NULL, stringsAsFactors = FALSE
  )
}))

# Posterior median of tau_re for each intercept (NA if not in the model)
for (k in 1:5) {
  summary_table[[paste0("tau_med_re", k)]] <- vapply(summary_table$model, function(nm) {
    v <- tau_long$tau_median[tau_long$model == nm & tau_long$re == k]
    if (length(v) == 0) NA_real_ else v
  }, numeric(1), USE.NAMES = FALSE)
}

# Reliability flag
summary_table$reliable <-
  summary_table$divergences == 0 &
  summary_table$min_ebfmi > 0.3 &
  summary_table$n_bad_rhat == 0 &
  summary_table$k_bad_Z == 0 &
  summary_table$k_bad_Y == 0 &
  summary_table$k_bad_YZ == 0

# Noise floor: elpd_Z should not depend on re5, elpd_Y should not depend on re1-4,
# so any spread there is pure MCMC/LOO noise.
keyZ <- vapply(summary_table$model, function(nm) {
  i <- results[[nm]]$re_idx
  paste(i[i <= 4], collapse = ",")
}, character(1), USE.NAMES = FALSE)
noise_Z <- max(tapply(summary_table$elpd_Z, keyZ, function(x) diff(range(x))))
noise_Y <- max(tapply(summary_table$elpd_Y, summary_table$re5, function(x) diff(range(x))))
summary_table$noise_Z <- noise_Z
summary_table$noise_Y <- noise_Y

summary_table <- summary_table[order(summary_table$n_random_intercepts,
                                     summary_table$random_intercepts), ]
write.csv(summary_table, file.path(base_dir, "model_comparison.csv"), row.names = FALSE)


# Marginal effect of each intercept (paired: model with k vs same without k)
# k = 1..4 -> elpd_Z ; k = 5 -> elpd_Y
# Model name from a vector of indices
pair_name <- function(idx) {
  paste0("re_", paste(idx, collapse = "_"))
}

# For each intercept k, compare each model containing k with the same model without k 
# (paired elpd difference on the relevant part: Z for k = 1-4, Y for k = 5)
pairs_all <- do.call(rbind, lapply(1:5, function(k) {
  
  with_k <- names(results)[vapply(
    results,
    function(r) k %in% r$re_idx,
    logical(1)
  )]
  
  do.call(rbind, lapply(with_k, function(nm) {
    
    idx <- results[[nm]]$re_idx
    idx_without_k <- setdiff(idx, k)
    
    # Skip comparisons requiring the empty model
    if (length(idx_without_k) == 0) return(NULL)
    
    nm0 <- pair_name(idx_without_k)
    
    part <- if (k <= 4) "Z" else "Y"
    
    d <- elpd_diff(
      results[[nm]]$ic[[part]]$loo,
      results[[nm0]]$ic[[part]]$loo
    )
    
    data.frame(
      re = k,
      part = part,
      model_with = nm,
      model_without = nm0,
      d_elpd = unname(d["diff"]),
      se = unname(d["se"]),
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }))
}))

write.csv(pairs_all, file.path(base_dir, "paired_effects.csv"), row.names = FALSE)

marg <- do.call(rbind, lapply(split(pairs_all, pairs_all$re), function(d) {
  data.frame(re = d$re[1], part = d$part[1], n_pairs = nrow(d),
             mean_d_elpd = mean(d$d_elpd), min_d_elpd = min(d$d_elpd),
             max_d_elpd = max(d$d_elpd), mean_se = mean(d$se),
             n_pairs_over_2se = sum(d$d_elpd > 2 * d$se),
             row.names = NULL)
}))
write.csv(marg, file.path(base_dir, "marginal_effects.csv"), row.names = FALSE)

# Printing
cat("\n==== Noise floor (pure MCMC/LOO noise) ====\n")
cat("elpd_Z spread across re5 toggle:", round(noise_Z, 3), "\n")
cat("elpd_Y spread across re1-4 toggles:", round(noise_Y, 3), "\n")

# Main comparison: differences vs full model
cat("\n==== Main comparison (differences vs full) ====\n")
print(summary_table[, c("model", "d_elpd_Z", "se_d_Z",
                        "d_elpd_Y", "se_d_Y",
                        "d_elpd_YZ", "se_d_YZ",
                        "p_loo_Z", "p_loo_Y",
                        "k_bad_Z", "k_bad_Y",
                        "divergences", "min_ebfmi", "reliable")],
      row.names = FALSE, digits = 3)

# Main comparison: absolute numerical values
cat("\n==== Main comparison (absolute values) ====\n")
print(summary_table[, c(
  "model",
  "n_random_intercepts",
  "random_intercepts",
  "elpd_Z",
  "elpd_Y",
  "elpd_YZ",
  "waic_YZ",
  "p_loo_Z",
  "p_loo_Y",
  "p_loo_YZ",
  "k_bad_Z",
  "k_bad_Y",
  "k_bad_YZ",
  "auc_test",
  "auc_ci_low",
  "auc_ci_high",
  "acc_05",
  "acc_youden",
  "RMSE_mPAWP",
  "RMSE_mRAP",
  "RMSE_CO",
  "RMSE_PVR",
  "cov90_mPAWP",
  "cov90_mRAP",
  "cov90_CO",
  "cov90_PVR",
  "divergences",
  "min_ebfmi",
  "n_bad_rhat",
  "min_ess_bulk",
  "reliable"
)],
row.names = FALSE, digits = 5)

# Random-intercept posterior
cat("\n==== tau_re posterior (prior half-Cauchy(0,1): median 1, q5 ~0.08, q95 ~6.3) ====\n")
print(tau_long, row.names = FALSE, digits = 3)

# Marginal effect of each intercept
cat("\n==== Marginal effect of each intercept (paired) ====\n")
print(marg, row.names = FALSE, digits = 3)

# LOO comparison
cat("\n==== loo_compare on log_lik_YZ ====\n")
print(loo_compare(lapply(results, function(r) r$ic$YZ$loo)),
      simplify = FALSE)

cat("\nSaved in", base_dir, ": model_comparison.csv, tau_re_posterior.csv,",
    "paired_effects.csv, marginal_effects.csv\n")