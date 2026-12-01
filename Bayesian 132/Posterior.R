# Purpose: visualize, for each patient, the posterior mean and 95% credible
# interval of the probability pi_i of HFpEF, ranked by posterior mean, with
# the observed status in colour. Four versions are produced:
#   1. Train, with Z replicated by the model (Y_prob, from the fit)
#   2. Train, with the observed Z (pi_i recomputed from gamma)
#   3. Test, with Z predicted from X only (Y_prob, from predictions)
#   4. Test, with the observed Z (pi_i recomputed from gamma)
# Comparing "Z replicated/predicted" vs "Z observed" shows how much of the
# discrimination comes from the invasive variables and how much is retained
# when only non-invasive variables are available.
#
# Input:  saved_results_mixed/ (data_and_meta.RDS, fit_noshrink.RDS,
#         predictions_noshrink.RDS)
# Output: four plots printed to console (not saved)
# =============================================================================

rm(list = ls())

library(posterior)
library(tidyverse)
library(pROC)

# Folder with the saved results; standardized data and metadata, 
# full fit and test-set posterior draws of the noshrink model
out_dir <- "saved_results_mixed"
meta  <- readRDS(file.path(out_dir, "data_and_meta.RDS"))
fit   <- readRDS(file.path(out_dir, "fit_noshrink.RDS"))
pred  <- readRDS(file.path(out_dir, "predictions_noshrink.RDS"))

# Observed outcome (0 = control, 1 = HFpEF)
Y_train <- as.vector(meta$Y)
Y_test  <- as.vector(meta$Y_test)

# For a matrix of posterior draws of pi_i (S draws x N patients): 
# computes the test/train AUC of the posterior mean, builds a table with posterior 
# mean and 95% interval per patient, ranks patients by posterior mean and plots them 
# (points = mean, bars = 95% interval, colour = observed status, dashed line = 0.5)
plot_pi <- function(prob, Y, title) {
  auc_val <- as.numeric(auc(roc(Y, colMeans(prob), quiet = TRUE)))
  
  tab <- tibble(
    Y_obs = Y,
    Mean  = colMeans(prob),
    Lo    = apply(prob, 2, quantile, .025),
    Hi    = apply(prob, 2, quantile, .975)
  ) %>%
    arrange(Mean) %>%
    mutate(Rank = row_number())
  
  ggplot(tab, aes(Rank, Mean, color = factor(Y_obs))) +
    geom_errorbar(aes(ymin = Lo, ymax = Hi), width = 0, alpha = .4) +
    geom_point(size = 1.5) +
    geom_hline(yintercept = .5, linetype = "dashed") +
    scale_y_continuous(limits = c(0, 1)) +
    # Blue = control, red = HFpEF
    scale_color_manual(values = c("0" = "#1f77b4", "1" = "#d62728"),
                       labels = c("0" = "Control", "1" = "HFpEF")) +
    labs(title = title, subtitle = sprintf("AUC = %.3f", auc_val),
         x = "Patients (ranked)", y = expression(pi[i]),
         color = "Observed Status") +
    theme_minimal(base_size = 13) +
    theme(legend.position = "top", panel.grid.minor = element_blank())
}

# Posterior draws of gamma (S x 13)
gamma <- as.matrix(as_draws_matrix(fit$draws("gamma")))

# Train with Z_rep
prob_train_Zrep <- as.matrix(as_draws_matrix(fit$draws("Y_prob")))
p1 <- plot_pi(prob_train_Zrep, Y_train, "Posterior of pi_i - Train (Z_rep)")

# Train with Z_oss
W_train <- cbind(1, meta$Z, meta$X)                 # N_train x 13
prob_train_Zobs <- plogis(gamma %*% t(W_train))     # S x N_train
p2 <- plot_pi(prob_train_Zobs, Y_train, "Posterior of pi_i - Train (Z observed)")

# Test with Z_rep
p3 <- plot_pi(pred$Y_prob, Y_test, "Posterior of pi_i - Test (Z_pred)")

# Test with Z_oss
W_test <- cbind(1, meta$Z_test, meta$X_test)        # N_test x 13
prob_test_Zobs <- plogis(gamma %*% t(W_test))       # S x N_test
p4 <- plot_pi(prob_test_Zobs, Y_test, "Posterior of pi_i - Test (Z observed)")

print(p1); print(p2); print(p3); print(p4)