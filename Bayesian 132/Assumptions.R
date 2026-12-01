# Purpose: choose a transformation of the invasive exercise variables
# (ex_mPAWP, ex_mRAP, ex_PVR, ex_CO) that makes them closer to normality,
# so that they can be modeled conditionally on the non-invasive variables.
#
# Main steps:
#   1. Import of the imputed train/test sets and alignment of patient IDs.
#   2. Construction of five versions of the invasive variables: raw, log,
#      sqrt, Box-Cox (lambdas estimated on the training set) and mixed
#      (sqrt for PAWP and RAP, log for PVR and CO).
#   3. Diagnostics for each version: Shapiro-Wilk on the marginals and on the
#      residuals of a multivariate linear regression on the non-invasive
#      variables, Mardia tests on the residuals, residual histograms and
#      scale-location plots.
#   4. Export of the mixed version (train and test) and of histograms.
#
# Input:  noninvasive_train_imputed.csv, noninvasive_test_imputed.csv,
#         invasive_train_imputed.csv, invasive_test_imputed.csv
# Output: dataset_invasive_mixed_train.csv, dataset_invasive_mixed_test.csv,
#         plots in Appendix_plots/ and istogrammi_train_*.png
# =============================================================================

rm(list = ls())

# Import libraries
library(MVN)
library(car)

# Import datasets
train_not_inv <- read.csv("noninvasive_train_imputed.csv")
test_not_inv  <- read.csv("noninvasive_test_imputed.csv")
train_inv     <- read.csv("invasive_train_imputed.csv")
test_inv      <- read.csv("invasive_test_imputed.csv")

# Target variable and invasive exercise variables to transform
target_var    <- "HFPEF"
vars_invasive <- c("ex_mPAWP", "ex_mRAP", "ex_PVR", "ex_CO")

# Reorder the invasive sets so that rows match the non-invasive ones by ID; 
# stopifnot checks that the patients are identical
train_inv <- train_inv[match(train_not_inv$ID, train_inv$ID), ]
test_inv  <- test_inv[match(test_not_inv$ID, test_inv$ID), ]
stopifnot(all(train_not_inv$ID == train_inv$ID))
stopifnot(all(test_not_inv$ID == test_inv$ID))

# All invasive variables must be strictly positive, otherwise log, 
# sqrt and Box-Cox are not defined (or not valid)
stopifnot(all(sapply(train_inv[vars_invasive], function(x) all(x > 0))))
stopifnot(all(sapply(test_inv[vars_invasive],  function(x) all(x > 0))))

# Output folder for the diagnostic plots (created in the working directory)
plot_dir <- "Appendix_plots"
dir.create(plot_dir, showWarnings = FALSE)

# Significance level for the normality tests
alpha <- 0.05

# For one version of the invasive variables: Shapiro-Wilk on the marginals, 
# multivariate linear regression on the non-invasive covariates, 
# Shapiro-Wilk and Mardia tests on the residuals, residual histograms and 
# scale-location plots. Returns one row of the summary table
analyze_invasive_train <- function(train_inv, train_not_inv, vars_invasive, label, tag) {
  
  p <- length(vars_invasive)
  
  # Shapiro-Wilk test on each invasive variable (marginal normality)
  sw_marg <- sapply(vars_invasive, function(v) shapiro.test(train_inv[[v]])$p.value)
  
  # Multivariate linear regression of the invasive variables on all non-invasive covariates 
  # (target excluded, so no outcome information is used); normality is assessed on its residuals
  X_train <- merge(
    train_not_inv[, setdiff(colnames(train_not_inv), target_var)],
    train_inv[, c("ID", vars_invasive)],
    by = "ID")
  X_train <- X_train[, setdiff(colnames(X_train), "ID")]
  
  fit_Z <- lm(as.formula(paste0("cbind(", paste(vars_invasive, collapse = ", "), ") ~ .")),
              data = X_train)
  res    <- residuals(fit_Z)
  pred_Z <- fitted(fit_Z)
  
  # Shapiro-Wilk test on each residual column
  sw_res <- sapply(1:p, function(i) shapiro.test(res[, i])$p.value)
  names(sw_res) <- vars_invasive
  
  # Mardia tests of multivariate skewness and kurtosis on the residuals
  mardia <- mvn(data = res, mvnTest = "mardia")$multivariateNormality
  p_skew <- as.numeric(as.character(mardia[mardia$Test == "Mardia Skewness", "p value"]))
  p_kurt <- as.numeric(as.character(mardia[mardia$Test == "Mardia Kurtosis", "p value"]))
  
  # Histograms of the residuals (one panel per variable), saved to Appendix_plots
  png(file.path(plot_dir, paste0("hist_residuals_", tag, ".png")), width = 2400, height = 2000, res = 300)
  par(mfrow = c(2, 2))
  for (i in 1:p) {
    hist(res[, i], main = vars_invasive[i], xlab = "Residuals", ylab = "Frequency",
         col = "skyblue", border = "white", breaks = 15)
  }
  dev.off()
  
  # Homoschedasticity -> scale-location plots: sqrt of absolute standardized residuals vs fitted values, 
  # with a lowess curve; a flat curve suggests constant variance
  png(file.path(plot_dir, paste0("scale_location_", tag, ".png")), width = 2400, height = 2000, res = 300)
  par(mfrow = c(2, 2))
  for (i in 1:p) {
    sl <- sqrt(abs(as.numeric(scale(res[, i]))))
    plot(pred_Z[, i], sl, xlab = paste("Fitted", vars_invasive[i]),
         ylab = "sqrt(|standardized residuals|)", main = vars_invasive[i],
         pch = 20, col = "darkblue")
    lines(lowess(pred_Z[, i], sl), col = "orange", lwd = 2)
  }
  dev.off()
  
  # Print the test results for this version
  cat("\n", label, "\n")
  cat("Shapiro-Wilk (marginal):\n");  print(signif(sw_marg, 3))
  cat("Shapiro-Wilk (residuals):\n"); print(signif(sw_res, 3))
  cat("Mardia skewness p:", signif(p_skew, 3), "| kurtosis p:", signif(p_kurt, 3), "\n")
  
  # Row of the summary table
  data.frame(
    Dataset         = label,
    SW_marginal     = paste0(sum(sw_marg > alpha), "/", p),
    SW_residuals    = paste0(sum(sw_res > alpha), "/", p),
    Mardia_skew_p   = p_skew,
    Mardia_kurt_p   = p_kurt,
    Mardia_rejected = ifelse(p_skew < alpha | p_kurt < alpha, "Rejected", "Not rejected")
  )
}

# Lists of training and test sets, one element per transformation
train_sets <- list()
test_sets <- list()

# RAW, i.e. no transformation
train_sets$raw <- train_inv
test_sets$raw <- test_inv

# LOG transformation
train_sets$log <- train_inv
test_sets$log <- test_inv
for (v in vars_invasive) {
  train_sets$log[[v]] <- log(train_inv[[v]])
  test_sets$log[[v]]  <- log(test_inv[[v]])
}

# SQRT transformation
train_sets$sqrt <- train_inv
test_sets$sqrt <- test_inv
for (v in vars_invasive) {
  train_sets$sqrt[[v]] <- sqrt(train_inv[[v]])
  test_sets$sqrt[[v]]  <- sqrt(test_inv[[v]])
}

# BOX-COX: lambdas estimated on the training set only and then applied to the test set
train_sets$boxcox <- train_inv
test_sets$boxcox <- test_inv
lambda_bc <- setNames(numeric(length(vars_invasive)), vars_invasive)
for (v in vars_invasive) {
  lambda_bc[v] <- unname(powerTransform(train_inv[[v]] ~ 1)$lambda)
  train_sets$boxcox[[v]] <- bcPower(train_inv[[v]], lambda_bc[v])
  test_sets$boxcox[[v]]  <- bcPower(test_inv[[v]],  lambda_bc[v])
}
cat("\nEstimated Box-Cox lambdas (train):\n"); print(round(lambda_bc, 4))

# ex_mPAWP = 0.7070; ex_mRAP = 0.5290; ex_PVR = 0.0817; ex_CO = -0.0186

# MIXED: sqrt for filling pressures, log for resistance and output
train_sets$mixed <- train_inv; test_sets$mixed <- test_inv
for (v in c("ex_mPAWP", "ex_mRAP")) {
  train_sets$mixed[[v]] <- sqrt(train_inv[[v]])
  test_sets$mixed[[v]]  <- sqrt(test_inv[[v]])
}
for (v in c("ex_PVR", "ex_CO")) {
  train_sets$mixed[[v]] <- log(train_inv[[v]])
  test_sets$mixed[[v]]  <- log(test_inv[[v]])
}

# Run diagnostics on all five datasets
labels <- c(raw = "RAW", log = "LOG", sqrt = "SQRT", boxcox = "BOX-COX", mixed = "MIXED")
summary_table <- do.call(rbind, lapply(names(labels), function(tag) {
  analyze_invasive_train(train_sets[[tag]], train_not_inv, vars_invasive, labels[[tag]], tag)
}))
rownames(summary_table) <- NULL

# Summary of the normality tests for the five transformations; used to choose the final one
print(summary_table)

# Save final mixed dataset 
tag <- "mixed"
write.csv(train_sets[[tag]], "dataset_invasive_mixed_train.csv", row.names = FALSE)
write.csv(test_sets[[tag]],  "dataset_invasive_mixed_test.csv",  row.names = FALSE)

# Histograms of the four invasive variables for patients in the training set
for (trans_name in names(train_sets)) {
  df_curr <- train_sets[[trans_name]]
  
  filename <- paste0("istogrammi_train_", trans_name, ".png")
  png(filename = filename, width = 2400, height = 2000, res = 300)
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1.5), oma = c(0, 0, 3, 0))
  
  for (v in vars_invasive) {
    hist(df_curr[[v]], main = v, xlab = paste0("Value (", trans_name, ")"), ylab = "Frequency",
         col = "skyblue", border = "white", breaks = 15)
  }
  
  dev.off()
}
