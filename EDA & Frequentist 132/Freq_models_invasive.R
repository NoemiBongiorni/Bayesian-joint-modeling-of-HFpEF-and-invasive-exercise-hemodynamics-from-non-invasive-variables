# Purpose: classification of HFpEF vs non-HFpEF using the invasive
# variables, with full logistic regression and LASSO logistic regression.
#
# Main steps:
#   1. 80/20 train/test split.
#   2. MICE imputation (PMM), fitted on the training set and applied to the
#      test set.
#   3. Standardization of predictors (center/scale from the training set).
#   4. Full logistic regression and LASSO (lambda.1se, selected by CV).
#   5. Youden threshold selected via 5-fold CV on the training set only.
#   6. Test evaluation: ROC-AUC, PR-AUC, confusion matrices and metrics at
#      threshold 0.5 and at the Youden threshold.
#
# Input:  data_invasive_clean.csv        (from EDA_invasive.R)
# Output: invasive_train_imputed.csv, invasive_test_imputed.csv
# =============================================================================

rm(list = ls())

# Import libraries
library(mice)
library(glmnet)
library(pROC)
library(PRROC)
library(caret)

# Set seed for reproducibility
set.seed(42)

# Import dataset
dataset_inv <- read.csv("data_invasive_clean.csv")
colnames(dataset_inv)

# Stratified split
train_idx <- createDataPartition(
  dataset_inv$HFPEF,
  p = 0.8,
  list = FALSE
)

train_set <- dataset_inv[train_idx, ]
test_set  <- dataset_inv[-train_idx, ]

table(train_set$HFPEF)
table(test_set$HFPEF)

# MICE imputation with PMM (with the precedent choices, i.e. removal of patient with ID = 68, 
# there are no Nan to be imputed in the current dataset; I keep this mice imputation since different
# choices can be made before and this could be useful)
train_set_mice <- train_set
test_set_mice  <- test_set
train_set_mice$ID <- NULL
test_set_mice$ID  <- NULL
set.seed(123)

# Impute training set
imp_train <- mice(
  train_set_mice,
  m = 1,
  method = "pmm",
  seed = 123,
  printFlag = FALSE
)
train_complete <- complete(imp_train, 1)

# Impute test set
imp_test <- mice.mids(
  imp_train,
  newdata = test_set_mice,
  printFlag = FALSE
)
test_complete <- complete(imp_test, 1)

# Restore IDs
train_complete$ID <- train_set$ID
test_complete$ID  <- test_set$ID

train_complete <- train_complete[, c("ID", setdiff(names(train_complete), "ID"))]
test_complete <- test_complete[, c("ID", setdiff(names(test_complete), "ID"))]

# Save imputed datasets
write.csv(
  train_complete,
  "invasive_train_imputed.csv",
  row.names = FALSE
)

write.csv(
  test_complete,
  "invasive_test_imputed.csv",
  row.names = FALSE
)

# Remove ID for modelling
train_complete_model <- train_complete
test_complete_model  <- test_complete
train_complete_model$ID <- NULL
test_complete_model$ID  <- NULL

# Make test factor levels identical to the training ones to avoid errors
align_factors <- function(train_df, test_df) {
  factor_cols <- names(train_df)[sapply(train_df, is.factor)]
  for (col in factor_cols) {
    train_df[[col]] <- factor(train_df[[col]])
    test_df[[col]] <- factor(
      test_df[[col]],
      levels = levels(train_df[[col]])
    )
  }
  list(
    train = train_df,
    test = test_df
  )
}

res_align <- align_factors(
  train_complete_model,
  test_complete_model
)

train_complete_model <- res_align$train
test_complete_model  <- res_align$test

# Helper functions
compute_metrics <- function(conf_matrix) {
  TN <- conf_matrix["0", "0"]
  FP <- conf_matrix["1", "0"]
  FN <- conf_matrix["0", "1"]
  TP <- conf_matrix["1", "1"]
  
  data.frame(
    Accuracy    = (TP + TN) / sum(conf_matrix),
    Sensitivity = ifelse((TP + FN) > 0, TP / (TP + FN), 0),
    Specificity = ifelse((TN + FP) > 0, TN / (TN + FP), 0),
    Precision   = ifelse((TP + FP) > 0, TP / (TP + FP), 0),
    TP = TP, TN = TN, FP = FP, FN = FN
  )
}

# Selects the Youden threshold of the full logistic model using out-of-fold 
# predictions from k-fold CV on the training set (scaling is refit inside each 
# fold to avoid leakage)
get_logit_cv_threshold <- function(X, y, k = 5, seed = 42) {
  set.seed(seed)
  
  folds <- createFolds(y, k = k, list = TRUE)
  oof_pred <- rep(NA, length(y))
  
  for (fold in folds) {
    
    X_train_fold <- X[-fold, , drop = FALSE]
    y_train_fold <- y[-fold]
    X_test_fold  <- X[fold, , drop = FALSE]
    
    X_train_fold_scaled <- scale(X_train_fold)
    
    X_test_fold_scaled <- scale(
      X_test_fold,
      center = attr(X_train_fold_scaled, "scaled:center"),
      scale = attr(X_train_fold_scaled, "scaled:scale")
    )
    
    train_fold_df <- as.data.frame(X_train_fold_scaled)
    train_fold_df$HFPEF <- y_train_fold
    
    fit_fold <- glm(
      HFPEF ~ .,
      data = train_fold_df,
      family = binomial
    )
    
    oof_pred[fold] <- as.numeric(
      predict(
        fit_fold,
        newdata = as.data.frame(X_test_fold_scaled),
        type = "response"
      )
    )
  }
  
  roc_cv <- roc(y, oof_pred, quiet = TRUE)
  
  youden_cv <- coords(
    roc_cv,
    x = "best",
    best.method = "youden",
    ret = c("threshold", "sensitivity", "specificity")
  )
  
  as.numeric(youden_cv["threshold"])
}

# Selects the Youden threshold of the LASSO logistic model using out-of-fold 
# predictions from k-fold CV on the training set (scaling is refit inside each 
# fold to avoid leakage). lambda is fixed (selected beforehand by cv.glmnet 
# on the whole training set)
get_lasso_cv_threshold <- function(X, y, lambda, k = 5, seed = 42) {
  set.seed(seed)
  
  folds <- createFolds(y, k = k, list = TRUE)
  oof_pred <- rep(NA, length(y))
  
  for (fold in folds) {
    
    X_train_fold <- X[-fold, , drop = FALSE]
    y_train_fold <- y[-fold]
    X_test_fold  <- X[fold, , drop = FALSE]
    
    X_train_fold_scaled <- scale(X_train_fold)
    
    X_test_fold_scaled <- scale(
      X_test_fold,
      center = attr(X_train_fold_scaled, "scaled:center"),
      scale = attr(X_train_fold_scaled, "scaled:scale")
    )
    
    fit_fold <- glmnet(
      X_train_fold_scaled,
      y_train_fold,
      family = "binomial",
      alpha = 1,
      lambda = lambda
    )
    
    oof_pred[fold] <- as.numeric(
      predict(
        fit_fold,
        newx = X_test_fold_scaled,
        s = lambda,
        type = "response"
      )
    )
  }
  
  roc_cv <- roc(y, oof_pred, quiet = TRUE)
  
  youden_cv <- coords(
    roc_cv,
    x = "best",
    best.method = "youden",
    ret = c("threshold", "sensitivity", "specificity")
  )
  
  as.numeric(youden_cv["threshold"])
}

# Model evaluation
evaluate_model <- function(pred, y_true, label, threshold_youden = NULL) {
  
  roc_obj <- roc(y_true, pred, quiet = TRUE)
  cat("\n[", label, "] Test AUC:", round(auc(roc_obj), 4), "\n")
  
  plot(
    roc_obj,
    main = paste("ROC Curve -", label),
    col = "black"
  )
  
  pr_curve <- pr.curve(
    scores.class0 = pred[y_true == 1],
    scores.class1 = pred[y_true == 0],
    curve = TRUE
  )
  
  cat(
    "[", label, "] Test PR-AUC:",
    round(pr_curve$auc.integral, 4), "\n"
  )
  
  class_05 <- ifelse(pred >= 0.5, 1, 0)
  
  conf_05 <- table(
    Predicted = factor(class_05, levels = c(0, 1)),
    Actual = factor(y_true, levels = c(0, 1))
  )
  
  cat("\n Confusion Matrix (Threshold = 0.5) \n")
  print(conf_05)
  print(compute_metrics(conf_05))
  
  if (!is.null(threshold_youden)) {
    
    cat(
      "\nThreshold (Youden, selected via Training CV):",
      round(threshold_youden, 4),
      "\n"
    )
    
    class_thr <- ifelse(pred >= threshold_youden, 1, 0)
    
    conf_thr <- table(
      Predicted = factor(class_thr, levels = c(0, 1)),
      Actual = factor(y_true, levels = c(0, 1))
    )
    
    cat(" Confusion Matrix (Youden Threshold) \n")
    print(conf_thr)
    print(compute_metrics(conf_thr))
  }
  
}

# Create variables X and y and scale numerical variables of X
X_train <- model.matrix(
  HFPEF ~ .,
  data = train_complete_model
)[, -1]

y_train <- as.numeric(
  as.character(train_complete_model$HFPEF)
)

X_train_scaled <- scale(X_train)

train_center <- attr(
  X_train_scaled,
  "scaled:center"
)

train_scale <- attr(
  X_train_scaled,
  "scaled:scale"
)

X_test <- model.matrix(
  HFPEF ~ .,
  data = test_complete_model
)[, -1]

X_test_scaled <- scale(
  X_test,
  center = train_center,
  scale = train_scale
)

y_test <- as.numeric(
  as.character(test_complete_model$HFPEF)
)

train_scaled_df <- as.data.frame(X_train_scaled)
train_scaled_df$HFPEF <- train_complete_model$HFPEF

test_scaled_df <- as.data.frame(X_test_scaled)
test_scaled_df$HFPEF <- test_complete_model$HFPEF


# Model: full logistic regression
logit_m1 <- glm(
  HFPEF ~ .,
  data = train_scaled_df,
  family = binomial
)

pred_m1 <- predict(
  logit_m1,
  newdata = test_scaled_df,
  type = "response"
)

# Youden threshold
youden_m1 <- get_logit_cv_threshold(
  X_train,
  y_train
)

evaluate_model(
  pred_m1,
  y_test,
  "Model: Full Logistic Regression",
  threshold_youden = youden_m1
)


# Model: LASSO Logistic Regression (lambda.1se: largest lambda within 1 SE 
# of the minimum CV error) gives a sparser, more conservative model)
set.seed(1000)

cv_fit_m2 <- cv.glmnet(
  X_train_scaled,
  y_train,
  family = "binomial",
  alpha = 1
)

best_lambda_m2 <- cv_fit_m2$lambda.1se

# LASSO coefficients
coefs_m2 <- coef(
  cv_fit_m2,
  s = best_lambda_m2
)

coef_df_m2 <- data.frame(
  Variable = rownames(coefs_m2)[-1],
  Coefficient = as.numeric(coefs_m2)[-1]
)

coef_df_m2 <- coef_df_m2[coef_df_m2$Coefficient != 0,]
coef_df_m2 <- coef_df_m2[order(abs(coef_df_m2$Coefficient), decreasing = TRUE),]
coef_df_m2$Importance <- abs(coef_df_m2$Coefficient)

coef_df_m2$Direction <- ifelse(
  coef_df_m2$Coefficient > 0,
  "Positive",
  "Negative"
)

cat("\n LASSO Standard Variable Importance (lambda.1se =", round(best_lambda_m2, 5),")\n")

print(coef_df_m2, row.names = FALSE)

# Youden threshold
youden_m2 <- get_lasso_cv_threshold(
  X_train,
  y_train,
  lambda = best_lambda_m2
)

pred_m2 <- as.numeric(
  predict(
    cv_fit_m2,
    newx = X_test_scaled,
    s = best_lambda_m2,
    type = "response"
  )
)

evaluate_model(
  pred_m2,
  y_test,
  "Model: LASSO Logistic Regression",
  threshold_youden = youden_m2
)
