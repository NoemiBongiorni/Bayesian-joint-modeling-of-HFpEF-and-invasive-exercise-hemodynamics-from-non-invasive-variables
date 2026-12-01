# Purpose: full logistic regression and LASSO logistic regression on the
# non-invasive clinical variables, evaluated on a held-out test set.
#
# Main steps:
#   1. Import, removal of redundant/derived variables and type conversion.
#   2. Stratified 80/20 train/test split.
#   3. MICE imputation (PMM), fitted on the training set.
#   4. Standardization of continuous predictors only (training mean/SD).
#   5. Full logistic regression and LASSO (lambda.1se, selected by CV).
#   6. Youden threshold from the training set (in-sample ROC for the full
#      model, 5-fold CV out-of-fold predictions for LASSO).
#   7. Test evaluation: ROC-AUC, PR-AUC, metrics at threshold 0.5 and at the
#      Youden threshold; analysis of misclassified patients.
#
# Input:  data_noninvasive.csv
# =============================================================================

rm(list = ls())

# Import libraries
library(mice)
library(glmnet)
library(pROC)
library(caret)
library(PRROC)

# Set seed for reproducibility
set.seed(42)

# Import dataset
dataset_not_inv <- read.csv("data_noninvasive.csv")
dataset <- dataset_not_inv
colnames(dataset_not_inv)

dataset_not_inv <- subset(
  dataset_not_inv,
  select = -c(BNP_log, PH.x, PH.y, RHF.x, RHF.y, TR.x, TR.y,
              SR, IT, H2FPEF, HFAPEFF, ID)
)

dataset <- subset(
  dataset,
  select = -c(BNP_log, PH.x, PH.y, RHF.x, RHF.y, TR.x, TR.y,
              SR, IT, H2FPEF, HFAPEFF)
)

# Categorical variables
cat_cols <- c(
  "MALE", "AFIB", "PM", "OBESITY", "HYPERTENSION",
  "DIABETES", "CAD", "COPD", "IM", "PH", "RHF", "TR", "HFpEF"
)

# Numerical variables
continuous_vars <- c(
  "HB", "LVEF", "Ee", "CREAT_log", "PROBNP_log",
  "AGE_sqrt", "BMI_sqrt", "LVMI_sqrt", "LAVI_sqrt", "PASP_sqrt"
)

dataset_not_inv$AFIB <- factor(
  dataset_not_inv$AFIB,
  levels = c("no", "parox", "persist", "perman")
)

dataset_not_inv[cat_cols] <- lapply(
  dataset_not_inv[cat_cols],
  as.factor
)

# Merge rare levels of IM to avoid levels with too few observations: 
# 0 -> 1 and 3 -> 2. (Clinical justification)
dataset_not_inv$IM <- as.character(dataset_not_inv$IM)
dataset_not_inv$IM[dataset_not_inv$IM == "0"] <- "1"
dataset_not_inv$IM[dataset_not_inv$IM == "3"] <- "2"
dataset_not_inv$IM <- as.factor(dataset_not_inv$IM)

# Train-test split
dataset_not_inv$ID <- dataset$ID

set.seed(42)
train_idx <- createDataPartition(
  dataset_not_inv$HFpEF,
  p = 0.8,
  list = FALSE
)
train_data <- dataset_not_inv[train_idx, ]
test_data  <- dataset_not_inv[-train_idx, ]

train_IDs <- train_data$ID
test_IDs  <- test_data$ID

train_data$ID <- NULL
test_data$ID <- NULL

# Helper functions
compute_metrics <- function(conf_matrix) {
  TN <- conf_matrix["0", "0"]
  FP <- conf_matrix["1", "0"]
  FN <- conf_matrix["0", "1"]
  TP <- conf_matrix["1", "1"]
  
  data.frame(
    Accuracy = (TP + TN) / sum(conf_matrix),
    Sensitivity = ifelse(TP + FN > 0, TP / (TP + FN), 0),
    Specificity = ifelse(TN + FP > 0, TN / (TN + FP), 0),
    Precision = ifelse(TP + FP > 0, TP / (TP + FP), 0),
    TP = TP, TN = TN, FP = FP, FN = FN
  )
}

# MICE imputation

# Training set imputation
imputed_train <- mice(
  train_data,
  m = 1,
  method = "pmm",
  seed = 123,
  printFlag = FALSE
)
train_complete <- complete(imputed_train, 1)

# Test set imputation
imputed_test <- mice.mids(
  imputed_train,
  newdata = test_data,
  printFlag = FALSE
)
test_complete <- complete(imputed_test, 1)

# Prepare data for the models
X_train <- model.matrix(HFpEF ~ ., train_complete)[, -1]
X_test  <- model.matrix(HFpEF ~ ., test_complete)[, -1]

X_test <- X_test[, colnames(X_train), drop = FALSE]

y_train <- as.numeric(as.character(train_complete$HFpEF))
y_true  <- as.numeric(as.character(test_complete$HFpEF))

# Scale numerical variables only
continuous_cols <- intersect(
  continuous_vars,
  colnames(X_train)
)

train_center <- sapply(
  continuous_cols,
  function(v) mean(X_train[, v], na.rm = TRUE)
)

train_scale <- sapply(
  continuous_cols,
  function(v) sd(X_train[, v], na.rm = TRUE)
)

X_train_scaled <- X_train
X_test_scaled <- X_test

for (v in continuous_cols) {
  X_train_scaled[, v] <- (
    X_train[, v] - train_center[v]
  ) / train_scale[v]
  
  X_test_scaled[, v] <- (
    X_test[, v] - train_center[v]
  ) / train_scale[v]
}

# Model: Full Logistic Regression
train_df_scaled <- as.data.frame(
  cbind(X_train_scaled, HFpEF = y_train)
)

full_fit <- glm(HFpEF ~ ., data = train_df_scaled, family = "binomial")

pred_full_prob <- predict(
  full_fit,
  newdata = as.data.frame(X_test_scaled),
  type = "response"
)

roc_full <- roc(y_true, pred_full_prob, quiet = TRUE)

pr_full <- pr.curve(
  scores.class0 = pred_full_prob[y_true == 1],
  scores.class1 = pred_full_prob[y_true == 0],
  curve = FALSE
)

pred_full_train <- predict(full_fit, type = "response")

roc_full_train <- roc(
  y_train,
  pred_full_train,
  quiet = TRUE
)

youden_full <- coords(
  roc_full_train,
  "best",
  best.method = "youden"
)$threshold[1]

cat("\nModel: Full Logistic Regression \n")
cat("Test AUC:", auc(roc_full), "\n")
cat("Test PR-AUC:", pr_full$auc.integral, "\n")

conf_full_05 <- table(
  Predicted = factor(
    ifelse(pred_full_prob >= 0.5, 1, 0),
    levels = c(0, 1)
  ),
  Actual = factor(y_true, levels = c(0, 1))
)

cat("\nMetrics (Threshold = 0.5)\n")
print(compute_metrics(conf_full_05))

conf_full_y <- table(
  Predicted = factor(
    ifelse(pred_full_prob >= youden_full, 1, 0),
    levels = c(0, 1)
  ),
  Actual = factor(y_true, levels = c(0, 1))
)

cat(
  "\nMetrics (Youden Threshold =",
  round(youden_full, 4),
  ")\n"
)

print(compute_metrics(conf_full_y))


# Model: Lasso Logistic Regression
set.seed(1000)

cv_fit <- cv.glmnet(
  X_train_scaled,
  y_train,
  family = "binomial",
  alpha = 1
)

best_lambda <- cv_fit$lambda.1se
coefs_train <- coef(cv_fit, s = best_lambda)

coef_df_train <- data.frame(
  Variable = rownames(coefs_train)[-1],
  Coefficient = as.numeric(coefs_train)[-1]
)
coef_df_train <- coef_df_train[coef_df_train$Coefficient != 0,]
coef_df_train <- coef_df_train[order(abs(coef_df_train$Coefficient), decreasing = TRUE),]

coef_df_train$Importance <- abs(
  coef_df_train$Coefficient
)

coef_df_train$Direction <- ifelse(
  coef_df_train$Coefficient > 0,
  "Positive",
  "Negative"
)

cat("\nModel: Lasso Logistic Regression\n")
print(coef_df_train, row.names = FALSE)

pred_test <- as.numeric(
  predict(
    cv_fit,
    newx = X_test_scaled,
    s = best_lambda,
    type = "response"
  )
)

roc_test <- roc(y_true, pred_test, quiet = TRUE)

pr_lasso <- pr.curve(
  scores.class0 = pred_test[y_true == 1],
  scores.class1 = pred_test[y_true == 0],
  curve = FALSE
)

cat("\nLASSO Test AUC:", auc(roc_test), "\n")
cat("LASSO Test PR-AUC:", pr_lasso$auc.integral, "\n")

# Youden threshold via training CV

get_lasso_cv_threshold <- function(
    X, y, lambda, continuous_vars, k = 5, seed = 42
) {
  
  set.seed(seed)
  folds <- createFolds(y, k = k, list = TRUE)
  oof_pred <- rep(NA, length(y))
  
  for (fold in folds) {
    
    X_tr <- X[-fold, , drop = FALSE]
    X_te <- X[fold, , drop = FALSE]
    y_tr <- y[-fold]
    
    cont <- intersect(
      continuous_vars,
      colnames(X_tr)
    )
    
    center <- sapply(
      cont,
      function(v) mean(X_tr[, v], na.rm = TRUE)
    )
    
    scale_ <- sapply(
      cont,
      function(v) sd(X_tr[, v], na.rm = TRUE)
    )
    
    X_tr_scaled <- X_tr
    X_te_scaled <- X_te
    
    for (v in cont) {
      X_tr_scaled[, v] <- (
        X_tr[, v] - center[v]
      ) / scale_[v]
      
      X_te_scaled[, v] <- (
        X_te[, v] - center[v]
      ) / scale_[v]
    }
    
    fit <- glmnet(
      X_tr_scaled,
      y_tr,
      family = "binomial",
      alpha = 1,
      lambda = lambda
    )
    
    oof_pred[fold] <- as.numeric(
      predict(
        fit,
        newx = X_te_scaled,
        s = lambda,
        type = "response"
      )
    )
  }
  
  roc_cv <- roc(y, oof_pred, quiet = TRUE)
  
  as.numeric(
    coords(
      roc_cv,
      x = "best",
      best.method = "youden",
      ret = "threshold"
    )
  )
}

best_threshold <- get_lasso_cv_threshold(
  X = X_train,
  y = y_train,
  lambda = best_lambda,
  continuous_vars = continuous_vars,
  k = 5,
  seed = 42
)

cat(
  "\nYouden threshold:",
  round(best_threshold, 4),
  "\n"
)

# LASSO metrics
class_test <- ifelse(pred_test >= 0.5, 1, 0)

conf_05 <- table(
  Predicted = factor(class_test, levels = c(0, 1)),
  Actual = factor(y_true, levels = c(0, 1))
)

cat("\nMetrics (Threshold = 0.5)\n")
print(compute_metrics(conf_05))

class_test_thr <- ifelse(
  pred_test >= best_threshold,
  1,
  0
)

conf_thr <- table(
  Predicted = factor(
    class_test_thr,
    levels = c(0, 1)
  ),
  Actual = factor(
    y_true,
    levels = c(0, 1)
  )
)

cat("\nMetrics (Youden threshold)\n")
print(compute_metrics(conf_thr))

# Misclassified patients analysis
fp_idx <- which(class_test_thr == 1 & y_true == 0)
fn_idx <- which(class_test_thr == 0 & y_true == 1)

cat("\nFalse Positives (IDs):", test_IDs[fp_idx], "\n")
cat("False Negatives (IDs):", test_IDs[fn_idx], "\n")

# Boxplot of all numeric test variables with the profile of one misclassified 
# patient (first false negative, otherwise first false positive) overlaid in blue
if (length(fn_idx) > 0 || length(fp_idx) > 0) {
  
  dataset_numeric <- test_complete[
    ,
    sapply(test_complete, is.numeric)
  ]
  
  df_stacked <- stack(dataset_numeric)
  
  patient_row <- ifelse(
    length(fn_idx) > 0,
    fn_idx[1],
    fp_idx[1]
  )
  
  boxplot(
    values ~ ind,
    data = df_stacked,
    col = "gray90",
    las = 2,
    cex.axis = 0.8
  )
  
  patient_values <- as.numeric(
    dataset_numeric[patient_row, ]
  )
  
  num_vars <- ncol(dataset_numeric)
  
  segments(
    x0 = (1:num_vars) - 0.4,
    y0 = patient_values,
    x1 = (1:num_vars) + 0.4,
    y1 = patient_values,
    col = "blue",
    lwd = 3
  )
  
  legend(
    "topright",
    legend = paste(
      "Patient",
      test_IDs[patient_row]
    ),
    col = "blue",
    lwd = 3,
    cex = 0.8
  )
}
