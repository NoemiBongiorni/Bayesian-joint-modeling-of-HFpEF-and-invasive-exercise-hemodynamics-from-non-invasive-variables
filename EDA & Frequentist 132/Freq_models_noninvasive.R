# Purpose: classification of HFpEF vs non-HFpEF using the non-invasive
# variables, with full logistic regression, LASSO logistic regression and
# LASSO with pairwise interactions.
#
# Main steps:
#   1. Train/test split identical to the invasive one (same patient IDs).
#   2. Factor conversion, cleaning of AT% and MICE imputation (PMM) fitted
#      on the training set and applied to the test set.
#   3. Standardization of continuous predictors only (training mean/SD).
#   4. Three models: full logistic, LASSO (lambda.1se), LASSO + interactions.
#   5. Youden threshold selected via 5-fold CV on the training set only.
#   6. Test evaluation (ROC-AUC, PR-AUC, confusion matrices at 0.5 and at the
#      Youden threshold) and list of misclassified patients per model.
#
# Input:  data_noninvasive_clean.csv        (from EDA_noninvasive.R)
#         invasive_train_imputed.csv        (from Freq_models_invasive.R, IDs only)
#         invasive_test_imputed.csv
# Output: noninvasive_train_imputed.csv, noninvasive_test_imputed.csv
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

# Import datasets
data <- read.csv("data_noninvasive_clean.csv")
inv_train <- read.csv("invasive_train_imputed.csv")
inv_test  <- read.csv("invasive_test_imputed.csv")

# Save train/test IDs from invasive split to preserve the same patients split in the noninvasive one
# Reuse the invasive split so both models are evaluated on the same patients (fair comparison)
train_IDs <- inv_train$ID
test_IDs  <- inv_test$ID
train <- data[match(train_IDs, data$ID), ]
test  <- data[match(test_IDs, data$ID), ]
train_mice <- train
test_mice  <- test
train_mice$ID <- NULL
test_mice$ID  <- NULL

# Factor conversion
cat_cols <- c("SEX", "AF", "HFPEF")
train_mice[cat_cols] <- lapply(
  train_mice[cat_cols], as.factor
)
test_mice[cat_cols] <- lapply(
  test_mice[cat_cols], as.factor
)

# Cleaning of variable AT
# Replace the string "NO" with NA in AT% and convert the column to numeric
clean_at <- function(df) {
  df$AT.. <- ifelse(
    toupper(trimws(df$AT..)) == "NO",
    NA,
    df$AT..
  )
  df$AT.. <- as.numeric(as.character(df$AT..))
  df
}
train_mice <- clean_at(train_mice)
test_mice  <- clean_at(test_mice)

# MICE imputation with PMM
set.seed(123)

# Impute training set
colSums(is.na(train_mice))
imp <- mice(
  train_mice,
  m = 1,
  method = "pmm",
  seed = 123,
  printFlag = FALSE
)
train_complete <- complete(imp, 1)

# Impute test set
test_complete  <- complete(
  mice.mids(
    imp,
    newdata = test_mice,
    printFlag = FALSE
  ),
  1
)
factor_cols <- names(train_complete)[
  sapply(train_complete, is.factor)
]

# Make test factor levels identical to the training ones
for (v in factor_cols) {
  train_complete[[v]] <- factor(train_complete[[v]])
  test_complete[[v]] <- factor(
    test_complete[[v]],
    levels = levels(train_complete[[v]])
  )
}

train_complete$ID <- train_IDs
test_complete$ID  <- test_IDs

write.csv(
  train_complete,
  "noninvasive_train_imputed.csv",
  row.names = FALSE
)

write.csv(
  test_complete,
  "noninvasive_test_imputed.csv",
  row.names = FALSE
)

train_mod <- train_complete
test_mod  <- test_complete
train_mod$ID <- NULL
test_mod$ID  <- NULL

y_train <- as.numeric(as.character(train_mod$HFPEF))
y_test  <- as.numeric(as.character(test_mod$HFPEF))

continuous_vars <- names(train_mod)[
  sapply(train_mod, is.numeric)
]

continuous_vars <- setdiff(
  continuous_vars,
  "HFPEF"
)

# Standardize only the numerical columns using training mean/SD, 
# applied identically to test (no leakage).
scale_cont <- function(X_train, X_test, continuous_vars) {
  
  X_train <- as.data.frame(X_train)
  X_test  <- as.data.frame(X_test)
  
  idx <- which(
    colnames(X_train) %in% continuous_vars
  )
  
  center <- sapply(
    X_train[, idx, drop = FALSE],
    mean
  )
  
  scale_val <- sapply(
    X_train[, idx, drop = FALSE],
    sd
  )
  
  scale_val[scale_val == 0] <- 1
  
  X_train[, idx] <- sweep(
    X_train[, idx, drop = FALSE],
    2, center, "-"
  )
  
  X_train[, idx] <- sweep(
    X_train[, idx, drop = FALSE],
    2, scale_val, "/"
  )
  
  X_test[, idx] <- sweep(
    X_test[, idx, drop = FALSE],
    2, center, "-"
  )
  
  X_test[, idx] <- sweep(
    X_test[, idx, drop = FALSE],
    2, scale_val, "/"
  )
  
  list(
    train = as.matrix(X_train),
    test = as.matrix(X_test)
  )
}

# Helper functions
metrics <- function(cm) {
  TN <- cm["0", "0"]
  FP <- cm["1", "0"]
  FN <- cm["0", "1"]
  TP <- cm["1", "1"]
  
  data.frame(
    Accuracy = (TP + TN) / sum(cm),
    Sensitivity = TP / (TP + FN),
    Specificity = TN / (TN + FP),
    Precision = TP / (TP + FP),
    TP, TN, FP, FN
  )
}

# Test-set evaluation: ROC-AUC, PR-AUC and confusion matrices/metrics at 
# threshold 0.5 and at the Youden threshold chosen on training CV
evaluate <- function(pred, y, label, threshold) {
  
  roc_obj <- roc(y, pred, quiet = TRUE)
  
  cat(
    "\n", label,
    "\nAUC:", round(auc(roc_obj), 4)
  )
  
  pr <- pr.curve(
    scores.class0 = pred[y == 1],
    scores.class1 = pred[y == 0],
    curve = TRUE
  )
  
  cat(
    "\nPR-AUC:", round(pr$auc.integral, 4),
    "\n"
  )
  
  for (thr in c(0.5, threshold)) {
    
    pred_class <- ifelse(pred >= thr, 1, 0)
    
    cm <- table(
      Predicted = factor(
        pred_class,
        levels = c(0, 1)
      ),
      Actual = factor(
        y,
        levels = c(0, 1)
      )
    )
    
    cat(
      "\nThreshold:",
      round(thr, 4),
      "\n"
    )
    
    print(cm)
    print(metrics(cm))
  }
}

# Youden threshold of the full logistic model from out-of-fold predictions 
# (k-fold CV on training set; dummy coding and scaling refit inside each fold)
glm_threshold <- function(
    data, continuous_vars,
    k = 5, seed = 42) {
  
  y <- as.numeric(as.character(data$HFPEF))
  
  set.seed(seed)
  folds <- createFolds(y, k = k, list = TRUE)
  oof <- rep(NA, length(y))
  
  for (fold in folds) {
    
    tr <- data[-fold, ]
    te <- data[fold, ]
    
    Xtr <- model.matrix(
      HFPEF ~ ., tr
    )[, -1, drop = FALSE]
    
    Xte <- model.matrix(
      HFPEF ~ ., te
    )[, -1, drop = FALSE]
    
    sc <- scale_cont(
      Xtr,
      Xte,
      continuous_vars
    )
    
    tr_sc <- as.data.frame(sc$train)
    te_sc <- as.data.frame(sc$test)
    
    tr_sc$HFPEF <- tr$HFPEF
    te_sc$HFPEF <- te$HFPEF
    
    fit <- glm(
      HFPEF ~ .,
      data = tr_sc,
      family = binomial
    )
    
    oof[fold] <- predict(
      fit,
      te_sc,
      type = "response"
    )
  }
  
  as.numeric(
    coords(
      roc(y, oof, quiet = TRUE),
      "best",
      best.method = "youden",
      ret = "threshold"
    )
  )
}

# Youden threshold for model LASSO
# Same procedure for LASSO with fixed lambda (selected beforehand by 
# cv.glmnet on the whole training set), so out-of-fold predictions are slightly optimistic
lasso_threshold <- function(
    X, y, lambda, continuous_vars,
    k = 5, seed = 42) {
  
  set.seed(seed)
  folds <- createFolds(y, k = k, list = TRUE)
  oof <- rep(NA, length(y))
  
  for (fold in folds) {
    
    sc <- scale_cont(
      X[-fold, , drop = FALSE],
      X[fold, , drop = FALSE],
      continuous_vars
    )
    
    fit <- glmnet(
      sc$train,
      y[-fold],
      family = "binomial",
      alpha = 1,
      lambda = lambda
    )
    
    oof[fold] <- as.numeric(
      predict(
        fit,
        newx = sc$test,
        s = lambda,
        type = "response"
      )
    )
  }
  
  as.numeric(
    coords(
      roc(y, oof, quiet = TRUE),
      "best",
      best.method = "youden",
      ret = "threshold"
    )
  )
}

# Model: full logistic regression
X_train <- model.matrix(
  HFPEF ~ ., train_mod
)[, -1, drop = FALSE]

X_test <- model.matrix(
  HFPEF ~ ., test_mod
)[, -1, drop = FALSE]

sc1 <- scale_cont(
  X_train,
  X_test,
  continuous_vars
)

train_sc <- as.data.frame(sc1$train)
test_sc  <- as.data.frame(sc1$test)

train_sc$HFPEF <- train_mod$HFPEF
test_sc$HFPEF  <- test_mod$HFPEF

fit1 <- glm(
  HFPEF ~ .,
  data = train_sc,
  family = binomial
)

pred1 <- predict(
  fit1,
  test_sc,
  type = "response"
)

thr1 <- glm_threshold(
  train_mod,
  continuous_vars
)

evaluate(
  pred1,
  y_test,
  "Model: Full Logistic",
  thr1
)

summary(fit1)

# Model: LASSO Logistic Regression
set.seed(1000)

cv2 <- cv.glmnet(
  sc1$train,
  y_train,
  family = "binomial",
  alpha = 1
)

lambda2 <- cv2$lambda.1se

pred2 <- as.numeric(
  predict(
    cv2,
    newx = sc1$test,
    s = lambda2,
    type = "response"
  )
)

coef2 <- coef(cv2, s = lambda2)

coef_df2 <- data.frame(
  Variable = rownames(coef2)[-1],
  Coefficient = as.numeric(coef2)[-1]
)
coef_df2 <- coef_df2[coef_df2$Coefficient != 0,]
coef_df2$Importance <- abs(coef_df2$Coefficient)

coef_df2$Direction <- ifelse(
  coef_df2$Coefficient > 0,
  "Positive",
  "Negative"
)

print(
  coef_df2[
    order(
      coef_df2$Importance,
      decreasing = TRUE
    ),
  ],
  row.names = FALSE
)

thr2 <- lasso_threshold(
  X_train,
  y_train,
  lambda2,
  continuous_vars
)

evaluate(
  pred2,
  y_test,
  "Model: LASSO Logistic Regression",
  thr2
)

# Model: LASSO Logistic Regression + interactions
X_train4 <- model.matrix(
  HFPEF ~ .^2,
  train_mod
)[, -1, drop = FALSE]

X_test4 <- model.matrix(
  HFPEF ~ .^2,
  test_mod
)[, -1, drop = FALSE]

sc4 <- scale_cont(
  X_train4,
  X_test4,
  continuous_vars
)

set.seed(1000)

cv4 <- cv.glmnet(
  sc4$train,
  y_train,
  family = "binomial",
  alpha = 1
)

lambda4 <- cv4$lambda.1se

pred4 <- as.numeric(
  predict(
    cv4,
    newx = sc4$test,
    s = lambda4,
    type = "response"
  )
)

coef4 <- coef(cv4, s = lambda4)

coef_df4 <- data.frame(
  Variable = rownames(coef4)[-1],
  Coefficient = as.numeric(coef4)[-1]
)

coef_df4 <- coef_df4[coef_df4$Coefficient != 0,]
coef_df4$Importance <- abs(coef_df4$Coefficient)

coef_df4$Direction <- ifelse(
  coef_df4$Coefficient > 0,
  "Positive",
  "Negative"
)

print(
  coef_df4[
    order(
      coef_df4$Importance,
      decreasing = TRUE
    ),
  ],
  row.names = FALSE
)

thr4 <- lasso_threshold(
  X_train4,
  y_train,
  lambda4,
  continuous_vars
)

evaluate(
  pred4,
  y_test,
  "Model: LASSO Logistic Regression + Interactions",
  thr4
)

# FP and FN IDs on test set, for each model
print_errors <- function(pred, y, ids, thr, label) {
  pred_class <- as.integer(pred >= thr)
  fp <- which(pred_class == 1 & y == 0)    # predicted HFpEF, actually control
  fn <- which(pred_class == 0 & y == 1)    # predicted control, actually HFpEF
  
  fmt <- function(idx) {
    if (length(idx) == 0) return("none")
    paste(sprintf("%s (p = %.2f)", ids[idx], pred[idx]), collapse = ", ")
  }
  
  cat(sprintf("\n%s (threshold = %.3f)\n", label, thr))
  cat(sprintf("  FP (%d): %s\n", length(fp), fmt(fp)))
  cat(sprintf("  FN (%d): %s\n", length(fn), fmt(fn)))
}

models <- list(
  "Model: Full Logistic Regression"        = list(pred = pred1, thr = thr1),
  "Model: LASSO Logistic Regression"                = list(pred = pred2, thr = thr2),
  "Model: LASSO Logistic Regression Interactions" = list(pred = pred4, thr = thr4)
)

# Lists false positives and false negatives (patient ID and predicted probability) 
# on the test set for a given threshold
for (m in names(models)) {
  cat("\n ", m, " \n")
  print_errors(models[[m]]$pred, y_test, test_IDs, 0.5,
               "Misclassified patients, fixed threshold")
  print_errors(models[[m]]$pred, y_test, test_IDs, models[[m]]$thr,
               "Misclassified patients, CV Youden threshold")
}
