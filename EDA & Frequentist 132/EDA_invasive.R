# Purpose: exploratory data analysis of the invasive dataset and final cleaning.
#
# Main steps:
#   1. Check that the HFpEF diagnosis is not a deterministic function of
#      PAWP thresholds (rest >= 15 mmHg, exercise >= 25 mmHg).
#   2. Descriptive statistics (mean, median, SD, missing values) of the
#      numerical hemodynamic variables.
#   3. Missing-value analysis per patient (only patient ID 68 has missing
#      values).
#   4. Correlation analysis (matrix, pairs with |r| > 0.70, pairs plot) and
#      removal of the rest variables.
#   5. Outlier flagging (1.5 * IQR rule; flagged only, not removed),
#      histograms and boxplots, overall and stratified by HFpEF.
#   6. Removal of patient ID 68 (missing values in the invasive part).
#
# Input:  data_invasive.csv        (from EDA_complete.R)
# Output: data_invasive_clean.csv  (131 patients; ID, HFPEF, ex_* variables)
# =============================================================================

rm(list = ls())

# Import libraries
library(GGally)
library(ggplot2)

# Import invasive dataset
list <- read.csv("data_invasive.csv",header=T)
data_invasive <- data.frame(list)
colnames(data_invasive)

# Check to prove that HFpEF diagnosis is not deterministic
# Clinical thresholds: PAWP >= 15 mmHg at rest, >= 25 mmHg during exercise.
# If the diagnosis were deterministic, every patient above the threshold would
# have HFpEF = 1 and every patient below it would have HFpEF = 0.
sum(data_invasive$rest_mPAWP >= 15, na.rm = TRUE)
sum(data_invasive$rest_mPAWP >= 15 & data_invasive$HFPEF == 1, na.rm = TRUE)

sum(data_invasive$ex_mPAWP >= 25, na.rm = TRUE)
sum(data_invasive$ex_mPAWP >= 25 & data_invasive$HFPEF == 1, na.rm = TRUE)

sum(data_invasive$rest_mPAWP < 15, na.rm = TRUE)
sum(data_invasive$rest_mPAWP < 15 & data_invasive$HFPEF == 0, na.rm = TRUE)

sum(data_invasive$ex_mPAWP < 25, na.rm = TRUE)
sum(data_invasive$ex_mPAWP < 25 & data_invasive$HFPEF == 0, na.rm = TRUE)

# Divide between numerical and categorical
categorical_vars <- c(
  "HFPEF"
)
data_invasive[categorical_vars] <- lapply(data_invasive[categorical_vars], factor)
cat_invasive <- data_invasive[categorical_vars]

continuous_vars <- c(
  "rest_mPAWP", "rest_mRAP", "rest_CO", "rest_PVR", "ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR"
)
data_invasive[continuous_vars] <- lapply(data_invasive[continuous_vars], as.numeric)
cont_invasive <- data_invasive[continuous_vars]

# Summary function for numerical variables
statistics <- function(x) {
  c(
    Mean = mean(x, na.rm = TRUE), 
    Median = median(x, na.rm = TRUE), 
    Std_Dev = sd(x, na.rm = TRUE),
    NA_Count = sum(is.na(x)),
    NA_Percent = mean(is.na(x)) * 100
  )
}

summary <- t(sapply(cont_invasive, statistics))
print(summary)

# Check how many NA per patient
nan_per_patient <- data.frame(
  patient_id = data_invasive$ID,
  n_NA = apply(data_invasive, 1, function(x) sum(is.na(x))),
  NA_columns = apply(data_invasive, 1, function(x) {
    paste(names(x)[is.na(x)], collapse = ", ")
  })
)

nan_per_patient <- nan_per_patient[nan_per_patient$n_NA > 0, ]
print(nan_per_patient) # just 1 patient has some missing values, ID = 68

# Correlation between numerical and numerical variable
cor_matrix <- cor(cont_invasive, use = "pairwise.complete.obs")
cor_matrix
high_cor_pairs <- which(abs(cor_matrix) > 0.70 & abs(cor_matrix) < 1, arr.ind = TRUE)
pairs_list <- data.frame(
  Var1 = rownames(cor_matrix)[high_cor_pairs[,1]],
  Var2 = colnames(cor_matrix)[high_cor_pairs[,2]],
  Correlation = cor_matrix[high_cor_pairs]
)
pairs_list <- pairs_list[high_cor_pairs[,1] > high_cor_pairs[,2], ] # remove duplicates
print(pairs_list)

# Plot to see correlations
ggpairs(
  cont_invasive,
  upper = list(continuous = wrap("cor", size = 3, digits = 2, use = "pairwise.complete.obs")),
  lower = list(continuous = wrap("points", alpha = 0.3, size = 0.5, color = "#ff6666")),
  diag = list(continuous = wrap("densityDiag"))
) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank()
  )


# Remove rest variables because highly correlated with the exercise ones and because
# it is more interesting to analyze the exercise RHC because more difficult to perform
# and to find in hospitals
cont_invasive$rest_CO <- NULL
cont_invasive$rest_PVR <- NULL
cont_invasive$rest_mPAWP <- NULL
cont_invasive$rest_mRAP <- NULL
data_invasive$rest_CO <- NULL
data_invasive$rest_PVR <- NULL
data_invasive$rest_mPAWP <- NULL
data_invasive$rest_mRAP <- NULL

# Boxplots 
par(mfrow = c(1, 1))
boxplot(cont_invasive, 
        las = 2, 
        col = "lightblue", 
        main = "Variables")

# Extreme values flag
numeric_cols <- names(data_invasive)[sapply(data_invasive, is.numeric) & names(data_invasive) != "ID"]
outliers_list <- list()

for (col in numeric_cols) {
  values <- data_invasive[[col]]
  stats <- boxplot.stats(values)
  outliers <- stats$out
  
  if (length(outliers) == 0) next
  
  idx <- which(values %in% outliers)
  idx <- unique(idx)
  
  if (length(idx) == 0) next
  
  outliers_list[[col]] <- data.frame(
    ID     = data_invasive$ID[idx],
    HFpEF  = data_invasive$HFPEF[idx],
    variable = col,
    value  = values[idx]
  )
}

if (length(outliers_list) > 0) {
  outliers_df <- do.call(rbind, outliers_list)
  rownames(outliers_df) <- NULL
  print(outliers_df)
} else {
  print("No extremes found")
}

# Histograms to check distributions
par(mfrow = c(2, 2))
for (col in names(cont_invasive)) {
  hist(cont_invasive[[col]],
       main = col,
       xlab = col,
       col = "lightblue",
       border = "white")
}

# Boxplots stratified by HFPEF
par(mfrow = c(2, 2))
for (col in names(cont_invasive)) {
  boxplot(cont_invasive[[col]] ~ data_invasive$HFPEF,
          main = col,
          xlab = "HFPEF",
          ylab = col,
          names = c("non-HFpEF (0)", "HFpEF (1)"),
          col = c("lightblue", "#ff9999"))
}

par(mfrow = c(1, 1))

# Remove patient 68 because too many missing values in this invasive part
data_invasive <- data_invasive[data_invasive$ID != 68, ]

write.csv(data_invasive, "data_invasive_clean.csv", row.names = FALSE)
