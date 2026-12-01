# Purpose: exploratory data analysis of the non-invasive dataset and final
# cleaning.
#
# Main steps:
#   1. Descriptive statistics of continuous variables (mean, median, SD,
#      missing values) and frequency tables of categorical variables
#      (HFPEF, SEX, AF).
#   2. Missing-value analysis per patient.
#   3. Association analysis:
#        - numerical vs numerical: Pearson correlation matrix, pairs with
#          |r| > 0.70, pairs plot;
#        - categorical vs categorical: pairwise chi-squared tests;
#        - numerical vs categorical: stratified boxplots.
#   4. Outlier flagging (1.5 * IQR rule; flagged only, not removed),
#      boxplots and histograms.
#   5. Log transformation of proBNP to reduce right skewness.
#   6. Removal of patient ID 68, to keep the same 131 patients as in the
#      invasive dataset.
#
# Input:  data_noninvasive.csv        (from EDA_complete.R)
# Output: data_noninvasive_clean.csv  (131 patients; ID, HFPEF, SEX, AGE, BSA,
#                                      log-transformed proBNP, AF, VO2 peak,
#                                      VE/VCO2 slope, AT%)
# =============================================================================

rm(list = ls())

# Import libraries
library(GGally)
library(ggplot2)

# Import dataset
list <- read.csv("data_noninvasive.csv",header=T)
data_noninvasive <- data.frame(list)
colnames(data_noninvasive)

# Divide between numerical and categorical
categorical_vars <- c(
  "HFPEF", "SEX", "AF"
)
data_noninvasive[categorical_vars] <- lapply(data_noninvasive[categorical_vars], factor)
cat_noninvasive <- data_noninvasive[categorical_vars]

continuous_vars <- c(
  "AGE", "BSA", "proBNP",
  "VO2.PICCO..ML.KG.MIN.", "VE.VCO2.slope", "AT.."
)
data_noninvasive[continuous_vars] <- lapply(data_noninvasive[continuous_vars], as.numeric)
cont_noninvasive <- data_noninvasive[continuous_vars]

# Summaries for both numerical and binary variables
statistics <- function(x) {
  c(
    Mean = mean(x, na.rm = TRUE), 
    Median = median(x, na.rm = TRUE), 
    Std_Dev = sd(x, na.rm = TRUE),
    NA_Count = sum(is.na(x)),
    NA_Percent = mean(is.na(x)) * 100
  )
}

summary <- t(sapply(cont_noninvasive, statistics))
print(summary)

statistics_cat <- function(x) {
  tbl <- table(x, useNA = "ifany")
  prop <- prop.table(tbl) * 100
  na_count <- sum(is.na(x))
  na_pct <- mean(is.na(x)) * 100
  list(
    Frequencies = tbl,
    Percentages = round(prop, 2),
    NA_Count    = na_count,
    NA_Percent  = round(na_pct, 2)
  )
}

summary_cat <- lapply(cat_noninvasive, statistics_cat)
print(summary_cat)

# Check how many NA per patient
nan_per_patient <- data.frame(
  patient_id = data_noninvasive$ID,
  n_NA = apply(data_noninvasive, 1, function(x) sum(is.na(x))),
  NA_columns = apply(data_noninvasive, 1, function(x) {
    paste(names(x)[is.na(x)], collapse = ", ")
  })
)

nan_per_patient <- nan_per_patient[nan_per_patient$n_NA > 0, ]

print(nan_per_patient)

# Correlation between numerical and numerical variable
cor_matrix <- cor(cont_noninvasive, use = "pairwise.complete.obs")
print(cor_matrix)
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
  cont_noninvasive,
  upper = list(continuous = wrap("cor", size = 3, digits = 2, use = "pairwise.complete.obs")),
  lower = list(continuous = wrap("points", alpha = 0.3, size = 0.5, color = "#ff6666")),
  diag = list(continuous = wrap("densityDiag"))
) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank()
  )

# Correlation between categorical and categorical variable 
# Flag categorical variables with at least one level with fewer than 5 observations
names(which(sapply(data_noninvasive[, categorical_vars], function(x) {
  counts <- table(x, useNA = "no")
  min(counts) < 5
})))

# Check that all categorical variables have at least two different values
sapply(data_noninvasive[, categorical_vars], function(x) length(unique(na.omit(x))))
cat_noninvasive_temp <- cat_noninvasive
n_cat <- ncol(cat_noninvasive_temp)
p_val_matrix <- matrix(1, n_cat, n_cat, 
                       dimnames = list(names(cat_noninvasive_temp), 
                                       names(cat_noninvasive_temp)))

for (i in 1:(n_cat - 1)) {
  for (j in (i + 1):n_cat) {
    test_result <- chisq.test(cat_noninvasive_temp[[i]], 
                              cat_noninvasive_temp[[j]])
    
    p_val <- test_result$p.value
    
    p_val_matrix[i,j] <- p_val
    p_val_matrix[j,i] <- p_val
  }
}

chi_pairs <- as.data.frame(as.table(p_val_matrix))
significant_assoc <- subset(chi_pairs, Freq < 0.01 & Var1 != Var2)
significant_assoc <- significant_assoc[as.numeric(significant_assoc$Var1) < as.numeric(significant_assoc$Var2), ]

colnames(significant_assoc) <- c("Var_Cat_1", "Var_Cat_2", "P_Value")
significant_assoc <- significant_assoc[order(significant_assoc$P_Value), ]
print(significant_assoc) # print just couples whose p-value is < 0.01

# Correlation between numerical and categorical variable
# Done graphically through stratified boxplots
categorical_vars <- c("HFPEF", "SEX", "AF")
continuous_vars <- c(
  "AGE", "BSA", "proBNP",
  "VO2.PICCO..ML.KG.MIN.", "VE.VCO2.slope", "AT.."
)

# Insert labels to have more readable plots
hist_labels <- c(
  "AGE" = "AGE",
  "BSA" = "BSA",
  "proBNP" = "proBNP",
  "VO2.PICCO..ML.KG.MIN." = "VO2_PICCO",
  "VE.VCO2.slope" = "VE_VCO2_slope",
  "AT.." = "AT%")

for (cat_var in categorical_vars) {
  par(mfrow = c(2, 3))
  for (cont_var in continuous_vars) {
    boxplot(
      data_noninvasive[[cont_var]] ~ data_noninvasive[[cat_var]],
      main = paste(hist_labels[cont_var], "by", cat_var),
      xlab = cat_var,
      ylab = cont_var,
      col  = c("lightblue", "salmon")
    )
  }
  par(mfrow = c(1, 1))
}

# Visual inspection only: no evident association between numerical and categorical variables

# Boxplots 
par(mar = c(9, 4, 4, 2) + 0.1)
boxplot(cont_noninvasive, 
        names = hist_labels[names(cont_noninvasive)],
        las = 2, 
        col = "lightblue", 
        main = "Variables",
        cex.axis = 0.75)
par(mfrow = c(1, 1))
boxplot(cont_noninvasive, 
        names = hist_labels[names(cont_noninvasive)],
        las = 2, 
        col = "lightblue", 
        main = "Variables",
        cex.axis = 0.6,
        ylim = c(0,90))

# Extreme values flag
numeric_cols <- names(data_noninvasive)[sapply(data_noninvasive, is.numeric) & names(data_noninvasive) != "ID"]
outliers_list <- list()

for (col in numeric_cols) {
  values <- data_noninvasive[[col]]
  stats <- boxplot.stats(values)
  outliers <- stats$out
  
  if (length(outliers) == 0) next
  
  idx <- which(values %in% outliers)
  idx <- unique(idx)
  
  if (length(idx) == 0) next
  
  outliers_list[[col]] <- data.frame(
    ID     = data_noninvasive$ID[idx],
    HFpEF  = data_noninvasive$HFPEF[idx],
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

# Histrograms to check distributions
num_vars <- ncol(cont_noninvasive)
par(mfrow = c(2, 3))
for (col in names(cont_noninvasive)) {
  hist(cont_noninvasive[[col]],
       main = hist_labels[col],
       xlab = hist_labels[col],
       col = "lightblue",
       border = "white")
}

# ProBNP transformation to make it more symmetric (log)
cont_noninvasive$proBNP <- log(cont_noninvasive$proBNP)
data_noninvasive$proBNP <- log(data_noninvasive$proBNP)

hist_labels <- c(
  "AGE" = "AGE",
  "BSA" = "BSA",
  "proBNP" = "log(proBNP)",
  "VO2.PICCO..ML.KG.MIN." = "VO2_PICCO",
  "VE.VCO2.slope" = "VE_VCO2_slope",
  "AT.." = "AT%")

num_vars <- ncol(cont_noninvasive)
par(mfrow = c(2, 3))
for (col in names(cont_noninvasive)) {
  hist(cont_noninvasive[[col]],
       main = hist_labels[col],
       xlab = hist_labels[col],
       col = "lightblue",
       border = "white")
}

# Remove patient 68 because too many missing values in the invasive part
data_noninvasive <- data_noninvasive[data_noninvasive$ID != 68, ]

write.csv(data_noninvasive, "data_noninvasive_clean.csv", row.names = FALSE)
