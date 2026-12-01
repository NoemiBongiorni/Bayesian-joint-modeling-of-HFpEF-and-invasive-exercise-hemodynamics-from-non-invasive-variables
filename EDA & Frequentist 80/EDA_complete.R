# Purpose: merge, explore and transform the invasive and non-invasive
# variables, and export one invasive and one non-invasive dataset.
#
# Main steps:
#   1. Import, removal of clustering labels from previous work, type conversion.
#   2. Merge of the invasive datasets and move of PH, RHF, TR to the
#      non-invasive dataset.
#   3. Descriptive statistics, correlations, chi-squared tests, dot plots.
#   4. Outlier check and removal of patient ID 1.
#   5. Log / square-root transformation of skewed continuous variables.
#   6. Export and re-check of correlations and missing values.
#
# Input:  dataset_patients_binar.txt, dataset_patients_cont.txt,
#         datasetextra.txt
# Output: data_invasive.csv, data_noninvasive.csv
# =============================================================================

rm(list = ls())

# Import libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(GGally)
library(patchwork)

# Import datasets (binary invasive variables, numerical invasive variables, non-invasive variables)
list1 <- read.table("dataset_patients_binar.txt",header=T)
list2 <- read.table("dataset_patients_cont.txt",header=T)
list3 <- read.table("datasetextra.txt",header=T)
dataset_bin <- data.frame(list1)
dataset_cont <- data.frame(list2)
dataset_not_inv <- data.frame(list3)

# Remove clustering results from previous work
dataset_bin <- dataset_bin[ , !(names(dataset_bin) %in% 
                                  c("out_k", "out_hier", "out_k_scaled", "out_hier_scaled"))]
dataset_cont <- dataset_cont[ , !(names(dataset_cont) %in% 
                                  c("out_k", "out_hier", "out_k_scaled", "out_hier_scaled"))]
dataset_not_inv <- dataset_not_inv[ , !(names(dataset_not_inv) %in% 
                                    c("out.k", "out.hier", "out.k.scaled", "out.hier.scaled"))]


# Convert columns but ID in dataset_bin to factors (categorical)
dataset_bin[ , setdiff(names(dataset_bin), "ID")] <- 
  lapply(dataset_bin[ , setdiff(names(dataset_bin), "ID")], as.factor)

# Convert columns but ID in dataset_cont to numeric (continuous)
dataset_cont[ , setdiff(names(dataset_cont), "ID")] <- 
  lapply(dataset_cont[ , setdiff(names(dataset_cont), "ID")], as.numeric)

# Inner merge by ID: only patients present in both files are kept
dataset_inv <- merge(dataset_bin, dataset_cont, by = "ID")

# Convert columns in dataset_not_inv to factors (categorical)
# AFIB is ordered (no < parox < persist < perman); 
# H2FPEF and HFAPEFF are multi-level scores treated as factors here
cat_cols <- c("MALE", "SR", "AFIB", "IT", "PM", "OBESITY", "HYPERTENSION",
              "DIABETES", "CAD", "COPD", "IM", "H2FPEF", "HFAPEFF")

dataset_not_inv$AFIB <- factor(dataset_not_inv$AFIB, 
                               levels = c("no", "parox", "persist", "perman"))

dataset_not_inv[cat_cols] <- lapply(dataset_not_inv[cat_cols], as.factor)

# Move non invasively measured variables from inv dataset to not_inv dataset (clinically approved)
cols_to_move <- c("PH.x", "RHF.x", "TR.x",
                  "PH.y", "RHF.y", "TR.y",
                  "PH", "RHF", "TR")
dataset_not_inv <- dataset_not_inv %>%
  left_join(
    dataset_inv %>% select(ID, all_of(cols_to_move)),
    by = "ID"
  )
dataset_inv <- dataset_inv %>%
  select(-all_of(cols_to_move))

colnames(dataset_inv)
colnames(dataset_not_inv)

# Summaries for numerical variables
dataset_not_inv_cont <- dataset_not_inv[, names(dataset_not_inv) == "ID" | sapply(dataset_not_inv, is.numeric)]
dataset_not_inv_bin <- dataset_not_inv[, names(dataset_not_inv) == "ID" | 
                                         sapply(dataset_not_inv, is.factor) | 
                                         sapply(dataset_not_inv, is.character)]
dataset_not_inv_bin <- as.data.frame(lapply(dataset_not_inv_bin, as.factor))

statsitics <- function(x) {
  c(
    Mean = mean(x, na.rm = TRUE), 
    Median = median(x, na.rm = TRUE), 
    Std_Dev = sd(x, na.rm = TRUE),
    NA_Count = sum(is.na(x)),
    NA_Percent = mean(is.na(x)) * 100
  )
}

summary <- t(sapply(dataset_not_inv_cont, statsitics))
print(summary)
summary <- t(sapply(dataset_cont, statsitics))
print(summary)

# Summaries for categorical variables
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

summary_cat <- lapply(dataset_not_inv_bin, statistics_cat)
print(summary_cat)
summary_cat <- lapply(dataset_bin, statistics_cat)
print(summary_cat)

# Correlation between numerical and numerical variable
cor_matrix <- cor(dataset_not_inv_cont %>% select(-ID), use = "pairwise.complete.obs")
high_cor_pairs <- which(abs(cor_matrix) > 0.70 & abs(cor_matrix) < 1, arr.ind = TRUE)
pairs_list <- data.frame(
  Var1 = rownames(cor_matrix)[high_cor_pairs[,1]],
  Var2 = colnames(cor_matrix)[high_cor_pairs[,2]],
  Correlation = cor_matrix[high_cor_pairs]
)
pairs_list <- pairs_list[high_cor_pairs[,1] > high_cor_pairs[,2], ] # remove duplicates
print(pairs_list)

# Plots to graphically see correlation
ggpairs(
  dataset_not_inv_cont %>% select(-ID),
  upper = list(continuous = wrap("cor", size = 3, digits = 2, use = "pairwise.complete.obs")),
  lower = list(continuous = wrap("points", alpha = 0.3, size = 0.5, color = "#ff6666")),
  diag = list(continuous = wrap("densityDiag"))
) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank()
  )

# Relevant one: corr between PROBNP and BNP = 0.7270978

# Correlation between categorical and categorical variable 
dataset_not_inv_bin_temp <- dataset_not_inv_bin %>% select(-ID)
n_cat <- ncol(dataset_not_inv_bin_temp)
p_val_matrix <- matrix(1, n_cat, n_cat, 
                       dimnames = list(names(dataset_not_inv_bin_temp), 
                                       names(dataset_not_inv_bin_temp)))

for (i in 1:(n_cat - 1)) {
  for (j in (i + 1):n_cat) {
    test_result <- chisq.test(dataset_not_inv_bin_temp[[i]], 
                              dataset_not_inv_bin_temp[[j]])
    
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

print(significant_assoc) # no variables removed at this stage

# Barplots
dataset_dots <- dataset_not_inv_bin %>%
  select(ID, AFIB, SR) %>%
  mutate(AFIB = factor(AFIB, levels = c("no", "parox", "persist", "perman")),
         SR = as.factor(SR)) %>%
  arrange(desc(AFIB), desc(SR)) %>%  
  slice(1:50) %>%
  mutate(ID = factor(ID, levels = rev(unique(ID)))) %>%
  pivot_longer(cols = c(AFIB, SR), names_to = "Variabile", values_to = "Valore")

ggplot(dataset_dots, aes(x = Variabile, y = ID, color = Valore)) +
  geom_point(size = 3.5, alpha = 0.9) + 
  scale_color_manual(values = c(
    "no"      = "#D3D3D3", 
    "parox" = "#ffb2b2",
    "persist"  = "#ff6666",
    "perman"   = "#800000",
    "0"            = "#D3D3D3",
    "1"            = "#4682B4" 
  )) +
  theme_minimal() +
  labs(title = "AFIB vs SR (Top 50 Cases)",
       x = "Variable",
       y = "ID",
       color = "Legend") +
  theme(
    axis.text.y = element_text(size = 6),
    panel.grid.major.x = element_blank(),
    legend.title = element_text(face = "bold")
  )

# Dot plot of PH vs PH.x (top 50 patients): visual check of whether they carry the same information
dataset_bin_plot <- dataset_not_inv_bin %>%
  select(ID, PH, PH.x) %>%
  mutate(PH = as.factor(PH), 
         PH.x = as.factor(PH.x)) %>%
  arrange(desc(PH), desc(PH.x)) %>%  
  slice(1:50) %>%
  mutate(ID = factor(ID, levels = rev(unique(ID)))) %>%
  pivot_longer(cols = c(PH, PH.x), names_to = "Variabile", values_to = "Valore")

# Dot plot of the two clinical scores H2FPEF and HFAPEFF (top 50 patients); factors converted back to numeric for ordering
dataset_bin_plot <- dataset_bin_plot %>%
  mutate(Valore_Colore = case_when(
    Valore == "0" ~ "no",
    Valore == "1" & Variabile == "PH" ~ "PH yes",
    Valore == "1" & Variabile == "PH.x" ~ "PH.x yes"
  ))

plot_ph_rhf <- ggplot(dataset_bin_plot, aes(x = Variabile, y = ID, color = Valore_Colore)) +
  geom_point(size = 3.5, alpha = 0.9) + 
  scale_color_manual(values = c(
    "no"      = "#D3D3D3",
    "PH yes"  = "#E67E22",
    "PH.x yes" = "#2E86C1"
  )) +
  theme_minimal() +
  labs(title = "PH vs PH.x",
       x = "Variable",
       y = "ID",
       color = "Legend") +
  theme(
    axis.text.y = element_text(size = 6),
    panel.grid.major.x = element_blank(),
    legend.title = element_text(face = "bold")
  )
print(plot_ph_rhf)

dataset_bin_plot <- dataset_not_inv_bin %>%
  select(ID, H2FPEF, HFAPEFF) %>%
  mutate(
    H2FPEF = as.numeric(as.character(H2FPEF)),
    HFAPEFF = as.numeric(as.character(HFAPEFF))
  ) %>%
  arrange(desc(H2FPEF), desc(HFAPEFF)) %>%  
  slice(1:50) %>%
  mutate(ID = factor(ID, levels = rev(unique(ID)))) %>%
  pivot_longer(cols = c(H2FPEF, HFAPEFF), 
               names_to = "Score_Type", 
               values_to = "Punteggio")

plot_scores_red <- ggplot(dataset_bin_plot, aes(x = Score_Type, y = ID, color = factor(Punteggio))) +
  geom_point(size = 3, alpha = 0.9) + 
  scale_color_manual(values = colorRampPalette(c("#FFCCCC", "#800000"))(length(unique(dataset_bin_plot$Punteggio)))) +
  theme_minimal() +
  labs(title = "H2FPEF vs HFAPEFF",
       x = "Variable",
       y = "ID",
       color = "Legend") +
  theme(
    axis.text.y = element_text(size = 7),
    axis.text.x = element_text(face = "bold"),
    panel.grid.major.x = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

print(plot_scores_red)

# Boxplots 
par(mfrow = c(1, 1))
boxplot(dataset_not_inv_cont %>% select(-ID), 
        las = 2, 
        col = "lightblue", 
        main = "Variables")

dataset_full <- merge(dataset_not_inv_bin, dataset_not_inv_cont, by = "ID", all.x = TRUE)
dataset_full <- dataset_full %>%
  mutate(ID = as.integer(as.character(ID))) %>%
  left_join(dataset_bin %>% mutate(ID = as.integer(ID)) %>% select(ID, HFpEF), by = "ID")

# Extreme values check
numeric_cols <- names(dataset_full)[sapply(dataset_full, is.numeric) & names(dataset_full) != "ID"]
outliers_list <- list()

for (col in numeric_cols) {
  values <- dataset_full[[col]]
  stats <- boxplot.stats(values)
  outliers <- stats$out
  
  if (length(outliers) == 0) next
  
  idx <- which(values %in% outliers)
  idx <- unique(idx)
  
  if (length(idx) == 0) next
  
  outliers_list[[col]] <- data.frame(
    ID     = dataset_full$ID[idx],
    HFpEF  = dataset_full$HFpEF[idx],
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

dataset_full <- dataset_full[dataset_full$ID != 1, ]
dataset_not_inv_cont <- dataset_not_inv_cont[dataset_not_inv_cont$ID != 1, ]
dataset_not_inv_bin <- dataset_not_inv_bin[dataset_not_inv_bin$ID != 1, ]
dataset_inv <- dataset_inv[dataset_inv$ID != 1, ]

# Histrograms to check distributions
par(mfrow = c(3, 4))
for (col in names(dataset_not_inv_cont)) {
  if (col == "ID") next
  hist(dataset_not_inv_cont[[col]],
       main = col,
       xlab = col,
       col = "lightblue",
       border = "white")
}

# Transformation of variables:
# Log for highly asymmetric
dataset_not_inv_cont <- dataset_not_inv_cont %>%
  mutate(
    CREAT_log  = log(CREAT),
    BNP_log    = log(BNP),
    PROBNP_log = log(PROBNP)
  )

# Sqrt for asymmetric
dataset_not_inv_cont <- dataset_not_inv_cont %>%
  mutate(
    AGE_sqrt  = sqrt(AGE),
    BMI_sqrt  = sqrt(BMI),
    LVMI_sqrt = sqrt(LVMI),
    LAVI_sqrt = sqrt(LAVI),
    PASP_sqrt = sqrt(PASP)
  )

vars_to_transform <- c(
  "HB", "LVEF", "Ee",
  "CREAT_log", "BNP_log", "PROBNP_log",
  "AGE_sqrt", "BMI_sqrt", "LVMI_sqrt", "LAVI_sqrt", "PASP_sqrt")

dataset_not_inv_cont_transformed <- dataset_not_inv_cont %>%
  select(-CREAT, -BNP, -PROBNP, -AGE, -BMI, -LVMI, -LAVI, -PASP) %>%
  mutate(across(all_of(vars_to_transform)))

# New histograms 
par(mfrow = c(3, 4))
for (v in vars_to_transform) {
  hist(as.numeric(dataset_not_inv_cont_transformed[[v]]), main = v, xlab = "", col = "lightblue", border = "white")
}
par(mfrow = c(1, 1))
boxplot(dataset_not_inv_cont_transformed %>% select(-ID), 
        las = 2, 
        col = "lightblue", 
        main = "Standardized Variables",
        cex.axis = 0.6)

data_noninvasive <- merge(dataset_not_inv_bin, dataset_not_inv_cont_transformed, by = "ID", all.x = TRUE)

data_noninvasive <- data_noninvasive %>%
  mutate(ID = as.integer(as.character(ID))) %>%
  left_join(dataset_bin %>% mutate(ID = as.integer(ID)) %>% select(ID, HFpEF), by = "ID")

write.csv(dataset_inv, "data_invasive.csv", row.names = FALSE)
# Final non-invasive dataset: categorical variables + transformed continuous variables + HFpEF target
write.csv(data_noninvasive, "data_noninvasive.csv", row.names = FALSE)

# Re-check correlations after transformation and removal of patient ID 1
# Correlation numerical vs numerical
cor_matrix_trans <- cor(dataset_not_inv_cont_transformed %>% select(-ID), use = "pairwise.complete.obs")
high_cor_pairs_trans <- which(abs(cor_matrix_trans) > 0.70 & abs(cor_matrix_trans) < 1, arr.ind = TRUE)
pairs_list_trans <- data.frame(
  Var1 = rownames(cor_matrix_trans)[high_cor_pairs_trans[,1]],
  Var2 = colnames(cor_matrix_trans)[high_cor_pairs_trans[,2]],
  Correlation = cor_matrix_trans[high_cor_pairs_trans]
)
pairs_list_trans <- pairs_list_trans[high_cor_pairs_trans[,1] > high_cor_pairs_trans[,2], ]
print(pairs_list_trans)

# Correlation categorical vs categorical
dataset_not_inv_bin_temp <- dataset_not_inv_bin %>% select(-ID)
n_cat <- ncol(dataset_not_inv_bin_temp)
p_val_matrix <- matrix(1, n_cat, n_cat, dimnames = list(names(dataset_not_inv_bin_temp), names(dataset_not_inv_bin_temp)))

for (i in 1:(n_cat - 1)) {
  for (j in (i + 1):n_cat) {
    test_result <- chisq.test(dataset_not_inv_bin_temp[[i]], dataset_not_inv_bin_temp[[j]])
    p_val_matrix[i,j] <- p_val_matrix[j,i] <- test_result$p.value
  }
}
significant_assoc_trans <- subset(as.data.frame(as.table(p_val_matrix)), Freq < 0.01 & Var1 != Var2)
significant_assoc_trans <- significant_assoc_trans[as.numeric(significant_assoc_trans$Var1) < as.numeric(significant_assoc_trans$Var2), ]
print(significant_assoc_trans[order(significant_assoc_trans$Freq), ])

# Count and list missing values per patient (original scale, after removal of ID 1); 
# only patients with at least one NA are shown
nan_per_patient <- data.frame(
  patient_id = dataset_full$ID,
  n_NA = apply(dataset_full, 1, function(x) sum(is.na(x))),
  NA_columns = apply(dataset_full, 1, function(x) {
    paste(names(x)[is.na(x)], collapse = ", ")
  })
)

nan_per_patient <- nan_per_patient[nan_per_patient$n_NA > 0, ]
print(nan_per_patient)
# No patient removed: residual NAs are handled at the imputation stage
