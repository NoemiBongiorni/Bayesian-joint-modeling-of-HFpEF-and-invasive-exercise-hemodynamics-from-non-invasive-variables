# Purpose: cleaning and structuring of the clinical dataset (132 patients,
# 276 initial variables).
#
# Main steps:
#   1. Encoding of categorical variables into binary/numeric form
#      (SEX, RITMO, PM, EOV, MANCA DIURETICO) and creation of the HFPEF
#      target from the diagnosis columns.
#   2. Removal of unusable variables: information collected after RHC
#      (potential data leakage), redundant or derived columns, and
#      variables not relevant for the clinicians.
#   3. Resolution of duplicated columns (BSA, BMI, RVEF, CO_METHOD, ...).
#   4. Selection of the invasive variables suggested by the
#      clinicians (PAWP, RAP, PVR, CO at rest and during exercise).
#   5. Removal of columns with more than 40% missing values.
#   6. Split into two final datasets: non-invasive and invasive.
#
# Input:  complete_dataset.xlsx (the original one given by the clinicians)
# Output: data_aba.csv           (ID, HFPEF, ABA SCORE: used only for the final comparison with the model)
#         data_noninvasive.csv   (non-invasive variables)
#         data_invasive.csv      (invasive variables from RHC)
# =============================================================================

rm(list = ls())

# Import libraries
library(readxl)

# Import dataset
data <- read_excel("complete_dataset.xlsx") # 132x276

# The following steps are preprocessing steps, with the objective of structuring better
# the provided data

# Make SEX categorical, 0 for males, 1 for females
data$SEX <- ifelse(data$SEX == "M", 0, 1)

# Remove BIRTH and DATE_CATH because there is their difference in AGE
data$BIRTH <- NULL
data$DATE_CATH <- NULL

# Create dummy just for target HFpEF, insert it after AGE and remove all other diagnosis (done after RHC)
hfpef_flag <- apply(data[, c("DIAGNOSI", "DIAGNOSI2", "DIAGNOSIS_3", "diagnosis_4")], 1,
                    function(x) as.integer(any(x == "HFPEF", na.rm = TRUE)))

pos_age <- which(names(data) == "AGE")
sx <- data[, 1:pos_age]
dx <- data[, (pos_age + 1):ncol(data)]
data <- cbind(sx, HFPEF = hfpef_flag, dx)

data$DIAGNOSI <- NULL
data$DIAGNOSI2 <- NULL
data$DIAGNOSIS_3 <- NULL
data$diagnosis_4 <- NULL

# Remove column HFpEF_NOPEF because clinicians told me it was not the one to use
data$HFpEF_NOPEF <- NULL

# The column 'SUPRIGHT' indicates an info obtained after RHC, so remove it
data$SUPRIGHT <- NULL

# Make the column 'MANCA DIURETICO' binary
data$'MANCA DIURETICO' <- ifelse(data$'MANCA DIURETICO' == "X", 1, 0)
data$'MANCA DIURETICO'[is.na(data$'MANCA DIURETICO')] <- NA

# Remove PAHTHERAPY_YN because completed after diagnosis
data$PAHTHERAPY_YN <- NULL

# Remove height and weight because I keep only BMI
data$H <- NULL
data$PESO <- NULL
data$altezza <- NULL
data$peso <- NULL

# Save a small dataset with ID, HFPEF and ABA score, to be reused at the end
# to interpret and compare the model, then remove ABA score from the main dataset
data_aba <- data[, c("ID", "HFPEF", "ABA SCORE")]
data_aba[data_aba == "NA" | data_aba == "na" | data_aba == "nan"] <- NA
write.csv(data_aba, "data_aba.csv", row.names = FALSE)
sum(is.na(data$'ABA SCORE')=='TRUE')
sum(is.na(data$'ABA SCORE')=='FALSE')
data$'ABA SCORE' <- NULL

# Inspect column DIURETIC_DOSE
data$'DIURETIC_DOSE'
# It is a very unordered column, so remove it
data$'DIURETIC_DOSE' <- NULL

# Remove DATE_LASTFU because not relevant for the model
data$'DATE_LASTFU' <- NULL

# Remove EVENT_YN because too many unique values and all non uniform, they
# represent different events happened to patients
unique(data$'EVENT_YN')
data$'EVENT_YN'
data$'EVENT_YN' <- NULL

# Rename the column LA min with ex_LA min in line with the others
names(data)[names(data) == "LA min"] <- "ex_LA min"

# Make the column 'RITMO (RS,AF)' binary, RS = 1, AF = 0
data$'RITMO (RS, AF)'
data$'RITMO (RS, AF)' <- ifelse(tolower(data$'RITMO (RS, AF)') == "rs", 1,
                            ifelse(tolower(data$'RITMO (RS, AF)') == "fa", 0, NA))

# Make the column 'PM (SI/NO)' binary
data$'PM (SI/NO)'
data$'PM (SI/NO)' <- ifelse(tolower(data$'PM (SI/NO)') == "pm" | tolower(data$'PM (SI/NO)') == "si", 1,
                  ifelse(tolower(data$'PM (SI/NO)') == "no", 0, NA))

# The column 'EOV' is categorical but very unordered (si, no, 0, 1, 0.5, solo a riposo...) so
# transform it to ohe with 3 levels (clinically approved)
data$EOV <- ifelse(
  is.na(data$EOV), NA,
  ifelse(toupper(trimws(data$EOV)) %in% c("NO", "0"), 0,
         ifelse(trimws(data$EOV) == "0.5", 0.5,
                ifelse(toupper(trimws(data$EOV)) %in% c("SI", "1", "SOLO A RIPOSO"), 1, NA)))
)
data$'EOV'

# Inspect all remaining columns
colnames(data)

# Remove all the invasive variables and just keep the 4 interesting ones 
# under clinicians' advice (I keep them both for rest and for exercise)
keep_cols <- c("ex_mPAWP", "ex_mRAP", "ex_PVR", "ex_CO",
               "rest_mPAWP", "rest_mRAP", "rest_PVR", "rest_CO")
rhc_cols <- grep("^(rest|ex|delta)", names(data), value = TRUE)
cols_to_remove <- setdiff(rhc_cols, keep_cols)
data <- data[, !(names(data) %in% cols_to_remove)]

# Remove columns that indicate the exercise phase since it is already encoded in the columns name
data <- data[, !grepl("^EXERCISE_PHASE|^EXERCISE$", names(data))]

# Function to check duplicated columns
check_duplicates <- function(data, col1, col2) {
  cat("=====", col1, "vs", col2, "=====\n")
  
  identical_check <- identical(data[[col1]], data[[col2]])
  cat("Identical:", identical_check, "\n")
  
  # Rows where both are not NA and values differ
  both_not_na <- !is.na(data[[col1]]) & !is.na(data[[col2]])
  diff_rows <- which(both_not_na & (data[[col1]] != data[[col2]]))
  cat("Rows with different values (both non-NA):", length(diff_rows), "\n")
  
  if (length(diff_rows) > 0) {
    cat("Different rows:\n")
    print(data[diff_rows, c("ID", col1, col2)])
  }
  
  # Asymmetric NAs
  na_only1 <- which(is.na(data[[col1]]) & !is.na(data[[col2]]))
  na_only2 <- which(!is.na(data[[col1]]) & is.na(data[[col2]]))
  
  cat("NA only in", col1, ":", length(na_only1), "\n")
  cat("NA only in", col2, ":", length(na_only2), "\n")
  
  if (length(na_only1) > 0) {
    cat("Rows where", col1, "is NA but", col2, "is not:\n")
    print(data[na_only1, c("ID", col1, col2)])
  }
  if (length(na_only2) > 0) {
    cat("Rows where", col2, "is NA but", col1, "is not:\n")
    print(data[na_only2, c("ID", col1, col2)])
  }
  
  cat("\n")
}

# Now check if some columns which are present more than one time are actually
# identical or represent different information

# BSA --> identical so keep just one
check_duplicates(data, "BSA...97", "BSA...198")
data$BSA...97 <- NULL
names(data)[names(data) == "BSA...198"] <- "BSA"

# BMI
check_duplicates(data, "BMI...17", "BMI...96")
# just one different value: for patient with ID = 61, his correct BMI is 20.7 so correct and keep just BMI...96 which is the correct value
data$BMI...17 <- NULL
names(data)[names(data) == "BMI...96"] <- "BMI"

# ex_WATT --> identical so keep just one
check_duplicates(data, "ex_WATT...140", "ex_WATT...160")
data$ex_WATT...140 <- NULL
names(data)[names(data) == "ex_WATT...160"] <- "ex_WATT"

# Remove column 'WATT' because all zeros
data$'WATT' <- NULL

# RVEFrest --> identical so keep just one
check_duplicates(data, "RVEFrest><50%...35", "RVEFrest><50%...148")
data$'RVEFrest><50%...35' <- NULL
names(data)[names(data) == "RVEFrest><50%...148"] <- "RVEFrest><50%"

# CO_METHOD --> identical so keep just one
check_duplicates(data, "CO_METHOD...131", "CO_METHOD...224")
data$'CO_METHOD...131' <- NULL
names(data)[names(data) == "CO_METHOD...224"] <- "CO_METHOD"

colnames(data)

# Remove more columns not useful for the models
data$'FASE CONSIDERATA EX1/PEAK' <- NULL
data$'deltaEX-R' <- NULL
data$'CO_METHOD' <- NULL
data$'DEL_VRTR_RPEak' <- NULL

# Remove also these because they are derived from the corresponding continuous, i.e. 
# they are 1 2 3 4 depending on the range of the corresponding continuous variable
cols_remove <- c("NEWrest_CLASS_ECHO_volreg30456075ml",
                 "NEWex_CLASS_ECHO_volreg30456075ml",
                 "NEWrest_CLASS_ECHO_FRreg1550%",
                 "NEWex_CLASS_ECHO_FRreg1550%",
                 "rest_CLASS_ECHO_volreg1530456075ml...47",
                 "rest_CLASS_ECHO_volreg1530456075ml...49",
                 "EX_CLASS_ECHO_volreg1530456075ml...48",
                 "EX_CLASS_ECHO_volreg1530456075ml...155",
                 "rest_CLASS_ECHO_FRreg2545%",
                 "EX_CLASS_ECHO_FRreg2545%",
                 "rest_CLASS_CMR_volreg3060ML_012",
                 "CLASS_CMR_volreg3060ML_012",
                 "rest_CLASS_CMR_FRACreg3050%_012",
                 "CLASS_CMR_FRACreg3050%_012",
                 "GROUPCHANGECLASS",
                 "RVEFrest><50%",
                 "RVEFpeak><50%")

data <- data[, !names(data) %in% cols_remove]
colnames(data)

data[data == "NA" | data == "na"| data == "nan"] <- NA

# Now check the percentage on NA for each column to see if some have to be removed a priori
na_percent <- colMeans(is.na(data)) * 100
na_percent
na_percent[na_percent > 40]
# I would remove all these columns
remove_cols <- names(na_percent[na_percent > 40])
data <- data[, !names(data) %in% remove_cols]

# Remove also VO2 % PRED because same info as VO2 PICCO but normalized (clinical suggestion)
data$`VO2 % PRED` <- NULL

# Now the final dataset has 132 observations for 18 variables

table(data$HFPEF) # 52 patients without HFpEF and 80 with HFpEF

# Now separate in non-invasive one and invasive one
colnames(data)
# Non-invasive subdataset
noninv_cols <- c(
  "ID", "HFPEF",
  "SEX", "AGE", "BSA", "proBNP", "AF",
  "VO2 PICCO (ML/KG/MIN)", "VE/VCO2 slope", "AT %"
)
data_noninvasive <- data[, noninv_cols]

# Invasive subdataset
invasive_cols <- c(
  "ID", "HFPEF",
  "rest_mPAWP", "rest_mRAP", "rest_CO", "rest_PVR",
  "ex_mPAWP", "ex_mRAP", "ex_CO", "ex_PVR"
)
data_invasive <- data[, invasive_cols]

# All original columns should be accounted for (ID & HFPEF counted once)
all_assigned <- unique(c(noninv_cols, invasive_cols))
missing <- setdiff(names(data), all_assigned)
extra   <- setdiff(all_assigned, names(data))

cat("Unassigned columns:", if (length(missing)) missing else "none", "\n")
cat("Columns not in data: ", if (length(extra))   extra   else "none", "\n")

# Save the two final sets
write.csv(data_invasive, "data_invasive.csv", row.names = FALSE)
write.csv(data_noninvasive, "data_noninvasive.csv", row.names = FALSE)
