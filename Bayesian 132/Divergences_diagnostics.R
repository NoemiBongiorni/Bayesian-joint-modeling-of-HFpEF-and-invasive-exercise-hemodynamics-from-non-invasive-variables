# Purpose: compare the sampling quality of the model variants fitted on the
# mixed-transformed dataset (horseshoe_iw, lkj_sigma, reg_horseshoe,
# noshrink) and produce traceplots of selected parameters.
#
# Main steps:
#   1. Load the full fit objects from the results folder.
#   2. Summary table: divergences, max treedepth hits, mean step size,
#      minimum E-BFMI, maximum R-hat, minimum bulk ESS.
#   3. Traceplots (with divergences marked) of lp__, one randomly chosen
#      B, one randomly chosen gamma and Sigma[1,1].
#
# Input:  saved_results_mixed/fit_<model>.RDS
# Output: diagnostics_output/traceplot_<model>_<dataset>.png;
#         summary table printed to console
# =============================================================================

rm(list = ls())

# Import libraries
library(cmdstanr)
library(posterior)
library(bayesplot)
library(dplyr)
library(ggplot2)
library(stringr)

# Configuration
result_dirs <- c(
  Mixed = "saved_results_mixed"
)

models_to_check <- c("horseshoe_iw", "lkj_sigma",
                     "reg_horseshoe", "noshrink")

# Scale parameter plotted in the traceplots (first diagonal element of the covariance of Z)
scale_param <- "Sigma[1,1]"

# Set seed for reproducibility
set.seed(123)

# Output folder for the traceplots
out_dir <- "diagnostics_output"
dir.create(out_dir, showWarnings = FALSE)

# Helper functions
find_fit_file <- function(dir, model_name) {
  files <- list.files(dir, pattern = "\\.rds$", full.names = TRUE, ignore.case = TRUE)
  hit <- files[str_detect(basename(files), fixed(paste0("fit_", model_name), ignore_case = TRUE))]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

load_fit <- function(path) {
  if (is.na(path)) return(NULL)
  obj <- readRDS(path)
  if (inherits(obj, "CmdStanMCMC") || inherits(obj, "CmdStanFit")) return(obj)
  warning("Not a cmdstanr fit: ", path)
  NULL
}

# One-row diagnostic summary: divergences (number and % of post-warmup draws), 
# max-treedepth hits, mean step size, minimum E-BFMI over chains, 
# maximum R-hat and minimum bulk ESS
summarize_diagnostics <- function(fit, model_name, dataset_name) {
  ds     <- fit$diagnostic_summary(quiet = TRUE)
  sd_df  <- fit$sampler_diagnostics(format = "df")
  post_s <- fit$summary() %>% filter(variable != "lp__")
  
  data.frame(
    dataset         = dataset_name,
    model           = model_name,
    n_divergent     = sum(ds$num_divergent),
    pct_divergent   = round(100 * sum(ds$num_divergent) / nrow(sd_df), 2),
    n_max_treedepth = sum(ds$num_max_treedepth),
    mean_stepsize   = mean(sd_df$stepsize__),
    min_ebfmi       = round(min(ds$ebfmi), 3),
    max_rhat        = round(max(post_s$rhat, na.rm = TRUE), 3),
    min_ess_bulk    = round(min(post_s$ess_bulk, na.rm = TRUE), 0)
  )
}

# Random choice of a parameter whose name starts with "prefix["
pick_random_param <- function(vars, prefix) {
  cand <- grep(paste0("^", prefix, "\\["), vars, value = TRUE)
  if (length(cand) == 0) return(character(0))
  sample(cand, 1)
}

# Loop over datasets and models: load each fit (skipping missing ones) 
# and compute its diagnostic row
fits <- list()
summary_rows <- list()

for (ds_name in names(result_dirs)) {
  for (m in models_to_check) {
    path <- find_fit_file(result_dirs[[ds_name]], m)
    fit <- load_fit(path)
    if (is.null(fit)) {
      message("Skip: ", ds_name, " / ", m)
      next
    }
    fits[[paste(ds_name, m, sep = "__")]] <- fit
    summary_rows[[length(summary_rows) + 1]] <- summarize_diagnostics(fit, m, ds_name)
  }
}

# Table sorted by number of divergences within each dataset
diag_summary <- bind_rows(summary_rows) %>%
  arrange(dataset, desc(n_divergent))

print(diag_summary)


# Traceplots: lp__, a random B, a random gamma, Sigma[1,1]
for (ds_name in names(result_dirs)) {
  for (m in models_to_check) {
    key <- paste(ds_name, m, sep = "__")
    fit <- fits[[key]]
    if (is.null(fit)) next
    
    cat(sprintf("Processing -> Dataset: %s | Model: %s\n", ds_name, m))
    
    draws_arr      <- fit$draws()
    available_vars <- posterior::variables(draws_arr)
    
    B_par     <- pick_random_param(available_vars, "B")
    gamma_par <- pick_random_param(available_vars, "gamma")
    
    target_pars <- c("lp__", B_par, gamma_par, scale_param)
    
    missing_pars <- setdiff(target_pars, available_vars)
    if (length(missing_pars) > 0) {
      message("  -> No parameter found in ", m, ": ", paste(missing_pars, collapse = ", "))
    }
    target_pars <- intersect(target_pars, available_vars)
    
    if (length(B_par) == 0) message("  -> No parameter B in ", m)
    
    np <- tryCatch(nuts_params(fit), error = function(e) NULL)
    
    tryCatch({
      if (length(target_pars) > 0) {
        p_trace <- mcmc_trace(draws_arr, pars = target_pars, np = np) +
          theme_minimal()
        
        print(p_trace)
        
        ggsave(file.path(out_dir, paste0("traceplot_", m, "_", ds_name, ".png")),
               plot = p_trace, width = 10, height = 6, dpi = 300)
      }
    }, error = function(e) cat("  -> Traceplot error:", e$message, "\n"))
  }
}

message("\nDone! All images saved in folder: ", out_dir)