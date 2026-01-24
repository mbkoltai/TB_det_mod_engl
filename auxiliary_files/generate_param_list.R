#!/usr/bin/env Rscript

# Load library
# if(!require(lhs)) install.packages("lhs", repos="https://cloud.r-project.org/")

library(lhs); library(readr)

args <- commandArgs(trailingOnly = TRUE)
if(length(args) < 2){
  stop("Usage: Rscript generate_param_list.R <niter> <n_samples>")
}

niter_val <- as.numeric(args[1])
n_samples <- as.numeric(args[2])


# Parameter ranges
param_ranges <- list(
  p_F = c(0.2, 0.8),
  sigma_F = c(0.02, 0.5),
  slow_progr_expdep = c(0.05, 0.2),       # log scale
  uk_trend_coeff = c(0.1, 0.4),
  foi_cob_IND = c(1e-4, 1e-3),
  foi_cob_PAK = c(1e-4, 1e-3),
  foi_cob_BGD = c(1e-4, 1e-3),
  foi_cob_SSA = c(1e-4, 1e-3),
  foi_uk_IND = c(1e-4, 1e-3),
  foi_uk_PAK = c(1e-4, 1e-3),
  foi_uk_BGD = c(1e-4, 1e-3),
  foi_uk_SSA = c(1e-4, 1e-3),
  cob_trend_coeff_IND = c(0.01, 0.8),
  cob_trend_coeff_PAK = c(0.05, 0.8),
  cob_trend_coeff_BGD = c(-0.1, 0.1),
  cob_trend_coeff_SSA = c(0.05, 0.8)
)

param_names <- names(param_ranges)
n_params <- length(param_ranges)

# Generate LHS in [0,1]
lhs_unit <- randomLHS(n_samples, n_params)

# Scale LHS to parameter ranges
param_matrix <- matrix(NA, n_samples, n_params)
colnames(param_matrix) <- param_names

for(i in seq_along(param_ranges)) {
  rng <- param_ranges[[i]]
  if(param_names[i] == "slow_progr_expdep") {
    # log scale: map unit [0,1] -> log10 range
    log_min <- log10(rng[1])
    log_max <- log10(rng[2])
    param_matrix[,i] <- 10^(lhs_unit[,i] * (log_max - log_min) + log_min)
  } else {
    # linear scale
    param_matrix[,i] <- lhs_unit[,i] * (rng[2] - rng[1]) + rng[1]
  }
}

# Add niter column
param_df <- data.frame(niter=rep(niter_val, n_samples), signif(param_matrix,2))

# Write to TSV
write_csv(param_df, file="auxiliary_files/param_list.csv")
# ,row.names=FALSE, quote=FALSE

cat("Generated param_list.csv with", n_samples, "rows.\n")

