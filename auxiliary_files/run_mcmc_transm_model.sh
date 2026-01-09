#!/usr/bin/env bash
set -euo pipefail

# initialize environment modules
set +u
source /etc/profile
set -u

###
# PATH
# Directory where this script lives
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Project root (MAIN)
PROJECT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

# Paths
R_SCRIPT="$SCRIPT_DIR/trans_mod_mcmc_terminal.R"

# LOG DIR
# OUT_DIR="$PROJECT_DIR/output/inflow_progr_immigr/mcmc/logs"
# OUT_LOG="$OUT_DIR/cobtrendvar_uktrend2000.log"
# Make sure output directory exists
# mkdir -p "$OUT_DIR"

# Output directories
LOG_DIR="$PROJECT_DIR/output/inflow_progr_immigr/mcmc/logs"
mkdir -p "$LOG_DIR"

# --------------------------
# Handle log file
# --------------------------
TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
LOG_NAME="${1:-mcmc_${TIMESTAMP}.log}"   # Use command-line argument if given, else timestamp
LOG_FILE="$LOG_DIR/$LOG_NAME"

echo "Logging to: $LOG_FILE"

### 
# move to main DIR
cd "$PROJECT_DIR"

# trans_mod_mcmc_terminal.R

# RUN WITH
# bash auxiliary_files/run_mcmc_transm_model.sh

# CMD LINE ARGS
nohup Rscript --vanilla "$R_SCRIPT" \
  niter=1000 \
  mcmc_type=1 \
  cov_matr_preload=0 \
  \
  p_F_FIT_ON=1 \
  sigma_F_FIT_ON=1 \
  slow_progr_expdep_FIT_ON=1 \
  foi_cob_IND_FIT_ON=1 \
  foi_cob_PAK_FIT_ON=1 \
  foi_cob_BGD_FIT_ON=1 \
  foi_cob_SSA_FIT_ON=1 \
  foi_uk_IND_FIT_ON=1 \
  foi_uk_PAK_FIT_ON=1 \
  foi_uk_BGD_FIT_ON=1 \
  foi_uk_SSA_FIT_ON=1 \
  cob_trend_coeff_IND_FIT_ON=1 \
  cob_trend_coeff_PAK_FIT_ON=1 \
  cob_trend_coeff_BGD_FIT_ON=1 \
  cob_trend_coeff_SSA_FIT_ON=1 \
  uk_trend_coeff_FIT_ON=1 \
  \
  foi_cob_trend_truthval=1 \
  foi_uk_trend_truthval=1 \
  \
  p_F=0.61 \
  sigma_F=0.12 \
  slow_progr_expdep=0.11 \
  uk_trend_coeff=0.17 \
  \
  foi_cob_IND=0.00051 \
  foi_cob_PAK=0.00065 \
  foi_cob_BGD=0.00041 \
  foi_cob_SSA=0.00077 \
  \
  foi_uk_IND=0.00077 \
  foi_uk_PAK=0.00046 \
  foi_uk_BGD=0.00023 \
  foi_uk_SSA=0.0002 \
  \
  cob_trend_coeff_IND=0.69 \
  cob_trend_coeff_PAK=0.39 \
  cob_trend_coeff_BGD=0.04 \
  cob_trend_coeff_SSA=0.35 \
  \
  cob_trend_yr_IND=2012 \
  cob_trend_yr_PAK=2007 \
  cob_trend_yr_BGD=2006 \
  cob_trend_yr_SSA=2005 \
  \
  uk_trend_coeff=0.17 \
  uk_trend_yr=2000 \
  slowprogr_baseval=1e-4 \
  k_recov=0.5 \
  k_TB_death=0 \
  \
  nonlin_flag_CoB=0 \
  nonlin_flag_UK=0 \
  assumed_imm_flow=1 \
  backgr_emig_truthval=0 \
  \
  slowprogrexpdep_uplim=0.5 \
  p_F_uplim=1 \
  sigma_F_uplim=2 \
  foi_cob_uplim=0.1 \
  foi_uk_uplim=0.1 \
  cob_trend_coeff_uplim=1 \
  uk_trend_coeff_uplim=3 \
  \
  rel_step_size=1e-3 \
  sd_as_prop_of_mean=0.5 \
  init_cond_sd_scale=0.001 \
  unif_distr_pars="foi" \
  exp_acc_rate=0.234 \
  \
  covar_use_flag=1 \
  covar_start=100 \
  covar_def_weight=0.01 \
  use_trunc_distrib=1 \
  \
  adapt_start=3 \
  adapt_epsilon=1e-4 \
  adapt_max_scaling=10 \
  \
  print_freq_every_nth_acc=10 \
  print_freq_every_nth_all=100 \
  print_flags_acc=1 \
  print_flags_rej=1 \
  \
  > "$LOG_FILE" 2>&1 &

# qsub -V -cwd -M email@***.ac.uk -m ea -N batch1 -l mem_free=1G,h_vmem=8G -q short.q batch1.sh