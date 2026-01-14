#!/bin/bash
#PBS -l walltime=72:00:00
#PBS -l select=1:ncpus=1:mem=16gb
#PBS -N myRjob
#PBS -o myRjob.out
#PBS -e myRjob.err

set -euo pipefail

# Load R
module purge
module load tools/prod
module load R/4.2.2-foss-2022b

cd /rds/general/user/mkoltai/home/models/TB_det_mod_engl

# Paths
R_SCRIPT="auxiliary_files/trans_mod_mcmc_terminal.R"
LOG_DIR="output/inflow_progr_immigr/mcmc/logs"
# mkdir -p "$LOG_DIR"

LOG_FILE="$LOG_DIR/mcmc_$(date +%Y%m%d_%H%M%S).log"
echo "Logging to: $LOG_FILE"

# CMD LINE ARGS
stdbuf -oL -eL Rscript --vanilla "$R_SCRIPT" \
  niter=33000 \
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
  p_F=0.5 \
  sigma_F=0.2 \
  slow_progr_expdep=0.2 \
  uk_trend_coeff=0.1 \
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
  uk_trend_coeff=0.17 \
  \
  cob_trend_yr_IND=2012 \
  cob_trend_yr_PAK=2007 \
  cob_trend_yr_BGD=2006 \
  cob_trend_yr_SSA=2005 \
  \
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
  print_flags_rej=1 > "$LOG_FILE" 2>&1
