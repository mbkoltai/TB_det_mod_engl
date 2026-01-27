#!/bin/bash

set -euo pipefail

# initialize environment modules
set +u
source /etc/profile
set -u

# command:
# bash run_mcmc_LOCAL_multipar.sh auxiliary_files/param_list.tsv 1 &
# IN A LOOP
# for i in {1..2}; do bash auxiliary_files/run_mcmc_LOCAL_multipar.sh auxiliary_files/param_list.tsv "$i" & done
# GET ID OF JOBS
# ps aux | grep trans_mod_mcmc_terminal.R

# --- read command-line argument ---
PARAM_FILE="$1"
PBS_ARRAY_INDEX="$2"  # optional, can default to 1

if [ -z "$PARAM_FILE" ]; then
    echo "ERROR: No parameter file specified!"
    echo "Usage: $0 <param_file> [array_index]"
    exit 1
fi

if [ ! -f "$PARAM_FILE" ]; then
    echo "ERROR: Parameter file '$PARAM_FILE' not found!"
    exit 1
fi

# default to 1 if not provided
PBS_ARRAY_INDEX="${PBS_ARRAY_INDEX:-1}"

# --- read header and values for this array job ---
header=$(head -n 1 "$PARAM_FILE")
values=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$PARAM_FILE")

# --- turn "a b c" into "a=... b=... c=..." for normal params ---
# params=$(paste <(echo "$header" | tr '\t' '\n') \
#               <(echo "$values" | tr '\t' '\n') \
#         | awk '{print $1 "=" $2}')
params=$(paste -d ' ' \
        <(echo "$header" | tr ',' '\n') \
        <(echo "$values" | tr ',' '\n') \
      | awk '{print $1 "=" $2}')

# --- Paths ---
R_SCRIPT="auxiliary_files/trans_mod_mcmc_terminal.R"
LOG_DIR="output/inflow_progr_immigr/mcmc/logs"
mkdir -p "$LOG_DIR"

printf '%s\n' "$params" > params.out

LOG_FILE="$LOG_DIR/mcmc_${PBS_ARRAY_INDEX}_$(date +%Y%m%d_%H%M%S).log"
echo "Logging to: $LOG_FILE"

# --- PRINT job launches ---
echo "[$(date +%Y-%m-%d_%H:%M:%S)] Job $PBS_ARRAY_INDEX starting on $(hostname)" | tee "$LOG_FILE"

  # cob_trend_yr_IND=2012 \
  # cob_trend_yr_PAK=2007 \
  # cob_trend_yr_BGD=2006 \
  # cob_trend_yr_SSA=2005 \
  # \
  #  uk_trend_yr=2005 \


# --- Launch Rscript ---
nohup Rscript --vanilla "$R_SCRIPT" \
  mcmc_type=1 \
  cov_matr_preload=0 \
  $params \
  slowprogr_baseval=1e-4 \
  k_recov=0.5 \
  k_TB_death=0 \
  \
  foi_cob_trend_truthval=1 \
  foi_uk_trend_truthval=1 \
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
#
#
#  p_F_FIT_ON=1 \
#  sigma_F_FIT_ON=1 \
#  slow_progr_expdep_FIT_ON=1 \
#  foi_cob_IND_FIT_ON=1 \
#  foi_cob_PAK_FIT_ON=1 \
#  foi_cob_BGD_FIT_ON=1 \
#  foi_cob_SSA_FIT_ON=1 \
#  foi_uk_IND_FIT_ON=1 \
#  foi_uk_PAK_FIT_ON=1 \
#  foi_uk_BGD_FIT_ON=1 \
#  foi_uk_SSA_FIT_ON=1 \
#  cob_trend_coeff_IND_FIT_ON=1 \
#  cob_trend_coeff_PAK_FIT_ON=1 \
#  cob_trend_coeff_BGD_FIT_ON=1 \
#  cob_trend_coeff_SSA_FIT_ON=1 \
#  uk_trend_coeff_FIT_ON=1 \
#
#
# --- extract all *_FIT_ON columns dynamically ---
# assumes your TSV has columns like p_F_FIT_ON, ..._FIT_ON
# fit_flags=$(awk -v row=$((PBS_ARRAY_INDEX+1)) -F '\t' '
# NR==1 {for (i=1;i<=NF;i++) if ($i ~ /_FIT_ON$/) col[i]=$i}
# NR==row {
#   for (i in col) printf "%s=%s ", col[i], $i
# }' "$PARAM_FILE")
#   $fit_flags \
