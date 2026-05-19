#!/bin/bash

set -euo pipefail

# initialize environment modules
set +u
source /etc/profile
set -u

# command:
# bash run_mcmc_LOCAL_multipar.sh auxiliary_files/param_list.tsv 1 &
# IN A LOOP
# for i in {1..2}; do bash auxiliary_files/run_mcmc_LOCAL_multipar.sh \
#   auxiliary_files/param_list.tsv "$i" & done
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

params=$(paste -d ' ' \
        <(echo "$header" | tr ',' '\n') \
        <(echo "$values" | tr ',' '\n') \
      | awk '{print $1 "=" $2}')

# --- Paths ---
R_SCRIPT="auxiliary_files/trans_mod_mcmc_terminal.R"
LOG_DIR="output/inflow_progr_immigr/mcmc/logs"
mkdir -p "$LOG_DIR"

# printf '%s\n' "$params" > output/inflow_progr_immigr/mcmc/logs/params.out

clean_name=$(basename "$PARAM_FILE")
clean_name=${clean_name#param_list_}
clean_name=${clean_name%.csv}

LOG_FILE="$LOG_DIR/${clean_name}_${PBS_ARRAY_INDEX}_start$(date +%Y%m%d_%H%M%S).log"
OUT_FILE_NAME="${clean_name}_${PBS_ARRAY_INDEX}_start$(date +%Y%m%d_%H%M%S)"

# LOG_FILE="$LOG_DIR/mcmc_${PBS_ARRAY_INDEX}_$(date +%Y%m%d_%H%M%S).log"
echo "Logging to: $LOG_FILE"

# --- PRINT job launches ---
echo "[$(date +%Y-%m-%d_%H:%M:%S)] Job $PBS_ARRAY_INDEX starting on $(hostname)" | tee "$LOG_FILE"

echo "OUT_FILE_NAME='$OUT_FILE_NAME'"

# --- Launch Rscript ---
nohup Rscript --vanilla "$R_SCRIPT" \
  out_file_name="$OUT_FILE_NAME" \
  mcmc_type=1 \
  cov_matr_preload=0 \
  $params \
  slowprogr_baseval=1e-4 \
  k_recov=0.5 \
  k_TB_death=0 \
  \
  assumed_imm_flow=1 \
  backgr_emig_truthval=0 \
  \
  slowprogrexpdep_uplim=0.5 \
  p_F_uplim=1 \
  sigma_F_uplim=2 \
  foi_cob_uplim=0.1 \
  foi_uk_uplim=0.1 \
  cob_trend_coeff_uplim=100 \
  uk_trend_coeff_uplim=100 \
  \
  rel_step_size=1e-3 \
  sd_as_prop_of_mean=0.5 \
  init_cond_sd_scale=0.001 \
  unif_distr_pars="foi|expdep|p_F|sigma_F|trend" \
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
  print_freq_every_nth_acc=2 \
  print_freq_every_nth_all=100 \
  print_flags_acc=1 \
  print_flags_rej=1 > "$LOG_FILE" 2>&1


#  foi_cob_trend_truthval=1 \
#  foi_uk_trend_truthval=1 \
#  \
#  nonlin_flag_CoB=0 \
#  nonlin_flag_UK=0 \
