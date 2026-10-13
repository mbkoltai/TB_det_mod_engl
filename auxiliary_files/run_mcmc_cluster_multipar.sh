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

# PARAM_FILE="$1"

# --- read param file from PBS environment variable ---
if [ -z "$PARAM_FILE" ]; then
    echo "ERROR: No parameter file specified!"
    exit 1
fi

if [ ! -f "$PARAM_FILE" ]; then
    echo "ERROR: Parameter file '$PARAM_FILE' not found!"
    exit 1
fi

# --- read header and values for this array job ---
# header=$(head -n 1 "$PARAM_FILE")
# values=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$PARAM_FILE")
header=$(head -n 1 "$PARAM_FILE" | tr -d '\r')
values=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$PARAM_FILE" | tr -d '\r')

params=$(paste -d ' ' \
        <(echo "$header" | tr ',' '\n') \
        <(echo "$values" | tr ',' '\n') \
      | awk '{print $1 "=" $2}')

# --- Paths ---
R_SCRIPT="auxiliary_files/trans_mod_mcmc_terminal.R"
LOG_DIR="output/inflow_progr_immigr/mcmc/logs"
mkdir -p "$LOG_DIR"

printf '%s\n' "$params" > output/inflow_progr_immigr/mcmc/logs/params.out

clean_name=$(basename "$PARAM_FILE")
clean_name=${clean_name#param_list_}
clean_name=${clean_name%.csv}

LOG_FILE="$LOG_DIR/${clean_name}_${PBS_ARRAY_INDEX}_$(date +%Y%m%d_%H%M%S).log"
OUT_FILE_NAME="${clean_name}_${PBS_ARRAY_INDEX}_$(date +%Y%m%d_%H%M%S)"
echo "Logging to: $LOG_FILE"

echo "OUT_FILE_NAME='$OUT_FILE_NAME'"

# --- PRINT job launches ---
echo "[$(date +%Y-%m-%d_%H:%M:%S)] Job $PBS_ARRAY_INDEX starting on $(hostname)" | tee "$LOG_FILE"

# --- Launch Rscript ---
stdbuf -oL -eL Rscript --vanilla "$R_SCRIPT" \
  mcmc_type=1 \
  cov_matr_preload=0 \
  out_file_name="$OUT_FILE_NAME" \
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
  print_freq_every_nth_acc=10 \
  print_freq_every_nth_all=100 \
  print_flags_acc=1 \
  print_flags_rej=1 > "$LOG_FILE" 2>&1

#
#  foi_cob_trend_truthval=1 \
#  foi_uk_trend_truthval=1 \
#  \
#  nonlin_flag_CoB=0 \
#  nonlin_flag_UK=0 \
#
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
# --- extract all *_FIT_ON columns dynamically ---
# assumes your TSV has columns like p_F_FIT_ON, ..._FIT_ON
# fit_flags=$(awk -v row=$((PBS_ARRAY_INDEX+1)) -F '\t' '
# NR==1 {for (i=1;i<=NF;i++) if ($i ~ /_FIT_ON$/) col[i]=$i}
# NR==row {
#   for (i in col) printf "%s=%s ", col[i], $i
# }' "$PARAM_FILE")
#   $fit_flags \
#
# --- turn "a b c" into "a=... b=... c=..." for normal params ---
# params=$(paste <(echo "$header" | tr '\t' '\n') \
#               <(echo "$values" | tr '\t' '\n') \
#         | awk '{print $1 "=" $2}')
