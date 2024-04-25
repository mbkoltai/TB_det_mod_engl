#!/usr/bin/bash 
module load R/3.6.3
Rscript --vanilla calc_only_mcmc.R 1 1 2004 0 10000 1 0.02 1
# > output.log 2>&1 &

# (1) select ethnic group
# sel_eth_group=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[command_arg_vals[1]]
# (2) scale inflow to account for ppl coming from elsewhere
# flag_imm_scaling=command_arg_vals[2]; 
# (3) when to start scaling?
# scale_start_yr=command_arg_vals[3]
# (4) adjust init values?
# flag_initcond_adj=command_arg_vals[4]
# (5) MCMC chain length
# niter=command_arg_vals[5]
# (6) save the table?
# df_mcmc_save=command_arg_vals[6]
# (7) SD for Foi scaling 2015:2020
# SD_foi_exp_last_yrs=command_arg_vals[7]
