#!/usr/bin/bash
# qsub -V -cwd -M lshmk17@lshtm.ac.uk -m ea -N batch1 -l mem_free=1G,h_vmem=8G -q short.q batch1.sh
module load R/3.6.3
# arguments are: 
# 1)
# sel_eth_group=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[command_arg_vals[1]]
# 2) scale inflow to account for ppl coming from elsewhere
# flag_imm_scaling=command_arg_vals[2]; 
# 3) when to start scaling?
# scale_start_yr=command_arg_vals[3]
# 4) adjust init values?
# flag_initcond_adj=command_arg_vals[4]
# 5) MCMC chain length
# niter=command_arg_vals[5]
# 6) save the table?
# df_mcmc_save=command_arg_vals[6]
# 7) Stand dev for prop distrib (DIVIDE by this value, eg. 50)
# prop_dist_sd_val=command_arg_vals[7]
# 8) SD for Foi scaling 2015:2020
# SD_foi_exp_last_yrs=command_arg_vals[8]
Rscript --vanilla mcmc_from_terminal.R 4 0 2000 0 3000 1 50 0.04 
# > output/inflow_progr_immigr/mcmc/nohup_11.out 
