#!/usr/bin/bash
# qsub -V -cwd -M lshmk17@lshtm.ac.uk -m ea -N batch1 -l mem_free=1G,h_vmem=8G -q short.q batch1.sh
module load R/3.6.3
# arguments are: 
# CMD LINE ARGS
# 1) p_F=command_arg_vals[1], # 0.13
# 2) sigma_F=command_arg_vals[2], # 0.26
# 3) sigma_S_baseval=command_arg_vals[3], # 5/1e4
# 4) slow_progr_expdep=command_arg_vals[4], # 0.05
# foi_init=list(
# 5) "India"=command_arg_vals[5], # 0.3
# 6) "Pakistan"=command_arg_vals[6], # 0.33
# 7) "Bangladesh"=command_arg_vals[7]
# 8) "Sub_Saharan_Africa"=command_arg_vals[8]
# 9) l_foi_estimates$sel_opt = c("estims","exp_fits","const")[command_arg_vals[9]]
# 10) l_mcmc_loop$niter=command_arg_vals[10]
# 11) l_mcmc_loop$priors$SD=l_mcmc_loop$priors$means/command_arg_vals[11]
# 12) l_mcmc_loop$adj_foi_last_yrs=c(T,F)[command_arg_vals[12]]
# 13) l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=command_arg_vals[13] # 0.5/100
# 14) pF_max=1 (l_mcmc_loop$priors$param_upper_lims$p_F)
# 15) slowprogrexpdep_max=0.33 (l_mcmc_loop$priors$param_upper_lims$slow_progr_expdep)
# 16) FOI_max=0.65 (l_mcmc_loop$priors$param_upper_lims$foi_init)
#
# COMMAND:
Rscript --vanilla joint_fit_mcmc_terminal.R p_F=0.23 sigma_F=0.17 sigma_S_baseval=0.00027 slow_progr_expdep=0.1 foi_init_India=0.39 foi_init_Pak=0.41 foi_init_Bangl=0.27 foi_init_SSAfr=0.38 foi_sel_opt=3 niter=50000 priors_SD_prop_mean=0.01 adj_foi_last_yrs=2 FOI_EXP=0 pF_max=1 slowprogrexpdep=0.33 FOI_MAX=0.65

# foi_exp_SD=0.005
# 
# p_F=0.126 
# sigma_F=0.08 
# sigma_S_baseval=0.00003 
# slow_progr_expdep=0.18 
# foi_init_India=0.38
# foi_init_Pak=0.53
# foi_init_Bangl=0.44
# foi_init_SSAfr=0.64
# foi_sel_opt=3
# niter=500
# priors_SD_prop_mean=0.04
# adj_foi_last_yrs=2
# FOIEXP=0
# pF_max=1
# slowprogrexpdep_max=0.33
# FOI_max=0.65
