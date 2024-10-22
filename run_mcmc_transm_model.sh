#!/usr/bin/bash
# qsub -V -cwd -M lshmk17@lshtm.ac.uk -m ea -N batch1 -l mem_free=1G,h_vmem=8G -q short.q batch1.sh
module load R/3.6.3

# CMD LINE ARGS
# 1) p_F=command_arg_vals[1], # 0.13
# 2) sigma_F=command_arg_vals[2], # 0.26
# 3) slowprogr_baseval=command_arg_vals[3], # 5/1e4
# 4) slow_progr_expdep=command_arg_vals[4], # 0.05
# 5) k_recov=command_arg_vals[5]
# foi_init=list(
# 6) "India"=command_arg_vals[6], # 0.3
# 7) "Pakistan"=command_arg_vals[7], # 0.33
# 8) "Bangladesh"=command_arg_vals[8]
# 9) "Sub_Saharan_Africa"=command_arg_vals[9]
#
# 10)	foi_sel_opt=1
# 11)	p_F_uplim=1
# 12)	sigmaF_uplim=1
# 13)	slowprogrexpdep_uplim=0.33
# 14)	pF_lowlim=0.1
# 15)	sigmaF_lowlim=0.16
# 16)	krecov_lowlim=0.1
# 17)	foi_uplim_vals=0.6
# 18)	foi_lowlim_vals=0.06
# 19)	rel_step_size=0.00001
# 20)	covar_use_flag=1
# 21)	covar_start=201
# 22)	covar_range=200
# 23)	covar_def_weight=101
# 24)	scaling_fact=1
# 25)	use_trunc_distrib=1
# 26)	niter=5000
# 27)	print_freq_every_nth=100
# 28) flag_init_cond=1 # TRUE
# 29) flag_init_cond_corr=1 # TRUE
# 30) print_flags_acc=1 \
# 31) print_flags_rej=1

#
# COMMAND:
nohup Rscript --vanilla joint_fit_mcmc_terminal.R \
p_F=0.23 \
sigma_F=0.17 \
slowprogr_baseval=0.00027 \
slow_progr_expdep=0.1 \
k_recov=0.25 \
foi_init_India=0.16 \
foi_init_Pak=0.19 \
foi_init_Bangl=0.18 \
foi_init_SSAfr=0.25 \
foi_sel_opt=1 \
p_F_uplim=1 \
sigmaF_uplim=1 \
slowprogrexpdep_uplim=0.33 \
pF_lowlim=0.1 \
sigmaF_lowlim=0.16 \
krecov_lowlim=0.1 \
foi_uplim_vals=0.6 \
foi_lowlim_vals=0.06 \
rel_step_size=0.00001 \
covar_use_flag=1 \
covar_start=201 \
covar_range=200 \
covar_def_weight=0.05 \
scaling_fact=1 \
use_trunc_distrib=1 \
niter=5000 \
print_freq_every_nth=100 \
flag_init_cond=1 \
flag_init_cond_corr=1 \
print_flags_acc=1 \
print_flags_rej=1 > output.log 2>&1 &

