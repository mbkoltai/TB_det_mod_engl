#!/usr/bin/bash
# qsub -V -cwd -M lshmk17@lshtm.ac.uk -m ea -N batch1 -l mem_free=1G,h_vmem=8G -q short.q batch1.sh
module load R/3.6.3

# CMD LINE ARGS
nohup Rscript --vanilla trans_mod_mcmc_terminal.R \
niter=50 \
mcmc_type=1 \
p_F_FIT_ON=1 \
sigma_F_FIT_ON=1 \
slowprogr_baseval_FIT_ON=1 \
slow_progr_expdep_FIT_ON=1 \
foi_init_FIT_ON=1 \
p_F=0.51 \
sigma_F=0.99 \
slowprogr_baseval=0.005 \
slow_progr_expdep=0.02 \
k_recov=0.5 \
k_TB_death=0 \
foi_IND=0.35 \
foi_PAK=0.1 \
foi_BGD=0.08 \
foi_SSA=0.14 \
foi_sel_opt=1 \
p_F_uplim=1 \
FOI_uplim=1 \
slowprogrexpdep_uplim=0.5 \
krecov_lowlim=0.1 \
rel_step_size=0.0001 \
covar_use_flag=1 \
covar_start=2 \
covar_range=2 \
covar_def_weight=0.05 \
use_trunc_distrib=1 \
print_freq_every_nth_acc=1 \
print_freq_every_nth_all_iter=1 \
flag_init_cond=0 \
flag_init_cond_corr=0 \
print_flags_acc=1 \
print_flags_rej=1 \
truncate_ETS_data=0 \
adapt_start=3 \
adapt_epsilon=1e-4 \
exp_acc_rate=0.23 \
adapt_max_scaling=10 \
> output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/output_nocovarFOI.log 2>&1 &

# nohup Rscript --vanilla trans_mod_mcmc_terminal.R niter=50 mcmc_type=1 p_F_FIT_ON=1 sigma_F_FIT_ON=1 slowprogr_baseval_FIT_ON=1 slow_progr_expdep_FIT_ON=1 foi_init_FIT_ON=1 p_F=0.51 sigma_F=0.99 slowprogr_baseval=0.005 slow_progr_expdep=0.02 k_recov=0.5 k_TB_death=0 foi_IND=0.35 foi_PAK=0.1 foi_BGD=0.08 foi_SSA=0.14 foi_sel_opt=1 p_F_uplim=1 FOI_uplim=1 slowprogrexpdep_uplim=0.5 krecov_lowlim=0.1 rel_step_size=0.0001 covar_use_flag=1 covar_start=2 covar_range=2 covar_def_weight=0.05 use_trunc_distrib=1  print_freq_every_nth_acc=1 print_freq_every_nth_all_iter=1 flag_init_cond=0 flag_init_cond_corr=0 print_flags_acc=1 print_flags_rej=1 truncate_ETS_data=0 adapt_start=3 adapt_epsilon=1e-4 exp_acc_rate=0.23 adapt_max_scaling=10 > output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/output_nocovarFOI.log 2>&1 &
