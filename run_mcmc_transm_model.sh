#!/usr/bin/bash
# qsub -V -cwd -M email@***.ac.uk -m ea -N batch1 -l mem_free=1G,h_vmem=8G -q short.q batch1.sh
module load R/3.6.3

# CMD LINE ARGS
nohup Rscript --vanilla trans_mod_mcmc_terminal.R \
create_params_flag=0 niter=100000 mcmc_type=1 \
fast_emigr_pre2004_manual=1 \
fast_emigr_pre2004_scalefact=0.1 \
inflow_IND=3 inflow_PAK=3 inflow_BGD=3 inflow_SSA=3 \
p_F_FIT_ON=1 \
sigma_F_FIT_ON=1 \
slowprogr_baseval_FIT_ON=1 \
slow_progr_expdep_FIT_ON=1 \
foi_init_FIT_ON=1 \
p_F=0.237 \
sigma_F=0.086 \
slowprogr_baseval=0.00014 \
slow_progr_expdep=0.14 \
foi_IND=0.026 foi_PAK=0.0175 foi_BGD=0.02 foi_SSA=0.019 \
k_recov=0.5 \
k_TB_death=0 \
foi_sel_opt=1 \
vect_inf_agedep=1 \
vect_inf_ymin=0.05 vect_inf_x_half=8 vect_inf_k=4 \
krecov_lowlim=0.1 \
FOI_uplim=10 \
slowprogrexpdep_uplim=1 \
p_F_uplim=1 \
rel_step_size=0.01 \
exp_acc_rate=0.23 \
block_covar=1 \
covar_use_flag=1 \
covar_start=2 \
covar_range=2 \
covar_def_weight=0.05 \
use_trunc_distrib=1 \
adapt_start=3 \
adapt_epsilon=1e-4 \
adapt_max_scaling=10 \
print_freq_every_nth_acc=1 \
print_freq_every_nth_all_iter=10 \
flag_init_cond=0 \
flag_init_cond_corr=0 \
print_flags_acc=1 \
print_flags_rej=1 > \
output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/output_agedepinf_noCovarFOI_pre1975infgrad_pre2004emigr0.2.log 2>&1 &

# nohup Rscript --vanilla trans_mod_mcmc_terminal.R create_params_flag=0 niter=50000 mcmc_type=1 fast_emigr_pre2004_manual=1 fast_emigr_pre2004_scalefact=0.1 inflow_IND=3 inflow_PAK=3 inflow_BGD=3 inflow_SSA=3 p_F_FIT_ON=1 sigma_F_FIT_ON=1 slowprogr_baseval_FIT_ON=1 slow_progr_expdep_FIT_ON=1 foi_init_FIT_ON=1 p_F=0.237 sigma_F=0.086 slowprogr_baseval=0.00014 slow_progr_expdep=0.14 foi_IND=0.026 foi_PAK=0.0175 foi_BGD=0.02 foi_SSA=0.019 k_recov=0.5 k_TB_death=0 foi_sel_opt=1 vect_inf_agedep=1 vect_inf_ymin=0.05 vect_inf_x_half=8 vect_inf_k=4 krecov_lowlim=0.1 FOI_uplim=10 slowprogrexpdep_uplim=1 p_F_uplim=1 rel_step_size=0.01 exp_acc_rate=0.23 block_covar=1 covar_use_flag=1 covar_start=2 covar_range=2 covar_def_weight=0.05 use_trunc_distrib=1 adapt_start=3 adapt_epsilon=1e-4 adapt_max_scaling=10 print_freq_every_nth_acc=1 print_freq_every_nth_all_iter=10 flag_init_cond=0 flag_init_cond_corr=0 print_flags_acc=1 print_flags_rej=1 > output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/output_agedepinf_noCovarFOI_pre1975infgrad_pre2004emigr0.2.log 2>&1 &
