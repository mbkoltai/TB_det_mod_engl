### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# should we use an initial condition for 1975?
if (!exists("joint_CoB_UK_params")) {
flag_init_cond=T
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
flag_init_cond_corr=F
# load country-specific params into the list `l_cntr_spec_params`
# generic params into `joint_CoB_UK_params`
# this loads ETS data as well
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# some relat good fits:
# ODE
# LLH: -24156.2 (params: 0.132,0.171,0.000267,0.0995,0.391,0.425,0.268,0.385)
# LLH: -23237.5 (params: 0.12,0.0839,3.84e-05,0.174,      0.38,0.513,0.447,0.631)
# LLH: -28612.2 (params:  0.444,0.293,0.000477,0.102,  0.063,0.0634,0.0545,0.0627)
# LLH: -23562.81 (params: 0.235,0.0695,1.57e-06,0.296 0.119,0.144,0.134,0.162)
# ALGEBR
# LLH: -23217 (0.177,0.0634,1.89e-06,0.284 0.197,0.234,0.219,0.303)
# LLH: -22589.79 (0.1373,0.05297,1.327e-06  0.2934,0.337, 0.467, 0.6426387)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# assign fitting params manually
if (F) {
  l_trans_mod_fitpars <- list(p_F=0.5, sigma_F=1/2,slowprogr_baseval=1.7/1e3,
                       slow_progr_expdep=0.04,k_recov=1/3,
                       foi_init=list("India"=0.12,"Pakistan"=0.18,
                                     "Bangladesh"=0.14,"Sub_Saharan_Africa"=0.15) ) 
}

# assign fitting params from MCMC sampling ...
if (F) {
  l_trans_mod_fitpars <- fcn_assign_single_paramvect_from_mcmc(datafr_mcmc = df_mcmc_params,
                                        joint_param = joint_CoB_UK_params,
                                        cntr_names = names(l_cntr_spec_params))
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# OR load from LatHypCube sampling ...

if (F) {
  fcn_assign_single_paramvect_from_LHS(df_lhs = lhs_partable, sel_type = "max",
                                       joint_params = joint_CoB_UK_params,
                                       cntr_name = names(l_cntr_spec_params))
}

# or from initial param estim values of the MCMC
if (F) {
l_trans_mod_fitpars <- l_mcmc_loop$priors$means[joint_CoB_UK_params$fit_param_names]
l_trans_mod_fitpars <- fcn_add_caption_l_fit_param(
                      list_fit_param = l_trans_mod_fitpars,
                      joint_pars = joint_CoB_UK_params)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# remove cases with t_since_entr > n_t_since*5 yrs
if (F) {
l_ets_truncated <- fcn_trunc_ets_by_tsince_age(type = "age",n_age = 20,
                      list_ets=l_data$l_ets_plot_multi_cntr)
}

# age-dependent infectiousness
joint_CoB_UK_params$vect_infness <- with(list(
  xval=0:(joint_CoB_UK_params$n_age-1), ymin=1/20,x_half=8,k=4), 
  ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))

# RUN SIMUL (progression matrices re-generated from progression parameters)
tic()
l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_trans_mod_fitpars[joint_CoB_UK_params$fit_param_names],
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr, # l_ets_truncated, 
  flag_reshape=T)
toc()

########################## ########################## ##########################
########################## ########################## ##########################

# all likelihoods
if (F) {
unlist(lapply(names(l_cntr_spec_params), 
              function(x) l_incid_age_tfrom_imm[[x]]$LLH)) %>% sum() 
}

# plot total numbers in ETS vs model
fcn_plot_all_eth_ets_model_yearly_total(
  list_model_incid = l_incid_age_tfrom_imm,
  y_text_adj = 0.1,
  list_ets = l_data$l_ets_plot_multi_cntr, # l_ets_truncated
  fit_params = l_trans_mod_fitpars, joint_params=joint_CoB_UK_params,
  list_cntr_spec_params=l_cntr_spec_params)
# SAVE
if (F) {
  paste0( l_trans_mod_fitpars$full_path,
           "all_eth_totals_fit_Ltypes.png",collapse="") %>% 
    ggsave(width=44,height=22,units="cm")
}

########################## ########################## ##########################
########################## ########################## ##########################

# PLOT case numbers for ALL ETHNs by years-since-entry
fcn_plot_joint_fit(sel_var="n_t_5yr",
                   list_incid_age_tfrom_imm=l_incid_age_tfrom_imm[names(l_cntr_spec_params)],
                   joint_params=joint_CoB_UK_params,  fit_params=l_trans_mod_fitpars,
                   geomtext_yval = 0.7,hjust_val = -0.2,
                   list_ets_data=l_data$l_ets_plot_multi_cntr, # l_ets_truncated 
                   list_cntr_spec_params=l_cntr_spec_params,
                   log_flag=F)
# SAVE
if (F) {
  with(l_trans_mod_fitpars, paste0(l_trans_mod_fitpars$full_path, 
              "/joint_fit_TSINCE.png")) %>% # _LOG
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT case numbers for ALL ETHNs by AGE

fcn_plot_joint_fit(sel_var="age",
                   hjust_val=-0.4, geomtext_yval=4/5,
                   list_incid_age_tfrom_imm=l_incid_age_tfrom_imm[names(l_cntr_spec_params)],
                   joint_params=joint_CoB_UK_params, 
                   fit_params=l_trans_mod_fitpars,
                   # l_ets_truncated # l_data$l_ets_plot_multi_cntr
                   list_ets_data=l_data$l_ets_plot_multi_cntr,
                   list_cntr_spec_params=l_cntr_spec_params)
# SAVE
if (F) {
  with(l_trans_mod_fitpars,
       paste0(l_trans_mod_fitpars$full_path,"/joint_fit_AGE_LOG.png")) %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# simulate/plot ONE ETHNIC GROUP group -------------------

l_trans_mod_fitpars$l_joint_fit_captions$x_sel=c("India","Pakistan",
                                                 "Bangladesh",
                                                 "Sub_Saharan_Africa")[1]
tic()
l_incid_age_tfrom_imm$l_sol <- fcn_single_run_joint_alg_dde_model(
  sel_eth = l_trans_mod_fitpars$l_joint_fit_captions$x_sel,
  fit_params = l_trans_mod_fitpars[joint_CoB_UK_params$fit_param_names],
  joint_pars = joint_CoB_UK_params,
  list_cntr_spec_pars = l_cntr_spec_params)
toc()

if (F) {
fcn_calc_log_llh(
    list_sol = l_incid_age_tfrom_imm$l_sol,
    list_ets =l_data$l_ets_plot_multi_cntr, 
    # l_ets_truncated[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]
    default_params = joint_CoB_UK_params,
    new_params = c(l_trans_mod_fitpars, list(sigma_S=with(l_trans_mod_fitpars,slowprogr_baseval*exp(
                                ((1:joint_CoB_UK_params$n_age)-1)*slow_progr_expdep)) ) ) )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# prevalence (in CoB) in 1975 or its dynamics
l_trans_mod_fitpars$l_plot_preval=list("plot_type"=c("stat","dyn")[1],
                                "var_name"=c("Ls","Lf","I")[1],
                                "y_scale"=c("fixed","free_y")[2],
                                "statplot_sel_year"=(1975-joint_CoB_UK_params$data_start_year)+1,
                                "min_year"=2000,
                                "val_abline"=30)
# plot
fcn_CoB_prevalence_plot(list_joint_fit_captions=l_trans_mod_fitpars$l_joint_fit_captions, 
                        joint_sol=l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol,
                        plot_params=l_trans_mod_fitpars$l_plot_preval,
                        joint_params=joint_CoB_UK_params)
# Ls preval
# plot((1:36)*2.5,(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,(1:36)+36]/with(
#   list(mat=l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol), 
#     apply(array(mat, c(nrow(mat),36,5)), c(1,2),sum) ))[45,],type="b",ylim=c(0,0.45))
# # Lf preval
# lines((1:36)*2.5,(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,(1:36)+36*2]/with(
#   list(mat=l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol), 
#     apply(array(mat, c(nrow(mat), 36, 5)), c(1,2), sum) ))[45,],type="b",col="blue")

if (F) {  
  with(l_trans_mod_fitpars, paste0(full_path, # l_mcmc_loop$full_path
                           l_joint_fit_captions$x_sel,"_",
                           l_plot_preval$var_name,"_preval_", 
                           l_plot_preval$plot_type, ".png",collapse="")) %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot fit for ONE ETHNIC group (in UK)
fcn_plot_single_ethn_fit_tsince_age(
  df_incid=l_incid_age_tfrom_imm$l_sol,
  l_ets=l_data$l_ets_plot_multi_cntr,
  sel_eth_group=l_trans_mod_fitpars$l_joint_fit_captions$x_sel,
  var_plot=c("t_since","age")[1], # log_flag_val=T, 
  default_params = joint_CoB_UK_params,
  fit_params = l_trans_mod_fitpars[joint_CoB_UK_params$fit_param_names])

# SAVE
if (F) {
  with(l_trans_mod_fitpars,
       paste0("output/inflow_progr_immigr/manual_fits/foi_",foi_opt,"/",
              l_joint_fit_captions$par_names,"/",
              l_joint_fit_captions$x_sel,"_fit.png",collapse="")) %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# single calc using `run_joint_alg_dde_model()`

# l_trans_mod_fitpars$l_joint_fit_captions$x_sel <- names(l_cntr_spec_params)[4]

ll_params = list(
    # universal params
    t_step_uk=joint_CoB_UK_params$t_step_uk,
    t_step_CoB=joint_CoB_UK_params$t_step_CoB,
    CoB_model_type=joint_CoB_UK_params$CoB_model_type,
    n_dim=joint_CoB_UK_params$n_dim,
    d_age=joint_CoB_UK_params$d_age,
    n_age=joint_CoB_UK_params$n_age,
    k_TB_death=joint_CoB_UK_params$k_TB_death,
    sim_start_yr=joint_CoB_UK_params$sim_start_yr,
    sim_end_yr=joint_CoB_UK_params$sim_end_yr,
    agestr_data_start_yr=joint_CoB_UK_params$agestr_data_start_yr,
    data_start_year=joint_CoB_UK_params$data_start_year,
    # country-INDEPENDENT fitting params
    k_recov=l_trans_mod_fitpars$k_recov,
    p_F=l_trans_mod_fitpars$p_F,
    sigma_S=fcn_create_progr_vect_matr(l_params=l_trans_mod_fitpars,
                     default_params=joint_CoB_UK_params)$sigma_S_vals,
    sigma_F=l_trans_mod_fitpars$sigma_F,
    # country-SPECIFIC fitting (FOI) params
    foi_init=l_trans_mod_fitpars$foi_init[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]],
    # country-specific demogr/FOI params
    scaling_fact_initguess=joint_CoB_UK_params$scaling_fact_initguess,
    pop_struct_1975=l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$CoB_pop_dyn[
      with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1,],
    contact_matr=l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$cont_matr, 
    m_CoB_deaths_by_age=l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$m_CoB_deaths_by_age,
    ann_births_from1950=l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$ann_births,
    # parameters for domestic (UK) pop
    m_inflow_total_volumes=l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$m_inflow_total_volumes )
# sparse matrices
ll_params$K_sum_fast <- Matrix(fcn_create_progr_vect_matr(l_params = l_trans_mod_fitpars,
                      default_params=joint_CoB_UK_params)$K_progr_fast + 
                       joint_CoB_UK_params$K_age + 
                       l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$K_emigr + 
                       l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$K_death ,sparse=T)
ll_params$K_sum_slow <- Matrix(fcn_create_progr_vect_matr(
                       l_params = l_trans_mod_fitpars,
                        default_params=joint_CoB_UK_params)$K_progr_slow + 
                        joint_CoB_UK_params$K_age + 
                        l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$K_emigr + 
                        l_cntr_spec_params[[l_trans_mod_fitpars$l_joint_fit_captions$x_sel]]$K_death ,sparse=T)
# RUN
# l_trans_mod_fitpars$l_joint_fit_captions$x_sel
tic(); xx=run_joint_alg_dde_model(l_pop_params = ll_params); toc()
xx$m_Ls_preval <- with(joint_CoB_UK_params, t(as.data.frame(lapply(1:nrow(xx$df_dom),
              function(n_r) unlist(lapply(1:n_age, 
              function(x) sum(xx$df_dom[n_r,((1:(max_t/d_age))-1)*n_age+x])))))))
rownames(xx$m_Ls_preval) <- c()
# plot Ls PREVALENT cases
plot((1:46)+1975,xx$m_Ls_preval[,1],ylim = c(0,range(xx$m_Ls_preval)[2]))
lapply(1:ncol(xx$m_Ls_preval), function(x) lines((1:46)+1975,xx$m_Ls_preval[,x]))

# vs data
l_data$l_ets_plot_multi_cntr$Sub_Saharan_Africa$matr_ets %>% 
  pivot_longer(!c(year,n_t_since_imm)) %>% 
  group_by(year,name) %>% summarise(value=sum(value,na.rm =T)) %>%
  pivot_wider(names_from = name) %>% relocate(`85+`,.after = last_col())

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
##########################
# total_immigr inflow
if (F) {
  fcn_plot_immigr_totals(joint_pars = joint_CoB_UK_params,
                         min_plot_year=1980,l_cntr_spec_pars=l_cntr_spec_params,
                         flag_plot_return=T) # ,min_plot_year = 1980
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot CoB dynamics (absolute numbers [millions])

data.frame(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol) %>% 
  setNames(c(unlist(lapply(c("S","L_s","L_f","I","R"), 
            function(x) paste0(x,1:joint_CoB_UK_params$n_age))))) %>%
  mutate(time=with(joint_CoB_UK_params,data_start_year:sim_end_yr)) %>%
  pivot_longer(!time) %>%
  filter(grepl("L|I",name)) %>%
  mutate(age=as.numeric(gsub("[^0-9]","",name)),
         name=gsub("[^a-zA-Z]","",name)) %>% # filter(time > 1950) %>%
ggplot(aes(x=time,y=value/1e6,group=age,color=age*2.5)) +
  facet_wrap(~name,scales="free_y") + labs(color="age") + 
  scale_y_continuous(expand=expansion(mult=0.01)) +
  ylab("million ppl") + geom_line(alpha=1/2) + theme_bw()
# SAVE
if (F) {
  paste0("output/inflow_progr_immigr/manual_fits/foi_",
         l_trans_mod_fitpars$foi_opt,"/",l_trans_mod_fitpars$l_joint_fit_captions$par_names,
         "/",l_trans_mod_fitpars$l_joint_fit_captions$x_sel,"_CoB_dyn.png") %>% 
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT exponential fits for FOI estimates 
# (last 6 values are repetitions of end-7th value)

if (F) {
bind_rows(l_foi_estimates$exp_fits$arrays) %>% 
    mutate(year=1950:2020,type="exp_fit") %>%
    pivot_longer(!c(year,type)) %>%
ggplot(aes(x=year,y=value,)) + facet_wrap(~name,scales = "free_y") +
    geom_line() + 
    geom_point(data=bind_rows(l_foi_estimates$estims) %>% 
                 mutate(year=1950:2020,type="estim") %>%
                 pivot_longer(!c(year,type)),
               aes(x=year,y=value),alpha=1/2) + 
    geom_line(data=bind_rows(l_foi_estimates$estims) %>% 
                mutate(year=1950:2020,type="estim") %>%
                pivot_longer(!c(year,type)),
              aes(x=year,y=value),alpha=1/2) +
    xlab("") + ylab("FOI") +
    theme_bw() + joint_CoB_UK_params$standard_theme
  if (F) {
    ggsave(filename="output/inflow_progr_immigr/mcmc/joint_fits/FOI_exp_fits.png",
           width=44,height=22,units="cm")
  }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# joint_CoB_UK_params[joint_CoB_UK_params$fit_params] <- list(p_F=0.4,
#                                         sigma_F=1/3,
#                                         slowprogr_baseval=5/1e4,
#                                         slow_progr_expdep=0.12,
#                                         foi_init=0.1, foi_exp_last_yrs=1)
#
# plot(1950:2020,l_foi_estimates$estims[[1]],xlab="",ylab="FOI",
#      col=c("black","red","blue","darkgreen")[1],ylim=c(0,0.033))
# lapply(2:length(l_foi_estimates$estims), function(x) 
#   lines(1950:2020,l_foi_estimates$estims[[x]],
#         col=c("black","red","blue","darkgreen")[x],type="b") )
# lapply(1:length(l_foi_estimates$exp_fits$arrays), function(x) 
#   lines(1950:2020,l_foi_estimates$exp_fits$arrays[[x]],
#         col=c("black","red","blue","darkgreen")[x]) )
#
# list(
#   c("India"=1,"Pakistan"=1,"Bangladesh"=1,"Sub_Saharan_Africa"=1),
#   l_foi_estimates$exp_fits$arrays,
#   l_foi_estimates$estims)[[1]]
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# interpolate inflow data
# interpolated_matrix <- with(l_cntr_spec_params$India, 
#                             matrix(NA, nrow=nrow(m_inflow_total_volumes)/joint_CoB_UK_params$t_step_uk,
#                                        ncol=ncol(m_inflow_total_volumes)))
# 
# # Perform the interpolation for each column
# for (i in 1:nrow(l_cntr_spec_params$India$m_inflow_total_volumes)) {
#   interpolated_matrix[i/joint_CoB_UK_params$t_step_uk+c(-1,0),] <- matrix(
#             rep(l_cntr_spec_params$India$m_inflow_total_volumes[i,],1/joint_CoB_UK_params$t_step_uk),
#                   nrow=1/joint_CoB_UK_params$t_step_uk)*joint_CoB_UK_params$t_step_uk
# }
# 
# # check
# plot((1:nrow(interpolated_matrix))/2,rowSums(interpolated_matrix),type = "b")
# lines(rowSums(l_cntr_spec_params$India$m_inflow_total_volumes)/2,col="blue",type="p",cex=2)
# abline(v = 51)
#
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# from unstructured array
# if (F) {
#   input_array <- c(p_F=0.16,sigma_F=0.16,slowprogr_baseval=0.000189,
#                    slow_progr_expdep=0.121,k_recov=0.1,
#                    foi_init.IND=0.123,foi_init.PAK=0.144,foi_init.BAN=0.199,foi_init.SSA=0.353)
#   l_trans_mod_fitpars<-list(); names(l_trans_mod_fitpars) <- joint_CoB_UK_params$fit_param_names
#   l_trans_mod_fitpars$foi_init <- list()
#   l_trans_mod_fitpars$foi_init[names(l_cntr_spec_params)] <- with(joint_CoB_UK_params, 
#                     input_array[length(fit_param_names):(length(fit_param_names)+3)])
#   l_trans_mod_fitpars[with(joint_CoB_UK_params,
#      fit_param_names[1:(length(fit_param_names)-1)])] <- with(joint_CoB_UK_params,
#                     input_array[1:(length(fit_param_names)-1)])
# }
