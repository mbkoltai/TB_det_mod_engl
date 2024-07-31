### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# load country-specific params into the list `l_cntr_spec_params`
# generic params into `joint_CoB_UK_params`
# this loads ETS data as well
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# assign the fitting params
l_fit_params = list(p_F=0.7, sigma_F=0.04,
                    sigma_S_baseval=5/1e4, slow_progr_expdep=0.08,
                    foi_init=list(
                      "India"=0.048,"Pakistan"=0.066,
                      "Bangladesh"=0.05,
                      "Sub_Saharan_Africa"=0.055) )
# load from MCMC sampling
if (F) {
  l_fit_params$foi_init <- as.list(tail(df_mcmc_params %>% filter(ACCEPT),1)[,
                                         paste0("foi_init.",names(l_cntr_spec_params))])
  names(l_fit_params$foi_init) <- gsub("foi_init.","",names(l_cntr_spec_params))
  l_fit_params[1:4] <- tail(df_mcmc_params %>% filter(ACCEPT),1)[names(l_fit_params[1:4])]
}

# load from LatHypCube sampling
if (F) {
  df_sel_lhs <- lhs_partable %>% filter(LLH_sum==max(LLH_sum,na.rm=T)) # filter(if_all(everything(), ~ . !=0)) %>%
  l_fit_params <- as.list(df_sel_lhs[,joint_CoB_UK_params$fit_param_names[1:5]])
  l_fit_params$foi_init <- as.list( df_sel_lhs[,paste0("foi_init.",names(l_cntr_spec_params))] )
  names(l_fit_params$foi_init) <- gsub("foi_init.","",names(l_cntr_spec_params))
  joint_CoB_UK_params$k_recov <- (lhs_partable %>% filter(LLH_sum==max(LLH_sum,na.rm=T)))$k_recov
  rm(df_sel_lhs)
}


# list(p_F=0.5, sigma_F=0.33, sigma_S_baseval=5/1e4, slow_progr_expdep=0.08,
#          foi_init=list("India"=0.048,"Pakistan"=0.066,
#                        "Bangladesh"=0.05,"Sub_Saharan_Africa"=0.055) )
# ODE
# LLH: -24156.2 (params: 0.132,0.171,0.000267,0.0995,0.391,0.425,0.268,0.385)
# LLH: -23237.5 (params: 0.12,0.0839,3.84e-05,0.174,      0.38,0.513,0.447,0.631)
# LLH: -28612.2 (params:  0.444,0.293,0.000477,0.102,  0.063,0.0634,0.0545,0.0627)
# LLH: -23562.81 (params: 0.235,0.0695,1.57e-06,0.296 0.119,0.144,0.134,0.162)
# ALGEBR
# LLH: -23217 (0.177,0.0634,1.89e-06,0.284 0.197,0.234,0.219,0.303)
# LLH: -22589.79 (0.1373,0.05297,1.327e-06  0.2934,0.337, 0.467, 0.6426387)

# foldername
# if (!exists("l_fit_params$l_joint_fit_captions")) { l_fit_params$l_joint_fit_captions <- list() }
l_fit_params$l_joint_fit_captions$par_names <- paste0( 
  paste0(gsub("_","",gsub("Sub_Saharan_Africa","SSAfr",
    gsub("Bangladesh","BGD", gsub("Pakistan","PAK", gsub("India","IND",
      gsub("foi.init.|baseval|slow_progr_","", 
           names(unlist(l_fit_params[joint_CoB_UK_params$fit_param_names])) ))))) ),
               signif(unlist(l_fit_params[joint_CoB_UK_params$fit_param_names]),2)),collapse="_")
l_fit_params$l_joint_fit_captions$log_flag=F
l_fit_params$foi_opt = "const"

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN SIMUL
# (progression matrices internally regenerated from progression parameters)
tic()
l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_fit_params[joint_CoB_UK_params$fit_param_names],
  model_type=joint_CoB_UK_params$CoB_model_type,
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
  flag_reshape=T)
toc()

########################## ########################## ##########################
########################## ########################## ##########################

# all likelihoods
unlist(lapply(names(l_cntr_spec_params), 
              function(x) l_incid_age_tfrom_imm[[x]]$LLH)) %>% sum()

# PLOT for ALL ETHNIC GROUPS
fcn_plot_joint_fit(sel_var="n_t_5yr",
    list_incid_age_tfrom_imm=l_incid_age_tfrom_imm[names(l_data$l_ets_plot_multi_cntr)],
    joint_params=joint_CoB_UK_params,
    fit_params=l_fit_params,
    list_ets_data=l_data$l_ets_plot_multi_cntr,
    list_cntr_spec_params=l_cntr_spec_params,
    plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0("output/inflow_progr_immigr/manual_fits/foi_", 
         l_fit_params$foi_opt,"/", l_fit_params$l_joint_fit_captions$par_names,
         "/joint_fit_TSINCE",".png") %>% 
    ggsave(width=44,height=22,units="cm")
  # ifelse(l_fit_params$l_joint_fit_captions$log_flag,"_LOG","")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot total numbers in ETS vs model

fcn_plot_all_eth_ets_model_yearly_total(
        list_ets = l_data$l_ets_plot_multi_cntr,
        list_model_incid = l_incid_age_tfrom_imm,
        fit_params = l_fit_params, 
        joint_params=joint_CoB_UK_params,
        list_cntr_spec_params=l_cntr_spec_params)
# SAVE
if (F) {
  paste0(c("output/inflow_progr_immigr/manual_fits/foi_",
           l_fit_params$foi_opt,"/",
           l_fit_params$l_joint_fit_captions$par_names,"/",
           "all_eth_totals_fit_Ltypes.png"),collapse="") %>% 
    ggsave(width=44,height=22,units="cm")
}

# total_immigr inflow
if (F) {
fcn_plot_immigr_totals(joint_pars = joint_CoB_UK_params,
                       min_plot_year = 1980,
                       l_cntr_spec_pars = l_cntr_spec_params,
                       flag_plot_return = T) # ,min_plot_year = 1980
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# simulate/plot ONE ETHNIC GROUP group -------------------

l_fit_params$l_joint_fit_captions$x_sel=c("India","Pakistan",
                             "Bangladesh","Sub_Saharan_Africa")[1]
tic()
l_incid_age_tfrom_imm$l_sol <- fcn_single_run_joint_alg_dde_model(
  sel_eth = l_fit_params$l_joint_fit_captions$x_sel,
  fit_params = l_fit_params[joint_CoB_UK_params$fit_param_names],
  joint_pars = joint_CoB_UK_params,
  list_cntr_spec_pars = l_cntr_spec_params  ) # l_vect_foi = NA
toc()
# fcn_single_run_joint_ode_dde_model

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot fit for ONE ETHNIC group (in UK)
fcn_plot_single_ethn_fit_tsince_age(
      df_incid=l_incid_age_tfrom_imm$l_sol,
      l_ets=l_data$l_ets_plot_multi_cntr,
      sel_eth_group=l_fit_params$l_joint_fit_captions$x_sel,
      log_flag_val=F, 
      var_plot=c("t_since","age")[1],
      default_params = joint_CoB_UK_params,
      fit_params = l_fit_params[joint_CoB_UK_params$fit_param_names],
      stand_theme=joint_CoB_UK_params$standard_theme)

# SAVE
if (F) {
  with(l_fit_params,
       paste0("output/inflow_progr_immigr/manual_fits/foi_",foi_opt,"/",
         l_joint_fit_captions$par_names,"/",
         l_joint_fit_captions$x_sel,"_fit.png",collapse="")) %>%
    ggsave(width=44,height=22,units="cm")
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# prevalence (in CoB) in 1975 or its dynamics
l_fit_params$l_plot_preval=list("plot_type"=c("stat","dyn")[2],
                                 "var_name"=c("Ls","Lf","I")[2],
                                "y_scale"=c("fixed","free_y")[2],
                                "min_year"=1980, "val_abline"=30)
# plot
fcn_CoB_prevalence_plot(sel_eth=l_fit_params$l_joint_fit_captions$x_sel, 
                        joint_sol=l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol,
                        plot_params=l_fit_params$l_plot_preval,
                        joint_params=joint_CoB_UK_params)

if (F) {  
  with(l_fit_params,
       paste0("output/inflow_progr_immigr/manual_fits/foi_",
                           foi_opt,"/",l_joint_fit_captions$par_names,
                           "/",l_joint_fit_captions$x_sel,"_",
                           l_plot_preval$var_name,"_preval_", 
                           l_plot_preval$plot_type, ".png",collapse="")) %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# single calc using `run_joint_alg_dde_model()`

# l_fit_params$l_joint_fit_captions$x_sel <- names(l_cntr_spec_params)[1]

ll_params = list(
    # universal params
    t_step_uk=joint_CoB_UK_params$t_step_uk,
    t_step_CoB=joint_CoB_UK_params$t_step_CoB,
    CoB_model_type=joint_CoB_UK_params$CoB_model_type,
    n_dim=joint_CoB_UK_params$n_dim,
    d_age=joint_CoB_UK_params$d_age,
    n_age=joint_CoB_UK_params$n_age,
    k_recov=joint_CoB_UK_params$k_recov,
    k_TB_death=joint_CoB_UK_params$k_TB_death,
    sim_start_yr=joint_CoB_UK_params$sim_start_yr,
    sim_end_yr=joint_CoB_UK_params$sim_end_yr,
    agestr_data_start_yr=joint_CoB_UK_params$agestr_data_start_yr,
    data_start_year=joint_CoB_UK_params$data_start_year,
    # country-INDEPENDENT fitting params
    p_F=l_fit_params$p_F,
    sigma_S=fcn_create_progr_vect_matr(l_params=l_fit_params,
                     default_params=joint_CoB_UK_params)$sigma_S_vals,
    sigma_F=l_fit_params$sigma_F,
    # country-SPECIFIC fitting (FOI) params
    foi_init=l_fit_params$foi_init[[l_fit_params$l_joint_fit_captions$x_sel]],
    # country-specific demogr/FOI params
    scaling_fact_initguess=joint_CoB_UK_params$scaling_fact_initguess,
    pop_struct_1975=l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$CoB_pop_dyn[
      with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1,],
    contact_matr=l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$cont_matr, 
    m_CoB_deaths_by_age=l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$m_CoB_deaths_by_age,
    ann_births_from1950=l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$ann_births,
    # parameters for domestic (UK) pop
    m_inflow_total_volumes=l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$m_inflow_total_volumes )
# sparse matrices
ll_params$K_sum_fast <- Matrix(fcn_create_progr_vect_matr(l_params = l_fit_params,
                      default_params=joint_CoB_UK_params)$K_progr_fast + 
                       joint_CoB_UK_params$K_age + 
                       l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$K_emigr + 
                       l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$K_death ,sparse=T)
ll_params$K_sum_slow <- Matrix(fcn_create_progr_vect_matr(
                       l_params = l_fit_params,
                        default_params=joint_CoB_UK_params)$K_progr_slow + 
                        joint_CoB_UK_params$K_age + 
                        l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$K_emigr + 
                        l_cntr_spec_params[[l_fit_params$l_joint_fit_captions$x_sel]]$K_death ,sparse=T)
# RUN
# l_fit_params$l_joint_fit_captions$x_sel
tic(); xx=run_joint_alg_dde_model(l_pop_params = ll_params); toc()
tt <- t(as.data.frame(lapply(1:nrow(xx$df_dom), function(n_r) unlist(lapply(1:36, 
              function(x) sum(xx$df_dom[n_r,(0:19)*36+x])))))); rownames(tt) <- c()
# plot
plot((1:46)+1975,tt[,1],ylim = c(0,60e3))
lapply(1:ncol(tt), function(x) lines((1:46)+1975,tt[,x]))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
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
         l_fit_params$foi_opt,"/",l_fit_params$l_joint_fit_captions$par_names,
         "/",l_fit_params$l_joint_fit_captions$x_sel,"_CoB_dyn.png") %>% 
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
#                                         sigma_S_baseval=5/1e4,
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
#                           rep(l_cntr_spec_params$India$m_inflow_total_volumes[i,],1/joint_CoB_UK_params$t_step_uk),
#                               nrow=1/joint_CoB_UK_params$t_step_uk)*joint_CoB_UK_params$t_step_uk
# }
# 
# # check
# plot((1:nrow(interpolated_matrix))/2,rowSums(interpolated_matrix),type = "b")
# lines(rowSums(l_cntr_spec_params$India$m_inflow_total_volumes)/2,col="blue",type="p",cex=2)
# abline(v = 51)