### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# need to be pre-generated and stored:
# contact_matr=joint_CoB_UK_params$cont_matr,
# death_rate_1950=joint_CoB_UK_params$death_rate_1950,
# K_death=joint_CoB_UK_params$K_death,
# m_CoB_deaths_by_age=joint_CoB_UK_params$m_CoB_deaths_by_age,
# birth_rate_pre1950=joint_CoB_UK_params$birth_rate_pre1950,
# ann_births=joint_CoB_UK_params$ann_births,
# m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
# CoB_init_cond=with(joint_CoB_UK_params,CoB_pop_dyn[nrow(CoB_pop_dyn)-(sim_end_yr-sim_start_yr),]),
# K_emigr=joint_CoB_UK_params$K_emigr

# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")
# this loads ETS data as well

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# assign the fitting params
l_fit_params = list(p_F=0.18, sigma_F=0.24,
                    sigma_S_baseval=5e-4, slow_progr_expdep=0.08,
                    foi_init=list("India"=0.166,"Pakistan"=0.49,
                          "Bangladesh"=0.2,"Sub_Saharan_Africa"=0.21))
l_foi_estimates$sel_opt = "const"

# LLH: -24156.2 (params: 0.132,0.171,0.000267,0.0995,0.391,0.425,0.268,0.385)
# LLH: -23237.5 (params: 0.12,0.0839,3.84e-05,0.174,0.38,0.513,0.447,0.631)
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN SIMUL
# (progression matrices internally regenerated from progression parameters)
tic()
l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_fit_params,
  ethn_names=names(l_ets_plot_multi_cntr),
  list_foi_estimates=l_foi_estimates[[l_foi_estimates$sel_opt]],
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_ets_plot_multi_cntr,
  flag_reshape = T)
toc()

########################## ########################## ##########################
########################## ########################## ##########################

# all likelihoods
unlist(lapply(names(l_cntr_spec_params), 
              function(x) l_incid_age_tfrom_imm[[x]]$LLH)) %>% sum()

# PLOT for ALL ETHNIC GROUPS
fcn_plot_joint_fit(list_incid_age_tfrom_imm=l_incid_age_tfrom_imm,
                   sel_var="n_t_5yr",
                   list_ets_data=l_ets_plot_multi_cntr,
                   l_caption=fcn_joint_fit_caption_df_llh(
                     list_fit_params = l_fit_params,
                     list_cntr_spec_params = l_cntr_spec_params,
                     joint_params = joint_CoB_UK_params,
                     l_ets_plot = l_ets_plot_multi_cntr,
                     k_sel_fit_pars = 4),
                   list_cntr_spec_params=l_cntr_spec_params,
                   list_foi_estimates=l_foi_estimates,
                   plot_theme=standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$folder_path,"manual_fits/foi_", 
         l_foi_estimates$sel_opt,"/",
         paste0(paste0(gsub("_|baseval","",names(l_fit_params)[1:4]),
             signif(unlist(l_fit_params[names(l_fit_params)[1:4]]),2) ),collapse="_"),
         "/joint_fit_TSINCE",ifelse(log_flag,"_LOG",""),".png") %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# simulate/plot one group -------------------

l_joint_fit_captions$x_sel=c("India","Pakistan",
                             "Bangladesh","Sub_Saharan_Africa")[1]
tic()
l_sol <- fcn_single_run_joint_ode_dde_model(
  sel_eth = l_joint_fit_captions$x_sel,
  fit_params = l_fit_params,
  joint_pars = joint_CoB_UK_params,
  list_cntr_spec_pars = l_cntr_spec_params,l_vect_foi = 1)
toc()

# create dataframe of incid cases
l_sol$df_dom_reshaped <- fcn_matrix_to_df_incid_age_tfrom_imm(
  model_output = l_sol$df_dom,
  default_params = joint_CoB_UK_params,
  new_params = list(sigma_S=fcn_create_progr_vect_matr(l_params=l_fit_params,
          default_params=joint_CoB_UK_params)$sigma_S_vals,
          sigma_F=l_fit_params$sigma_F))
# calc LLH
l_joint_fit_captions$llh_val=fcn_calc_log_llh(
  list_sol = l_sol,
  list_ets = l_ets_plot_multi_cntr[[l_joint_fit_captions$x_sel]],
  default_params=joint_CoB_UK_params,
  new_params=list(sigma_S=fcn_create_progr_vect_matr(l_params=l_fit_params,
        default_params=joint_CoB_UK_params)$sigma_S_vals,
  sigma_F=l_fit_params$sigma_F) )


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot fit in UK
fcn_plot_single_ethn_fit_tsince_age(
      df_incid=l_sol$df_dom_reshaped,
      l_ets=l_ets_plot_multi_cntr,
      sel_eth_group=l_joint_fit_captions$x_sel,
      log_flag_val=F, var_plot=c("t_since","age")[1],
      default_params = joint_CoB_UK_params,
      fit_params = l_fit_params,
      LLH_flag=l_joint_fit_captions$llh_val, 
      stand_theme=standard_theme)
# SAVE
if (F) {
  paste0(c("output/inflow_progr_immigr/mcmc/joint_fits/manual_fits/foi_",
         l_foi_estimates$sel_opt,"/",
         paste0(paste0(gsub("_|baseval","",names(l_fit_params)[1:4]),
                       signif(unlist(l_fit_params[names(l_fit_params)[1:4]]),2) ),
                collapse="_"),"/", l_joint_fit_captions$x_sel,"_fit.png"),collapse="") %>% 
    ggsave(width=44,height=22,units="cm")
}

# plot total numbers in ETS vs model
bind_rows(
  bind_rows(lapply(names(l_incid_age_tfrom_imm), function(x) 
    l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% mutate(eth=x))) %>% 
  group_by(year,eth) %>% summarise(value=sum(value)) %>% 
    mutate(type="data",L_type="all"),
  bind_rows(lapply(names(l_incid_age_tfrom_imm), function(x) 
    l_incid_age_tfrom_imm[[x]]$result %>% mutate(eth=x))) %>% 
  filter(year %in% unique(l_ets_plot_multi_cntr$India$matr_ets$year) ) %>%
  group_by(year,eth,L_type) %>% 
  summarise(value=sum(value)) %>% mutate(type="model") %>%
    group_by(year,eth) %>% mutate(L_all=sum(value)) %>%
    pivot_longer(cols = c(value,L_all)) %>%
    mutate(name=ifelse(name %in% "L_all",name,L_type)) %>%
    select(!L_type) %>% rename(L_type=name) %>% unique() ) %>%
ggplot(aes(x=year,y=value,color=type,linewidth=type)) + facet_wrap(~eth,scales="free_y") +
  geom_line(aes(group=L_type,linetype=L_type)) + geom_point() +
  scale_color_manual(values = c("red","black")) +
  scale_linewidth_manual(values=c(1/6,1/2)) +
  scale_linetype_manual(values = c("solid","solid","dotted","dashed")) +
  scale_x_continuous(breaks=unique(l_ets_plot_multi_cntr$India$matr_ets$year)) +
  ylim(c(0,NA)) + theme_bw() + standard_theme
# SAVE
if (F) {
  paste0(c("output/inflow_progr_immigr/mcmc/joint_fits/manual_fits/foi_",
           l_foi_estimates$sel_opt,"/",
           paste0(paste0(gsub("_|baseval","",names(l_fit_params)[1:4]),
                         signif(unlist(l_fit_params[names(l_fit_params)[1:4]]),2) ),
                  collapse="_"),"/", "all_eth_totals_fit_Ltypes.png"),collapse="") %>% 
    ggsave(width=44,height=22,units="cm")
}

# total_immigr inflow
fcn_plot_immigr_totals(joint_pars = joint_CoB_UK_params,min_plot_year = 1990,
                       l_cntr_spec_pars = l_cntr_spec_params,
                       flag_plot_return = T) # ,min_plot_year = 1980

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# prevalence (in CoB) in 1975 or its dynamics
l_plot_preval=list("plot_type"=c("stat","dyn")[2],
                 "var_name"=c("Lf_Ls","Ls","Lf","I")[2])
fcn_CoB_prevalence_plot(sel_eth=l_joint_fit_captions$x_sel, 
                        joint_sol=l_sol$ode_sol[,-1],
                        plot_type=l_plot_preval$plot_type,
                        var_name=l_plot_preval$var_name,
                        joint_params=joint_CoB_UK_params, 
                        cob_matr_pop_dyn = with(joint_CoB_UK_params,
                              sapply(1:n_age, function(x) rowSums(l_sol$ode_sol[,-1][,
                              seq(x,ncol(l_sol$ode_sol[,-1]),by=n_age)]))),
                        min_year = 1950, val_abline=10, 
                      plot_theme=standard_theme)
if (F) {  
  paste0("output/inflow_progr_immigr/mcmc/joint_fits/manual_fits/foi_",
         l_foi_estimates$sel_opt,"/",
         paste0(paste0(gsub("_|baseval","",names(l_fit_params)[1:4]),
                       unlist(l_fit_params[1:4])),collapse="_"),
         "/",l_joint_fit_captions$x_sel,"_",
         l_plot_preval$var_name,"_preval_", 
         l_plot_preval$plot_type, ".png",collapse="") %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot CoB dynamics (absolute numbers [millions])
data.frame(l_sol$ode_sol) %>% 
  setNames(c("time",unlist(lapply(c("S","L_s","L_f","I","R"), 
                                  function(x) paste0(x,1:joint_CoB_UK_params$n_age))))) %>%
  pivot_longer(!time) %>%
  filter(grepl("L|I",name)) %>%
  mutate(time=joint_CoB_UK_params$sim_start_yr+time,
         age=as.numeric(gsub("[^0-9]","",name)),
         name=gsub("[^a-zA-Z]","",name)) %>% # filter(time > 1950) %>%
  ggplot(aes(x=time,y=value/1e6,group=age,color=age*2.5)) +
  facet_wrap(~name,scales="free_y") + labs(color="age") + 
  scale_y_continuous(expand = expansion(mult = 0.01)) +
  ylab("million ppl") + geom_line(alpha=1/2) + theme_bw()
# SAVE
if (F) {
  paste0("output/inflow_progr_immigr/mcmc/joint_fits/manual_fits/",
         paste0(paste0(gsub("_","",names(l_fit_params)[1:4]),
                       unlist(l_fit_params[names(l_fit_params)[1:4]])),collapse="_"),
         "_FOI",l_foi_estimates$sel_opt,"/",
         l_joint_fit_captions$x_sel,"_CoB_dyn.png") %>% ggsave(width=44,height=22,units="cm")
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
    theme_bw() + standard_theme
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
