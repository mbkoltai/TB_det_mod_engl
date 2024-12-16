### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_cntr_spec_params`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# load country-specific params into the list `l_cntr_spec_params`
# should we use an initial condition for 1975?
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
flag_init_cond=F; flag_init_cond_corr=F
all_adj_params <- c("p_F",               # 1
                    "sigma_F",           # 2
                    "slowprogr_baseval", # 3
                    "slow_progr_expdep", # 4
                    "k_recov",           # 5
                    "k_TB_death",        # 6
                    "foi_init")          # 7 (7-10)
fit_param_names <- grep("p_F|sigma|slow|foi",all_adj_params,value=T) # |foi
# shld params be re-created or loaded from file?
create_params_from_scratch=F
# create params
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

# with k_recov
# LLH: -23672.4 (params: 0.135,0.115,0.000166,0.123,0.162,0.158,0.39,0.238,0.29)
# LLH: -23270.8 (params: 0.154,0.12,9.42e-05,0.148,0.193,0.145,0.177,0.32,0.426)

# check inflow type
map_chr(l_cntr_spec_params, pluck, "assumed_imm_flow")

# TRUNCATE DATA?
# remove cases with t_since_entr > n_t_since*5 yrs
if (F){
l_ets_truncated <- fcn_trunc_ets_by_tsince_age(type="age", 
                            n_age = 10, # n_t_since=3,
                            list_ets=l_data$l_ets_plot_multi_cntr)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
#
# SET MCMC params
# LAST accepted iter from mcmc
l_mcmc_loop <- fcn_set_l_mcmc_all_param(
    niter=1e3,
    type=c("manual","last_mcmc")[2],
    df_mcmc = if (exists("df_mcmc_params")) {df_mcmc_params} else {NA},
    prior_means=c(0.2412,0.08721,0.0001359,0.1377,
      c(0.02707,0.01736,0.02,0.01853) ),
      # unlist(l_singlerun_params[joint_CoB_UK_params$fit_param_names])
      # colMeans(tail(df_mcmc_params %>% select(contains(joint_CoB_UK_params$all_adj_params)),100))
      # c( setNames( values, unlist(lapply(joint_CoB_UK_params$fit_param_names, 
      #                   function(x) if (grepl("foi",x)) {rep(x,4)} else {x}) ) )),
    joint_params = joint_CoB_UK_params, # $fit_param_names,
    folder_path = "output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/",
    cntr_names = names(l_cntr_spec_params),
    upper_lim_pars = c("p_F"=1,"slow_progr_expdep"=0.3,"foi_init"=10),
    lower_lim_pars = c("k_recov"=1/3),
    l_step_size=list(sd_scale=1,rel_step_size_scalar=1/100),
    # COVAR matrix
    l_covar=list(covar_use_flag=T,
                 block_covar=T,
                 covar_start=2, covar_range=2, covar_def_weight=0.05,
                 min_eig_val=1e-8, use_trunc_distrib=T),
  # ADAPTIVE step size
    l_adapt=list("adapt_T_F"=T,
                 "epsilon"=1e-4,
                 "exp_acc_rate"=0.234, # /sqrt(length(joint_CoB_UK_params$fit_param_names))
                 "start"=2,
                 "max_scaling"=10)
  )

### ### ### ### ### ### ### ### ### ### ### ### 
# # variable infectiousness by age
# joint_CoB_UK_params$vect_infness <- with(list(
#   xval=0:(joint_CoB_UK_params$n_age-1), ymin=1/20,x_half=8,k=4),
#   ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))

### ### ### ### ### ### ### ### ### ### ### ### 
# RUN THE LOOP
tic()
df_mcmc_params <- fcn_run_mcmc(
                   list_mcmc_params = l_mcmc_loop, # contains run length too
                   joint_params = joint_CoB_UK_params,
                   # !!!! FULL DATASET OR TRUNCATED?
                   list_ets_data=l_data$l_ets_plot_multi_cntr, # l_ets_truncated 
                   list_cntr_spec=l_cntr_spec_params,
                   print_freq_every_nth = c(1,10), # show every nth acc / rejected parsets
                   print_flags_acc_rej=c(T,T) )
toc()

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results 

if (T) {
  fcn_df_mcmc_filename(foldername = l_mcmc_loop$folder_path,
                       list_mcmc_loop=l_mcmc_loop,
                       # list_foi_estimates = l_foi_estimates,
                       joint_pars=joint_CoB_UK_params) %>% 
    write_csv(x=df_mcmc_params )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# read in results from existing run

if (F){
  
  load(paste0("output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/",
    "pF0.24_sigmaF0.086_slowbase0.00014_slowexp0.14_IND0.026_PAK0.018_BGD0.02_SSAfr0.019.Rdata"))
}

# df_mcmc_params <- read_csv(
  #   paste0("output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/",
  #     "df_mcmc_priors_",
  #     "pF0.24_sigmaF0.086_slowprogr0.00014_expdep0.14_IND0.026_PAK0.018_BGD0.22_SSAfr0.019_",
  #     "20241212_081031.csv") ) # _noscaleinflow_noCovarFOI
  

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE MCMC results ---------------

# trace LLH of accepted parsets
plot(df_mcmc_params$post_LLH,type="b",ylab="logLLH",cex=1/3) # 
# select burn-in threshold
l_mcmc_loop$n_burn_in <- 200 # ; dev.off() # round(0.2*nrow(df_mcmc_params))
plot( (l_mcmc_loop$n_burn_in+1):nrow(df_mcmc_params),
      df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),]$post_LLH,
          xlab="n_acc_iter",type="b",ylab="logLLH",cex=1/5)
# abline(v=l_mcmc_loop$n_burn_in,col="red")
# mean of accepted params, folder names...
l_mcmc_loop <- fcn_appendto_l_mcmc_loop(
                    list_mcmc_loop = l_mcmc_loop,
                    df_mcmc_results = df_mcmc_params,
                    joint_par=joint_CoB_UK_params)

# autocorrelation
dir.create(path = l_mcmc_loop$full_path)
png(paste0(l_mcmc_loop$full_path,"autocorr.png"),
      width=33,height=23,units="cm",res=100)
autocorr.plot(as.mcmc(df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),1:8] %>% 
    filter(row_number() %% 10 == 1) ))
dev.off()

# effective sample size
lapply(0:70, function(x)
effectiveSize(as.mcmc(df_mcmc_params[-(1:((x+1)*150)),1:8])) ) %>%
  bind_rows() %>% mutate(n_it=row_number()*150) %>%
  pivot_longer(!n_it) %>%
ggplot(aes(x=n_it,y=value)) + facet_wrap(~name,scales="free_y") +
  geom_line() + ylab("ESS") +
  theme_bw() + joint_CoB_UK_params$standard_theme
if (F) {
  paste0(l_mcmc_loop$full_path,"ESS_plot.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# save mcmc evolution ---------------
if (F) {
  # dir.create(path = l_mcmc_loop$full_path)
  png(paste0(l_mcmc_loop$full_path,"mcmc_thread_llh.png"),
      width=33,height=23,units="cm",res = 100)
  plot( c(NA,(l_mcmc_loop$n_burn_in+1):nrow(df_mcmc_params)),
    c(NA,df_mcmc_params$post_LLH[-(1:l_mcmc_loop$n_burn_in)]),
    type="b",ylab="logLLH",cex=1/3,xlab="n iter")
  # abline(v=l_mcmc_loop$n_burn_in,col="red")
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# caterpillar plot ---------------

fcn_caterpillar_plot(datafr_mcmc = df_mcmc_params,
                     list_mcmc = l_mcmc_loop,
                     joint_params = joint_CoB_UK_params,
                     cntr_names = names(l_cntr_spec_params),
                     plot_opts=list( show_LLH=F,
                                     geom_point=F,
                                     mean_norm=F))
if (F) {
  paste0(l_mcmc_loop$full_path,"param_traces_caterpillar.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# histograms of parameters  ---------------
fcn_plot_mcmc_posterior_histogr(datafr_mcmc=df_mcmc_params,
                                list_mcmc=l_mcmc_loop,
                                joint_params=joint_CoB_UK_params)
if (F) {
  paste0(l_mcmc_loop$full_path,"param_histograms.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# FoIs/LLHs separately
local({
  sel_var=c("LLH","foi")[2]
df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),] %>%
  select(contains(sel_var)) %>% 
  rownames_to_column(var="n_it") %>% 
  mutate(n_it=as.numeric(n_it)) %>%
  pivot_longer(!n_it) %>%
  filter(!grepl("prior|sum",name)) %>%
ggplot(aes(x=n_it,y=value,group=1)) + 
  facet_wrap(~name,scales="free_y") +
  geom_line(alpha=2/3,linewidth=1/4) + # geom_point(shape=21,alpha=1/3) +
  theme_bw() + joint_CoB_UK_params$standard_theme # })
if (F) {
  paste0(l_mcmc_loop$full_path,sel_var,"_trace.png") %>%
    ggsave(width=33,height=16,units="cm") }
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# cumul accept rate
if (F) {
png(paste0(l_mcmc_loop$full_path,"/accept_rate.png"),
    width=33,height=23,units="cm",res = 100)
plot(100*(1:nrow(df_mcmc_params))/df_mcmc_params$n_it,
    ylab="cumul accept %",cex=1/4,type="l",ylim=c(0,50))
abline(h=c(0,23),col="red") #,ylim=c(0,1)  ,log="y"
dev.off()
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# correlations? scatter plots

if (F) {
  ifelse(loadedNamespaces() %in% "psych", "",  library(psych) )
  png(paste0(l_mcmc_loop$full_path,"corr_plots.png"),
      width=44,height=22,units="cm",res=150) 
  pairs.panels( df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),l_mcmc_loop$fit_col_names], 
                method="pearson", # correlation method
                hist.col="lightgrey",cex.labels=1.5, # 
                density=T,  # show density plots
                ellipses=T,cex.cor=1/2,cex=1/2,alpha=1/3) # cex.cor adjust?
  dev.off()
}

# heatmap plot
if (F) {
fcn_create_all_variable_pairs(
  df = df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),] %>% 
    select(contains(c(joint_CoB_UK_params$fit_param_names,"LLH_sum"))),
  index_cols="LLH_sum") %>%
  mutate(LLH_scaled=scale(LLH_sum)) %>%
ggplot(aes(x=var1, y=var2, color=LLH_sum)) +
  facet_wrap(~var_pair,scales = "free") + 
  geom_point(alpha=1/10) +  
  theme_bw() # labs(x = "Variable 1", y = "Variable 2", fill = "LLH Sum") +
if (F) {
  paste0(l_mcmc_loop$full_path,"LLH_heatmap_parampairs.png") %>%
    ggsave(width=33,height=16,units="cm") }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# sample from posterior distrib
l_mcmc_loop$l_post_sample_results <- fcn_sample_poster_run_sims(
  df_mcmc = df_mcmc_params,
  sample_size = 10, 
  joint_pars=joint_CoB_UK_params,
  list_mcmc_loop = l_mcmc_loop,
  list_cntr_spec_params = l_cntr_spec_params,
  list_ets_data = l_data$l_ets_plot_multi_cntr )

# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
# log_flag=F
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr",
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             joint_params=joint_CoB_UK_params,
                             list_ets_data=l_data$l_ets_plot_multi_cntr, 
                             llh_label_y=0.9,flag_xlab="yrs-since-entry",
                             hjust_val=0.12,geomtext_size=4) # flag_log_y=F,flag_ets_line=T
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path,"sampling_from_post_TSINCE.png") %>% 
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by AGE (facets by years, x-axis age)
fcn_plot_multiple_joint_fits(sel_var="age",
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             joint_params=joint_CoB_UK_params,
                             list_ets_data=l_data$l_ets_plot_multi_cntr, 
                             llh_label_y=1)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path, "sampling_from_post_AGE.png") %>% 
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(list_post_sample_results = l_mcmc_loop$l_post_sample_results,
                             list_ets_data=l_data$l_ets_plot_multi_cntr,
                             joint_params=joint_CoB_UK_params,
                             llh_label_y=0.9,hjust_val = 0.05,
                             sel_var="age", x_var="year",
                             facet_2nd_var="age",k_age=13,
                             flag_ets_line=T,flag_aggreg_age=T,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path,"sampling_from_post_YEAR_AGE.png",collapse="") %>%
  ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(
                    list_post_sample_results = l_mcmc_loop$l_post_sample_results,
                    list_ets_data=l_data$l_ets_plot_multi_cntr,
                    sel_var="n_t_5yr", x_var="year",
                    llh_label_y=1,hjust_val = -0.1,
                    facet_2nd_var="n_t_5yr",# flag_aggreg_age = T,k_age = 13,
                    flag_ets_line=T, 
                    list_mcmc_loop=l_mcmc_loop,
                    list_cntr_spec_params=l_cntr_spec_params,
                    plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path, "sampling_from_post_YEAR_TSINCE.png",collapse="") %>%
  ggsave(width=33,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### plot immigr inflow
if (F) {
fcn_plot_immigr_totals(joint_pars=joint_CoB_UK_params,
                       l_cntr_spec_pars=l_cntr_spec_params,
                       flag_plot_return=T)

# SAVE
if (F) {
  ggsave(paste0(l_mcmc_loop$folder_path,"immigr_flows.png"),
         width=33,height=22,units="cm")
}
}
