### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_params$cntr_spec`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# load country-specific params into the list `l_params$cntr_spec`
# should we use an initial condition for 1975?
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
# if (F) {
# flag_init_cond=F; flag_init_cond_corr=F
# all_adj_params <- c("p_F",             # 1
#                     "sigma_F",           # 2
#                     "slowprogr_baseval", # 3
#                     "slow_progr_expdep", # 4
#                     "k_recov",           # 5
#                     "k_TB_death",        # 6
#                     "foi_uk",            # 7-10
#                     "foi_cob"          # 11-14
#                     )
# fit_param_names <- grep("p_F|sigma|slow_progr_expdep|foi",all_adj_params,value=T) # |foi
# # shld params be re-created or loaded from file?
# create_params_from_scratch=F
# # create params
# source("inflow_progr_immigr/functions/create_multicntr_param_list.R")
# }

# LOAD data inputs
# or LOAD all params from saved files
# source("inflow_progr_immigr/functions/create_param_lists.R")
load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# check inflow type
map_chr(l_params$cntr_spec, pluck, "assumed_imm_flow")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS data shld be in line w/ model settings

if (max(l_params$data$l_ets_plot_multi_cntr$India$matr_ets$n_tse) != 
    with(l_params$joint,(sim_end_yr-imm_flow_sim_start_yr)/d_age) ) {
l_params$data$l_ets_plot_multi_cntr <- fcn_create_ets_data_struct(joint_pars = l_params$joint)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
## Emigration matrices - check dimension

if ( with(l_params$joint, (sim_end_yr-imm_flow_sim_start_yr)/d_age) !=
with(l_params, ncol(cntr_spec$India$K_emigr$all)/joint$n_age) ) {

l_params$cntr_spec <- fcn_create_emigr_matrs(list_cntr_spec_par = l_params$cntr_spec,
                       list_data = l_params$data,
                        joint_params = l_params$joint)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### 
# SET MCMC params (LAST accepted iter from mcmc)
# l_mcmc_loop <- list()

l_mcmc_loop <- fcn_set_l_mcmc_all_param(
    niter=1e3,
    type=c("manual","last_mcmc")[1],
    df_mcmc = if (exists("l_mcmc_loop")) {
                  tail(l_mcmc_loop$df_mcmc_params,200)} else {NA},
    prior_means=c( 0.38, 0.22, 0.14,
                c(0.0017,0.0016,0.0027,0.0017), # FOI_UK
                c(0.0016,0.0016, 0.0011,0.0023), # FOI_CoB
                c(2005,0.15), # uk_trend
                c(1983,0.036) # cob_trend
                ), 
    joint_params = l_params$joint,
    folder_path = "output/inflow_progr_immigr/mcmc/", # transmission_model/joint_fits/
    cntr_names = names(l_params$cntr_spec),
    lower_lim_pars = c("uk_trend.yr"=1950, "uk_trend.coeff"=-2,
                       "cob_trend.yr"=1950, "cob_trend.coeff"=-2),  
    upper_lim_pars = c( "p_F"=1, "sigma_F"=1,
        "slow_progr_expdep"=min(with(l_params$joint,log(3/fixed_param_vals$slowprogr_baseval)/n_age),1/2), #
        "foi_cob"=7/1e3, "foi_uk"=6/1e3,
        "uk_trend.yr"=2018L, "uk_trend.coeff"=2, 
        "cob_trend.yr"=2018L, "cob_trend.coeff"=2),
    l_step_size=list(sd_scale=1, rel_step_size_scalar=3/1e3),
    # COVAR matrix
    l_covar=list(covar_use_flag=T,
                 block_covar=F,
                 covar_start=15, 
                 covar_def_weight=0.25, # covar_range=2, 
                 min_eig_val=1e-8, use_trunc_distrib=T),
  # ADAPTIVE step size
    l_adapt=list("adapt_T_F"=T,
                 "epsilon"=1e-4,
                 "exp_acc_rate"=0.234,
                 "start"=2,
                 "max_scaling"=10)
  )

# colMeans(tail(l_mcmc_loop$df_mcmc_params[,l_mcmc_loop$fit_col_names],20))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN THE LOOP
# Check of lin/nonlin CoB/UK model? l_params$joint$uk_nonlin_flag
tic()
l_mcmc_loop$df_mcmc_params <- fcn_run_mcmc(
                   list_mcmc_params=l_mcmc_loop, # contains run length too
                   joint_params=l_params$joint,
                   list_cntr_spec=l_params$cntr_spec,
                   # !!!! FULL DATASET OR TRUNCATED?
                   list_data=l_params$data,
                   print_freq_every_nth = c(1,20), # show every nth acc / rejected parsets
                   print_flags_acc_rej=c(T,T),
                   rtmv_alg_type=c("rejection","gibbs")[1])
toc()

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results

if (T) {
  gsub(",","_",
    paste0(l_mcmc_loop$folder_path,
           fcn_appendto_l_mcmc_loop(
             list_mcmc_loop=l_mcmc_loop, 
             list_pars=l_params)$param_subfolder,".csv") ) %>%
    write_csv(x=l_mcmc_loop$df_mcmc_params )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# read in results from existing run

if (F){
  # FILENAME
  Rdata_filename <- grep(pattern = "slowprog1e-06",
       list.files(path = "output/inflow_progr_immigr/mcmc", 
             pattern=".Rdata",full.names=T),value=T)[3]
  # LOAD
  if (!exists("l_mcmc_loop")) {l_mcmc_loop <- list()}
  l_mcmc_loop$Rdata_filename <- Rdata_filename; rm(Rdata_filename)
  load(l_mcmc_loop$Rdata_filename) # l_mcmc_loop$folder_path,
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE MCMC results ---------------

# trace LLH of accepted parsets
plot(l_mcmc_loop$df_mcmc_params$post_LLH,type="b",ylab="logLLH",cex=1/3)

# select burn-in threshold
l_mcmc_loop$n_burn_in <- 350 # ; dev.off() # round(0.2*nrow(l_mcmc_loop$df_mcmc_params))
with(l_mcmc_loop, plot( (n_burn_in+1):nrow(l_mcmc_loop$df_mcmc_params),
      l_mcmc_loop$df_mcmc_params[-(1:n_burn_in),]$post_LLH,
          xlab="n_acc_iter",type="b",ylab="logLLH",cex=1/5))
# abline(v=l_mcmc_loop$n_burn_in,col="red")
# mean of accepted params, folder names...
l_mcmc_loop <- fcn_appendto_l_mcmc_loop(
                    list_mcmc_loop=l_mcmc_loop, # df_mcmc_results=,
                    list_pars=l_params)
# ESS plot
fcn_plot_ess(df_mcmc = l_mcmc_loop$df_mcmc_params,
              list_mcmc = l_mcmc_loop,
              joint_params = l_params$joint)
if (F) {
paste0(l_mcmc_loop$full_path,"ESS_plot.pdf") %>%
    ggsave(width=33,height=16,units="cm")
  } 

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# autocorrelation plot
fcn_plot_autocorr_mcmc(l_mcmc=l_mcmc_loop,
              joint_params=l_params$joint)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path,"autocorr.pdf") %>%
    ggsave(width=33,height=16,units="cm")
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# save mcmc evolution ---------------
if (F) {
  pdf(paste0(l_mcmc_loop$full_path,"mcmc_thread_llh.pdf"),
      width=33,height=23) # ,res = 100,units="cm"
  with(l_mcmc_loop,plot( c(NA,(n_burn_in+1):nrow(l_mcmc_loop$df_mcmc_params)),
    c(NA,l_mcmc_loop$df_mcmc_params$post_LLH[-(1:n_burn_in)]),
    type="b",ylab="logLLH", xlab="n iter"))  # cex=1,cex.axis=3, cex.lab=4, cex.main=5,
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ###
# caterpillar plot ---------------

fcn_caterpillar_plot(datafr_mcmc = l_mcmc_loop$df_mcmc_params,
                     list_mcmc = l_mcmc_loop,
                     joint_params = l_params$joint,
                     cntr_names = names(l_params$cntr_spec),
                     plot_opts=list(show_LLH=F,
                                    geom_point=F,
                                    mean_norm=F,
                                    log=F))
if (F) {
  paste0(l_mcmc_loop$full_path,"param_traces_caterpillar.pdf") %>%
    ggsave(width=33,height=25,units="cm")
}

# FoIs: CoB/UK ratio (not comparable if one is NONLIN and other is LIN!!)
lapply(list(1:4,5:8), function(x) with(l_mcmc_loop, 
  colMeans(l_mcmc_loop$df_mcmc_params[-(1:n_burn_in),] %>%
      select(contains("foi")) )[x])) |> (\(x) x[[2]] / x[[1]])()

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# histograms of parameters  ---------------
fcn_plot_mcmc_posterior_histogr(
        datafr_mcmc=l_mcmc_loop$df_mcmc_params, #  %>% select(!foi_uk.Sub_Saharan_Africa)
        list_mcmc=l_mcmc_loop,
        joint_params=l_params$joint,
        facet_scales="free",
        x_text_scale=0.5,y_text_scale=0.07)

if (F) {
  paste0(l_mcmc_loop$full_path,"param_histograms.pdf") %>%
    ggsave(width=33,height=25,units="cm", device=cairo_pdf)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# FoIs/LLHs separately

local({
  sel_var=c("LLH","foi")[1]
  save_flag=T
p <- l_mcmc_loop$df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),] %>%
  select(contains(sel_var)) %>% 
  # row_number(var="n_it") %>% 
  mutate(n_it=as.numeric(row_number())) %>%
  pivot_longer(!n_it) %>%
  filter(!grepl("prior|sum",name)) %>%
  mutate(name=fcn_shorten_geogr_names(name)) %>%
ggplot(aes(x=n_it,y=value,group=1)) +
  facet_wrap(~name,scales="free_y",ncol=4) +
  labs(caption=gsub("(foi_(cob|uk)\\.IND)", "\n\\1", l_mcmc_loop$param_caption, perl=T)) +
  geom_line(alpha=2/3,linewidth=1/4) + # geom_point(shape=21,alpha=1/3) +
  ylab(sel_var) + # scale_y_log10() + 
  theme_bw() + l_params$joint$standard_theme
print(p)
if (save_flag) {
  paste0(l_mcmc_loop$full_path,sel_var,"_trace.pdf") %>%
    ggsave(width=33,height=16,units="cm") }
})

# ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # cumul accept rate
# if (F) {
# # png(paste0(l_mcmc_loop$full_path,"/accept_rate.pdf"),
# #     width=33,height=23,units="cm",res = 100)
# plot(100*(1:nrow(l_mcmc_loop$df_mcmc_params))/l_mcmc_loop$df_mcmc_params$n_it,
#     ylab="cumul accept %",cex=1/4,type="l",ylim=c(0,50))
# abline(h=c(0,23),col="red") #,ylim=c(0,1)  ,log="y"
# # dev.off()
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# correlations? scatter plots

local({
  log_flag=F; save_flag=T
  df_input <- with(l_mcmc_loop,
      l_mcmc_loop$df_mcmc_params[-(1:n_burn_in),fit_col_names] %>%
      setNames(fcn_shorten_geogr_names(your_string=fit_col_names)))
  if (log_flag) { df_input <- log(df_input)}
  ifelse(loadedNamespaces() %in% "psych", "",  library(psych) )
  if (save_flag) {
  png(paste0(l_mcmc_loop$full_path, paste0("corr_plots",ifelse(log_flag,"_log",""),".png")),
      width=44,height=25,units="cm",res=85) } # 
  pairs.panels( df_input,
                method="pearson", # correlation method
                hist.col="lightgrey",cex.labels=1.3,
                density=T, # show density plots
                ellipses=T,cex.cor=2/3,cex=2/3,alpha=1/3) # cex.cor adjust?
  if (save_flag) {dev.off()}
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# sample from posterior distrib
l_mcmc_loop$l_post_sample_results <- fcn_sample_poster_run_sims(
  df_mcmc = l_mcmc_loop$df_mcmc_params,
  sample_size=10, 
  joint_pars=l_params$joint,
  list_mcmc_loop = l_mcmc_loop,
  list_cntr_spec_params = l_params$cntr_spec,
  list_data = l_params$data )

# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr",
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_params$cntr_spec,
                             joint_params=l_params$joint,
                             list_ets_data=l_params$data$l_ets_plot_multi_cntr, 
                             llh_label_y=0.9,flag_xlab="yrs-since-entry",
                             hjust_val=0.12,geomtext_size=4) # flag_log_y=F,flag_ets_line=T

# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path,"sampling_from_post_TSINCE.pdf") %>% 
    ggsave(width=36,height=26,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by AGE (facets by years, x-axis age)

fcn_plot_multiple_joint_fits(sel_var="age",
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_params$cntr_spec,
                             joint_params=l_params$joint,
                             list_ets_data=l_params$data$l_ets_plot_multi_cntr, 
                             llh_label_y=1)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path, "sampling_from_post_AGE.pdf") %>% 
    ggsave(width=36,height=26,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
# fcn_plot_multiple_joint_fits(list_post_sample_results = l_mcmc_loop$l_post_sample_results,
#                              list_ets_data=l_params$data$l_ets_plot_multi_cntr,
#                              joint_params=l_params$joint,
#                              llh_label_y=0.9,hjust_val=0.05,
#                              sel_var="age", x_var="year",
#                              facet_2nd_var="age",k_age=13,
#                              flag_ets_line=T,flag_aggreg_age=T,
#                              list_mcmc_loop=l_mcmc_loop,
#                              list_cntr_spec_params=l_params$cntr_spec)
# # SAVE
# if (F) {
#   paste0(l_mcmc_loop$full_path,"sampling_from_post_YEAR_AGE.png",collapse="") %>%
#   ggsave(width=33,height=16,units="cm")
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# TRUNCATE DATA?
# remove cases with t_since_entr > n_t_since*5 yrs
# if (F){
#   l_ets_truncated <- fcn_trunc_ets_by_tsince_age(type="age", 
#                                           n_age = 10, # n_t_since=3,
#                                           list_ets=l_params$data$l_ets_plot_multi_cntr)
# }


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
# fcn_plot_multiple_joint_fits(
#                     list_post_sample_results = l_mcmc_loop$l_post_sample_results,
#                     list_ets_data=l_params$data$l_ets_plot_multi_cntr,
#                     sel_var="n_t_5yr", x_var="year",
#                     llh_label_y=1,hjust_val = -0.1,
#                     facet_2nd_var="n_t_5yr",# flag_aggreg_age = T,k_age = 13,
#                     flag_ets_line=T, 
#                     list_mcmc_loop=l_mcmc_loop,
#                     list_cntr_spec_params=l_params$cntr_spec,
#                     plot_theme=l_params$joint$standard_theme)
# # SAVE
# if (F) {
#   paste0(l_mcmc_loop$full_path, "sampling_from_post_YEAR_TSINCE.png",collapse="") %>%
#   ggsave(width=33,height=22,units="cm")
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### plot immigr inflow
# if (F) {
# fcn_plot_immigr_totals(joint_pars=l_params$joint,
#                        l_cntr_spec_pars=l_params$cntr_spec,
#                        flag_plot_return=T)
# 
# # SAVE
# if (F) {
#   ggsave(paste0(l_mcmc_loop$folder_path,"immigr_flows.png"),
#          width=33,height=22,units="cm")
# }
# }


# # heatmap plot
# if (F) {
# fcn_create_all_variable_pairs(
#   df = l_mcmc_loop$df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),] %>% 
#     select(contains(c(l_params$joint$fit_param_names,"LLH_sum"))),
#   index_cols="LLH_sum") %>%
#   mutate(LLH_scaled=scale(LLH_sum)) %>%
# ggplot(aes(x=var1, y=var2, color=LLH_sum)) +
#   facet_wrap(~var_pair,scales = "free") + 
#   geom_point(alpha=1/10) +  
#   theme_bw() # labs(x = "Variable 1", y = "Variable 2", fill = "LLH Sum") +
# if (F) {
#   paste0(l_mcmc_loop$full_path,"LLH_heatmap_parampairs.png") %>%
#     ggsave(width=33,height=16,units="cm") }
# }

### ### ### ### ### ### ### ### ### ### ### ### 
# # variable infectiousness by age
# l_params$joint$vect_infness <- with(list(
#   xval=0:(l_params$joint$n_age-1), ymin=1/20,x_half=8,k=4),
#   ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))


# check/adjust duration of fast emigr
# l_params$joint$fast_emigr_dur <- 7.5
# l_params$cntr_spec <- fcn_check_set_fast_emigr_matr(
#   joint_pars = l_params$joint,
#   l_cntr_spec = l_params$cntr_spec)
# # PLOT
# plot(abs(diag(l_params$cntr_spec$India$K_emigr))[
#   1:with(l_params$joint,3+n_age*(fast_emigr_dur/d_age))],
#   type="b",ylab="annual leaving rate")