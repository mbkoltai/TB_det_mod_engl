### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_params$cntr_spec`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# source("inflow_progr_immigr/functions/create_param_lists.R")
# load(file="inflow_progr_immigr/l_params.Rdata")

# LOAD functions
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# check inflow type
# l_params$joint$assumed_imm_flow
# c("grad","zero","same")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# check if parameters consistent wth imm start year setting
# l_params$joint$imm_flow_sim_start_yr
if (F) {
l_params <- fcn_check_params_dep_imm_start_yr(list_param = l_params)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### 
# SET MCMC params either from
# last accepted iter from mcmc
# OR
# manually

# load previous MCMC
# LOAD Rdata file from MCMC
load(
  paste0(
    "repo_output/foicob_foiuk_fixed_expdecay_startyr2005/",
    "foicob_foiuk_fixed_expdecay_startyr2005_1_20260320_181244_end103309_nit_19142.Rdata" )
  )
# check if duplicates
if (F) {
l_mcmc$fixed_param_vals <- fcn_clean_fixed_param_vals(l_mcmc$fixed_param_vals)
}

# l_mcmc <- list()
l_mcmc <- fcn_set_l_mcmc_all_param(
    niter=1e2,
    type=c("manual","last_mcmc")[1],
    df_mcmc = if (exists("l_mcmc")) {
                  tail(l_mcmc$df_mcmc_params,50)} else {NA},
    joint_params = l_params$joint,
    folder_path = "output/inflow_progr_immigr/mcmc/", # transmission_model/joint_fits/
    # FITTING PARAMS
    # fit_param_names = names(l_params$joint$fit_pars_name_dim),
    prior_means=c(0.7,0.26,0.13,
                # c(5,6,4.6,9)/1e4, # FOI_CoB          
                # c(3,2,1.5,3.2)/1e4, # /1e4, # FOI_UK
                c(0.4,0.87,0.72,0.8), # cob_trend (decline)
                0.9 # uk_trend
                ),
    # lower_lim_pars = c("uk_trend_coeff"=0,"cob_trend_coeff"=0),
    upper_lim_pars = c(
        "p_F"=1, "sigma_F"=2,
        "slow_progr_expdep"=0.23,
        # min(with(l_params$joint,log(3/fixed_param_vals$slowprogr_baseval)/n_age),1/2)
        # "foi_cob"=0.1,
        # "foi_uk"=0.1,
        "cob_trend_coeff"=1,
        "uk_trend_coeff"=1 
        ), 
    lower_lim_pars = c("cob_trend_coeff"=-1),
    # step size, standard dev wrt prior, params that are unif distrib # sd_scale=1
    l_step_size=list(sd_as_prop_of_mean=1/2, # this is the SD to calc LLHs wrt prior 
                     init_cond_sd_scale=0.01, # for init cond what SD to use from mean
                     rel_step_size_scalar=1e-3,
                     unif_distr_pars="foi"), # |expdep|p_F|sigma_F|trend
    # COVAR matrix
    l_covar=list(covar_use_flag=T,
                 block_covar=F,
                 covar_start=15, 
                 covar_def_weight=0.25, # covar_range=2, 
                 min_eig_val=1e-8, use_trunc_distrib=T),
  # ADAPTIVE step size
    l_adapt=list("adapt_T_F"=T,
                 "epsilon"=3e-3,
                 "exp_acc_rate"=0.234,
                 "start"=2,
                 "max_scaling"=10)
  )

# colMeans(tail(l_mcmc$df_mcmc_params[,l_mcmc$fit_col_names],20))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN THE LOOP
# Check of lin/nonlin CoB/UK model? l_params$joint$uk_nonlin_flag

tic()
l_mcmc$df_mcmc_params <- fcn_run_mcmc(
                   list_mcmc_params=l_mcmc, # contains run length too
                   joint_params=l_params$joint,
                   list_cntr_spec=l_params$cntr_spec,
                   # !!!! FULL DATASET OR TRUNCATED?
                   list_data=l_params$data,
                   print_freq_every_nth = c(1,1), # show every nth acc / rejected parsets
                   print_flags_acc_rej=c(T,T),
                   rtmv_alg_type=c("rejection","gibbs")[1])
toc()

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results

if (T) {
  gsub(",","_",
    paste0(l_mcmc$folder_path,
           fcn_appendto_l_mcmc_loop(
             list_mcmc_loop=l_mcmc, 
             list_pars=l_params)$param_subfolder,".csv") ) %>%
    write_csv(x=l_mcmc$df_mcmc_params )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# read in results from existing run
# load(...)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE MCMC results ---------------

# trace LLH of accepted parsets
plot(l_mcmc$df_mcmc_params$post_LLH,type="l",ylab="logLLH",cex=1/3)

# THINNING
if (F) {
l_mcmc$df_mcmc_params <- l_mcmc$df_mcmc_params %>% slice(seq(1,n(),by=5))
plot(l_mcmc$df_mcmc_params$post_LLH,type="l",ylab="logLLH",cex=1/3)
}
# DEFINE BURN-IN
l_mcmc$n_burn_in <- 1e3

# append file name to list
l_mcmc <- fcn_appendto_l_mcmc_loop(
                    list_mcmc_loop=l_mcmc, # df_mcmc_results=,
                    list_pars=l_params)

# plot converged chain (LLH)
with(l_mcmc, plot( (n_burn_in+1):nrow(l_mcmc$df_mcmc_params),
      l_mcmc$df_mcmc_params[-(1:n_burn_in),]$post_LLH,
          xlab="n_acc_iter",type="l",ylab="logLLH",cex=1/5))

# abline(v=l_mcmc$n_burn_in,col="red")
# CREATE PATH and CAPTION
# l_mcmc <- fcn_appendto_l_mcmc(
#                     list_mcmc_loop=l_mcmc, # df_mcmc_results=,
#                     list_pars=l_params)
# convert to new terminal prompt
# fcn_path_to_term_input(l_mcmc$full_path)

### ### ### 
# ESS plot
if (F) {
  source("inflow_progr_immigr/functions/load_plot_theme.R")
fcn_plot_ess(df_mcmc = l_mcmc$df_mcmc_params,
              list_mcmc = l_mcmc,
              joint_params = l_params$joint)

paste0(l_mcmc$full_path,"ESS_plot.pdf") %>%
    ggsave(width=33,height=16,units="cm")
} 

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# autocorrelation plot

fcn_plot_autocorr_mcmc(list_mcmc=l_mcmc,
              joint_params=l_params$joint)
# SAVE
if (F) {
  paste0(l_mcmc$full_path,"autocorr.pdf") %>%
    ggsave(width=33,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# save mcmc evolution ---------------
if (F) {
  pdf(paste0(l_mcmc$full_path,"mcmc_thread_llh.pdf"),
      width=33,height=23) # ,res = 100,units="cm"
  with(l_mcmc,plot( c(NA,(n_burn_in+1):nrow(l_mcmc$df_mcmc_params)),
    c(NA,l_mcmc$df_mcmc_params$post_LLH[-(1:n_burn_in)]),
    type="l",ylab="logLLH", xlab="n iter"))
  # cex=1,cex.axis=3, cex.lab=4, cex.main=5,
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ###
# caterpillar plot ---------------

fcn_caterpillar_plot(datafr_mcmc = l_mcmc$df_mcmc_params,
                     list_mcmc = l_mcmc,
                     joint_params = l_params$joint,
                     cntr_names = names(l_params$cntr_spec),
                     alpha_val = 2/3,
                     plot_opts=list(show_LLH=F,
                                    geom_point=F,
                                    mean_norm=F,
                                    log=F))
if (F) {
  paste0(l_mcmc$full_path,"param_traces_caterpillar.pdf") %>%
    ggsave(width=33,height=25,units="cm")
}

# FoIs: CoB/UK ratio (not comparable if one is NONLIN and other is LIN!!)
# lapply(list(1:4,5:8), function(x) with(l_mcmc, 
#   colMeans(l_mcmc$df_mcmc_params[-(1:n_burn_in),] %>%
#       select(contains("foi")) )[x])) |> (\(x) x[[1]] / x[[2]])()

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# histograms of parameters  ---------------

fcn_plot_mcmc_posterior_histogr(
        datafr_mcmc=l_mcmc$df_mcmc_params,
        list_mcmc=l_mcmc,
        joint_params=l_params$joint,
        facet_scales="free",
        x_text_scale=0.5,y_text_scale=0.07)

if (F) {
  paste0(l_mcmc$full_path,"param_histograms.pdf") %>%
    ggsave(width=35,height=25,units="cm", device=cairo_pdf)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# correlations? scatter plots

local({
  log_flag=F; save_flag=F
  df_input <- with(l_mcmc,
      l_mcmc$df_mcmc_params[-(1:n_burn_in),fit_col_names] %>%
      setNames(fcn_shorten_geogr_names(your_string=fit_col_names)))
  if (log_flag) { df_input <- log(df_input)}
  ifelse(loadedNamespaces() %in% "psych", "",  library(psych) )
  if (save_flag) {
  png(paste0(l_mcmc$full_path, paste0("corr_plots",ifelse(log_flag,"_log",""),".png")),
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
# FoIs/LLHs separately

local({
  sel_var=c("LLH","cob|uk")[1]
  save_flag=F

p <- l_mcmc$df_mcmc_params[-(1:l_mcmc$n_burn_in),] %>%
  select(matches(sel_var)) %>% 
  # row_number(var="n_it") %>% 
  mutate(n_it=as.numeric(row_number())) %>%
  pivot_longer(!n_it) %>%
  filter(!grepl("prior|sum",name)) %>%
  mutate(name=fcn_shorten_geogr_names(name)) %>%
ggplot(aes(x=n_it,y=value,group=1)) +
  facet_wrap(~name,scales="free_y",ncol=4) +
  labs(caption=gsub("(foi_(cob|uk)\\.IND)", "\n\\1", l_mcmc$param_caption, perl=T)) +
  geom_line(alpha=2/3,linewidth=1/4) + # geom_point(shape=21,alpha=1/3) +
  xlab("") + ylab(sel_var) + # scale_y_log10() + 
  theme_bw() + l_params$joint$standard_theme
print(p)
if (save_flag) {
  paste0(l_mcmc$full_path,sel_var,"_trace.pdf") %>%
    ggsave(width=33,height=16,units="cm") }
})

# ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # cumul accept rate
# if (F) {
# # png(paste0(l_mcmc$full_path,"/accept_rate.pdf"),
# #     width=33,height=23,units="cm",res = 100)
# plot(100*(1:nrow(l_mcmc$df_mcmc_params))/l_mcmc$df_mcmc_params$n_it,
#     ylab="cumul accept %",cex=1/4,type="l",ylim=c(0,50))
# abline(h=c(0,23),col="red") #,ylim=c(0,1)  ,log="y"
# # dev.off()
# }


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# SAMPLE from MCMC, plot results

# sample from posterior distrib
l_mcmc$l_post_sample_results <- fcn_sample_poster_run_sims(
  df_mcmc = l_mcmc$df_mcmc_params,
  sample_size=10, 
  joint_pars=l_params$joint,
  list_mcmc_loop = l_mcmc,
  list_cntr_spec_params = l_params$cntr_spec,
  list_data = l_params$data )

# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr",
                             list_mcmc_loop=l_mcmc,
                             list_cntr_spec_params=l_params$cntr_spec,
                             joint_params=l_params$joint,
                             list_ets_data=l_params$data$l_ets_plot_multi_cntr, 
                             llh_label_y=0.9,flag_xlab="yrs-since-entry",
                             hjust_val=0.12,geomtext_size=4) # flag_log_y=F,flag_ets_line=T

# SAVE
if (F) {
  paste0(l_mcmc$full_path,"sampling_from_post_TSINCE.pdf") %>% 
    ggsave(width=36,height=26,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by AGE (facets by years, x-axis age)

fcn_plot_multiple_joint_fits(sel_var="age",
                             list_mcmc_loop=l_mcmc,
                             list_cntr_spec_params=l_params$cntr_spec,
                             joint_params=l_params$joint,
                             list_ets_data=l_params$data$l_ets_plot_multi_cntr, 
                             llh_label_y=1)
# SAVE
if (F) {
  paste0(l_mcmc$full_path, "sampling_from_post_AGE.pdf") %>% 
    ggsave(width=36,height=26,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
# fcn_plot_multiple_joint_fits(list_post_sample_results = l_mcmc$l_post_sample_results,
#                              list_ets_data=l_params$data$l_ets_plot_multi_cntr,
#                              joint_params=l_params$joint,
#                              llh_label_y=0.9,hjust_val=0.05,
#                              sel_var="age", x_var="year",
#                              facet_2nd_var="age",k_age=13,
#                              flag_ets_line=T,flag_aggreg_age=T,
#                              list_mcmc_loop=l_mcmc,
#                              list_cntr_spec_params=l_params$cntr_spec)
# # SAVE
# if (F) {
#   paste0(l_mcmc$full_path,"sampling_from_post_YEAR_AGE.png",collapse="") %>%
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
#                     list_post_sample_results = l_mcmc$l_post_sample_results,
#                     list_ets_data=l_params$data$l_ets_plot_multi_cntr,
#                     sel_var="n_t_5yr", x_var="year",
#                     llh_label_y=1,hjust_val = -0.1,
#                     facet_2nd_var="n_t_5yr",# flag_aggreg_age = T,k_age = 13,
#                     flag_ets_line=T, 
#                     list_mcmc_loop=l_mcmc,
#                     list_cntr_spec_params=l_params$cntr_spec,
#                     plot_theme=l_params$joint$standard_theme)
# # SAVE
# if (F) {
#   paste0(l_mcmc$full_path, "sampling_from_post_YEAR_TSINCE.png",collapse="") %>%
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
#   ggsave(paste0(l_mcmc$folder_path,"immigr_flows.png"),
#          width=33,height=22,units="cm")
# }
# }


# # heatmap plot
# if (F) {
# fcn_create_all_variable_pairs(
#   df = l_mcmc$df_mcmc_params[-(1:l_mcmc$n_burn_in),] %>% 
#     select(contains(c(l_params$joint$fit_param_names,"LLH_sum"))),
#   index_cols="LLH_sum") %>%
#   mutate(LLH_scaled=scale(LLH_sum)) %>%
# ggplot(aes(x=var1, y=var2, color=LLH_sum)) +
#   facet_wrap(~var_pair,scales = "free") + 
#   geom_point(alpha=1/10) +  
#   theme_bw() # labs(x = "Variable 1", y = "Variable 2", fill = "LLH Sum") +
# if (F) {
#   paste0(l_mcmc$full_path,"LLH_heatmap_parampairs.png") %>%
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