### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_cntr_spec_params`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# load country-specific params into the list `l_cntr_spec_params`
# should we use an initial condition for 1975?
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
if (F) {
flag_init_cond=F; flag_init_cond_corr=F
all_adj_params <- c("p_F",             # 1
                    "sigma_F",           # 2
                    "slowprogr_baseval", # 3
                    "slow_progr_expdep", # 4
                    "k_recov",           # 5
                    "k_TB_death",        # 6
                    "foi_uk",            # 7-10
                    "foi_cob"          # 11-14
                    )
fit_param_names <- grep("p_F|sigma|slow_progr_expdep|foi",all_adj_params,value=T) # |foi
# shld params be re-created or loaded from file?
create_params_from_scratch=F
# create params
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")
}

# LOAD data inputs
# save(l_data,l_cntr_spec_params,joint_CoB_UK_params,ETS_time_since_entry_imm,
#        file="inflow_progr_immigr/inputs.Rdata")
#
# or LOAD all params from saved files
load(file="inflow_progr_immigr/inputs.Rdata")
source("inflow_progr_immigr/functions/main_fcns.R")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
# check inflow type
map_chr(l_cntr_spec_params, pluck, "assumed_imm_flow")

### ### ### ### ### ### ### ### ### ### ### ### 
# # variable infectiousness by age
# joint_CoB_UK_params$vect_infness <- with(list(
#   xval=0:(joint_CoB_UK_params$n_age-1), ymin=1/20,x_half=8,k=4),
#   ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))


# check/adjust duration of fast emigr
# joint_CoB_UK_params$fast_emigr_dur <- 7.5
lapply(names(l_cntr_spec_params), 
  function(x) with(joint_CoB_UK_params,c(fast_emigr_dur,
  d_age*(min(which(diag(l_cntr_spec_params[[x]]$K_emigr)==0))-1)/n_age) )) # %>% unlist()

if (with(joint_CoB_UK_params,fast_emigr_dur/d_age !=
    (min(which(diag(l_cntr_spec_params$India$K_emigr)==0))-1)/n_age )) {
for (k_ct in names(l_cntr_spec_params)) {
  diag(l_cntr_spec_params[[k_ct]]$K_emigr)[
    with(joint_CoB_UK_params,seq_len(n_age*fast_emigr_dur/d_age))] <- with(joint_CoB_UK_params,
            rep(diag(l_cntr_spec_params[[k_ct]]$K_emigr)[1:n_age],fast_emigr_dur/d_age) )
  diag(l_cntr_spec_params[[k_ct]]$K_emigr)[ with(joint_CoB_UK_params,
      setdiff(seq_len(n_dim),seq_len(n_age*fast_emigr_dur/d_age)) )] <- 0 }
rm(k_ct)
}


# plot(abs(diag(l_cntr_spec_params$India$K_emigr))[
#   1:with(joint_CoB_UK_params,n_age*(1+fast_emigr_dur/d_age))],
#   type="b",ylab="annual leaving rate")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
#
# SET MCMC params
# LAST accepted iter from mcmc
l_mcmc_loop <- fcn_set_l_mcmc_all_param(
    niter=1e3,
    type=c("manual","last_mcmc")[2],
    df_mcmc = if (exists("df_mcmc_params")) {df_mcmc_params} else {NA},
    prior_means=setNames( c( 0.2,0.2, 0.3,  rep(1e-4,4),  rep(1e-3,4) ),
                          unlist(lapply(joint_CoB_UK_params$fit_param_names,
                            function(x) if (grepl("foi_cob|foi_uk",x)) {rep(x,4)} else {x}) ) ),
    # setNames( tail(df_mcmc_params[,l_mcmc_loop$fit_col_names],1),
    #        unlist(lapply(joint_CoB_UK_params$fit_param_names,
    #        function(x) if (grepl("foi_cob|foi_uk",x)) {rep(x,4)} else {x}) ) ),
    #
    # c(0.25,0.24,0.43, 1e-4, c(8.5e-4,9.3e-4,5.6e-4,12e-4)),
    # as.numeric(unlist(l_singlerun_params[joint_CoB_UK_params$fit_param_names])),
    joint_params = joint_CoB_UK_params,
    folder_path = "output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/",
    cntr_names = names(l_cntr_spec_params),
    upper_lim_pars = c("p_F"=1,"slow_progr_expdep"=0.5), # 
    lower_lim_pars = NA,
    unif_distr_max=c("foi_cob"=1,"foi_uk"=1,"p_F"=1,"slow_progr_expdep"=1,"sigma_F"=1),
    l_step_size=list(sd_scale=1,rel_step_size_scalar=1/30),
    # COVAR matrix
    l_covar=list(covar_use_flag=T,
                 block_covar=F,
                 covar_start=50, 
                 covar_def_weight=0.25, # covar_range=2, 
                 min_eig_val=1e-8, use_trunc_distrib=T),
  # ADAPTIVE step size
    l_adapt=list("adapt_T_F"=T,
                 "epsilon"=1e-4,
                 "exp_acc_rate"=0.234,
                 "start"=2,
                 "max_scaling"=10)
  )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN THE LOOP
tic()
df_mcmc_params <- fcn_run_mcmc(
                   # df_prev=df_mcmc_params, # NULL, # 
                   list_mcmc_params = l_mcmc_loop, # contains run length too
                   joint_params = joint_CoB_UK_params,
                   # !!!! FULL DATASET OR TRUNCATED?
                   list_data=l_data,
                   list_cntr_spec=l_cntr_spec_params,
                   print_freq_every_nth = c(1,10), # show every nth acc / rejected parsets
                   print_flags_acc_rej=c(T,T) )
toc()

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results 

if (T) {
  fcn_mcmc_filename(
      foldername = l_mcmc_loop$folder_path,
      list_mcmc_loop=l_mcmc_loop,
      joint_pars=joint_CoB_UK_params,
      filetype="csv") %>%
    write_csv(x=df_mcmc_params )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# read in results from existing run

if (F){
  # FILENAME
  Rdata_filename <- grep(pattern = "slowprog1e-06",
       list.files(path = "output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const", 
             pattern=".Rdata",full.names=T),value=T)[3]
  # LOAD
  l_mcmc_loop$Rdata_filename <- Rdata_filename; rm(Rdata_filename)
  load(l_mcmc_loop$Rdata_filename) # l_mcmc_loop$folder_path,
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE MCMC results ---------------

# trace LLH of accepted parsets
plot(df_mcmc_params$post_LLH,type="b",ylab="logLLH",cex=1/3)

# select burn-in threshold
l_mcmc_loop$n_burn_in <- 100 # 3.3e3 # ; dev.off() # round(0.2*nrow(df_mcmc_params))
plot( (l_mcmc_loop$n_burn_in+1):nrow(df_mcmc_params),
      df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),]$post_LLH,
          xlab="n_acc_iter",type="b",ylab="logLLH",cex=1/5)
# abline(v=l_mcmc_loop$n_burn_in,col="red")
# mean of accepted params, folder names...
l_mcmc_loop <- fcn_appendto_l_mcmc_loop(
                    list_mcmc_loop = l_mcmc_loop,
                    df_mcmc_results = df_mcmc_params,
                    joint_par=joint_CoB_UK_params)
# SAVE ESS plot
if (F) {
  # effective sample size
with(list(n_step=10,
          n_r=nrow(df_mcmc_params)-l_mcmc_loop$n_burn_in), 
lapply(0:(0.9*n_r/n_step), function(x)
effectiveSize(as.mcmc(
  df_mcmc_params[-(1:((x+1)*n_step+l_mcmc_loop$n_burn_in)),l_mcmc_loop$fit_col_names])) ) %>%
  bind_rows() %>% 
  mutate(n_it=row_number()*n_step) %>%
  pivot_longer(!n_it) %>%
  mutate(value_prop=value/(nrow(df_mcmc_params)-l_mcmc_loop$n_burn_in),
        name=fcn_shorten_geogr_names(your_string = name)) %>%
ggplot(aes(x=n_it,y=value_prop)) + facet_wrap(~name,scales="free_y") +
  geom_line() + ylab("ESS (prop of chain length)") + 
  geom_hline(yintercept=0.1,linetype="dashed",color="red") +
  scale_y_continuous(limits=c(0,NA)) +
  ggtitle(paste0(nrow(df_mcmc_params)," iters")) +
  theme_bw() + joint_CoB_UK_params$standard_theme )
if (F) {
paste0(l_mcmc_loop$full_path,"ESS_plot.pdf") %>%
    ggsave(width=33,height=16,units="cm") } 
  # rm(p_ess)
}

# create folder
# if (!is.null(l_mcmc_loop$Rdata_filename)) {
# dir.create(path = l_mcmc_loop$full_path)
# # move Rdata file into folder
# file.rename(from=paste0(l_mcmc_loop$Rdata_filename), # l_mcmc_loop$folder_path,
#             to = paste0(l_mcmc_loop$full_path,
#   tail(strsplit(l_mcmc_loop$Rdata_filename,split = "/")[[1]],1)) )
# }


# autocorrelation plot
lapply(l_mcmc_loop$fit_col_names, function(x)
          as.numeric((acf(df_mcmc_params[,x],plot=F))$acf)) %>%
  bind_cols() %>% setNames(l_mcmc_loop$fit_col_names) %>%
  mutate(n_lag=row_number()) %>%
  pivot_longer(!n_lag) %>%
  mutate(categ=case_when(
                  grepl("foi_uk",name) ~ "foi_uk",
                  grepl("foi_cob",name) ~ "foi_cob",
                  .default=name),
        type=ifelse(grepl("foi",name),gsub("foi_uk.|foi_cob.","",name),"joint")) %>%
ggplot(aes(x=n_lag,y=value,color=type)) + facet_wrap(~categ) +
  geom_line() + geom_hline(yintercept=0,linewidth=1/2,linetype="dashed") +
  scale_color_manual(values = c("joint"="black",
        "India"="red", "Pakistan"="darkorange",
      "Bangladesh"="violet", "Sub_Saharan_Africa"="blue")) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path,"autocorr.pdf") %>%
    ggsave(width=33,height=16,units="cm")
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# save mcmc evolution ---------------
if (F) {
  # dir.create(path = l_mcmc_loop$full_path)
  pdf(paste0(l_mcmc_loop$full_path,"mcmc_thread_llh.pdf"),
      width=33,height=23) # ,res = 100,units="cm"
  plot( c(NA,(l_mcmc_loop$n_burn_in+1):nrow(df_mcmc_params)),
    c(NA,df_mcmc_params$post_LLH[-(1:l_mcmc_loop$n_burn_in)]),
    type="b",ylab="logLLH", #cex=1,cex.axis=3, cex.lab=4, cex.main=5,
    xlab="n iter")
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ###
# caterpillar plot ---------------

fcn_caterpillar_plot(datafr_mcmc = df_mcmc_params,
                     list_mcmc = l_mcmc_loop,
                     joint_params = joint_CoB_UK_params,
                     cntr_names = names(l_cntr_spec_params),
                     plot_opts=list(show_LLH=F,
                                    geom_point=F,
                                    mean_norm=F,
                                    log=F))
if (F) {
  paste0(l_mcmc_loop$full_path,"param_traces_caterpillar.pdf") %>%
    ggsave(width=33,height=16,units="cm")
}

# FoIs: UK/CoB ratio
lapply(list(1:4,5:8), function(x) with(l_mcmc_loop, 
  colMeans(df_mcmc_params[-(1:n_burn_in),] %>%
      select(contains("foi")) )[x])) |> (\(x) x[[2]] / x[[1]])()

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# histograms of parameters  ---------------
fcn_plot_mcmc_posterior_histogr(
        datafr_mcmc=df_mcmc_params, #  %>% select(!foi_uk.Sub_Saharan_Africa)
        list_mcmc=l_mcmc_loop,
        joint_params=joint_CoB_UK_params,
        x_log=F)

if (F) {
  paste0(l_mcmc_loop$full_path,"param_histograms.pdf") %>%
    ggsave(width=33,height=16,units="cm" , device = cairo_pdf)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# FoIs/LLHs separately

local({
  sel_var=c("LLH","foi")[2]
  save_flag=F
p <- df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),] %>%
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
  scale_y_log10() +
  theme_bw() + joint_CoB_UK_params$standard_theme
print(p)
if (save_flag) {
  paste0(l_mcmc_loop$full_path,sel_var,"_trace.pdf") %>%
    ggsave(width=33,height=16,units="cm") }
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# cumul accept rate
if (F) {
# png(paste0(l_mcmc_loop$full_path,"/accept_rate.pdf"),
#     width=33,height=23,units="cm",res = 100)
plot(100*(1:nrow(df_mcmc_params))/df_mcmc_params$n_it,
    ylab="cumul accept %",cex=1/4,type="l",ylim=c(0,50))
abline(h=c(0,23),col="red") #,ylim=c(0,1)  ,log="y"
# dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# correlations? scatter plots

local({
  log_flag=T
  save_flag=F
  df_input <- with(l_mcmc_loop,
      df_mcmc_params[-(1:n_burn_in),fit_col_names] %>%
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
  df_mcmc = df_mcmc_params,
  sample_size = 10, 
  joint_pars=joint_CoB_UK_params,
  list_mcmc_loop = l_mcmc_loop,
  list_cntr_spec_params = l_cntr_spec_params,
  list_data = l_data )

# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr",
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             joint_params=joint_CoB_UK_params,
                             list_ets_data=l_data$l_ets_plot_multi_cntr, 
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
                             list_cntr_spec_params=l_cntr_spec_params,
                             joint_params=joint_CoB_UK_params,
                             list_ets_data=l_data$l_ets_plot_multi_cntr, 
                             llh_label_y=1)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path, "sampling_from_post_AGE.pdf") %>% 
    ggsave(width=36,height=26,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
# fcn_plot_multiple_joint_fits(list_post_sample_results = l_mcmc_loop$l_post_sample_results,
#                              list_ets_data=l_data$l_ets_plot_multi_cntr,
#                              joint_params=joint_CoB_UK_params,
#                              llh_label_y=0.9,hjust_val=0.05,
#                              sel_var="age", x_var="year",
#                              facet_2nd_var="age",k_age=13,
#                              flag_ets_line=T,flag_aggreg_age=T,
#                              list_mcmc_loop=l_mcmc_loop,
#                              list_cntr_spec_params=l_cntr_spec_params)
# # SAVE
# if (F) {
#   paste0(l_mcmc_loop$full_path,"sampling_from_post_YEAR_AGE.png",collapse="") %>%
#   ggsave(width=33,height=16,units="cm")
# }


# TRUNCATE DATA?
# remove cases with t_since_entr > n_t_since*5 yrs
if (F){
  l_ets_truncated <- fcn_trunc_ets_by_tsince_age(type="age", 
                                          n_age = 10, # n_t_since=3,
                                          list_ets=l_data$l_ets_plot_multi_cntr)
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
# fcn_plot_multiple_joint_fits(
#                     list_post_sample_results = l_mcmc_loop$l_post_sample_results,
#                     list_ets_data=l_data$l_ets_plot_multi_cntr,
#                     sel_var="n_t_5yr", x_var="year",
#                     llh_label_y=1,hjust_val = -0.1,
#                     facet_2nd_var="n_t_5yr",# flag_aggreg_age = T,k_age = 13,
#                     flag_ets_line=T, 
#                     list_mcmc_loop=l_mcmc_loop,
#                     list_cntr_spec_params=l_cntr_spec_params,
#                     plot_theme=joint_CoB_UK_params$standard_theme)
# # SAVE
# if (F) {
#   paste0(l_mcmc_loop$full_path, "sampling_from_post_YEAR_TSINCE.png",collapse="") %>%
#   ggsave(width=33,height=22,units="cm")
# }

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


# # heatmap plot
# if (F) {
# fcn_create_all_variable_pairs(
#   df = df_mcmc_params[-(1:l_mcmc_loop$n_burn_in),] %>% 
#     select(contains(c(joint_CoB_UK_params$fit_param_names,"LLH_sum"))),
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