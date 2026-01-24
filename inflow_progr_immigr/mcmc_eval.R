### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_params$cntr_spec`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# LOAD data inputs
# or LOAD all params from saved files
# source("inflow_progr_immigr/functions/create_param_lists.R")
# load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# check inflow type
# l_params$joint$assumed_imm_flow
# c("grad","zero","same")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# check if parameters consistent wth imm start year setting
# l_params$joint$imm_flow_sim_start_yr
# l_params <- fcn_check_params_dep_imm_start_yr(list_param = l_params)

output_folder <- "output/inflow_progr_immigr/mcmc/fit_all/"

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# library(tidyverse)

all_draws <- with(list(files=list.files(
    output_folder,
  pattern="\\.Rdata$", full.names=T) ), {

# map2_dfr(files, seq_along(files), extract_mcmc_params)
all_draws <- map2_dfr(files, seq_along(files), 
    ~extract_mcmc_params(.x,.y,
      # burn_in=1e4,adapt_burn_in=T,n_keep=5e3)
      burn_in=0,adapt_burn_in=F)  )
all_draws <- all_draws %>%
      mutate(file=factor(file,levels=unique(all_draws$file))) 
return(all_draws)
  }
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# box plots

with(list(), {

  df_start <- all_draws %>% 
    group_by(file) %>% filter(n_it==min(n_it)) %>%
    mutate(parameter=fcn_shorten_geogr_names(gsub("\\.","_",parameter)))
  # View(df_start %>% pivot_wider(names_from=parameter,values_from=value))
  
df_plot <- all_draws %>%
  mutate(parameter=fcn_shorten_geogr_names(parameter),
         parameter=gsub("\\.","_",parameter)  ) %>%
  group_by(file) %>%
  mutate(n_it_rel=1+n_it-min(n_it)) %>%
  filter(n_it_rel>max(n_it_rel)-500 )
  # filter(!file %in% c("file1","file2","file4","file5","file7")) 
  
  df_mean <- df_plot %>% 
  group_by(parameter) %>%
  summarise(mean_val=mean(value),
    median_val=median(value))
    
p <- df_plot %>%
ggplot(aes(x=file,y=value)) + # , fill = file
  geom_boxplot(outlier.alpha=0.2,outlier.size=0.1) +
  facet_wrap(~parameter,scales="free_y") +
  geom_vline(
    data=data.frame(
      xintercept=seq(1.5,length(levels(all_draws$file))-0.5,by=1)),
    aes(xintercept=xintercept),colour="grey80",linewidth=0.3) +
  geom_point(data=df_start,
      # read_tsv("auxiliary_files/param_list.tsv") %>%
      # mutate(file=paste0("file",row_number())) %>%
      # select(!matches("FIT_ON")) %>%
      # pivot_longer(!c(niter,file),names_to = "parameter"),
      color="red",shape=21) +
  geom_hline(data = df_mean,aes(yintercept=median_val),linewidth=1/2,color="blue") +
  # geom_hline(yintercept=0,linewidth=1/2,color="grey") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1),
    strip.text=element_text(size=10),
    panel.grid=element_blank()) +
  labs(x="",y="param values",
       title="Posterior distributions per parameter and file") +
  guides(fill="none")  # remove legend if you want
print(p)

# SAVE
if (T) {
ggsave(paste0(output_folder,"summ_stats.pdf"),
       width=33,height=16,units="cm")
}
  
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# create new param table

with(list(), {
df_param <- all_draws %>%
  mutate(parameter=fcn_shorten_geogr_names(parameter),
         parameter=gsub("\\.","_",parameter)  ) %>%
  group_by(file) %>%
  mutate(n_it_rel=1+n_it-min(n_it)) %>%
  filter(n_it_rel>max(n_it_rel)-500 ) %>%
  group_by(file,parameter) %>%
  summarise(value=signif(mean(value),3) ) %>%
  pivot_wider(names_from=parameter,values_from=value) %>%
  ungroup() %>%
  select(!file) %>%
  mutate(niter=1e5) %>% relocate(niter,.before=cob_trend_coeff_BGD) 
  
  df_fit <- df_param %>% rename_with(
    ~ paste0(., "_FIT_ON"),
    .cols=!contains("niter")) %>%
    mutate(across(!contains("niter"), ~ 1)) %>%
    select(!niter)
  fixed_foi_flag <- !any(grepl("foi_cob|foi_uk",colnames(df_param)))
  if (fixed_foi_flag) {
  df_param <- bind_cols(df_param,
    read_csv("auxiliary_files/fixed_foi_pars.csv"))
  }
  
  # View(bind_cols(df_param,df_fit))
if (F) {
write_csv(x = bind_cols(df_param,df_fit),
  file=paste0("auxiliary_files/param_list",
    ifelse(fixed_foi_flag,"_fixed",""),".csv"))
}
  
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# traces

# ranges
# t(lapply(paste0("file",1:20), \(x) 
#   range((all_draws %>% filter(file %in% x))$n_it) ) %>% bind_cols())

for (k_par in 1:2) {
  str_vars <- c("file","parameter")
p <- all_draws %>%
  group_by(file) %>%
  mutate(n_it_rel=1+n_it-min(n_it)) %>%
  filter(n_it_rel>max(n_it_rel)-1e3) %>%
  mutate(n_it_rel=n_it_rel-min(n_it_rel)) %>%
ggplot() + 
  facet_wrap(~get(str_vars[k_par]),scales=c("fixed","free_y")[k_par]) + # 
  geom_line(aes(x=n_it_rel,y=value,
      group=get(str_vars[setdiff(1:2,k_par)]),
    color=get(str_vars[setdiff(1:2,k_par)])),alpha=1/2) + 
  # geom_hline(yintercept=c(0,NA)[k_par],alpha=1/2) +
  labs(color=str_vars[setdiff(1:2,k_par)]) +
  theme_bw() 
p
# SAVE
if (T) {
ggsave(paste0(output_folder,"traces_by_",str_vars[k_par],".pdf"),
       width=33,height=16,units="cm")
}
print(p)
rm(p,k_par,str_vars)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# check on the fly (from log files)
  
# if (F) {
# 
# df_conv <- read_csv(
#   paste0(output_folder,"last_plus_rows.csv")) %>%
#   pivot_longer(!id) %>%
#   rowwise() %>%
#   mutate(
#     parname=ifelse(grepl("p",name),
#     l_mcmc$fit_col_names[as.numeric(gsub("p","",name))],name),
#     parname=gsub("\\.","_",parname),
#     parname=fcn_shorten_geogr_names(parname) ) %>%
#     filter(!name %in% "LLH") %>%
# left_join(read_tsv("auxiliary_files/param_list.tsv") %>%
#   mutate(id=row_number()) %>%
#   pivot_longer(!c(niter,id),names_to="parname",values_to = "value_init") %>%
#   select(!niter) )
# # PLOT
# df_conv %>%
# ggplot(aes(x=id,y=value)) + facet_wrap(~parname,scale="free_y") +
#   geom_point() + 
#   geom_point(aes(y=value_init),color="red",alpha=1/3) +
#   geom_segment(aes(x = id, xend = id, 
#                    y = value_init, yend = value),
#                arrow = arrow(length = unit(0.2, "cm"))) + # 
#   geom_hline(yintercept=0) +
#   theme_bw()
# 
# # did the dispersion shrink?
# df_conv %>%
#   select(!name) %>%
#   pivot_longer(c(value,value_init),names_to = "type") %>%
#   mutate(type=ifelse(grepl("init",type),"init","final")) %>%
#   group_by(parname,type) %>%
#   summarise(sd=sd(value),mean=mean(value),med=median(value))
# 
# # 
# df_conv %>%
#   select(!name) %>%
#   # group_by(parname) %>%
#   # mutate(max_val=max(c(value_init))) %>% # value,
#   # mutate(value=value/max_val,value_init=value_init/max_val) %>% # 
#   # pivot_longer(c(value,value_init),names_to = "type") %>%
#   # mutate(type=ifelse(grepl("init",type),"init","final")) %>%
# ggplot(aes(x=value_init, y=value)) + # color=factor(id),shape=type
#   facet_wrap(~parname,scales="free") + # 
#   geom_point(size=2,alpha=1/3) + # position=position_dodge(width=1), size=3
#   geom_abline(intercept=0,slope=1,linetype="dashed",color="red") +
#   # coord_fixed(ratio = 1) +  # fixes x and y units to be equal
#   # geom_text(aes(label=id),color="blue") +
#   geom_hline(yintercept = 0) +
#   theme_bw()
# if (F) {
#   ggsave(paste0(output_folder,"init_final_diag.pdf"), # _norm
#        width=33,height=16,units="cm")
# }
# 
# }


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE MCMC results ---------------
# SEPARATE PLOTS per chain

# trace LLH of accepted parsets
# plot(l_mcmc$df_mcmc_params$post_LLH[-(1:6e3)],type="l",ylab="logLLH",cex=1/3)

with(list(files=list.files(
        output_folder,
        pattern="\\.Rdata$", full.names=T) ), {

for (k_file in 1:length(files)) { # 
env <- new.env()
load(files[k_file], envir = env)
l_mcmc <- env$l_mcmc

# trace plots of all of them
nrow_val <- nrow(l_mcmc$df_mcmc_params)
l_mcmc$df_mcmc_params %>% 
  slice(-(1:round(0.9*nrow_val))) %>%
  select(matches(c(l_mcmc$fit_col_names,"post_LLH","prior","LLH\\."))) %>%
  rownames_to_column(var="n_it") %>%
  pivot_longer(!n_it) %>%
  mutate(n_it=as.numeric(n_it)) %>%
  mutate(
    var_groups=ifelse(grepl("India|Pakistan|Bangl|Afric",name),
  gsub(
  "\\.India|\\.Pakistan|\\.Bangladesh|\\.Sub_Saharan_Africa","",name),
       name),
    color_group = case_when(
          grepl("LLH",name) ~ "LLH", # colored by name
          grepl("India|Pakistan|Bangl|Afric",name) ~ sub(".*\\.", "", name), # colored by name
          TRUE ~ "joint"),
    name=fcn_shorten_geogr_names(name),
        name = factor(name,
      levels = c(sort(unique(name[!str_detect(name, "LLH")])),
                sort(unique(name[str_detect(name, "LLH")])) ) ) ) %>%
ggplot(aes(x=n_it,y=value,group=name,color=color_group)) + 
  facet_wrap(~name,scale="free_y") + 
  geom_line() +
  scale_color_manual(values = c(
      "joint"="black",
      "LLH"="grey",
      "India" = "#1b9e77", "Pakistan" = "#d95f02",
      "Bangladesh" = "#7570b3","Sub_Saharan_Africa" = "#e7298a")) +
  theme_bw() + theme(legend.position = "top") + 
  ggtitle(label = paste0("file",k_file))
# + l_params$joint$standard_theme

if (T) {
ggsave(paste0(output_folder,"conv_plots/run_conv",k_file,".pdf"),
       width=33,height=16,units="cm")
  }
}
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
plot(l_mcmc$df_mcmc_params$post_LLH[-(1:8e3)],type="l",ylab="logLLH",cex=1/3)

# THINNING
if (F) {
l_mcmc$df_mcmc_params <- l_mcmc$df_mcmc_params %>% slice(seq(1,n(),by=3))
plot(l_mcmc$df_mcmc_params$post_LLH,type="l",ylab="logLLH",cex=1/3)
l_mcmc$n_burn_in <- 2e3
}
l_mcmc <- fcn_appendto_l_mcmc_loop(
                    list_mcmc_loop=l_mcmc, # df_mcmc_results=,
                    list_pars=l_params)
# plot LLH
with(l_mcmc, plot( (n_burn_in+1):nrow(l_mcmc$df_mcmc_params),
      l_mcmc$df_mcmc_params[-(1:n_burn_in),]$post_LLH,
          xlab="n_acc_iter",type="l",ylab="logLLH",cex=1/5))

# abline(v=l_mcmc$n_burn_in,col="red")
# CREATE PATH and CAPTION
# l_mcmc <- fcn_appendto_l_mcmc_loop(
#                     list_mcmc_loop=l_mcmc, # df_mcmc_results=,
#                     list_pars=l_params)
# convert to new terminal prompt
# fcn_path_to_term_input(l_mcmc$full_path)

### ### ### 
# ESS plot
if (F) {
fcn_plot_ess(df_mcmc = l_mcmc$df_mcmc_params,
              list_mcmc = l_mcmc,
              joint_params = l_params$joint)

paste0(l_mcmc$full_path,"ESS_plot.pdf") %>%
    ggsave(width=33,height=16,units="cm")
} 

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# autocorrelation plot
fcn_plot_autocorr_mcmc(l_mcmc=l_mcmc,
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
lapply(list(1:4,5:8), function(x) with(l_mcmc, 
  colMeans(l_mcmc$df_mcmc_params[-(1:n_burn_in),] %>%
      select(contains("foi")) )[x])) |> (\(x) x[[1]] / x[[2]])()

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
  log_flag=F; save_flag=T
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
  sel_var=c("LLH","foi")[2]
  save_flag=T
p <- l_mcmc$df_mcmc_params[-(1:l_mcmc$n_burn_in),] %>%
  select(contains(sel_var)) %>% 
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

