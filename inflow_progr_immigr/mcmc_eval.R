### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_params$cntr_spec`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# check inflow type
# l_params$joint$assumed_imm_flow
# c("grad","zero","same")

# LOAD data inputs
# or LOAD all params from saved files
# source("inflow_progr_immigr/functions/create_param_lists.R")
# load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
# source("inflow_progr_immigr/functions/load_plot_theme.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# check if parameters consistent with imm start year setting
# l_params$joint$imm_flow_sim_start_yr
# l_params <- fcn_check_params_dep_imm_start_yr(list_param = l_params)

output_folder <- paste0(
  "output/inflow_progr_immigr/mcmc/red_foi_exp_decay/",
  c("trend_startyr_var_5yrlag/","trend_startyr_2000/")[2],
  c(
    # 2000:
    # "cobtrendfit_2000_uktrendfit_2000_foicobfit_foiukfit_NONLIN"
    "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant_NONLIN"
    # "cobtrendzero_2000_uktrendfit_2000_foicobfit_foiukconstant_NONLIN"
    # "cobtrendfit_2000_uktrendzero_2000_foicobconstant_foiukfit_NONLIN"
    #
    #
    # "cobtrendzero_uktrendzero_foicobfit_foiukfit_NONLIN"
    # 2005:
    # "cobtrendconstant_uktrendfit_2005_foicobfit_foiukconst_NONLIN",
    # "cobtrendfit_uktrendconstant_2005_foicobconst_foiukfit_NONLIN",
    # "cobtrendfit_uktrendfit_2005_foicobconst_foiukconst_NONLIN"
    # "cobtrendfit_var_uktrendfit_2005_foicobfit_foiukfit_NONLIN",
    #
    # 2010
    # "cobtrendfit_2010_uktrendfit_2010_foicobfit_foiukfit_NONLIN"
    # "cobtrendfit_2010_uktrendfit_2010_foicobconstant_foiukconstant_NONLIN"
    # "cobtrendzero_2010_uktrendfit_2010_foicobfit_foiukconstant_NONLIN"
    # "cobtrendfit_2010_uktrendzero_2010_foicobconstant_foiukfit_NONLIN"
    #
    # variable start years for CoB-Trend
    # "cobtrendfit_var5yrlag_uktrendzero_foicobconstant_foiukfit_NONLIN",
    # "cobtrendfit_var5yrlag_uktrendfit_2000_foicobconstant_foiukconstant_NONLIN",
    # "cobtrendfit_var5yrlag_uktrendfit_2005_foicobconstant_foiukconstant_NONLIN"
    # "cobtrendfit_var5yrlag_uktrendfit_2010_foicobconstant_foiukconstant_NONLIN"
    )[1],
  "/")

# READ IN CHAINS

all_draws <- with(list(files=list.files(
    output_folder,
  pattern="\\.Rdata$", full.names=T) ), {

# map2_dfr(files, seq_along(files), extract_mcmc_params)
all_draws <- map2_dfr(files, seq_along(files), 
    ~extract_mcmc_params(.x,.y,
      # burn_in=1e4,adapt_burn_in=T,n_keep=5e3)
      burn_in=0,adapt_burn_in=F)  )
all_draws <- all_draws %>%
      mutate(
        file=factor(file,levels=unique(all_draws$file)),
        parameter = factor(parameter,
          levels=c(
              unique(parameter[!str_detect(parameter, "LLH")]),
              unique(parameter[str_detect(parameter, "LLH")]))
          )   )

return(all_draws)
  }
)

### ### ### ### ### ### ### ### ### ### ### ### ### 
# save means and SD of last n iters

all_draws %>%
  group_by(file) %>%
  filter(n_it>=max(n_it)-2e3) %>%
  group_by(parameter) %>%
  summarise(
    mean=mean(value),
    median=median(value),
    sd=sd(value),
    CV=sd/mean,
    Q1 = quantile(value, 0.25),
    Q3 = quantile(value, 0.75)) %>%
  mutate(across(where(is.numeric),
    ~if_else(grepl("LLH",parameter),round(.x),signif(.x,3)))) %>%
write_csv(file = paste0(output_folder,"param_summ.csv"))

# means per chain
all_draws |> group_by(file) |> filter(n_it>max(n_it)-1e3) |> 
  group_by(file,parameter) |> summarise(value=mean(value)) |> 
  mutate(across(where(is.numeric),
    ~if_else(grepl("LLH",parameter),round(.x),signif(.x,3)))) |> 
  pivot_wider(names_from = parameter,values_from = value)  %>%
  write_csv(file = paste0(output_folder,"means_per_chain.csv"))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# box plots

with(list(), {
  save_flag <- T
  n_last=2e3
  
  df_start <- all_draws %>% 
    group_by(file) %>% 
    filter(n_it==min(n_it) & !grepl("sum|post|LLH",parameter)) 
    # filter(!file %in% paste0("file",c(1,3,5)))
    # mutate(parameter=fcn_shorten_geogr_names(gsub("\\.","_",parameter)))
  # View(df_start %>% pivot_wider(names_from=parameter,values_from=value))
  
df_plot <- all_draws %>%
  ungroup() %>%
  filter(!grepl("sum|post|LLH",parameter)) %>%
  filter(file %in% unique(df_start$file) ) %>%
  group_by(file) %>%
  mutate(n_it_rel=1+n_it-min(n_it)) %>%
  filter(n_it_rel>max(n_it_rel)-n_last)
  
  df_mean <- df_plot %>% 
  group_by(parameter) %>%
  summarise(mean_val=mean(value),
    median_val=median(value))
    
  title_str <- paste0("Posterior distributions per parameter and file, last ",
                  n_last," iters")
p <- df_plot %>%
  mutate(file=gsub("file","chain",file)) %>%
ggplot(aes(x=file,y=value)) + # , fill = file
  geom_boxplot(outlier.alpha=0.2,outlier.size=0.1) +
  facet_wrap(~parameter,scales="free_y") +
  geom_vline(
    data=data.frame(
      xintercept=seq(1.5,length(levels(all_draws$file))-0.5,by=1)),
    aes(xintercept=xintercept),colour="grey80",linewidth=0.3) +
  geom_point(data=df_start %>%
    mutate(file=gsub("file","chain",file)), aes(color="initial guesses"),size=2,shape=21) +
  scale_color_manual(name = "",values = c("initial guesses" = "red")) +
  geom_hline(data = df_mean,aes(yintercept=median_val),linewidth=1/2,color="blue") +
  geom_text(data = df_mean,
    aes(x=4.5,y=median_val,label = signif(median_val,2)),
    vjust=-0.5,color="blue",size=5) +
  # geom_hline(yintercept=0,linewidth=1/2,color="grey") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=90,vjust=0.5,hjust=1),
    strip.text=element_text(size=10),
    panel.grid=element_blank()) +
  labs(x="",y="param values",title=title_str) +
  guides(fill="none") + theme(legend.position="top")
print(p)
chain_tag <- ifelse(identical(unique(df_plot$file),
  unique(all_draws$file)),"","_sel_chains")
# SAVE
if (save_flag) {
ggsave(paste0(output_folder,"plots/summ_stats",chain_tag,".pdf"),
       width=33,height=16,units="cm",create.dir = T)
}

})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# traces (Caterpillar plots)

# ranges (number of iterations)
if (F) {
 t(lapply(paste0("file",1:length(unique(all_draws$file))  ), \(x) 
    range((all_draws %>% filter(file %in% x))$n_it) ) %>% bind_cols())
}

bad_chains <- list(NA, setdiff(1:8,c(1:2,5)) )[[1]] # 

local({

  save_flag=T
  
for (k_par in 2) {
  str_vars <- c("file","parameter")
  n_it_last=4e3
df_plot <- all_draws %>%
  group_by(file) %>%
  mutate(n_it_rel=1+n_it-min(n_it)) %>%
  filter(n_it_rel>max(n_it_rel)-n_it_last & 
      !grepl("post|LLH",parameter)) %>%
  # REMOVE SOME CHAINS
  filter(!file %in% paste0("file",bad_chains)) %>%
  mutate(n_it_rel=n_it_rel-min(n_it_rel))
chain_tag <- ifelse(identical(unique(df_plot$file),
  unique(all_draws$file)),"","_sel_chains")
p <- df_plot %>%
ggplot() +
  facet_wrap(~get(str_vars[k_par]),scales=c("fixed","free_y")[k_par]) + # 
  geom_line(aes(x=n_it_rel,y=value,
      group=get(str_vars[setdiff(1:2,k_par)]),
      color=get(str_vars[setdiff(1:2,k_par)])),alpha=1/2) + 
  # geom_hline(yintercept=c(0,NA)[k_par],alpha=1/2) +
  scale_x_continuous(expand = expansion(0.01)) +
  labs(color=str_vars[setdiff(1:2,k_par)]) +
  theme_bw() 
p
# SAVE
if (save_flag) {
ggsave(paste0(output_folder,"plots/traces_by_",
        str_vars[k_par],chain_tag,".pdf"),
        width=33,height=16,units="cm")
}
print(p)
# rm(p,k_par,str_vars,n_it_last,chain_tag)
} # for loop end
}) # local end

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# show all chains from beginning

with(list(sel_chains=paste0("file",
  setdiff(as.numeric(gsub("file","",unique(all_draws$file))),
          bad_chains) # c(1:2)
  )), {
    
    save_flag <- T
    thin_par <- 4
df_plot <- all_draws %>%
  group_by(file) %>%
  filter(n_it %% thin_par == 0 & file %in% sel_chains) %>%
  mutate(parameter=fcn_shorten_geogr_names(parameter)) %>%
  group_by(file,parameter) %>%
  mutate(n_it_thin=row_number()) %>%
  # mutate(n_it_rel=1+n_it-min(n_it)) %>%
  filter(!grepl("post|sum|LLH",parameter)) # prior|LLH|

chain_tag <- ifelse(identical(unique(df_plot$file),
  unique(all_draws$file)),"","_sel_chains")

p <- df_plot %>%
ggplot(aes(x=n_it_thin*thin_par,y=value,group=file,color=file)) + 
  facet_wrap(~parameter,scale="free_y") + 
  geom_line(alpha=1/2) + 
  scale_x_continuous(expand=expansion(0.01)) +
  xlab("n_it") + theme_bw()

if (save_flag) {
ggsave(paste0(output_folder,"plots/all_chains_burnin",chain_tag,".pdf"),
       width=33,height=16,units="cm")
}
p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot distributions (density)

if (!exists("l_params")) {
  load( list.files(output_folder,pattern=".Rdata",full.names=T)[1] )
  source("inflow_progr_immigr/functions/load_plot_theme.R")
}

with(list(), {
  
  save_flag <- T
  
  df_plot <- all_draws %>%
    filter(!grepl("sum|post|prior",parameter)) %>% # post|
    mutate(parameter=fcn_shorten_geogr_names(parameter),
           parameter=ifelse(grepl("post",parameter),"LLH_post",parameter),  
           parameter = factor(parameter, 
                              levels = c(
                                sort(setdiff(unique(parameter),
                                  parameter[grepl("LLH", parameter)])),
                                sort(unique(parameter[grepl("LLH", parameter)]))))
    ) %>%
    group_by(file) %>%
    filter(n_it>max(n_it)-2e3) %>%
    ungroup() %>%
    filter(file %in% paste0( "file",
      setdiff(as.numeric(sub("file", "", unique(all_draws$file))), bad_chains)
      ))

  chain_tag <- ifelse(
    identical(unique(df_plot$file),
              unique(all_draws$file)),"","_sel_chains")
  chain_tag <- paste0(chain_tag,
                      ifelse(any(grepl("LLH",unique(df_plot$parameter))),"_with_LLH","")
  )
  
  df_means <- df_plot %>%
    group_by(parameter, file) %>%
    summarise(mean_value = mean(value),.groups = "drop")
  
  p <- df_plot %>%
    ggplot(aes(x=value,color=factor(file),group=file)) +
    facet_wrap(~parameter,scales="free") +
    geom_density() +
    geom_vline(data=df_means,
               aes(xintercept = mean_value, color = factor(file), group = file),
               linewidth = 1/2) + # linetype = "dashed",
    xlab("") + labs(color="Chain") + 
    theme_bw() + l_params$joint$standard_theme +
    theme(axis.text.x=element_text(angle=0,size=12),
          strip.text=element_text(size = 14)) # legend.position="none",
  print(p)
  
  if (save_flag) {
    ggsave(paste0(output_folder,"plots/density_plots",chain_tag,".pdf"),
           width=44,height=22,units="cm")
  }
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ESS

local({
  save_flag <- T
  
df_ess <- with(list(), {
  counter <- 0; ll<-list()
for (n_file in 
    # filter some chains?
    setdiff(as.numeric(gsub("file","",unique(all_draws$file))),
            NA # 1
            ) # c(1,2)
  ) {
  for (n_last_it in c(1e3,2e3,5e3)) { # ,4e4,5e4
    counter <- counter+1
    print(n_file)
ll[[counter]] <- effectiveSize(as.mcmc(
  all_draws %>% 
    filter(file %in% paste0("file",n_file) & !grepl("LLH",parameter))  %>%
    filter(n_it>max(n_it)-n_last_it) %>%
    # filter(n_it %% 5 == 0) %>%
    select(!c(file)) %>%
    pivot_wider(names_from=parameter,values_from=value) %>%
    select(!n_it) ) ) %>%
      enframe(name = "param", value = "value") %>%
    mutate(
      file=paste0("file",n_file),
      n_sample=n_last_it,
      rel_size=value/n_sample)
  }
}
df_ess <- bind_rows(ll)
df_ess <- df_ess %>%
  mutate(file=factor(file,levels= unique(df_ess$file)))
return(df_ess)
}
)

# PLOT
p <- df_ess %>%
ggplot(aes(x=factor(n_sample),y=rel_size,fill=file)) + # param
  facet_wrap(~param) + # file # ,scale="free_y"
  # geom_line() + geom_point(shape=21) +
  geom_col(position=position_dodge(width=0.8),width=0.7,alpha=2/3) +
  labs(y="ESS (1=full sample)") +
  scale_x_discrete(expand=expansion(mult=c(0.22))) +
  geom_hline(yintercept=0.1,linetype="dashed") + 
  geom_vline(xintercept = (2:length(unique(df_ess$n_sample)))-0.5 ) +
  scale_y_continuous(expand=expansion(mult=c(0.01,0.05))) +
  theme_bw() + theme(legend.position="top")
# SAVE
if (save_flag) {
ggsave(plot = p, paste0(output_folder,"plots/ESS_grouped_byparam.pdf"),
       width=33,height=16,units="cm")
}
print(p)
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# autocorrelation

local({
  
  save_flag=T
df_plot <- lapply(
  # remove some chain?
  setdiff(unique(all_draws$file),
          NA # paste0("file",c(3,7,8)) # 
    ), # 
  # unique(all_draws$file),
  \(n_file)
  acf(as.mcmc(
  all_draws %>% 
    filter(file %in% n_file & !grepl("LLH",parameter))  %>%
    filter(n_it>max(n_it)-2e3) %>%
    select(!c(file)) %>%
    pivot_wider(names_from=parameter,values_from=value) %>%
    select(!c(n_it)) ),
  plot=F,lag.max = 70)$acf[,,1] %>%
  as.data.frame() %>%
  { colnames(.) <- grep("LLH",unique(all_draws$parameter),
    value=T,invert=T); . } %>%
  rownames_to_column(var="lag") %>% 
  mutate(lag=as.numeric(lag)) %>%
  mutate(chain=gsub("file","",n_file)) %>%
  mutate(chain=factor(chain,levels=unique(chain))) %>%
  pivot_longer(!c(lag,chain),names_to = "param")  
  ) %>%
  bind_rows() 

p <- df_plot %>%
ggplot(aes(x=lag,y=value,color=chain)) + 
  facet_wrap(~param,scale="free_y") +
  geom_line() + 
  labs(y="autocorrelation") +
  expand_limits(y=0.25) +
  # scale_y_continuous(limits=c(NA,1/4)) +
  geom_hline(yintercept = 0,linewidth=1/2) +
  theme_bw()
chain_tag <- ifelse(
    identical(paste0("file",unique(df_plot$chain)),
          as.character(unique(all_draws$file)) ),"","_sel_chains")
print(p)
if (save_flag) {
ggsave(paste0(output_folder,"plots/autocorrelation",chain_tag,".pdf"),
       width=33,height=16,units="cm")
}
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# Gelman diagnostics

local({
save_flag=T
  gelman_diagn <- with(list(
  
  sel_chains=setdiff(as.numeric(gsub("file","",unique(all_draws$file))),
    c() # c(2) 
    )  ),
  gelman.diag(x = mcmc.list(
  lapply(unique(all_draws$file)[sel_chains], \(n_file)
  as.mcmc(all_draws %>% 
    filter(file %in% n_file & !grepl("LLH",parameter)) %>% # 
    filter(n_it>max(n_it)-1e4) %>%
    select(!c(file)) %>%
    pivot_wider(names_from=parameter,values_from=value) %>%
    select(!c(n_it)))
  )
  ),
  autoburnin=T) )

gelman_diagn$psrf %>%
  as.data.frame() %>%
  rownames_to_column(var="param") %>%
write_csv(file = paste0(output_folder,"plots/gelman_diagn.csv"))

# PLOT
p <- gelman_diagn$psrf %>%
  as.data.frame() %>%
  rownames_to_column(var="param") %>%
ggplot(aes(x=reorder(param, `Point est.`), y = `Point est.`)) +
  geom_point(size=4,color="steelblue") +
  geom_errorbar(aes(ymin=`Point est.`,ymax=`Upper C.I.`),width=0.2,color="gray50") +
  geom_hline(yintercept=1.01,color="red",linetype="dashed") +  # convergence threshold
  geom_hline(yintercept=1) +  # 
  coord_flip() +
  scale_y_continuous(limits = c(0.999, NA)) + # 1.01  # zoom in on relevant R̂ range
  labs(x="Parameter",y=expression(Gelman-Rubin~hat(R)),
    title = "Gelman-Rubin Diagnostics") +
  theme_bw(base_size=14)
if (save_flag) {
ggsave(paste0(output_folder,"plots/gelman_diagn_plots.pdf"),
       width=33,height=16,units="cm")
}
print(p)
})

# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# create plots from MCMC chains

# load one chain to have settings for plots
if (!exists("l_params")) {
  load( list.files(output_folder,pattern=".Rdata",full.names=T)[1] )
}

# sample from multiple chains
l_res <- list()
l_res$pars <- with(
  list(
    n_length=30,
    # filter out some chains?
    sel_chains=setdiff(
        unique(all_draws$file),
        NA #  paste0("file",c(3,7,8)) # # 
        ) 
    ), {
    # sample size
    n_sample=n_length
    # load — pool chains BEFORE sampling so we get n_sample draws total
      df_mcmc <- all_draws %>%
      filter(file %in% sel_chains) %>%
       pivot_wider(names_from=parameter,values_from=value) %>%
       group_by(file) %>%
       filter(n_it>=max(n_it)-2e3) %>%      # last 2000 iters per chain
       ungroup() %>%                         # pool across chains
       slice_sample(n=n_sample) %>%          # n_sample total draws
       mutate(n_it=row_number()) %>%         # clean 1..N row id
       relocate(n_it)
       
common_pars <- intersect(colnames(df_mcmc),
                            colnames(l_mcmc$df_mcmc_params))
df_mcmc <- df_mcmc %>%
           select(all_of(common_pars))
         
lapply(1:n_sample, \(x)
  fcn_assign_single_paramvect_from_mcmc(
  datafr_mcmc = df_mcmc,
  list_par=l_params,
  sel_opt=list("type"=c("last_n","range")[2],
               "min_max"=c(x,x)))
)
} )


# calculate for sample
l_res$list_results <- lapply(1:length(l_res$pars), \(x) {
  out <- fcn_calc_joint_params_all_groups(
    joint_params=l_params$joint,
    fit_params=l_res$pars[[x]],
    list_cntr_spec_params=l_params$cntr_spec,
    list_data=l_params$data, # l_ets_truncated,
    flag_reshape=T,
    LLH_age_struct=list(calc=F,LLH=F))
  print(paste0(x,"/",length(l_res$pars)));
  return(out)
  }
)

# convert to one dataframe
l_res$df_all <- lapply(1:length(l_res$list_results), \(n_l) 
  imap(l_res$list_results[[n_l]], 
     ~ .x$result %>% mutate(LLH = .x$LLH, eth = .y, n_sim=n_l) 
      ) %>%
  bind_rows() ) %>% 
  bind_rows() %>%
  ungroup()

l_res$list_results=NULL

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT fit of ALL cases per year

source("inflow_progr_immigr/functions/load_plot_theme.R")

with(list(y_fixed=F,
  show_spaghetti=TRUE,          # draw individual draws under the ribbon
  l_data=l_params$data$l_ets_plot_multi_cntr), {
    
  save_flag=F
  data_yrs <- unique(l_data$India$df_ets_plot$year)

  # per-draw totals: one row per (n_sim, year, eth)
  df_plot <- l_res$df_all %>%
    filter(year %in% 2006:2018) %>%
    group_by(n_sim,year,eth) %>%
    summarise(value=sum(value),LLH=unique(LLH),.groups="drop") %>% 
    group_by(eth) %>%
    mutate(LLH=mean(LLH)) %>%
    ungroup()

  # 95% credible band on the OUTPUT (quantiles across draws)
  df_band <- df_plot %>%
    group_by(year,eth) %>%
    summarise(lo =quantile(value,0.025),
              med=quantile(value,0.5),
              hi =quantile(value,0.975),
              .groups="drop")

  # data
  df_data <- imap(l_data, 
    ~ .x$df_ets_plot %>% mutate(eth=.y) ) %>% 
    bind_rows() %>%
    group_by(year,eth) %>%
    summarise(value=sum(value,na.rm=T),.groups="drop") %>%
    rename(data=value)

  df_llh <- df_plot %>% group_by(eth) %>% 
        summarise(LLH=first(LLH),value=max(value),.groups="drop")

  p <- ggplot(mapping=aes(x=year)) + 
    facet_wrap(~eth,scale=ifelse(y_fixed,"fixed","free_y")) + 
    # individual draws (optional, faint, under the ribbon)
    {if (show_spaghetti)
       geom_line(data=df_plot,aes(y=value,group=n_sim),alpha=1/6)} +
    # 95% credible band + median
    geom_ribbon(data=df_band,aes(ymin=lo,ymax=hi),
                fill="grey70",alpha=0.4) +
    geom_line(data=df_band,aes(y=med),linewidth=0.6) +
    # observed data
    geom_point(data=df_data,aes(y=data),color="red",alpha=1/2,size=3) + 
    # geom_line(data = df_data, aes(y=data),
    #   color="red",linewidth=1/2,alpha=1/2,linetype="dashed") + 
    geom_text(data=df_llh, 
      aes(label=paste0("LLH=",round(LLH)),y=1.1*value),x=2006.5) +
    xlab("") + ylab("case number") +
    ggtitle(label=paste0("LLH=",round(sum(unique(df_llh$LLH))))) +
    scale_x_continuous(breaks=seq.default(min(data_yrs),max(data_yrs),2)) +
    scale_y_continuous(limits=c(0,NA)) +
    theme_bw() + l_params$joint$standard_theme
  # SAVE 
  if (save_flag) {
  ggsave(paste0(output_folder,"plots/fit/all_cases.pdf"),
         width=33,height=16,units="cm")
  }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# AGE/TSE distrib, PANELS ARE YEARS

local({
  # age or TSE?
  save_flag=F
  l_ets       <- l_params$data$l_ets_plot_multi_cntr
  sel_yrs     <- unique(l_ets$India$df_ets_plot$year)
  y_scale     <- "free_y"; y_log <- FALSE
  filter_yrs  <- 2
  plot_pars   <- list(alpha=1/3, size=1.5)
  
  for (sel_var in c("n_tse","age")) {
  
  df_plot <- l_res$df_all %>% 
    filter(year %in% sel_yrs, year %% filter_yrs == 0) %>%
    group_by(year, eth, age, n_tse, n_sim) %>%
    summarise(simulated=sum(value, na.rm=TRUE),.groups="drop") %>%
    group_by(year, !!sym(sel_var), eth, n_sim) %>% 
    summarise(simulated=sum(simulated, na.rm=TRUE),.groups="drop") %>% 
    mutate(eth=fcn_shorten_geogr_names(eth))
  
  
  
  df_summ <- l_res$df_all %>%
    distinct(n_sim, eth, LLH) %>%
    group_by(n_sim) %>%
    summarise(LLH=sum(LLH),.groups="drop") %>%
    summarise(LLH=mean(LLH))
  
  
  
  df_par <- l_res$pars %>%
    lapply(\(l) {
      l <- l[seq_len(length(unlist(l_mcmc$priors$means)))]
      as.data.frame(as.list(unlist(l)))
    }) %>%
    bind_rows() %>%
    select(where(~ n_distinct(.) > 1)) %>% 
    select(names(unlist(l_mcmc$priors$means))) %>%
    rownames_to_column("n_sim") %>%
    mutate(n_sim=as.numeric(n_sim)) %>%
    pivot_longer(!n_sim) %>%
    mutate(value = as.numeric(value)) %>%
    group_by(name) %>%
    summarise(
      mean  =mean(value),
      median=median(value),
      sd    =sd(value),
      Q1    =quantile(value, 0.25),
      Q3    =quantile(value, 0.75),
      IQR   =Q3 - Q1,.groups="drop")
  
  # print(head(df_par))
  
  df_data <- lapply(names(l_ets), \(x)
                    l_ets[[x]]$df_ets_plot %>% mutate(eth=x) ) %>% 
    bind_rows() %>% 
    filter(year %% filter_yrs == 0) %>%
    rename(data=value) %>% 
    mutate(eth=fcn_shorten_geogr_names(eth)) %>%
    group_by(year, !!sym(sel_var), eth) %>% 
    summarise(data=sum(data, na.rm=TRUE),.groups="drop")
  
  xlab_str <- ifelse(grepl("age", sel_var), "age", "time since entry (years)")
  
  p <- df_plot %>%
    ggplot(aes(x=!!sym(sel_var))) + 
    facet_grid(eth ~ year, scales="free_y") + 
    geom_line(aes(y=simulated, group=n_sim)) + 
    geom_point(data=df_data,
      aes(y=data), 
      color="red", alpha=plot_pars$alpha, size =plot_pars$size) +
    xlab(xlab_str) + ylab("case number") + 
    ggtitle(label="",subtitle=paste0("LLH=", round(df_summ$LLH))) +
    theme_bw() + l_params$joint$standard_theme
  
  p <- p + if (grepl("age", sel_var)) {
    scale_x_discrete(breaks=show_every_nth(n=8))
  } else {
    scale_x_continuous()
  }
  if (save_flag) {
    ggsave(paste0(output_folder, "plots/fit/distrib_", sel_var, "_by_year.pdf"),
         p, width=33, height=18, units="cm")
    }
  print(p)
  }
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PANELS ARE TSE, YEARS are on X-AXIS

local({
  # age or TSE?
  l_ets       <- l_params$data$l_ets_plot_multi_cntr
  sel_yrs     <- unique(l_ets$India$df_ets_plot$year)
  y_scale     <- "free_y"; y_log <- F
  save_flag <- c(T,F)[2]
  tse_show_max <- 9
  plot_pars   <- list(alpha = 1/3, size = 1.5)

  for (sel_var in c("n_tse","age")[1]) {
  
  df_plot <- l_res$df_all %>% 
    filter(year %in% sel_yrs) %>% # , year %% filter_yrs == 0
    group_by(year, eth, age, n_tse, n_sim) %>%
    summarise(simulated = sum(value, na.rm = T),.groups = "drop") %>%
    group_by(year, !!sym(sel_var), eth, n_sim) %>% 
    summarise(simulated = sum(simulated, na.rm = T),.groups = "drop") %>% 
    mutate(eth = fcn_shorten_geogr_names(eth)) %>% 
    filter(!!sym(sel_var)<=tse_show_max) %>%
    mutate(sel_var_lab = paste0("[", 2*(!!sym(sel_var) - 1),
                                ",", 2*!!sym(sel_var), ")"),
           sel_var_lab=factor(sel_var_lab,levels=unique(sel_var_lab))
    )
  
  df_summ <- l_res$df_all %>%
    distinct(n_sim, eth, LLH) %>%
    group_by(n_sim) %>%
    summarise(LLH = sum(LLH),.groups = "drop") %>%
    summarise(LLH = mean(LLH))
  
  df_par <- l_res$pars %>%
    lapply(\(l) {
      l <- l[seq_len(length(unlist(l_mcmc$priors$means)))]
      as.data.frame(as.list(unlist(l)))
    }) %>%
    bind_rows() %>%
    select(where(~ n_distinct(.) > 1)) %>% 
    select(names(unlist(l_mcmc$priors$means))) %>%
    rownames_to_column("n_sim") %>%
    mutate(n_sim = as.numeric(n_sim)) %>%
    pivot_longer(!n_sim) %>%
    mutate(value = as.numeric(value)) %>%    
    group_by(name) %>%
    summarise(
      mean   = mean(value),
      median = median(value),
      sd     = sd(value),
      Q1     = quantile(value, 0.25),
      Q3     = quantile(value, 0.75),
      IQR    = Q3 - Q1,.groups = "drop")
  
  df_data <- lapply(names(l_ets), \(x)
                    l_ets[[x]]$df_ets_plot %>% mutate(eth = x) ) %>% 
    bind_rows() %>% 
    # filter(year %% filter_yrs == 0) %>%
    rename(data = value) %>% 
    mutate(eth = fcn_shorten_geogr_names(eth)) %>%
    group_by(year, !!sym(sel_var), eth) %>% 
    summarise(data = sum(data, na.rm = T),.groups = "drop") %>% 
    filter(as.numeric(!!sym(sel_var))<=tse_show_max) %>%
    mutate(sel_var_lab=paste0("[", 2*(!!sym(sel_var) - 1),",",
                              2*!!sym(sel_var), ")"),
           sel_var_lab=factor(sel_var_lab,levels=unique(sel_var_lab)) 
    )
  
  xlab_str <- ifelse(grepl("age", sel_var), "age", "time since entry (years)")
  
  p <- df_plot %>%
    ggplot(aes(x = year  ) ) + 
    facet_grid(eth ~ sel_var_lab, scales = "free_y") + 
    geom_line(aes(y=simulated, group=n_sim),alpha=1/3) +
    geom_point(data=df_data,
               aes(y = data), 
               color = "red", alpha = plot_pars$alpha, size  = plot_pars$size) +
    xlab("") + ylab("case number") + # 
    ggtitle(label = "") + # ,subtitle=paste0("LLH=", round(df_summ$LLH))
    theme_bw() + l_params$joint$standard_theme + 
    theme(axis.text.x=element_text(angle=0,size=13))
  
  p <- p + if (grepl("age", sel_var)) {
    scale_x_discrete(breaks = show_every_nth(n = 8))
  } else {
    scale_x_continuous()
  }
  
  if (save_flag) {
    ggsave(paste0(output_folder, "plots/fit/distrib_", sel_var, "_year_xaxis.pdf"),
           p, width = 33, height = 18, units = "cm")
  }
  print(p)
  }
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# FOR ONE ethnicity: age distributions (x-axis) 
# faceted by time-since-entry (rows) and year (columns)

with(list(list_par=l_params,
          sel_yrs=seq(2006,2018,2),
          x_n_show_discr=8,
          y_axes_up_lim=NA,
          line_w_val=1/2,
          y_scale_val="fixed", # free_y
          save_flag=T), {
            
            for (sel_eth in names(list_par$data$l_ets_plot_multi_cntr)) {
              
              # n_sim==1 & 
              list_singlerun <- l_res$df_all %>%
                filter(grepl(sel_eth,eth)) 
              
              if (all(is.na(sel_yrs))) {
                sel_yrs <- unique(list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot$year) 
              }
              
              tse_brackets <- c("0-2","2-6","6-10","10-20","20+")
              
              brk_df <- tibble(lab = tse_brackets) %>%
                mutate(
                  lower = parse_number(sub("-.+$", "", lab)),
                  upper = if_else(
                    grepl("\\+", lab),
                    Inf,
                    parse_number(sub("^.+-", "", lab))
                  )
                )
              
              # this is what you pass to cut()
              tse_breaks <- sort(unique(c(brk_df$lower[1],
                                          brk_df$upper[is.finite(brk_df$upper)],
                                          Inf)))
              
              df_tse_brackets <- list_singlerun %>%
                filter(year %in% sel_yrs) %>%
                mutate(
                  tse_val = n_tse * list_par$joint$d_age,
                  tse_bracket = cut(
                    tse_val,
                    breaks = tse_breaks,
                    labels = tse_brackets,
                    right = TRUE,
                    include.lowest = TRUE
                  )
                )
              
              # View(df_tse_brackets)
              
              sim_by_type <- df_tse_brackets %>%
                group_by(year,tse_bracket,age,n_sim,L_type) %>%
                summarise(value=sum(value,na.rm = T)) %>%
                filter(year %in% sel_yrs) %>%
                group_by(year,tse_bracket,age,L_type) %>%
                summarise(value=mean(value))
              
              df_data <- list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
                mutate(
                  tse_val = n_tse * list_par$joint$d_age,
                  tse_bracket = cut(
                    tse_val,
                    breaks = tse_breaks,
                    labels = tse_brackets,
                    right = TRUE,
                    include.lowest = TRUE
                  )
                ) %>%
                group_by(year, tse_bracket, age) %>%
                summarise(value = sum(value, na.rm = TRUE), type="data", .groups = "drop")

              df_plot <- bind_rows(
                df_tse_brackets %>%
                  group_by(year,tse_bracket,age,n_sim) %>%
                  summarise(value=sum(value),
                            type="simul",.groups="drop"),
                df_data) %>%
                filter(year %in% sel_yrs)
              
              # create plot
              p <- df_plot %>% 
                ggplot(aes(x=age,y=value)) + # ,color=type
                facet_grid(tse_bracket~year,scales=y_scale_val) +
                geom_line(aes(group=n_sim),data=df_plot %>% filter(grepl("sim",type)), 
                          linewidth=line_w_val,color="black",alpha=1/3) +
                geom_point(data=df_plot %>% filter(grepl("data",type)), 
                           color="red",alpha=1/2) +  
                geom_bar(data=sim_by_type,stat="identity",
                         aes(fill=L_type,group=1),alpha=1/3,color=NA) + #
                # geom_text(data=df_llh,aes(x=x_pos,y=y_pos,group=1,label=round(llh)),
                #           color="black",hjust=-0.1) +
                labs(x="",y="case number",fill="latent type") + 
                # color="", caption=list_singlerun$fit_par_caption,
                scale_x_discrete(breaks=show_every_nth(n=x_n_show_discr)) +
                scale_y_continuous(expand = expansion(0.02,0.12)) +
                scale_fill_manual(values = c("lightgrey","blue")) +
                theme_bw() + list_par$joint$standard_theme +
                # ggtitle(paste0(sel_eth, ", years →, TSE ↓"))  +
                theme(legend.position = "top")
              
              if (!is.na(y_axes_up_lim)) {
                p <- p + geom_point(data=df_llh %>% mutate(y_max=y_axes_up_lim),
                                    aes(x=x_pos,y=y_max,group=1),color=NA)
              }
              
              if (save_flag) {
                print(p)
                filename <- paste0(output_folder,"plots/fit/tse_age_year_",
                                   sel_eth,ifelse(grepl("fix",y_scale_val),"_yfixed",""),".pdf")
                print(filename)
                ggsave(filename, width=44,height=22,units="cm",device = cairo_pdf)
              }
              
              print(p)
              
            } # end of for loop
            
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# age/TSE distribution, color code by fast/slow latency

local({

save_flag=F
for (k_var in c("age","n_tse")) {

l_singlerun_params <- l_res$pars[[1]]
l_singlerun_params$fit_par_caption <- gsub(",nonlin","\nnonlin",
gsub(",ukyr","\nukyr",
gsub(",cobIND","\ncobIND",
gsub(",slowbaseval","\nslowbaseval",
gsub(",cobcoeff.IND","\ncobcoeff.IND",
  gsub(",,","\n",
  paste(unique(unlist(strsplit(l_singlerun_params$fit_par_caption, ",|\\n"))), 
  collapse = ",") )
        )
      ) 
    )
  )
)

tic()
l_singlerun_params$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
  joint_params=l_params$joint,
  fit_params=l_res$pars[[1]],
  list_cntr_spec_params=l_params$cntr_spec,
  list_data=l_params$data, # l_ets_truncated,
  flag_reshape=T,
  LLH_age_struct=list(calc=F,LLH=F))
toc()

# PLOT
fcn_plot_tsince_age_Ltype(
    list_singlerun_params = l_singlerun_params,
    sel_var=k_var, n_show_age=8, yr_steps = 2,  
    l_ets_data = l_params$data$l_ets_plot_multi_cntr,
    cntr_names = names(l_params$cntr_spec),
    plot_opts = list(
          point_alpha_val=1/4,
          standard_theme=l_params$joint$standard_theme,
          point_size=1.4,
          int_size=1/3) )
  
  if (save_flag) {
    paste0( output_folder,"plots/fit/",
      k_var,"_L_type.pdf",collapse="") %>% 
      ggsave(width=44,height=22,units="cm")
  }
}
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot prevalence in CoB for given years

local({

save_flag=F
l_singlerun_params <- l_res$pars[[11]]
# l_singlerun_params$fit_par_caption <- fcn_edit_par_caption(
#   l_singlerun_params$fit_par_caption)

p <- fcn_plot_cob_preval_dyn(
  list_par=l_params,
  list_single_run=l_singlerun_params,
  save_flag=F)

print(p)
if (save_flag) {
    paste0( output_folder,"plots/fit/",
      "prevalence.pdf",collapse="") %>% 
      ggsave(width=44,height=22,units="cm")
  }
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# prevalence dynamics: years on x axis, % prevalence on y, panels=ethnicities

p <- fcn_plot_cob_preval_timedyn(
    list_par=l_params, 
    start_yr=1990, max_yr=2018,
    whole_pop=T,
    sum_compartments=list(latent=c("Ls","Lf")), # list(Ls="Ls", Lf="Lf"), # 
    list_single_run=l_res$pars, # [sample.int(length(l_res$pars), 20)]
    folder_path=paste0(output_folder,"plots/"),
    save_flag=T)

# calculate reductions
p %>%
  filter(varname == "latent", year %in% c(2000, 2010, 2018)) %>%
  select(eth, n_sim, year, value) %>%
  pivot_wider(names_from = year, values_from = value, names_prefix = "yr") %>%
  mutate(
    ratio_2010 = yr2010 / yr2000,
    ratio_2018 = yr2018 / yr2000,
    pct_2010   = 100 * (1 - yr2010 / yr2000),
    pct_2018   = 100 * (1 - yr2018 / yr2000),
    ann_2010   = (1 - (yr2010 / yr2000)^(1/(2010-2000)))*100,
    ann_2018   = (1 - (yr2018 / yr2000)^(1/(2018-2000)))*100
  ) %>%
  group_by(eth) %>%
  summarise(across(c(ratio_2010, ratio_2018,
                     pct_2010, pct_2018,
                     ann_2010, ann_2018),
                   median),
            .groups = "drop")

# xx <- local({
# 
#   k_draw_sel <- 11
# single_run <- l_res$pars[[k_draw_sel]]
# fit_params <- single_run[l_params$joint$all_adj_params]
# 
# out <- fcn_single_run_joint_alg_dde_model(
#   sel_eth             = l_params$joint$cntr_names[1],   # use a real eth name
#   fit_params          = fit_params,
#   joint_pars          = l_params$joint,                 # full, unmodified
#   list_cntr_spec_pars = l_params$cntr_spec,             # full, unmodified
#   nonlin_flag         = l_params$joint$nonlin_flag
#     )
#   
# return(out)
# })

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# with-WITHOUT infections in UK: 
# plot age and TSE distrib

local({
  sel_var <- c("n_tse","age")[1]
  sel_yrs <- seq(2006,2018,2)
  save_flag <- T; caption_flag<- F
  
  l_singlerun_params <- l_res$pars[[1]]
  l_singlerun_params$l_comp <- fcn_simul_comp_uk_foi(
    joint_pars      = l_params$joint, 
    list_cntr_spec  = l_params$cntr_spec,
    list_single_run = l_singlerun_params
  )
  if (caption_flag) {
    l_singlerun_params$fit_par_caption <- fcn_edit_par_caption(
      l_singlerun_params$fit_par_caption
    )
  } else {
    l_singlerun_params$fit_par_caption <- NULL
  }
  
  df_plot <- with(
    l_singlerun_params,
    lapply(seq_along(l_comp), function(n_list_comp) 
      lapply(seq_along(l_comp[[n_list_comp]]), function(n_df) 
        data.frame(
          l_comp[[n_list_comp]][[n_df]]$result,
          ethn    = names(l_comp[[n_list_comp]])[n_df],
          fit_type= names(l_comp)[n_list_comp]
        )
      ) %>% 
        bind_rows() %>%
        filter(year %in% sel_yrs) %>%
        group_by(ethn,year,!!sym(sel_var),fit_type) %>%
        summarise(value = sum(value),.groups = "drop") %>%
        mutate(ethn = fcn_shorten_geogr_names(ethn))
    )
  ) %>%
    bind_rows() %>%
    mutate(
      fit_type = gsub("no_","no ",
                      gsub("uk_foi","UK infections",fit_type))
    )
  
  df_data <- fcn_ets_reshape_plot(
    sel_plot_var  = sel_var,
    list_ets_plot = l_params$data$l_ets_plot_multi_cntr,
    joint_pars    = l_params$joint
  ) %>%
    mutate(ethn = fcn_shorten_geogr_names(gsub("\n|-","_",ethn))) %>%
    filter(year %in% sel_yrs)
  
  if (grepl("tse",sel_var)) {
    df_plot <- df_plot %>% filter(n_tse <= 30)
    df_data <- df_data %>% filter(n_tse <= 30)
  }
  
  ## ---------- RIBBON DATA (NUMERIC X) ----------
  df_ribbon <- df_plot %>%
    group_by(ethn, year, !!sym(sel_var)) %>%
    filter(n_distinct(fit_type) == 2) %>%
    summarise(
      ymin = min(value, na.rm = TRUE),
      ymax = max(value, na.rm = TRUE),.groups = "drop"
    ) %>%
    mutate(x_num = as.numeric(!!sym(sel_var)))
  
  ## store factor levels for pretty labels
  x_levels <- levels(df_plot[[sel_var]])
  
  ## ---------- FULL PLOT WITH RIBBON ----------
  p <- ggplot() +
    facet_grid(ethn ~ year, scales = "free_y") +
    
    # shaded area between the two fitted lines
    geom_ribbon(
      data = df_ribbon,
      aes(x    = x_num,
        ymin = ymin,
        ymax = ymax),
      fill  = "red",
      alpha = 0.2) +
    # lines
    geom_line(
      data = df_plot,
      aes(
        x     = as.numeric(!!sym(sel_var)),
        y     = value,
        group = fit_type,
        color = fit_type
      ),
      linewidth = 1
    ) +
    
    # data points
    geom_point(
      data = df_data,
      aes(
        x = as.numeric(!!sym(sel_var)),
        y = value
      ),
      color = "black",
      alpha = 0.5
    ) +
    # x-axis with factor labels restored
    # scale_x_continuous(
    #   breaks = seq_along(x_levels),
    #   labels = x_levels) +
    xlab(ifelse(grepl("age", sel_var), sel_var, "time-since-entry (years)")) +
    ylab("number of cases") +
    labs(caption = l_singlerun_params$fit_par_caption) +
    theme_bw() +
    l_params$joint$standard_theme +
    theme(legend.position = "top", legend.title = element_blank())
  
  x_levels <- levels(df_plot[[sel_var]])
  
  # helper that keeps every 6th tick
  keep_6th <- show_every_nth(6)
  
  if (grepl("age", sel_var)) {
    idx_all  <- seq_along(x_levels)
    idx_keep <- keep_6th(idx_all)
    
    p <- p + scale_x_continuous(
      breaks = idx_keep,
      labels = x_levels[idx_keep]
    )
  }
  
  if (save_flag) {
    with(
      l_singlerun_params, 
      paste0(
        output_folder, "plots/fit/uk_inf_noukinf_",
        gsub("n_","",sel_var),
        ifelse(caption_flag,"_caption",""),
        ".pdf")
    ) %>%
      ggsave(p, width = 36, height = 20, units = "cm")
  }
  
  p
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# % of total cases UK acquired

local({
  
  l_singlerun_params <- l_res$pars[[1]]
  l_singlerun_params$l_comp <- fcn_simul_comp_uk_foi(
                                joint_pars=l_params$joint, 
                                list_cntr_spec=l_params$cntr_spec,
                                list_single_run=l_singlerun_params)
  
  # sel_var_y=c("value_tot","value_imp_inf")[1]
  save_flag <- c(csv=F,plot=F)
  # all cases or only TSE < 5, 10..
  
  df_prop <- lapply(c(5,10,20), function(x_tse)
    lapply(names(l_singlerun_params$l_comp$uk_foi), function(x)
      with(list(uk_foi=(l_singlerun_params$l_comp$uk_foi[[x]]$result %>%
          group_by(year) %>%
          summarise(value=sum(value[n_tse<=x_tse])))$value, 
        no_uk_foi=(l_singlerun_params$l_comp$no_uk_foi[[x]]$result %>%
            group_by(year) %>%
            summarise(value=sum(value[n_tse<=x_tse])))$value),
        data.frame(ethn=fcn_shorten_geogr_names(x),
          year=unique(l_singlerun_params$l_comp$no_uk_foi[[x]]$result$year),
          uk_inf=uk_foi-no_uk_foi,
          uk_imp=no_uk_foi,
          n_tse=x_tse) %>%
          mutate(prop_uk_acq=uk_inf/(uk_imp+uk_inf)) )  
      ) %>%
      bind_rows() %>%
      filter(year %in% 2006:2018) ) %>% 
    bind_rows() 
  
  # l_singlerun_params$fit_par_caption <- fcn_edit_par_caption(
  #   l_singlerun_params$fit_par_caption)
  
  p <- df_prop %>%
    mutate(n_tse=ifelse(n_tse %in% 70,"all",n_tse),
      n_tse=factor(n_tse,levels=unique(n_tse))) %>%
    group_by(year,n_tse) %>%
    mutate(prop_uk_acq_all=sum(uk_inf)/sum(uk_imp+uk_inf)) %>%
    pivot_longer(c(prop_uk_acq_all,prop_uk_acq)) %>%
    mutate(ethn=ifelse(name %in% "prop_uk_acq_all","all",ethn)) %>%
    select(!c(uk_inf,uk_imp)) %>%
    distinct() %>%
    rename(prop_uk_acq=value) %>%
ggplot(aes(x=year,y=100*prop_uk_acq,group = n_tse,color=factor(n_tse))) + 
    facet_wrap(~ethn) + 
    geom_line(linewidth=1) + geom_point(shape=21,alpha=1/2,size=2) +
    scale_x_continuous(breaks=2006:2018) + 
    scale_y_continuous(limits=c(0,NA)) +
    labs(color="time-since-entry upper limit") + # scale_y_log10() +
    # ggtitle("proportion of UK-acquired (of total)") +
    xlab("") + ylab("% of cases UK-acquired") + # ratio/
    labs(caption = l_singlerun_params$fit_par_caption ) +
    theme_bw() + l_params$joint$standard_theme + 
    theme(legend.position="top")
  # SAVE
  if (save_flag[["plot"]]) {
    with(l_singlerun_params, 
      paste0(output_folder,"plots/fit/uk_acq_inf_prop_tot.pdf") ) %>%
      ggsave(width=44,height=22,units="cm") 
    }
  p
  
# SAVE csv (by ethnicity)
  if (save_flag[["csv"]]) {
    write_csv(df_prop %>%
        mutate(uk_inf=round(uk_inf),
          uk_imp=round(uk_imp)),
      file=paste0(l_singlerun_params$full_path,
        "uk_nonuk_case_prop_by_eth.csv"))
    # aggregated
    write_csv(df_prop %>%
        group_by(year,n_tse) %>%
        summarise(uk_imp_inf=sum(uk_imp),
          uk_acq_inf=sum(uk_inf),
          prop_uk_acq=uk_acq_inf/(uk_acq_inf+uk_imp_inf),
          uk_acq_per_imp_case=uk_acq_inf/uk_imp_inf) %>%
        arrange(n_tse,year),
      file=paste0(output_folder,"plots/fit/uk_nonuk_case_prop_aggreg.csv")
      )
  }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# UNUSED FUNCTIONS

# if reading in only some Rdata files

# if (F) {
# local({
#   df_plot <- map_dfr(list.files(path = "output/inflow_progr_immigr/mcmc", 
#                    pattern="\\.Rdata$",full.names=T), 
#         read_one_mcmc) %>%
#     filter(n_it_acc>500) %>% #  & n_it_acc<2e3
#     filter(!grepl("post|sum",name)) %>%
#     mutate(name = factor(name,
#         levels=c(unique(name[!str_detect(name, "LLH")]),
#                  unique(name[str_detect(name, "LLH")]))    ))
#   
# df_plot %>%
# ggplot(aes(x=n_it_acc,y=value, color = file)) +
#   facet_wrap(~name, scales="free_y") +
#   geom_line(alpha = 0.5) +
#   theme_bw() + theme(legend.position="top",legend.spacing = unit(0.1, "cm")) +
#   guides(color = guide_legend(nrow=length(unique(df_plot$file))))
#   })
# }

# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# # create new param table
# 
# with(list(), {
# df_param <- all_draws %>%
#   mutate(parameter=fcn_shorten_geogr_names(parameter),
#          parameter=gsub("\\.","_",parameter)  ) %>%
#   group_by(file) %>%
#   mutate(n_it_rel=1+n_it-min(n_it)) %>%
#   filter(n_it_rel>max(n_it_rel)-500 ) %>%
#   group_by(file,parameter) %>%
#   summarise(value=signif(mean(value),3) ) %>%
#   pivot_wider(names_from=parameter,values_from=value) %>%
#   ungroup() %>%
#   select(!file) %>%
#   mutate(niter=1e5) %>% relocate(niter,.before=cob_trend_coeff_BGD) 
#   
#   df_fit <- df_param %>% rename_with(
#     ~ paste0(., "_FIT_ON"),
#     .cols=!contains("niter")) %>%
#     mutate(across(!contains("niter"), ~ 1)) %>%
#     select(!niter)
#   fixed_foi_flag <- !any(grepl("foi_cob|foi_uk",colnames(df_param)))
#   if (fixed_foi_flag) {
#   df_param <- bind_cols(df_param,
#     read_csv("auxiliary_files/fixed_foi_pars.csv"))
#   }
#   
#   # View(bind_cols(df_param,df_fit))
# if (F) {
# write_csv(x = bind_cols(df_param,df_fit),
#   file=paste0("auxiliary_files/param_list",
#     ifelse(fixed_foi_flag,"_fixed",""),".csv"))
# }
#   
# })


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

# with(list(files=list.files(
#         output_folder,
#         pattern="\\.Rdata$", full.names=T) ), {
# 
# for (k_file in 1:length(files)) { # 
# env <- new.env()
# load(files[k_file], envir = env)
# l_mcmc <- env$l_mcmc
# 
# # trace plots of all of them
# nrow_val <- nrow(l_mcmc$df_mcmc_params)
# l_mcmc$df_mcmc_params %>% 
#   slice(-(1:round(0.9*nrow_val))) %>%
#   select(matches(c(l_mcmc$fit_col_names,"post_LLH","prior","LLH\\."))) %>%
#   rownames_to_column(var="n_it") %>%
#   pivot_longer(!n_it) %>%
#   mutate(n_it=as.numeric(n_it)) %>%
#   mutate(
#     var_groups=ifelse(grepl("India|Pakistan|Bangl|Afric",name),
#   gsub(
#   "\\.India|\\.Pakistan|\\.Bangladesh|\\.Sub_Saharan_Africa","",name),
#        name),
#     color_group = case_when(
#           grepl("LLH",name) ~ "LLH", # colored by name
#           grepl("India|Pakistan|Bangl|Afric",name) ~ sub(".*\\.", "", name), # colored by name
#           TRUE ~ "joint"),
#     name=fcn_shorten_geogr_names(name),
#         name = factor(name,
#       levels = c(sort(unique(name[!str_detect(name, "LLH")])),
#                 sort(unique(name[str_detect(name, "LLH")])) ) ) ) %>%
# ggplot(aes(x=n_it,y=value,group=name,color=color_group)) + 
#   facet_wrap(~name,scale="free_y") + 
#   geom_line() +
#   scale_color_manual(values = c(
#       "joint"="black",
#       "LLH"="grey",
#       "India" = "#1b9e77", "Pakistan" = "#d95f02",
#       "Bangladesh" = "#7570b3","Sub_Saharan_Africa" = "#e7298a")) +
#   theme_bw() + theme(legend.position = "top") + 
#   ggtitle(label = paste0("file",k_file))
# # + l_params$joint$standard_theme
# 
# if (T) {
# ggsave(paste0(output_folder,"plots/conv_plots/run_conv",k_file,".pdf"),
#        width=33,height=16,units="cm")
#   }
# }
# })
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot(l_mcmc$df_mcmc_params$post_LLH[-(1:8e3)],type="l",ylab="logLLH",cex=1/3)
# 
# # THINNING
# if (F) {
# l_mcmc$df_mcmc_params <- l_mcmc$df_mcmc_params %>% slice(seq(1,n(),by=3))
# plot(l_mcmc$df_mcmc_params$post_LLH,type="l",ylab="logLLH",cex=1/3)
# l_mcmc$n_burn_in <- 2e3
# }
# l_mcmc <- fcn_appendto_l_mcmc_loop(
#                     list_mcmc_loop=l_mcmc, # df_mcmc_results=,
#                     list_pars=l_params)
# # plot LLH
# with(l_mcmc, plot( (n_burn_in+1):nrow(l_mcmc$df_mcmc_params),
#       l_mcmc$df_mcmc_params[-(1:n_burn_in),]$post_LLH,
#           xlab="n_acc_iter",type="l",ylab="logLLH",cex=1/5))
# 
# # abline(v=l_mcmc$n_burn_in,col="red")
# # CREATE PATH and CAPTION
# # l_mcmc <- fcn_appendto_l_mcmc_loop(
# #                     list_mcmc_loop=l_mcmc, # df_mcmc_results=,
# #                     list_pars=l_params)
# # convert to new terminal prompt
# # fcn_path_to_term_input(l_mcmc$full_path)
# 
# ### ### ### 
# # ESS plot
# if (F) {
# fcn_plot_ess(df_mcmc = l_mcmc$df_mcmc_params,
#               list_mcmc = l_mcmc,
#               joint_params = l_params$joint)
# 
# paste0(l_mcmc$full_path,"ESS_plot.pdf") %>%
#     ggsave(width=33,height=16,units="cm")
# } 
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # autocorrelation plot
# fcn_plot_autocorr_mcmc(l_mcmc=l_mcmc,
#               joint_params=l_params$joint)
# # SAVE
# if (F) {
#   paste0(l_mcmc$full_path,"autocorr.pdf") %>%
#     ggsave(width=33,height=22,units="cm")
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # save mcmc evolution ---------------
# if (F) {
#   pdf(paste0(l_mcmc$full_path,"mcmc_thread_llh.pdf"),
#       width=33,height=23) # ,res = 100,units="cm"
#   with(l_mcmc,plot( c(NA,(n_burn_in+1):nrow(l_mcmc$df_mcmc_params)),
#     c(NA,l_mcmc$df_mcmc_params$post_LLH[-(1:n_burn_in)]),
#     type="l",ylab="logLLH", xlab="n iter"))
#   # cex=1,cex.axis=3, cex.lab=4, cex.main=5,
#   dev.off()
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # caterpillar plot ---------------
# 
# fcn_caterpillar_plot(datafr_mcmc = l_mcmc$df_mcmc_params,
#                      list_mcmc = l_mcmc,
#                      joint_params = l_params$joint,
#                      cntr_names = names(l_params$cntr_spec),
#                      alpha_val = 2/3,
#                      plot_opts=list(show_LLH=F,
#                                     geom_point=F,
#                                     mean_norm=F,
#                                     log=F))
# if (F) {
#   paste0(l_mcmc$full_path,"param_traces_caterpillar.pdf") %>%
#     ggsave(width=33,height=25,units="cm")
# }
# 
# # FoIs: CoB/UK ratio (not comparable if one is NONLIN and other is LIN!!)
# lapply(list(1:4,5:8), function(x) with(l_mcmc, 
#   colMeans(l_mcmc$df_mcmc_params[-(1:n_burn_in),] %>%
#       select(contains("foi")) )[x])) |> (\(x) x[[1]] / x[[2]])()
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # histograms of parameters  ---------------
# fcn_plot_mcmc_posterior_histogr(
#         datafr_mcmc=l_mcmc$df_mcmc_params,
#         list_mcmc=l_mcmc,
#         joint_params=l_params$joint,
#         facet_scales="free",
#         x_text_scale=0.5,y_text_scale=0.07)
# 
# if (F) {
#   paste0(l_mcmc$full_path,"param_histograms.pdf") %>%
#     ggsave(width=35,height=25,units="cm", device=cairo_pdf)
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # correlations? scatter plots
# 
# local({
#   log_flag=F; save_flag=T
#   df_input <- with(l_mcmc,
#       l_mcmc$df_mcmc_params[-(1:n_burn_in),fit_col_names] %>%
#       setNames(fcn_shorten_geogr_names(your_string=fit_col_names)))
#   if (log_flag) { df_input <- log(df_input)}
#   ifelse(loadedNamespaces() %in% "psych", "",  library(psych) )
#   if (save_flag) {
#   png(paste0(l_mcmc$full_path, paste0("corr_plots",ifelse(log_flag,"_log",""),".png")),
#       width=44,height=25,units="cm",res=85) } # 
#   pairs.panels( df_input,
#                 method="pearson", # correlation method
#                 hist.col="lightgrey",cex.labels=1.3,
#                 density=T, # show density plots
#                 ellipses=T,cex.cor=2/3,cex=2/3,alpha=1/3) # cex.cor adjust?
#   if (save_flag) {dev.off()}
# })
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # FoIs/LLHs separately
# 
# local({
#   sel_var=c("LLH","foi")[2]
#   save_flag=T
# p <- l_mcmc$df_mcmc_params[-(1:l_mcmc$n_burn_in),] %>%
#   select(contains(sel_var)) %>% 
#   # row_number(var="n_it") %>% 
#   mutate(n_it=as.numeric(row_number())) %>%
#   pivot_longer(!n_it) %>%
#   filter(!grepl("prior|sum",name)) %>%
#   mutate(name=fcn_shorten_geogr_names(name)) %>%
# ggplot(aes(x=n_it,y=value,group=1)) +
#   facet_wrap(~name,scales="free_y",ncol=4) +
#   labs(caption=gsub("(foi_(cob|uk)\\.IND)", "\n\\1", l_mcmc$param_caption, perl=T)) +
#   geom_line(alpha=2/3,linewidth=1/4) + # geom_point(shape=21,alpha=1/3) +
#   xlab("") + ylab(sel_var) + # scale_y_log10() + 
#   theme_bw() + l_params$joint$standard_theme
# print(p)
# if (save_flag) {
#   paste0(l_mcmc$full_path,sel_var,"_trace.pdf") %>%
#     ggsave(width=33,height=16,units="cm") }
# })
# 
# # ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # # cumul accept rate
# # if (F) {
# # # png(paste0(l_mcmc$full_path,"/accept_rate.pdf"),
# # #     width=33,height=23,units="cm",res = 100)
# # plot(100*(1:nrow(l_mcmc$df_mcmc_params))/l_mcmc$df_mcmc_params$n_it,
# #     ylab="cumul accept %",cex=1/4,type="l",ylim=c(0,50))
# # abline(h=c(0,23),col="red") #,ylim=c(0,1)  ,log="y"
# # # dev.off()
# # }
# 

