# mcmc diagnost
# install.packages("coda"); library(coda)

mcmcTrace <- mcmc(df_mcmc_params %>% select(l_mcmc_loop$fit_col_names))
summary(mcmcTrace)
1 - rejectionRate(mcmcTrace)

effectiveSize(mcmcTrace)
# plot(mcmcTrace)

# all iters (incl rejected)
if (F) {
df_mcmc_params %>% 
    select(contains(l_mcmc_loop$fit_col_names)) %>%
    rownames_to_column(var="it") %>% 
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    # filter(it>1500) %>%
ggplot(aes(x=it,y=value,group=1)) + facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_trace.png") %>%
    ggsave(width=33,height=16,units="cm")
}

# geom_hline(data=data.frame(name=rep(l_mcmc_loop$fit_col_names,1),
#         value=with(l_mcmc_loop$priors,c(param_lower_lims))) %>% # ,param_upper_lims
#         filter(!is.infinite(value)),aes(yintercept=value),color="red") +

if (F) {
  # steps when mcmc moves
  df_mcmc_params %>% # filter(ACCEPT) %>%
    select(l_mcmc_loop$fit_col_names) %>%
    rownames_to_column(var = "it") %>%
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    group_by(name) %>%
    mutate(diff_val=value-lag(value),
           diff_val_prop=diff_val/lag(value)) %>%
  ggplot(aes(x=it,y=diff_val_prop,group=1)) + 
    facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + 
    ylab("") + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_parvalfractchange.png") %>%
    ggsave(width=33,height=16,units="cm")
}
  

# 
# plot(mcmcTrace)
mcmcTraceBurned <- burnAndThin(mcmcTrace, burn =250)
autocorr.plot(mcmcTraceBurned)

plotEssBurn(mcmcTrace)
