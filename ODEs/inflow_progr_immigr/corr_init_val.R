# run equations
tic()
for (n_t in 2:nrow(pop_dyn)) {
  pop_dyn[n_t,] <- pop_dyn[n_t-1,] + pop_linear_age_timefromimmigr_deriv(
    time=n_t,state_vars=pop_dyn[n_t-1,],parms=params) } 
toc()

# wrangling
pop_age_tfrom_imm <- pop_dyn %>% data.frame() %>%
  mutate(time=0:(nrow(pop_dyn)-1)) %>%
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/params$n_age)*age_resol,
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5)) %>%
  group_by(time,n_t_5yr,age_5yr) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=factor(ifelse(age_5yr>=max_agelim/5,"85+",age))) %>%
  ungroup() %>% arrange(n_t_5yr,age_5yr) %>%
  mutate(age=factor(age,levels=unique(age))) %>%
  relocate(value,.after = last_col())

## mismatch in 2011/2021
demogr_mismatch <- left_join(
  bind_rows(ons_2011_ethn_age_ROB %>% mutate(year=2011),
            ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>% 
    filter(grepl("India",Ethnicity) & grepl("foreign",ROB)) %>%
    mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]) %>%
    rename(value_ons=value),
  pop_age_tfrom_imm %>% select(!c(age_5yr)) %>%
    group_by(age,time) %>% summarise(value=sum(value)) %>%
    mutate(year=time+params$data_start_year)) %>%
  filter(year %in% c(2011,2021)) %>% 
  mutate(diff_ons_sim=value_ons-value) 

# correct
if (flag_initcond_adj) {
  # we want to add longterms immigrs in t_since_imm>params$fast_emigr_dur groups
  l_corr_vals <- list()
  for (k_corr_yr in 1:2) {
    corr_yr <- c(2011,2021)[k_corr_yr]
    off_vals <- unlist(lapply( (demogr_mismatch %>% filter(year==corr_yr))$diff_ons_sim, function(x) 
      rep(ifelse(x>0,x,0),params$fast_emigr_dur/params$age_resol) ) )/(params$fast_emigr_dur/params$age_resol)
    age_corr_shift <- round((corr_yr-params$data_start_year)/params$age_resol)
    corr_age_inds <- (which(off_vals>0)-age_corr_shift)[(which(off_vals>0)-age_corr_shift)>0]
    # correct for fast emigration (5 years) and deaths
    n_corr_steps <- round((corr_yr-params$data_start_year)/params$age_resol)
    corr_deaths <- unlist(lapply(ceiling(corr_age_inds/2)*2, function(x) 
      1/prod((1+diag(params$K_death)[x:(n_corr_steps+x)])) ))
    # up to 2004 only slow emigration, so only need to correct for that (by then all groups are t_since_imm>5)
    corr_emigr <- unlist(lapply(ceiling(corr_age_inds/2)*2,
                                function(x) 1/prod(1+diag(params$K_emigr)[
                                  (x:(n_corr_steps+x))+(0:n_corr_steps)*params$n_age]) ))
    # prod(exp(-diag(params$K_emigr)[(x:(n_corr_steps+x))+(0:n_corr_steps)*params$n_age]))
    l_corr_vals[[k_corr_yr]] <- list("corr_age_inds"=corr_age_inds,
                  "corr_vals"=off_vals[age_corr_shift+corr_age_inds]*corr_emigr*corr_deaths)
  }
  # combined mismatches wrt 2011 and 2021
  df_corr_vals <- bind_rows(l_corr_vals) %>% group_by(corr_age_inds) %>% summarise(corr_vals=max(corr_vals))
  # plug in values
  pop_dyn[1,df_corr_vals$corr_age_inds] <- df_corr_vals$corr_vals + pop_dyn[1,df_corr_vals$corr_age_inds]
  barplot(names=(1:36)*2.5, pop_dyn[1,1:params$n_age],xlab="age",ylab="value in 1975",
          ylim=c(0,ceiling(max(pop_dyn[1,corr_age_inds])/1e4)*1e4) ) 
  # axis(side=1,at=1:params$n_age,labels=1:params$n_age)
}



#
# if (F) {
# corr_ratios = (ons_2021_ethn_age_ROB %>% filter(grepl("India",Ethnicity) & grepl("foreign",ROB)))$value / 
#   (pop_age_tfrom_imm %>% mutate(year=time+ params$data_start_year) %>% 
#      filter(year==2021) %>% group_by(age) %>% summarise(value=sum(value)))$value
# # plot(corr_ratios, type="b", ylab="data/simul ratio")
# 
# inds_corr_ratio <- tail(which(pop_dyn[1,]>1),12)
# pop_dyn[1,inds_corr_ratio] <- unlist(lapply(tail(corr_ratios,6),function(x) rep(x,2)))*
#                                                 pop_dyn[1,inds_corr_ratio]
# 
# }
