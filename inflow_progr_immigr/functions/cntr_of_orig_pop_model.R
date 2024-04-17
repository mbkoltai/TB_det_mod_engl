# country of origin model only


# lets try having the same age struct as %s but starting from 1980 absolute value
if (F) {
  back_calc_pop = matrix(0,
        nrow=with(cntr_orig_params, length(sim_start_yr:agestr_data_start_yr)), 
        ncol=joint_CoB_UK_params$n_age)
  
  back_calc_pop[1,] = CoB_hist_pop$pop_n[1]*(cntr_orig_params$m_CoB_agestruct[1,]/
        sum(cntr_orig_params$m_CoB_agestruct[1,]))
  t_span_pop_backcalc <- c(with(cntr_orig_params, (sim_start_yr:agestr_data_start_yr)-sim_start_yr)+1)[-1]
  
for (k_yr in t_span_pop_backcalc) {
    birth_scale <- 1# ifelse(k_yr<50,1.1,ifelse(k_yr<63,1.2,1.33))
    dx_dt <- (K_age_CoB-diag(cntr_orig_params$death_rate_1950)) %*% back_calc_pop[k_yr-1,]  + 
      c(cntr_orig_params$birth_rate_pre1950[k_yr]*birth_scale,
        rep(0,joint_CoB_UK_params$n_age-1) )
    back_calc_pop[k_yr,] = back_calc_pop[k_yr-1,] + dx_dt
}
  
# plot
data.frame(time=with(cntr_orig_params,sim_start_yr:agestr_data_start_yr)-1,
             back_calc_pop/1e6) %>% # /rowSums(back_calc_pop)
    pivot_longer(!time) %>% 
    mutate(name=as.numeric(gsub("X","",name))*2.5) %>%
ggplot(aes(x=time,y=value)) + facet_wrap(~name,scales="free_y") +
    geom_line() + 
    geom_point(data=data.frame(time=cntr_orig_params$agestr_data_start_yr,
                name=cntr_orig_params$d_age*(1:cntr_orig_params$n_age),
                value=cntr_orig_params$m_CoB_agestruct[1,]/1e3)) + 
    geom_point(data=data.frame(time=cntr_orig_params$agestr_data_start_yr,
          name=cntr_orig_params$d_age*(1:cntr_orig_params$n_age),value=1),color=NA) +
    ylab("million ppl") + scale_y_continuous(limits=c(0,NA)) + theme_bw()  
}

# create matrix
CoB_pop_dyn <- matrix(0,nrow=length(cntr_orig_params$sim_start_yr:2020),ncol=joint_CoB_UK_params$n_age) 
# initial conditions
CoB_pop_dyn[1,] <- CoB_hist_pop$pop_n[
  CoB_hist_pop$year %in% cntr_orig_params$sim_start_yr]*(
  cntr_orig_params$m_CoB_agestruct[1,]/sum(cntr_orig_params$m_CoB_agestruct[1,]))
# calculate dynamics
for (t_k in 2:nrow(CoB_pop_dyn)) {
  CoB_pop_dyn[t_k,] <- CoB_pop_dyn[t_k-1,] + deriv_pop_struct(time=t_k,
      state_vars=CoB_pop_dyn[t_k-1,], pop_params=cntr_orig_params)
}

# plot model VS DATA
bind_rows(data.frame(
    cntr_orig_params$m_CoB_agestruct/1e3,
    year=(cntr_orig_params$agestr_data_start_yr-1)+
      (1:nrow(cntr_orig_params$m_CoB_agestruct)),type="data"),
    data.frame(CoB_pop_dyn/1e6,year=(cntr_orig_params$sim_start_yr-1)+
                 (1:nrow(CoB_pop_dyn)),type="model")) %>%
    pivot_longer(!c(year,type),names_to = "agegroup") %>%
    mutate(agegroup=2.5*as.numeric(gsub("X","",agegroup))) %>%
ggplot(aes(x=year,y=value,color=type,group=type)) +
  facet_wrap(~agegroup,scales="free_y") +   
  geom_point(aes(size=ifelse(type %in% "data",round(1/30,2),NA)),shape=21,show.legend=F) +  
  geom_line(aes(linewidth=ifelse(type %in% "data",NA,round(1/30,2)))) + # ,show.legend=F
  scale_size_continuous(range=c(0,1)) + scale_linewidth_continuous(range=c(0,1)) +
  xlab("") + ylab("million") + ggtitle(paste0(sel_eth_group," pop. dyn. by age group")) +
  labs(linewidth="",color="") +
  theme_bw() + standard_theme + theme(strip.text=element_text(size=9),
    axis.text.x=element_text(size=12),axis.text.y=element_text(size=10))
  # save
  if (F) {
  # ggsave(paste0("output/ODEs/time_since_immigr/CoB_domestic/",sel_eth_group,
  #       "_age_struct_model_data.png"),width=33,height=16,units="cm")
  ggsave(paste0(folder_path,sel_eth_group,"/CoB_pop_dyn_hist.png"), width=44,height=22,units="cm")
    }

if (F) {
  # check pop dyn
  CoB_pop_dyn %>% as.data.frame() %>%
    mutate(t=cntr_orig_params$sim_start_yr:cntr_orig_params$sim_end_yr) %>% 
    # ,total_pop=rowSums(CoB_pop_dyn)
    pivot_longer(!t) %>%
    mutate(agegr=as.numeric(gsub("V","",name))) %>%
ggplot(aes(x=t,y=value/1e6)) + 
    geom_line() + facet_wrap(~agegr) +
    xlab("") + ylab("million ppl") + ggtitle(sel_eth_group) +
    theme_bw() + standard_theme

}

# PLOT age structure DATA
if (F) {
  # popul structure cntr_orig_params$agestr_data_start_yr-2020
  # in India, Pakistan, Bangladesh, Sub-Sah Afr
  bind_rows(
    popF %>% select(!country_code) %>% 
      filter(grepl("India|Pakist|Bangl|Sub-Saharan",name)) %>%
      pivot_longer(!c(name,age),names_to="year") %>% mutate(sex="F"),
    popM %>% select(!country_code) %>% 
      filter(grepl("India|Pakist|Bangl|Sub-Saharan",name)) %>%
      pivot_longer(!c(name,age),names_to="year") %>% mutate(sex="M")) %>%
    group_by(name,age,year) %>%
    summarise(value=sum(value)) %>% rowwise() %>%
    mutate(year=as.numeric(year),
           age_dec=floor(as.numeric(strsplit(split = "-|\\+",age)[[1]][1])/10),
           age_intra_cat=ceiling((as.numeric(strsplit(
             split = "-|\\+",age)[[1]][1]) %% 10)/10)+1,
           age_dec=ifelse(age_dec<8,paste0(age_dec*10,"-",(age_dec+1)*10),"80+")) %>%
    group_by(name,year) %>% mutate(prop_total=value/sum(value)) %>%
    # plot # agestr_data_start_yr_4ethn_grps 
ggplot(aes(x=year,y=100*prop_total,group=age,color=factor(age_intra_cat))) + 
    geom_line() + facet_grid(name~age_dec,scales="free_y") + 
    labs(color="5-yr age group within bracket") + # scale_y_log10() +
    xlab("") + ylab("% total") + theme_bw() + ggtitle(sel_eth_group) +
    standard_theme + theme(legend.position="top")
  # save
  ggsave("output/ODEs/time_since_immigr/pop_dynamics_4groups.png",
         width=33,height=22,units="cm")
}
