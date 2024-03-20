# country of origin model only


# age structure
if (F) {
  # popul structure 1950-2020 in India, Pakistan, Bangladesh, Sub-Sah Afr
  pop_agestruct_since1950_4ethn_grps <- bind_rows(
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
    group_by(name,year) %>% mutate(prop_total=value/sum(value)) 
  # plot
  pop_agestruct_since1950_4ethn_grps %>%
    ggplot(aes(x=year,y=100*prop_total,group=age,color=factor(age_intra_cat))) + 
    geom_line() + facet_grid(name~age_dec,scales="free_y") + 
    labs(color="5-yr age group within bracket") + # scale_y_log10() +
    xlab("") + ylab("% total") + theme_bw() + 
    standard_theme + theme(legend.position="top")
  # save
  ggsave("output/ODEs/time_since_immigr/pop_dynamics_4groups.png",
         width=33,height=22,units="cm")
}

# popul before 1950
# birth rate before 1950: per 1000 pop rate
india_crude_birth_rate_hist <- read_csv(
  "data/demogr_migration_data/india_crude_birth_rate_historical.csv")
# hist popul
india_historical_popul <- "data/demogr_migration_data/india_historical_popul.csv" %>% 
  read_csv() %>% filter(year >= min(india_crude_birth_rate_hist$year) & year<1950) %>%
  mutate(pop_n=popul_million*1e6)


# what would be stationary distrib at 1950 birth+death rate?
# ageing matrix
K_age_CoB <- matrix(0,joint_CoB_UK_params$n_age,joint_CoB_UK_params$n_age)
diag(K_age_CoB) <- (-1/joint_CoB_UK_params$age_resol); diag(K_age_CoB)[joint_CoB_UK_params$n_age] <- 0
for (k in 1:joint_CoB_UK_params$n_age) {K_age_CoB[k,k-1] <- 1/joint_CoB_UK_params$age_resol}
# birth vector (from 1950)
births_approx <- approx(x=india_crude_birth_rate_hist$year,
                        y=india_crude_birth_rate_hist$births_per_1000pop/1e3,
                        xout=min(india_crude_birth_rate_hist$year):max(india_crude_birth_rate_hist$year))
cntr_orig_params$ann_births <- births_approx$y[births_approx$x>=1950]*(
  1e3*rowSums(cntr_orig_params$m_india_agestruct))
# infer death rates to get stationary age structure
v_death_stat <- (c(joint_CoB_UK_params$ann_births[1],rep(0,joint_CoB_UK_params$n_age-1)) + 
                   K_age_CoB %*% (cntr_orig_params$m_india_agestruct[1,]*1e3) )/(
                     cntr_orig_params$m_india_agestruct[1,]*1e3)

# lets try having the same age struct as %s but starting from 1980 absolute value
if (F) {
  back_calc_pop = matrix(0,nrow=length(1880:1949), ncol=joint_CoB_UK_params$n_age)
  back_calc_pop[1,] = india_historical_popul$pop_n[1]*(cntr_orig_params$m_india_agestruct[1,]/
            sum(cntr_orig_params$m_india_agestruct[1,]))
  for (k_yr in ((1882:1950)-1880)) {
    birth_scale <- ifelse(k_yr<50,1.1,ifelse(k_yr<63,1.2,1.33))
    dx_dt <- (K_age_CoB-diag(c(v_death_stat))) %*% back_calc_pop[k_yr-1,]  + 
      c((india_historical_popul$pop_n*births_approx$y[
        births_approx$x %in% 1881:1950])[k_yr]*birth_scale,rep(0,joint_CoB_UK_params$n_age-1) )
    back_calc_pop[k_yr,] = back_calc_pop[k_yr-1,] + dx_dt
  }

# plot
data.frame(time=1880:1949,back_calc_pop/1e6) %>% # /rowSums(back_calc_pop)
    pivot_longer(!time) %>% mutate(name=as.numeric(gsub("X","",name))*2.5) %>%
ggplot(aes(x=time,y=value)) + facet_wrap(~name,scales="free_y") +
    geom_line() + 
    geom_point(data=data.frame(time=1950,name=2.5*(1:36),
                               value=cntr_orig_params$m_india_agestruct[1,]/1e3)) + 
    geom_point(data=data.frame(time=1950,name=2.5*(1:36),value=1),color=NA) +
    ylab("million ppl") + scale_y_continuous(limits=c(0,NA)) + theme_bw()  
}

# before 1950 we have no death rates, 
# we use the rates to result in 1950
cntr_orig_params$sim_start_yr <- 1881
cntr_orig_params$agestr_data_start_yr <- 1950
cntr_orig_params$n_switch_yr <- cntr_orig_params$agestr_data_start_yr - 
  cntr_orig_params$sim_start_yr
cntr_orig_params$death_rate_1950 <- c(v_death_stat)
cntr_orig_params$birth_rate_pre1950 <- india_historical_popul$pop_n*births_approx$y[
  births_approx$x %in% 1881:1950]

# create matrix
CoB_pop_dyn <- matrix(0,nrow=length(1881:2020),ncol=joint_CoB_UK_params$n_age) 
# initial conditions
CoB_pop_dyn[1,] <- india_historical_popul$pop_n[india_historical_popul$year %in% 1881]*(
  cntr_orig_params$m_india_agestruct[1,]/sum( cntr_orig_params$m_india_agestruct[1,]))
# calculate dynamics
for (t_k in 2:nrow(CoB_pop_dyn)) {
  CoB_pop_dyn[t_k,] <- CoB_pop_dyn[t_k-1,] + deriv_pop_struct(time=t_k,
              state_vars=CoB_pop_dyn[t_k-1,], pop_params=cntr_orig_params)
}

# plot
if (F) {
bind_rows(data.frame(
    cntr_orig_params$m_india_agestruct/1e3,
    year=1949+(1:nrow(cntr_orig_params$m_india_agestruct)),type="data"),
    data.frame(CoB_pop_dyn/1e6,year=1880+(1:nrow(CoB_pop_dyn)),type="model")) %>%
    pivot_longer(!c(year,type),names_to = "agegroup") %>%
    mutate(agegroup=2.5*as.numeric(gsub("X","",agegroup))) %>%
ggplot(aes(x=year,y=value,color=type,group=type)) +
    geom_point(aes(size=ifelse(type %in% "data",1/30,NA)),shape=21,show.legend = F) +  
    geom_line(aes(linewidth=ifelse(type %in% "data",NA,1/30)),show.legend = F) + 
    scale_size_continuous(range = c(0,1)) + scale_linewidth_continuous(range = c(0,1)) +
    facet_wrap(~agegroup,scales="free_y") + xlab("") + ylab("million") +
    theme_bw() + standard_theme + theme(strip.text=element_text(size=9),
          axis.text.x=element_text(size=12),axis.text.y=element_text(size=10))
  # save
  ggsave("output/ODEs/time_since_immigr/india_domestic/age_struct_model_data.png",
         width=33,height=16,units="cm") 
}

# with contact structure
time_step <- 1/12
# t_max <- nrow(CoB_pop_dyn)*(1/time_step)
# order of state variables: S, Ls, Lf, I
# cntr_orig_params$model_type <- c("ode","dde")[2]
# cntr_orig_params$m_CoB_pop_dyn <- CoB_pop_dyn
CoB_inf_dyn <- matrix(0,nrow=nrow(CoB_pop_dyn)*(1/time_step),
                      ncol=cntr_orig_params$n_age*4)
# initial condition
for (k in 1:(1/time_step)) {
  CoB_inf_dyn[k,1:cntr_orig_params$n_age] <- round(CoB_pop_dyn[1,])
  CoB_inf_dyn[k,(1:cntr_orig_params$n_age) +
                 3*cntr_orig_params$n_age] <- 1e3
  }
# SIMUL
tic()
for (t_k in ((1/time_step)+1):nrow(CoB_inf_dyn) ) {
  t_val <- floor(t_k/(1/time_step))
  CoB_inf_dyn[t_k,] <- CoB_inf_dyn[t_k-1,] + time_step*deriv_fast_slow_latent_contacts_extFoI(
    time=t_val,state_vars=CoB_inf_dyn[t_k-1,],
    pop_params=c(cntr_orig_params, list(m_pop_dyn=CoB_pop_dyn,model_type="dde")),
    C_M=cont_matr) }
toc()

# popul norm
cntr_orig_latents_pop_norm <- left_join(
  CoB_inf_dyn %>% as.data.frame() %>% 
    filter(row_number() %% (1/time_step)==1) %>%
    mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),
           var_name=c("S","L_s","L_f","I")[ceiling(agegroup/joint_CoB_UK_params$n_age)],
           agegroup=agegroup-(ceiling(agegroup/joint_CoB_UK_params$n_age)-1
           )*joint_CoB_UK_params$n_age),
  CoB_pop_dyn %>%
    as.data.frame() %>% mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup",values_to="pop") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),pop=pop) ) %>%
  mutate(perc_pop=value/pop,perc_pop=ifelse(perc_pop>1,NA,perc_pop))

# prevalence dynamics
if (F) {
  # in abs numbers
  cntr_orig_latents_pop_norm %>%
ggplot(aes(x=time,y=value/1e6,group=agegroup,color=as.numeric(agegroup))) + 
    geom_line() + facet_wrap(~var_name,scales="free_y") + 
    xlab("") + ylab("million") + theme_bw() + standard_theme
  # save
  ggsave("output/ODEs/time_since_immigr/india_domestic/prevalence_dynamics_dde.png",
         width=33,height=16,units="cm") 
  
  # as % of popul
  cntr_orig_latents_pop_norm %>%
    ggplot(aes(x=time,y=100*perc_pop,group=agegroup,color=agegroup)) + geom_line() +
    facet_wrap(~var_name,scales="free_y") + ylab("% popul") + xlab("") +
    theme_bw() + standard_theme
  # save
  ggsave("output/ODEs/time_since_immigr/india_domestic/prevalence_dde_test.png",
         width=33,height=16,units="cm") 
}
