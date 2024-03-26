pop_params <- list(n_age=36,d_age=2.5,t_max=70,
                   alpha_age=1/2, # alpha_time=1/6,
                   p_F=0.4,sigma_F=1/10,sigma_S_val=1/100,
                   m_india_agestruct=matr_india_agestruct,
                   m_india_deaths_by_age=matr_india_deaths_by_age,
                   vect_foi=v_foi/v_foi[1],foi_init=1/25,
                   prograte_turnpoint=62.5/2.5,prograte_exp=1/3)
#
slow_prograte_age_dep=T
if (slow_prograte_age_dep) {
  pop_params$sigma_S <- rep(pop_params$sigma_S_val,params$n_age)
  pop_params$sigma_S[with(pop_params,prograte_turnpoint:n_age)] <- with(
    pop_params, sigma_S_val*exp(prograte_exp*((prograte_turnpoint:n_age)-prograte_turnpoint)))
} else { pop_params$sigma_S <- sigma_S_val }
# plot(pop_params$sigma_S,type = "b",ylim=c(0,max(pop_params$sigma_S)*1.1))

# constant FoI&pop to get initial distrib
init_dde_sol <- matrix(0,nrow = 201,ncol=pop_params$n_age*2)
tic()
for (t_k in 2:201) {
  init_dde_sol[t_k,] <- init_dde_sol[t_k-1,] + deriv_fast_slow_latent_exp_FoI(
    time=1,state_vars=init_dde_sol[t_k-1,], pop_params=pop_params)  }
toc()

# convert to datafr, add pop sizes
init_equil <- left_join(
  init_dde_sol %>% data.frame() %>% 
    mutate(time=0:(nrow(init_dde_sol)-1)) %>% pivot_longer(!time) %>% 
    mutate(age_num=as.numeric(gsub("X","",name)) %% pop_params$n_age,
           age_num=ifelse(age_num==0,pop_params$n_age,age_num),
           L_type=ifelse(ceiling(as.numeric(gsub("X","",name))/pop_params$n_age)==1,"L_s","L_f"),
           age=paste0("[",(age_num-1)*pop_params$d_age,",",age_num*pop_params$d_age,")"),
           age=factor(age,levels=unique(age)),year=time+1950) %>%
    relocate(year,.after=time) %>% relocate(c(L_type,value),.after=age),
  data.frame(age_num=rep(1:pop_params$n_age,2),
             pop=rep(matr_india_agestruct[1,],2),
             L_type=unlist(lapply(c("L_s","L_f"), function(x) rep(x,pop_params$n_age))) ),
  by=c("age_num","L_type")) %>%
  mutate(rate_per_cap=value/pop)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# with time-varying FoI
# rate of decline for FoI (FoI(t) = exp(-(pop_params$alpha_time)*t/70) )
# pop_params$alpha_time=1/3
# as init value we use the equil distrib from previous simul (`init_equil`)
dde_sol_Ls_Lf <- matrix(0,nrow=71,ncol=pop_params$n_age*2)
dde_sol_Ls_Lf[1,] <- init_dde_sol[nrow(init_dde_sol),]
tic()
for (t_k in 2:71) {
  dde_sol_Ls_Lf[t_k,] <- dde_sol_Ls_Lf[t_k-1,] + deriv_fast_slow_latent_exp_FoI(
    time=t_k,state_vars=dde_sol_Ls_Lf[t_k-1,], pop_params=pop_params)  }
toc()


sol_latent_fast_slow_decl_foi <- left_join(
  dde_sol_Ls_Lf %>% data.frame() %>% mutate(time=0:70) %>% pivot_longer(!time) %>% 
    mutate(
      age_num=as.numeric(gsub("X","",name)) %% pop_params$n_age,
      age_num=ifelse(age_num==0,pop_params$n_age,age_num),
      L_type=ifelse(ceiling(as.numeric(gsub("X","",name))/pop_params$n_age)==1,"L_s","L_f"),
      age=paste0("[",(age_num-1)*pop_params$d_age,",",age_num*pop_params$d_age,")")) %>%
    mutate(age=factor(age,levels=unique(age)),year=time+1950) %>%
    relocate(year,.after=time) %>% relocate(c(L_type,value),.after = age),
  data.frame(year=1950:2020,matr_india_agestruct) %>% 
    pivot_longer(!year,values_to = "pop") %>%
    mutate(age_num=as.numeric(gsub("X","",name))) %>% select(!name) )  %>%
  mutate(rate_per_cap=value/pop)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
source("ODEs/inflow_progr_immigr/construc_param_list.R")
# plot()
# source forcing functions to have correct latent inflows
source("ODEs/inflow_progr_immigr/params_forcing_functions.R")

# SOLVE system
# ncol = n_age*n_t_since_imm
solution_age_tfrom_imm <- matrix(0,ncol=params$n_dim*2,nrow=params$max_t)
# set initial condition
# we (initially) assume that in starting yr (1975) 
# prevalence of L_s, L_f same as in cntr of orig
if (F) {
  solution_age_tfrom_imm[1,c(1:params$n_age,1:params$n_age+params$n_dim)] <- unlist(
    lapply(c("L_s","L_f"), function(x) pop_dyn[1,1:params$n_age]*(
      sol_latent_fast_slow_decl_foi %>% filter(year==1975 & L_type %in% x))$rate_per_cap ))
}
# barplot(solution_age_tfrom_imm[1,c(1:params$n_age,1:params$n_age+params$n_dim)])
# ~0.5 sec
tic()
for (t_val in 2:params$max_t) {
  solution_age_tfrom_imm[t_val,] <- solution_age_tfrom_imm[t_val-1,] + 
    latents_age_timefromimmigr_deriv(time=t_val,state_vars=solution_age_tfrom_imm[t_val-1,],
                                     parms=params)
}
toc() 

# dataframe of prevalence dynamics
incid_age_tfrom_imm <- solution_age_tfrom_imm %>% # 
  data.frame() %>% mutate(time=0:(nrow(solution_age_tfrom_imm)-1)) %>%
  pivot_longer(!time) %>% 
  mutate(var_num=as.numeric(gsub("X","",name)) - 
           ifelse(as.numeric(gsub("X","",name))<=params$n_dim,0,1)*params$n_dim,
         n_t_imm=ceiling(var_num/(params$n_age))*age_resol,
         agegroup=var_num %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5),
         L_type=ifelse(as.numeric(gsub("X","",name))<=params$n_dim,"L_s","L_f"),
         value=ifelse(as.numeric(gsub("X","",name))<=params$n_dim,
                      value*pop_params$sigma_S[agegroup],value*pop_params$sigma_F)) %>%
  relocate(value,.after=last_col() ) %>%
  group_by(time,n_t_5yr,age_5yr,L_type) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=ifelse(age_5yr>=max_agelim/5,"85+",age),
         age=factor(age,levels=unique(age))) 
# inspect
# preval_age_tfrom_imm %>% select(!c(agegroup,name,var_num)) %>% pivot_wider(names_from=age)


# PLOT modelled per capita incidence
left_join(incid_age_tfrom_imm,
          pop_age_tfrom_imm %>% rename(pop=value)) %>%
  mutate(year=time+params$data_start_year) %>% # rate=1e5*value/pop
  relocate(year,.after=time) %>%
  filter(year %in% c(2010:2012,2017:2018)) %>%
  pivot_wider(names_from=L_type) %>% # rate=1e5*value/pop
  relocate(year,.after=time) %>%
  mutate(L_t=L_s+L_f) %>% 
  pivot_longer(cols=c(L_s,L_f,L_t),names_to="L_type") %>%
  group_by(age,year,L_type) %>%
  summarise(value=sum(value),pop=sum(pop)) %>%
  mutate(rate_per_pop=1e5*value/pop,
         pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>%
  ggplot(aes(x=age,y=rate_per_pop,group=interaction(year,L_type),color=factor(L_type))) + 
  facet_grid(~pop_data) + # L_type
  geom_line() + geom_point(shape=21) + 
  # scale_y_log10() + # scale_y_continuous(limits=c(0,NA),expand=expansion(0.01,0)) + 
  scale_color_manual(values = c("blue","red","black")) +
  ggtitle("India TB case rates: modelled, 2011 & 2018/19") +
  xlab("") + ylab("cases per 100k pop") + labs(color="",linetype="") + 
  theme_bw() + standard_theme + theme(legend.position="top")
if (F) {
  # save
  ggsave(paste0(folder_path,"annualcases_byage_agedep_progr_model.png"),
         width=44,height=22,units="cm")
}

# check population dynamics against ONS
# View(pop_age_tfrom_imm)

# per capita rates (modelled)
df_modelled_rates <- left_join(incid_age_tfrom_imm,
                               pop_age_tfrom_imm %>% rename(pop=value)) %>%
  filter(age_5yr>2) %>%
  mutate(year=time+params$data_start_year) %>% # rate=1e5*value/pop
  relocate(year,.before=time) %>%
  filter(year %in% c(2011,2018)) %>%
  group_by(age,year) %>%
  summarise(value=sum(value),population=sum(pop[L_type %in% "L_s"])) %>%
  mutate(rate_per_pop=1e5*value/population,source="model",
         pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) 

# generate plot (modelled vs data)
df_modelled_rates %>%
  rename(`rate/100k`=rate_per_pop,`number of cases`=value) %>%
  pivot_longer(c(`rate/100k`,`number of cases`,population),names_to="vartype") %>%
  mutate(vartype=factor(vartype,levels=c("rate/100k","number of cases","population")),
         plot_name=paste0(vartype," (",pop_data,")")) %>%
  ggplot(aes(x=age,y=value,group=year,color=source)) + # ,color=factor(year)
  # facet_grid(vartype~pop_data,scales="free_y") + # L_type
  facet_wrap(~plot_name,nrow=3,scales="free_y") +
  geom_line() + geom_point(size=2) +
  geom_line(data=ets_input,alpha=1/3) + geom_point(data=ets_input,shape=21,size=3) +
  scale_y_continuous(limits=c(0,NA),expand=expansion(0.01,0)) + # scale_y_log10() + # 
  ggtitle("India TB case rates: ETS data vs model, 2011 & 2018/19") +
  scale_color_manual(values = c("black","red")) +
  xlab("") + ylab("") + labs(color="",linetype="") + 
  theme_bw() + standard_theme # + theme(legend.position="top")
