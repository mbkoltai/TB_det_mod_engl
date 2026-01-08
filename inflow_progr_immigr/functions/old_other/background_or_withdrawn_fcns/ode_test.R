# load functions (solvers)
source("inflow_progr_immigr/functions/algebr_ode_solve_fcns.R")
library(Matrix); library(nleqslv)

joint_CoB_UK_params$sigma_F=1/3
joint_CoB_UK_params$p_F=0.32
joint_CoB_UK_params$sigma_S_baseval=4e-4
joint_CoB_UK_params$sigma_S <- fcn_create_progr_vect_matr(
            l_params=joint_CoB_UK_params[c("sigma_F","sigma_S_baseval","slow_progr_expdep")],
            default_params=joint_CoB_UK_params)$sigma_S_vals
# joint_CoB_UK_params$slow_progr_expdep=0.12

# integrate algebraic solver into joint ODE-DDE solver
ll_pp <- list(
  # universal params
  t_step=1,
  t_res=4, # for CoB discrete equation
  CoB_model_type=c("ode","dde")[2],
  n_dim=joint_CoB_UK_params$n_dim,
  d_age=joint_CoB_UK_params$d_age,
  n_age=joint_CoB_UK_params$n_age,
  k_recov=joint_CoB_UK_params$k_recov,
  k_TB_death=joint_CoB_UK_params$k_TB_death,
  sim_start_yr=joint_CoB_UK_params$sim_start_yr,
  sim_end_yr=joint_CoB_UK_params$sim_end_yr,
  agestr_data_start_yr=joint_CoB_UK_params$agestr_data_start_yr,
  data_start_year=joint_CoB_UK_params$data_start_year,
  # country-INDEPENDENT fitting params
  p_F=joint_CoB_UK_params$p_F,
  sigma_S=joint_CoB_UK_params$sigma_S,
  sigma_F=joint_CoB_UK_params$sigma_F,
  # country-SPECIFIC fitting (FOI) params
  foi_init=0.09, # l_seir_params$foi_init=0.04
  # fixed CoB parameters/inputs
  # to calculate equil solution algebr.ly we need initial estimates
  # these are exp(-age*foi_init*scaling_fact) or 1-exp(-age*foi_init*scaling_fact)
  scaling_fact_initguess=c(1/2,1/4,1/10,1/8,1/6)*2,
  pop_struct_1975=l_cntr_spec_params[[l_seir_params$sel_cntr]]$CoB_pop_dyn[
    with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1,],
  contact_matr=l_cntr_spec_params[[l_seir_params$sel_cntr]]$cont_matr, 
  m_CoB_deaths_by_age=l_cntr_spec_params[[l_seir_params$sel_cntr]]$m_CoB_deaths_by_age,
  ann_births_from1950=l_cntr_spec_params[[l_seir_params$sel_cntr]]$ann_births,
  # parameters for domestic (UK) pop
  m_inflow_total_volumes=l_cntr_spec_params[[l_seir_params$sel_cntr]]$m_inflow_total_volumes,
  K_age_dom=joint_CoB_UK_params$K_age,
  K_death=l_cntr_spec_params[[l_seir_params$sel_cntr]]$K_death,
  K_emigr=l_cntr_spec_params[[l_seir_params$sel_cntr]]$K_emigr,
  # functions of fitting params
  K_progr_slow=fcn_create_progr_vect_matr(l_params = joint_CoB_UK_params,
                       default_params=joint_CoB_UK_params)$K_progr_slow,
  K_progr_fast=fcn_create_progr_vect_matr(l_params = joint_CoB_UK_params,
                       default_params = joint_CoB_UK_params)$K_progr_fast )
# create sparse matrices (summing up K_age_dom+K_death+K_emigr+K_progr_slow)
ll_pp$K_sum_slow <- Matrix(with(ll_pp,K_progr_slow+K_age_dom+K_emigr+K_death),sparse = T)
ll_pp$K_sum_fast <- Matrix(with(ll_pp,K_progr_fast+K_age_dom+K_emigr+K_death),sparse = T)
ll_pp[c("K_age_dom","K_death","K_emigr","K_progr_slow","K_progr_fast")] <- NULL

# ODE solver
if (F) {
tic(); xx_ode$ode_dde_sol <- run_joint_ode_dde_model(l_pop_params=ll_pp); toc()
}

# algebr+ODE solver
tic(); xx_ode <- run_joint_alg_dde_model(l_pop_params=ll_pp); toc()

# profiling
# tic(); xx=c(with(ll_pp,K_progr_fast+K_age_dom+K_emigr+K_death) %*% c(1:720)); toc()
# mm = Matrix::Matrix(with(ll_pp,K_progr_fast+K_age_dom+K_emigr+K_death),sparse = T)
# tic(); xx=as.numeric(mm %*% c(1:720)); toc()
# tic(); zz=c(with(ll_pp,K_progr_fast+K_age_dom+K_emigr+K_death) %*% c(1:720)); toc()


# plot algebr sol
# INITIAL GUESS
plot(xx_ode$init_guess+1,log = "y",ylim = c(1e2,max(xx_ode$init_guess)))
lines(xx_ode$alg_sol,col="blue",cex=1,type="b") # 
lines( nleqslv(x=xx_ode$init_guess, fn=algebr_CoB_ODE_static_pop,jac=NULL,
          c(l_seir_params[!names(l_seir_params) %in% "foi_init"],foi_init=ll_pp$foi_init))$x,
      col="red",cex=1/3,type="b")

# preval dynamics (x-axis=time, grouped by agegr)
bind_rows(data.frame(t=1:nrow(xx_ode$Ls_preval),xx_ode$Ls_preval,type="L_s"),
          data.frame(t=1:nrow(xx_ode$Ls_preval),xx_ode$Lf_preval,type="L_f")) %>%
  pivot_longer(!c(t,type)) %>% filter(!is.na(value)) %>%
ggplot(aes(x=t,y=value*100,group=name,color=as.numeric(factor(name)) )) + 
  facet_wrap(~type,scales="free_y") + geom_line() + 
  ylab("% popul") + theme_bw()

# x-axis=agegroup, grouped by time
bind_rows(data.frame(time=1:nrow(xx_ode$Ls_preval),xx_ode$Ls_preval,type="L_s"),
          data.frame(time=1:nrow(xx_ode$Ls_preval),xx_ode$Lf_preval,type="L_f")) %>%
  pivot_longer(!c(time,type)) %>% filter(!is.na(value) & time %% 3 == 0 ) %>%
  mutate(name=((as.numeric(gsub("X","",name))-1) %% 36)+1 ) %>%
ggplot(aes(x=name,y=value*100,group=time,color=time )) + 
  facet_wrap(~type,scales="free_y") + geom_line() + 
  ylab("% popul") + theme_bw()

# absolute numbers
data.frame(xx_ode$CoB_ode_sol[,c(1,1+1*36+(1:36))] ) %>%
  pivot_longer(!time) %>%
ggplot(aes(x=time,y=value,color=as.numeric(factor(name)),group=name)) +
  geom_line() + theme_bw() + scale_y_log10()

# param scan
l_sols <- list()
tic()
for (k_foi in 1:100) {
  ll_pp$foi_init = exp(seq.default(-4.6,-1.6,length.out = 100)[k_foi])
  # ll_pp$scaling_fact_initguess = c(1/2,1/4,1/10,1/8,1/6)
  l_sols[[k_foi]] <- run_joint_alg_dde_model(l_pop_params=ll_pp)[c("Ls_preval","Lf_preval","df_dom")]
  print(k_foi)
}
toc()

# plot Lf/Ls prevalence
lapply(1:length(l_sols), function(x)
  bind_rows(data.frame(time=1:nrow(xx_ode$Ls_preval),l_sols[[x]]$Ls_preval,type="L_s"),
            data.frame(time=1:nrow(xx_ode$Ls_preval),l_sols[[x]]$Lf_preval,type="L_f")) %>%
    pivot_longer(!c(time,type)) %>% filter(!is.na(value) & time %% 3 == 0 ) %>%
    mutate(name=((as.numeric(gsub("X","",name))-1) %% 36)+1, k_foi=x,
           foi_val=signif(exp(seq.default(-4.6,-1.6,length.out=length(l_sols))[x]),3) ) ) %>%
  bind_rows() %>%
  filter(k_foi %% 5==0 & k_foi>30) %>%
# ggplot(aes(x=name,y=value*100,group=time,color=time )) +
ggplot(aes(x=time,y=value*100,group=name,color=name )) + 
  facet_grid(type~foi_val,scales="free_y") + geom_line() +
  scale_y_continuous(expand=expansion(0.01,0)) + ylab("% popul") + theme_bw()
# save
paste0("output/inflow_progr_immigr/model_data_comp/",
       c("Lf_Ls_CoB_time_series_FoI_scan",
         "Lf_Ls_CoB_age_distrib_FoI_scan")[1],".png" ) %>% 
  ggsave(width=44,height=22,units="cm")

# plot domestic prevalence (absolute numbers!)
lapply(1:length(l_sols), function(x)
  data.frame(time=1975:2020,
             Ls=rowSums(l_sols[[x]]$df_dom[,1:720]),
             Lf=rowSums(l_sols[[x]]$df_dom[,720+1:720])) %>%
  pivot_longer(!time) %>% mutate(k_foi=x,
        foi_val=signif(exp(seq.default(-4.6,-1.6,length.out = 100)[x]),3)) ) %>%
  bind_rows() %>%
  filter(k_foi %% 5 == 0 & k_foi>30 & round(value)>0) %>%
ggplot(aes(x=time,y=value,group=name,color=name )) + 
  facet_wrap(~foi_val,scales="free_y") + geom_line() + 
  scale_y_log10() + ylab("n indiv.s (prevalence)") + theme_bw()
# save
paste0("output/inflow_progr_immigr/model_data_comp/",
       "Lf_Ls_sum_in_England.png") %>% ggsave(width=44,height=22,units="cm")

# parameters not needed in input list:
# CoB_init_cond=l_cntr_spec_params[[l_seir_params$sel_cntr]]$CoB_pop_dyn[1,],
# death_rate_1950=l_cntr_spec_params[[l_seir_params$sel_cntr]]$death_rate_1950,
# birth_rate_pre1950=l_cntr_spec_params[[l_seir_params$sel_cntr]]$birth_rate_pre1950,
# vect_foi=NA,   n_init_infect=1e3,   n_switch_yr=joint_CoB_UK_params$n_switch_yr,

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# compare `nleqslv` with `rootSolve`

# list for algebr solver
ll_alg_sol <- ll_pp[c("n_age","contact_matr","foi_init",
                            "k_recov","sigma_F","sigma_S","p_F","d_age")]
ll_alg_sol$birth_rate <- with(ll_pp,ann_births_from1950[data_start_year-agestr_data_start_yr])
ll_alg_sol$death_rate  <- with(ll_pp,c(m_CoB_deaths_by_age[data_start_year-agestr_data_start_yr,]))
ll_alg_sol$K_age = with(ll_pp,-diag(rep(1/d_age,n_age)))
ll_alg_sol$K_age[row(ll_alg_sol$K_age) == col(ll_alg_sol$K_age) + 1] <- 1/ll_alg_sol$d_age

ll_alg_sol$stat_pop_1975 <- with(ll_pp,c( -solve(ll_alg_sol$K_age + diag(-ll_alg_sol$death_rate)) %*% c(
  ll_alg_sol$birth_rate, rep(0,n_age-1)) ))

ll_alg_sol$init_guess_exp <- with(ll_pp, list(
  exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[1]), # S
  1 - exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[2]), # Ls
  rep(foi_init*scaling_fact_initguess[3],n_age), # Lf
  rep(foi_init*scaling_fact_initguess[4],n_age), # I
  1 - exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[5])) ) # R
ll_alg_sol$init_guess <- with(ll_pp,unlist( lapply(1:length(ll_alg_sol$init_guess_exp), 
                                function(x) ll_alg_sol$stat_pop_1975*ll_alg_sol$init_guess_exp[[x]]) ))
# this is the solution for stationary pop struct, but we need to re-apply it as %s to 1975 age structure
tic(); ll_alg_sol$alg_sol <- nleqslv(x=ll_alg_sol$init_guess, 
                                     fn=algebr_CoB_ODE_static_pop,jac=NULL, ll_alg_sol)$x; toc()
# rootSolve: `runsteady` -> 10-12x slower than `nleqslv`
tic(); ll_alg_sol$run_steady_sol <- runsteady(
       y = ll_alg_sol$init_guess, time = c(0,1e3),
       func = deriv_seir_CoB_ODE_static_pop,parms = ll_alg_sol)$y; toc()
# `steady`: 2x slower than `nleqslv`
tic(); ll_alg_sol$steady_sol <- steady(
  y = ll_alg_sol$init_guess, 
  func = deriv_seir_CoB_ODE_static_pop,parms=ll_alg_sol)$y; toc()
# plot (they shld be identical)
plot(ll_alg_sol$steady_sol); lines(ll_alg_sol$alg_sol,col="red",type="b",cex=1/2)
lines(ll_alg_sol$run_steady_sol,col="blue")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# INDIVIDUAL SOLVERS

# params
l_seir_params <- list(sel_cntr=names(l_cntr_spec_params)[4],
            start_yr_ind=with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1)
# create param list
l_seir_params <- c(l_seir_params,with(joint_CoB_UK_params, 
  list(n_age=n_age,d_age=d_age,foi_init=0.04, 
       sigma_F=1/3,
       sigma_S=4e-4*exp(((1:joint_CoB_UK_params$n_age)-1)*0.11),
       p_F=0.32,
       k_recov=k_recov,
       death_rate=l_cntr_spec_params[[l_seir_params$sel_cntr]]$m_CoB_deaths_by_age[
         with(joint_CoB_UK_params,data_start_year-agestr_data_start_yr),],
       birth_rate=l_cntr_spec_params[[l_seir_params$sel_cntr]]$ann_births[
         with(joint_CoB_UK_params,data_start_year-agestr_data_start_yr)],
       contact_matr=l_cntr_spec_params[[l_seir_params$sel_cntr]]$cont_matr,
       # initial cond in 1975
       init_cond=with(l_seir_params,l_cntr_spec_params[[sel_cntr]]$CoB_pop_dyn[start_yr_ind,]) )) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# population data
# 1881:2020 (simulated)
plot(1881:2020, with(l_cntr_spec_params[[l_seir_params$sel_cntr]],rowSums(CoB_pop_dyn))/1e6,
     ylab="pop size (millions)",type = "b")
# 1950:2020 ( every 5 year)
lines(seq.default(1950,2020,by=5), with(l_cntr_spec_params[[l_seir_params$sel_cntr]], CoB_pop_age_struct %>% 
      group_by(year) %>% summarise(value=sum(value)))$value/1e3, col="blue",type="b")
# values in 1975
round(l_cntr_spec_params[[l_seir_params$sel_cntr]]$CoB_pop_dyn[with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1,])

# 0.1-0.2s for 500y simul -> 1/3000 sec per yr of simul
tic()
l_seir_params$ode_sol <- ode(y=c(l_seir_params$init_cond-1e3,
                   unlist(lapply(c(0,0,1e3,0),rep,l_seir_params$n_age)) ),
               times=1:500, func=deriv_seir_CoB_ODE_static_pop,
               parms=l_seir_params )
toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# reshape to dataframe with varnames etc
l_seir_params$df_ode_sol <- data.frame(l_seir_params$ode_sol) %>% pivot_longer(!time) %>%
  mutate(vartype=c("S","Ls","Lf","I","R")[
    ceiling(as.numeric(gsub("X","",name))/joint_CoB_UK_params$n_age)],
    age=as.numeric(gsub("X","",name))-
      (ceiling(as.numeric(gsub("X","",name))/joint_CoB_UK_params$n_age)-1
       )*joint_CoB_UK_params$n_age) %>% rename(x_name=name) %>%
  relocate(value,.after=last_col()) %>%
  group_by(time,age) %>%
  mutate(pop_size_agegr=sum(value)) %>% # ,prop_pop=value/pop_size_agegr
    pivot_longer(cols=c(pop_size_agegr,value)) %>%
  mutate(vartype=ifelse(name %in% "pop_size_agegr",name,vartype)) %>%
  select(!c(x_name,name)) %>% unique() %>%
  mutate(vartype=factor(vartype,
        levels=c("S","Ls","Lf","I","R","pop_size_agegr"))) %>%
  group_by(time,age) %>% 
  mutate(prop_pop=value/value[grepl("pop_size",vartype)]) 

# PLOT absolute numbers
l_seir_params$df_ode_sol %>%
ggplot(aes(x=time,y=value/1e6,group=age,color=age)) + 
  facet_wrap(~vartype,scales = "free_y") + geom_line() + theme_bw()
# % of agegroup pop size
l_seir_params$df_ode_sol %>% filter(vartype %in% "S") %>%
ggplot(aes(x=time,y=(1-prop_pop)*100,group=age,color=age)) + 
  ylab("attack rate") + # facet_wrap(~vartype,scales = "free_y") + 
  geom_line() + theme_bw()
# 
# age-specif attack rate at last timepoint
l_seir_params$final_attack_rate <- 1-with(l_seir_params$df_ode_sol,prop_pop[vartype %in% "S" & time==max(time)])
plot(x=((1:joint_CoB_UK_params$n_age)-1)*2.5,
     y=100*l_seir_params$final_attack_rate, type="b",xlab="age",ylab="attack rate")
# S
plot(x=with(l_seir_params$df_ode_sol,prop_pop[vartype %in% "S" & time==max(time)]), 
     type="b",xlab="age",ylab="% S",ylim=c(0.4,1))
lines(exp(-((1:joint_CoB_UK_params$n_age)-1)*l_seir_params$foi_init/2),col="red",type="l")
# Ls
plot(x=with(l_seir_params$df_ode_sol,prop_pop[vartype %in% "Ls" & time==max(time)]), 
     type="b",xlab="age",ylab="% Ls",ylim = c(0,0.3))
lines( (1-exp(-((1:joint_CoB_UK_params$n_age)-1)*l_seir_params$foi_init/4)),col="red",type="l")
# Lf
plot(x=with(l_seir_params$df_ode_sol,prop_pop[vartype %in% "Lf" & time==max(time)]),
     type="b",xlab="age",ylab="% Lf",ylim=c(0,2/100))
lines(rep(l_seir_params$foi_init/10,36),col="red",type="l")
# I
plot(x=with(l_seir_params$df_ode_sol,prop_pop[vartype %in% "I" & time==max(time)]),
     type="b",xlab="age",ylab="% I",ylim=c(0,3/100))
lines(rep(l_seir_params$foi_init/8,36),col="red",type="l")
# R
plot(x=with(l_seir_params$df_ode_sol,prop_pop[vartype %in% "R" & time==max(time)]), 
     type="b",xlab="age",ylab="% R",ylim = c(0,0.25))
lines((1-exp(-((1:joint_CoB_UK_params$n_age)-1)*7/1e3)),col="red",type="l")

# total attack rate
with(l_seir_params$df_ode_sol,
     sum(value[vartype %in% c("Ls","Lf","I","R") & time==max(time)])/
       sum(value[vartype %in% c("pop_size_agegr") & time==max(time)]))
# dyn of total pop
plot( (data.frame(l_seir_params$ode_sol) %>% pivot_longer(!time) %>%
  group_by(time) %>% summarise(value=sum(value)))$value/1e6,ylab="popul size (mil)",cex=1/3,type="b")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ALGEBRAIC SOLVER

l_seir_params$K_age = -diag(rep(1/l_seir_params$d_age,l_seir_params$n_age))
l_seir_params$K_age[row(l_seir_params$K_age) == col(l_seir_params$K_age) + 1] <- 1/l_seir_params$d_age
l_seir_params$stat_pop_size = with(l_seir_params,
                  c(-solve(K_age + diag(-death_rate)) %*% c(birth_rate, rep(0,n_age-1))))
# initial guess (S,Ls,Lf,I,R)
l_seir_params$init_guess_exp <- with(joint_CoB_UK_params, list(
  exp(-((1:n_age)-1)*l_seir_params$foi_init/2),
  (1-exp(-((1:n_age)-1)*l_seir_params$foi_init/4)),
  rep(l_seir_params$foi_init/10,n_age),
  rep(l_seir_params$foi_init/8,n_age),
  (1-exp(-((1:n_age)-1)*7/1e3))) )
# 
# l_seir_params$init_guess_coeffs <- c(1,1,0,0,1)
# l_seir_params$n_age <- joint_CoB_UK_params$n_age
l_seir_params$init_guess <- unlist( with(l_seir_params,lapply(1:length(init_guess_exp), function(x)
  stat_pop_size*init_guess_exp[[x]]) ))

# solve algebraically: ~0.02 sec
tic()
l_seir_params$x_sol_alg <- nleqslv(x=l_seir_params$init_guess, 
                     fn=algebr_CoB_ODE_static_pop,
                     jac=NULL, l_seir_params)
toc()

# PLOT solution: absolute numbers
plot(l_seir_params$x_sol_alg$x,log="y",xlab="S,Ls,Lf,I,R (Age=1:36)",ylab="stationary sol")
lines(l_seir_params$ode_sol[nrow(l_seir_params$ode_sol),-1],col="red")
lines(l_seir_params$init_guess,col="blue")
# plot % of age group
plot(100*l_seir_params$x_sol_alg$x/rep(l_seir_params$stat_pop_size,5),log="y",ylab="% popul")

# plot popul size (stationary): ODE vs algebr sol
plot( with(l_seir_params,
  df_ode_sol[df_ode_sol$time==max(df_ode_sol$time) & grepl("pop_size",df_ode_sol$vartype),]$value)/1e6,
     type="b",ylab="popul size (million)")
lines(l_seir_params$stat_pop_size/1e6,col="blue")

# plot popul size (initial vs stationary)
plot(l_seir_params$init_cond/1e6,type="b",ylab="popul size (million)")
lines(l_seir_params$stat_pop_size/1e6,col="blue")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# death rates to get a stationary age distrib
l_seir_params$k_death_stat = with(l_seir_params,( c(birth_rate,
            rep(0,joint_CoB_UK_params$n_age-1)) + K_age %*% init_cond) / init_cond )
# check if stationary
round( with(l_seir_params, c(birth_rate,rep(0,joint_CoB_UK_params$n_age-1)) + 
                           c( (K_age - diag(c(k_death_stat))) %*% init_cond)), 6)

# compare death rates (BLACK is stationary)
plot(2.5*(1:l_seir_params$n_age),l_seir_params$k_death_stat,
     type="b",xlab="age",ylab="annual death rate",ylim=c(0,0.55))
lines(2.5*(1:l_seir_params$n_age),l_seir_params$death_rate,col="red",type = "b")

# re-solve with stat. death rates (conserving 1975 popul structure)
ll <- l_seir_params; ll$death_rate <- c(l_seir_params$k_death_stat)
tic()
l_seir_params$x_sol_alg_stat_pop <- nleqslv(x=l_seir_params$init_guess, 
                                   fn=algebr_CoB_ODE_static_pop,
                                   jac=NULL, ll)
toc()

# PLOT solution: absolute numbers
plot(l_seir_params$x_sol_alg_stat_pop$x,log="y",xlab="S,Ls,Lf,I,R (Age=1:36)",ylab="stationary sol")
# lines(l_seir_params$ode_sol[nrow(l_seir_params$ode_sol),-1],col="red")
lines(l_seir_params$init_guess,col="blue")

# % of popul
# stabilised (by having 'stationary' death rates)
plot(l_seir_params$x_sol_alg_stat_pop$x/rep(l_seir_params$init_cond,5),
     log="y",xlab="S,Ls,Lf,I,R % of agegroup",ylab="stationary sol")
# with evolving popul
lines(l_seir_params$x_sol_alg$x/rep(l_seir_params$stat_pop_size,5),col="blue",type="p",cex=1/2)

# ratio
plot( (l_seir_params$x_sol_alg_stat_pop$x/rep(l_seir_params$init_cond,5))/(
       l_seir_params$x_sol_alg$x/rep(l_seir_params$stat_pop_size,5)),ylim=c(0.8,1.1), ylab="ratio")
#
View( data.frame(age_gr=rep(1:36,5),
                 stab_pop=(l_seir_params$x_sol_alg_stat_pop$x/rep(l_seir_params$init_cond,5)),
                 dyn_pop=(l_seir_params$x_sol_alg$x/rep(l_seir_params$stat_pop_size,5))) %>%
           mutate(perc_diff=round(100*(stab_pop-dyn_pop),1)) )
# differences are in the range of 0 to 4% (as % of age group)
# so it seems it's not v important to stab the age struct

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# convert one-step to multi-chain model
# plot( l_seir_params$init_guess, ylab="stationary sol",log="y",ylim = c(1e3,1e8))
# lines(l_seir_params$ode_sol[nrow(l_seir_params$ode_sol),-1],col="red")

# two steps
# with( list(c1=1,k1=2,k2=13,t=seq.default(0,10,by=1/10)), plot(t,
#       c1*(1-(k2*exp(-k1*t)-k1*exp(-k2*t)) / (k2-k1)), type = "b",ylab = "x3(t)") )
# # altern sol
# # with( list(c1=1,k1=1,k2=20,t=seq.default(0,10,by=1/10)), lines(t,
# #       (c1*(k1*(-exp(-k2*t)) + k2*(exp(-k1*t) - 1) + k1))/(k1 - k2), type = "l") )
# # one step
# with( list(c1=1,k1=1/(1/2 + 1/13),t=seq.default(0,10,by=1/10)), 
#       lines(t, c1*(1-exp(-k1*t)),col="red" ))
