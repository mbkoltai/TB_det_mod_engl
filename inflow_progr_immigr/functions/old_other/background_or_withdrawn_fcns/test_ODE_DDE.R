all_params_mcmc$sigma_F
diag(joint_CoB_UK_params$K_progr_fast) = (-rep(0.3,joint_CoB_UK_params$n_dim))
all_params_mcmc$foi_init=0.2
all_params_mcmc$foi_exp_last_yrs
all_params_mcmc$vect_foi[-(1:65)] = all_params_mcmc$vect_foi[length(all_params_mcmc$vect_foi)-7]

joint_dde_sol <- run_joint_model(
  t_min=1+(1/joint_CoB_UK_params$time_step),
  t_max_val=with(cntr_orig_params,
                 length(sim_end_yr:sim_start_yr))/joint_CoB_UK_params$time_step,
  joint_params=joint_CoB_UK_params,
  orig_cntr_params=all_params_mcmc,
  cntr_orig_pop_dyn=CoB_pop_dyn,
  contact_matr=cont_matr,
  n_init_infect = 1e3)

# View(round(joint_dde_sol/1e3,1))

fcn_CoB_prevalence_plot(joint_sol=joint_dde_sol,plot_type=c("stat","dyn")[2],
                        cob_params=cntr_orig_params,
                        cob_matr_pop_dyn=CoB_pop_dyn,
                        joint_params=joint_CoB_UK_params,
                        val_abline=20,var_name=c("Ls","Lf","I")[1],
                        sel_eth=sel_eth_group,
                        plot_theme=standard_theme)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# is birth data contin?
plot(1881:1949,c(cntr_orig_params$birth_rate_pre1950)/1e6, 
     xlim=c(1881,2020),ylim=c(0,max(cntr_orig_params$ann_births)/1e6))
lines(1950:2020,c(cntr_orig_params$ann_births)/1e6,col="blue",cex=1/3,type="b")
# death data?
plot(cntr_orig_params$death_rate_1950,log="y",type="b",ylim=c(1/300,0.73))
lines(cntr_orig_params$m_CoB_deaths_by_age[1,],col="red",type="b")

# run at single point
deriv_seir_CoB_ODE(time=72,
    state_vars = c(round(CoB_pop_dyn[1,])-1e3,
                    rep(0,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age),
                    rep(1e3,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age)),
    parms=list(n_age=cntr_orig_params$n_age, d_age=cntr_orig_params$d_age,
                foi_init=1/10, vect_foi=cntr_orig_params$vect_foi,
                n_switch_yr=cntr_orig_params$n_switch_yr,
                sigma_F=cntr_orig_params$sigma_F,
                sigma_S=cntr_orig_params$sigma_S,p_F=cntr_orig_params$p_F,
                k_recov=cntr_orig_params$k_recov,k_TB_death=cntr_orig_params$k_TB_death,
                m_death_rates=rbind(
                        with(cntr_orig_params,matrix(rep(death_rate_1950,n_switch_yr),ncol=n_age,byrow=T)),
                        cntr_orig_params$m_CoB_deaths_by_age),
                birth_rate=c(cntr_orig_params$birth_rate_pre1950,cntr_orig_params$ann_births),
                      C_M=cont_matr)) %>% unlist() %>% round

# Solve the ODE system
tic()
sol_ode <- ode(y=c(round(CoB_pop_dyn[1,])-1e3,
                    rep(0,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age),
                    rep(1e3,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age)),
              times=1:139, func=deriv_seir_CoB_ODE, 
              parms=list(n_age=cntr_orig_params$n_age, d_age=cntr_orig_params$d_age,
                         foi_init=1/10, vect_foi=cntr_orig_params$vect_foi,
                         n_switch_yr=cntr_orig_params$n_switch_yr, 
                         p_F=cntr_orig_params$p_F, 
                         sigma_F=cntr_orig_params$sigma_F,
                         sigma_S=cntr_orig_params$sigma_S, 
                         k_recov=cntr_orig_params$k_recov,
                         k_TB_death=c(0,1/5)[1],
                         m_death_rates=rbind( with(cntr_orig_params,
                           matrix(rep(death_rate_1950,n_switch_yr),ncol=n_age,byrow=T)),
                           cntr_orig_params$m_CoB_deaths_by_age),
                         birth_rate=c(cntr_orig_params$birth_rate_pre1950,cntr_orig_params$ann_births),
                         C_M=cont_matr) )
toc()

# plot dynam
bind_rows(lapply(0:3, function(x) 
  data.frame(time=1:nrow(sol_ode), varname=c("S","Ls","Lf","I")[x+1], 
             sol_ode[,1+(1:cntr_orig_params$n_age)+x*cntr_orig_params$n_age]) %>% 
  pivot_longer(!c(time,varname),names_to = "agegroup") ) ) %>%
  mutate(agegroup=1+((as.numeric(gsub("X","",agegroup))-1) %% cntr_orig_params$n_age) ) %>%
ggplot(aes(x=time,y=(1+value)/1e6,group=agegroup,color=agegroup)) + 
  facet_wrap(~varname,scales="free_y") + geom_line() +
  ylab("million ppl") + scale_y_log10() +
  theme_bw() + standard_theme

# plot total pop vs histor estimates
plot(with(cntr_orig_params,sim_start_yr:(sim_end_yr-1)),
     rowSums(sol_ode[,-1])/1e6,ylim=c(0, # min(rowSums(sol_ode[,-1]))
          max(rowSums(sol_ode[,-1])))*(0.7^c(1,-1))/1e6,
     xlab="",ylab="million ppl",)
lines(with(cntr_orig_params,sim_start_yr:(sim_end_yr-1)),
      rowSums(CoB_pop_dyn[1:nrow(sol_ode),])/1e6, col="red")
lines(with(cntr_orig_params,sim_start_yr:(sim_end_yr-1)),
      CoB_tot_pop_hist$pop_n[1:nrow(sol_ode)]/1e6, col="blue")

# compare age structure
bind_rows(
data.frame(time=1881:2019,matrix(unlist(lapply(1:36, function(x) 
           rowSums(sol_ode[,1+x+(0:4)*cntr_orig_params$n_age]))), nrow=nrow(sol_ode)) ) %>%
  pivot_longer(!time,names_to="agegroup") %>% 
  mutate(agegroup=as.numeric(gsub("X","",agegroup)),type="seir_model"),
data.frame(time=1881:2019,CoB_pop_dyn[-nrow(CoB_pop_dyn),]) %>%
  pivot_longer(!time,names_to="agegroup") %>% 
  mutate(agegroup=as.numeric(gsub("X","",agegroup)),type="pop_model"),
data.frame(time=1950:2020,cntr_orig_params$m_CoB_agestruct*1e3) %>%
  pivot_longer(!time,names_to="agegroup") %>% 
  mutate(agegroup=as.numeric(gsub("X","",agegroup)),type="hist_estims") ) %>%
ggplot(aes(x=time,y=value/1e6,color=type)) + 
  facet_wrap(~agegroup,scales="free_y") +
  geom_line() + # scale_y_log10() +
  theme_bw() # + standard_theme

# prevalence (% popul):
plot(100*sol_ode[nrow(sol_ode),1+(1:cntr_orig_params$n_age)+cntr_orig_params$n_age]/
       rowSums(matrix(sol_ode[nrow(sol_ode),-1],ncol=5)),ylim=c(0,100),ylab="% Ls preval",type="b")
# Lf
plot(2.5*(1:36),100*sol_ode[nrow(sol_ode),1+(1:cntr_orig_params$n_age)+2*cntr_orig_params$n_age]/
       rowSums(matrix(sol_ode[nrow(sol_ode),-1],ncol=5)),
     col="red",type="b",xlab="age",ylab="% Lf preval")
# I
plot(2.5*(1:36),100*sol_ode[nrow(sol_ode),1+(1:cntr_orig_params$n_age)+3*cntr_orig_params$n_age]/
       rowSums(matrix(sol_ode[nrow(sol_ode),-1],ncol=5)),
     col="red",type="b",xlab="age",ylab="% I preval")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

tic()
ll = run_joint_ode_dde_model(l_pop_params=list(
  t_step=1, # joint_CoB_UK_params$time_step
  n_dim=joint_CoB_UK_params$n_dim,
  d_age=cntr_orig_params$d_age,
  n_age=cntr_orig_params$n_age,
  p_F=cntr_orig_params$p_F,
  sigma_S=cntr_orig_params$sigma_S,
  sigma_F=cntr_orig_params$sigma_F,
  k_recov=cntr_orig_params$k_recov,
  k_TB_death=cntr_orig_params$k_TB_death,
  sim_start_yr=cntr_orig_params$sim_start_yr,
  sim_end_yr=cntr_orig_params$sim_end_yr,
  m_CoB_deaths_by_age=cntr_orig_params$m_CoB_deaths_by_age,
  data_start_year=joint_CoB_UK_params$data_start_year,
  n_switch_yr=cntr_orig_params$n_switch_yr,
  foi_init=2,
  vect_foi=cntr_orig_params$vect_foi,
  death_rate_1950=cntr_orig_params$death_rate_1950,
  birth_rate_pre1950=cntr_orig_params$birth_rate_pre1950,
  ann_births=cntr_orig_params$ann_births,
  K_progr_slow=joint_CoB_UK_params$K_progr_slow,
  K_progr_fast=joint_CoB_UK_params$K_progr_fast,
  K_age=joint_CoB_UK_params$K_age,
  K_emigr=joint_CoB_UK_params$K_emigr,
  K_death=joint_CoB_UK_params$K_death,
  m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
  CoB_init_cond=CoB_pop_dyn[1,], # cntr_orig_pop_dyn = CoB_pop_dyn,
  contact_matr = cont_matr,
  n_init_infect = 1e3) )
toc()

# Ls
k_val=2
plot((1:139)+1880,ll$ode_sol[,(1+cntr_orig_params$n_age)+1]/1e6,ylim=c(0,max(c(ll$ode_sol))/1e6))
lapply(2:36, function(x) lines((1:139)+1880,
        ll$ode_sol[,(1+cntr_orig_params$n_age)+x]/1e6))

xx = with(joint_CoB_UK_params,
bind_rows(
data.frame(year=rep(1975:2020,2),
           rbind(ll$df_dom[,1:n_dim],
                 ll$df_dom[,(1:n_dim)+n_dim]),
           varname=unlist(lapply(c("Ls","Lf"), function(x) rep(x,length(1975:2020)))),
           type="ode_dde") %>%
            pivot_longer(!c(year,type,varname)),
data.frame(year=1975:2020, rbind(
  (tail(joint_dde_sol,
        length(1975:2020)*2)[(1:length(1975:2020))*2,-(1:(4*cntr_orig_params$n_age))])[,1:n_dim],
  (tail(joint_dde_sol,
        length(1975:2020)*2)[(1:length(1975:2020))*2,-(1:(4*cntr_orig_params$n_age))])[,n_dim+(1:n_dim)]),
  varname=unlist(lapply(c("Ls","Lf"), function(x) rep(x,length(1975:2020)))),
     type="old") %>%
  pivot_longer(!c(year,type,varname))  ) ) %>%
  mutate(agegroup=as.numeric(gsub("X","",name)),
         t_since=ceiling(agegroup/cntr_orig_params$n_age),
         agegroup=1+ceiling((agegroup-1) %% cntr_orig_params$n_age) )

# plot/compare
xx %>% filter(varname %in% "Ls" & t_since %in% 4:5) %>%
  ggplot(aes(x=year,y=1+value,group=interaction(t_since,type),color=t_since,linetype=type)) + 
  facet_wrap(~agegroup,scales="free_y") + geom_line() + # scale_y_log10() + # 
  xlab("") + theme_bw() # + standard_theme

# 
k_var=2*36+8
plot(1881:2020,joint_dde_sol[seq.default(1,nrow(joint_dde_sol),2),k_var]/1e6,
     ylim=c(0,1.3*max(joint_dde_sol[,k_var]/1e6)),ylab="million ppl" )
lines(1881:2019,(ll$ode_sol[,-1])[,k_var]/1e6)