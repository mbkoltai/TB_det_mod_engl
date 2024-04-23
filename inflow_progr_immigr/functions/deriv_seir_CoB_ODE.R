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
deriv_seir_CoB_ODE(time=140,
    state_vars = c(round(CoB_pop_dyn[1,])-1e3,
                    rep(0,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age),
                    rep(1e3,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age)),
    parms=list(n_age=cntr_orig_params$n_age, d_age=cntr_orig_params$d_age,
                foi_init=1/10, sigma_F=cntr_orig_params$sigma_F,
                sigma_S=cntr_orig_params$sigma_S,p_F=cntr_orig_params$p_F,
                k_recov=cntr_orig_params$k_recov,k_TB_death=cntr_orig_params$k_TB_death,
                m_death_rates=rbind(
                        with(cntr_orig_params,matrix(rep(death_rate_1950,n_switch_yr),ncol=n_age,byrow=T)),
                        cntr_orig_params$m_CoB_deaths_by_age),
                birth_rate=c(cntr_orig_params$birth_rate_pre1950,cntr_orig_params$ann_births),
                      C_M=cont_matr)) %>% 
  unlist() %>% round(1)

# Solve the ODE system
tic()
output <- ode(y=c(round(CoB_pop_dyn[1,])-1e3,
                    rep(0,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age),
                    rep(1e3,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age)),
              times=1:139, func=deriv_seir_CoB_ODE, 
              parms=list(n_age=cntr_orig_params$n_age, d_age=cntr_orig_params$d_age,
                         foi_init=1/10, sigma_F=cntr_orig_params$sigma_F,
                         sigma_S=cntr_orig_params$sigma_S,p_F=cntr_orig_params$p_F,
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
  data.frame(time=1:nrow(output), varname=c("S","Ls","Lf","I")[x+1], 
             output[,1+(1:cntr_orig_params$n_age)+x*cntr_orig_params$n_age]) %>% 
  pivot_longer(!c(time,varname),names_to = "agegroup") ) ) %>%
  mutate(agegroup=1+((as.numeric(gsub("X","",agegroup))-1) %% cntr_orig_params$n_age) ) %>%
ggplot(aes(x=time,y=(1+value)/1e6,group=agegroup,color=agegroup)) + 
  facet_wrap(~varname,scales="free_y") + geom_line() +
  ylab("million ppl") + scale_y_log10() +
  theme_bw() + standard_theme

# plot total pop vs histor estimates
plot(with(cntr_orig_params,sim_start_yr:(sim_end_yr-1)),
     rowSums(output[,-1])/1e6,ylim=c(min(rowSums(output[,-1])),
          max(rowSums(output[,-1])))*(0.7^c(1,-1))/1e6, xlab="",ylab="million ppl")
lines(with(cntr_orig_params,sim_start_yr:(sim_end_yr-1)),
      rowSums(CoB_pop_dyn[1:nrow(output),])/1e6, col="red")
lines(with(cntr_orig_params,sim_start_yr:(sim_end_yr-1)),
      CoB_tot_pop_hist$pop_n[1:nrow(output)]/1e6, col="blue")

# compare age structure
bind_rows(
data.frame(time=1881:2019,matrix(unlist(lapply(1:36, function(x) 
           rowSums(output[,1+x+(0:4)*cntr_orig_params$n_age]))), nrow=nrow(output)) ) %>%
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
plot(100*output[nrow(output),1+(1:cntr_orig_params$n_age)+cntr_orig_params$n_age]/
       rowSums(matrix(output[nrow(output),-1],ncol=5)),ylim=c(0,100),ylab="% Ls preval",type="b")
# Lf
plot(2.5*(1:36),100*output[nrow(output),1+(1:cntr_orig_params$n_age)+2*cntr_orig_params$n_age]/
       rowSums(matrix(output[nrow(output),-1],ncol=5)),
     col="red",type="b",xlab="age",ylab="% Lf preval")
# I
plot(2.5*(1:36),100*output[nrow(output),1+(1:cntr_orig_params$n_age)+3*cntr_orig_params$n_age]/
       rowSums(matrix(output[nrow(output),-1],ncol=5)),
     col="red",type="b",xlab="age",ylab="% I preval")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

run_joint_ode_dde_model <- function(l_pop_params) {
  
  # CoB dynamics from ODE
  with(l_pop_params,{
    # simulate CoB with ODE system
    # order of variables: S_vect, Ls_vect, Lf_vect, I_vect, R_vect
  ode_sol <- ode(y=c(round(CoB_init_cond)-n_init_infect,
                     rep(0,n_age), rep(0,n_age), rep(1e3,n_age), rep(0,n_age)),
                 times=1:(length(sim_start_yr:sim_end_yr)-1), 
                 func=deriv_seir_CoB_ODE, 
                 parms=list(n_age=n_age, 
                            d_age=d_age,
                            foi_init=foi_init, sigma_F=sigma_F,
                            sigma_S=sigma_S,p_F=p_F,
                            k_recov=k_recov,
                            k_TB_death=k_TB_death,
                            m_death_rates=rbind( 
                              matrix(rep(death_rate_1950,n_switch_yr),ncol=n_age,byrow=T), 
                              m_CoB_deaths_by_age),
                            birth_rate=c(birth_rate_pre1950,ann_births),
                            C_M=contact_matr) )
  # order of variables: 1) S_vect, 2) Ls_vect, 3) Lf_vect, I_vect, R_vect
  inds_yr_dom <- (data_start_year-sim_start_yr):nrow(ode_sol)
  m_cob_pop_age_struct <- matrix(unlist(lapply(1:n_age, function(x) 
            rowSums(ode_sol[,1+x+(0:4)*n_age]))),nrow=nrow(ode_sol))[inds_yr_dom,]
  # prevalence matrices
  Ls_preval = ode_sol[inds_yr_dom,1+n_age+(1:n_age)]/m_cob_pop_age_struct
  Lf_preval = ode_sol[inds_yr_dom,1+2*n_age+(1:n_age)]/m_cob_pop_age_struct
  
  # output
  # return(list(Ls_preval,Lf_preval))
  df_dom = matrix(0,ncol=2*n_dim, nrow=length(seq.default(data_start_year,sim_end_yr,by=t_step)))
  # message(dim(df_dom))
  
  for (t_k in 2:nrow(df_dom) ) {
    t_val <- floor(t_k/(1/t_step))
    # print(t_val)
    # domestic model: country of arrival
    Lsdom_vect <- df_dom[t_k-1,(1:n_dim)]
    Lfdom_vect <- df_dom[t_k-1,(1:n_dim)+n_dim]
    # volume inflows: L_s, L_f
    total_inflow_t <- t_step*c(m_inflow_total_volumes[t_k,])
    inflow_Ls_volume <- c(total_inflow_t*Ls_preval[t_k,],rep(0,n_dim-n_age))
    inflow_Lf_volume <- c(total_inflow_t*Lf_preval[t_k,],rep(0,n_dim-n_age))
    dLsdom_dt <- inflow_Ls_volume + c((K_progr_slow+K_age+K_emigr+K_death) %*% Lsdom_vect)
    dLfdom_dt <- inflow_Lf_volume + c((K_progr_fast+K_age+K_emigr+K_death) %*% Lfdom_vect) 
    
    # increment
    df_dom[t_k,] <- df_dom[t_k-1,] + t_step*c(dLsdom_dt,dLfdom_dt)
  }
  
  list("ode_sol"=ode_sol,"df_dom"=df_dom)
  })
}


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
  foi_init=cntr_orig_params$foi_init,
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
plot((1:139)+1880,ll$ode_sol[,37],ylim = c(0,3e7))
lapply(2:36, function(x) lines((1:139)+1880,ll$ode_sol[,36+x]))
