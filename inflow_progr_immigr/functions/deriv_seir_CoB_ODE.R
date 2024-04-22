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
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# at a single point
deriv_seir_CoB_ODE(time=69,
    state_vars = c(round(CoB_pop_dyn[1,])-1e3,
                    rep(0,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age),
                    rep(1e3,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age)),
    parms=list(n_age=cntr_orig_params$n_age, d_age=cntr_orig_params$d_age,
                      foi_init=1/10, sigma_F=cntr_orig_params$sigma_F,
                      sigma_S=cntr_orig_params$sigma_S,p_F=cntr_orig_params$p_F,
                      k_recov=cntr_orig_params$k_recov,k_TB_death=cntr_orig_params$k_TB_death,
                      death_rate_1950=cntr_orig_params$death_rate_1950,
                      birth_rate_pre1950=cntr_orig_params$birth_rate_pre1950,
                      C_M=cont_matr)) %>% unlist()

# Solve the ODE system
tic()
output <- ode(y=c(round(CoB_pop_dyn[1,])-1e3,
                    rep(0,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age),
                    rep(1e3,cntr_orig_params$n_age), rep(0,cntr_orig_params$n_age)),
              times=1:68, func=deriv_seir_CoB_ODE, 
              parms=list(n_age=cntr_orig_params$n_age, d_age=cntr_orig_params$d_age,
                foi_init=1/10, sigma_F=cntr_orig_params$sigma_F,
                sigma_S=cntr_orig_params$sigma_S,p_F=cntr_orig_params$p_F,
                k_recov=cntr_orig_params$k_recov,k_TB_death=0,
                death_rate_1950=cntr_orig_params$death_rate_1950,
                birth_rate_pre1950=cntr_orig_params$birth_rate_pre1950,
                C_M=cont_matr) )
toc()

# plot dynam
bind_rows(lapply(0:3, function(x) 
  data.frame(time=1:nrow(output), varname=c("S","Ls","Lf","I")[x+1], 
             output[,1+(1:cntr_orig_params$n_age)+x*cntr_orig_params$n_age]) %>% 
             pivot_longer(!c(time,varname),names_to = "agegroup") ) ) %>%
ggplot(aes(x=time,y=value/1e6,group=agegroup)) + 
  facet_wrap(~varname,scales="free_y") +
  geom_line() + ylab("million ppl") + theme_bw() + standard_theme

# plot
plot(rowSums(output[,-1])/1e6,ylim=c(min(rowSums(output[,-1])),
                                     max(rowSums(output[,-1])))*(0.7^c(1,-1))/1e6 ) 
# , ylim=array((0.9^c(1,-1))*summary(rowSums(output[,-1]))[c("Min.","Max.")])
lines(rowSums(CoB_pop_dyn[1:nrow(output),])/1e6, col="red")
lines(CoB_tot_pop_hist$pop_n[1:nrow(output)]/1e6, col="blue")

# prevalence (% popul):
plot(100*output[nrow(output),1+(1:cntr_orig_params$n_age)+cntr_orig_params$n_age]/
       rowSums(matrix(output[nrow(output),-1],ncol=5)),ylim=c(0,100),ylab="% Ls preval",type="b")
# Lf
plot(2.5*(1:36),100*output[nrow(output),1+(1:cntr_orig_params$n_age)+2*cntr_orig_params$n_age]/
       rowSums(matrix(output[nrow(output),-1],ncol=5)),
     col="red",type="b",xlab="age",ylab="% Lf preval")
# I
plot(2.5*(1:36),100*output[nrow(output),1+(1:cntr_orig_params$n_age)+3*cntr_orig_params$n_age]/
       rowSums(matrix(output[nrow(output),-1],ncol=5)),col="red",type="b",xlab="age",ylab="% I preval")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

run_joint_ode_dde_model <- function(t_min,t_max_val,joint_params,orig_cntr_params,
                            cntr_orig_pop_dyn,contact_matr,n_init_infect) {
  
  l_pop_params=list(t_step=joint_params$time_step,
                    n_dim=joint_params$n_dim,
                    d_age=orig_cntr_params$d_age,
                    n_age=orig_cntr_params$n_age,
                    p_F=orig_cntr_params$p_F,
                    sigma_S=orig_cntr_params$sigma_S,
                    sigma_F=orig_cntr_params$sigma_F,
                    k_recov=orig_cntr_params$k_recov,
                    k_TB_death=orig_cntr_params$k_TB_death,
                    sim_start_yr=orig_cntr_params$sim_start_yr,
                    m_CoB_deaths_by_age=orig_cntr_params$m_CoB_deaths_by_age,
                    data_start_year=joint_params$data_start_year,
                    n_switch_yr=orig_cntr_params$n_switch_yr,
                    foi_init=orig_cntr_params$foi_init,
                    vect_foi=orig_cntr_params$vect_foi,
                    ann_births=orig_cntr_params$ann_births,
                    death_rate_1950=orig_cntr_params$death_rate_1950,
                    birth_rate_pre1950=orig_cntr_params$birth_rate_pre1950,
                    K_progr_slow=joint_params$K_progr_slow,
                    K_progr_fast=joint_params$K_progr_fast,
                    K_age=joint_params$K_age,
                    K_emigr=joint_params$K_emigr,
                    K_death=joint_params$K_death,
                    m_inflow_total_volumes=joint_params$m_inflow_total_volumes,
                    m_pop_dyn=cntr_orig_pop_dyn)
  
  # create matrix that will store solution
  df_sol=fcn_init_cond_joint_sol(cob_params=orig_cntr_params,
                                 joint_params=joint_params,
                                 m_cob_pop=cntr_orig_pop_dyn,
                                 num_init_infect=n_init_infect)
  
  # up to switch year generate solution from ODE
  # l_pop_params$n_switch_yr
  with(l_pop_params,{
  df_sol[,1:(4*n_age)] = 
  
  for (t_k in t_min:t_max_val ) {
    t_val <- floor(t_k/(1/joint_params$time_step))
    # print(t_k)
    df_sol[t_k,] <- df_sol[t_k-1,] + 
      joint_params$time_step*deriv_fast_slow_joint_CoB_domestic(
        time=t_val,
        state_vars=df_sol[t_k-1,],
        pop_params=l_pop_params,
        C_M=contact_matr)
  }
  })
  
  df_sol
  
}
