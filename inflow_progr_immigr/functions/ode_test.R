# algebraically
algebr_CoB_ODE_static_pop <- function(state_vars, parms) {
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    R_vect <- state_vars[first_n_inds+4*n_age]
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
    # vector of new infections
    new_infects <- foi_init*S_vect*(C_M %*% (I_vect/pop_vect))
    # derivatives
    dS_dt <- c(birth_rate,rep(0,n_age-1)) - new_infects + (1/d_age)*c(0,S_vect[1:(n_age-1)]) - 
      (1/d_age + death_rate)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate)*I_vect
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
    # output
    c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt)
  })
}

# ODE
deriv_seir_CoB_ODE_static_pop <- function(time, state_vars, parms) {
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    R_vect <- state_vars[first_n_inds+4*n_age]
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
   # vector of new infections
    new_infects <- foi_init*S_vect*(C_M %*% (I_vect/pop_vect))
    # derivatives
    dS_dt <- c(birth_rate,rep(0,n_age-1)) - new_infects + (1/d_age)*c(0,S_vect[1:(n_age-1)]) - 
      (1/d_age + death_rate)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate)*I_vect
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
    # output
    list(c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt))   })
}

### ### ### ### ### ### ### ### ### ### ### ###
# params

l_seir_params <- with(joint_CoB_UK_params, 
                      list(n_age=n_age,d_age=d_age,foi_init=0.04, 
                           sigma_F=1/3,sigma_S=(4/1e4)*exp(((1:joint_CoB_UK_params$n_age)-1)*0.11),p_F=0.32,
                           k_recov=k_recov,
                           death_rate=l_cntr_spec_params$India$m_CoB_deaths_by_age[1,],
                           birth_rate=l_cntr_spec_params$India$ann_births[1],
                           C_M=l_cntr_spec_params$India$cont_matr) )

# 0.167s for 500y simul -> 1/3000 sec per yr of simul
tic()
ode_sol <- ode(y=c(l_cntr_spec_params$India$CoB_init_cond-1e3,rep(0,72),rep(1e3,36),rep(0,36)),
               times=1:500, func=deriv_seir_CoB_ODE_static_pop, parms=l_seir_params )
                          # k_TB_death=k_TB_death,
toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# reshape to dataframe with varnames etc
xx_ode = data.frame(ode_sol) %>% pivot_longer(!time) %>%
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
xx_ode %>%
ggplot(aes(x=time,y=value/1e6,group=age,color=age)) + 
  facet_wrap(~vartype,scales = "free_y") + geom_line() + theme_bw()
# % of agegroup pop size
xx_ode %>% filter(vartype %in% "S") %>%
ggplot(aes(x=time,y=(1-prop_pop)*100,group=age,color=age)) + 
  ylab("attack rate") + # facet_wrap(~vartype,scales = "free_y") + 
  geom_line() + theme_bw()
# 
# age-specif attack rate at last timepoint
x_attack_rate = (1-with(xx_ode,prop_pop[vartype %in% "S" & time==max(time)]))
plot(x=((1:joint_CoB_UK_params$n_age)-1)*2.5,y=100*x_attack_rate, type="b",xlab="age",ylab="attack rate")
# S
plot(x=with(xx_ode,prop_pop[vartype %in% "S" & time==max(time)]), type="b",xlab="age",ylab="% S")
lines(exp(-((1:joint_CoB_UK_params$n_age)-1)*l_seir_params$foi_init/2),col="red",type="l")
# Ls
plot(x=with(xx_ode,prop_pop[vartype %in% "Ls" & time==max(time)]), type="b",xlab="age",ylab="% Ls")
lines( (1-exp(-((1:joint_CoB_UK_params$n_age)-1)*l_seir_params$foi_init/4)),col="red",type="l")
# Lf
plot(x=with(xx_ode,prop_pop[vartype %in% "Lf" & time==max(time)]),
     type="b",xlab="age",ylab="% Lf",ylim=c(0,5))
lines(rep(l_seir_params$foi_init/10,36),col="red",type="l")
# I
plot(x=with(xx_ode,prop_pop[vartype %in% "I" & time==max(time)]),
     type="b",xlab="age",ylab="% I",ylim=c(0,3/100))
lines(rep(l_seir_params$foi_init/8,36),col="red",type="l")
# R
plot(x=with(xx_ode,prop_pop[vartype %in% "R" & time==max(time)]), type="b",xlab="age",ylab="% R")
lines((1-exp(-((1:joint_CoB_UK_params$n_age)-1)*7/1e3)),col="red",type="l")

# total attack rate
sum(xx_ode$value[xx_ode$vartype %in% c("Ls","Lf","I","R") & xx_ode$time==max(xx_ode$time)])/
  sum(xx_ode$value[xx_ode$vartype %in% c("pop_size_agegr") & xx_ode$time==max(xx_ode$time)])

# total pop
plot((data.frame(ode_sol) %>% 
  pivot_longer(!time) %>%
  group_by(time) %>%
  summarise(value=sum(value)))$value)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# stationary popul size
l_seir_params$K_age = -diag(rep(1/l_seir_params$d_age,l_seir_params$n_age))
l_seir_params$K_age[row(l_seir_params$K_age) == col(l_seir_params$K_age) + 1] <- 1/l_seir_params$d_age
l_seir_params$stat_pop_size = c(-solve(l_seir_params$K_age + diag(-l_seir_params$death_rate)
  ) %*% c(l_seir_params$birth_rate, rep(0,l_seir_params$n_age-1)))
# initial guess (S,Ls,Lf,I,R)
l_seir_params$init_guess_exp <- with(joint_CoB_UK_params, list(
  exp(-((1:n_age)-1)*l_seir_params$foi_init/2),
  (1-exp(-((1:n_age)-1)*l_seir_params$foi_init/4)),
  rep(l_seir_params$foi_init/10,36),
  rep(l_seir_params$foi_init/8,36),
  (1-exp(-((1:n_age)-1)*7/1e3))))
# 
l_seir_params$init_guess_coeffs <- c(1,1,0,0,1)
l_seir_params$n_age <- joint_CoB_UK_params$n_age

l_seir_params$init_guess <- unlist( with(l_seir_params,lapply(1:length(init_guess_coeffs), function(x)
  (stat_pop_size)*init_guess_exp[[x]]) )) # ^init_guess_coeffs[x]

# solve algebraically
tic()
l_seir_params$x_sol_alg <- nleqslv(x=l_seir_params$init_guess, 
                     fn = algebr_CoB_ODE_static_pop,
                     jac = NULL, l_seir_params)
toc()

plot(l_seir_params$x_sol_alg$x,log = "y",xlab = "S,Ls,Lf,I,R (Age=1:36)",ylab = "stationary sol")
lines(ode_sol[nrow(ode_sol),-1],col="red")
lines(l_seir_params$init_guess,col="blue")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# death rates to get a stationary age distrib
# ageing matrix
l_ode_test$K_age <- matrix(0, nrow=joint_CoB_UK_params$n_age, ncol=joint_CoB_UK_params$n_age);
# Set diagonal elements
diag(l_ode_test$K_age) <- (-1/joint_CoB_UK_params$d_age);
# Set sub-diagonal elements
for (i in 2:joint_CoB_UK_params$n_age) {  l_ode_test$K_age[i, i-1] <- 1/joint_CoB_UK_params$d_age }
#  
k_death_stat = ( c(l_cntr_spec_params$India$ann_births[1],rep(0,joint_CoB_UK_params$n_age-1)) + 
                   l_ode_test$K_age %*% l_cntr_spec_params$India$CoB_init_cond ) / 
                    l_cntr_spec_params$India$CoB_init_cond 
# lets check if it's stationary
round(c(l_cntr_spec_params$India$ann_births[1],rep(0,joint_CoB_UK_params$n_age-1)) +
        c((l_ode_test$K_age - diag(c(k_death_stat))) %*% l_cntr_spec_params$India$CoB_init_cond ),7)

