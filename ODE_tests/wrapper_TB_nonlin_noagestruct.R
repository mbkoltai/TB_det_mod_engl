# model as algebraic system
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib"), library, character.only=T)

# state variables
varnames_all <- c("S","L_f","L_s","L_t","preP","preEP","preP_t","P_u","EP_u","P_t","EP_t","R_t","R_l")

# algebr eqtns
source("ODE_tests/TB_nonlin_algebr.R")

### ### ### ### 
# STEADY STATE solution
# simple example
# dslnex <- function(x) {y <- numeric(2); y[1] <- x[1]^2+x[2]^2-2; y[2] <- exp(x[1]-1)+x[2]^3-2; return(y)}
# nleqslv(x =c(0,0), fn = dslnex)$x
# output of algebr function: TB_nonlin_algebr(state = init_conds,parameters = params)

# c(919340,736,66256,0,826,445,0,26,14,37,20,10459,11)
sol_guess_lowbeta <- c("S"=919340,"L_f"=736,"L_s"=66256,"L_t"=0,"preP"=826,"preEP"=445,"preP_t"=0,
                       "P_u"=26,"EP_u"=14,"P_t"=37,"EP_t"=20,"R_t"=10459,"R_l"=11)
# parameter dictionary
source("ODE_tests/param_dict.R")
# to save the table as image we need:
# lapply(c("knitr","kableExtra","webshot"), library, character.only=T)
# install.packages("magick")
# Sys.setenv(OPENSSL_CONF="/dev/null")
df_params <- data.frame(name=names(param_dict),meaning=array(param_dict),
                        value=signif(array(params_TB_nonlin_noagestruct_ODE),3))
# save_kable(kable(df_params,format="html"),file = "output/ODE_tests/param_table.png")
n_word_lim <- 7; meaning_w_spaces <- unlist(lapply(array(param_dict), function(x) {
  words <- strsplit(x, " ")[[1]]; if (length(words)>n_word_lim) {words[5] <- paste0("\n",words[5])};
  return(paste(words, collapse = " ")) }))

kable(df_params %>% mutate(meaning=meaning_w_spaces), "html") %>%
  kable_styling(font_size = 25, latex_options = "striped",full_width = F) %>%
  row_spec(row =0:nrow(df_params), color = "black") %>%
  column_spec(1:3, border_right = TRUE,color = "black") %>%
  save_kable("output/ODE_tests/param_table.png")

# SOLVE
params_TB_nonlin_noagestruct_ODE["beta"]=1.9
stat_sol_nonlin <- nleqslv(x=sol_guess_lowbeta, 
                           fn=TB_nonlin_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)$x
round(stat_sol_nonlin,3)
round(100*stat_sol_nonlin/sum(stat_sol_nonlin),1)

# R0 calc:
# https://colab.research.google.com/drive/1_PFvsiCBAuc6eTo0wfXX91Swgi8u5C2B
inf_vars = c("L_f","L_s","L_t","preP","preEP","preP_t","P_u","EP_u","P_t","EP_t","R_l")
# F_i: new infection terms
F_i = c(list(quote(prop_L_f*beta*((S+theta*R_t)*(alpha*preP+P_u))), # L_f new infections
             quote((1-prop_L_f)*beta*((S+theta*R_t)*(alpha*preP+P_u)))), # L_s new infections
        as.list(rep(0,length(inf_vars)-2)) )
# this is row-by-row (F_matr[[1]] is first row of the matrix)
F_matr_rows_sym <- lapply(F_i, function(f_i) unlist(lapply(inf_vars, function(x_i) D(f_i,x_i))) )

# V_i: outflows - inflows of infected compartms
V_i = list(
  quote(L_f*(mu + sigma_F*(r_test_L + 1)) - immigr_L*prop_L_f - 
          prop_L_f*(EP_t*phi_EP + EP_u*phi_EP + P_t*phi_P + P_u*phi_P + phi_pre*preEP + phi_pre*preP)), 
  quote(L_s*(mu + sigma_S*(r_test_L + 1)) - immigr_L*(1 - prop_L_f) - 
          (1 - prop_L_f)*(EP_t*phi_EP + EP_u*phi_EP + P_t*phi_P + P_u*phi_P + phi_pre*preEP + phi_pre*preP)), 
  quote(L_t*(mu + tau_L) - r_test_L*(L_f*sigma_F + L_s*sigma_S)), 
  quote(mu*preP + phi_pre*preP + preP*r_test_L*zeta_P + preP*zeta_P - prop_pulm*(L_f*sigma_F + L_s*sigma_S)), 
  quote(mu*preEP + phi_pre*preEP + preEP*zeta_EP - (1 - prop_pulm)*(L_f*sigma_F + L_s*sigma_S)), 
  quote(mu*preP_t - preP*r_test_L*zeta_P + preP_t*tau_A), 
  quote(P_u*delta_P + P_u*mu_TB_P_u + P_u*phi_P - preP*zeta_P), 
  quote(EP_u*delta_EP + EP_u*mu_TB_EP_u + EP_u*phi_EP - preEP*zeta_EP), 
  quote(P_t*mu_TB_P_t + P_t*phi_P + P_t*tau_A - P_u*delta_P - R_l*prop_pulm*rho), 
  quote(EP_t*mu_TB_EP_t + EP_t*phi_EP + EP_t*tau_A - EP_u*delta_EP - R_l*rho*(1 - prop_pulm)), 
  quote(R_l*mu + R_l*rho - p_relapse*(EP_t*tau_A + L_t*tau_L + P_t*tau_A + preP_t*tau_A))
)
# derivatives of V_i
V_matr_rows_sym <- lapply(V_i, function(v_i) unlist(lapply(inf_vars, function(x_i) D(v_i,x_i))) )
# SUBSTITUTE in values
V_matr_subs <- t(lapply(1:length(V_matr_rows_sym), function(row_i)
  unlist(lapply(1:length(V_matr_rows_sym), function(col_j)
    with(data = as.list(params_TB_nonlin_noagestruct_ODE),
         eval(V_matr_rows_sym[[row_i]][[col_j]])) )) ) %>%
    data.frame()); rownames(V_matr_subs) <- inf_vars
# subst in values for F (dis-free equil)
F_matr_subs <- t(lapply(1:length(F_matr_rows_sym), function(row_i)
  unlist(lapply(1:length(F_matr_rows_sym), function(col_j)
    with(data=as.list(c(params_TB_nonlin_noagestruct_ODE,"S"=1,"R_t"=0)), 
         eval(F_matr_rows_sym[[row_i]][[col_j]])) )) ) %>%
    data.frame()); rownames(F_matr_subs) <- inf_vars
# NGM = (F*inv(V))
# library(matlib)
NGM_subs <- F_matr_subs %*% inv(V_matr_subs)
R0_val <- max(eigen(NGM_subs)$values)

# calculate steady state solutions for varying beta values
beta_range <- 1.65+((1:1e2)-1)*0.02
for (k in 1:length(beta_range)) {
  # if (!exists("stat_sols")) {}
  if (k==1) {sol_message<-c(); R0_vals <- c(); stat_sols <- list()}
  params_TB_nonlin_noagestruct_ODE["beta"] <- beta_range[k]
  if (beta_range[k]<1.88) { sol_guess <- sol_guess_lowbeta} else {sol_guess <- stat_sols[[k-1]]}
  # solve for steady state
  sol_full <- nleqslv(x=sol_guess, fn=TB_nonlin_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)
  stat_sols[[k]] <- sol_full$x; sol_message[k] <- sol_full$message
  # R0 calc
  V_matr_subs <- t(lapply(1:length(V_matr_rows_sym), function(row_i)
    unlist(lapply(1:length(V_matr_rows_sym), function(col_j)
      with(data = as.list(params_TB_nonlin_noagestruct_ODE),
           eval(V_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame())
  F_matr_subs <- t(lapply(1:length(F_matr_rows_sym), function(row_i)
    unlist(lapply(1:length(F_matr_rows_sym), function(col_j)
      with(data=as.list(c(params_TB_nonlin_noagestruct_ODE,"S"=1,"R_t"=0)), 
           eval(F_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame())
  NGM_subs <- F_matr_subs %*% inv(V_matr_subs); R0_vals[k] <- max(eigen(NGM_subs)$values)
}

round(bind_rows(stat_sols),2) %>% mutate(beta=beta_range,N=unlist(lapply(stat_sols, sum))) %>% View

steady_state_sols <- bind_rows(stat_sols) %>% 
  mutate(beta=beta_range,N=unlist(lapply(stat_sols, sum)),R0=R0_vals) %>%
  select(!c(L_t,preP_t)) %>% filter(P_u>1/1e3) %>%
  pivot_longer(!c(beta,N)) %>% 
  mutate(name=factor(name,levels=c(varnames_all,"R0")),prop_pop=value/ifelse(name %in% "R0",1, N),
         categ=factor(case_when(grepl("L_",name) ~ "latent",
                                grepl("pre",name) ~ "preclinical",
                                # grepl("_u",name) ~ "clinical_untreat",
                                grepl("P_t|EP_t|_u",name) ~ "clinical",
                                grepl("R_",name) ~ "Recovered",
                                grepl("R0",name) ~ "R0",
                                TRUE ~ "S"),
                      levels=c("S","latent","preclinical","clinical","Recovered","R0")) )
# PLOT
steady_state_sols %>%
  ggplot(aes(x=beta,y=prop_pop,color=name,group=name)) + geom_line(size=1.02) + # geom_point(shape=21) + 
  facet_wrap(~categ,scales = "free_y") +
  geom_text(data=steady_state_sols %>% filter(beta==max(beta)),
            aes(x=0.98*beta,y=prop_pop,label=name),color="black") +
  xlab(expression(beta)) + ylab("% pop") +  # scale_y_log10() +
  theme_bw() + standard_theme + theme(legend.position="none")
# save
ggsave("output/ODE_tests/TB_nonlin_nonagestr_beta_scan.png",width=24,height=15,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# R0 dependence on parameters
# parameters_in_NGM
R0_params <- setdiff(sort(unique(c(unlist(lapply(unlist(V_matr_rows_sym), all.vars)),
                                   unlist(lapply(unlist(F_matr_rows_sym), all.vars))))),varnames_all)
R0_sensit_param_range <- 2^seq.int(from = -3,to=3,by = 1/2)
list_R0_scan <- list()
for (k_par in 1:length(R0_params)){
  scan_param_vect <- params_TB_nonlin_noagestruct_ODE
  scan_par_name <- R0_params[k_par]
  l_outputs <- list()
  for (k_scan in 1:length(R0_sensit_param_range)) {
    par_val <- params_TB_nonlin_noagestruct_ODE[scan_par_name]*R0_sensit_param_range[k_scan]
    scan_param_vect[scan_par_name] <- par_val
    # substitute
    V_matr_subs <- t(lapply(1:length(V_matr_rows_sym), function(row_i)
      unlist(lapply(1:length(V_matr_rows_sym), function(col_j)
        with(data = as.list(scan_param_vect),
             eval(V_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame())
    F_matr_subs <- t(lapply(1:length(F_matr_rows_sym), function(row_i)
      unlist(lapply(1:length(F_matr_rows_sym), function(col_j)
        with(data=as.list(c(scan_param_vect,"S"=1,"R_t"=0)), 
             eval(F_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame()); rownames(F_matr_subs) <- c()
    NGM_subs <- F_matr_subs %*% inv(V_matr_subs)
    l_outputs[[names(par_val)]][k_scan] <- par_val; l_outputs[["R0"]][k_scan] <- max(eigen(NGM_subs)$values)
  }
  list_R0_scan[[scan_par_name]][["par_val"]] <- l_outputs[[names(par_val)]]
  list_R0_scan[[scan_par_name]][["R0"]] <- l_outputs[["R0"]]
  # show progress
  message(k_par)
}

# convert to dataframe
df_R0_param_scan <- bind_rows(lapply(1:length(list_R0_scan), 
                                     function(x) bind_rows(list_R0_scan[[x]]) %>% mutate(parname=names(list_R0_scan)[x])))

# some values don't make sense, like proportions and relative scaling factors cannot be larger than 1
bounded_params <- c("alpha","mu","mu_TB_EP_t","mu_TB_EP_u","mu_TB_P_t","mu_TB_P_u",
                    "p_relapse", "prop_L_f", "prop_pulm","r_test_L","theta","rho")
# PLOT
# median parameter set
df_R0_param_scan %>% filter(!(parname %in% bounded_params & par_val>1)) %>%
  mutate(parval_norm=par_val/params_TB_nonlin_noagestruct_ODE[parname]) %>%
  group_by(parname) %>% mutate(R0_fold_change=max(R0)/min(R0)) %>%
  filter(R0_fold_change>1.1 & R0<=5) %>%
  mutate(meaning=paste0(parname,"\n(",
                        str_replace( str_replace(meaning_w_spaces[names(param_dict) %in% parname],
                                                 "progression|progressors","progr."), "pulmonary","pulm"),
                        ")"),
         median_parval=ifelse(params_TB_nonlin_noagestruct_ODE[parname]==par_val,
                              params_TB_nonlin_noagestruct_ODE[parname],NA),
         R0_median=ifelse(is.na(median_parval),NA,R0)) %>%
  ggplot(aes(x=log2(par_val),y=R0)) + 
  geom_line(size=1.2,color="blue") + geom_point(shape=21,size=2,color="blue") + #color=parname
  geom_point(aes(x=log2(median_parval),y=R0_median),color="red",size=3) +
  facet_wrap(~meaning,scales="free_x") + geom_hline(yintercept=1,size=1/3) +
  xlab("log2(value)") + theme_bw() + standard_theme + theme(strip.text = element_text(size=14))
# save
ggsave("output/ODE_tests/R0_param_scan.png",width=32,height=24,units="cm")


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ODE implementation

source("ODE_tests/TB_nonlin_noagestruct_ODE.R")
# INITIAL conditions
# init_susc <- 1e6; init_inf <- 100; init_conds <- c("S"=init_susc-init_inf,"L"=init_inf,"pP"=0,"pEP"=0,"P"=0,"EP"=0,"R"=0)
# c("S"=0.677,"L"=0.047,"pP"=0.071,"pEP"=0.071,
#                "P"=0.036,"EP"= 0.036,"R"=0.063,"P_incid"=0,"EP_incid"=0)*1e6
#
I_init <- 10
init_cond_statevars <- c("S"=N_t-I_init,"L_f"=I_init,"L_s"=0,"L_t"=0,
                         "preP"=0,"preP_t"=0,"preEP"=0,"P_u"=0,"EP_u"=0,
                         "P_t"=0,"EP_t"=0,"R_t"=0,"R_l"=0)
init_incid <- c("new_inf"=0,"new_L_tests"=0,"preclinical_from_L_s"=0,"preclinical_from_L_f"=0,
                "preP_progr"=0,"preEP_progr"=0,"P_progr"=0,"EP_progr"=0,
                "P_diagn"=0,"EP_diagn"=0,"all_clin_recovs"=0,"new_reinf"=0,"new_relapse"=0)

params_TB_nonlin_noagestruct_ODE["beta"] <- 2.21
# solve as ODE
solution_nonlin_ODE <- ode(y=list(c(init_cond_statevars,init_incid),c(end_state,init_incid))[[1]],
                           times=seq(0,5e3,by=1/12), 
                           func=TB_nonlin_noagestruct_ODE, parms=params_TB_nonlin_noagestruct_ODE)

# last state of simul
end_state <- solution_nonlin_ODE[nrow(solution_nonlin_ODE),varnames_all]
round(end_state,1)
# final popul size (MILLION)
sum(solution_nonlin_ODE[nrow(solution_nonlin_ODE),varnames_all])/1e6
# as % of total popul
# round(100*init_cond_statevars/sum(init_cond_statevars),1)
round(100*end_state/sum(end_state),2)

# compartm dynamics
solution_nonlin_ODE %>% as.data.frame() %>% filter(time %% 1==0) %>% pivot_longer(!time) %>% 
  filter(name %in% setdiff(varnames_all,c("L_t","preP_t","S"))) %>% #  & time<1e2
  mutate(name=factor(name,levels=setdiff(varnames_all,c("L_t","preP_t")))) %>% # ,value=value+1
  ggplot(aes(x=time,y=value,color=name)) + geom_line() + facet_wrap(~name,scales="free_y") +#scales="free_y" # + scale_y_log10()
  ylab("# individuals") + theme_bw() # + scale_y_log10()

# popul size dynamics
solution_nonlin_ODE %>% as.data.frame() %>% pivot_longer(!time) %>% 
  filter(name %in% varnames_all) %>% #  & time<300
  group_by(time) %>% summarise(value=sum(value)) %>%
  ggplot(aes(x=time,y=value)) + geom_line() + scale_y_log10() +
  ylab("total popul") + theme_bw()

# incidence dynamics
solution_nonlin_ODE %>% as.data.frame() %>% pivot_longer(!time) %>% # filter(time %% 1==0) %>% 
  filter(name %in% setdiff(names(init_incid),c("new_L_tests"))) %>% #  & time<3
  mutate(name=factor(name,levels=names(init_incid))) %>%
  group_by(name) %>% mutate(incid=value-lag(value,n=1L)) %>%
  ggplot(aes(x=time,y=incid,colour=name)) + geom_line() + # geom_point() + 
  facet_wrap(~name,scales="free_y") + ylab("incidence") + theme_bw() # scale_y_log10()


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# toy ODE model to test dynamics of competing rates

toy_ODE_comp_rates <- function(time, state, parameters) {
  with(as.list(c(state,parameters)),{
    dx0=-(k1+k2)*x0
    dx1=k1*x0
    dx2=k2*x0
    return(list(c(dx0,dx1,dx2))) 
  })
}
toy_params <- c("k1"=1/20,"k2"=19/20)
toy_model_sol <- ode(y=c("x0"=1,"x1"=0,"x2"=0), times=seq(0,5.5,by=1/10),
                     func=toy_ODE_comp_rates, parms = toy_params) 
hor_l <- data.frame(time=c(0,0),name=c("x1","x2"),
                    value=c(toy_params["k1"]/(toy_params["k1"]+toy_params["k2"]),
                            toy_params["k2"]/(toy_params["k1"]+toy_params["k2"])))

toy_model_sol %>% data.frame() %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value)) + facet_wrap(~name,scales = "free_y") +
  geom_hline(data = hor_l,aes(yintercept=value*(1-1/exp(1))),color="red") +
  theme_bw() + standard_theme
