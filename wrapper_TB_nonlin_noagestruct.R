# model as algebraic system
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib","lhs"), library, character.only=T)
# to save tables as images we need:
source("fcns/fcns.R")

# state variables
varnames_all <- c("S","L_f","L_s",
                  "preP","preEP",
                  "P_u","EP_u","P_tr","EP_tr",
                  "R_t","R_l")

# load equations
source("ODEs/TB_nonlin_noagestruct_eqs.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# parameter dictionary
mort_rate <- 0.01; birth_rate <- 1e3; tot_imm_rate <- 0; N_t <- (birth_rate+tot_imm_rate)/mort_rate
n_char_lim <- 30; source("ODEs/param_dict.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ODE implementation

# source("ODEs/TB_nonlin_noagestruct_ODE.R")
# INITIAL conditions
I_init <- 10
# dS, dL_f, dL_s, dpreP, dpreEP, dP_u, dEP_u, dP_tr, dEP_tr, dR_t,dR_l
init_cond_statevars <- rep(0,length(varnames_all)); names(init_cond_statevars) <- varnames_all
init_cond_statevars["S"]=N_t-I_init; init_cond_statevars["L_f"]=I_init
# check if order is OK: 
identical(names(init_cond_statevars),varnames_all)
# init value for all incidence variables is 0
incid_names <- c("new_inf","latent_test_trtm",
                           "Ls_to_preclin","Lf_to_preclin",
                           "preclin_test_trtm",
                           "preP_to_Pu","preEP_to_EPu",
                           "P_symp_to_trtm","EP_symp_to_trtm",
                           "all_clin_recovs","new_reinf","new_relapse")
init_incid <- rep(0,length(incid_names)); names(init_incid) <- incid_names
# parameter values
params_TB_nonlin_noagestruct["beta"] <- 5
# solve as ODE
start <- Sys.time(); 
solution_nonlin_ODE <- ode(y=list(c(init_cond_statevars,init_incid),c(NA,init_incid))[[1]],
                           times=seq(0,2e4,by=1/12), func=TB_nonlin_noagestruct_ODE, 
                           parms=params_TB_nonlin_noagestruct)
time_sim <- Sys.time()-start; print(time_sim)

# last state of simul
end_state_ODE <- solution_nonlin_ODE[nrow(solution_nonlin_ODE),varnames_all]
round(end_state_ODE,1)
# final popul size
sum(solution_nonlin_ODE[nrow(solution_nonlin_ODE),varnames_all])
# as % of total popul
round(100*end_state_ODE/sum(end_state_ODE),2)

# PLOT compartm dynamics
solution_nonlin_ODE %>% as.data.frame() %>% filter(time %% 1==0) %>% pivot_longer(!time) %>% 
  filter(name %in% varnames_all) %>% #  ,"S" & time<1e2
  mutate(name=factor(name,levels=varnames_all)) %>% # ,value=value+1
ggplot(aes(x=time,y=value,color=name)) + geom_line() + facet_wrap(~name,scales="free_y") + # 
  ylab("# individuals") + theme_bw() # + scale_y_log10() # scales="free_y" # + scale_y_log10()

# popul size dynamics
solution_nonlin_ODE %>% as.data.frame() %>% pivot_longer(!time) %>% 
  filter(name %in% varnames_all) %>% #  & time<300
  group_by(time) %>% summarise(value=sum(value)) %>%
  ggplot(aes(x=time,y=value)) + geom_line() + scale_y_log10() +
  ylab("total popul") + theme_bw()

# incidence dynamics
solution_nonlin_ODE %>% as.data.frame() %>% pivot_longer(!time) %>%
  filter(name %in% setdiff(names(init_incid),
                           c("latent_test_trtm","preclin_test_trtm"))) %>%
  mutate(name=factor(name,levels=names(init_incid))) %>%
  group_by(name) %>% mutate(incid=value-lag(value,n=1L)) %>%
ggplot(aes(x=time,y=incid,colour=name)) + geom_line(linewidth=1.2) + # geom_point() + 
  facet_wrap(~name,scales="free_y") + ylab("incidence") + theme_bw() # scale_y_log10()

# SOLVE AS ALGEBRAIC EQ
# params_TB_nonlin_noagestruct["beta"]=1.9
xx <- nleqslv(x=end_state_ODE,fn=TB_nonlin_noagestruct_algebr, jac=NULL, params_TB_nonlin_noagestruct)$x
round(xx,1) # compare to ODE sol: round(end_state_ODE/xx,3)
# percentages of tot popul
round(100*xx/sum(xx),1)

# R0 calc:
# https://colab.research.google.com/drive/1_PFvsiCBAuc6eTo0wfXX91Swgi8u5C2B
inf_vars = setdiff(varnames_all,c("S","R_t"))
# file.edit("ODEs/R0_nonagestruct_symbolic.R")
source("ODEs/R0_nonagestruct_symbolic.R")

# SUBSTITUTE in values
l_F_V_matr_sub <- fcn_F_V_matrices(F_matr_rows_sym,V_matr_rows_sym,params_TB_nonlin_noagestruct,inf_vars)
# NGM = (F*inv(V))
# library(matlib)
NGM_subs <- l_F_V_matr_sub$F_matr %*% inv(l_F_V_matr_sub$V)
max(eigen(NGM_subs)$values)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# calculate R0 and steady state solutions for varying beta values
crit_beta=5; beta_range <- (0.8*crit_beta)+((1:1e2)-1)*0.02
for (k in 1:length(beta_range)) {
  # if (!exists("stat_sols")) {}
  if (k==1) {sol_message<-c(); R0_vals <- c(); stat_sols <- list(); param_vect <- params_TB_nonlin_noagestruct}
  param_vect["beta"] <- beta_range[k]
  if (beta_range[k]<crit_beta) { sol_guess <- end_state_ODE } else {sol_guess <- stat_sols[[k-1]]}
  # solve for steady state
  sol_full <- nleqslv(x=sol_guess, fn=TB_nonlin_noagestruct_algebr, jac=NULL, param_vect)
  stat_sols[[k]] <- sol_full$x; sol_message[k] <- sol_full$message
  # R0 calc
  l_F_V_matr_sub <- fcn_F_V_matrices(F_matr_rows_sym,V_matr_rows_sym,param_vect,inf_vars)
  # calc NGM and R0
  NGM_subs <- l_F_V_matr_sub$F_matr %*% inv(l_F_V_matr_sub$V); R0_vals[k] <- max(eigen(NGM_subs)$values)
  message(k)
}

# view
round(bind_rows(stat_sols),2) %>% mutate(beta=beta_range,N=unlist(lapply(stat_sols, sum))) %>% View

# store outputs for plot
steady_state_sols <- bind_rows(stat_sols) %>% 
  mutate(beta=beta_range,N=unlist(lapply(stat_sols, sum)),R0=R0_vals) %>%
  filter(P_u>1/1e3) %>% pivot_longer(!c(beta,N,R0)) %>% 
  mutate(name=factor(name,levels=c(varnames_all,"R0")),prop_pop=value/ifelse(name %in% "R0",1, N),
         categ=factor(case_when(grepl("L_",name) ~ "latent",
                                grepl("pre",name) ~ "preclinical",
                                # grepl("_u",name) ~ "clinical_untreat",
                                grepl("P_tr|EP_tr|_u",name) ~ "clinical",
                                grepl("R_",name) ~ "recovered",
                                # grepl("R0",name) ~ "R0",
                                TRUE ~ "S"),
                      levels=c("S","latent","preclinical","clinical","recovered")) )
# PLOT
steady_state_sols %>%
ggplot(aes(x=R0,y=100*prop_pop,color=name,group=name)) + geom_line(linewidth=1.02) + # geom_point(shape=21) + 
  facet_wrap(~categ,scales = "free_y") +
  geom_text(data=steady_state_sols %>% filter(beta==max(beta)),
            aes(x=0.96*R0-grepl("EP",name)*0.1,y=prop_pop*0.99*100,label=name),color="black") +
  xlab(expression(R0)) + ylab("% popul") +  scale_y_log10(expand = expansion(0.03,0)) +
  theme_bw() + standard_theme + theme(legend.position="none")
# save
ggsave("output/ODEs/TB_nonlin_nonagestr_beta_scan.png",width=28,height=20,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# dependence of R0 on parameters
# parameters_in_NGM
R0_params <- setdiff(sort(unique(c(unlist(lapply(unlist(V_matr_rows_sym), all.vars)),
                                   unlist(lapply(unlist(F_matr_rows_sym), all.vars))))),varnames_all)
R0_sensit_param_range <- 2^seq.int(from = -3,to=3,by = 1/2)
list_R0_scan <- list()
for (k_par_r0 in 1:length(R0_params)){
  scan_param_vect <- params_TB_nonlin_noagestruct
  scan_par_name <- R0_params[k_par_r0]
  l_outputs <- list()
  for (k_scan in 1:length(R0_sensit_param_range)) {
    par_val <- params_TB_nonlin_noagestruct[scan_par_name]*R0_sensit_param_range[k_scan]
    scan_param_vect[scan_par_name] <- par_val
    # substitute in values into symbolic F and V matrices
    l_F_V_matr_sub <- fcn_F_V_matrices(F_matr_rows_sym,V_matr_rows_sym,scan_param_vect,inf_vars)
    # calc NGM and R0
    NGM_subs <- l_F_V_matr_sub$F_matr %*% inv(l_F_V_matr_sub$V); R0_vals[k] <- max(eigen(NGM_subs)$values)
    l_outputs[["R0"]][k_scan] <- max(eigen(NGM_subs)$values)
    l_outputs[[names(par_val)]][k_scan] <- par_val
  }
  list_R0_scan[[scan_par_name]][["par_val"]] <- l_outputs[[names(par_val)]]
  list_R0_scan[[scan_par_name]][["R0"]] <- l_outputs[["R0"]]
  # show progress
  message(k_par_r0)
}

# convert to dataframe
df_R0_param_scan <- bind_rows(lapply(1:length(list_R0_scan), 
                                     function(x) bind_rows(list_R0_scan[[x]]) %>% 
                                       mutate(parname=names(list_R0_scan)[x])))

# some values don't make sense, like proportions and relative scaling factors cannot be larger than 1
bounded_params <- c("alpha","mu","mu_TB_EP_tr","mu_TB_EP_u","mu_TB_P_tr","mu_TB_P_u",
                    "p_relapse", "prop_L_f", "prop_pulm","r_test_L","theta","rho")
# PLOT
# median parameter set
df_R0_param_scan %>% filter(!(parname %in% bounded_params & par_val>1)) %>% filter(!parname %in% "mu") %>%
  mutate(parval_norm=par_val/params_TB_nonlin_noagestruct[parname]) %>%
  group_by(parname) %>% mutate(R0_fold_change=max(R0)/min(R0)) %>%
  filter(R0_fold_change>1.1 & R0<=3) %>%
  mutate(meaning=paste0(parname,"\n(",
            str_replace( str_replace(meaning_w_spaces[names(param_dict) %in% parname],
                         "progression|progressors","progr."), "pulmonary","pulm"),")"),
         median_parval=ifelse(params_TB_nonlin_noagestruct[parname]==par_val,
                              params_TB_nonlin_noagestruct[parname],NA),
         R0_median=ifelse(is.na(median_parval),NA,R0)) %>%
ggplot(aes(x=log2(par_val),y=R0)) + 
  geom_line(linewidth=1.2,color="blue") + geom_point(shape=21,size=2,color="blue") + #color=parname
  geom_point(aes(x=log2(median_parval),y=R0_median),color="red",size=3) +
  facet_wrap(~meaning,scales="free_x") + geom_hline(yintercept=1,size=1/3) +
  xlab("log2(value)") + theme_bw() + standard_theme + theme(strip.text=element_text(size=14))
# save
ggsave("output/ODEs/R0_param_scan.png",width=32,height=24,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Latin hypercube sampling
# this doesnt really work bc we dont have good initial values for algebraic solver. 
# NOTE: running this file creates multiple png files
source("fcns/LHS_TB_nonlin_noagestruct.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# one-by-one param scans

scan_steps <- 50; scan_log2_max <- 5
###
# choose set of parameters to scan in!!! 1=parameters that have an effect on R0
k_scan_parset <- 2
###
scan_params <- list(c("alpha","beta","delta_tr_P","prop_L_f","prop_pulm","sigma_F","sigma_S","zeta_P"),
        c("r_test_L","zeta_EP","phi_pre","phi_P","phi_EP",
          "delta_tr_EP","delta_do_P","delta_do_EP","tau_A","tau_L","theta","rho","p_relapse"))[[k_scan_parset]]
latent_test_rate_median <- 1/100
par_ranges <- list()
for (k_par in 1:length(scan_params)){
  
  x <- params_TB_nonlin_noagestruct[scan_params[k_par]]
  if (names(x) %in% "r_test_L") { x <- latent_test_rate_median; names(x) <-scan_params[k_par]  }
  if (grepl(c("alpha|prop_L_f|prop_pulm|theta|p_relapse"),names(x)) ) {
    par_ranges[[k_par]] <- c(2^seq.int(log2(x),log2(0.99),length.out=scan_steps-1),
                             x*(2^seq.int(0,-scan_log2_max,length.out=scan_steps)))
    par_ranges[[k_par]][1] <- as.numeric(x)
    } else {
      par_ranges[[k_par]] <- c(x*(2^seq.int(0,scan_log2_max,length.out=scan_steps)),
                               x*(2^seq.int(0,-scan_log2_max,length.out=scan_steps))) }
  if (k_par==length(scan_params)) { names(par_ranges) <- names(params_TB_nonlin_noagestruct[scan_params]) }
}

# solution (by ODE) at median param set
param_vect_median <- params_TB_nonlin_noagestruct
if (k_scan_parset==2) {
  param_vect_median["r_test_L"] <- latent_test_rate_median
  param_vect_median["beta"] <- params_TB_nonlin_noagestruct["beta"]*2 } # ;  4.5 
xx <- ode(y=list(c(init_cond_statevars,init_incid),c(NA,init_incid))[[1]],
          times=seq(0,1e4,by=1/12), func=TB_nonlin_noagestruct_ODE, parms=param_vect_median)
# xx %>% data.frame %>% pivot_longer(!time) %>% filter(name %in% varnames_all) %>% ggplot(aes(x=time,y=value)) + 
#   geom_line() + facet_wrap(~name,scales = "free_y") + theme_bw()
sol_guess_orig <- xx[nrow(xx),varnames_all]

# loop to calc R0 and stationary sols
list_all_stat_sols <- list()
for (k_par_name in 1:length(par_ranges)) {
  param_vect <- param_vect_median
  for (k_par_val in 1:length(par_ranges[[k_par_name]])) {
    if (k_par_val==1) {sol_message<-c(); R0_vals <- c(); stat_sols <- list()}
    param_vect[names(par_ranges)[k_par_name]] <- par_ranges[[k_par_name]][k_par_val]
    if (identical(param_vect,param_vect_median)) { 
      sol_guess <- sol_guess_orig} else {  sol_guess <- stat_sols[[k_par_val-1]]}
  # solve for steady state
    sol_full <- nleqslv(x=sol_guess, fn=TB_nonlin_noagestruct_algebr, jac=NULL, param_vect)
    stat_sols[[k_par_val]] <- sol_full$x; sol_message[k_par_val] <- sol_full$message
  # R0 calc
  l_F_V_matr_sub <- fcn_F_V_matrices(F_matr_rows_sym,V_matr_rows_sym,param_sub = param_vect,inf_vars)
  NGM_subs <- l_F_V_matr_sub$F_matr %*% inv(l_F_V_matr_sub$V)
  R0_vals[k_par_val] <- max(eigen(NGM_subs)$values)
} # scan of param values
  list_all_stat_sols[[k_par_name]] <- stat_sols %>% bind_rows() %>% 
                          mutate(R0=R0_vals,parname=names(par_ranges)[k_par_name], 
                                 parvalue=par_ranges[[k_par_name]])
  message(paste0(k_par_name, " ", names(par_ranges)[k_par_name]))
} # end of loop

### ### ### ### ### ### ### ### 

# PLOT
df_all_stat_sols_parscan <- list_all_stat_sols %>% bind_rows() %>% 
  mutate(n_par=row_number()) %>% filter(R0>1 & R0<4) %>% 
  pivot_longer(!c(parname,parvalue,n_par)) %>% group_by(n_par) %>% # R0,
  mutate(N_t=sum(value[name %in% varnames_all]),
         prop_pop=ifelse(name %in% varnames_all,value/N_t,value)) %>%
  mutate(name=factor(name,levels=c(varnames_all,"R0")),
         categ=factor(case_when(grepl("L_",name) ~ "latent",
                                grepl("pre",name) ~ "preclinical",
                                grepl("P_u|EP_u",name) ~ "clinical\nuntreated",
                                grepl("P_tr|EP_tr",name) ~ "clinical\ntreated",
                                grepl("R_",name) ~ "recovered",
                                grepl("R0",name) ~ "R0",
                                TRUE ~ "S"),
                      levels=c("S","latent","preclinical",
                               "clinical\nuntreated","clinical\ntreated","recovered","R0")) )
# % population or number/100k
sel_var <- c("value","prop_pop")[1]

# labels
df_labels <- df_all_stat_sols_parscan %>% 
  filter(parname %in% unique(df_all_stat_sols_parscan$parname)[1]) %>% group_by(categ) %>%
  mutate(n_var=length(unique(name)),rank=as.numeric(factor(as.character(name)))) %>%
  filter(n_var>1) %>% group_by(categ,name,parname) %>% 
  summarise(parvalue=median(parvalue),
            value=median(!!as.name(sel_var))*ifelse(unique(rank)==1,1/2,2),rank=unique(rank)) 

# PLOT (show many variables)
df_all_stat_sols_parscan %>% # filter(!parname %in% "prop_L_f") %>%
  group_by(categ) %>% mutate(rank=as.numeric(factor(as.character(name)))) %>%
ggplot(aes(x=log2(parvalue),y=get(sel_var),color=factor(rank),group=name)) + 
  geom_line(linewidth=1.02) + facet_grid(categ~parname,scales="free") +
  geom_text(data=df_labels,aes(y=get(sel_var),label=name),size=4) +
  xlab("log2(parameter value)") + ylab(ifelse(sel_var=="value","rate per 100k",sel_var)) + scale_y_log10() + # 
  theme_bw() + standard_theme + theme(legend.position="none",
      axis.text.x=element_text(size=8),axis.text.y=element_text(size=7))
# SAVE
ggsave(paste0("output/ODEs/stat_sol_param_scan",ifelse(k_scan_parset==1,"_R0_sensit","_others"),".png"),
       width=32,height=18,units="cm")

# %>%
#   mutate(parname=sort(unique(df_all_stat_sols_parscan$parname))[rank], 
#          # x_val=value, # ifelse(grepl(parname,unique(df_all_stat_sols_parscan$parname)[1]),
#                  # k_scan_parset-2,ifelse(k_scan_parset==1,2.5,-2))
#          prop_pop=min(c(value*ifelse(rank==1,1/5,1/4),1)))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# show only S, clin, R0
n_char_lim <- 20; source("ODEs/param_dict.R")
df_all_stat_sols_parscan %>% # filter(!parname %in% "prop_L_f") %>%
  group_by(categ) %>% mutate(rank=as.numeric(factor(as.character(name)))) %>%
  filter(grepl("R0|clinical\n|S",categ)) %>%
  group_by(name,parname) %>% mutate(r_range=max(prop_pop)/min(prop_pop)) %>%
  group_by(parname) %>%
  mutate(filt_crit=any(r_range[categ %in% "R0"]>1.1) | any(r_range[!categ %in% "R0"]>2) ) %>%
  filter(filt_crit) %>%
  mutate(parname_meaning=paste0(parname,"\n(",meaning_w_spaces[parname],")")) %>%
ggplot(aes(x=log2(parvalue),y=get(sel_var),color=factor(rank),group=name)) + 
  geom_line(linewidth=1.02) + facet_grid(categ~parname_meaning,scales="free") +
  geom_text(data=df_labels %>% filter(grepl("R0|clinical\n|S",categ)) %>% # filter(grepl("P_u|EP_u",name)) %>%
              mutate(parname_meaning=paste0(parname,"\n(",meaning_w_spaces[parname],")")), 
            aes(y=value,label=name),size=4) +
  xlab("log2(parameter value)") + 
  ylab(ifelse(grepl("prop",sel_var),"fraction of popul","rate per 100k")) + scale_y_log10() + # 
  theme_bw() + standard_theme + theme(legend.position="none",strip.text.y=element_text(size=14))
# SAVE
ggsave(paste0("output/ODEs/stat_sol_param_scan",ifelse(k_scan_parset==1,"_R0_sensit","_others"),"_S_clin_R0.png"),
       width=32,height=18,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### 
# incidence of untreat clin cases
sum(params_TB_nonlin_noagestruct["zeta_P"]*mean(
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preP"]) + 
    params_TB_nonlin_noagestruct["zeta_EP"]*mean(
      df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preEP"]))
# NEW treated clin cases
sum(params_TB_nonlin_noagestruct["delta_tr_P"]*mean(
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "P_u"]) + 
      params_TB_nonlin_noagestruct["delta_tr_EP"]*mean(
        df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "EP_u"]) )
# relapses
params_TB_nonlin_noagestruct["rho"]*mean(
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "R_l"])
# reinfections
n_reinf = ((params_TB_nonlin_noagestruct["beta"]/df_all_stat_sols_parscan$N_t)*params_TB_nonlin_noagestruct["theta"]*
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "R_t"]*
  (params_TB_nonlin_noagestruct["alpha"]*
    df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preP"] + 
      df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "P_u"]) )
# new infections
n_newinf = ((params_TB_nonlin_noagestruct["beta"]/df_all_stat_sols_parscan$N_t)*
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "S"]*
  (params_TB_nonlin_noagestruct["alpha"]*
    df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preP"] + 
      df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "P_u"]))

hist(log2(n_reinf/n_newinf))

### ### ### ### ### ### ### ### ### ### ### ### 