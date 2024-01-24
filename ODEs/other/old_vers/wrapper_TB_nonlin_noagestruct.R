# model as algebraic system
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib","lhs"), library, character.only=T)
# to save tables as images we need:
# lapply(c("knitr","kableExtra","webshot"), library, character.only=T)
# install.packages("magick")
# Sys.setenv(OPENSSL_CONF="/dev/null")
source("fcns/fcns.R")

# state variables
varnames_all <- c("S","L_f","L_s","L_t","preP","preEP","preP_t","P_u","EP_u","P_t","EP_t","R_t","R_l")

# algebr eqtns
source("ODE_tests/TB_nonlin_noagestruct_eqs.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# parameters
mort_rate <- 0.01; birth_rate <- 1e4; tot_imm_rate <- 0; N_t <- (birth_rate+tot_imm_rate)/mort_rate
params_TB_nonlin_noagestruct_ODE <- c(
            "birth"=birth_rate,
            "tot_immigr"=tot_imm_rate,
            # target pop size
            "tot_pop"=N_t,
            # FoI terms
            "beta"=1.1, "alpha"=1/2,
            # prevalence of latent TB in immigrants
            "preval_immigr"=1/5,
            # mortality rates
            "mu"=mort_rate,
            "mu_TB_P_u"=2/10, "mu_TB_EP_u"=2/10,
            "mu_TB_P_t"=2/10, "mu_TB_EP_t"=2/10,
            # proportion fast progressor
            "prop_L_f"=0.1,
            # Latent -> preclin progr rate
            "sigma_S"=1/1e3,"sigma_F"=1/10,
            # proportion pulmonary disease
            "prop_pulm"=0.65,
            # testing rate of preclinical and latent
            "r_test_L"=0,
            # preclin -> clin disease progression rate
            "zeta_P"=1/10, "zeta_EP"=1/10,
            # natural recovery rates from preclin and clin disease
            "phi_pre"=1/1e4, "phi_P"=1/1e4, "phi_EP"=1/1e4,
            # diagnosis rate (1/4 yr)
            "delta_P"=3, "delta_EP"=3,
            # treatment
            "tau_A"=2, "tau_L"=3,
            # suscept to reinfection
            "theta"=1/3,
            # relapse
            "rho"=1/2,
            # % relapse-prone of recoveries
            "p_relapse"=5/100)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# STEADY STATE solution
# simple example
# dslnex <- function(x) {y <- numeric(2); y[1] <- x[1]^2+x[2]^2-2; y[2] <- exp(x[1]-1)+x[2]^3-2; return(y)}
# nleqslv(x =c(0,0), fn=dslnex)$x
# INIT GUESS
sol_guess_lowbeta <- c("S"=919340,"L_f"=736,"L_s"=66256,"L_t"=0,"preP"=826,"preEP"=445,"preP_t"=0,
                       "P_u"=26,"EP_u"=14,"P_t"=37,"EP_t"=20,"R_t"=10459,"R_l"=11)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# parameter dictionary
source("ODE_tests/param_dict.R")
# table of parameters
param_table <- data.frame(name=names(param_dict),meaning=array(param_dict),
                        value=signif(array(params_TB_nonlin_noagestruct_ODE),3))
# save_kable(kable(param_table,format="html"),file = "output/ODE_tests/param_table.png")
n_word_lim <- 7; meaning_w_spaces <- unlist(lapply(array(param_dict), function(x) {
  words <- strsplit(x, " ")[[1]]; if (length(words)>n_word_lim) {words[5] <- paste0("\n",words[5])};
  return(paste(words, collapse = " ")) }))

kable(param_table %>% mutate(meaning=meaning_w_spaces), "html") %>%
  kable_styling(font_size = 25, latex_options = "striped",full_width = F) %>%
  row_spec(row =0:nrow(param_table), color = "black") %>%
  column_spec(1:3, border_right = TRUE,color = "black") %>%
# save
save_kable("output/ODE_tests/param_table.png")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# SOLVE
params_TB_nonlin_noagestruct_ODE["beta"]=1.9
xx <- nleqslv(x=sol_guess_lowbeta, 
                           fn=TB_nonlin_noagestruct_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)$x
round(xx,3)
# percentages of tot popul
round(100*xx/sum(xx),1)

# R0 calc:
# https://colab.research.google.com/drive/1_PFvsiCBAuc6eTo0wfXX91Swgi8u5C2B
inf_vars = setdiff(varnames_all,c("S","R_t"))
source("ODE_tests/other/R0_nonagestruct_symbolic.R")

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
max(eigen(NGM_subs)$values)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# calculate R0 and steady state solutions for varying beta values
beta_range <- 1.65+((1:1e2)-1)*0.02
for (k in 1:length(beta_range)) {
  # if (!exists("stat_sols")) {}
  if (k==1) {sol_message<-c(); R0_vals <- c(); stat_sols <- list()}
  params_TB_nonlin_noagestruct_ODE["beta"] <- beta_range[k]
  if (beta_range[k]<1.88) { sol_guess <- sol_guess_lowbeta} else {sol_guess <- stat_sols[[k-1]]}
  # solve for steady state
  sol_full <- nleqslv(x=sol_guess, fn=TB_nonlin_noagestruct_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)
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
  # calc NGM and R0
  NGM_subs <- F_matr_subs %*% inv(V_matr_subs); R0_vals[k] <- max(eigen(NGM_subs)$values)
  message(k)
}

# view
round(bind_rows(stat_sols),2) %>% mutate(beta=beta_range,N=unlist(lapply(stat_sols, sum))) %>% View

# store outputs for plot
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
ggplot(aes(x=beta,y=prop_pop,color=name,group=name)) + geom_line(linewidth=1.02) + # geom_point(shape=21) + 
  facet_wrap(~categ,scales = "free_y") +
  geom_text(data=steady_state_sols %>% filter(beta==max(beta)),
            aes(x=0.98*beta,y=prop_pop,label=name),color="black") +
  xlab(expression(beta)) + ylab("fraction of popul") +  # scale_y_log10() +
  theme_bw() + standard_theme + theme(legend.position="none")
# save
ggsave("output/ODE_tests/TB_nonlin_nonagestr_beta_scan.png",width=24,height=15,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# dependence of R0 on parameters
# parameters_in_NGM
R0_params <- setdiff(sort(unique(c(unlist(lapply(unlist(V_matr_rows_sym), all.vars)),
                                   unlist(lapply(unlist(F_matr_rows_sym), all.vars))))),varnames_all)
R0_sensit_param_range <- 2^seq.int(from = -3,to=3,by = 1/2)
list_R0_scan <- list()
for (k_par_r0 in 1:length(R0_params)){
  scan_param_vect <- params_TB_nonlin_noagestruct_ODE
  scan_par_name <- R0_params[k_par_r0]
  l_outputs <- list()
  for (k_scan in 1:length(R0_sensit_param_range)) {
    par_val <- params_TB_nonlin_noagestruct_ODE[scan_par_name]*R0_sensit_param_range[k_scan]
    scan_param_vect[scan_par_name] <- par_val
    # substitute in values into symbolic F and V matrices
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
  message(k_par_r0)
}

# convert to dataframe
df_R0_param_scan <- bind_rows(lapply(1:length(list_R0_scan), 
                                     function(x) bind_rows(list_R0_scan[[x]]) 
                                     %>% mutate(parname=names(list_R0_scan)[x])))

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
                                                 "progression|progressors","progr."), "pulmonary","pulm"),")"),
         median_parval=ifelse(params_TB_nonlin_noagestruct_ODE[parname]==par_val,
                              params_TB_nonlin_noagestruct_ODE[parname],NA),
         R0_median=ifelse(is.na(median_parval),NA,R0)) %>%
ggplot(aes(x=log2(par_val),y=R0)) + 
  geom_line(size=1.2,color="blue") + geom_point(shape=21,size=2,color="blue") + #color=parname
  geom_point(aes(x=log2(median_parval),y=R0_median),color="red",size=3) +
  facet_wrap(~meaning,scales="free_x") + geom_hline(yintercept=1,size=1/3) +
  xlab("log2(value)") + theme_bw() + standard_theme + theme(strip.text=element_text(size=14))
# save
ggsave("output/ODE_tests/R0_param_scan.png",width=32,height=24,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ODE implementation

# source("ODE_tests/TB_nonlin_noagestruct_ODE.R")
# INITIAL conditions
I_init <- 10
# dS, dL_f, dL_s, dL_t, dpreP, dpreP_t, dpreEP, dP_u, dEP_u, dP_t, dEP_t, dR_t,dR_l
init_cond_statevars <- c("S"=N_t-I_init,"L_f"=I_init,"L_s"=0,"L_t"=0,
                         "preP"=0,"preEP"=0,"preP_t"=0,"P_u"=0,"EP_u"=0,
                         "P_t"=0,"EP_t"=0,"R_t"=0,"R_l"=0)
# check if order is OK: 
identical(names(init_cond_statevars),varnames_all)
# init values for variables collecting incidence is 0
init_incid <- c("new_inf"=0,"new_L_tests"=0,"preclinical_from_L_s"=0,"preclinical_from_L_f"=0,
                "preP_progr"=0,"preEP_progr"=0,"P_progr"=0,"EP_progr"=0,
                "P_diagn"=0,"EP_diagn"=0,"all_clin_recovs"=0,"new_reinf"=0,"new_relapse"=0)
# parameter values
params_TB_nonlin_noagestruct_ODE["beta"] <- 4
# solve as ODE
start <- Sys.time(); 
solution_nonlin_ODE <- ode(y=list(c(init_cond_statevars,init_incid),c(NA,init_incid))[[1]],
                           times=seq(0,1e3,by=1/12), func=TB_nonlin_noagestruct_ODE, 
                           parms=params_TB_nonlin_noagestruct_ODE); print(Sys.time()-start)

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
ggplot(aes(x=time,y=value,color=name)) + geom_line() + facet_wrap(~name,scales="free_y") + # 
  ylab("# individuals") + theme_bw() # + scale_y_log10() # scales="free_y" # + scale_y_log10()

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
# sensitivity analysis (for variables identified in R0 sensit analysis)

sensit_params <- setdiff(unique((df_R0_param_scan %>% group_by(parname) %>% 
                                   filter((max(R0)/min(R0))>1.1))$parname),"mu")
# Latin Hypercube Sampling
n_lhs <- 1e3
LHS_params <- randomLHS(n=n_lhs, k = length(sensit_params))
colnames(LHS_params) <- sensit_params
# rescale (sampling on log-scale, from 2^(-3) to 2^3)
for (k_lhs in 1:ncol(LHS_params)) {
  if (!colnames(LHS_params)[k_lhs] %in% c("alpha","prop_L_f","prop_pulm")) {
    par_val <- params_TB_nonlin_noagestruct_ODE[colnames(LHS_params)[k_lhs]]
    LHS_params[,k_lhs] <- par_val*2^qunif(LHS_params[,k_lhs], min=-3, max=3)
  } 
}

# LHS_params %>% data.frame() %>% mutate(n=1:nrow(LHS_params)) %>% pivot_longer(!n) %>%
#   ggplot() + geom_histogram(aes(x=ifelse(name %in% c("alpha","prop_L_f","prop_pulm"),value,log2(value)))) +
#   facet_wrap(~name,scales = "free_x") + theme_bw()

# scan and calculate
for (k_lhs in 1:nrow(LHS_params)) {
  if (k_lhs==1) {stat_sols=list(); k_R0=0; R0_vals=c(); messages<-c()}
  params_vect_lhs <- params_TB_nonlin_noagestruct_ODE
  params_vect_lhs[colnames(LHS_params)] <- LHS_params[k_lhs,]
  # calculate R0 (otherwise DFE is at S=100%)
  V_matr_subs <- t(lapply(1:length(V_matr_rows_sym), function(row_i)
    unlist(lapply(1:length(V_matr_rows_sym), function(col_j)
      with(data = as.list(params_vect_lhs),
           eval(V_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame())
  # subst in values for F (dis-free equil)
  F_matr_subs <- t(lapply(1:length(F_matr_rows_sym), function(row_i)
    unlist(lapply(1:length(F_matr_rows_sym), function(col_j)
      with(data=as.list(c(params_vect_lhs,"S"=1,"R_t"=0)), 
           eval(F_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame())
  NGM_subs <- F_matr_subs %*% inv(V_matr_subs)
  R0_val <- max(eigen(NGM_subs)$values)
  
  if (R0_val>1 & R0_val<7){
  k_R0=k_R0+1
  # calculate steady state
  sol_guess <- end_state # rep(0,length(varnames_all)); names(sol_guess) <- varnames_all
  # solve equation
  sol_full <- nleqslv(x=sol_guess, fn=TB_nonlin_noagestruct_algebr, jac=NULL, params_vect_lhs)
  stat_sols[[k_R0]] <- c(sol_full$x,R0=R0_val,k_par=k_lhs)
  messages[k_R0] <- sol_full$message
  message(paste0(k_R0," valid param sets out of ",k_lhs," attempted"))
  }
}

View(stat_sols %>% bind_rows() %>% data.frame() %>% mutate(N_t=rowSums(across(where(is.numeric)))) %>% 
       mutate_if(is.numeric, round, 1)      )

df_lhs <- stat_sols %>% bind_rows() %>% data.frame() %>% select(!c(preP_t,L_t)) %>%
  mutate(inf_vars=rowSums(across(where(is.numeric)))-(S+k_par+R0)) %>%
  filter(inf_vars>0.1) %>% select(!inf_vars) %>%
  mutate(N_t=rowSums(across(where(is.numeric)))) %>%
  pivot_longer(!c(k_par,N_t,R0)) %>% mutate(prop_pop=value/N_t)

# R0 vs stat values
df_r0_lhs_plot <- df_lhs %>% mutate(name=factor(name,levels=setdiff(varnames_all,c("preP_t","L_t"))),
                  categ=factor(case_when(grepl("L_",name) ~ "latent",
                         grepl("pre",name) ~ "preclinical",
                         grepl("P_u|EP_u",name) ~ "clinical-untreated",
                         grepl("P_t|EP_t",name) ~ "clinical-treated",
                         grepl("R_",name) ~ "recovered",
                         TRUE ~ "S"), 
                         levels=c("S","latent","preclinical",
                                  "clinical-untreated","clinical-treated","recovered")) ) %>%
  group_by(categ) %>% mutate(rank_categ=as.numeric(factor(name)))
# plot
df_r0_lhs_plot %>%
ggplot(aes(x=R0,y=prop_pop,color=factor(rank_categ),fill=factor(rank_categ))) + 
  geom_point(alpha=1/2) + geom_smooth(alpha=1/20) +
  facet_wrap(~categ,scales="free_y") + 
  geom_label(data=df_r0_lhs_plot %>% group_by(name,categ,rank_categ) %>% summarise(prop_pop=median(prop_pop)),
            aes(x=ifelse(rank_categ==1,1.2,6),y=prop_pop,label=name),size=6,alpha=1/2,fill="white") + # color="black",
  scale_color_manual(values = c("blue","red")) + scale_fill_manual(values = c("blue","red")) + scale_y_log10() + 
  ylab("proportion population") + theme_bw() + standard_theme + theme(legend.position="none")
# save
ggsave(paste0("output/ODE_tests/LHS/R0_state_vars.png"),width=28,height=15,units="cm")

# parameters vs stat var values
for (k_par_plot in 1:length(sensit_params)) {
LHS_plot_by_param <- left_join(df_lhs, LHS_params %>% data.frame() %>% mutate(k_par=row_number()) ) %>%
  pivot_longer(!c(R0,k_par,N_t,name,value,prop_pop),names_to = "parname",values_to = "parvalue") %>%
  relocate(c(parname,parvalue),.before = name) %>%
  mutate(name=factor(name,levels=setdiff(varnames_all,c("preP_t","L_t"))),
         categ=factor(case_when(grepl("L_",name) ~ "latent",
                                grepl("pre",name) ~ "preclinical",
                                grepl("P_u|EP_u",name) ~ "clinical-untreated",
                                grepl("P_t|EP_t",name) ~ "clinical-treated",
                                grepl("R_",name) ~ "recovered",
                                TRUE ~ "S"), 
                      levels=c("S","latent","preclinical",
                               "clinical-untreated","clinical-treated","recovered")) ) %>%
  group_by(categ) %>% mutate(rank_categ=as.numeric(factor(name))) %>%
  filter(parname %in% sensit_params[k_par_plot]) 
#
xx <- LHS_plot_by_param %>% group_by(name,categ) %>% filter(parname %in% sensit_params[k_par_plot]) %>%
  summarise(prop_pop=median(prop_pop),rank_categ=unique(rank_categ),
            parvalue=ifelse(rank_categ==1,max(1.1*min(parvalue),0.1),max(parvalue)*0.9)) %>%
  mutate(parvalue=ifelse(grepl("alpha|prop",sensit_params[k_par_plot]),parvalue,log2(parvalue)))
# plot
LHS_plot_by_param %>% rowwise() %>%
  mutate(parvalue=ifelse(grepl("alpha|prop",sensit_params[k_par_plot]),parvalue,log2(parvalue))) %>%
ggplot(aes(x=parvalue, # 
           y=prop_pop,color=factor(rank_categ))) + geom_point(alpha=1/5) + 
  geom_smooth(method=lm) + #add linear trend line
  facet_wrap(~categ,scales="free") + 
  geom_text(data=xx, aes(x=parvalue,y=prop_pop,label=as.character(name)),size=6) +
  scale_color_manual(values = c("blue","red")) + scale_y_log10() + 
  xlab(paste0(sensit_params[k_par_plot],ifelse(grepl("alpha|prop",sensit_params[k_par_plot]),""," (log2)"))) +
  theme_bw() + standard_theme + theme(legend.position="none") # 
# save
ggsave(paste0("output/ODE_tests/LHS/y_log/",sensit_params[k_par_plot],".png"),width=24,height=15,units="cm")
}

### ### ### ### ###
# one-dimensional param scans

scan_steps <- 50; scan_log2_max <- 5
k_scan_parset <- 2
scan_params <- list(c("alpha","beta","delta_P","prop_L_f","prop_pulm","sigma_F","sigma_S","zeta_P"),
        c("r_test_L","zeta_EP","phi_pre","phi_P","phi_EP",
          "delta_EP","tau_A","tau_L","theta","rho","p_relapse"))[[k_scan_parset]]
latent_test_rate_median <- 1/10
par_ranges <- list()
for (k_par in 1:length(scan_params)){
  x <- params_TB_nonlin_noagestruct_ODE[scan_params[k_par]]
  if (names(x) %in% "r_test_L") { x <- latent_test_rate_median; names(x) <-scan_params[k_par]  }
  if (grepl(c("alpha|prop_L_f|prop_pulm|theta|p_relapse"),names(x)) ) {
    par_ranges[[k_par]] <- c(2^seq.int(log2(x),log2(0.99),length.out=scan_steps-1),
                             x*(2^seq.int(0,-scan_log2_max,length.out=scan_steps)))
    par_ranges[[k_par]][1] <- as.numeric(x)
    } else {
      par_ranges[[k_par]] <- c(x*(2^seq.int(0,scan_log2_max,length.out=scan_steps)),
                               x*(2^seq.int(0,-scan_log2_max,length.out=scan_steps))) }
  if (k_par==length(scan_params)) { names(par_ranges) <- names(params_TB_nonlin_noagestruct_ODE[scan_params]) }
}

# solution at median param set
param_vect_median <- params_TB_nonlin_noagestruct_ODE; 
if (k_scan_parset==2) {param_vect_median["r_test_L"] <- latent_test_rate_median }
xx <- ode(y=list(c(init_cond_statevars,init_incid),c(NA,init_incid))[[1]],
          times=seq(0,2e3,by=1/12), func=TB_nonlin_noagestruct_ODE, parms=param_vect_median)
xx %>% data.frame %>% pivot_longer(!time) %>% filter(name %in% varnames_all) %>% ggplot(aes(x=time,y=value)) + 
  geom_line() + facet_wrap(~name,scales = "free_y") + theme_bw()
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
  V_matr_subs <- t(lapply(1:length(V_matr_rows_sym), function(row_i)
    unlist(lapply(1:length(V_matr_rows_sym), function(col_j)
      with(data = as.list(param_vect),
           eval(V_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame())
  F_matr_subs <- t(lapply(1:length(F_matr_rows_sym), function(row_i)
    unlist(lapply(1:length(F_matr_rows_sym), function(col_j)
      with(data=as.list(c(param_vect,"S"=1,"R_t"=0)),
           eval(F_matr_rows_sym[[row_i]][[col_j]])) )) ) %>% data.frame())
  # calc NGM and R0
  NGM_subs <- F_matr_subs %*% inv(V_matr_subs); R0_vals[k_par_val] <- max(eigen(NGM_subs)$values)
  
} # scan of param values
  list_all_stat_sols[[k_par_name]] <- stat_sols %>% bind_rows() %>% 
                          mutate(R0=R0_vals,parname=names(par_ranges)[k_par_name], 
                                 parvalue=par_ranges[[k_par_name]])
  message(paste0(k_par_name, " ", names(par_ranges)[k_par_name]))
}

# PLOT
df_all_stat_sols_parscan <- list_all_stat_sols %>% bind_rows() %>% mutate(n_par=row_number()) %>% filter(R0>1 & R0<4) %>% 
  pivot_longer(!c(parname,parvalue,n_par)) %>% group_by(n_par) %>% # R0,
  mutate(N_t=sum(value[name %in% varnames_all]), prop_pop=ifelse(name %in% varnames_all,value/N_t,value)) %>%
  filter(!name %in% c("L_t","preP_t")) %>%
  mutate(name=factor(name,levels=c(varnames_all,"R0")),
         categ=factor(case_when(grepl("L_",name) ~ "latent",
                                grepl("pre",name) ~ "preclinical",
                                grepl("P_u|EP_u",name) ~ "clinical\nuntreated",
                                grepl("P_t|EP_t",name) ~ "clinical\ntreated",
                                grepl("R_",name) ~ "recovered",
                                grepl("R0",name) ~ "R0",
                                TRUE ~ "S"),
                      levels=c("S","latent","preclinical",
                               "clinical\nuntreated","clinical\ntreated","recovered","R0")) )
# labels
df_labels <- df_all_stat_sols_parscan %>% filter(parname %in% sort(scan_params)[1]) %>% group_by(categ) %>%
  mutate(n_var=length(unique(name)),rank=as.numeric(factor(as.character(name)))) %>%
  filter(n_var>1) %>% group_by(categ,name,parname) %>% 
  summarise(prop_pop=median(prop_pop),rank=unique(rank)) %>%
  mutate(parname=sort(scan_params)[rank], 
         x_val=ifelse(grepl(parname,sort(scan_params)[1]),-1+(k_scan_parset-1),ifelse(k_scan_parset==1,2.5,-2)),
         prop_pop=min(c(prop_pop*ifelse(rank==1,1/5,1/4),1)))

# PLOT
df_all_stat_sols_parscan %>% 
  group_by(categ) %>% mutate(rank=as.numeric(factor(as.character(name)))) %>%
ggplot(aes(x=log2(parvalue),y=prop_pop,color=factor(rank),group=name)) + 
  geom_line(linewidth=1.02) + facet_grid(categ~parname,scales="free") +
  geom_text(data=df_labels,aes(x=x_val,y=prop_pop,label=name),size=3) +
  xlab("log2(parameter value)") + ylab("fraction of popul") + scale_y_log10() + # 
  theme_bw() + standard_theme + theme(legend.position="none",
      axis.text.x=element_text(size=8),axis.text.y=element_text(size=7))
# SAVE
ggsave(paste0("output/ODE_tests/stat_sol_param_scan",ifelse(k_scan_parset==1,"_R0_sensit","_others"),".png"),
       width=32,height=18,units="cm")

