# analytical inflow model

# inflow of newly arrived: ---> L_FD(i), by rate lambda(i)
# ageing of someone newly arrived: L_FD(i) ---> L_DD(i+1), by rate delta
# ageing of someone already in country: L_DD(i) ---> L_DD(i+1), by rate delta
# rate of progression to disease: sigma

sigma_val = 1/10
max_age=80
n_ag = 10
delta_val=n_ag/max_age # 5-year age groups
lambda_vals = (1:n_ag)*(n_ag:1)/64 # rep(1,n_ag) # 
D_delta = delta_val/(delta_val+sigma_val)
  
L_FD = lambda_vals/(sigma_val+delta_val)
L_DD = (1/(sigma_val+delta_val))*unlist(lapply(
  1:n_ag, function(x) ifelse(x<2,0,sum(lambda_vals[1:(x-1)]*D_delta^((x-1):1))) ))

if (max(L_FD)>max(L_DD)) {
  plot(L_FD,type = "b",col="blue",ylim=c(0,1.01*max(L_FD))); lines(L_DD,col="red",type="b")
} else {
  plot(L_DD,col="red",type="b",ylim=c(0,1.01*max(L_DD))); lines(L_FD,type="b",col="blue")
}

# the prob here is that we don't have history beyond new immigr vs already in country
# for this we need an ODE where we have both absolute age and time since immigr
#
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ODE system with both absolute age and time since immigr

linear_age_timefromimmigr_ODE <- function(time, state_vars, params,forcing_immigr) {
  with(as.list(c(state_vars,params)),{
    # output derivatives
    dx_dt <- inflow_vect*forcing_immigr(time) + (K_progr + K_age) %*% state_vars
    return(list(dx_dt))
  })
}
# create a matrix
fcn_create_matrix <- function(max_age,max_t_fromimmigr,age_bracket_size,
                              lambda_vect,sigma_vect) {

  n_age_compartm <- length(seq.default(from=0,to=max_age,by=age_bracket_size))-1
  n_timefromimmigr_compartm <- length(seq.default(from=0,to=max_t_fromimmigr,by=age_bracket_size))-1
  n_dim <- n_age_compartm*n_timefromimmigr_compartm
  delta_vect <- rep(1/age_bracket_size,n_dim)
  K_age = matrix(0,n_dim,n_dim); K_progr=matrix(0,n_dim,n_dim); K_emigr=matrix(0,n_dim,n_dim)
  for (k_age_targ in 2:n_age_compartm) {
    for (k_t_imm_targ in 2:n_timefromimmigr_compartm) {
      linear_ind_targ <- (k_t_imm_targ-1)*n_age_compartm + k_age_targ
      linear_ind_source <- (k_t_imm_targ-2)*n_age_compartm + k_age_targ-1
      K_age[linear_ind_targ,linear_ind_source] <- 1/age_bracket_size
    }
  }
  diag(K_age) = (-delta_vect)
  diag(K_progr) <- -rep(sigma_vect,n_timefromimmigr_compartm)
  # diag(K_emigr) <- -rep(emigr_rate,n_dim)
  params <- list(inflow_vect=matrix(c(lambda_vect,rep(0,n_dim-n_age_compartm)),ncol=1),
                 K_age=K_age,K_progr=K_progr)
  return(params)
}

# parameters
max_agelim <- 90
age_resol <- 5
tot_immigr <- c(2500,20e3,30e3,10e3,1e3,500,100,10)
age_distr <- approx(x=seq_along(tot_immigr),
                    y=tot_immigr,n=max_agelim/age_resol)$y
age_distr <- age_distr/(sum(age_distr)/sum(tot_immigr))
# uniform or age dependent preval rate
if (F) { 
preval_rate = 1/4} else {
  ff <- function() {
  cumul_attack_rate <- 1 - exp(-(0:(max_agelim/age_resol-1))/8)
  preval_rate <- (cumul_attack_rate/max(cumul_attack_rate))*1/4 
  return(preval_rate)
  }
  preval_rate <- ff()
}
prop_LT = 1/10
sigma_val=1/10
params <- fcn_create_matrix(max_age=max_agelim,max_t_fromimmigr=60,age_bracket_size=5, 
                            lambda_vect=age_distr*preval_rate*prop_LT, # (1:30)*((30:1)-1)
                            sigma_vect=rep(1/10,max_agelim/age_resol))

# run ODE
max_t = 60
times = 0:max_t
immigr_trend <- approxfun(x=times,
                       y=c(rep(1/3,40),seq.default(1/3,1,length.out=21)), rule=2)

solution_age_tfrom_imm <- ode(y=rep(0,nrow(params$inflow_vect)), times=times, 
                              func=linear_age_timefromimmigr_ODE, parms=params,
                              forcing_immigr=immigr_trend)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot 

solution_age_tfrom_imm %>% data.frame() %>%
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol)),
         t_imm=paste0((n_t_imm-1)*age_resol,"-",n_t_imm*age_resol),
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age=paste0((agegroup-1)*age_resol,"-",agegroup*age_resol),
         age=factor(age,levels=unique(age))) %>%
ggplot(aes(x=time,y=value*sigma_val,group=n_t_imm,color=n_t_imm)) + geom_line() + # *prop_LT
  facet_wrap(~age,scales="free_y") + ylab("# cases") + theme_bw()
  
# cumulative
solution_age_tfrom_imm_aggr <- solution_age_tfrom_imm %>% data.frame() %>% 
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol)),
         t_imm=paste0((n_t_imm-1)*age_resol,"-",n_t_imm*age_resol),
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age=paste0("[",(agegroup-1)*age_resol,"-",agegroup*age_resol,")"),
         agegroup=ifelse(agegroup>16,17,agegroup),
         age=ifelse(agegroup>16,"80+",age)) %>%
  filter(time>(max_t-12)) %>%
  group_by(n_t_imm,age,agegroup) %>%
  # INCIDENT cases: # ppl in age/t-since group x progression rate
  summarise(value=sum(value)*sigma_val) %>%
  ungroup() %>% arrange(n_t_imm,agegroup) %>%
  mutate(age=factor(age,levels=unique(age)))
# filter(n_t_imm<10) %>%

# plot
solution_age_tfrom_imm_aggr %>%
ggplot(aes(x=n_t_imm*age_resol,y=value)) + # *prop_LT
  geom_line() + geom_point(size=2) +
  facet_wrap(~age,scales="free_y") + scale_y_continuous(limits=c(0,NA)) +
  xlab("yrs since immigr") + ylab("Σ cases in last 10 yrs") + 
  theme_bw() + standard_theme
# save
ggsave("output/ODEs/time_since_immigr/cumul_cases_age_tfromimmigr.png",
       width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# compare to ETS data
# lets take India
ETS_total_TB_cases <- read_csv("data/ETS files/ETS_total_TB_cases.csv")
ETS_aggr <- ETS_total_TB_cases %>%
  filter(grepl("India",ethgrp) & ukborn %in% "non_uk_born") %>%
  group_by(age_grp5) %>%
  summarise(value=sum(n)) %>%
  mutate(age_max=as.numeric(gsub(".*,","",gsub(")","",age_grp5))),
         age_max=ifelse(age_max>80,80,age_max),
         age_grp5=ifelse(age_max>=80,"80+",age_grp5)) %>%
  group_by(age_max,age_grp5) %>%
  summarise(value=sum(value)) %>%
  mutate(age_grp5=reorder(age_grp5,age_max),
         age=factor(gsub(",","-",age_grp5)))
# plot
ETS_aggr %>%
ggplot(aes(x=age_grp5,y=value,group=1)) + 
  geom_point() + geom_line() +
  theme_bw() + standard_theme + ggtitle("ETS cases 2006-2020: foreign-born Indians")
ggsave("output/ODEs/time_since_immigr/ETS_cumul_cases_age.png",
       width=44,height=22,units="cm")

# by time since entry
ETS_time_since_entry <- read_csv("data/ETS files/ETS_time_since_entry.csv")

ETS_time_since_entry_aggr <- ETS_time_since_entry %>% 
  filter(!is.na(timesinceent) & !is.na(age) & 
           grepl("Indian|Bangl|Black_Afr|Pakist",ethgrp)) %>% # 
  mutate(age_grp5_num=floor(age/5),
         age_grp5=paste0("[",age_grp5_num*5,"-",(age_grp5_num+1)*5,")"),
         age_grp5=ifelse(age_grp5_num>15,"80+",age_grp5),
         age_grp5=reorder(age_grp5,age_grp5_num),
         yr_since_imm=floor(timesinceent/5)*5+5,
         yr_since_imm=ifelse(yr_since_imm>60,60,yr_since_imm)) %>%
  group_by(age_grp5,yr_since_imm,ethgrp) %>%
  summarise(n=sum(n)) %>%
  group_by(age_grp5,ethgrp) %>%
  mutate(n_norm=n/sum(n),
         n_sum=ifelse(yr_since_imm==max(yr_since_imm),sum(n),NA)) %>%
  group_by(age_grp5) %>% mutate(n_max=max(n_norm))
# plot
sel_var <- c("n","n_norm")[1]
ETS_time_since_entry_aggr %>%
ggplot(aes(x=yr_since_imm,y=get(sel_var),fill=ethgrp,color=ethgrp,group=ethgrp)) + 
  geom_line() + geom_point() +
  geom_point(data=ETS_time_since_entry_aggr %>% filter(yr_since_imm==max(yr_since_imm)) %>%
               mutate(n_norm=0.3,n=100),color=NA) +
  # geom_bar(stat = "identity",position = "dodge") +
  # geom_text(aes(x=50,label=n_sum,y=n_max-as.numeric(factor(ethgrp))/20)) +
  facet_wrap(~age_grp5,scales = "free_y") + 
  scale_y_continuous(limits = c(0,NA)) +
  xlab("years since entry") + ylab(sel_var) +
  theme_bw() + standard_theme + theme(legend.position="top")
# ETS time since entry
ggsave(paste0("output/ODEs/time_since_immigr/ETS_cumul_cases_yr_since_imm_allethn_",sel_var,".png"),
       width=44,height=22,units="cm")

# together with model
# scaling factors
scaling_fact_per_agegr <- left_join(solution_age_tfrom_imm_aggr %>% 
  rename(age_grp5=age) %>% mutate(yr_since_imm=5*n_t_imm),
  ETS_time_since_entry_aggr) %>% 
  mutate(r_simul_data=value/n) %>%
  select(age_grp5,yr_since_imm,r_simul_data) %>%
  filter(yr_since_imm==5)

bind_rows(solution_age_tfrom_imm_aggr %>% 
            rename(age_grp5=age,n=value) %>%
  mutate(yr_since_imm=5*n_t_imm,type="simul",n=5*n),
  # n=n/scaling_fact_per_agegr$r_simul_data[
  # scaling_fact_per_agegr$age_grp5 %in% age_grp5]
  ETS_time_since_entry_aggr %>% mutate(type="data")) %>%
ggplot(aes(x=yr_since_imm,y=n,color=type)) + 
  geom_line() + geom_point() +
  facet_wrap(~age_grp5,scales = "free_y") + 
  scale_y_continuous(limits = c(0,NA)) +
  xlab("years since entry") + theme_bw() + standard_theme
# save
ggsave("output/ODEs/time_since_immigr/ETS_cumul_cases_comp_with_model_yr_since_imm.png",
       width=44,height=22,units="cm")


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# cumulative over time span
xx <- solution_age_tfrom_imm %>% data.frame() %>% 
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol)),
         t_imm=paste0((n_t_imm-1)*age_resol,"-",n_t_imm*age_resol),
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age=paste0("[",(agegroup-1)*age_resol,"-",agegroup*age_resol,")"),
         agegroup=ifelse(agegroup>=16,16,agegroup),
         age=ifelse(agegroup>=16,"80+",age)) %>%
  filter(time>(max_t-12)) %>%
  group_by(n_t_imm,age,agegroup) %>%
  summarise(value=sum(value)) %>%
  ungroup() %>% arrange(n_t_imm,agegroup) %>%
  mutate(age=factor(age,levels=unique(age)),
         scaled_value=value*sigma_val) %>% # *prop_LT
  group_by(age) %>%
  mutate(total=sum(scaled_value),total=ifelse(n_t_imm==min(n_t_imm),total,NA)) %>%
  filter(n_t_imm<10) 

xx %>% rowwise() %>%
  mutate(data=ETS_aggr$value[ETS_aggr$age %in% age]) %>%
  mutate(data=ifelse(is.na(total),NA,data)) %>%
ggplot(aes(x=age,group=n_t_imm)) + #
  # geom_line(aes(y=scaled_value,color=n_t_imm*age_resol)) + 
  geom_line(aes(y=total,color="simulated cases (cumulative)")) +
  geom_point(aes(y=total,color="simulated cases (cumulative)"),size=2) +
  geom_point(aes(y=data,color="ETS (cumulative)"),size=2) +
  geom_line(aes(y=data,color="ETS (cumulative)")) +
  scale_color_manual(values=c("simulated cases (cumulative)"="black","ETS (cumulative)"="red")) + 
  xlab("age") + ylab("Σ cases in last 12 yrs") + 
  labs(color="") + ggtitle("foreign-born Indians 2006-2018") + # time since immigr
  theme_bw() + standard_theme + theme(legend.position="top")
# save
ggsave("output/ODEs/time_since_immigr/cumul_cases_age.png",width=33,height=18,units="cm")


### ### ### ### ### ### ### ###
# linear system test
# Define the initial conditions
# n_dim=6e2; initial_state <- runif(n_dim, min=0,max=1); initial_state=initial_state/sum(initial_state)
# K_matr <- matrix(0,nrow=n_dim, ncol=n_dim)
# # add edges (flows)
# for (n_c in 1:n_dim) {
#   nonzero_rows <- sample(1:n_dim, size=sample(0:(0.1*n_dim),size=1),replace=F) %>% unique %>% sort
#   K_matr[nonzero_rows,n_c] <- runif(length(nonzero_rows), min=0, max=1)
#   K_matr[n_c,n_c] <- 0; K_matr[n_c,n_c] <- -sum(K_matr[,n_c])
# }
# # ODE system
# lin_ode_system <- function(time, state, parameters) {
#   K <- parameters$K # omega <- parameters["omega"]
#   # Return the derivatives
#   dX = K %*% state; return(list(dX)) }
# # Define the time span
# times <- seq(0, 3, by = 1/100)
# solution <- ode(y=initial_state, times=times, func=lin_ode_system, parms=list(K=K_matr))
### ### ### ### ### ### ### ###
