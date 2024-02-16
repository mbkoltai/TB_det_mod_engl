### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Domestic prevalence model for source countries
#
# For immigration inflows we need to have proportion of 
# latent cases in the slow vs fast (latent; Ls and Lf) compartments.
# For this, we need a model of Ls/Lf prevalence
# in the country of origin (here India). 
# Model below is a catalytic model with declining FoI,
# and susceptible population modelled as ~
# [total population per age group] x exp(-alpha_age*i_age_group)*exp(-foi)
# rate of infections ~ susceptibles*foi.
# progression from latents to disease is constant by age for fast,
# and (can be set to) higher for age groups above 60
#
# ODE system with two latent classes, 
# time-dependent FoI, pop sizes as external input

# flag_preval_decay <- T
# decay coeff estimate:
# https://www.thelancet.com/journals/laninf/article/PIIS1473-3099(18)30625-X/fulltext
# estimates -1.7%/yr for 1990-2006, -1.8%/yr decay for 2006-2016
# prod(c(rep((100-1.7)/100,16), rep((100-1.8)/100,10))) -> 63.38% of init value
# -(params$max_t/26)*log(0.6338276) -> coeff=1.227634
# sigma_S_vect

india_pop_age_struct <- left_join(
  popF %>% filter(grepl("India",name)) %>% select(!country_code) %>%
    pivot_longer(!c(age,name),names_to = "year") %>% rename(value_F=value),
  popM %>% filter(grepl("India",name)) %>% select(!country_code) %>%
    pivot_longer(!c(age,name),names_to = "year") %>% rename(value_M=value)) %>%
  mutate(value=value_M+value_F,
         age_num=as.numeric(factor(age,levels=unique(age)))) %>%
  mutate(age=ifelse(age_num>17,"85+",age)) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) %>% rowwise() %>%
  mutate(age_num=1+as.numeric(strsplit(age,split="\\-|\\+")[[1]][1])/5) %>%
  arrange(year,age_num)
# forcing function
fcn_india_agedistrib <- lapply(unique(india_pop_age_struct$age_num), 
        function(x) approxfun(
          x=as.numeric(unique(india_pop_age_struct$year))-1950,
          y=india_pop_age_struct$value[india_pop_age_struct$age_num %in% x], rule=2) )
# split 5yr age groups to 2.5yr-groups
plot(seq.default(2.5,87.5,5),unlist(lapply(1:length(fcn_india_agedistrib),
                                           function(x) fcn_india_agedistrib[[x]](0) ) ),type="b")
ss <- smooth.spline(seq.default(2.5,87.5,by=5), 
                    unlist(lapply(1:length(fcn_india_agedistrib), 
                    function(x) fcn_india_agedistrib[[x]](0))) )
points(seq.default(1.25,88.75,2.5),
       predict(object=ss,x=seq.default(1.25,88.75,2.5))$y,type="b",col="blue")

finer_age_resol <- seq.default(1.25,88.75,2.5)
split_pop_props <- lapply(0:70, function(t) ( (predict(object=smooth.spline(seq.default(2.5,87.5,by=5), 
                      unlist(lapply(1:length(fcn_india_agedistrib), 
                        function(x) fcn_india_agedistrib[[x]](t))) ),
                           x=finer_age_resol)$y)/(rep(sapply(seq(1,length(finer_age_resol),by=2), 
             function(x) sum(predict(object=smooth.spline(seq.default(2.5,87.5,by=5), 
                           unlist(lapply(1:length(fcn_india_agedistrib), 
                            function(x) fcn_india_agedistrib[[x]](t))) ),
                                     x=finer_age_resol)$y[x:(x+1)])),each=2)) ) )
to_split_pop_sizes <- lapply(0:70, function(t_x) unlist(lapply(1:length(fcn_india_agedistrib), 
              function(x) rep(fcn_india_agedistrib[[x]](t_x),2) ) ))

# plot(seq.default(1.25,88.75,2.5), unlist(lapply(1:length(fcn_india_agedistrib), 
#              function(x) rep(fcn_india_agedistrib[[x]](0),2) ) )*split_pop_props,type="b")

# we need to break the 5-yr brackets into 2.5-yr
# matrix of pop size values
matr_india_agestruct <- t(bind_cols(lapply((0:70)+1, function(x) 
  to_split_pop_sizes[[x]]*split_pop_props[[x]] ) )) %>% as.matrix()
rownames(matr_india_agestruct) <- c()
# plot
data.frame(year=1950:2020,matr_india_agestruct) %>%
  filter(year %% 3==0) %>%
  pivot_longer(!year) %>% 
  mutate(age=as.numeric(gsub("X","",name))*2.5,decade=floor(year/10)*10) %>%
ggplot(aes(x=age,y=value/1e3,group=year,color=factor(year-decade))) + 
  facet_wrap(~decade,scales = "free_y") +
  geom_line() + geom_point(size=1/3,shape=21) + ylab("million") +
  theme_bw() + standard_theme

# death rates
india_annual_deaths_by_age <- left_join(
  read_csv("data/mortality/annual-deaths-by-age.csv") %>%
    filter(grepl("India",Entity)) %>% select(!c(Code)) %>%
    pivot_longer(!c(Entity,Year),names_to = "agegroup") %>%
    mutate(agegroup=str_extract(agegroup,"(?<=Age: )\\d+-\\d+|\\d+\\+"),
           agegroup=factor(agegroup,levels=unique(agegroup)),
           age_num=as.numeric(agegroup),
           agegroup=ifelse(age_num>17,"85+",as.character(agegroup)),
           age_num=ifelse(age_num>17,18,age_num)) %>%
    group_by(Entity,Year,age_num,agegroup) %>%
    summarise(value=sum(value)) %>% # ungroup() %>%
    mutate(agegroup=reorder(agegroup,age_num)) %>% filter(Year<=2020),
  # pop sizes by yr
  india_pop_age_struct %>% select(!age) %>% 
    rename(Year=year,pop=value) %>% 
    mutate(pop=pop*1e3,Year=as.numeric(Year)) ) %>%
  mutate(rate_per_cap=value/pop)
# bind_rows(lapply(1:18, function(x) 
#   data.frame(Year=1950:2020,age_num=x,
#              pop=pop_params$pop_forcing[[x]](0:70)*1e3)))
# forcing function (deaths)
fcn_india_death_rate_byage <- lapply(unique(india_annual_deaths_by_age$age_num), 
                                     function(x) approxfun(
        x=as.numeric(unique(india_annual_deaths_by_age$Year))-1950,
        y=india_annual_deaths_by_age$rate_per_cap[india_annual_deaths_by_age$age_num %in% x],
        rule=2) )
# by year
fcn_india_death_rate_by_year <- lapply(unique(india_annual_deaths_by_age$Year), 
              function(x) approxfun(
                x=unique(india_annual_deaths_by_age$age_num),
                y=unlist(lapply(unique(india_annual_deaths_by_age$age_num), function(x_age)
                         fcn_india_death_rate_byage[[x_age]](x-1950))),rule=1) )
# values in matrix
matr_india_deaths_by_age <- t(bind_cols(
  lapply(1:length(unique(india_annual_deaths_by_age$Year)),
         function(x_yr) smooth.spline(
           x=1:(2*(max(india_annual_deaths_by_age$age_num))),
           y=rep(fcn_india_death_rate_by_year[[x_yr]](1:max(india_annual_deaths_by_age$age_num)),each=2),
            nknots=2*max(india_annual_deaths_by_age$age_num))$y) )) %>% as.matrix()
colnames(matr_india_deaths_by_age) <- c()
# lapply(1:length(fcn_india_death_rate_byage), function(x)
#   matrix(rep(fcn_india_death_rate_byage[[x]](0:70),2),ncol=2))

# FORCE OF INFECTION
source("ODEs/inflow_progr_immigr/foi_estimates.R")
v_foi <- list(ARI_dodd2016,pred_nls/pred_nls[1])[[1]]
if (any(is.na(v_foi))) {
  # from https://ourworldindata.org/grapher/incidence-of-tuberculosis-sdgs
  v_foi[is.na(v_foi)] <- tail(v_foi[!is.na(v_foi)],1)*c(217,208,202,197)/225
}
# params
pop_params <- list(n_age=36,d_age=2.5,t_max=70,
                   alpha_age=1/3, # alpha_time=1/6,
                   p_F=0.4,sigma_F=1/10,sigma_S_val=1/100,
                   m_india_agestruct=matr_india_agestruct,
                   m_india_deaths_by_age=matr_india_deaths_by_age,
                   vect_foi=v_foi/v_foi[1],foi_init=1/50,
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

# plot L_s, L_f dynamics
# plot_flag=F
if (F){
# dynamics of rates
init_equil %>% filter(time>1) %>%
ggplot(aes(x=year,y=rate_per_cap*100,group=L_type,color=L_type)) + 
  geom_line() + # geom_point() + 
  facet_wrap(~age) + 
  xlab("") + ylab("% latent (of pop. group)") + scale_y_log10(limits=c(NA,1e2)) + 
  theme_bw() + standard_theme

# plot final distrib
init_equil %>% filter(time==max(time,na.rm=T)) %>%
  group_by(age) %>% 
  mutate(ratio_slow_fast=ifelse(L_type %in% "L_s",
                                value[L_type %in% "L_s"]/value[L_type %in% "L_f"],NA)) %>%
  select(age,L_type,rate_per_cap,ratio_slow_fast) %>% 
  rename(`percentage latent`=rate_per_cap) %>%
  pivot_longer(c(`percentage latent`,ratio_slow_fast)) %>%
ggplot(aes(x=age,y=value*ifelse(grepl("percentage",name),100,1),group=L_type,color=L_type)) + 
  geom_line() + geom_point() + facet_wrap(~name,scales="free_y") + 
  xlab("") + ylab("") + scale_y_log10(breaks=round(10^((0:4)/2),1)) + # limits=c(NA,1)
  theme_bw() + standard_theme
# save
if (F) {
  # pF0.3_FoI0.01_sigmaS0.01
  dom_folder <- paste0("output/ODEs/time_since_immigr/india_domestic/pF_",
        pop_params$p_F,"_FoIinit",pop_params$foi_init,"_sigmaS",pop_params$sigma_S_val,"/")
ggsave(paste0(dom_folder,"Ls_Lf_ratio_fixed_age_distrib_1950.png"),
         width=33,height=16,units="cm") }

# # plot L_s, L_f ratio dynamics
# init_equil %>% select(!c(rate_per_cap,pop,name)) %>% filter(time>0) %>%
#   pivot_wider(names_from = L_type,values_from = value) %>%
#   mutate(ratio=L_s/L_f) %>%
#   ggplot(aes(x=year,y=ratio,group=age,color=age_num)) + geom_line() + # facet_wrap(~age) + 
#   xlab("") + ylab("prop. latent") + scale_y_continuous(limits=c(0,NA),breaks=(0:15)*10) + 
#   theme_bw() + standard_theme

}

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
# tic(); ode_sol_Ls_Lf <- ode(y=(init_equil %>% filter(time==max(time)))$value, 
#                      times=0:pop_params$t_max,
#                      func=ode_fast_slow_latent_exp_FoI, parms=pop_params); toc()
# process output, calculate rates per pop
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
# n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
# inspect
if (F) {
View(sol_latent_fast_slow_decl_foi %>% 
          select(!c(name,age_num,pop,value,time)) %>% 
          pivot_wider(names_from=L_type,values_from=rate_per_cap) )    }

# plot L_s and L_f rates (% pop), by age groups
# x:time, y: rates, connected by age groups (across years)
if (F){
sol_latent_fast_slow_decl_foi %>%
ggplot(aes(x=year,y=100*rate_per_cap,group=L_type,color=L_type)) + 
  facet_wrap(~age) + geom_line() + 
  xlab("") + ylab("% of pop latent") +
  scale_y_log10(limits=c(NA,100)) + 
  theme_bw() + standard_theme
# save
ggsave(paste0(dom_folder,"Ls_Lf_rates_1950_2020_age_distrib.png"),
       width=33,height=22,units="cm")
}

if (F) {
  # x:time, y: rates, connected by YEARS (across agegroups), facets: L_type
sol_latent_fast_slow_decl_foi %>%
  filter(year %in% c(1950+(0:3)*20,2019)) %>% # mutate(age_year=paste0(age,"_",year)) %>%
ggplot(aes(x=age,y=100*rate_per_cap,color=factor(year),group=year)) + 
  facet_wrap(~L_type,scales="free_y") + 
  geom_point() + geom_line() +
  # geom_point(data=data.frame(year=1950,L_type=c("L_s","L_f"),
  #                            rate_per_cap=0,age="[0,5)"),color=NA) +
  scale_color_manual(values=colorRampPalette(colors=c("blue","red"))(length(c(1950+(0:3)*20,2019)))) +
  xlab("") + ylab("% of pop latent") + # scale_y_log10() + 
  theme_bw() + standard_theme #  + theme(legend.position="top")
# save
ggsave(paste0(dom_folder,"Ls_Lf_preval_rates_age_distrib_byyears.png"),
         width=33,height=22,units="cm")
}

if (F) {
  # ALL LATENTS 
sel_var <- c("rate_per_cap","incid_per_100k")[2]
# x:time, y: rates, connected by YEARS (across agegroups), facets: L_type
sol_latent_fast_slow_decl_foi %>% 
  filter(year %in% c(seq.default(1950,2010,by=10),2019)) %>% rowwise() %>% 
  mutate(incid_per_100k=1e5*rate_per_cap*ifelse(L_type %in% "L_s",
                pop_params$sigma_S[age_num],pop_params$sigma_F)) %>%
ggplot(aes(x=age,y=ifelse(grepl("rate",sel_var),100,1)*get(sel_var),
           fill=factor(L_type),group=L_type)) + 
    facet_wrap(~year) + # ,scales="free_y"
    geom_area(position = "stack") +
    xlab("") + ylab(ifelse(grepl("rate",sel_var),"% of pop latent","cases per 100k pop")) + 
    scale_x_discrete(expand=expansion(0.01,0),breaks=show_every_nth(n=3)) + theme_bw() + standard_theme
  # save
  ggsave(paste0(dom_folder,"Ls_Lf_",sel_var,"_age_distrib_byyears.png"),
         width=33,height=22,units="cm")
  
# L_t incid
sol_latent_fast_slow_decl_foi %>%
  filter(year %in% c(seq.default(1950,2010,by=20),2019) ) %>% 
  rowwise() %>%
  mutate(incid_cases=value*ifelse(
           L_type %in% "L_s",pop_params$sigma_S[age_num],pop_params$sigma_F)) %>%
  group_by(age,year) %>%
  summarise(incid_per_100k=1e5*sum(incid_cases)/unique(pop)) %>%
ggplot(aes(x=age,y=incid_per_100k,color=factor(year),group=year)) + 
    geom_line() + geom_point() +
    scale_color_manual(values=colorRampPalette(colors=c("blue","red"))(
      length(c(seq.default(1950,2010,by=20),2019)))) +
    xlab("") + ylab(ifelse(grepl("rate",sel_var),"% of pop latent","cases per 100k pop")) + 
    scale_x_discrete(expand=expansion(0.01,0)) + theme_bw() + standard_theme
# save
ggsave(paste0(dom_folder,"Lt_incid_age_distrib_byyears.png"),
       width=33,height=22,units="cm")
}

if (F) {
# age distrib changing in time (x:age groups, y: rates, color: time, facets: Ls/Lf)
sol_latent_fast_slow_decl_foi %>%
  filter(year %% 10 == 0) %>% # mutate(age_year=paste0(age,"_",year)) %>%
ggplot(aes(x=age,y=100*rate_per_cap,color=year,group=year)) + 
  facet_wrap(~L_type,scales="free_y",nrow=2) + 
  geom_point(position=position_dodge(width=0.8),alpha=1/2) + 
  geom_line(aes(x=as.numeric(age)-0.4+(year-1950)/(70/0.8),group=age)) +
  xlab("") + ylab("% of pop latent") + # scale_y_log10() + 
  theme_bw() + standard_theme #  + theme(legend.position="top")
# save
ggsave(paste0(dom_folder,"Ls_Lf_rates_1950_2020_age_distrib_shift.png"),
       width=33,height=22,units="cm")
}

# # plot L_s/L_f ratio, by age groups
if (plot_flag){
sol_latent_fast_slow_decl_foi %>% select(!c(name,pop,rate_per_cap)) %>% 
  pivot_wider(names_from=L_type) %>% mutate(ratio_Ls_Lf=L_s/L_f) %>%
ggplot(aes(x=year,y=ratio_Ls_Lf,group=age,color=age_num)) + # facet_wrap(~age) +  # ,scales="free_y"
  geom_line() + xlab("") + ylab("L_s/L_f ratio") + 
  scale_y_log10(breaks=round(10^seq.default(0,2,length.out=10))) + 
  theme_bw() + standard_theme #
# save
ggsave(paste0(dom_folder,"Ls_Lf_ratio_1950_2020_age_distrib.png"),
       width=33,height=22,units="cm")
}

### ### ### ### ### ### 

# ODE system
# ode_fast_slow_latent_exp_FoI <- function(time, state_vars, pop_params) {
#   with(as.list(c(state_vars,pop_params)),{
#     # time-dep population size and agedistr
#     if (pop_time_var) {
#       pop_vect <- unlist(lapply(1:n_age, function(x) pop_forcing[[x]](time))) 
#     } else {
#       pop_vect <- unlist(lapply(1:n_age, function(x) pop_forcing[[x]](0)))
#     }
#     # time-dep FoI
#     if (foi_time_var) {
#       # if (time>41) {decay_acc <- 2} else {decay_acc <- 1} # decay_acc*
#       lambda <- foi_init*forcing_foi(time) } else { lambda <- foi_init }
#     # exp(-alpha_time*(time/t_max))
#     # time-dep mortality
#     if (deaths_time_var) {
#       death_rates <- unlist(lapply(1:n_age, function(x) death_forcing[[x]](time))) } else { 
#         death_rates <- unlist(lapply(1:n_age, function(x) death_forcing[[x]](0))) 
#       }
#     
#     # susceptible pop by age groups
#     suscept_vect <- pop_vect*exp(-(alpha_age*((1:n_age)-1))*lambda )
#     # output derivatives
#     dLs_dt <- lambda*(1-p_F)*suscept_vect + (1/(d_age))*c(0,state_vars[1:(n_age-1)]) - 
#       ((1/(d_age)) + death_rates)*state_vars[1:n_age] - sigma_S*state_vars[1:n_age]
#     dLf_dt <- lambda*p_F*suscept_vect + (1/(d_age))*c(0,state_vars[(1:(n_age-1))+n_age]) - 
#       (sigma_F + (1/(d_age)) + death_rates)*state_vars[(1:n_age)+n_age]
#     return(list(c(dLs_dt,dLf_dt)))
#   })
# }
#
# pop_params$foi_time_var=F; pop_params$pop_time_var=F; pop_params$deaths_time_var=F
# # run ODE
# init_ode_sol <- ode(y=rep(0,pop_params$n_age*2), times=0:200,
#                     func=ode_fast_slow_latent_exp_FoI, parms=pop_params) 

### ### ### ### ### ### ### ### 
# ARI estimates
# Houben_Dodd_2016_S1_Results <- read_csv("data/Houben_Dodd_2016/S1 Results.CSV",skip = 1) %>%
#   filter(iso3 %in% "IND") # %>% arrange(year)
#
# Houben_Dodd_2016_S2_Data <- read_csv("data/Houben_Dodd_2016/S2 Data.CSV") %>%
#   filter(iso3 %in% "IND") %>% arrange(year)
# Houben_Dodd_2016_S3_Data <- read_csv("data/Houben_Dodd_2016/S3 Data.CSV") %>%
#   filter(iso3 %in% "IND") %>% arrange(year)
# plot(c(Houben_Dodd_2016_S2_Data$year,Houben_Dodd_2016_S3_Data$year),
#      c(Houben_Dodd_2016_S2_Data$ARI,Houben_Dodd_2016_S3_Data$ARI),type="b")
# from https://github.com/petedodd/LTBIest/
# load("data/Houben_Dodd_2016/All_3.Rdata")
# All %>% filter(iso3 %in% "IND") %>%
# ggplot(aes(x=year,y=ari*100,color=type)) + geom_line() + geom_point() +
#   ylab("annual risk of infection (%)") + theme_bw() + standard_theme

# compare to WHO data
# read_csv("data/WHO/TB_burden_age_sex_2024-01-30.csv") %>%
#   filter(country %in% "India" & !(age_group %in% c("15plus","18plus","all")))
# read_csv("data/WHO/TB_notifications_2024-01-30.csv")
# 
# load("data/WHO/pdodd/global_incidence_disaggregated_age_sex.Rdata")
# TB_burden_age_sex_2024 <- read_csv("data/WHO/")
# # prevalence estim
# houben_dodd_prevalence_estim <- read_csv("data/Houben_Dodd_2016/S1 Data.CSV")
# has data of prevalence 1990-2014 (no age structure)
# who_incid <- read_csv("data/WHO/incidence-of-tuberculosis-sdgs.csv") 
# plot
# bind_rows(
# houben_dodd_prevalence_estim %>% filter(grepl("IND",iso3)) %>%
#   mutate(value_norm=e_prev_100k/e_prev_100k[year==2000],source="preval_dodd"),
# who_incid %>% filter(Entity %in% "India") %>% 
#   rename(incid_100k=`Estimated incidence of all forms of tuberculosis`,year=Year) %>%
#   mutate(value_norm=incid_100k/incid_100k[year==2000],source="incid_who")) %>%
# ggplot(aes(x=year,y=value_norm,color=source)) + 
#   geom_line() + geom_point() + theme_bw()
# # preval/incid ratio - is it ~constant?
# plot(1990:2014,(left_join(
#   houben_dodd_prevalence_estim %>% filter(grepl("IND",iso3)),
#   who_incid %>% filter(Entity %in% "India") %>% 
#     rename(incid_100k=`Estimated incidence of all forms of tuberculosis`,year=Year)) %>%
#   mutate(r=e_prev_100k/incid_100k))$r,type="b",ylab="preval/incid",ylim=c(0,1.4))

