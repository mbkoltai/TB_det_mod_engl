# tic()
# ll <- lapply(seq_along(ets_filtered_split), function(k_ct) {
#   solve_lsei(x_sel = ets_filtered_split[[k_ct]], 
#              k_prev_id = names(ets_filtered_split)[k_ct],
#              # col_names=c("incid_const_Lf","incid_const_Ls"),
#              up_lims=l_fitting$Ls_Lf_max ) })
# toc()

###
solve_quadprog <- function(x_sel, 
                           k_prev_id,
                           col_names=c("incid_const_Ls","incid_const_Lf"),
                           up_lims) {
  
  C_m <- as.matrix(x_sel[,col_names])
  n_vals <- as.matrix(x_sel$n)
  
  # Solve the quadratic programming problem
  prev_sol_lsei <- solve.QP(
                  Dmat = t(C_m) %*% C_m,
                  dvec = (-t(C_m) %*% n_vals),
                  Amat = t(rbind(diag(2), -diag(2))),
                  bvec = c(0, 0, -up_lims["Ls"], -up_lims["Lf"]),
                  meq = 0)
  
  return(list(preval_id = k_prev_id,
       prev_Lf_entry = prev_sol_lsei$solution[1],
       prev_Ls_entry = prev_sol_lsei$solution[2],
       n_pred = c(C_m %*% prev_sol_lsei$solution),
       LLH = c(dpois(x=n_vals, lambda=C_m %*% prev_sol_lsei$solution,
                     log=TRUE)) ))
  
}

sol <- lapply(1, function(k_ct) {
  solve_quadprog(x_sel = ets_filtered_split[[k_ct]], 
               k_prev_id = as.numeric(names(ets_filtered_split)[k_ct]),
               up_lims=l_fitting$Ls_Lf_max) } )

lapply(1, function(k_ct) {
  solve_lsei(x_sel = ets_filtered_split[[k_ct]], 
           k_prev_id = names(ets_filtered_split)[k_ct],
           up_lims=l_fitting$Ls_Lf_max) } )[[1]] # $n_pred

g(C_m,n_vals) %=% with(list(x=4243),
  list( C_m=as.matrix( (ets_with_param_est %>% filter(preval_id==x))[,c("incid_const_Ls","incid_const_Lf")] ),
        n_vals=as.matrix( (ets_with_param_est %>% filter(preval_id==x))$n )) )

sol_lsei <- lapply(1:2, function(x)
  lsei(A = list(C_m,apply(C_m,2,function(x) x/sqrt(sum(x^2))) )[[x]], # 
     B = n_vals, 
     G = rbind(diag(2),-diag(2)),
     H = c(0, 0,
           -1e7,-1e7), # l_fitting$Ls_Lf_max["Lf"]
     type=2) ) # $X

# w/o scaling
# sol
sol_lsei[[1]]$X
# pred incid
data.frame(predict=signif(C_m %*% sol_lsei[[1]]$X, 3), data=n_vals)
# WITH scaling
# unscaled prev sol: L_scaled = L_orig * scaling -> L_orig = L_scaled/scaling
sol_lsei[[2]]$X / apply(C_m,2,function(x) sqrt(sum(x^2)))
# pred incid
data.frame(predict=signif( (apply(C_m,2,function(x) x/sqrt(sum(x^2)))) %*% sol_lsei[[2]]$X,3),
           data=n_vals)

###
microbenchmark(
  lsei(A = C_m, # apply(C_m,2,function(x) x/sqrt(sum(x^2))), # 
       B = n_vals, 
       G = rbind(diag(2),-diag(2)),
       H = c(0, 0,-1e7,-1e7), type=2),
  times = 1e3)
### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

l_fitting <- list(
  fitting_array=list("sigma_F"=1/4,
                     "slowprogr_baseval"=1/3000,
                     "slow_progr_expdep"=0.08,
                     "p_LT"=1),
  Ls_Lf_max=c("Ls"=1e7,"Lf"=1e7),
  lower_bounds=rep(0,4),
  upper_bounds=rep(1,4))

# concatenate with fitting params
ets_with_param_est <- fcn_join_ets_paramlists(
  df_ets=ETS_time_since_entry_imm[ETS_time_since_entry_imm$suff_data_prev,] %>%
    mutate(LT_rate_int=0),
  df_cntr_spec_pars=lapply(names(l_cntr_spec_params), 
                           function(x) l_cntr_spec_params[[x]]$df_fit_par) %>% 
    bind_rows(), # %>% mutate(p_LT=1)
  fitting_array=l_fitting$fitting_array,
  col_names=c("eth","year_entry","age_entry","timesinceent","imm_vol",
              "ST_em_rate","LT_rate_int","p_LT","sigma_S",
              "preval_id","incid_const_Lf","incid_const_Ls","n"),
  switch_year=2004)

# !! taking matrix inverse leads to negative values, we need [0,1] -> need constraints
# library(limSolve) -> lsei()
l_regr_out <- list(); l_regr_out$fit_out <- vector("list", length(unique(ets_with_param_est$preval_id)))
ets_filtered_split <- split(ets_with_param_est, ets_with_param_est$preval_id)

tic()
l_regr_out$fit_out <- lapply(seq_along(ets_filtered_split), function(k_ct) {
  solve_lsei(x_sel = ets_filtered_split[[k_ct]], 
             k_prev_id = names(ets_filtered_split)[k_ct],
             # col_names=c("incid_const_Lf","incid_const_Ls"),
             up_lims=l_fitting$Ls_Lf_max ) })
toc()

tic()
l_regr_out$fit_out_scaled <- lapply(seq_along(ets_filtered_split), function(k_ct) {
  solve_lsei_scaled(x_sel = ets_filtered_split[[k_ct]], 
             k_prev_id = names(ets_filtered_split)[k_ct],
             # col_names=c("incid_const_Lf","incid_const_Ls"),
             up_lims=l_fitting$Ls_Lf_max ) })
toc()

# LLH
sum(unlist(lapply(l_regr_out$fit_out_scaled, function(x) x$LLH)))

zz <- bind_rows(
lapply(l_regr_out$fit_out, function(x)
       data.frame(preval_id=x$preval_id,
                  prev_Ls_entry=x$prev_Ls_entry,
                  prev_Lf_entry=x$prev_Lf_entry, row.names = NULL) ) %>%
  bind_rows() %>% mutate(type="default"),
lapply(l_regr_out$fit_out_scaled, function(x)
  data.frame(preval_id=x$preval_id,
             prev_Ls_entry=x$prev_Ls_entry,
             prev_Lf_entry=x$prev_Lf_entry, row.names=NULL) ) %>%
  bind_rows() %>% mutate(type="scaled") ) %>% 
  pivot_longer(!c(preval_id,type)) %>%
  pivot_wider(names_from=type)

unlist(lapply(c("Ls","Lf"), function(x) 
  cor(zz$default[grepl(x,zz$name)],zz$scaled[grepl(x,zz$name)],method = "spearman")))

# plot
zz %>% 
  mutate(rel_error=abs(default/scaled-1),
         abs_err=abs(default-scaled)) %>%
  filter(rel_error<0.1 | abs_err==0) %>%
ggplot(aes(x=default,y=scaled)) + facet_wrap(~name,scales="free") +
    geom_point(alpha=1/8,size=4) + theme_bw()

zz %>% 
  mutate(rel_error=abs(default/scaled-1),
         abs_err=abs(default-scaled)) %>%
  # filter(rel_error<0.1 | abs_err==0) %>%
  summarise(n=n(),
            n_st1_def=sum(default<=1),
            n_st1_scale=sum(scaled<=1),
            n_lt1_def=sum(default>1))

hist(x = zz$default[zz$default<10 & zz$default>0],breaks = c(0,0.01,(1:10)/10,2,5,10,11),)
# what % identical?
zz %>% mutate(r_def_scale=default/scaled,rel_error=abs(r_def_scale-1),abs_err=abs(default-scaled)) %>% 
  group_by(name) %>%
  summarise(n_tot=n(),
            n_err_st_10pt=sum(rel_error<0.1,na.rm=T),
            n_id=sum(abs_err==0),
            n_big_err=n() - (sum(rel_error<0.1,na.rm=T) + sum(abs_err==0)))

# join fit and data
l_regr_out$fit_data_joined <- bind_cols(
  ets_filtered_split %>% bind_rows(),
  ll %>% bind_rows() %>% 
    select(!preval_id) ) %>% # arrange(eth,year,age_entry,year_entry) %>%
  mutate(year=year_entry+timesinceent,
         age=age_entry+timesinceent)

# PLOT by t-since-entry
l_regr_out$fit_data_joined %>%
  group_by(eth,year,timesinceent) %>%
  summarise(n_case=sum(n),n_pred=sum(n_pred)) %>%
  #  filter(timesinceent>=20) %>%
  ggplot(aes(x=timesinceent)) + 
  facet_grid(eth~year,scales="free") +
  geom_point(aes(y=n_case),alpha=1/4,col="blue") + 
  geom_line(aes(y=n_pred)) + # ,alpha=1/2
  ggtitle(label=paste0( paste0(paste0(names(l_fitting$fitting_array),"=",
                                      signif(unlist(l_fitting$fitting_array),2)),collapse=", "),
                        " | LLH=",round(sum((ll %>% bind_rows())$LLH)) )) + 
  theme_bw() # scale_y_log10() + 
# save
if (F) {
  with(l_fitting, paste0("output/inflow_progr_immigr/mcmc/regr_model/",
                         paste0(names(Ls_Lf_max),Ls_Lf_max,collapse="_"),"/", 
                         paste0( gsub("_","",names(fitting_array)), 
                                 signif(unlist(fitting_array),2),collapse="_"),
                         "/cases_by_tsinceent.png")) %>%
    ggsave(width=33,height=16,units="cm")
}

# plot by age
l_regr_out$fit_data_joined %>%
    group_by(eth,year,age) %>%
    summarise(n_case=sum(n),n_pred=sum(n_pred)) %>%
    filter(year %in% c(seq.default(2006,2014,2),2015:2018)) %>%
ggplot(aes(x=age)) + 
  facet_grid(eth~year,scales="free") +
  geom_point(aes(y=n_case),alpha=1/4,col="blue") + 
  geom_line(aes(y=n_pred)) + # ,alpha=1/2
  ggtitle(label=paste0( paste0(paste0(names(l_fitting$fitting_array),"=",
                                      signif(unlist(l_fitting$fitting_array),2)),collapse=","),
                        " | LLH=",round(sum((ll %>% bind_rows())$LLH)) ) ) +
  theme_bw() # scale_y_log10() +
# save


# predicted prevalences for yr of entry
l_regr_out$pred_vals_completed <- l_regr_out$fit_data_joined %>%
  select(eth,year_entry,age_entry,prev_Lf_entry,prev_Ls_entry) %>%
  unique() %>% # arrange(eth,year_entry,age_entry) %>%
  complete(year_entry = full_seq(year_entry, 1),
           age_entry = full_seq(age_entry, 1)) %>%
  group_by(eth,year_entry) %>%
  filter(!all(is.na(prev_Lf_entry)))

# PLOT inferred prevalences
k_cutoff=4
l_prev_var_eth <- lapply(1:8, function(x) unlist(c(expand.grid(c("Lf", "Ls"), 
                    names(l_cntr_spec_params),stringsAsFactors=F)[x,])))

x_var_eth = l_prev_var_eth[[1]]
left_join(l_regr_out$pred_vals_completed,
          ETS_time_since_entry_imm %>% 
            select(eth,year_entry,age_entry,n_datapts_prev) %>% 
            unique() ) %>%
  filter(grepl(x_var_eth["Var2"],eth)  ) %>% # & n_datapts_prev>=k_cutoff
  pivot_longer(c(prev_Lf_entry,prev_Ls_entry)) %>% # rowwise() %>%
  filter(!is.na(value) & grepl(x_var_eth["Var1"],name) & 
           value < l_fitting$Ls_Lf_max[x_var_eth["Var1"]]*0.9999 ) %>% #  & value>0 
  filter(value<=1) %>% 
  group_by(year_entry) %>%
  complete(age_entry=full_seq(age_entry, 1)) %>%
  filter(!is.na(year_entry)) %>%
  ggplot(aes(x=age_entry,y=value,group=1)) + # 
  facet_wrap(~year_entry,scales="free_y") + # k_eth
  geom_line() + geom_point(alpha=1/4) + # aes(size=n_datapts_prev),geom_line() + 
  ggtitle(label=paste0(x_var_eth["Var1"],
                       " preval estims: ", x_var_eth["Var2"]), # ", ≥", k_cutoff, " datapoints"
          subtitle=paste0( paste0(paste0(names(l_fitting$fitting_array),"=",
                                         signif(unlist(l_fitting$fitting_array),2)),collapse=","),
                           "| Ls_Lf_max=[",with(l_fitting,paste0(Ls_Lf_max,collapse=",")),
                           "] | LLH=",round(sum((ll %>% bind_rows())$LLH)) ) ) +
  xlab("age of entry") + ylab("prevalence in year of entry (1=100%)") + 
  scale_y_continuous(limits=c(0,NA)) + expand_limits(y=0.1) +
  theme_bw() + theme(legend.position="none")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
