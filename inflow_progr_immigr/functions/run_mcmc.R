# mcmc

# relevant parameters:
cntr_orig_params$p_F
cntr_orig_params$sigma_F
cntr_orig_params$sigma_S_baseval
cntr_orig_params$slow_progr_expdep
cntr_orig_params$foi_init

# sigma S is defined by 
# cntr_orig_params$sigma_S <- rep(cntr_orig_params$sigma_S_baseval,cntr_orig_params$n_age)
cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(
  cntr_orig_params, sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-slow_progr_age))) )

# RUN SIMULATION
tic()
source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
toc()

# create dataframe of incident cases
tic(); source("inflow_progr_immigr/functions/create_incid_df.R"); toc()

# extract in simple way
# this is matrix of domestic latents
row_inds <- seq.default(
    (min(xx_ets$year)-cntr_orig_params$sim_start_yr)/joint_CoB_UK_params$time_step,
    (max(xx_ets$year)-cntr_orig_params$sim_start_yr+1/2)/joint_CoB_UK_params$time_step,by=1)

# mean of half years
tic()
# take the mean of half-year periods
mm = as.matrix(t(as.data.frame(
  lapply( lapply((1:(length(row_inds)/2))*2, function(x) x+(-1:0)), function(r_i)
  colMeans(joint_dde_sol[row_inds[r_i],-(1:(4*joint_CoB_UK_params$n_age))]) )))); rownames(mm)=c()
mm_incid = # L_s -> convert to incidence
  sweep(matrix(mm[,1:(joint_CoB_UK_params$n_dim)],
           ncol=joint_CoB_UK_params$n_age,byrow=T),1,
        cntr_orig_params$sigma_F,"*")*joint_CoB_UK_params$time_step +
            # L_f
  matrix(mm[,(1:(joint_CoB_UK_params$n_dim))+joint_CoB_UK_params$n_dim],
         ncol=joint_CoB_UK_params$n_age,byrow=T
         )*joint_CoB_UK_params$time_step*cntr_orig_params$sigma_F
# add up in 5-yr age brackets
zz = as.matrix((as.data.frame(
  lapply(1:(ncol(mm_incid)/2), function(c_i)
    rowSums(mm_incid[,c_i*2+c(-1,0)]) )) )); colnames(mm_incid)=c()
# add up in 5-year t-since-immigr brackets
yy = as.matrix(t(as.data.frame(
  lapply(1:(nrow(mm_incid)/2), function(r_i)
    colSums(mm_incid[r_i*2+c(-1,0),]) )) )); rownames(yy)=c()

toc()

# first 720 cols is Ls, 2nd is Lf
# columns are: 1->36 age groups of given time since entry
# need to turn on byrow=T when reshaping matrices
tic()
xx 
toc()
# `xx_ets` has the data in format: year -> age -> n_t_5yr
# has years 2006-2018
matr_ets <- xx_ets %>% mutate(t_since_imm=n_t_5yr/5) %>% # ,n_age=as.numeric(age)
  arrange(year,t_since_imm,age) %>% ungroup() %>%
  select(!c(n_t_5yr)) %>%
  pivot_wider(names_from = age, names_sort=T)
  # spread(key=age,value=value)

matr_ets[,-(1:2)]