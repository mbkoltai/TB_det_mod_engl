# load("inflow_progr_immigr/l_params.Rdata")
# source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
# library(profvis)
tic()
profvis(
  for (k in 1:1e2) {
    # tic()
    xx <- fcn_single_run_joint_alg_dde_model2(
      sel_eth = "India",
      fit_params = list( p_F=0.33, sigma_F=0.33, 
                         slowprogr_baseval=1e-4, slow_progr_expdep=0.14,
                         k_recov=0.5, k_TB_death=0,
                         foi_uk = list( India = 0.00043, Pakistan = 0.00053,
                                        Bangladesh = 0.0008, Sub_Saharan_Africa = 0.0004),
                         foi_cob = list( India = 0.0009, Pakistan = 0.001,
                                         Bangladesh = 0.0006, Sub_Saharan_Africa = 0.0012 ) ),
      joint_pars = l_params$joint,
      list_cntr_spec_pars = l_params$cntr_spec)
    # toc()
  }
)
toc(); rm(k)


set.seed(1)
original <- function() {
  fcn_single_run_joint_alg_dde_model(
    sel_eth = "India",
    fit_params = list( p_F=0.33, sigma_F=0.33, 
                       slowprogr_baseval=1e-4, slow_progr_expdep=0.14,
                       k_recov=0.5, k_TB_death=0,
                       foi_uk = list( India = 0.00043, Pakistan = 0.00053,
                                      Bangladesh = 0.0008, Sub_Saharan_Africa = 0.0004),
                       foi_cob = list( India = 0.0009, Pakistan = 0.001,
                                       Bangladesh = 0.0006, Sub_Saharan_Africa = 0.0012 ) ),
    joint_pars = l_params$joint,
    list_cntr_spec_pars = l_params$cntr_spec)  
}
xx <- original()

set.seed(1)
new <- function() {
  fcn_single_run_joint_alg_dde_model2(
    sel_eth = "India",
    fit_params = list( p_F=0.33, sigma_F=0.33, 
                       slowprogr_baseval=1e-4, slow_progr_expdep=0.14,
                       k_recov=0.5, k_TB_death=0,
                       foi_uk = list( India = 0.00043, Pakistan = 0.00053,
                                      Bangladesh = 0.0008, Sub_Saharan_Africa = 0.0004),
                       foi_cob = list( India = 0.0009, Pakistan = 0.001,
                                       Bangladesh = 0.0006, Sub_Saharan_Africa = 0.0012 ) ),
    joint_pars = l_params$joint,
    list_cntr_spec_pars = l_params$cntr_spec)  
}
yy <- new()
identical(xx,yy)

# sometimes the first runs seem off so we test twice
microbenchmark::microbenchmark(original = original(), new = new(), original2 = original(), new2 = new())
