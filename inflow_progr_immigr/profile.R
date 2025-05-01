# load("inflow_progr_immigr/l_params.Rdata")
tic()
profvis::profvis(
for (k in 1:30) {
  # tic()
    xx <- fcn_single_run_joint_alg_dde_model(
      sel_eth = "India",
      fit_params = list( 
        p_F = 0.333, sigma_F = 0.329, 
        slowprogr_baseval = 1e-4, slow_progr_expdep = 0.144,
        k_recov = 0.5, k_TB_death = 0,
    foi_uk = list( India = 0.000428, Pakistan = 0.000531,
                Bangladesh = 0.000817, Sub_Saharan_Africa = 0.00037),
    foi_cob = list( India = 0.000867, Pakistan = 0.00099,
                Bangladesh = 0.000603, Sub_Saharan_Africa = 0.00118 ) ),
    joint_pars = l_params$joint,
    list_cntr_spec_pars = l_params$cntr_spec)
    # toc()
}  )
toc()