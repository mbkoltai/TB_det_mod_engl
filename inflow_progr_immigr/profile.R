xx <- fcn_single_run_joint_alg_dde_model(
        sel_eth = "India",
        fit_params = l_singlerun_params[l_params$joint$all_adj_params],
        joint_pars = l_params$joint,
        list_cntr_spec_pars = l_params$cntr_spec,
        nonlin_flag=list(CoB=T,UK=F))