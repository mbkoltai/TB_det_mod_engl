local({
  
  base_folder <- paste0("output/inflow_progr_immigr/mcmc/",
                        "red_foi_exp_decay/")
  
  list_model_spec <- list(
    "notrend"="cobtrendzero_uktrendzero_foicobfit_foiukfit_NONLIN",
    #
    "cob2000"=paste0(c(
    "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant",
    "cobtrendzero_2000_uktrendfit_2000_foicobfit_foiukconstant",
    "cobtrendfit_2000_uktrendzero_2000_foicobconstant_foiukfit" ),"_NONLIN"),
    #
    "cob2005"=paste0(c(
    "cobtrendfit_uktrendfit_2005_foicobconst_foiukconst",
    "cobtrendconstant_uktrendfit_2005_foicobfit_foiukconst",
    "cobtrendfit_uktrendconstant_2005_foicobconst_foiukfit" ),"_NONLIN"),
    #
    "cob2010"=paste0(c(
    "cobtrendfit_2010_uktrendfit_2010_foicobconstant_foiukconstant",
    "cobtrendzero_2010_uktrendfit_2010_foicobfit_foiukconstant",
    "cobtrendfit_2010_uktrendzero_2010_foicobconstant_foiukfit" ),"_NONLIN"),
    #
    "cob_var_uk2000"=paste0(c(
    "cobtrendfit_var_uktrendfit_2000_foicobfit_foiukfit",
    "cobtrendfit_var_uktrendfit_2000_foicobconstant_foiukconstant" ),"_NONLIN"),
    #
    "cob_var_uk2005"=paste0(c(
    "cobtrendfit_var_uktrendfit_2005_foicobfit_foiukfit",
    "cobtrendfit_var_uktrendfit_2005_foicobconstant_foiukconstant" ),"_NONLIN"),
    #
    "cob_var_uk2010"=paste0(c(
    "cobtrendfit_var_uktrendfit_2010_foicobfit_foiukfit",
    "cobtrendfit_var_uktrendfit_2010_foicobconstant_foiukconstant" ),"_NONLIN"),
    #
    "cob_var_nouktrend"="cobtrendfit_var_uktrendzero_foicobconstant_foiukfit_NONLIN"
    )[["cob_var_nouktrend"]]
  
  for (model_label in list_model_spec ) {
  
  folder <- paste0(base_folder, model_label, "/")
  
  
  n_sample   <- 30
  n_last_its <- 2e3
  
  files <- list.files(folder, pattern="\\.Rdata$", full.names=T)
  
  all_draws <- map2_dfr(files, seq_along(files),
                        ~extract_mcmc_params(.x,.y,
                          burn_in      =0,
                          adapt_burn_in=F))
  
  env <- new.env()
  load(files[1], envir=env)
  l_params_mod <- env$l_params
  
  cobtrend_flag <- ifelse(
    length(unique(unlist(l_params_mod$joint$fixed_param_vals$cob_trend_yr)))==1,
    unique(unlist(l_params_mod$joint$fixed_param_vals$cob_trend_yr)),
    "_var" )
  model_spec_folder <- paste0("cobtrend", cobtrend_flag,
    "_uktrend",
    ifelse(l_params_mod$joint$foi_uk_trend_truthval,
      l_params_mod$joint$fixed_param_vals$uk_trend_yr,"NA"))
  print(model_spec_folder)
  
  # constant model → turn off FoI trend flags
  # l_params_mod$joint$foi_cob_trend_truthval <- F
  # l_params_mod$joint$foi_cob_exp_decay      <- F
  
  print(l_params_mod$joint$foi_cob_trend_truthval)
  print(l_params_mod$joint$foi_cob_exp_decay)
  
  df_mcmc <- all_draws %>%
    pivot_wider(names_from=parameter, values_from=value) %>%
    group_by(file) %>%
    filter(n_it >= max(n_it) - n_last_its) %>%
    rename(n_it_hist=n_it) %>%
    mutate(n_it=as.numeric(row_number())) %>%
    relocate(n_it,.before=n_it_hist) %>%
    slice_sample(n=n_sample) %>%
    ungroup() %>%
    select(all_of(intersect(colnames(.), colnames(env$l_mcmc$df_mcmc_params))))
  
  pars <- lapply(1:n_sample, \(x)
                 fcn_assign_single_paramvect_from_mcmc(
                   datafr_mcmc=df_mcmc,
                   list_par   =l_params_mod,
                   sel_opt    =list("type"="range", "min_max"=c(x, x)))
  )
  
  list_results <- lapply(seq_along(pars), \(x) {
    out <- fcn_calc_joint_params_all_groups(
      joint_params           =l_params_mod$joint,
      fit_params             =pars[[x]],
      list_cntr_spec_params  =l_params_mod$cntr_spec,
      list_data              =l_params_mod$data,
      flag_reshape           =T,
      LLH_age_struct         =list(calc=F, LLH=F))
    cat(sprintf("  sim %d/%d\n", x, n_sample))
    out
  })
  
  result <- lapply(seq_along(list_results), \(n_l)
             imap(list_results[[n_l]],
                  ~.x$result %>% mutate(LLH =.x$LLH, eth=.y, n_sim=n_l)) %>%
               bind_rows()
  ) %>%
    bind_rows() %>%
    ungroup() %>%
    select(!c(time, age_br, preval))
  
  # ── compute mean LLH per ethnicity before dropping ────────────────────────
llh_by_eth <- result %>%
  group_by(eth) %>%
  summarise(LLH=mean(LLH, na.rm=T),.groups="drop") %>%
  deframe()  # named vector: eth -> LLH

# ── split by ethnicity, drop eth + LLH columns, attach LLH as attr ────────
result_list <- split(result, result$eth) %>%
  map(~select(.x, -eth, -LLH)) %>%
  imap(~{attr(.x, "LLH") <- llh_by_eth[[.y]];.x})
  
  # ── save ──────────────────────────────────────────────────────────────────
  out_path <- paste0(base_folder, 
    "summary_plots/qs_files/", 
    model_spec_folder,"/",
    model_label, ".qs")
  dir.create(dirname(out_path), showWarnings=F, recursive=T)
  qs2::qs_save(result_list, out_path)
  cat("Saved to:", out_path, "\n")
  }
  
})