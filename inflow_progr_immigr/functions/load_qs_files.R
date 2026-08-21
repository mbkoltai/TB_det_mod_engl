### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load from multiple model setups

if (!exists("df_plot")) {

df_plot <- local({

  # save_flag <- T

  # ── 0. Folders / model labels ──────────────────────────────────────────────

  model_tags <- c(
    "cobtrendconstant_uktrend_fitted_expdecay",
    "cobtrendfitted_foiukconstant_expdecay_startyr2000",
    # "foicob_constant_foiuk_constant_50k",
    "foicob_foiuk_fixed_expdecay_startyr2000",
    "foicob_foiuk_fixed_expdecay_startyr2005",
    "foicob_foiuk_fixed_expdecay_startyr2010" # ,
    # "foicob_foiuk_fixed_expdecay_startyr2010_PAK2005"
    )

  model_labels_short <- gsub("foicob_foiuk_fixed_expdecay_", "", model_tags)
  model_labels_short[grepl("cobtrendconstant", model_tags)] <- "constant\nCoB"
  model_labels_short[grepl("foiukconstant", model_tags)] <- "constant\nUK"
  
  model_colours <- setNames(
      c("grey", # for constant
        # "darkgrey",
        "black",
        "#E69F00",
        "#56B4E9",
        "#009E73"# ,
        # "#CC79A7"
        ), model_tags)

  output_folders <- setNames(paste0(base_folder, model_tags, "/"), model_tags)

  # ── 1. Read all chains ─────────────────────────────────────────────────────

  all_draws_multi <- map2_dfr(
    output_folders, names(output_folders),
    function(folder, model_label) {
      files <- list.files(folder, pattern="\\.Rdata$", full.names=T)
      # print(files)
      map2_dfr(files, seq_along(files),
~extract_mcmc_params(.x,.y, burn_in=0, adapt_burn_in=F)) %>%
mutate(model=model_label)
    }
  ) %>%
    mutate(
      model=factor(model, levels=model_tags),
      parameter=fcn_shorten_geogr_names(gsub("cob_trend_coeff","FoI",parameter)),
      parameter=factor(
parameter,
levels=c(
  unique(parameter[!str_detect(parameter, "LLH")]),
  unique(parameter[ str_detect(parameter, "LLH")])
)
      )
    )

  # ── 2. Filter to last n iters, drop LLH params ────────────────────────────

  n_last <- 2e3

  out <- all_draws_multi %>%
    # filter(!grepl("sum|post|LLH", parameter)) %>%
    group_by(model, file) %>%
    mutate(n_it_rel=1 + n_it - min(n_it)) %>%
    filter(n_it_rel > max(n_it_rel) - n_last) %>%
    ungroup()

  # ── Store metadata as attributes so the plot block can access them ─────────
  attr(out, "meta") <- list(
    model_tags=model_tags,
    model_labels_short=model_labels_short,
    model_colours=model_colours,
    base_folder=base_folder,
    n_last=n_last )

  out
})

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###


# !!!!!!
# WARNING: these are very large files, loading them can make the session run out of memory and crash
# !!!!!!

# ── 0. Define models / run simulations ───────────────────────────────────────
if (!exists("l_all_models")){
  
  if ( length( list.files(paste0(base_folder,"summary_plots/qs_files"), 
          pattern="\\.qs$", full.names=T) )>0
    ) {
    
    # READ IN QS FILES
    l_all_models <- grep("foicob|foiukconstant|cobtrendconstant",
      list.files(paste0(base_folder,"summary_plots/qs_files"), 
          pattern="\\.qs$", full.names=T),
          value=T) %>%
          setNames(tools::file_path_sans_ext(basename(.))) %>%
          lapply(qs2::qs_read)
    
  } else {
    
    # this creates the QS files
    
local({
  
  base_folder <- paste0("output/inflow_progr_immigr/mcmc/",
                        "red_foi_exp_decay/")
  
  model_label <- "cobtrendconstant_uktrend_fitted_expdecay"  # ← first constant model
  folder      <- paste0(base_folder, model_label, "/")
  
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
  
  # constant model → turn off FoI trend flags
  l_params_mod$joint$foi_cob_trend_truthval <- F
  l_params_mod$joint$foi_cob_exp_decay      <- F
  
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
  out_path <- paste0(base_folder, "summary_plots/", model_label, ".qs")
  # dir.create(dirname(out_path), showWarnings=F, recursive=T)
  qs2::qs_save(result_list, out_path)
  cat("Saved to:", out_path, "\n")

})
    
  }

}

# qs_save(l_all_models, paste0(base_folder, "l_all_models.qs"))
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# attach meta-data

attr(l_all_models, "meta") <- list(
  base_folder=base_folder,
  model_tags=names(l_all_models),
  model_colours=setNames(
    unname(attr(df_plot, "meta")$model_colours), #  "#CC79A7",
    names(l_all_models)),
  model_labels_short=setNames(
    gsub("yr"," yr=",gsub("\n","-",attr(df_plot,"meta")$model_labels_short)),
    names(l_all_models))
)
