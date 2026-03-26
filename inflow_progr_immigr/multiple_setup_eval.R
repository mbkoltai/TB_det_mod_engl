# source fncts
if (F) {
  rm(list=ls())
  source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
}

# load from multiple model setups
if (!exists("df_plot")) {

df_plot <- local({

  # save_flag <- T

  # ── 0. Folders / model labels ──────────────────────────────────────────────

  base_folder <- paste0(
    "output/inflow_progr_immigr/mcmc/",
    "red_foi_exp_decay/",
    "trend_coeff_upper_limit_100_longer_runs/")

  model_tags <- c(
    "foicob_foiuk_fixed_expdecay_startyr2000",
    "foicob_foiuk_fixed_expdecay_startyr2005",
    "foicob_foiuk_fixed_expdecay_startyr2010",
    "foicob_foiuk_fixed_expdecay_startyr2010_PAK2005")

  model_labels_short <- gsub("foicob_foiuk_fixed_expdecay_", "", model_tags)
  
  model_colours <- c(
    "foicob_foiuk_fixed_expdecay_startyr2000"="#E69F00",
    "foicob_foiuk_fixed_expdecay_startyr2005"="#56B4E9",
    "foicob_foiuk_fixed_expdecay_startyr2010"="#009E73",
    "foicob_foiuk_fixed_expdecay_startyr2010_PAK2005"="#CC79A7")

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
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT

local({
  save_flag <- T

  # filter for parameters
  df_plot <- df_plot %>% 
    filter(!parameter %in% c("LLH_sum","post_LLH","prior_LLH")) 
  
  # ── Unpack metadata from df_plot ──────────────────────────────────────────
  meta<- attr(df_plot, "meta")
  model_tags <- meta$model_tags
  model_labels_short <- meta$model_labels_short
  
  model_labels_short <- meta$model_labels_short %>%
gsub("startyr", "",.) %>%  # "startyr2000" → "start yr=2000"
gsub("_PAK(\\d+)", "\nPAK=\\1",.) %>%      # "_PAK2005"    → ",\nPAK=2005"
gsub("=2010,", "=2010",.)    # clean up double comma edge case
  # print(model_labels_short)
  
  model_colours      <- meta$model_colours
  base_folder<- meta$base_folder
  n_last     <- meta$n_last

  # ── 3. Per-model median ────────────────────────────────────────────────────

  # df_median <- df_plot %>%
  #   group_by(model, parameter) %>%
  #   summarise(median_val=median(value),.groups="drop")
  df_median <- df_plot %>%
    group_by(model, parameter) %>%
    summarise(
      median_val = median(value),
      q25_val    = quantile(value, 0.25),   # <── add this.groups = "drop"
    )
    
  # View(df_median)
  
  if (!exists("l_params")) {
    load( with(attr(df_plot,"meta"), 
list.files(paste0(base_folder, model_tags[1]),
   pattern="\\.Rdata$", full.names=T)[1]) )
    source("inflow_progr_immigr/functions/load_plot_theme.R")
  }
  
  # ── 4. Plot ────────────────────────────────────────────────────────────────

  title_str <- paste0(
    "Posterior distributions by model setup — last ", n_last, " iters per chain")

  p <- df_plot %>%
    ggplot(aes(x=model, y=value, fill=model, colour=model)) +
    # 95% CI whiskers
    stat_summary(
      fun.min  =function(x) quantile(x, 0.025),
      fun.max  =function(x) quantile(x, 0.975),
      fun=median,
      geom="linerange",
      linewidth=0.6,
      position =position_dodge(width=0.75) ) +
    # IQR box (25–75%)
    stat_summary(
      fun.min  =function(x) quantile(x, 0.25),
      fun.max  =function(x) quantile(x, 0.75),
      fun=median, geom="crossbar",
      width=0.5, linewidth=0.4, alpha=0.35,
      position=position_dodge(width=0.75) ) +
    # Median dot
    stat_summary(
      fun     =median,
      geom    ="point",
      shape   =18,
      size    =2.5,
      colour  ="black",
      position=position_dodge(width=0.75) ) +

    # Median label
    geom_text(
      data= df_median,
      aes(x= model, y=q25_val,  # anchor to bottom of box
            label=ifelse(abs(median_val) > 1e3, round(median_val),
                signif(median_val, 3))),
            vjust=1.3,    # push just below the box bottom
            hjust=1,      # right-align, grows leftward
            nudge_x=-0.04,  # shift left of whisker
            size=4.5, colour= "black", inherit.aes = F) +
    facet_wrap(~parameter, scales="free_y") +
    ### ### ### ### ### ### ### ### ### 
    scale_fill_manual(
      name  ="start year of FoI reduction",
      values=model_colours,
      labels=model_labels_short ) +
    scale_colour_manual(
      name  ="start year of FoI reduction",
      values=model_colours,
      labels=model_labels_short ) +
    scale_x_discrete(
      labels=setNames(model_labels_short, model_tags),
      expand = expansion(mult = c(0.35,0.05))    ) +
    scale_y_continuous(expand = c(0.1,0.05)) + # limits=c(0,NA)
    ### ### ### ### ### ### ### ### ### 
    labs(x="", y="Parameter value", title=title_str) +
    theme_bw() +
    l_params$joint$standard_theme +
    theme(
      axis.text.x=element_text(angle=0, size=13, vjust=0.5),
      strip.text=element_text(size=15),
      # panel.grid     =element_blank(),
      legend.position="top")

  # ── 5. Save ────────────────────────────────────────────────────────────────

  if (save_flag) {
    plot_out <- paste0(base_folder, 
  "summary_plots/model_comparison_summ", 
      ifelse(any(grepl("LLH",unique(df_plot$parameter))),"_LLH","" ),".png")
    dir.create(dirname(plot_out), showWarnings=F, recursive=T)
    ggsave(plot_out, plot=p, width=48, height=25, units="cm")
  }

  print(p)
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# density summary_plots

local({
  
  save_flag <- T
  
  # ── Unpack metadata ────────────────────────────────────────────────────────
  meta               <- attr(df_plot, "meta")
  model_tags         <- meta$model_tags
  model_colours      <- meta$model_colours
  base_folder        <- meta$base_folder
  n_last             <- meta$n_last
  
  # ── Relabel model axis labels same way as box plot ────────────────────────
  model_labels_short <- meta$model_labels_short %>%
    gsub("startyr", "start yr=", .) %>%
    gsub("_PAK(\\d+)", ",\nPAK=\\1", .)
  
  # ── 1. Prep data  ─────────────────────────────────────────────────────────
  # df_plot already filtered to last n_last iters & LLH dropped
  # just need to pool chains → drop 'file', keep 'model'
  
  
  
  df_dens <- df_plot %>%
    ungroup() %>%
    filter(!grepl("prior|sum",parameter)) %>%
    droplevels() %>%  
    select(model, parameter, value)   # pool all chains within model
  
  # ── 1b. Rename parameters ─────────────────────────────────────────────────
  rename_map <- c(
    "slow_progr_expdep" = "slow progr.\nage-dep.",
    "uk_trend_coeff"    = "FoI.England",
    "sigma_F"           = "\u03c3_F"          # σ_F  (optional greek)
  )
  
  levels(df_dens$parameter) <- levels(df_dens$parameter) %>%
    { ifelse(. %in% names(rename_map), rename_map[.],.) }
  
  # # ── 1b. Clip to central 99% per parameter ─────────────────────────────────
  # df_dens <- df_dens %>%
  #   group_by(parameter) %>%
  #   filter(value >= quantile(value, 0.005),
  #          value <= quantile(value, 0.995)) %>%
  #   ungroup()
  
  # ── 1c. Add model group ───────────────────────────────────────────────────
  df_dens <- df_dens %>%
    mutate(
      model_group = factor(
        ifelse(model %in% c("foicob_foiuk_fixed_expdecay_startyr2000",
                            "foicob_foiuk_fixed_expdecay_startyr2005"),
               "early", "late"),
        levels = c("early", "late") ),
      param_group = paste0(parameter, " (", model_group, ")"),
      param_group = factor(param_group,
                           levels = unique(param_group[order(parameter, model_group)]))
    )
  
  # print(unique(df_dens$param_group))
  
  # ── define parameter groups ───────────────────────────────────────────────
  all_params     <- levels(df_dens$parameter)
  llh_params     <- all_params[ grepl("LLH", all_params)]
  non_llh_params <- all_params[!grepl("LLH", all_params)]
  
  desired_order <- c(
    paste0(non_llh_params, " (early)"),
    paste0(non_llh_params, " (late)"),
    paste0(llh_params,     " (early)"),
    paste0(llh_params,     " (late)")
  )
  
  df_dens <- df_dens %>%
    mutate(param_group = factor(param_group, levels = desired_order))
  
  
  # ── 2. Per-model mean (vertical line anchor) ───────────────────────────────
  df_means <- df_dens %>%
    group_by(param_group,model) %>%
    summarise(mean_val=mean(value),
              .groups="drop")
  
  
  
  # ── 3. Plot (loop over param/LLH split) ───────────────────────────────────
  plot_specs <- list(
    list(tag = "params", params = non_llh_params, title = "Posterior densities (parameters)"),
    list(tag = "LLH",    params = llh_params,     title = "Posterior densities (likelihoods)")
  )
  
  for (spec in plot_specs) {
    
    keep_groups <- c(paste0(spec$params, " (early)"),
                     paste0(spec$params, " (late)"))
    
    df_sub    <- df_dens  %>% filter(param_group %in% keep_groups) %>% droplevels()
    df_m_sub  <- df_means %>% filter(param_group %in% keep_groups)
    
    p <- df_sub %>%
      ggplot(aes(x = value, colour = model, fill = model, group = model)) +
      geom_density(alpha = 0.15, linewidth = 0.7) +
      geom_vline( data=df_m_sub,
                  aes(xintercept = mean_val, colour = model),
                  linewidth   = 0.5, linetype = "dashed", show.legend = F ) +
      # FACETING
      facet_wrap(~param_group, scales = "free",
                 ncol = length(spec$params)) +   # ncol = n params → 2 clean rows
      ### ### ### 
      # scales
      # scale_x_continuous(limits = c(ifelse(grepl("param",spec$tag),0,NA), NA) ) +
      scale_colour_manual(
        name   = "Model setup",
        values = model_colours,
        labels = model_labels_short ) +
      scale_fill_manual(
        name   = "Model setup",
        values = model_colours,
        labels = model_labels_short ) +
      ### ### ### 
      labs(x = "", 
           title = paste0(spec$title, " — last ", n_last,
                          " iters per chain")) +
      ### ### ### 
      theme_bw() +
      theme(
        axis.text.x     = element_text(angle = 0, size = 12),
        strip.text      = element_text(size = 14),
        panel.grid      = element_blank(),
        legend.position = "top"
      )
    
    print(p)
    
    if (save_flag) {
      plot_out <- paste0(base_folder, "summary_plots/density_", spec$tag, ".png")
      dir.create(dirname(plot_out), showWarnings = FALSE, recursive = TRUE)
      ggsave(plot_out, plot = p, width = 44, height = 22, units = "cm")
    }
  }
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# 

# ── 0. Define models / run simulations ───────────────────────────────────────

if (!exists("df_all_models")){
  
  df_all_models <- local({
    
    base_folder <- paste0("output/inflow_progr_immigr/mcmc/",
                          "red_foi_exp_decay/",
                          "trend_coeff_upper_limit_100_longer_runs/")
    
    model_tags <- c(
      "foicob_foiuk_fixed_expdecay_startyr2000",
      "foicob_foiuk_fixed_expdecay_startyr2005",
      "foicob_foiuk_fixed_expdecay_startyr2010",
      "foicob_foiuk_fixed_expdecay_startyr2010_PAK2005"
    )
    
    model_colours <- c(
      "foicob_foiuk_fixed_expdecay_startyr2000"         = "#E69F00",
      "foicob_foiuk_fixed_expdecay_startyr2005"         = "#56B4E9",
      "foicob_foiuk_fixed_expdecay_startyr2010"         = "#009E73",
      "foicob_foiuk_fixed_expdecay_startyr2010_PAK2005" = "#CC79A7"
    )
    
    model_labels_short <- model_tags %>%
      gsub("foicob_foiuk_fixed_expdecay_", "",.) %>%
      gsub("startyr", "start yr=",.) %>%
      gsub("_PAK(\\d+)", ",\nPAK=\\1",.)
    
    output_folders <- setNames(paste0(base_folder, model_tags, "/"), model_tags)
    
    n_sample   <- 30
    n_last_its <- 2e3
    
    out <- map2_dfr(
      output_folders, names(output_folders),
      function(folder, model_label) {
        
        cat("Processing:", model_label, "\n")
        
        files <- list.files(folder, pattern = "\\.Rdata$", full.names = TRUE)
        
        all_draws <- map2_dfr(files, seq_along(files),
                              ~extract_mcmc_params(.x,.y, burn_in = 0, adapt_burn_in = F))
        
        env <- new.env()
        load(files[1], envir = env)
        l_params_mod <- env$l_params
        
        df_mcmc <- all_draws %>%
          pivot_wider(names_from = parameter, values_from = value) %>%
          group_by(file) %>%
          filter(n_it >= max(n_it) - n_last_its) %>%
          rename(n_it_hist = n_it) %>%
          mutate(n_it = as.numeric(row_number())) %>%
          relocate(n_it,.before = n_it_hist) %>%
          slice_sample(n = n_sample) %>%
          ungroup() %>%
          select(all_of(intersect(colnames(.), colnames(env$l_mcmc$df_mcmc_params))))
        
        pars <- lapply(1:n_sample, \(x)
                       fcn_assign_single_paramvect_from_mcmc(
                         datafr_mcmc = df_mcmc,
                         list_par    = l_params_mod,
                         sel_opt     = list("type" = "range", "min_max" = c(x, x)))
        )
        
        list_results <- lapply(seq_along(pars), \(x) {
          out <- fcn_calc_joint_params_all_groups(
            joint_params          = l_params_mod$joint,
            fit_params            = pars[[x]],
            list_cntr_spec_params = l_params_mod$cntr_spec,
            list_data             = l_params_mod$data,
            flag_reshape          = TRUE,
            LLH_age_struct        = list(calc = F, LLH = F))
          cat(sprintf("  sim %d/%d\n", x, n_sample))
          out
        })
        
        lapply(seq_along(list_results), \(n_l)
               imap(list_results[[n_l]],
                    ~.x$result %>% mutate(LLH =.x$LLH, eth =.y, n_sim = n_l)) %>%
                 bind_rows()
        ) %>%
          bind_rows() %>%
          ungroup() %>%
          mutate(model = model_label)
      }
    ) %>%
      mutate(model = factor(model, levels = model_tags))
    
    # ── store metadata as attribute ───────────────────────────────────────────
    attr(out, "meta") <- list(
      base_folder        = base_folder,
      model_tags         = model_tags,
      model_colours      = model_colours,
      model_labels_short = model_labels_short,
      n_sample           = n_sample,
      n_last_its         = n_last_its )
    
    out %>% select(!c(time,age_br,preval))
  })
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ── 2. Plot: all cases per year, colour = model ───────────────────────────────

local({
  
  save_flag <- T
  
  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(df_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  
  l_data    <- l_params$data$l_ets_plot_multi_cntr
  data_yrs  <- unique(l_data$India$df_ets_plot$year)
  y_fixed   <- F
  
  df_plot <- df_all_models %>%
    filter(year %in% 2006:2018) %>%
    group_by(year,model, n_sim, eth) %>%
    summarise(value = sum(value), LLH = unique(LLH),.groups = "drop") %>%
    group_by(model, eth) %>%
    mutate(LLH = mean(LLH))
  # print(df_plot)
  
  df_llh <- df_plot %>%
    group_by(model, eth) %>%
    summarise(LLH   = unique(LLH),
              value = max(value),.groups = "drop")
  
  df_data <- imap(l_data,
                  ~.x$df_ets_plot %>% mutate(eth =.y)) %>%
    bind_rows() %>%
    group_by(year, eth) %>%
    summarise(data = sum(value, na.rm = TRUE),.groups = "drop")
  
  p <- df_plot %>%
    ggplot(aes(x = year, colour = model, fill = model)) +
    facet_wrap(~eth, scales = ifelse(y_fixed, "fixed", "free_y")) +
    geom_line(aes(y = value, group = interaction(n_sim, model)),
              alpha = 1/4, linewidth = 0.4) +
    geom_point(data        = df_data,
               aes(x = year, y = data),
               colour      = "red", alpha = 1/2, size = 3,
               inherit.aes = F) +
    geom_text(data = df_llh,
              aes(y     = -Inf,
                  x     = -Inf,
                  vjust = -0.5-(as.numeric(model)-1)*1.5,
                  label = paste0("LLH=", round(LLH))),
              hjust       = -0.1,
              size        = 5, alpha=1,
              show.legend = FALSE) +
    scale_colour_manual(name   = "Model",
                        values = model_colours,
                        labels = model_labels_short) +
    scale_fill_manual(  name   = "Model",
                        values = model_colours,
                        labels = model_labels_short) +
    scale_x_continuous(breaks = seq(min(data_yrs), max(data_yrs), 2)) +
    scale_y_continuous(limits = c(0,NA)) +
    xlab("") + ylab("case number") +
    ggtitle("All cases per year - model comparison") +
    theme_bw() + l_params$joint$standard_theme
  theme(legend.position = "top")
  
  print(p)
  
  if (save_flag) {
    plot_out <- paste0(base_folder, "summary_plots/fit/all_cases_model_comparison.pdf")
    dir.create(dirname(plot_out), showWarnings = F, recursive = TRUE)
    ggsave(plot_out, plot = p, width = 33, height = 16, units = "cm")
  }
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# TSE and age distributions

local({
  
  save_flag <- T
  
  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(df_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  
  l_ets       <- l_params$data$l_ets_plot_multi_cntr
  sel_yrs     <- unique(l_ets$India$df_ets_plot$year)
  filter_yrs  <- 2
  plot_pars   <- list(alpha = 1/3, size = 1.5)
  
  
  # ── observed data (same across models) ───────────────────────────────────
  df_data_base <- lapply(names(l_ets), \(x)
                         l_ets[[x]]$df_ets_plot %>% mutate(eth = x)) %>%
    bind_rows() %>%
    filter(year %% filter_yrs == 0) %>%
    rename(data = value) %>%
    mutate(eth = fcn_shorten_geogr_names(eth))
  
  # ── per-model mean LLH ────────────────────────────────────────────────────
  df_llh <- df_all_models %>%
    distinct(model, n_sim, eth, LLH) %>%
    group_by(model, n_sim) %>%
    summarise(LLH = sum(LLH),.groups = "drop") %>%
    group_by(model) %>%
    summarise(LLH = mean(LLH),.groups = "drop")
  
  for (sel_var in c("n_tse","age")) {
    
    # ── simulated ─────────────────────────────────────────────────────────
    df_plot <- df_all_models %>%
      filter(year %in% sel_yrs, year %% filter_yrs == 0) %>%
      group_by(model, year, eth, age, n_tse, n_sim) %>%
      summarise(simulated = sum(value, na.rm = T),.groups = "drop") %>%
      group_by(model, year, !!sym(sel_var), eth, n_sim) %>%
      summarise(simulated = sum(simulated, na.rm = T),.groups = "drop") %>%
      mutate(eth = fcn_shorten_geogr_names(eth))
    
    # ── observed ──────────────────────────────────────────────────────────
    df_data <- df_data_base %>%
      group_by(year, !!sym(sel_var), eth) %>%
      summarise(data = sum(data, na.rm = T),.groups = "drop")
    
    xlab_str <- ifelse(grepl("age", sel_var), "age", "time since entry (years)")
    
    p <- df_plot %>%
      ggplot(aes(x = !!sym(sel_var))) +
      facet_grid(eth ~ year, scales = "free_y") +
      # simulated lines — colour by model
      geom_line(aes(y=simulated,
                    group = interaction(n_sim, model),
                    colour= model),
                alpha=1/3, linewidth=1) +
      # observed data — red points, same across models
      geom_point(data = df_data,
                 aes(y = data), # x = year, 
                 colour="black", alpha=plot_pars$alpha,
                 size=plot_pars$size) + # ,inherit.aes=F
      # LLH labels per model in bottom-left
      # geom_text(data = df_llh,
      #           aes(label = paste0("LLH=", round(LLH)),
      #               colour = model,
      #               vjust  = -0.5 - (as.numeric(model) - 1) * 1.8),
      #           x           = -Inf,
      #           y           = -Inf,
      #           hjust       = -0.1,
      #           size        = 2.5,
      #           show.legend = F) +
      scale_colour_manual(name   = "Model",
                          values = model_colours,
                          labels = model_labels_short) +
      xlab(xlab_str) + ylab("case number") +
      ggtitle(paste0(
        ifelse(grepl("age", sel_var),"Age","Time-since-entry"),
        " distributions — model comparison")) +
      theme_bw() +
      l_params$joint$standard_theme +
      theme(legend.position = "top")
    
    p <- p + if (grepl("age", sel_var)) {
      scale_x_discrete(breaks = show_every_nth(n = 8))
    } else {
      scale_x_continuous()
    }
    
    if (save_flag) {
      plot_out <- paste0(base_folder, "summary_plots/fit/distrib_", sel_var,
                         "_by_year_model_comparison.pdf")
      dir.create(dirname(plot_out), showWarnings = F, recursive = T)
      ggsave(plot_out, p, width = 33, height = 18, units = "cm")
    }
    
    print(p)
    
    
  } # end of for loop
  
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PANELS ARE TSE, YEARS are on X-AXIS

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PANELS ARE TSE, YEARS are on X-AXIS

local({
  
  save_flag <- T
  
  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(df_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  
  l_ets        <- l_params$data$l_ets_plot_multi_cntr
  sel_yrs      <- unique(l_ets$India$df_ets_plot$year)
  tse_show_max <- 9
  plot_pars    <- list(alpha = 1/3, size = 1.5)
  
  # ── observed data (same across models) ────────────────────────────────────
  df_data_base <- lapply(names(l_ets), \(x)
                         l_ets[[x]]$df_ets_plot %>% mutate(eth = x)) %>%
    bind_rows() %>%
    rename(data = value) %>%
    mutate(eth = fcn_shorten_geogr_names(eth))
  
  # ── per-model mean LLH ────────────────────────────────────────────────────
  df_llh <- df_all_models %>%
    distinct(model, n_sim, eth, LLH) %>%
    group_by(model, n_sim) %>%
    summarise(LLH = sum(LLH),.groups = "drop") %>%
    group_by(model) %>%
    summarise(LLH = mean(LLH),.groups = "drop")
  
  for (sel_var in c("n_tse", "age")[1]) {
    
    # ── simulated ─────────────────────────────────────────────────────────
    df_plot <- df_all_models %>%
      filter(year %in% sel_yrs) %>%
      group_by(model, year, eth, age, n_tse, n_sim) %>%
      summarise(simulated = sum(value, na.rm = TRUE),.groups = "drop") %>%
      group_by(model, year, !!sym(sel_var), eth, n_sim) %>%
      summarise(simulated = sum(simulated, na.rm = TRUE),.groups = "drop") %>%
      mutate(eth = fcn_shorten_geogr_names(eth)) %>%
      filter(!!sym(sel_var) <= tse_show_max) %>%
      mutate(
        sel_var_lab = paste0("[", 2 * (!!sym(sel_var) - 1),
                             ",", 2 * !!sym(sel_var), ")"),
        sel_var_lab = factor(sel_var_lab, levels = unique(sel_var_lab))
      )
    
    # ── observed ──────────────────────────────────────────────────────────
    df_data <- df_data_base %>%
      group_by(year, !!sym(sel_var), eth) %>%
      summarise(data = sum(data, na.rm = TRUE),.groups = "drop") %>%
      filter(as.numeric(!!sym(sel_var)) <= tse_show_max) %>%
      mutate(
        sel_var_lab = paste0("[", 2 * (!!sym(sel_var) - 1),
                             ",", 2 * !!sym(sel_var), ")"),
        sel_var_lab = factor(sel_var_lab, levels = unique(sel_var_lab))
      )
    
    p <- df_plot %>%
      ggplot(aes(x = year)) +
      facet_grid(eth ~ sel_var_lab, scales = "free_y") +
      
      # simulated lines — colour by model
      geom_line(aes(y     = simulated,
                    group = interaction(n_sim, model),
                    colour = model),
                alpha = 1/3, linewidth = 1/3) +
      
      # observed data — black points, same across models
      geom_point(data   = df_data,
                 aes(x = year, y = data),
                 colour = "black", alpha = plot_pars$alpha,
                 size   = plot_pars$size) +
      
      scale_colour_manual(name   = "Model",
                          values = model_colours,
                          labels = model_labels_short) +
      guides(colour = guide_legend(
        override.aes = list(alpha = 1, linewidth = 1.5))) +
      xlab("") + ylab("case number") +
      ggtitle(paste0(
        ifelse(grepl("age", sel_var), "Age", "Time-since-entry"),
        " distributions (year on x-axis) — model comparison")) +
      theme_bw() +
      l_params$joint$standard_theme +
      theme(axis.text.x = element_text(angle = 0, size = 13),
            legend.position = "top")
    
    p <- p + if (grepl("age", sel_var)) {
      scale_x_discrete(breaks = show_every_nth(n = 8))
    } else {
      scale_x_continuous()
    }
    
    if (save_flag) {
      plot_out <- paste0(base_folder, "summary_plots/fit/distrib_", sel_var,
                         "_year_xaxis_model_comparison.pdf")
      dir.create(dirname(plot_out), showWarnings = FALSE, recursive = TRUE)
      ggsave(plot_out, p, width = 40, height = 18, units = "cm")
    }
    
    print(p)
    
  } # end for loop
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOTS PER ethnicity: age distributions (x-axis) 
# faceted by time-since-entry (rows) and year (columns)


local({
  
  save_flag    <- TRUE
  x_n_show_discr <- 8
  y_axes_up_lim  <- NA
  line_w_val     <- 1/2
  y_scale_val    <- "fixed"   # or "free_y"
  sel_yrs        <- seq(2006, 2018, 2)
  
  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(df_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  model_tags         <- meta$model_tags
  
  list_par <- l_params
  
  # ── TSE brackets (computed once) ─────────────────────────────────────────
  tse_brackets <- c("0-2", "2-6", "6-10", "10-20", "20+")
  brk_df <- tibble(lab = tse_brackets) %>%
    mutate(
      lower = parse_number(sub("-.+$", "", lab)),
      upper = if_else(grepl("\\+", lab), Inf,
                      parse_number(sub("^.+-", "", lab)))
    )
  tse_breaks <- sort(unique(c(brk_df$lower[1],
                              brk_df$upper[is.finite(brk_df$upper)],
                              Inf)))
  
  # ── observed data (computed once, outside loops) ─────────────────────────
  df_data_all <- lapply(
    names(list_par$data$l_ets_plot_multi_cntr),
    \(sel_eth)
    list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
      mutate(
        eth         = sel_eth,
        tse_val     = n_tse * list_par$joint$d_age,
        tse_bracket = cut(tse_val, breaks = tse_breaks,
                          labels = tse_brackets,
                          right = TRUE, include.lowest = TRUE)
      ) %>%
      group_by(eth, year, tse_bracket, age) %>%
      summarise(value = sum(value, na.rm = TRUE),
                type  = "data",.groups = "drop")
  ) %>% bind_rows()
  
  # ── loop: ethnicity × model ───────────────────────────────────────────────
  for (sel_eth in names(list_par$data$l_ets_plot_multi_cntr)) {
    for (k_model in seq_along(model_tags)) {
      
      mod_tag   <- model_tags[k_model]
      mod_label <- model_labels_short[k_model]
      mod_col   <- model_colours[[k_model]]
      
      cat("Plotting:", sel_eth, "|", mod_label, "\n")
      
      # ── simulated for this eth × model ──────────────────────────────────
      df_tse_brackets <- df_all_models %>%
        filter(model == mod_tag, grepl(sel_eth, eth),
               year %in% sel_yrs) %>%
        mutate(
          tse_val     = n_tse * list_par$joint$d_age,
          tse_bracket = cut(tse_val, breaks = tse_breaks,
                            labels = tse_brackets,
                            right = TRUE, include.lowest = TRUE)
        )
      
      # mean across sims per L_type (for stacked bar)
      sim_by_type <- df_tse_brackets %>%
        group_by(year, tse_bracket, age, n_sim, L_type) %>%
        summarise(value = sum(value, na.rm = TRUE),.groups = "drop") %>%
        group_by(year, tse_bracket, age, L_type) %>%
        summarise(value = mean(value),.groups = "drop")
      
      # observed for this eth
      df_data <- df_data_all %>%
        filter(eth == sel_eth, year %in% sel_yrs)
      
      # combined for geom_line / geom_point
      df_plot <- bind_rows(
        df_tse_brackets %>%
          group_by(year, tse_bracket, age, n_sim) %>%
          summarise(value = sum(value), type = "simul",.groups = "drop"),
        df_data %>% select(!eth)
      )
      
      # ── plot ─────────────────────────────────────────────────────────────
      p <- df_plot %>%
        ggplot(aes(x = age, y = value)) +
        facet_grid(tse_bracket ~ year, scales = y_scale_val) +
        
        # simulated lines
        geom_line(data      = df_plot %>% filter(grepl("sim", type)),
                  aes(group = n_sim),
                  linewidth = line_w_val,
                  colour    = mod_col,      # ← model colour
                  alpha     = 1/3) +
        
        # observed points
        geom_point(data   = df_plot %>% filter(grepl("data", type)),
                   colour = "red", alpha = 1/2) +
        
        # Lf/Ls stacked bar
        geom_bar(data  = sim_by_type,
                 aes(fill = L_type, group = 1),
                 stat   = "identity",
                 alpha  = 1/3, colour = NA) +
        
        scale_x_discrete(breaks = show_every_nth(n = x_n_show_discr)) +
        scale_y_continuous(expand = expansion(0.02, 0.12)) +
        scale_fill_manual(values = c("lightgrey", "blue")) +
        
        labs(x = "", y = "case number", fill = "latent type",
             title   = sel_eth,
             subtitle = mod_label) +      # ← model version shown here
        
        theme_bw() +
        list_par$joint$standard_theme +
        theme(legend.position = "top")
      
      if (!is.na(y_axes_up_lim)) {
        p <- p + ylim(NA, y_axes_up_lim)
      }
      
      # ── save ─────────────────────────────────────────────────────────────
      if (save_flag) {
        filename <- paste0(
          base_folder, "summary_plots/fit/tse_age_sim_fit/tse_age_year_",
          sel_eth, "_",
          gsub("foicob_foiuk_fixed_expdecay_", "", mod_tag),  # ← model in filename
          ifelse(grepl("fix", y_scale_val), "_yfixed", ""),
          ".pdf")
        dir.create(dirname(filename), showWarnings = FALSE, recursive = TRUE)
        print(filename)
        ggsave(filename, plot = p, width = 44, height = 22,
               units = "cm", device = cairo_pdf)
      }
      
      print(p)
      
    } # end model loop
  }   # end eth loop
})