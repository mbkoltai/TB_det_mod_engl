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
    "foicob_foiuk_fixed_expdecay_startyr2000"        ="#E69F00",
    "foicob_foiuk_fixed_expdecay_startyr2005"        ="#56B4E9",
    "foicob_foiuk_fixed_expdecay_startyr2010"        ="#009E73",
    "foicob_foiuk_fixed_expdecay_startyr2010_PAK2005"="#CC79A7")

  output_folders <- setNames(paste0(base_folder, model_tags, "/"), model_tags)

  # ── 1. Read all chains ─────────────────────────────────────────────────────

  all_draws_multi <- map2_dfr(
    output_folders, names(output_folders),
    function(folder, model_label) {
      files <- list.files(folder, pattern="\\.Rdata$", full.names=T)
      map2_dfr(files, seq_along(files),
               ~extract_mcmc_params(.x,.y, burn_in=0, adapt_burn_in=F)) %>%
        mutate(model=model_label)
    }
  ) %>%
    mutate(
      model=factor(model, levels=model_tags),
      parameter=gsub("cob_trend_coeff","FoI",parameter),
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
    model_tags        =model_tags,
    model_labels_short=model_labels_short,
    model_colours     =model_colours,
    base_folder       =base_folder,
    n_last            =n_last
  )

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
  meta               <- attr(df_plot, "meta")
  model_tags         <- meta$model_tags
  model_labels_short <- meta$model_labels_short
  
  model_labels_short <- meta$model_labels_short %>%
        gsub("startyr", "",.) %>%          # "startyr2000" → "start yr=2000"
        gsub("_PAK(\\d+)", "\nPAK=\\1",.) %>%      # "_PAK2005"    → ",\nPAK=2005"
        gsub("=2010,", "=2010",.)                    # clean up double comma edge case
  # print(model_labels_short)
  
  model_colours      <- meta$model_colours
  base_folder        <- meta$base_folder
  n_last             <- meta$n_last

  # ── 3. Per-model median ────────────────────────────────────────────────────

  df_median <- df_plot %>%
    group_by(model, parameter) %>%
    summarise(median_val=median(value),.groups="drop")
    
  # View(df_median)
  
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
      fun      =median,
      geom     ="crossbar",
      width    =0.5,
      linewidth=0.4,
      alpha    =0.35,
      position =position_dodge(width=0.75) ) +
    # Median dot
    stat_summary(
      fun     =median,
      geom    ="point",
      shape   =18,
      size    =2.5,
      colour  ="black",
      position=position_dodge(width=0.75) ) +

    # Median label
    geom_text( data=df_median,
      aes(x=model, y=median_val, 
        label=ifelse(abs(median_val)>1e3, round(median_val), signif(median_val,3) ) ),
      # vjust=-0.75, 
      hjust=1, nudge_x=-0.28, size=4.5,
      colour="black",
      inherit.aes =F ) +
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
      expand = expansion(mult = c(0.25,0.05))    ) +
    # scale_y_continuous(limits=c(0,NA)) +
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
          "plots/model_comparison_summ", 
      ifelse(any(grepl("LLH",unique(df_plot$parameter))),"_LLH","" ),".png")
    dir.create(dirname(plot_out), showWarnings=F, recursive=T)
    ggsave(plot_out, plot=p, width=48, height=25, units="cm")
  }

  print(p)
})
