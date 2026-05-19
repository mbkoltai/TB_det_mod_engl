# Folder containing yourlog files
output_folder <- "output/inflow_progr_immigr/mcmc/red_by_foi_exp_decay/foicob_foiuk_fixed_expdecay/"

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Combine all logs into one data frame
all_draws <- with(
  list(files = list.files(output_folder, pattern="\\.log$", full.names = TRUE)),
  map2_dfr(files, seq_along(files), function(file, file_index) {
    message("Processing file: ", basename(file))
    extract_mcmc_rows_from_logfile(file, file_index)
  })
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot boxplot

with(list(n_last = 200), {
  
  # Make 'file' factor from file_index for plotting
  all_draws <- all_draws %>% mutate(file = factor(file_index),
                                    n_it = n_it_acc)
  
  # Initial guesses
  df_start <- all_draws %>% 
    group_by(file) %>% 
    filter(n_it == min(n_it) & !grepl("sum|post|LLH",parameter))
  
  # Select last n_last iterations per chain
  df_plot <- all_draws %>%
    ungroup() %>%
    filter(!grepl("sum|post|LLH",parameter)) %>%
    filter(file %in% unique(df_start$file)) %>%
    group_by(file) %>%
    mutate(n_it_rel = 1 + n_it - min(n_it)) %>%
    filter(n_it_rel > max(n_it_rel) - n_last)
  
  # Median / mean values per parameter
  df_mean <- df_plot %>% 
    group_by(parameter) %>%
    summarise(mean_val = mean(value),
              median_val = median(value), .groups="drop")
  
  title_str <- paste0("Posterior distributions per parameter and file, last ",
                      n_last," iters")
  
  # Boxplot
  p <- df_plot %>%
    ggplot(aes(x=file, y=value)) +
    geom_boxplot(outlier.alpha=0.2, outlier.size=0.1) +
    facet_wrap(~parameter, scales="free_y") +
    geom_vline(
      data=data.frame(xintercept=seq(1.5, length(levels(all_draws$file)) - 0.5, by=1)),
      aes(xintercept=xintercept),
      colour="grey80", linewidth=0.3
    ) +
    geom_point(data=df_start, aes(color="initial guesses"), shape=21) +
    scale_color_manual(name = "", values = c("initial guesses" = "red")) +
    geom_hline(data = df_mean, aes(yintercept=median_val), linewidth=0.5, color="blue") +
    geom_text(data = df_mean,
              aes(x=4.5, y=median_val, label = signif(median_val,2)),
              vjust=-0.5, color="blue", size=5) +
    theme_bw() +
    theme(axis.text.x = element_text(angle=90, vjust=0.5, hjust=1),
          strip.text = element_text(size=10),
          panel.grid = element_blank()) +
    labs(x="", y="param values", title=title_str) +
    guides(fill="none") +
    theme(legend.position="top")
  
  print(p)
  
  # Save
  chain_tag <- ifelse(identical(unique(df_plot$file),
                                unique(all_draws$file)),"","_sel_chains")
  ggsave(paste0(output_folder, "plots/summ_stats", chain_tag, ".pdf"),
         width=33, height=16, units="cm")
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### caterpillar

local({
  # Make file factor and n_it
  all_draws <- all_draws %>% mutate(file = factor(file_index),
                                    n_it = n_it_acc)
  
  for (k_par in 2:2) {  # can loop 1:2 if you want traces by file and parameter
    str_vars <- c("file", "parameter")
    n_it_last = 200
    
    df_plot <- all_draws %>%
      group_by(file) %>%
      mutate(n_it_rel = 1 + n_it - min(n_it)) %>%
      filter(n_it_rel > max(n_it_rel) - n_it_last &
               !grepl("post|LLH", parameter)) %>%
      mutate(n_it_rel = n_it_rel - min(n_it_rel))  # reset to 0 start
    
    chain_tag <- ifelse(identical(unique(df_plot$file), unique(all_draws$file)), "", "_sel_chains")
    
    p <- df_plot %>%
      ggplot() +
      facet_wrap(~get(str_vars[k_par]), scales = c("fixed", "free_y")[k_par]) +
      geom_line(aes(
        x = n_it_rel,
        y = value,
        group = get(str_vars[setdiff(1:2, k_par)]),
        color = get(str_vars[setdiff(1:2, k_par)])
      ), alpha = 0.5) +
      scale_x_continuous(expand = expansion(0.01)) +
      labs(color = str_vars[setdiff(1:2, k_par)]) +
      theme_bw()
    
    print(p)
    
    # SAVE
    if (TRUE) {
      ggsave(
        paste0(output_folder, "plots/traces_by_", str_vars[k_par], chain_tag, ".pdf"),
        width = 33, height = 16, units = "cm"
      )
    }
    
  }  # for loop end
})  # local end

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### density

with(list(), {
  
  n_cutoff <- 200
  
  # Make file factor and n_it
  all_draws <- all_draws %>% mutate(file = factor(file_index),
                                    n_it = n_it_acc)
  
  df_plot <- all_draws %>%
    filter(!grepl("sum|prior", parameter)) %>%  # keep numeric parameters only
    # optional: shorten names if you have fcn_shorten_geogr_names
    mutate(parameter = factor(parameter, 
                              levels = c(
                                sort(setdiff(unique(parameter),
                                             parameter[grepl("^post", parameter)])),
                                sort(unique(parameter[grepl("^post", parameter)]))
                              ))) %>%
    group_by(file) %>%
    filter(n_it > max(n_it) - n_cutoff) %>%  # last 2000 iterations
    ungroup()
  
  chain_tag <- ifelse(
    identical(unique(df_plot$file), unique(all_draws$file)), "", "_sel_chains"
  )
  
  df_means <- df_plot %>%
    group_by(parameter, file) %>%
    summarise(mean_value = mean(value), .groups = "drop")
  
  p <- df_plot %>%
    ggplot(aes(x = value, color = factor(file), group = file)) +
    facet_wrap(~parameter, scales = "free") +
    geom_density() +
    geom_vline(data = df_means,
               aes(xintercept = mean_value, color = factor(file), group = file),
               linewidth = 0.5) +
    xlab("") + labs(color = "Chain") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 0),
          legend.position = "none")
  
  print(p)
  
  if (T) {
    ggsave(paste0(output_folder, "plots/density_plots", chain_tag, ".pdf"),
           width = 44, height = 22, units = "cm")
  }
  
})
