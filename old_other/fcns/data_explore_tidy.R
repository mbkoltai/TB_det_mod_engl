# load settings (libraries, plotting settings)
source("fcns/fcns.R")
library(httr)
### ### ### ###
# ETS data explore

# all columns found in the tables
# [1] "age"  "age_grp5"             "alcuse"               "anyriskfactor"        "currentdruguse"       "currentlyhomeless"
# [7] "currentlyinprison"    "dot"        "druguse"       "druguse_1"            "druguselast5yrs"      "ethgrp"
# [13] "homeless"             "homelesslast5yrs"     "homelessmorethan5yrs" "inpat"       "n"    "nofixedabode"
# [19] "prison"       "prisonabroad"      "prisonabroad_1"    "prisonabroad_2"    "prisonlast5yrs"   "prisonmorethan5yrs"
# [25] "prisonuk"             "sex"                  "sputsmear"            "startedtreat"         "tb_type"      "timesinceent"
# [31] "ukborn"               "year"

ETS_total_TB_cases <- read_csv("data/ETS files/ETS_total_TB_cases.csv")

# summary stats: ethn data
aggr_ethn <- ETS_total_TB_cases %>%
  group_by(year, ethgrp) %>%
  summarise(num_cases = n()) %>%
  group_by(year) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  filter(!ethgrp %in% "Black_Other") %>%
  pivot_longer(!c(year, ethgrp)) %>%
  ungroup() # %>% mutate(ethgrp=gsub("_","\n",ethgrp))
# plot
aggr_ethn %>%
  ggplot(aes(x = year, y = value, color = ethgrp)) +
  facet_wrap(~name, scales = "free_y") +
  geom_line() +
  geom_point() +
  geom_point(data = data.frame(year = 2018, value = 0), color = NA) +
  geom_text_repel(
    data = aggr_ethn %>% filter(year == max(year)),
    aes(x = max(year) + 1, y = value, label = ethgrp), show.legend = FALSE
  ) +
  scale_x_continuous(breaks = 2006:2018) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  theme_bw() +
  standard_theme
# save
ggsave("output/ETS_plots/ETS_total_TB_cases/totals_ethn_group.png", width = 33, height = 22, units = "cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot by age, faceted by ethnicity

# n_agegroups=6 # library(colorspace); library(scales);
# # palette <- choose_palette("sequential", n=n_agegroups, type = "diverging", name = "Protanopia")
# cbbPalette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")[1:n_agegroups]
# by age groups
age_grps_ordered <- sprintf("[%d,%d)", seq(0, 75, 5), seq(5, 80, 5))
age_grps_ordered <- c(age_grps_ordered, "80+")
dec_groups <- sprintf("[%d,%d)", seq(0, 70, 10), seq(10, 80, 10))
dec_groups <- c(dec_groups, "80+")
max_agelim <- tail(age_grps_ordered, 1)
sel_years <- c(2006, 2010, 2014, 2018)
col_gradient <- colorRampPalette(c("blue", "red"))(length(sel_years))

# AGE DISTRIBUTION OF CASES
k_var <- 1
ETS_total_TB_cases %>%
  filter(!is.na(age_grp5)) %>% # very few NAs in whole dataset
  mutate(
    age_grp5 = factor(ifelse(
      as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5)) >= as.numeric(gsub("\\+", "", max_agelim)),
      max_agelim, age_grp5
    ), levels = age_grps_ordered),
    age_grp10 = dec_groups[floor((as.numeric(age_grp5) - 1) / 2) + 1]
  ) %>%
  group_by(year, ethgrp, age_grp10) %>%
  summarise(num_cases = n()) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, age_grp10)) %>%
  ungroup() %>% # %>% mutate(ethgrp=gsub("_","\n",ethgrp))
  filter(name %in% c("num_cases", "perc_cases")[k_var] & (year %in% sel_years) &
    !ethgrp %in% c("missing", "Mixed_Other", "Black_Other")) %>%
  ggplot(aes(x = age_grp10, y = value, color = factor(year), group = year)) +
  facet_wrap(~ethgrp, scales = "free_y") + #
  geom_line() +
  geom_point(shape = 21) +
  geom_point(data = data.frame(year = 2016, value = c(0, 22), age_grp10 = max_agelim), color = NA) +
  scale_y_continuous(expand = expansion(0.01, 0)) + # scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) +
  # scale_color_gradient2(low="blue",high = "red",mid = "grey",midpoint = 2012) +
  scale_color_manual(values = col_gradient) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/age_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ###
# time series, faceted age~ethnicity,
# color: EP or P_EP, linetype: UK / nonUK born

list_k_vars <- lapply(1:4, function(x) array(data.frame(expand_grid(1:2, c(T, F)))[x, ]))
for (k_k in 1:length(list_k_vars)) {
  k_var <- list_k_vars[[k_k]][[1]]
  sel_var <- c("num_cases", "perc_cases")[k_var]
  log_flag <- list_k_vars[[k_k]][[2]]
  ukborn_tbtype_cols <- c("blue", "red", "lightblue3", "indianred")

  p <- ETS_total_TB_cases %>%
    rename(num_cases = n) %>%
    filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other", "missing", "Mixed_Other")) %>%
    mutate(
      age_grp5 = factor(ifelse(as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5)) >= 80, "80+", age_grp5),
        levels = age_grps_ordered
      ),
      age_grp10 = gsub("0-10|10-20", "0-20", dec_groups[floor((as.numeric(age_grp5) - 1) / 2) + 1]),
      tb_type = ifelse(grepl("extrapulmonary_only", tb_type), "EP_only", "P_EP"), ethgrp = gsub("_", "\n", ethgrp)
    ) %>%
    filter(!ukborn %in% "missing") %>%
    group_by(year, ethgrp, ukborn, tb_type, age_grp10) %>%
    summarise(num_cases = sum(num_cases)) %>%
    group_by(year, ethgrp, ukborn, tb_type) %>%
    mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
    filter(!is.na(age_grp10)) %>%
    mutate(
      ukborn = gsub("_born|-born", "", ukborn),
      tbtype_ukborn = factor(paste0(gsub("_only", "", tb_type), "[", ukborn, "]"),
        levels = c("EP[uk]", "P_EP[uk]", "EP[non_uk]", "P_EP[non_uk]")
      )
    ) %>%
    ggplot(aes(x = year, y = get(sel_var), color = tbtype_ukborn, group = tbtype_ukborn)) +
    facet_grid(ethgrp ~ age_grp10, scales = "free_y") +
    geom_line() +
    geom_point(shape = 21, size = 1 / 3) + # geom_point(data=data.frame(year=2018,num_cases=0),color=NA) +
    scale_x_continuous(breaks = 2008 + (0:3) * 4, expand = expansion(0.02, 0)) +
    labs(linetype = "", color = "") +
    xlab("") +
    ylab(c("# cases", "% cases")[k_var]) +
    scale_linetype_manual(values = c("dashed", "solid")) +
    scale_color_manual(values = ukborn_tbtype_cols) +
    theme_bw() +
    standard_theme +
    theme(
      legend.position = "top", strip.text.y = element_text(angle = 0),
      axis.text.x = element_text(angle = 0, size = 10)
    )
  if (log_flag) {
    p <- p + scale_y_log10(limits = c(1, 400))
  } else {
    p <- p + scale_y_continuous(expand = expansion(0.01, 0))
  }
  p
  # save
  ggsave(
    paste0(
      "output/ETS_plots/ETS_total_TB_cases/lineplot_",
      var_list[k_var], "_by_age_ethn", ifelse(log_flag, "_logscale", ""), ".png"
    ),
    width = 35, height = 22, units = "cm"
  )
}

### ### ### ### ### ### ### ### ### ### ###
# barplot, faceted by ETHN and AGE, color coded by EP/EP and UK/nonUK-born

ets_totalTBcases_aggr <- ETS_total_TB_cases %>%
  rename(num_cases = n) %>%
  filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other", "missing", "Mixed_Other") & !is.na(age_grp5)) %>%
  mutate(
    age_num = as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5)),
    age_grp10 = case_when(
      age_num < 15 ~ age_gr_from15[1], # age %in% c("[0,5)","[5,10)","[10,15)")
      age_num >= 75 ~ tail(age_gr_from15, 1)
    )
  ) %>%
  rowwise() %>%
  mutate(
    age_grp10 = factor(age_grp10, ifelse(is.na(age_grp10),
      paste0("[", seq(15, 65, 10), "-", seq(25, 75, 10), ")")[floor((age_num - 5) / 10)], age_grp10
    ),
    levels = age_gr_from15
    ),
    tb_type = ifelse(grepl("extrapulmonary_only", tb_type), "EP_only", "P_EP"),
    ethgrp = gsub("_", "\n", ethgrp)
  ) %>%
  select(!age_num) %>%
  filter(!ukborn %in% "missing") %>%
  group_by(year, ethgrp, ukborn, tb_type, age_grp10) %>%
  summarise(num_cases = sum(num_cases)) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_all_cases = 100 * num_cases / sum(num_cases)) %>% # ungroup() %>%
  group_by(year, ethgrp, age_grp10) %>%
  mutate(perc_cases_agegrp = 100 * num_cases / sum(num_cases)) %>%
  filter(!is.na(age_grp10))

var_list <- c("num_cases", "perc_all_cases", "perc_cases_agegrp")
k_var <- 3
sel_var <- var_list[k_var]

for (k_var in 1:3) {
  sel_var <- var_list[k_var]

  ets_totalTBcases_aggr %>%
    mutate(
      ukborn = gsub("_born|-born", "", ukborn),
      tbtype_ukborn = factor(paste0(gsub("_only", "", tb_type), "[", ukborn, "]"),
        levels = c("EP[uk]", "P_EP[uk]", "EP[non_uk]", "P_EP[non_uk]")
      )
    ) %>%
    ggplot(aes(x = year, y = get(sel_var), fill = tbtype_ukborn, group = tbtype_ukborn)) +
    facet_grid(ethgrp ~ age_grp10, scales = "free_y") +
    # geom_area(colour="black",linewidth=1/5,alpha=2/3) + # geom_point(shape=21,color="black",size=1/3,position = "stack") +
    geom_bar(stat = "identity", position = "stack", colour = "black", linewidth = 1 / 5, alpha = 2 / 3) +
    scale_x_continuous(breaks = 2008 + (0:3) * 4, expand = expansion(0.02, 0)) +
    scale_y_continuous(expand = expansion(0.01, 0)) +
    labs(linetype = "", color = "") +
    xlab("") +
    ylab(c("# cases", "% cases (across age groups & types)", "% cases (of agegr)")[k_var]) +
    scale_fill_manual(values = ukborn_tbtype_cols) +
    labs(fill = "") +
    guides(fill = guide_legend(ncol = 2)) +
    theme_bw() +
    theme(
      legend.position = "top", strip.text.y = element_text(angle = 0),
      axis.text.x = element_text(angle = 0, size = 10)
    ) +
    standard_theme
  # save
  ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/bar_plot_", var_list[k_var], "_by_age_ethn.png"),
    width = 35, height = 22, units = "cm"
  )
}


### ### ### ### ### ### ### ### ### ### ###
# age, split by ukborn/nonukborn
k_var <- 2
sel_years <- c(2006, 2012, 2018)
col_gradient <- colorRampPalette(c("blue", "red"))(length(sel_years))
ETS_total_TB_cases %>%
  filter(!is.na(age_grp5)) %>% # very few NAs in whole dataset
  mutate(age_grp5 = factor(ifelse(as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5)) >= 90, "90+", age_grp5),
    levels = age_grps_ordered
  ), age_grp10 = dec_groups[floor((as.numeric(age_grp5) - 1) / 2) + 1]) %>%
  group_by(year, ethgrp, age_grp10, ukborn) %>%
  summarise(num_cases = n()) %>%
  group_by(year, ethgrp, ukborn) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, age_grp10, ukborn)) %>%
  ungroup() %>%
  filter(name %in% c("num_cases", "perc_cases")[k_var] & (year %in% sel_years) &
    !ethgrp %in% c("missing", "Mixed_Other", "Black_Other") & ukborn %in% c("non_uk_born", "uk-born")) %>%
  ggplot(aes(x = age_grp10, y = value, color = factor(year), group = interaction(year, ukborn), linetype = ukborn)) +
  facet_wrap(~ethgrp, scales = "free_y") +
  geom_line() +
  geom_point(shape = 21) +
  geom_point(data = data.frame(year = 2016, value = c(0, 22), age_grp10 = "90+", ukborn = "uk-born"), color = NA) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  labs(linetype = "", color = "") +
  scale_color_manual(values = col_gradient) +
  scale_linetype_manual(values = c("dashed", "solid")) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/age_UKborn_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot by UK-born/non-uk-born, faceted by ethnicity
k_var <- 1
ETS_total_TB_cases %>%
  group_by(year, ethgrp, ukborn) %>%
  summarise(num_cases = n()) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, ukborn)) %>%
  ungroup() %>% # %>% mutate(ethgrp=gsub("_","\n",ethgrp))
  mutate(ukborn = factor(ukborn, levels = c("missing", "uk-born", "non_uk_born"))) %>%
  filter(name %in% c("num_cases", "perc_cases")[k_var]) %>%
  ggplot(aes(x = year, y = value, color = ukborn)) +
  facet_wrap(~ethgrp, scales = "free_y") +
  geom_line() +
  geom_point() +
  geom_point(data = data.frame(year = 2018, value = 0), color = NA) +
  # geom_area() +
  scale_x_continuous(breaks = 2006:2018, expand = expansion(0.01, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/ukborn_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot by SEX, faceted by ethnicity
k_var <- 2
ETS_total_TB_cases %>%
  group_by(year, ethgrp, sex) %>%
  summarise(num_cases = n()) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, sex)) %>%
  ungroup() %>%
  filter(name %in% c("num_cases", "perc_cases")[k_var]) %>%
  ggplot(aes(x = year, y = value, fill = sex)) +
  facet_wrap(~ethgrp, scales = "free_y") +
  geom_area() +
  geom_hline(yintercept = c(NA, 50)[k_var], linewidth = 1 / 2, linetype = "dashed") +
  scale_x_continuous(breaks = 2006:2018, expand = expansion(0.01, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/sex_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot by pulm/extrapulm, faceted by ethnicity
k_var <- 2
ETS_total_TB_cases %>%
  group_by(year, ethgrp, tb_type) %>%
  summarise(num_cases = n()) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, tb_type)) %>%
  ungroup() %>%
  filter(name %in% c("num_cases", "perc_cases")[k_var]) %>%
  ggplot(aes(x = year, y = value, color = tb_type)) +
  facet_wrap(~ethgrp, scales = "free_y") +
  geom_line() +
  geom_point(shape = 21) +
  geom_point(data = data.frame(year = 2018, value = 0), color = NA) +
  # geom_area() +
  scale_x_continuous(breaks = 2006:2018, expand = expansion(0.01, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/tb_type_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot by SPUTUM posit/negat, faceted by ethnicity
k_var <- 1
ETS_total_TB_cases %>%
  group_by(year, ethgrp, sputsmear) %>%
  summarise(num_cases = n()) %>%
  filter(ethgrp %in% c("Bangladeshi", "Black_African", "Chinese", "Indian", "Pakistani", "White")) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, sputsmear)) %>%
  ungroup() %>%
  filter(name %in% c("num_cases", "perc_cases")[k_var]) %>%
  ggplot(aes(x = year, y = value, color = sputsmear)) +
  facet_wrap(~ethgrp, scales = "free_y") +
  geom_line() +
  geom_point(shape = 21) +
  geom_point(data = data.frame(year = 2018, value = c(0, 60)), color = NA) +
  # geom_area() +
  scale_x_continuous(breaks = 2006:2018, expand = expansion(0.01, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/sputum_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot by INPATIENT, faceted by ethnicity
k_var <- 2
ETS_total_TB_cases %>%
  group_by(year, ethgrp, inpat) %>%
  summarise(num_cases = n()) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, inpat)) %>%
  ungroup() %>%
  filter(name %in% c("num_cases", "perc_cases")[k_var]) %>%
  ggplot(aes(x = year, y = value, color = inpat)) +
  facet_wrap(~ethgrp, scales = "free_y") +
  geom_line() +
  geom_point(shape = 21) +
  geom_point(data = data.frame(year = 2018, value = c(0, 60)), color = NA) +
  # geom_area() +
  scale_x_continuous(breaks = 2006:2018, expand = expansion(0.01, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/inpatient_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ETS_outcomes.csv
ETS_outcomes <- read_csv("data/ETS files/ETS_outcomes.csv")

sel_cols <- colnames(ETS_outcomes)[6:27]
list_ets_aggr <- list()
for (k_col in 1:length(sel_cols)) {
  col_name <- sel_cols[k_col]
  list_ets_aggr[[k_col]] <- ETS_outcomes %>%
    group_by(ethgrp, ukborn, across({{ col_name }})) %>%
    summarise(n_cases = sum(n)) %>%
    rename(categ_val = {{ col_name }}) %>%
    mutate(categ = {{ col_name }}) %>%
    group_by(ethgrp, ukborn) %>%
    mutate(perc_cases = n_cases / sum(n_cases))
}

ets_outcomes_aggr <- bind_rows(list_ets_aggr) %>%
  relocate(categ, .before = categ_val) %>%
  mutate(categ_val = ifelse(is.na(categ_val), "missing", categ_val)) %>%
  group_by(ethgrp, ukborn, categ) %>%
  mutate(perc_cases_noNA = ifelse(!categ_val %in% "missing",
    n_cases / sum(n_cases[!categ_val %in% "missing"]), 0
  ))

# PLOT
k_var <- 1
sel_var <- c("perc_cases", "perc_cases_noNA")[k_var]
ets_outcomes_aggr %>%
  filter(!ethgrp %in% c("missing", "Black_Other", "Mixed_Other") &
    !categ %in% c("tb_type", "inpat", "dot", "anyriskfactor") &
    !ukborn %in% "missing") %>%
  mutate(ukborn = gsub("_born|-born", "", ukborn), ethgrp = gsub("_", "\n", ethgrp)) %>%
  group_by(categ) %>%
  mutate(
    missing_flag = mean(perc_cases[categ_val %in% "missing"]) > 0.9,
    all_no_flag = all(perc_cases[categ_val %in% "No"] > 0.9)
  ) %>%
  ungroup() %>%
  filter(!(missing_flag | all_no_flag) &
    categ_val %in% list(c("Yes", "No", "missing"), c("Yes", "No"))[[k_var]]) %>%
  ggplot(aes(x = ukborn, y = get(sel_var), fill = categ_val, group = categ_val)) +
  facet_grid(ethgrp ~ categ, scales = c("free", "fixed")[2]) +
  geom_bar(stat = "identity", position = c("stack", "dodge")[2], color = "black") + # ,na.rm=F
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab("proportion of cases") +
  labs(fill = "") + # coord_flip() +
  scale_fill_manual(values = list(c("lightgrey", "#F8766D", "#2ca02c"), c("#F8766D", "#2ca02c"))[[k_var]]) +
  theme_bw() +
  standard_theme +
  theme(
    axis.text.y = element_text(size = 9), axis.text.x = element_text(angle = 0),
    strip.text.y = element_text(angle = 0)
  ) # strip.text.x = element_blank(),
# save
ggsave(paste0("output/ETS_plots/ETS_outcomes/data_categ_availability", ifelse(k_var == 2, "_NArm", ""), ".png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ETS_started_treat.csv

ETS_started_treat <- read_csv("data/ETS files/ETS_started_treat.csv")

# % cases by tb_type (P/EP/both)
k_var <- 2
ETS_started_treat %>%
  group_by(year, ethgrp, tb_type) %>%
  summarise(num_cases = n()) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_cases = 100 * num_cases / sum(num_cases)) %>%
  pivot_longer(!c(year, ethgrp, tb_type)) %>%
  ungroup() %>%
  filter(name %in% c("num_cases", "perc_cases")[k_var]) %>%
  ggplot(aes(x = year, y = value, color = tb_type)) +
  facet_wrap(~ethgrp, scales = "free_y") +
  geom_line() +
  geom_point(shape = 21) +
  geom_point(data = data.frame(year = 2018, value = 0), color = NA) +
  # geom_area() +
  scale_x_continuous(breaks = 2006:2018, expand = expansion(0.01, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab(c("# cases", "% cases")[k_var]) +
  theme_bw() +
  standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_started_treat/tb_type_", c("num_", "prop_")[k_var], "by_ethn_group.png"),
  width = 33, height = 22, units = "cm"
)

# by age groups
# age_grps_ordered <- c("[0,5)", "[5,10)", "[10,15)", "[15,20)", "[20,25)", "[25,30)", "[30,35)",
#                       "[35,40)", "[40,45)", "[45,50)", "[50,55)", "[55,60)", "[60,65)",
#                       "[65,70)", "[70,75)", "[75,80)", "80+")
# dec_groups <- c("[0-10)", "[10-20)", "[20-30)", "[30-40)", "[40-50)",
#                  "[50-60)", "[60-70)", "[70-80)", "80+")
age_gr_from15 <- c("[0-15)", paste0("[", seq(15, 65, 10), "-", seq(25, 75, 10), ")"), "75+")

# aggregate
ets_treatment_aggr <- ETS_started_treat %>%
  rename(num_cases = n) %>%
  filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other", "missing", "Mixed_Other") & !is.na(age_grp5)) %>%
  mutate(
    age_num = as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5)),
    age_grp10 = case_when(
      age_num < 15 ~ age_gr_from15[1], # age %in% c("[0,5)","[5,10)","[10,15)")
      age_num >= 75 ~ tail(age_gr_from15, 1)
    )
  ) %>%
  rowwise() %>%
  mutate(
    age_grp10 = ifelse(is.na(age_grp10),
      paste0("[", seq(15, 65, 10), "-", seq(25, 75, 10), ")")[floor((age_num - 5) / 10)],
      age_grp10
    ),
    age_grp10 = factor(age_grp10, levels = age_gr_from15),
    tb_type = ifelse(grepl("extrapulmonary_only", tb_type), "EP_only", "P_EP"),
    ethgrp = gsub("_", "\n", ethgrp)
  ) %>%
  select(!age_num) %>%
  filter(!ukborn %in% "missing") %>%
  group_by(year, ethgrp, ukborn, tb_type, age_grp10) %>%
  summarise(num_cases = sum(num_cases)) %>%
  group_by(year, ethgrp) %>%
  mutate(perc_all_cases = 100 * num_cases / sum(num_cases)) %>% # ungroup() %>%
  group_by(year, ethgrp, age_grp10) %>%
  mutate(perc_cases_agegrp = 100 * num_cases / sum(num_cases)) %>%
  filter(!is.na(age_grp10))

# PLOT
var_list <- c("num_cases", "perc_all_cases", "perc_cases_agegrp")
k_var <- 3
sel_var <- var_list[k_var]
log_flag <- ifelse(k_var > 1, F, c(T, F)[2])
# lineplot: color=tb_type, linetype=uk_born/nonuk_born
p <- ets_treatment_aggr %>%
  mutate(
    ukborn = gsub("_born|-born", "", ukborn),
    tbtype_ukborn = factor(paste0(gsub("_only", "", tb_type), "[", ukborn, "]"),
      levels = c("EP[uk]", "P_EP[uk]", "EP[non_uk]", "P_EP[non_uk]")
    )
  ) %>%
  ggplot(aes(x = year, y = get(sel_var), color = tbtype_ukborn, group = tbtype_ukborn)) +
  facet_grid(ethgrp ~ age_grp10, scales = "free_y") +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1 / 3) +
  # geom_point(data=data.frame(year=2018,num_cases=0),color=NA) +
  scale_x_continuous(breaks = 2008 + (0:3) * 4, expand = expansion(0.02, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  guides(color = guide_legend(ncol = 2)) +
  labs(linetype = "", color = "") +
  xlab("") +
  ylab(c("# cases", "% all cases", "% cases in agegroup")[k_var]) +
  scale_color_manual(values = c("blue", "red", "lightblue", "indianred")) + # scale_linetype_manual(values = c("dashed","solid")) +
  theme_bw() +
  standard_theme +
  theme(
    legend.position = "top", strip.text.y = element_text(angle = 0),
    axis.text.x = element_text(angle = 0, size = 10)
  )
if (log_flag) {
  p <- p + scale_y_log10(limits = c(1, ifelse(k_var == 1, 1.01 * max(ets_treatment_aggr$num_cases), 100)))
}
p
# save
ggsave(paste0(
  "output/ETS_plots/ETS_started_treat/lineplot_", var_list[k_var],
  "_by_age_ethn", ifelse(log_flag, "_logscale", ""), ".png"
), width = 35, height = 22, units = "cm")

# "ETS_started_treat.csv" approx. same as "ETS_total_TB_cases"

# AREA PLOT
for (k_var in 1:3) {
  sel_var <- var_list[k_var]
  ets_treatment_aggr %>%
    mutate(
      ukborn = gsub("_born|-born", "", ukborn),
      tbtype_ukborn = factor(paste0(gsub("_only", "", tb_type), "[", ukborn, "]"),
        levels = c("EP[uk]", "P_EP[uk]", "EP[non_uk]", "P_EP[non_uk]")
      )
    ) %>%
    ggplot(aes(x = year, y = get(sel_var), fill = tbtype_ukborn, group = tbtype_ukborn)) +
    facet_grid(ethgrp ~ age_grp10, scales = "free_y") +
    # geom_area(colour="black",linewidth=1/5,alpha=2/3) +
    # geom_point(shape=21,color="black",size=1/3,position = "stack") +
    geom_bar(stat = "identity", position = "stack", colour = "black", linewidth = 1 / 5, alpha = 2 / 3) +
    scale_x_continuous(breaks = 2008 + (0:3) * 4, expand = expansion(0.02, 0)) +
    scale_y_continuous(expand = expansion(0.01, 0)) +
    labs(linetype = "", color = "") +
    xlab("") +
    ylab(c("# cases", "% cases (across age groups & types)", "% cases (of agegr)")[k_var]) +
    scale_fill_manual(values = c("blue", "red", "lightblue", "indianred")) +
    labs(fill = "") +
    guides(fill = guide_legend(ncol = 2)) +
    theme_bw() +
    theme(
      legend.position = "top", strip.text.y = element_text(angle = 0),
      axis.text.x = element_text(angle = 0, size = 10)
    ) +
    standard_theme
  # save
  ggsave(paste0("output/ETS_plots/ETS_started_treat/bar_plot_", var_list[k_var], "_by_age_ethn.png"),
    width = 35, height = 22, units = "cm"
  )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ETS_time_since_entry.csv

ETS_time_since_entry <- read_csv("data/ETS files/ETS_time_since_entry.csv")
# age distrib
# hist(ETS_time_since_entry$age[ETS_time_since_entry$ethgrp %in% "White"])
age_gr_from15 <- c("[0-15)", paste0("[", seq(15, 65, 10), "-", seq(25, 75, 10), ")"), "75+")

ets_time_since_entry_aggr <- ETS_time_since_entry %>%
  rename(num_cases = n) %>%
  filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other", "missing", "Mixed_Other") & !is.na(age)) %>%
  mutate(age_grp10 = case_when(age < 15 ~ age_gr_from15[1], age >= 75 ~ tail(age_gr_from15, 1))) %>%
  rowwise() %>%
  mutate(
    age_grp10 = ifelse(is.na(age_grp10),
      age_gr_from15[2:(length(age_gr_from15) - 1)][floor((age - 5) / 10)], age_grp10
    ),
    age_grp10 = factor(age_grp10, levels = age_gr_from15),
    timesinceent_broad = factor(ifelse(timesinceent > 20, "20+",
      ifelse(timesinceent < 10,
        c("[0-3)", "[3-6)", "[6-10)")[max(ceiling(timesinceent / 3), 1)],
        "[10-20)"
      )
    ), levels = rev(c("[0-3)", "[3-6)", "[6-10)", "[10-20)", "20+")))
  )
n_timesince_brd <- length(unique(ets_time_since_entry_aggr$timesinceent_broad))

# plot by year of DIAGNOSIS (notification in ETS) on x axis
cols_t_since_entry <- c("purple1", "purple4", colorRampPalette(c("darkblue", "lightblue"))(n_timesince_brd - 2))
for (k_var in 1:2) {
  sel_var <- c("num_cases", "perc_cases_byentry")[k_var]

  ets_time_since_entry_aggr %>%
    mutate(ethgrp = gsub("_", "\n", ethgrp)) %>%
    group_by(year, ethgrp, age_grp10, timesinceent_broad) %>%
    summarise(num_cases = sum(num_cases)) %>%
    group_by(year, ethgrp, age_grp10) %>%
    mutate(perc_cases_byentry = num_cases / sum(num_cases)) %>%
    ggplot(aes(x = year, y = get(sel_var), fill = timesinceent_broad)) +
    facet_grid(ethgrp ~ age_grp10, scales = "free_y") +
    geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 1 / 8) +
    scale_fill_manual(values = cols_t_since_entry) +
    scale_x_continuous(breaks = 2006 + (0:3) * 4) +
    scale_y_continuous(expand = expansion(0.01, 0)) +
    xlab("year of diagnosis") +
    ylab(c("number of cases", "proportion of cases")[k_var]) +
    labs(fill = "years since entry") +
    theme_bw() +
    standard_theme +
    theme(
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 8, angle = 45), strip.text.y = element_text(angle = 0)
    )
  # save
  ggsave(paste0(
    "output/ETS_plots/ETS_time_since_entry/timesinceentr_agegroup_", c("num_", "prop_")[k_var],
    "_ethn_age.png"
  ), width = 35, height = 22, units = "cm")
}

# PLOT by year of ENTRY on x axis
k_var <- 1
sel_var <- c("num_cases", "perc_cases_byentry")[k_var]

ets_time_since_entry_aggr %>%
  filter(!is.na(timesinceent)) %>%
  ungroup() %>%
  mutate(
    ethgrp = gsub("_", "\n", ethgrp), year_arrival = year - timesinceent,
    year_arrival_grpd = ifelse(year_arrival < 2000, paste0(floor(year_arrival / 10) * 10, "s"),
      as.character(year_arrival)
    ),
    year_arrival_grpd = factor(year_arrival_grpd, levels = sort(unique(year_arrival_grpd)))
  ) %>%
  group_by(year_arrival_grpd, timesinceent_broad, ethgrp, age_grp10) %>%
  summarise(num_cases = sum(num_cases)) %>%
  group_by(year_arrival_grpd, ethgrp, age_grp10) %>%
  mutate(perc_cases_byentry = num_cases / sum(num_cases)) %>%
  ggplot(aes(x = year_arrival_grpd, y = get(sel_var), fill = timesinceent_broad)) +
  geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 1 / 8) +
  facet_grid(ethgrp ~ age_grp10, scales = "free") +
  scale_fill_manual(values = cols_t_since_entry) + # scale_x_continuous(expand=expansion(0.01,0)) +
  scale_x_discrete(breaks = show_every_nth(n = 2)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("year entry") +
  ylab(c("# cases", "proportion of cases")[k_var]) +
  labs(fill = "yrs to diagnosis") +
  theme_bw() +
  standard_theme +
  theme(
    axis.text.y = element_text(size = 9), legend.position = "top",
    axis.text.x = element_text(size = 8), strip.text.y = element_text(angle = 0)
  ) # ,angle=45
# SAVE
ggsave(paste0("output/ETS_plots/ETS_time_since_entry/year_arrival_", sel_var, "_ethn_age.png"),
  width = 35, height = 22, units = "cm"
)
# if (k_var==1) {p <- p + geom_area(aes(group=timesinceent_broad)) } else {
#   p <- p + geom_bar(stat="identity",position="stack",color="black",linewidth=1/8) }; p

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# DEMOGRAPHICS / MIGRATION DATA

# V1
# there was a first version of this dataset which is now in "data/demogr_migration_data/V1/"
# the plots in "output/demogr_migration_data_plots/V1/",
# and the data explained in the excel file in "data/demogr_migration_data/V1/IBM_Data_source_notes.xlsx"

data_col_dict <- read_csv("data/demogr_migration_data/reformat_txt_to_csv/data_col_dict.csv")
age_gr_lims <- c(0, 5, 15, 25, 40, 65, 101)
age_gr_lims_names <- paste0(
  "[", age_gr_lims[1:(length(age_gr_lims) - 1)], "-",
  age_gr_lims[2:length(age_gr_lims)], ")"
)

url_list <- paste0(
  "https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/",
  c(
    "starting_pop_2011_L_6c.txt",
    "births_2011-2060_L_6c.txt",
    "mort_2011-2060_L_6c_Ext.txt",
    "EmmSurvModelParams_3v6c_ForIBM.txt",
    "JointAgeSexDistr_3v6c_ForIBM.txt",
    "ImmediateSettlement_6c_forIBM.txt",
    "immigs_2011-2060_L_6c.txt",
    "EmmRates_2011-2060_L_6c.txt"
  )
)
#
# response <- GET(
# url="https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/EmmRates_2011-2060_L_6c.txt",
#                 add_headers(Authorization = paste("Bearer", my_PAT)))
# writeBin(content(response, "raw"), "datafile.txt")
# data <- read_tsv("datafile.txt", skip = 26)

# starting population from 2011 ONS census
# can download directly from the github repo using PAT + httr
# starting_pop_2011 <- read_tsv(file="../TB_init/TB-IBM-main/DataFiles/starting_pop_2011_L_6c.txt", skip=18)
# starting_pop_2011 <- starting_pop_2011[-nrow(starting_pop_2011),]
response <- GET(url = url_list[1], add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt")
data_row <- grep("Data:", all_lines)
starting_pop_2011_L_6c <- read_tsv("datafile.txt", skip = data_row)
file.remove("datafile.txt")

# V1: "data/demogr_migration_data/V1/reformat_txt_to_csv/starting_pop_2011.csv"
# eth_dict <- data_col_dict$num_value[data_col_dict$name %in% "ethnicity"]
# names(eth_dict) <- data_col_dict$meaning[data_col_dict$name %in% "ethnicity"]
# this works: cut(x=c(0:5,14,15), breaks = c(0,5,15),right=F)
starting_pop_2011_aggr <- starting_pop_2011 %>%
  mutate(age_grp = cut(Age, breaks = age_gr_lims, right = F)) %>%
  group_by(Ethnicity, Sex, ROB, age_grp) %>%
  summarise(value = sum(Value)) %>%
  mutate( # ethn=data_col_dict$meaning[data_col_dict$name %in% "ethnicity"][
    # data_col_dict$num_value[data_col_dict$name %in% "ethnicity"] %in% Ethnicity],
    Sex = data_col_dict$meaning[data_col_dict$name %in% "sex"][
      data_col_dict$num_value[data_col_dict$name %in% "sex"] %in% Sex
    ],
    ROB = data_col_dict$meaning[data_col_dict$name %in% "ROB"][
      data_col_dict$num_value[data_col_dict$name %in% "ROB"] %in% ROB
    ]
  ) %>%
  group_by(Ethnicity, Sex, ROB) %>%
  mutate(perc_pop = value / sum(value))

# plot
k_var <- 1
var_list <- c("value", "perc_pop")
sel_var <- var_list[k_var]
starting_pop_2011_aggr %>%
  filter(!Ethnicity %in% c("Black-Other", "Mixed-Other")) %>%
  group_by(age_grp, Ethnicity, ROB) %>%
  mutate(value = sum(value)) %>%
  group_by(Ethnicity, Sex, ROB) %>%
  mutate(perc_pop = value / sum(value)) %>%
  ggplot(aes(
    x = age_grp, y = get(sel_var) * ifelse(grepl("perc", sel_var), 100, 1 / 1e3),
    group = ROB, linetype = ROB
  )) + # color=Sex,
  facet_wrap(~Ethnicity, scales = "free_y") +
  geom_line() +
  geom_point() +
  labs(linetype = "born in") +
  scale_linetype_manual(values = c("dashed", "solid")) +
  xlab("") +
  ylab(ifelse(grepl("perc", sel_var), "% popul.", "thousand ppl")) +
  theme_bw() +
  standard_theme
## save
ggsave(paste0("output/demogr_migration_data_plots/age_distrib_ONS_2011_", sel_var, ".png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# births_2011-2060.txt
# ETHPOP data

# births_2011_2060 <- read_csv("data/demogr_migration_data/reformat_txt_to_csv/births_2011-2060.csv")
response <- GET(url = url_list[2], add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt")
data_row <- grep("Data:", all_lines)
births_2011_2060_L_6c <- read_tsv("datafile.txt", skip = data_row)
file.remove("datafile.txt")

# mutate(Sex=data_col_dict$meaning[data_col_dict$name %in% "Sex" &
#                                    data_col_dict$num_value==Sex]) %>%
births_2011_2060_L_6c %>%
  group_by(Year, Ethnicity) %>%
  summarise(value = sum(Value)) %>%
  group_by(Year) %>%
  mutate(perc_pop = value / sum(value))
# plot
k_var <- 1
var_list <- c("value", "perc_pop")
sel_var <- var_list[k_var]
births_2011_2060_L_6c %>%
  group_by(Year, Ethnicity) %>%
  summarise(value = sum(Value)) %>%
  group_by(Year) %>%
  mutate(perc_pop = value / sum(value)) %>%
  ggplot(aes(x = Year, y = get(sel_var) * ifelse(grepl("perc", sel_var), 100, 1 / 1e3), fill = Ethnicity)) +
  geom_bar(stat = "identity", color = "black", linewidth = 1 / 4) +
  scale_x_continuous(expand = expansion(0.01, 0)) +
  scale_y_continuous(expand = expansion(0.01, 0)) +
  xlab("") +
  ylab(ifelse(grepl("perc", sel_var), "% popul.", "thousand ppl")) +
  theme_bw() +
  standard_theme
## save
ggsave(paste0("output/demogr_migration_data_plots/births_2011_2060_", sel_var, ".png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality data

# mort_2011_2060 <- read_csv("data/demogr_migration_data/reformat_txt_to_csv/mort_2011-2060.csv")
response <- GET(url = url_list[3], add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt")
data_row <- grep("Data:", all_lines)
mort_2011_2060_L_6c_Ext <- read_tsv("datafile.txt", skip = data_row)
file.remove("datafile.txt")
# write_csv(mort_2011_2060_L_6c_Ext,
#   "data/demogr_migration_data/IBM/reformat_txt_to_csv/mort_2011_2060_L_6c_Ext.csv")

mort_2011_2060_aggr <- mort_2011_2060_L_6c_Ext %>%
  mutate(age_grp = cut(Age, breaks = age_gr_lims + c(rep(0, 6), 20), right = F)) %>%
  group_by(Year, Ethnicity, Sex, age_grp) %>%
  summarise(value = mean(Value)) %>%
  rowwise() %>%
  mutate(Sex = ifelse(Sex == 0,
    data_col_dict$meaning[data_col_dict$name %in% "sex"][
      data_col_dict$num_value[data_col_dict$name %in% "sex"] == 0
    ],
    data_col_dict$meaning[data_col_dict$name %in% "sex"][
      data_col_dict$num_value[data_col_dict$name %in% "sex"] == 1
    ]
  ))

# ethn=data_col_dict$meaning[data_col_dict$name %in% "ethnicity"][
# data_col_dict$num_value[data_col_dict$name %in% "ethnicity"] %in% Ethnicity],
# %>% group_by(Year,Ethnicity,Sex) %>% mutate(perc_pop=value/sum(value))

cols_age_grp <- c("black", "lightgrey", "darkgrey", "brown", "purple", "red")
# plot
k_var <- 1
var_list <- c("value", "perc_pop")
sel_var <- var_list[k_var]
mort_2011_2060_aggr %>% filter(!is.na(Ethnicity) & !Ethnicity %in% c("Black-Other", "Mixed-Other")) %>%
  # group_by(Year,age_grp,Ethnicity) %>% mutate(value=sum(value)) %>%
  # group_by(Ethnicity,Sex,ROB) %>% mutate(perc_pop=value/sum(value)) %>%
  ggplot(aes(x = Year, y = get(sel_var) * 1e3, color = age_grp, group = interaction(age_grp, Sex), linetype = Sex)) +
  facet_wrap(~Ethnicity) +
  geom_line() + # geom_point() + # ifelse(grepl("perc",sel_var),100,1/1e3)
  labs(linetype = "") + # scale_linetype_manual(values=c("dashed","solid")) +
  scale_color_manual(values = cols_age_grp) + # colorRampPalette(c("blue", "red"))(length(age_gr_lims)-1)
  xlab("") +
  ylab("deaths per 1000 popul") +
  scale_y_log10() +
  theme_bw() +
  standard_theme
## save
ggsave(paste0("output/demogr_migration_data_plots/mort_percapit_2011_2060", ".png"), # sel_var,
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# EmmSurvModelParams_3v6c_ForIBM.txt
# Re-emigration parameters by entry year, visa category and ethnicity.
# Generated by python script MY_analysis.py, section: Generate emigration survival parameter file.
# For immigration and emigration of non-UK-born populations for
# Indian, Chinese, Pakistani, Bangladeshi, Black-African ethnic groups

# LOAD DATA
response <- GET(url = url_list[4], add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt") # ; data_row <-
EmmSurvModelParams_3v6c_ForIBM <- read_tsv("datafile.txt", skip = grep("Data:", all_lines))
file.remove("datafile.txt")
EmmSurvModelParams_3v6c_ForIBM <- EmmSurvModelParams_3v6c_ForIBM[-nrow(EmmSurvModelParams_3v6c_ForIBM), ]
# survival_2011_2060 <- read_csv("data/demogr_migration_data/reformat_txt_to_csv/survival_2011-2060.csv")

# EXPLANATION
# see here:
# https://hub.ovh2.mybinder.org/user/jamestruscott-jupyterbinder-bee75in9/doc/tree/EmigrationModel/EmigFitting.ipynb
# These are not data but parameter value estimates
# the emigration numbers are calculated by the yrly change in valid visas
# fitted by a logistic survival curve
# sigma(t) = 0.5*(1 - tanh(k*(t-delta)/2))
# then cumulative 'survival' (still in country), S(t):
# S(t) = p + (1-p)*sigma(t)/sigma0
# meaning of ParamIndex:
# ParamIndex = {0,1,2,3} -> {p, k, δ, I0}

# what is in it? Summary of all columns
l_summ <- bind_rows(
  lapply(lapply(
    1:(ncol(EmmSurvModelParams_3v6c_ForIBM) - 1),
    function(x) data.frame(table(EmmSurvModelParams_3v6c_ForIBM[, x]))
  ), function(x) {
    data.frame(varname = colnames(x)[1], x %>% rename(categ = !!sym(colnames(x)[1])))
  })
)
# plot (varname, categ, Freq)
l_summ %>%
  ggplot() +
  facet_wrap(~varname, scales = "free") +
  geom_bar(aes(x = categ, y = Freq), stat = "identity") +
  theme_bw() +
  standard_theme

# aggregate
# survival_2011_2060_aggr <- EmmSurvModelParams_3v6c_ForIBM %>% # mutate(year=YOB+Age) %>%
#   # mutate(age_grp=cut(Age,breaks=age_gr_lims,right=F)) %>% filter(!is.na(age_grp)) %>%
#   group_by(year,Ethnicity,Sex,age_grp) %>% summarise(value=mean(Value)) %>%
#   mutate(ethn=data_col_dict$meaning[data_col_dict$name %in% "ethnicity"][
#               data_col_dict$num_value[data_col_dict$name %in% "ethnicity"] %in% Ethnicity],
#          Sex=data_col_dict$meaning[data_col_dict$name %in% "sex"][
#               data_col_dict$num_value[data_col_dict$name %in% "sex"] %in% Sex])

EmmSurvModelParams_3v6c_ForIBM %>% # ungroup() %>%
  mutate(Param = c("p", "k", "δ", "I0")[ParamIndex + 1]) %>%
  ggplot(aes(x = EntryYear, fill = Visa, y = Value)) +
  facet_grid(Param ~ Country, scales = "free_y") +
  geom_bar(stat = "identity", position = c("dodge", "stack")[1], color = "black", linewidth = 1 / 16) +
  geom_vline(xintercept = (2004:2019) + 1 / 2, linewidth = 1 / 6) +
  scale_x_continuous(expand = expansion(0.01, 0)) +
  ylab("emigration rate") +
  theme_bw() +
  standard_theme +
  theme(legend.position = "top")
## save
ggsave(paste0("output/demogr_migration_data_plots/EmmSurvModelParams_3v6c_ForIBM_barplot_dodge", ".png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Annual numbers of visas granted per year, per country of origin and visa type,
# with information about visa status at end of year
# migrant_journey_updatedSep21.csv

# this one not used by the IBM, so still pulling this from downloaded file shared by Laura

migrant_journey_updatedSep21 <- read_csv("data/demogr_migration_data/IBM/V1/migrant_journey_updatedSep21.csv")
unique(migrant_journey_updatedSep21$nationality)
# summary of all columns
l <- lapply(
  1:(ncol(migrant_journey_updatedSep21) - 1),
  function(x) data.frame(table(migrant_journey_updatedSep21[, x]))
)
bind_rows(lapply(l, function(x) 
  data.frame(varname = colnames(x)[1], x %>% rename(categ = !!sym(colnames(x)[1])))))

# plot color-coded by VISA TYPE
for (barplot in c(T, F)) {
  for (only_valid_visa in c(T, F)) {
    p <- migrant_journey_updatedSep21 %>%
      group_by(year, nationality, visa_cat_broad, status_year_end) %>%
      summarise(value = sum(value)) %>%
      mutate(value = ifelse(grepl("Expire", status_year_end), -1, 1) * value) %>%
      filter(value >= ifelse(only_valid_visa, 0, -Inf)) %>%
      ggplot(aes(x = year, y = value / 1e3, group = status_year_end)) +
      facet_wrap(~nationality, scales = "free_y") +
      xlab("year of status") +
      ylab("visas (1000s; -ve values=expired)") +
      labs(fill = "visa category") +
      theme_bw() +
      standard_theme +
      theme(legend.position = "top")
    if (barplot) {
      p <- p + geom_bar(aes(fill = visa_cat_broad),
        stat = "identity", position = "stack", color = "black", linewidth = 1 / 4
      )
    } else {
      p <- p + geom_line(aes(color = visa_cat_broad, group = interaction(visa_cat_broad, status_year_end)), linewidth = 1)
    }
    p
    ## save
    ggsave(
      paste0(
        "output/demogr_migration_data_plots/migrant_journey_updatedSep21/yr_status_visabroad_categ",
        ifelse(only_valid_visa, "", "_showexpired"), ifelse(barplot, "_barplot", "_lineplot"), ".png"
      ),
      width = 33, height = 22, units = "cm"
    )
  }
}

# year of issuance on x-axis, color-code by visa categ
for (barplot in c(T, F)) {
  for (only_valid_visa in c(T, F)) {
    p <- migrant_journey_updatedSep21 %>%
      filter(year_issued == year) %>%
      mutate(value = ifelse(grepl("Expire", status_year_end), -1, 1) * value) %>%
      filter(value >= ifelse(only_valid_visa, 0, -Inf)) %>%
      ggplot(aes(x = year_issued, y = value / 1e3, group = interaction(status_year_end, visa_cat_broad))) +
      facet_wrap(~nationality, scales = "free_y") +
      xlab("year issued") +
      ylab(paste0("new visas issued (1000s", ifelse(only_valid_visa, ")", "; -ve values=expired in same year)"))) +
      scale_x_continuous(breaks = seq(2004, 2020, 2)) +
      labs(fill = "visa category") +
      theme_bw() +
      standard_theme +
      theme(legend.position = "top")
    if (barplot) {
      p <- p + geom_bar(aes(fill = visa_cat_broad), stat = "identity", position = "stack", color = "black", linewidth = 1 / 4)
    } else {
      p <- p + geom_line(aes(color = visa_cat_broad), linewidth = 1)
    } # ,group=interaction(visa_cat_broad,status_year_end)
    p
    # save
    ggsave(
      paste0(
        "output/demogr_migration_data_plots/migrant_journey_updatedSep21/yr_issued_visabroad_categ",
        ifelse(only_valid_visa, "", "_showexpired"), ifelse(barplot, "_barplot", "_lineplot"), ".png"
      ),
      width = 33, height = 22, units = "cm"
    )
  }
}

### ### ### ### ### ### ### ### ### ###
# year of issue/expiry on the x-axis, all expiries in a given year summed
# y-axis: (new visas issued in a year vs expiries) OR net change in visas

for (k_var in 1:2) {
  for (barplot in c(T, F)) {
    # barplot=T; k_var=2
    sel_var <- c("value", "net_change")[k_var]
    p <- migrant_journey_updatedSep21 %>%
      group_by(nationality, year, visa_cat_broad, status_year_end) %>%
      summarise(value = unique(ifelse(grepl("Expire", status_year_end), sum(value), value[year == year_issued]))) %>%
      group_by(nationality, visa_cat_broad, status_year_end) %>% # we want new expiries, not cumulative number
      mutate(value = ifelse(grepl("Expire", status_year_end), value - lag(value, order_by = year), value)) %>%
      group_by(year, nationality, visa_cat_broad) %>%
      mutate(net_change = if (n() > 1) {
        diff(value)
      } else {
        NA
      }, net_change = ifelse(grepl("Expire", status_year_end), NA, net_change)) %>%
      group_by(nationality, visa_cat_broad, status_year_end) %>%
      mutate(value = ifelse(grepl("Expire", status_year_end), -1, 1) * value) %>%
      ungroup() %>%
      filter(year < ifelse(grepl("net", sel_var) & !barplot, 2020, 2022)) %>%
      ggplot(aes(x = year, y = get(sel_var) / 1e3, group = interaction(status_year_end, visa_cat_broad))) +
      facet_wrap(~nationality, scales = "free_y") +
      xlab("") +
      ylab(c("new vs expired visas (1000s;-ve values=expired)", "net change in visas")[k_var]) +
      scale_x_continuous(breaks = seq(2004, 2020, 2) + 1) +
      geom_hline(yintercept = 0, linewidth = 1 / 2) +
      labs(fill = "visa category", colour = "visa category") +
      theme_bw() +
      standard_theme +
      theme(legend.position = "top")
    if (barplot) {
      p <- p + geom_bar(aes(fill = visa_cat_broad),
        stat = "identity", position = "stack", color = "black", linewidth = 1 / 4
      )
    } else {
      p <- p + geom_line(aes(color = visa_cat_broad), linewidth = 1)
    }
    p
    # save
    ggsave(
      paste0(
        "output/demogr_migration_data_plots/migrant_journey_updatedSep21/yr_issued_expired_visabroad_categ_",
        ifelse(grepl("net", sel_var), "net_change_", ""), ifelse(barplot, "barplot", "lineplot"), ".png"
      ),
      width = 33, height = 22, units = "cm"
    )
  }
}

### ### ### ### ### ###
# plot color-coded by VISA TYPE
barplot <- F
only_valid_visa <- T
p <- migrant_journey_updatedSep21 %>%
  mutate(yrs_ago_issued = cut(year - year_issued, breaks = c(0, 1, 2, 5, 10, 15, 20), right = F)) %>%
  group_by(year, nationality, yrs_ago_issued, status_year_end) %>%
  summarise(value = sum(value)) %>%
  mutate(value = ifelse(grepl("Expire", status_year_end), -1, 1) * value) %>%
  filter(value >= ifelse(only_valid_visa, 0, -Inf)) %>%
  ggplot(aes(x = year, y = value / 1e3, group = status_year_end)) +
  facet_wrap(~nationality, scales = "free_y") +
  xlab("year of status") +
  ylab("visas (1000s)") +
  labs(fill = "yrs ago issued") +
  scale_x_continuous(breaks = seq.default(from = 2e3, to = 2021, by = 2)) +
  theme_bw() +
  standard_theme +
  theme(legend.position = "top")
if (barplot) {
  p <- p + geom_bar(aes(fill = yrs_ago_issued), stat = "identity", position = "stack", color = "black", linewidth = 1 / 4)
} else {
  p <- p + geom_line(aes(color = yrs_ago_issued, group = interaction(yrs_ago_issued, status_year_end)), linewidth = 1)
}
p
## save
ggsave(
  paste0(
    "output/demogr_migration_data_plots/migrant_journey_updatedSep21/yr_status_issued_n_yrs_ago",
    ifelse(only_valid_visa, "", "_showexpired"), ifelse(barplot, "_barplot", "_lineplot"), ".png"
  ),
  width = 33, height = 22, units = "cm"
)

### ###
# x-axis: years since issuance, colour-coding: year issued
var_list <- c("value", "value_perc_init")
df_visa_valid <- migrant_journey_updatedSep21 %>%
  group_by(year, nationality, year_issued, status_year_end) %>%
  summarise(value = sum(value)) %>%
  mutate(
    value = ifelse(grepl("Expire", status_year_end), -1, 1) * value,
    yr_from_issuance = year - year_issued
  ) %>%
  filter(value >= ifelse(only_valid_visa, 0, -Inf)) %>%
  group_by(year_issued, nationality) %>%
  mutate(value_perc_init = value / value[yr_from_issuance == 0])
yr_colors <- colorRampPalette(c("blue", "red"))(length(2004:2020))
# plot
k_var <- 1
# for (k_var in 1:2) {

library(ggrepel)

sel_var <- var_list[k_var]
only_valid_visa <- T
df_visa_valid %>%
  ggplot(aes(
    x = yr_from_issuance, y = get(sel_var) * ifelse(sel_var %in% "value", 1 / 1e3, 1e2),
    color = factor(year_issued), group = interaction(year_issued, status_year_end)
  )) +
  facet_wrap(~nationality, scales = "free_y") +
  geom_line() +
  geom_point(data = data.frame(
    yr_from_issuance = 2, status_year_end = "Expired",
    year_issued = 2010, value = 0, value_perc_init = 0
  ), color = NA) +
  geom_point(data = df_visa_valid %>% group_by(year_issued, nationality) %>%
    filter(year == min(year)), show.legend = F) +
  # geom_text_repel(data=df_visa_valid %>% group_by(year_issued,nationality) %>%
  #                   filter(year==min(year) & year %% 2==0),aes(label=year_issued),show.legend=F) +
  xlab("years since issuance") +
  ylab(paste0(
    ifelse(only_valid_visa, "valid ", ""), "visas",
    ifelse(sel_var %in% "value", " (1000s)", " (% initial)")
  )) +
  labs(color = "issued in") +
  scale_color_manual(values = yr_colors, breaks = show_every_nth(n = 3)) +
  theme_bw() +
  standard_theme +
  theme(legend.position = "top") +
  guides(color = guide_legend(ncol = 4))
# scale_color_gradient(low = "blue",high = "red") + # scale_x_continuous(breaks=seq.default(from=2e3,to=2021,by=2)) +
# SAVE
ggsave(paste0(
  "output/demogr_migration_data_plots/migrant_journey_updatedSep21/yr_from_issuance_valid_",
  ifelse(only_valid_visa, "", "_showexpired"), "_", sel_var, ".png"
), width = 33, height = 22, units = "cm")

### ### ### ### ### ### ### ###
# same plot but show expired
# k_var <- 2;
sel_var <- var_list[k_var]
df_visa_exp <- migrant_journey_updatedSep21 %>%
  group_by(year, nationality, year_issued, status_year_end) %>%
  summarise(value = sum(value), yr_from_issuance = unique(year - year_issued)) %>%
  group_by(year_issued, nationality) %>%
  mutate(value_perc_init = ifelse(year == year_issued & grepl("Valid", status_year_end),
    1, value / value[year == year_issued & grepl("Valid", status_year_end)]
  )) %>%
  filter(status_year_end %in% "Expired")
df_visa_exp_lastyear <- df_visa_exp %>%
  group_by(year_issued, nationality) %>%
  filter(year == max(year))
# plot
df_visa_exp %>%
  ggplot(aes(x = yr_from_issuance, y = get(sel_var) * ifelse(sel_var %in% "value", 1 / 1e3, 1e2), color = factor(year_issued), group = year_issued)) +
  facet_wrap(~nationality) + # ,scales="free_y"
  geom_line() +
  geom_point(data = df_visa_exp_lastyear, show.legend = F, size = 1 / 2) +
  geom_text_repel(data = df_visa_exp_lastyear, aes(label = year_issued), show.legend = F) +
  xlab("years since issuance") +
  ylab(paste0("expired visas", ifelse(sel_var %in% "value", " (1000s)", " (% initial)"))) +
  labs(color = "issued in") +
  scale_color_manual(values = yr_colors, breaks = show_every_nth(n = 3)) +
  theme_bw() +
  standard_theme +
  theme(legend.position = "top") +
  guides(color = guide_legend(ncol = 4))
# SAVE
ggsave(paste0(
  "output/demogr_migration_data_plots/migrant_journey_updatedSep21/yr_from_issuance_expired_",
  sel_var, ".png"
), width = 33, height = 22, units = "cm")


### ### ### ### ### ###
# x-axis: year OF issuance, colour-coding: year issued
k_var <- 1
sel_var <- var_list[k_var]
only_valid_visa <- T
df_visa_valid %>%
  ggplot(aes(
    x = year, y = get(sel_var) * ifelse(sel_var %in% "value", 1 / 1e3, 1e2),
    color = factor(year_issued), group = interaction(year_issued, status_year_end)
  )) +
  facet_wrap(~nationality, scales = "free_y") +
  geom_line() +
  geom_point(data = data.frame(year = 2010, status_year_end = "Expired", year_issued = 2010, value = 0, value_perc_init = 0), color = NA) +
  geom_point(data = df_visa_valid %>% group_by(year_issued, nationality) %>% filter(year == min(year)), show.legend = F) +
  xlab("") +
  ylab(paste0(ifelse(only_valid_visa, "valid ", ""), "visas", ifelse(sel_var %in% "value", " (1000s)", " (% initial)"))) +
  scale_x_continuous(breaks = seq(2004, 2020, 2)) +
  labs(color = "issued in") +
  scale_color_manual(values = yr_colors, breaks = show_every_nth(n = 3)) +
  theme_bw() +
  standard_theme +
  theme(legend.position = "top") +
  guides(color = guide_legend(ncol = 4))
# SAVE
ggsave(paste0(
  "output/demogr_migration_data_plots/migrant_journey_updatedSep21/yr_of_issue_valid",
  ifelse(only_valid_visa, "", "_showexpired"), "_", sel_var, ".png"
), width = 33, height = 22, units = "cm")


# plot other way around: year ISSUED on X-axis, color code showing how many years from now still valid/expired
# total number of visas issued by year
# p <- migrant_journey_updatedSep21 %>% group_by(nationality,year_issued,visa_cat_broad,status_year_end) %>%
#   summarise(value=sum(value)) %>% mutate(value=ifelse(status_year_end %in% "Expired",-value,value)) %>%
# ggplot(aes(x=year_issued,y=value/1e3,group=visa_cat_broad)) +
#   facet_wrap(~nationality,scales="free_y") +
#   xlab("year issued") + ylab("visas (1000s)") + labs(fill="yrs ago issued") +
#   scale_x_continuous(breaks=seq.default(from=2e3,to=2021,by=2)) +
#   theme_bw() + standard_theme + theme(legend.position="top")
# if (barplot) {
#   p <- p + geom_bar(aes(fill=visa_cat_broad), stat="identity",position="stack",color="black",linewidth=1/4)} else {
#     p <- p + geom_line(aes(color=visa_cat_broad,group=interaction(visa_cat_broad,status_year_end)),linewidth=1) }
# p

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# JointAgeSexDistr_3v6c_ForIBM.txt
#
# The joint age sex distribution for short-term immigrants
# Number of age groups should match the macro IMM_DISTR_N_GROUPS in the IBM.
# Generated by MJ_analysis.py; Cell: 'Age/sex distribution for short-term immigrants'.
# Data sourced from the file: clean_edetecttb_JET.csv
# This version is for the 3v6c encoding.
#
# As Migrant Journey data does not have age/sex information,
# James has used E-Detect-TB to calculate an age/sex distribution per Country of origin and visa category,
# which can then be applied to the Migrant Journey data
# Normalised over the four years of available data from E-Detect-TB

# LOAD DATA
response <- GET(url = url_list[5], add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt") # ; data_row <-
JointAgeSexDistr_3v6c_ForIBM <- read_tsv("datafile.txt", skip = grep("Data:", all_lines))
file.remove("datafile.txt")
JointAgeSexDistr_3v6c_ForIBM <- JointAgeSexDistr_3v6c_ForIBM[-nrow(JointAgeSexDistr_3v6c_ForIBM), ]

# summary of all columns
l_summ_edetecttb <- bind_rows(
  lapply(lapply(
    1:(ncol(JointAgeSexDistr_3v6c_ForIBM) - 1),
    function(x) data.frame(table(JointAgeSexDistr_3v6c_ForIBM[, x]))
  ), function(x) {
    data.frame(varname = colnames(x)[1], x %>% rename(categ = !!sym(colnames(x)[1])))
  })
) %>%
  rename(n = Freq) # %>% group_by(varname) %>% mutate(perc=n/sum(n))
# plot
l_summ_edetecttb %>% # filter(perc>0.015) %>%
  ggplot() +
  facet_wrap(~varname, scales = "free") +
  geom_bar(aes(x = categ, y = n), stat = "identity") +
  xlab("") +
  ylab("") +
  ggtitle("<1.5% entries removed") +
  theme() +
  theme_bw() +
  standard_theme
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/JointAgeSexDistr_3v6c_ForIBM_SUMMARY.png"),
  width = 33, height = 22, units = "cm"
)

# VALUES are percentages, summing to 100% by Country+Visa
JointAgeSexDistr_3v6c_ForIBM %>%
  mutate(age_gr_model = cut(seq(0, 100, 5)[AgeGroupIndex + 1], breaks = age_gr_lims, right = F)) %>%
  group_by(Country, Visa, Sex, age_gr_model) %>%
  summarise(value = sum(Values)) %>%
  ggplot() +
  facet_grid(Visa ~ Country, scales = "free_y") +
  geom_bar(stat = "identity", aes(x = Sex, y = value * 100, fill = age_gr_model), colour = "black", linewidth = 1 / 5) +
  ylab("% of ppl screened") +
  theme_bw() +
  standard_theme
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/JointAgeSexDistr_3v6c_ForIBM_facetby_Cntr_Visa_fillby_age.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# clean_edetecttb_11oct_withregion.csv
# this is count date from the EDETECT-TB: number of tests for given age/sex
# this is not used in this format by the IBM, so the outputs are in the folder
# "output/demogr_migration_data_plots/V1"

clean_edetecttb_11oct_withregion <- read_csv("data/demogr_migration_data/V1/clean_edetecttb_11oct_withregion.csv")

# summary of all columns
l_summ_edetecttb <- bind_rows(
  lapply(lapply(
    setdiff(1:ncol(clean_edetecttb_11oct_withregion), 4),
    function(x) data.frame(table(clean_edetecttb_11oct_withregion[, x]))
  ), function(x) {
    data.frame(varname = colnames(x)[1], x %>% rename(categ = !!sym(colnames(x)[1])))
  })
) %>%
  rename(n = Freq) %>%
  group_by(varname) %>%
  mutate(perc = n / sum(n))
# plot
l_summ_edetecttb %>%
  filter(perc > 0.015) %>%
  ggplot() +
  facet_wrap(~varname, scales = "free") +
  geom_bar(aes(x = categ, y = n), stat = "identity") +
  xlab("") +
  ylab("") +
  ggtitle("<1.5% entries removed") +
  theme() +
  theme_bw() +
  standard_theme
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/V1/edetectTB/summary_table_allvars.png"),
  width = 33, height = 22, units = "cm"
)

# faceted by region, color (fill) coded by age
sel_var <- c("n_screened", "perc_value")[1]
# cols_age_grp <- c("black","lightgrey","darkgrey","brown","purple","red")
clean_edetecttb_11oct_withregion %>%
  mutate(age_grps_model = cut(as.numeric(gsub("\\-.*|\\+", "", age_grps)), breaks = age_gr_lims, right = F)) %>%
  group_by(year, age_grps_model, region) %>%
  summarise(n_screened = sum(n_screened)) %>%
  group_by(year, region) %>%
  mutate(perc_value = n_screened / sum(n_screened)) %>%
  group_by(region) %>%
  mutate(max_val = max(n_screened)) %>%
  filter((!year %in% "Missing") & max_val > ifelse(grepl("perc", sel_var), 0, 2e3)) %>% # & !is.na(age_grps_model)
  ggplot() +
  facet_wrap(~region, scales = "free_y") +
  geom_bar(aes(x = year, y = get(sel_var) * ifelse(grepl("perc", sel_var), 100, 1 / 1e3), fill = fct_rev(age_grps_model)),
    position = "stack", stat = "identity", color = "black", linewidth = 1 / 3
  ) +
  xlab("") +
  ylab(ifelse(grepl("perc", sel_var), "% of tests", "n tests (1000s)")) +
  theme_bw() +
  standard_theme
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/edetectTB/V1/age_distrib_", sel_var, ".png"),
  width = 33, height = 22, units = "cm"
)

# faceted by region, color (fill) coded by visa type
sel_var <- c("n_screened", "perc_value")[2]
clean_edetecttb_11oct_withregion %>%
  mutate(
    age_grps_model = cut(as.numeric(gsub("\\-.*|\\+", "", age_grps)), breaks = age_gr_lims, right = F),
    visa_type = ifelse(visa_type %in% "Missing", NA, visa_type)
  ) %>%
  group_by(year, visa_type, region) %>%
  summarise(n_screened = sum(n_screened)) %>%
  group_by(year, region) %>%
  mutate(perc_value = n_screened / sum(n_screened)) %>%
  group_by(region) %>%
  mutate(max_val = max(n_screened)) %>%
  filter((!year %in% "Missing") & max_val > ifelse(grepl("perc", sel_var), 0, 2e3)) %>%
  ggplot() +
  facet_wrap(~region, scales = "free_y") +
  geom_bar(aes(x = year, y = get(sel_var) * ifelse(grepl("perc", sel_var), 100, 1 / 1e3), fill = fct_rev(visa_type)),
    position = "stack", stat = "identity", color = "black", linewidth = 1 / 3
  ) +
  xlab("") +
  ylab(ifelse(grepl("perc", sel_var), "% of tests", "n tests (1000s)")) +
  labs(fill = "visa type") +
  theme_bw() +
  standard_theme
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/edetectTB/V1/visa_type_", sel_var, ".png"),
  width = 33, height = 22, units = "cm"
)

# faceted by region, color (fill) coded by visa type
sel_var <- c("n_screened", "perc_value")[1]
clean_edetecttb_11oct_withregion %>%
  mutate(
    age_grps_model = cut(as.numeric(gsub("\\-.*|\\+", "", age_grps)), breaks = age_gr_lims, right = F),
    sex = ifelse(sex %in% "Missing", NA, sex)
  ) %>%
  group_by(year, sex, region) %>%
  summarise(n_screened = sum(n_screened)) %>%
  group_by(year, region) %>%
  mutate(perc_value = n_screened / sum(n_screened)) %>%
  group_by(region) %>%
  mutate(max_val = max(n_screened)) %>%
  filter((!year %in% "Missing") & max_val > ifelse(grepl("perc", sel_var), 0, 2e3)) %>%
  ggplot() +
  facet_wrap(~region, scales = "free_y") +
  geom_bar(aes(x = year, y = get(sel_var) * ifelse(grepl("perc", sel_var), 100, 1 / 1e3), fill = sex), # fct_rev(visa_type)
    position = "stack", stat = "identity", color = "black", linewidth = 1 / 3
  ) +
  geom_hline(yintercept = ifelse(grepl("perc", sel_var), 50, Inf), linewidth = 1 / 2, linetype = "dashed") +
  xlab("") +
  ylab(ifelse(grepl("perc", sel_var), "% of tests", "n tests (1000s)")) +
  labs(fill = "visa type") +
  theme_bw() +
  standard_theme
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/V1/edetectTB/sex_distrib_", sel_var, ".png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# immediate_settlement_visas.csv
# Immediate Settlement (source: Migrant Journey, Home Office)
# Total number of immigrants to the UK per country of origin and year who are granted settlement visas

# LOAD DATA
response <- GET(url = url_list[6], add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt") # ; data_row <-
ImmediateSettlement_6c_forIBM <- read_tsv("datafile.txt", skip = grep("Data:", all_lines))
file.remove("datafile.txt")
ImmediateSettlement_6c_forIBM <- ImmediateSettlement_6c_forIBM[-nrow(ImmediateSettlement_6c_forIBM), ]

# immediate_settlement_visas <- read_csv("data/demogr_migration_data/immediate_settlement_visas.csv")

ImmediateSettlement_6c_forIBM %>%
  ggplot() +
  facet_wrap(~Ethnicity, scales = "free_y") +
  geom_bar(aes(x = Year, y = Value), # fct_rev(visa_type)
    stat = "identity", color = "black", linewidth = 1 / 3
  ) + # position="stack",
  # geom_hline(yintercept=ifelse(grepl("perc",sel_var),50,Inf),linewidth=1/2,linetype="dashed") +
  xlab("") +
  ylab("# settlement visas") +
  scale_x_continuous(breaks = unique(ImmediateSettlement_6c_forIBM$Year)) +
  theme_bw() +
  standard_theme
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/V1/ImmediateSettlement_6c_forIBM.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# proportion_UKimmig_toEngland.csv
# The proportion of all UK immigrants that immigrate to England
# Table with 5 rows, columns: ETH.group, mean
#
# this is also in the V1 folder "output/demogr_migration_data_plots/V1/"

proportion_UKimmig_toEngland <- read_csv("data/demogr_migration_data/proportion_UKimmig_toEngland.csv")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# inflow_2011-2060
# These are the total numbers of immigrants per year for England, split by ethnic group, sex, region of birth and age.
# Original data did not split ethnic groups into UK-born/non-UK-born so this was calculated by Laura

# immigs_2011-2060_L_6c.txt
# These are the total numbers of immigrants per year for England, 
# split by ethnic group, sex, region of birth and age.
# Original data did not split ethnic groups into UK-born/non-UK-born so this was calculated by Laura
# LOAD DATA
response <- GET(url = url_list[7], 
                add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt") # ; data_row <-
immigs_2011_2060_L_6c <- read_tsv("datafile.txt", skip = grep("Data:", all_lines))
file.remove("datafile.txt")
immigs_2011_2060_L_6c <- immigs_2011_2060_L_6c[-nrow(immigs_2011_2060_L_6c), ]

# V1:
# inflow_2011_2060 <- read_csv("data/demogr_migration_data/reformat_txt_to_csv/inflow_2011-2060.csv")

inflow_2011_2060_aggr <- immigs_2011_2060_L_6c %>%
  mutate(age_grp = cut(Age, breaks = age_gr_lims, right = F)) %>%
  group_by(Year, Ethnicity, Sex, ROB, age_grp) %>%
  summarise(value = sum(Value)) %>%
  mutate( # ethn=data_col_dict$meaning[data_col_dict$name %in% "ethnicity"][
    # data_col_dict$num_value[data_col_dict$name %in% "ethnicity"] %in% Ethnicity],
    Sex = data_col_dict$meaning[data_col_dict$name %in% "sex"][
      data_col_dict$num_value[data_col_dict$name %in% "sex"] %in% Sex
    ],
    ROB = data_col_dict$meaning[data_col_dict$name %in% "ROB"][
      data_col_dict$num_value[data_col_dict$name %in% "ROB"] %in% ROB
    ]
  ) %>%
  group_by(Year, Ethnicity, Sex, ROB) %>%
  mutate(perc_pop = value / sum(value))

# we are only using this for 1) UK-born groups 2) non-UK-born Whites # ethn
inflow_2011_2060_aggr %>%
  filter(ROB %in% "UK" | (ROB %in% "Non-UK" & Ethnicity %in% "White")) %>%
  group_by(Year, Ethnicity, ROB, age_grp) %>%
  summarise(value = sum(value)) %>%
  ggplot(aes(x = Year, y = value / 1e3)) +
  facet_wrap(fct_rev(ROB) ~ Ethnicity, scales = "free_y") +
  geom_bar(aes(fill = fct_rev(age_grp)), stat = "identity", color = "black", linewidth = 1 / 10) +
  geom_point(data = data.frame(Year = 2011, ROB = "UK", value = 7e3, age_grp = "[0-5)"), color = NA) +
  xlab("") +
  ylab("thousand (re)immigrants") +
  labs(fill = "age group") +
  standard_theme +
  theme_bw()
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/inflow_2011_2060_facet_by_ROB_ethn_fill_by_age.png"),
  width = 33, height = 22, units = "cm"
)

# men women separately
inflow_2011_2060_aggr %>%
  filter(ROB %in% "UK" | (ROB %in% "Non-UK" & Ethnicity %in% "White")) %>%
  mutate(value = ifelse(Sex %in% "male", -value, value)) %>%
  ggplot(aes(x = Year, y = value / 1e3)) +
  facet_wrap(fct_rev(ROB) ~ Ethnicity, scales = "free_y") +
  geom_bar(aes(fill = fct_rev(age_grp)), stat = "identity", color = "black", linewidth = 1 / 10) +
  # geom_point(data=data.frame(Year=2011,ROB="UK",value=15e3,age_grp="[0-5)"),color=NA) +
  xlab("") +
  ylab("# incoming ppl (thousands; <0 values: males)") +
  labs(fill = "age group") +
  standard_theme +
  theme_bw()
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/inflow_2011_2060_facet_by_ROB_ethn_fill_by_age_sex.png"),
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# EmmRates_2011-2060.txt
# Per capita emigration rates per year, stratified by sex, ethnic group, region of birth (uk-born or non-uk-born),
# for those living in England.
# The data comes from outflow rates calculated using outflow counts from ETHPOP, which have been split
# into UK-born and non UK-born using Long-term International Migration data published by ONS.
# The data spans 2011-2060.

# LOAD DATA
response <- GET(url = url_list[8], add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
# Read the entire TSV file as lines + Find the row number containing "Data:"
all_lines <- read_lines("datafile.txt") # ; data_row <-
EmmRates_2011_2060_L_6c <- read_tsv("datafile.txt", skip = grep("Data:", all_lines))
file.remove("datafile.txt")
EmmRates_2011_2060_L_6c <- EmmRates_2011_2060_L_6c[-nrow(EmmRates_2011_2060_L_6c), ]

# emRates_2011_2060 <- read_csv("data/demogr_migration_data/reformat_txt_to_csv/EmmRates_2011-2060.csv")

emigr_2011_2060_aggr <- EmmRates_2011_2060_L_6c %>%
  mutate(age_grp = cut(Age, breaks = age_gr_lims, right = F)) %>%
  group_by(Year, Ethnicity, Sex, ROB, age_grp) %>%
  summarise(value = mean(Value)) %>%
  mutate( # ethn=data_col_dict$meaning[data_col_dict$name %in% "ethnicity"][
    # data_col_dict$num_value[data_col_dict$name %in% "ethnicity"] %in% Ethnicity],
    Sex = data_col_dict$meaning[data_col_dict$name %in% "sex"][
      data_col_dict$num_value[data_col_dict$name %in% "sex"] %in% Sex
    ],
    ROB = data_col_dict$meaning[data_col_dict$name %in% "ROB"][
      data_col_dict$num_value[data_col_dict$name %in% "ROB"] %in% ROB
    ]
  ) %>%
  group_by(Year, Ethnicity, Sex, ROB) %>%
  mutate(perc_pop = value / sum(value))

# we are only using this for 1) UK-born groups 2) non-UK-born Whites
emigr_2011_2060_aggr %>%
  filter(ROB %in% "UK" | (ROB %in% "Non-UK" & Ethnicity %in% "White")) %>%
  group_by(Year, Ethnicity, ROB, age_grp) %>%
  summarise(value = sum(value)) %>%
  ggplot(aes(x = Year, y = value * 1e3)) +
  facet_wrap(fct_rev(ROB) ~ Ethnicity, scales = "free_y") +
  geom_bar(aes(fill = fct_rev(age_grp)), stat = "identity", color = "black", linewidth = 1 / 10) +
  geom_point(data = data.frame(Year = 2011, ROB = "UK", value = 150 / 1e3, age_grp = "[0-5)"), color = NA) +
  xlab("") +
  ylab("emigrations per thousand popul") +
  standard_theme +
  theme_bw()
# SAVE
ggsave(paste0("output/demogr_migration_data_plots/emigr_2011_2060_facet_by_ROB_ethn_fill_by_age.png"),
  width = 33, height = 22, units = "cm"
)

# men women separately
emigr_2011_2060_aggr %>%
  filter(ROB %in% "UK" | (ROB %in% "Non-UK" & Ethnicity %in% "White")) %>%
  mutate(value = ifelse(Sex %in% "male", -value, value)) %>%
  ggplot(aes(x = Year, y = value * 1e3)) +
  facet_wrap(fct_rev(ROB) ~ Ethnicity, scales = "free_y") +
  geom_bar(aes(fill = fct_rev(age_grp)), stat = "identity", color = "black", linewidth = 1 / 10) +
  geom_point(data = data.frame(Year = 2011, ROB = "UK", value = c(50 / 1e3, -50 / 1e3), 
                               age_grp = "[0-5)"), color = NA) +
  geom_hline(yintercept = 0, linewidth = 1 / 2) +
  xlab("") +
  ylab("emigration per 1000 popul (<0=men, >0 women)") +
  labs(fill = "age group") +
  scale_x_continuous(expand = expansion(0.03, 0)) +
  standard_theme +
  theme_bw()
# SAVE
ggsave("output/demogr_migration_data_plots/emigr_2011_2060_facet_by_ROB_ethn_fill_by_age_menwomensepar.png",
  width = 33, height = 22, units = "cm"
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# from here it is initial exploration of data/models/formalisms I did in June/2023
# [CLARK 2023] model
# "background/lshtm-tbmg-tbvax-pub-c021804/"
IND_path <- "other_models/lshtm-tbmg-tbvax-pub-c021804/single-country-IND/"
IND_post_params <- read_csv(paste0(IND_path, "processing_files/param_sets/IND_params.csv"))

# get median/mean/CI95
IND_post_params_summ_stat <- IND_post_params %>%
  select(!nhits) %>%
  pivot_longer(!c(uid)) %>%
  group_by(name) %>%
  summarise(
    mean = mean(value), median = median(value),
    ci95_l = quantile(value, probs = 2.5 / 100), ci95_u = quantile(value, probs = 97.5 / 100)
  ) %>%
  mutate_if(is.numeric, ~ signif(., 3))

# join with priors
india_progr_rate_priors <- read_csv("background/india_progr_rate_priors.csv")
# all priors:
india_all_priors <- read_csv(paste0(IND_path, "countries/IND/parameters/input.csv"))

india_prior_post_estims <- left_join(
  india_progr_rate_priors,
  IND_post_params_summ_stat %>%
    rename_with(~ paste0(., "_poster"), contains(c("mean", "median", "ci95_l", "ci95_u")))
)
# write
write_csv(india_prior_post_estims, "output/india_prior_post_estims.csv")

###
# PHE excel sheets
# sheet_names <- excel_sheets("data/National_TB_surveillance_data_tables_v0.2.xlsx")
path_PHE <- "data/National_TB_surveillance_data_tables_v0.2.xlsx"

National_TB_surveillance <- path_PHE %>%
  excel_sheets() %>%
  set_names() %>%
  map(read_excel, path = path_PHE)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# force of infection calculations from https://doi.org/10.1371/journal.pmed.1002152

# binomial llh with N=popul, k=infections, lambda (x) = force of inf
# calc LLH by hand
plot(
  x = 10^(((-30):(-10)) / 10),
  y = log(sapply(
    10^(((-30):(-10)) / 10),
    function(x) (prod((991:1e3)) / factorial(10)) * ((1 - exp(-x))^10) * (exp(-x)^990)
  )),
  xlab = "FoI", ylab = "LLH"
)
# by R fcn
plot(
  x = 10^(((-30):(-10)) / 10),
  y = sapply(10^(((-30):(-10)) / 10), function(x) dbinom(x = 10, size = 1e3, prob = 1 - exp(-x), log = T)),
  xlab = "FoI", ylab = "LLH"
)


### ### ###
# gaussian process examples
library(MASS)

n_dim <- 3e2
mu <- rep(0, n_dim) # Mean vector of length 10, all elements are 0
covar_matr <- diag(n_dim) # Covariance matrix of dimension 10x10, initialized as identity matrix

# Modify the covariance matrix to create desired covariance pattern
length_scale <- 1e3 / 2 # Controls the decay of covariance with distance
for (i in 1:n_dim) {
  for (j in 1:n_dim) {
    covar_matr[i, j] <- exp(-(abs(i - j)^2) / length_scale)
  }
}

# Generate a vector of 10 points from the multivariate normal distribution
df <- data.frame(mvrnorm(n = 20, mu = mu, Sigma = covar_matr)) %>%
  mutate(sample = row_number()) %>%
  pivot_longer(cols = !sample) %>%
  mutate(dim = as.numeric(gsub("X", "", name)))

# Generate a scatter plot of the samples
ggplot(df, aes(x = dim, y = value, group = sample, color = sample)) +
  geom_line(alpha = 1 / 2) + # geom_point() +
  labs(x = "time (dimensions of MV Gaussian)", y = "samples") +
  scale_x_continuous(expand = expansion(0.01, 0.01)) +
  theme_bw() +
  standard_theme

### ###
# example from https://katbailey.github.io/post/gaussian-processes-for-dummies/
# library(matrixStats)

# Test data
n <- 50
Xtest <- seq(-5, 5, length.out = n)

# Define the kernel function
kernel <- function(a, b, param) {
  sqdist <- matrix(a^2, nrow = n, ncol = n) + matrix(b^2, nrow = n, ncol = n, byrow = T) - 2 * a %*% t(b)
  return(exp(-0.5 * (1 / param) * sqdist))
}

param <- 0.1
K_ss <- kernel(Xtest, Xtest, param)

# Get cholesky decomposition (square root) of the covariance matrix
L <- t(chol(K_ss + 1e-15 * diag(n)))
# Sample 3 sets of standard normals for our test points,
# multiply them by the square root of the covariance matrix
f_prior <- t(L %*% matrix(rnorm(n * 3), ncol = 3))

# Now let's plot the 3 sampled functions.
df <- data.frame(Xtest = Xtest, t(f_prior)) %>% pivot_longer(!Xtest)
ggplot(df) +
  geom_line(aes(x = Xtest, y = value, color = name)) +
  theme_bw()

###
# add observations from a sine wave
# Noiseless training data
Xtrain <- c(-4, -3, -2, -1, 1)
ytrain <- sin(Xtrain)

# Apply the kernel function to our training points
K <- kernel(Xtrain, Xtrain, param)
L <- chol(diag(x = as.numeric(K), length(Xtrain)) + 0.00005 * diag(length(Xtrain)))

# Compute the mean at our test points.
K_s <- kernel(Xtrain, Xtest, param)
Lk <- solve(L, K_s)
mu <- t(Lk) %*% solve(L, ytrain)

# Compute the standard deviation so we can plot it
s2 <- diag(K_ss) - colSums(Lk^2)
stdv <- sqrt(s2)

# Draw samples from the posterior at our test points.
L <- chol(K_ss + 1e-6 * diag(n) - t(Lk) %*% Lk)
f_post <- matrix(mu, ncol = 1) + L %*% matrix(rnorm(n * 3), ncol = 3)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# API for https://github.com/ropensci/fingertipsR UKHSA TB data
# Enable repository from ropensci
options(repos = c(
  ropensci = "https://ropensci.r-universe.dev",
  CRAN = "https://cloud.r-project.org"
))

# Download and install fingertipsR in R
install.packages("fingertipsR")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# getTBinR package
# install_github("seabbs/getTBinR")
library(getTBinR)
search_data_dict(
  var = c("country", "e_inc_100k"),
  def = c("mortality"), verbose = FALSE
)
get_tb_burden()
# plot
# map_tb_burden(metric = "e_inc_100k", verbose = FALSE) +
#   theme(text = element_text(size = 12))
plot_tb_burden_overview(
  metric = "e_inc_100k", countries = "United Kingdom",
  compare_to_region = TRUE, interactive = FALSE, verbose = FALSE
) +
  theme(text = element_text(size = 12))

cntr_tb_burd <- summarise_tb_burden(
  metric = "e_inc_num", stat = "rate",
  countries = c("United Kingdom", "Nigeria"), # [2]
  compare_to_world = TRUE, compare_to_region = TRUE, verbose = FALSE
)

# is there age distr?
getTBinR::available_datasets[, 1:4]

summarise_tb_burden(
  metric = "e_inc_num", stat = "rate", countries = "United Kingdom",
  compare_to_world = FALSE, compare_to_region = FALSE
)

# package for England
devtools::install_github("seabbs/tbinenglanddataclean")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Abbott thesis
pre_loaded_objects <- ls()
# Load the RDA file
load("../TB_init/other_models/ModelTBBCGEngland/data/disease_params_table.rda")
# Compare objects before and after loading the RDA file
setdiff(ls(), pre_loaded_objects)

load("../TB_init/other_models/ModelTBBCGEngland/data/pul_by_age.rda")

# tbinenglanddataclean::calculate_incidence_ets_lfs_ons(data_path = "~/data/tb_data/tbinenglanddataclean",
#                                 ets_name = "clean_ets_2016.rds",
#                                 demo_name = "E_ons_lfs_2000_2016.rds", return = TRUE, save = TRUE,
#                                 incidence_name = "incidence",
#                                 grouped_incidence_name = "age_grouped_incidence",
#                                 condensed_grouped_incidence_name = "condensed_age_group_incidence",
#                                 cases_demo_incidence_name = "cases_demo_incidence",
#                                 save_path = "~/data/tb_data/tbinenglanddataclean",
#                                 save_format = "rds", verbose = TRUE, theme_set = theme_minimal)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # EU cntrs popul estimates
# eu_pre_2004 <-c("Belgium", "France", "Germany", "Italy", "Luxembourg", "Netherlands",
#                 "Denmark", "Ireland", # "United Kingdom",
#                 "Greece", "Portugal", "Spain",
#                 "Austria","Finland","Sweden")
# eu_from_2004 <- c("Cyprus","Malta","Poland","Lithuania","Czech Republic","Hungary","Slovakia","Slovenia",
#                   "Estonia","Latvia","Croatia","Romania","Bulgaria")
# # share of old and new member states
# pop[,c("name","2005","2010","2020")] %>% filter(name %in% c(eu_pre_2004,eu_from_2004)) %>%
#   mutate(membership=ifelse(name %in% eu_pre_2004,"pre-2004","[2004-")) %>%
#   pivot_longer(!c(name,membership),names_to = "year") %>%
#   mutate(value=round(value/1e3,2)) %>% group_by(year,membership) %>% summarise(pop=sum(value)) %>%
#   group_by(year) %>% mutate(pop_share=pop/sum(pop))
#
