# estimates from 
l_foi_estimates <- list()
load("data/Houben_Dodd_2016/A.Rdata"); lari_dodd_bycntr <- A; rm(A)

for (xx_sel_eth in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {

l_foi_estimates[["estims"]][[xx_sel_eth]] <- (lari_dodd_bycntr %>%
  filter(iso3 %in% c("India"="IND","Pakistan"="PAK",
                     "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")[names(c("India"="IND","Pakistan"="PAK",
                     "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")) %in% xx_sel_eth] & 
           year>=1950) %>%
  group_by(year) %>%
  summarise(val_med=median(lari),val_mean=mean(lari)))$val_mean %>% 
  exp()

if (length(1950:2020)>length(l_foi_estimates[["estims"]][[xx_sel_eth]])) {
  l_foi_estimates[["estims"]][[xx_sel_eth]] <- c(l_foi_estimates[["estims"]][[xx_sel_eth]],
                   rep(tail(l_foi_estimates[["estims"]][[xx_sel_eth]],1),
                   length(1950:2020)-length(l_foi_estimates[["estims"]][[xx_sel_eth]])))
}
}

# EXP FITS
l_foi_estimates$exp_fits <- list()
l_foi_estimates$exp_fits[["coeffs"]] <- lapply(1:length(l_foi_estimates$estims), function(y_n) 
  coef(nls(formula = y ~ a * exp(b * x), 
           data = list(x=1:(length(l_foi_estimates$estims[[y_n]])-6), 
                       y=l_foi_estimates$estims[[y_n]][1:(length(l_foi_estimates$estims[[y_n]])-6)]),
           start = list(a = l_foi_estimates$estims[[y_n]][1], b = 0))) )
names(l_foi_estimates$exp_fits$coeffs) <- names(l_foi_estimates$estims)
# generate arrays
l_foi_estimates$exp_fits[["arrays"]] <- lapply(l_foi_estimates$exp_fits$coeffs, function(x) 
  x[["a"]]*exp(x[["b"]]*(1:length(l_foi_estimates$estims$India)) ) )
names(l_foi_estimates$exp_fits$arrays) <- names(l_foi_estimates$estims)

# constant FOI
if (grepl("const",joint_CoB_UK_params$foi_type)) {
l_foi_estimates$const=c("India"=1,"Pakistan"=1,"Bangladesh"=1,"Sub_Saharan_Africa"=1)
}
rm(lari_dodd_bycntr); rm(xx_sel_eth)