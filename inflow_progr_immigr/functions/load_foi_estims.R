# estimates from 
l_foi_estimates <- list()
load("data/Houben_Dodd_2016/A.Rdata"); lari_dodd_bycntr <- A; rm(A)

for (xx_sel_eth in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {

l_foi_estimates[[xx_sel_eth]] <- (lari_dodd_bycntr %>%
  filter(iso3 %in% c("India"="IND","Pakistan"="PAK",
                     "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")[names(c("India"="IND","Pakistan"="PAK",
                     "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")) %in% xx_sel_eth] & 
           year>=1950) %>%
  group_by(year) %>%
  summarise(val_med=median(lari),val_mean=mean(lari)))$val_mean %>% 
  exp()

if (length(1950:2020)>length(l_foi_estimates[[xx_sel_eth]])) {
  l_foi_estimates[[xx_sel_eth]] <- c(l_foi_estimates[[xx_sel_eth]],
                                        rep(tail(l_foi_estimates[[xx_sel_eth]],1),
                                            length(1950:2020)-length(l_foi_estimates[[xx_sel_eth]])))
}
}

rm(lari_dodd_bycntr); rm(xx_sel_eth)