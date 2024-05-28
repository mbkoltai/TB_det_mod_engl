l_foi_estimates <- list()
load("data/Houben_Dodd_2016/A.Rdata"); lari_dodd_bycntr <- A; rm(A)

for (sel_eth_group in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {

l_foi_estimates[[sel_eth_group]] <- (lari_dodd_bycntr %>%
  filter(iso3 %in% c("India"="IND","Pakistan"="PAK",
                     "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")[names(c("India"="IND","Pakistan"="PAK",
                     "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")) %in% sel_eth_group] & 
           year>=1950) %>%
  group_by(year) %>%
  summarise(val_med=median(lari),val_mean=mean(lari)))$val_mean %>% 
  exp()

if (length(1950:2020)>length(l_foi_estimates[[sel_eth_group]])) {
  l_foi_estimates[[sel_eth_group]] <- c(l_foi_estimates[[sel_eth_group]],
                                        rep(tail(l_foi_estimates[[sel_eth_group]],1),
                                            length(1950:2020)-length(l_foi_estimates[[sel_eth_group]])))
}
}

rm(lari_dodd_bycntr)