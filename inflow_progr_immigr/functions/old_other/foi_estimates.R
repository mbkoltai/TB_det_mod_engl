# estimates from Houben-Dodd 2016

load("data/Houben_Dodd_2016/A.Rdata"); lari_dodd_bycntr <- A; rm(A)

# c("India"="IND","Pakistan"="PAK","Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")

if (F) {
lari_dodd_bycntr %>%
    filter(iso3 %in% c("India"="IND","Pakistan"="PAK",
          "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")[names(c("India"="IND","Pakistan"="PAK",
          "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")) %in% sel_eth_group] & 
            year>=1950) %>%
    group_by(year,iso3) %>%
    summarise(val_med=median(lari),val_mean=mean(lari)) %>%
    pivot_longer(!c(year,iso3)) %>%
ggplot(aes(x=year,y=exp(value),color=name,group=name)) + 
    facet_wrap(~iso3) + geom_line() + 
    scale_y_continuous(limits=c(0,NA)) +
    ylab("FoI") +theme_bw() + standard_theme
}

# convert to actual values
joint_CoB_UK_params$ARI_dodd2016 <- (lari_dodd_bycntr %>%
    filter(iso3 %in% c("India"="IND","Pakistan"="PAK",
    "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")[names(c("India"="IND","Pakistan"="PAK",
    "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")) %in% sel_eth_group] & 
      year>=1950) %>%
  group_by(year) %>%
  summarise(val_med=median(lari),val_mean=mean(lari)))$val_mean %>% 
  exp()

rm(lari_dodd_bycntr)

if (length(1950:2020)>length(joint_CoB_UK_params$ARI_dodd2016)) {
  joint_CoB_UK_params$ARI_dodd2016 <- c(joint_CoB_UK_params$ARI_dodd2016,
                    rep(tail(joint_CoB_UK_params$ARI_dodd2016,1),
                        length(1950:2020)-length(joint_CoB_UK_params$ARI_dodd2016)))
}

# plot ARI
if (F) {
plot(1950:2020,joint_CoB_UK_params$ARI_dodd2016,type="b",xlab="",ylab="ARI",
     ylim=c(0,1.05*max(joint_CoB_UK_params$ARI_dodd2016,na.rm=T)),cex=2/3)
}

# fill in incid values from WHO? this is not correct bc these are indicdence numbers, 
# not equal to FoI
# if (F) {
#   # from https://ourworldindata.org/grapher/incidence-of-tuberculosis-sdgs
#   joint_CoB_UK_params$ARI_dodd2016[is.na(joint_CoB_UK_params$ARI_dodd2016)] <- tail(
#     joint_CoB_UK_params$ARI_dodd2016[!is.na(joint_CoB_UK_params$ARI_dodd2016)],1)*c(217,208,202,197)/225
# }

if (F) {
  # ARI estimates
  # load("data/Houben_Dodd_2016/zrundata.Rdata")
  # houben_dodd_interim <- rundata %>% filter(iso3 %in% "IND"); rm(rundata)
  # houben_dodd_interim %>% pivot_longer(c(P,P1,P2,INH,pop)) %>%
  # filter(name %in% c("P","INH")) %>%
  # ggplot(aes(x=acat,y=value,group=replicate)) + geom_line(alpha=1/3) + # 
  #   facet_wrap(~name,scales = "free_y") + theme_bw()
  #
  # linear fit for 2014-19
  houben_dodd_prevalence_estim <- read_csv("data/Houben_Dodd_2016/S1 Data.CSV") %>% 
    filter(iso3 %in% "India")
  Houben_Dodd_2016_S3_Data <- read_csv("data/Houben_Dodd_2016/S3 Data.CSV")
  
if (F) {
    prev_coeffs_lin <- lapply(list(1990:1997,2001:2014), function(yrs_input)
      lm(formula = y ~ x, data=data.frame(
        x = yrs_input,
        y = (houben_dodd_prevalence_estim %>% filter(year %in% yrs_input))$e_prev_100k))$coefficients )
    names(prev_coeffs_lin) <- c("pre2000","from2000")
  }
  
  

  if (F) {
    log_coeffs <- coef(nls(e_prev_100k ~ SSlogis(input=year, Asy, xmid, scal), 
                           data = houben_dodd_prevalence_estim[,c("year","e_prev_100k")]) )
    pred_nls <- log_coeffs[["Asy"]]/(exp((log_coeffs[["xmid"]]-(1949:2019))/log_coeffs[["scal"]])+1)
    
    plot(1950:2020,ARI_dodd2016,type="b",ylab="ARI",ylim=c(0,1.05*max(ARI_dodd2016,na.rm=T)))
    points(1950:2020,pred_nls/(pred_nls[1]/0.017397263),col="blue",type="b") }
  
  # forcing function for FoI
  # forcing_foi <- approxfun( x=(1949:2019)-1949, y=pred_nls/pred_nls[1], rule=2)
  
  
  if (F) {
    # plot
    plot(c(1950:1989,houben_dodd_prevalence_estim$year,2015:2020), 
         c(rep(NA,length(1950:1989)),houben_dodd_prevalence_estim$e_prev_100k,rep(NA,length(2015:2020))),
         type="b",xlab="",ylab="prevalence/100k",ylim = c(0,600))
    # lines(1950:1999, prev_coeffs_lin$pre2000[[1]] + prev_coeffs_lin$pre2000[[2]]*(1950:1999),col="blue")
    # lines(2001:2019, prev_coeffs_lin$from2000[[1]] + prev_coeffs_lin$from2000[[2]]*(2001:2019),col="red")
    # logistic curve fit: Asym/(1+exp((xmid-input)/scal))
    lines(1950:2019,log_coeffs[["Asy"]]/(1+exp((log_coeffs[["xmid"]]-(1950:2019))/log_coeffs[["scal"]])),
          col="darkgreen")
    # forcing function for FoI
  }
  
}

