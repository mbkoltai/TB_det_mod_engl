# library(wpp2019); 
data(pop)

tot_immigr_india_2019 <- sum(
  unique((read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
            filter(grepl("India",Country) & EntryYear==2019))$I0))

# load india data
india_pop_age_struct <- left_join(
  popF %>% filter(grepl("India",name)) %>% select(!country_code) %>%
    pivot_longer(!c(age,name),names_to = "year") %>% rename(value_F=value),
  popM %>% filter(grepl("India",name)) %>% select(!country_code) %>%
    pivot_longer(!c(age,name),names_to="year") %>% rename(value_M=value)) %>%
  mutate(value=value_M+value_F,
         age_num=as.numeric(factor(age,levels=unique(age)))) %>%
  mutate(age=ifelse(age_num>17,"85+",age)) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) %>% rowwise() %>%
  mutate(age_num=1+as.numeric(strsplit(age,split="\\-|\\+")[[1]][1])/5) %>%
  arrange(year,age_num)
# forcing function
fcn_india_agedistrib <- lapply(unique(india_pop_age_struct$age_num), 
                               function(x) approxfun(
                    x=as.numeric(unique(india_pop_age_struct$year))-1950,
                    y=india_pop_age_struct$value[india_pop_age_struct$age_num %in% x], rule=2) )
# split 5yr age groups to 2.5yr-groups
if (F) {
  plot(seq.default(2.5,87.5,5),unlist(lapply(1:length(fcn_india_agedistrib),
                function(x) fcn_india_agedistrib[[x]](0) ) ),type="b")
  ss <- smooth.spline(seq.default(2.5,87.5,by=5), 
                unlist(lapply(1:length(fcn_india_agedistrib), 
                function(x) fcn_india_agedistrib[[x]](0))) )
  points(seq.default(1.25,88.75,2.5),
         predict(object=ss,x=seq.default(1.25,88.75,2.5))$y,type="b",col="blue")
}

finer_age_resol <- seq.default(1.25,88.75,2.5)
split_pop_props <- lapply(0:70, 
                          function(t) ( (predict(object=smooth.spline(seq.default(2.5,87.5,by=5), 
                unlist(lapply(1:length(fcn_india_agedistrib), 
                    function(x) fcn_india_agedistrib[[x]](t))) ),
                    x=finer_age_resol)$y)/(rep(sapply(seq(1,length(finer_age_resol),by=2), 
                    function(x) sum(predict(object=smooth.spline(seq.default(2.5,87.5,by=5), 
                    unlist(lapply(1:length(fcn_india_agedistrib), 
                    function(x) fcn_india_agedistrib[[x]](t))) ),
                    x=finer_age_resol)$y[x:(x+1)])),each=2)) ) )
to_split_pop_sizes <- lapply(0:70, function(t_x) unlist(lapply(1:length(fcn_india_agedistrib), 
                    function(x) rep(fcn_india_agedistrib[[x]](t_x),2) ) ))

# plot(seq.default(1.25,88.75,2.5), unlist(lapply(1:length(fcn_india_agedistrib), 
#      function(x) rep(fcn_india_agedistrib[[x]](0),2) ) )*split_pop_props,type="b")

# we need to break the 5-yr brackets into 2.5-yr
# matrix of pop size values
matr_india_agestruct <- t(bind_cols(lapply((0:70)+1, function(x) 
  to_split_pop_sizes[[x]]*split_pop_props[[x]] ) )) %>% as.matrix()
rownames(matr_india_agestruct) <- c()
# plot
if (F) {
  data.frame(year=1950:2020,matr_india_agestruct) %>%
    filter(year %% 3==0) %>%
    pivot_longer(!year) %>% 
    mutate(age=as.numeric(gsub("X","",name))*2.5,decade=floor(year/10)*10) %>%
    ggplot(aes(x=age,y=value/1e3,group=year,color=factor(year-decade))) + 
    facet_wrap(~decade,scales = "free_y") +
    geom_line() + geom_point(size=1/3,shape=21) + ylab("million") +
    theme_bw() + standard_theme
}

# death rates
india_annual_deaths_by_age <- left_join(
  read_csv("data/mortality/annual-deaths-by-age.csv") %>%
    filter(grepl("India",Entity)) %>% select(!c(Code)) %>%
    pivot_longer(!c(Entity,Year),names_to = "agegroup") %>%
    mutate(agegroup=str_extract(agegroup,"(?<=Age: )\\d+-\\d+|\\d+\\+"),
           agegroup=factor(agegroup,levels=unique(agegroup)),
           age_num=as.numeric(agegroup),
           agegroup=ifelse(age_num>17,"85+",as.character(agegroup)),
           age_num=ifelse(age_num>17,18,age_num)) %>%
    group_by(Entity,Year,age_num,agegroup) %>%
    summarise(value=sum(value)) %>% # ungroup() %>%
    mutate(agegroup=reorder(agegroup,age_num)) %>% filter(Year<=2020),
  # pop sizes by yr
  india_pop_age_struct %>% select(!age) %>% 
    rename(Year=year,pop=value) %>% 
    mutate(pop=pop*1e3,Year=as.numeric(Year)) ) %>%
  mutate(rate_per_cap=value/pop)

# forcing function (deaths)
fcn_india_death_rate_byage <- lapply(unique(india_annual_deaths_by_age$age_num), 
                                     function(x) approxfun(
                x=as.numeric(unique(india_annual_deaths_by_age$Year))-1950,
                y=india_annual_deaths_by_age$rate_per_cap[india_annual_deaths_by_age$age_num %in% x],
                                       rule=2) )
# by year
fcn_india_death_rate_by_year <- lapply(unique(india_annual_deaths_by_age$Year), 
                                       function(x) approxfun(
                    x=unique(india_annual_deaths_by_age$age_num),
                    y=unlist(lapply(unique(india_annual_deaths_by_age$age_num), function(x_age)
                          fcn_india_death_rate_byage[[x_age]](x-1950))),rule=1) )
# values in matrix
matr_india_deaths_by_age <- t(bind_cols(
  lapply(1:length(unique(india_annual_deaths_by_age$Year)),
         function(x_yr) smooth.spline(
           x=1:(2*(max(india_annual_deaths_by_age$age_num))),
           y=rep(fcn_india_death_rate_by_year[[x_yr]](
             1:max(india_annual_deaths_by_age$age_num)),each=2),
           nknots=2*max(india_annual_deaths_by_age$age_num))$y) )) %>% as.matrix()
colnames(matr_india_deaths_by_age) <- c(); rownames(matr_india_deaths_by_age) <- c()

# FORCE OF INFECTION
source("ODEs/inflow_progr_immigr/functions/foi_estimates.R")
# ARI_dodd2016 <- ARI_dodd2016 # list(ARI_dodd2016,pred_nls/pred_nls[1])[[1]]
if (any(is.na(ARI_dodd2016))) {
  # from https://ourworldindata.org/grapher/incidence-of-tuberculosis-sdgs
  ARI_dodd2016[is.na(ARI_dodd2016)] <- tail(ARI_dodd2016[!is.na(ARI_dodd2016)],1)*c(217,208,202,197)/225
}
