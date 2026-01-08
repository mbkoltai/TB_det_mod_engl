# library(wpp2019); 
objects_before <- ls()
data(pop)
new_objects <- setdiff(ls(), objects_before)

# load CoB data
joint_CoB_UK_params$CoB_pop_age_struct <- left_join(
  popF %>% 
    filter(grepl(ifelse(grepl("Africa",joint_CoB_UK_params$sel_eth_group),
                    "Sub-Saharan Africa",joint_CoB_UK_params$sel_eth_group),name)) %>% 
    select(!country_code) %>%
    pivot_longer(!c(age,name),names_to="year") %>% rename(value_F=value),
  popM %>% filter(grepl(ifelse(grepl("Africa",joint_CoB_UK_params$sel_eth_group),
                    "Sub-Saharan Africa",joint_CoB_UK_params$sel_eth_group),name)) %>% 
    select(!country_code) %>%
    pivot_longer(!c(age,name),names_to="year") %>% rename(value_M=value)) %>%
  mutate(value=value_M+value_F,
         age_num=as.numeric(factor(age,levels=unique(age)))) %>%
  mutate(age=ifelse(age_num>(85/5),"85+",age)) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) %>% rowwise() %>%
  mutate(age_num=1+as.numeric(strsplit(age,split="\\-|\\+")[[1]][1])/5) %>%
  arrange(year,age_num)

# forcing function
joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct <- lapply(
  unique(joint_CoB_UK_params$CoB_pop_age_struct$age_num), 
                               function(x) approxfun(
        x=as.numeric(unique(joint_CoB_UK_params$CoB_pop_age_struct$year))-1950,
        y=joint_CoB_UK_params$CoB_pop_age_struct$value[
          joint_CoB_UK_params$CoB_pop_age_struct$age_num %in% x], rule=2) )

# split 5yr age groups to 2.5yr-groups
if (F) {
  plot(seq.default(2.5,87.5,5),
       unlist(lapply(1:length(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct),
                function(x) joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct[[x]](0) ) ),
       type="b",xlab="age",ylab="# ppl")
  ss <- smooth.spline(seq.default(joint_CoB_UK_params$age_resol,87.5,by=5),
                unlist(lapply(1:length(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct),
                function(x) joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct[[x]](0))) )
  points(seq.default(1.25,88.75,joint_CoB_UK_params$age_resol),
         predict(object=ss,x=seq.default(1.25,88.75,joint_CoB_UK_params$age_resol))$y,
         type="b",col="blue")
}

joint_CoB_UK_params$finer_age_resol <- seq.default(1.25,joint_CoB_UK_params$max_agelim-1.25,
                               joint_CoB_UK_params$age_resol)
joint_CoB_UK_params$split_pop_props <- lapply(0:70, 
        function(t) ( (predict(object=smooth.spline(seq.default(joint_CoB_UK_params$age_resol,
                          joint_CoB_UK_params$max_agelim - joint_CoB_UK_params$age_resol,by=5), 
                unlist(lapply(1:length(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct), 
        function(x) joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct[[x]](t))) ),
                    x=joint_CoB_UK_params$finer_age_resol)$y)/(
                      rep(sapply(seq(1,length(joint_CoB_UK_params$finer_age_resol),by=2), 
        function(x) sum(predict(object=smooth.spline(
          seq.default(joint_CoB_UK_params$age_resol,joint_CoB_UK_params$max_agelim - 
                        joint_CoB_UK_params$age_resol,by=5), 
                    unlist(lapply(1:length(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct), 
        function(x) joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct[[x]](t))) ),
                    x=joint_CoB_UK_params$finer_age_resol)$y[x:(x+1)])),each=2)) ) )
joint_CoB_UK_params$to_split_pop_sizes <- lapply(0:70, 
    function(t_x) unlist(lapply(1:length(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct), 
            function(x) rep(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct[[x]](t_x),2) ) ))

# plot(seq.default(1.25,88.75,2.5), 
# unlist(lapply(1:length(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct), 
#      function(x) rep(joint_CoB_UK_params$fcn_CoB_agedistrib$CoB_pop_age_struct[[x]](0),2) 
#             ) )*joint_CoB_UK_params$split_pop_props,type="b")

# we need to break the 5-yr brackets into 2.5-yr
# matrix of pop size values
joint_CoB_UK_params$m_CoB_agestruct <- t(bind_cols(lapply((0:70)+1, function(x) 
  joint_CoB_UK_params$to_split_pop_sizes[[x]]*joint_CoB_UK_params$split_pop_props[[x]] ) )) %>% as.matrix()
rownames(joint_CoB_UK_params$m_CoB_agestruct) <- c()

# plot
if (F) {
data.frame(year=1950:2020,joint_CoB_UK_params$m_CoB_agestruct) %>%
    filter(year %% 3==0) %>%
    pivot_longer(!year) %>% 
    mutate(age=as.numeric(gsub("X","",name))*2.5,
           decade=floor(year/10)*10) %>%
ggplot(aes(x=age,y=value/1e3,group=year,color=factor(year-decade))) + 
    facet_wrap(~decade,scales = "free_y") +
    geom_line() + geom_point(size=1/3,shape=21) + ylab("million") +
    labs(color="year within decade") +
    theme_bw() + standard_theme
}

### ###
# death data doesnt have SSA Africa, need to build this

if (grepl("Africa",joint_CoB_UK_params$sel_eth_group)) {
  # no death data separately for SS Africa, 
  # but we can subtract non-SSA country numbers from Africa total
  joint_CoB_UK_params$annual_deaths_by_age <- left_join(
    # take all of Africa
    read_csv("data/mortality/annual-deaths-by-age.csv") %>%
      filter(Entity %in% "Africa (UN)") %>% select(!c(Code)) %>%
      pivot_longer(!c(Entity,Year),names_to="agegroup"), #  %>% rename(value_all_Afr=value)
    # take non-SubSah Afr countries
    read_csv("data/mortality/annual-deaths-by-age.csv") %>%
    filter(grepl(paste0(c("Algeria","Djibouti","Egypt","Libya",
              "Morocco","Somalia","Sudan","Tunisia"),collapse="|"),Entity)) %>% 
    select(!c(Code)) %>% pivot_longer(!c(Entity,Year),names_to="agegroup") %>%
    group_by(Year,agegroup) %>% 
    summarise(value_other_Afr=sum(value)) ) %>%
    mutate(Entity=joint_CoB_UK_params$sel_eth_group,value=value-value_other_Afr) %>%
    select(!value_other_Afr) 
  } else {
    joint_CoB_UK_params$annual_deaths_by_age <- read_csv("data/mortality/annual-deaths-by-age.csv") %>%
      filter(grepl(joint_CoB_UK_params$sel_eth_group,Entity)) %>% select(!c(Code)) %>%
      pivot_longer(!c(Entity,Year),names_to="agegroup") 
  }

# death rates
joint_CoB_UK_params$CoB_annual_deaths_by_age <- left_join(
  joint_CoB_UK_params$annual_deaths_by_age  %>%
    mutate(agegroup=str_extract(agegroup,"(?<=Age: )\\d+-\\d+|\\d+\\+"),
           agegroup=factor(agegroup,levels=unique(agegroup)),
           age_num=as.numeric(agegroup),
           agegroup=ifelse(age_num>(85/5),"85+",as.character(agegroup)),
           age_num=ifelse(age_num>(85/5),(85/5)+1,age_num)) %>%
    group_by(Entity,Year,age_num,agegroup) %>%
    summarise(value=sum(value)) %>% # ungroup() %>%
    mutate(agegroup=reorder(agegroup,age_num)) %>% filter(Year<=2020),
  # pop sizes by yr
  joint_CoB_UK_params$CoB_pop_age_struct %>% select(!age) %>% 
    rename(Year=year,pop=value) %>% 
    mutate(pop=pop*1e3,Year=as.numeric(Year)) ) %>%
  mutate(rate_per_cap=value/pop)

# forcing function (deaths)
fcn_CoB_death_rate_byage <- lapply(unique(joint_CoB_UK_params$CoB_annual_deaths_by_age$age_num), 
                                     function(x) approxfun(
    x=as.numeric(unique(joint_CoB_UK_params$CoB_annual_deaths_by_age$Year))-1950,
    y=joint_CoB_UK_params$CoB_annual_deaths_by_age$rate_per_cap[
      joint_CoB_UK_params$CoB_annual_deaths_by_age$age_num %in% x],rule=2) )
# by year
joint_CoB_UK_params$fcn_CoB_death_rate_by_year$CoB_pop_age_struct <- lapply(unique(
  joint_CoB_UK_params$CoB_annual_deaths_by_age$Year), 
               function(x) approxfun(
      x=unique(joint_CoB_UK_params$CoB_annual_deaths_by_age$age_num),
      y=unlist(lapply(unique(joint_CoB_UK_params$CoB_annual_deaths_by_age$age_num), function(x_age)
                          fcn_CoB_death_rate_byage[[x_age]](x-joint_CoB_UK_params$agestr_data_start_yr))),rule=1) )
# values in matrix
joint_CoB_UK_params$m_CoB_deaths_by_age <- t(bind_cols(
  lapply(1:length(unique(joint_CoB_UK_params$CoB_annual_deaths_by_age$Year)),
         function(x_yr) smooth.spline(
           x=1:(2*(max(joint_CoB_UK_params$CoB_annual_deaths_by_age$age_num))),
           y=rep(joint_CoB_UK_params$fcn_CoB_death_rate_by_year$CoB_pop_age_struct[[x_yr]](
             1:max(joint_CoB_UK_params$CoB_annual_deaths_by_age$age_num)),each=2),
           nknots=2*max(joint_CoB_UK_params$CoB_annual_deaths_by_age$age_num))$y) )) %>% as.matrix()
colnames(joint_CoB_UK_params$m_CoB_deaths_by_age) <- c()
rownames(joint_CoB_UK_params$m_CoB_deaths_by_age) <- c()

# delete unused
joint_CoB_UK_params$fcn_CoB_death_rate_by_year$CoB_pop_age_struct=NULL
joint_CoB_UK_params$CoB_annual_deaths_by_age=NULL
joint_CoB_UK_params$annual_deaths_by_age=NULL
joint_CoB_UK_params$split_pop_props=NULL
joint_CoB_UK_params$finer_age_resol=NULL
# matr_CoB_agestruct m_CoB_deaths_by_age
rm(list = new_objects)
rm(new_objects)
# FORCE OF INFECTION
# source("inflow_progr_immigr/functions/foi_estimates.R")
