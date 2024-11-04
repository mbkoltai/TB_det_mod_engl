# load Prem matrices
load("data/contact_matr/contact_all.rdata")
# duplicate each cell both horiz and vertically

k_iso <-  c("India"="IND","Pakistan"="PAK",
          "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")[names(c("India"="IND","Pakistan"="PAK",
          "Bangladesh"="BGD","Sub_Saharan_Africa"="NGA")) %in% joint_CoB_UK_params$sel_eth_group]

# cont_matr <- fcn_double_resol_cont_matrix(contact_all[[k_iso]])

# add two more columns ( -> splitting the last col into 3)
# nrow(cont_matr)<joint_CoB_UK_params$n_age | ncol(cont_matr)<joint_CoB_UK_params$n_age
if (!exists("cont_matr")) {
  cont_matr <- fcn_add_extra_cols_cont_matr(
                    cont_matr=fcn_double_resol_cont_matrix(contact_all[[k_iso]]),
                    n_res=2)
}

joint_CoB_UK_params$cont_matr <- cont_matr
rm(cont_matr); rm(contact_all)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

if (F) {
  
# investigate contact matrices
lapply(list.files("data/contact_matr",full.names=T), load,.GlobalEnv)
l_cm_india <- setNames(
  lapply(ls(pattern="contact_"), function(x) get(x)$IND),
  ls(pattern="contact_") )
rm(list=ls(pattern="contact_"))

# PLOT
bind_rows(lapply(1:length(l_cm_india),function(x)
  fcn_matrix_to_df(l_cm_india[[x]]) %>%
    mutate(name=gsub("contact_","",names(l_cm_india)[x]) )  )) %>%
  filter(!name %in% "all") %>%
  group_by(name) %>%
  mutate(norm_val=value/max(value),
         name=paste0(name," (max=",signif(max(value),2),")")) %>%
# fcn_matrix_to_df(l_cm_india$home) %>%
ggplot(aes(factor(row*5),factor(col*5),fill=norm_val)) +
  facet_wrap(~name,nrow = 2) +
  geom_tile(color="grey") +
  geom_text(aes(label=round(norm_val,2)),color="white",size=3.5) +
  scale_y_discrete(limits = rev(as.character((1:ncol(l_cm_india$contact_all))*5)) ) +
  # scale_x_continuous(breaks=1:16,expand=c(0,0)) +
  # scale_y_continuous(breaks=1:16,expand=c(0,0),transform="reverse") +
  ggtitle("India contact matrices (each normalised by its max value)") + 
  xlab("age (contactee)") + ylab("age (contactor)") + 
  theme_bw()
# SAVE
if (F) {
paste0("output/inflow_progr_immigr/seir_model_testing/cont_matrs_IND_normval.png") %>%
ggsave(width=40,height=24,units="cm")
}

# cont_matr <- fcn_double_resol_cont_matrix(l_cm_india$all)
if (ncol(l_cm_india$all)<joint_CoB_UK_params$n_age) {
l_cm_india$all <- fcn_add_extra_cols_cont_matr(
  cont_matr=fcn_double_resol_cont_matrix(l_cm_india$all),
  n_res=2)
}

}
