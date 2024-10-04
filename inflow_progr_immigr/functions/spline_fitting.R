### ### ### ### ### ### ### ### ### ### ### ### ### ### 

spline_fit <- smooth.spline( x=c(0,20,40,70,90,100), y=c(0,0.05,0.1,0.5,0.45,0.4) )
plot(predict(spline_fit,x=seq(0,100,by=1))); abline(h=0,col="red")

# spline_model <- spline(x=seq(0,100,by=1),
#    predict(spline_fit,x=seq(0,100,by=1)), xout=seq(0,100,by=1))

(l_seir_params$l_foi_scan[[40]]$Ls_preval)

# fit Ls with spline
plot(x=(1:36)*2.5,y=l_seir_params$l_foi_scan[[40]]$Ls_preval,ylim=c(0,1))
# spline_fit <- smooth.spline(x=(1:36)*2.5,y=l_seir_params$l_foi_scan[[40]]$Ls_preval)
# lines(predict(spline_fit, x=(1:36)*2.5),col="red")
lines(predict(smooth.spline(x=c(0,10,20,40,70,90),y=c(0,0.38,0.6,0.63,0.57,0.48) ),
              x=(1:36)*2.5 ),col="blue")

# fit Ls with spline
plot(x=(1:36)*2.5,y=l_seir_params$l_foi_scan[[40]]$Lf_preval,ylim=c(0,0.1),type="b")
# spline_fit <- smooth.spline(x=(1:36)*2.5,y=l_seir_params$l_foi_scan[[40]]$Ls_preval)
# lines(predict(spline_fit, x=(1:36)*2.5),col="red")
lines(predict(smooth.spline(x=c(0,1,5,10,16,36)*2.5,
                            y=c(0,l_seir_params$l_foi_scan[[40]]$Lf_preval[c(1,5,10,16,36)]) ),
              x=(1:36)*2.5 ),col="blue")

### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### 

x_cov <- cov(df_array_acc[,-c(1,ncol(df_array_acc))])
# plot(1:ncol(x_cov), diag(x_cov),log="y"); abline(h=1,col="red")

diag_cov <- (1/3)*10^round(log10(diag(x_cov)))

c(rtmvnorm(n=1,mean=l_fitting$fitting_array,
         sigma=x_cov, #  + diag(diag_cov), 
         lower=l_fitting$lower_bounds,
         upper=l_fitting$upper_bounds,
         # H=solve(x_cov),
         algorithm="gibbs") )

### ### ### ### 
# only last 3
c(rtmvnorm(n=1,mean=tail(l_fitting$fitting_array,3),
           sigma=x_cov[33:ncol(x_cov),33:ncol(x_cov)], #  + diag(diag_cov), 
           lower=tail(l_fitting$lower_bounds,3),
           upper=tail(l_fitting$upper_bounds,3),
           algorithm="gibbs") )

### ### ### ### 

l_vartypes = c("1","2","3","4","sigma|slow")
   #unique(gsub("[0-9]","",names(l_fitting$fitting_array)))

ll <- list()
for (k_var in 1:length(k_vartypes)) {
  # x_cov[grepl(k_vartypes[k_var],colnames(x_cov)),grepl(k_vartypes[k_var],colnames(x_cov))]
  x_cov_sub <- cov( df_array_acc[,-c(1,ncol(df_array_acc))] %>% 
                      select(matches(k_vartypes[k_var])) )
  ll[[k_var]] <- c(rtmvnorm(n=1,
          mean=l_fitting$fitting_array[grepl(k_vartypes[k_var],colnames(x_cov))],
           sigma=x_cov_sub,
           lower=l_fitting$lower_bounds[grepl(k_vartypes[k_var],colnames(x_cov))],
           upper=l_fitting$upper_bounds[grepl(k_vartypes[k_var],colnames(x_cov))],
           algorithm=c("gibbs","rejection")[1]) )
  names(ll[[k_var]]) <- colnames(x_cov_sub)
}
unlist(ll)[names(l_fitting$fitting_array)]


### ### ### ### ### ### ### ### ### ### ### ### ### ### 
scaling=1; acceptance=0

for (k in 2:44) {
  scaling[k] = exp( log(scaling[k-1]) + ((1-1/1e4)^k)*( df_array_acc$accept_rate[k] - 1/5) )  # 0.234
  # print(scaling)
}

plot(scaling,type="b",ylim=c(0,1)); lines(df_array_acc$accept_rate,col="red",type="b")
# lines(scaling,col="blue",type="b")

rm(list = c("scaling","acceptance"))