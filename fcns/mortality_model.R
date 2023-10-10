# from [Aparicio 2009] http://dx.doi.org/10.3934/mbe.2009.6.209

t_val=1800:1970
mu_tot = with(list(mu_f=0.00887,mu_i=0.021,delta_mu=16,t_mu=1910),
              mu_f - (mu_f-mu_i)/(1+exp((t_val-t_mu)/delta_mu))); 

plot(t_val,mu_tot,type="b")