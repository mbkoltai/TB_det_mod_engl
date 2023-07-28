#ifndef DIST_INCLUDED
#define DIST_INCLUDED

#include "rng.h"

//double dist_r_uniform(const* rng);

#define dist_r_uniform(...) rng_r_rand(__VA_ARGS__)
#define dist_uniform() rng_rand(rng_r0)

/* discrete distributions */



int dist_r_poisson(Rng* r, double mean);
#define dist_poisson(...) dist_r_poisson(rng_r0, __VA_ARGS__)

int dist_r_binom(Rng* r, int N, double p_input);
#define dist_binom(...) dist_r_binom(rng_r0, __VA_ARGS__)

int dist_r_multinom(Rng* r, double P[], int length);
#define dist_multinom(...) dist_r_multinom(rng_r0, __VA_ARGS__)

int dist_r_poisson_approx(Rng* r, double mean, int *counter);
#define dist_poisson_approx(...) dist_r_poisson_approx(rng_r0, __VA_ARGS__)

int dist_r_binom_approx(Rng* r, double mean, double p, int *counter);
#define dist_binom_approx(...) dist_r_binom_approx(rng_r0, __VA_ARGS__)

/* continuous distributions */

double dist_r_expon(Rng* r, double lambda);
#define dist_expon(...) dist_r_expon(rng_r0, __VA_ARGS__)

double dist_r_gauss(Rng* r, double mu, double sigma);
#define dist_gauss(...) dist_r_gauss(rng_r0, __VA_ARGS__)

double dist_r_survival(Rng* r, double V[], double S[], int length, double g);
#define dist_survival(...) dist_r_survival(rng_r0, __VA_ARGS__)

double dist_r_survival_from_rates(Rng* r, double V[], double RateSum[], int length, double g);
#define dist_survival_from_rates(...) dist_r_survival_from_rates(rng_r0, __VA_ARGS__)


#endif
