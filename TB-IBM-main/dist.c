#include "dist.h"

#include "log.h"

//#include "common.h"
// Note: replacing dec with double

#include <stdlib.h>
#include <stdbool.h>
#include <math.h>

#define PI 3.141592

#define MagicNumber 10   // value at which to switch between Poisson and Gaussian distributions in the immigration algorithm.


/*----------------------------------------------------------------------------*
EXPONENTIAL DISTRIBUTION

This function generates random time intervals between independent events such
that the events obey a Poisson distribution with mean and variance 'lambda*dt'
in any time unit 'dt'. The resulting intervals obey an exponential
distribution with mean '1/lambda' and variance '1/lambda**2'.

ENTRY: 'lambda' contains the average number of events per unit time, which
        must be greater than zero.
       'LIMITG' defines a multiple of the average time interval. No time step
        will be greater than 'LIMITG/lambda'.

EXIT:  'Expon' contains the next Poisson time interval.
*/

#define LIMITG 10

double dist_r_expon(Rng* r, double lambda)
// dec Expon(dec lambda)
{
	double rd, expdt;

	while(1)                                   // Generate a uniformly distributed
	{
		rd = rng_r_rand(r); if(rd==0) continue;           // random number.

		expdt = -log(rd);                         // Convert it to an exponential
		if(expdt>LIMITG) continue;               // distribution and control its
		if(expdt==0)     continue;               // range.

		return(expdt/lambda);                    // Scale and return the next time
	}                                          // interval.
}

/*----------------------------------------------------------------------------*
Gaussian random variable.
This is the polar form of the Box-Muller algorithm.
*/

//dec Gauss(dec mu, dec sigma)
double dist_r_gauss(Rng* r, double mu, double sigma)
{
	double v1, v2, w;

	do
	{
		v1 = 2.*rng_r_rand(r) - 1.;
		v2 = 2.*rng_r_rand(r) - 1.;
		w = v1*v1 + v2*v2;
	}
	while(w>1 || w==0);

	w = v2 * sqrt(-2.*log(w)/w);
	return mu + w*sigma;
}

/* JET:
 * An algorithm to generate a Poisson deviate.
 * Only use this for small mean values. Use a normal distribution for larger ones.
 * It's quite similar in structure to the Binomial one above.
 * */
// int Poisson(float mean)
int dist_r_poisson(Rng* r, double mean)
{
  // using double instead of float
  double limit = exp(-mean);
  float prod_u = rng_r_rand(r);
  int n = 0;
  while(prod_u > limit)
    {
      prod_u *= rng_r_rand(r);
      n++;
    }
  return n;
}

/* 
Poisson that switches to Gaussian if lambda too small (< MagicNumber)
 */
int dist_r_poisson_approx(Rng* r, double mean, int *counter) {
  int c = 0;
  int v;
  
  if(mean < MagicNumber) {
    v = dist_r_poisson(r, mean);
  } else {
    v = -1;
    c = -1;
    while(v < 0) {
      v = (int)round(dist_r_gauss(r, mean, sqrt(mean)));
      c++;
    }
  }
  if (counter != NULL) *counter += c;
  return v;
}

/*
 * A function to implement the common pattern in which a check is done
 * to test whether a Gaussian approximation would do for the full binomial.
 * This avoids calling the binomial algorithm with parameter values that are inefficient.
 * pCounter is a pointer to a counter which tracks the number of bad deviates.
 * MagicNumber is a cut off to determine when it might be better to approximate.
 * */
int dist_r_binom_approx(Rng* r, double n, double p, int *counter) {
  int c = 0;
  int v;
  double mean = n * p;  // binomial dev
  if (mean > MagicNumber  && n*(1-p) > MagicNumber) { 
    v = -99;
    c--; 
    while(v < 0 || v > n) { 
      c++;
      v = (int)round(dist_r_gauss(r, mean, sqrt(mean * (1-p))));
    }
  } else {
    v = dist_r_binom(r, n, p);
  }
  if (counter != NULL) *counter += c;
  return v;  
}


/* JET:
 * An algorithm to return a binomial deviate.
 * Taken from Devroye: Non-uniform random variate generation. p.522.
 * You have a copy of the pdf in Mendeley.
 * */
// int binomDev(int N, double p_input)
int dist_r_binom(Rng* r, int N, double p_input)
{
	bool flipFlag = false;
	double p = p_input;
	if(p_input>0.5)
	{
		p = 1-p_input;
		flipFlag = true;
	}

	double log_q = -log(1 - p);
	double sum = 0.0;
	int i;

	if(N==0) // No choice to make. Loop will /0.
		return N;

	for(i=1; i<=N;i++)
	{
		sum += -log(rng_r_rand(r))/(N+1-i);
		if(sum>log_q)
		{
			return flipFlag ? N-i+1 : i-1;
		}
	}


	return flipFlag ? 0 : N;
}



/* JET:
 * Draw a multinomial deviate.
 * Takes: array of cumulative probabilities or rates for up to and including a given state. Don't need to normalise.
 *   length of array.
 *   Returns: a deviate (int).
 * This repeats some of the functionality in getSurvivalDeviate(...). That function could call this one.
 * */
// int getMultinomDev(double P[], int length)
int dist_r_multinom(Rng* r, double P[], int length)
{
	int top = length-1;
	int middle, bottom = -1;
	double U = rng_r_rand(r)*P[top];
	while(top-bottom > 1)
	{
		middle = (top+bottom)/2;
		if(P[middle] > U)
			top = middle;
		else
			bottom = middle;
	}

	return top;
}


// Function that takes a deviate from a survival curve.
// Takes:
// V: array of doubles that are the values for the survival curve.
// S: array of doubles that are the proportional to the survival probabilities up to the values in V.
// length: the length of V and S (both the same).
// g: double. A value in the range of V which you've already survived up to. min(V) otherwise.
//double getSurvivalDeviate(double V[], double S[], int length, double g)
double dist_r_survival(Rng* r, double V[], double S[], int length, double g)
{
  int top, bottom, middle, B;
  double S_g, R, V_bottom, S_bottom, deviate;
  
  // check if g is in range.
  if(V[0]>g||V[length-1]<g) {
    log_error("dist_r_survival(...)\n");
    log_error("g value: %f is outside range [%f,%f].\n", g, V[0], V[length-1]);  
    exit(EXIT_FAILURE);
  }
  // where is g in the values in V?
  top = length - 1;
  bottom = 0;
  while (top-bottom > 1) {
    middle = (top+bottom)/2;
    if(V[middle] > g)
      top=middle;
    else
      bottom=middle;
  }
  
  S_g = S[bottom] + (g - V[bottom])*(S[top] - S[bottom])/(V[top] - V[bottom]);
  R = rng_r_rand(r)*S_g;
  
  B=bottom;
  // Store correct values temporarily. Oh! Cheeky...
  V_bottom = V[B];
  S_bottom = S[B];
  // replace with and value at g.
  V[B] = g;
  S[B] = S_g;
  
  // now binary search the truncated section. bottom already has the correct value.
  top = length - 1;
  while(top-bottom > 1)
    {
      middle = (top+bottom)/2;
      if(S[middle] > R)
	bottom=middle;
      else
	top=middle;
    }

  deviate = V[bottom] + (V[top] - V[bottom])*(S[bottom] - R)/(S[bottom] - S[top]);
  
  // Replace the changed values. That's better...
  V[B] = V_bottom;
  S[B] = S_bottom;
  
  return deviate;
}


/*
 * Better to calculate the deviate from the rates, if they're the source of the survival function.
 * RateSum[] - the cumulative sum of the rates.
 * V[] - the times for the start-point of the corresponding rate value.
 * The rate in RateSum[i] should be the sum of the rates up to time V[i].
 * Normally, RateSum[0] will be zero, assuming V[0] is the starting time for survival.
 * length - the length of the arrays.
 * g - the time-point to which the individual hs already survived.
 * Returns a survival time or a value max V + 10 if the individual has survived
 * beyond the end of the range.
 * */
//double getSurvivalFromRates(double V[], double RateSum[], int length, double g)
double dist_r_survival_from_rates(Rng* r, double V[], double RateSum[], int length, double g)
{
  int top, bottom, middle, B;
  double S_g, R, V_bottom, S_bottom, deviate;
  
  // check if g is in range.
  if(V[0]>g||V[length-1]<g)
    {
      log_error("GetSurvivalDeviate(...)\n");
      log_error("g value: %f is outside range [%f,%f].\n", g, V[0], V[length-1]);
      exit(EXIT_FAILURE);
    }
  // where is g in the values in V?
  top = length - 1;
  bottom = 0;
  while(top-bottom > 1)
    {
      middle = (top+bottom)/2;
      if(V[middle] > g)
	top=middle;
      else
	bottom=middle;
    }
  
  S_g = RateSum[bottom] + (g - V[bottom])*(RateSum[top] - RateSum[bottom])/(V[top] - V[bottom]);
  
  B=bottom;
  // Store correct values temporarily. Oh! Cheeky...
  V_bottom = V[B];
  S_bottom = RateSum[B];
  // replace with and value at g.
  V[B] = g;
  RateSum[B] = S_g;
  
  // now binary search the truncated section. bottom already has the correct value.
  R = -log(rng_r_rand(r));
  // Is it over the end? Does the individual 'survive out'?
  if(R > RateSum[length-1] - S_g)
    return V[length-1] + 10.0; // overall survival...
  
  
  top = length - 1;
  while(top-bottom > 1)
    {
      middle = (top+bottom)/2;
      if(RateSum[middle] > R)
	top=middle;
      else
	bottom=middle;
    }
  
  deviate = V[bottom] + (V[top] - V[bottom])*(R - RateSum[bottom])/(RateSum[top] - RateSum[bottom]);
  
  // Replace the changed values. That's better...
  V[B] = V_bottom;
  RateSum[B] = S_bottom;
  
  return deviate;
}

