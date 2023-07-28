#include "util.h"
#include "JET_Funcs.h"

// MAX_PARAM_BUFFER -  move it to base.h?
#include "common.h"

// #include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <math.h>
#include <string.h>

#define PI 3.141592   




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

dec Expon(dec lambda)
{
	dec r, expdt;

	while(1)                                   // Generate a uniformly distributed
	{
		r = rng_rand(); if(r==0) continue;           // random number.

		expdt = -log(r);                         // Convert it to an exponential
		if(expdt>LIMITG) continue;               // distribution and control its
		if(expdt==0)     continue;               // range.

		return(expdt/lambda);                    // Scale and return the next time
	}                                          // interval.
}




/*----------------------------------------------------------------------------*
Gaussian random variable.
This is the polar form of the Box-Muller algorithm.
*/

dec Gauss(dec mu, dec sigma)
{
	dec v1, v2, w;

	do
	{
		v1 = 2.*rng_rand() - 1.;
		v2 = 2.*rng_rand() - 1.;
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
int Poisson(float mean)
{
	float limit = exp(-mean);
	float prod_u = rng_rand();
	int n = 0;
	while(prod_u > limit)
	{
		prod_u *= rng_rand();
		n++;
	}
	return n;
}

/* JET:
 * An algorithm to return a binomial deviate.
 * Taken from Devroye: Non-uniform random variate generation. p.522.
 * You have a copy of the pdf in Mendeley.
 * */
int binomDev(int N, double p_input)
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
		sum += -log(rng_rand())/(N+1-i);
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
int getMultinomDev(double P[], int length)
{
	int top = length-1;
	int middle, bottom = -1;
	double U = rng_rand()*P[top];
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
double getSurvivalDeviate(double V[], double S[], int length, double g)
{
	int top, bottom, middle, B;
	double S_g, R, V_bottom, S_bottom, deviate;

	// check if g is in range.
	if(V[0]>g||V[length-1]<g)
	{
		if(generalPtr!=NULL){
			fprintf(generalPtr, "GetSurvivalDeviate(...)\n");
			fprintf(generalPtr, "g value: %f is outside range [%f,%f].\n", g, V[0], V[length-1]);
		}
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

	S_g = S[bottom] + (g - V[bottom])*(S[top] - S[bottom])/(V[top] - V[bottom]);
	R = rng_rand()*S_g;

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
double getSurvivalFromRates(double V[], double RateSum[], int length, double g)
{
	int top, bottom, middle, B;
	double S_g, R, V_bottom, S_bottom, deviate;

	// check if g is in range.
	if(V[0]>g||V[length-1]<g)
	{
		if(generalPtr!=NULL){
			fprintf(generalPtr, "GetSurvivalDeviate(...)\n");
			fprintf(generalPtr, "g value: %f is outside range [%f,%f].\n", g, V[0], V[length-1]);
		}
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
	R = -log(rng_rand());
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





