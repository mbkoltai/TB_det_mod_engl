#ifndef RNG_INCLUDED
#define RNG_INCLUDED

#include <stdlib.h>

// check out
// https://github.com/ampl/gsl/tree/master/rng

/* Random number generator types */
typedef enum { RNG_LCG=0, RNG_MT=1  } RngType;

// set_instead instead of set

typedef struct
  {
    const char *name;
    //unsigned long int max;
    //unsigned long int min;
    size_t size;
    void (*set_seed) (void *state, unsigned long int seed);
    unsigned long int (*next) (void *state);
    double (*rand) (void *state);
  }
RngInfo;

typedef struct
  {
    const RngInfo * info;
    void *state;
  }
Rng;

extern Rng * rng_r0;

Rng* rng_r_new(RngType type);
void rng_r_free(Rng* r);

void rng_r_set_seed(Rng* r, unsigned long s);
unsigned long rng_r_next(Rng* r);
double rng_r_rand(Rng* r);
// util - legacy RandTartArb
unsigned long rng_random_seed(unsigned long offset);

/* ------------------------------------------------
 * Functions that deal wih the default Rng, rng_r0
 * ------------------------------------------------ */

/* 
 * Sets the type of the default generator.
 * Fails if rng_init() has already been called or 
 * type is invalid.
 *
 * type: type of default randon number generator
 * 
 * return: 0 if operation succeeds, 1 otherwise.
*/
int rng_set_type(RngType type);

/* allocates default rng */
void rng_init();
#define rng_set_seed(...) rng_r_set_seed(rng_r0,__VA_ARGS__)
#define rng_next() rng_r_next(rng_r0)
#define rng_rand() rng_r_rand(rng_r0)
#define rng_free() rng_r_free(rng_r0)

#endif
