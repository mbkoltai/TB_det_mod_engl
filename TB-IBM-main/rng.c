#include "rng.h"

#include <stdio.h>
#include <time.h>

static unsigned long default_seed = 0;
static RngType default_type = RNG_LCG;

Rng* rng_r0 = NULL;

/* 
 ***** Linear Congruential Generator ******* 
*/
#define LCG_A 19513957
#define LCG_C 907633385
#define LCG_M 0xffffffff  // 2**32 - 1 =  4294967296 - 1

typedef struct
  {
    unsigned long seed;
  }
LcgState;

static void
lcg_set_seed (void *vstate, unsigned long int s)
{
  LcgState *state = (LcgState *) vstate;
  state->seed = s;

}

static inline unsigned long
lcg_next (void *vstate) {
  LcgState *state = (LcgState *) vstate;
  state->seed = (state->seed * LCG_A + LCG_C) & LCG_M;
  return state->seed;
}

static double
lcg_rand (void * vstate)
{
  return (double) lcg_next (vstate) / 4294967296.0 ;
}

static const RngInfo lcg_info =
  { "LCG",    /* name */
   sizeof (LcgState),
   &lcg_set_seed,
   &lcg_next,
   &lcg_rand
};

static const RngInfo *p_lcg_info = &lcg_info;

/* 
 ***** MT: Mersenne Twister ******* 
*/

#define N 624   /* Period parameters */
#define M 397

/* most significant w-r bits */
static const unsigned long UPPER_MASK = 0x80000000UL;   

/* least significant r bits */
static const unsigned long LOWER_MASK = 0x7fffffffUL; 

typedef struct
  {
    unsigned long mt[N];
    int mti;
  }
MtState;

static void
mt_set_seed_1999 (void *vstate, unsigned long int s)
{

  MtState *state = (MtState *) vstate;
  int i;

  if (s == 0)
    s = 4357;   /* the default seed is 4357 */

  /* This is the October 1999 version of the seeding procedure. It
     was updated by the original developers to avoid the periodicity
     in the simple congruence originally used.

     Note that an ANSI-C unsigned long integer arithmetic is
     automatically modulo 2^32 (or a higher power of two), so we can
     safely ignore overflow. */

#define LCG(x) ((69069 * x) + 1) &0xffffffffUL

  for (i = 0; i < N; i++)
    {
      state->mt[i] = s & 0xffff0000UL;
      s = LCG(s);
      state->mt[i] |= (s &0xffff0000UL) >> 16;
      s = LCG(s);
    }

  state->mti = i;

}

static inline unsigned long
mt_next (void *vstate) {
  MtState *state = (MtState *) vstate;

  unsigned long k ;
  unsigned long int *const mt = state->mt;

#define MAGIC(y) (((y)&0x1) ? 0x9908b0dfUL : 0)

  if (state->mti >= N) {   /* generate N words at one time */
    int kk;
    for (kk = 0; kk < N - M; kk++) {
      unsigned long y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
      mt[kk] = mt[kk + M] ^ (y >> 1) ^ MAGIC(y);
    }
    for (; kk < N - 1; kk++) {
      unsigned long y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
      mt[kk] = mt[kk + (M - N)] ^ (y >> 1) ^ MAGIC(y);
    }
    
    {
      unsigned long y = (mt[N - 1] & UPPER_MASK) | (mt[0] & LOWER_MASK);
      mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ MAGIC(y);
    }
    
    state->mti = 0;
  }

  /* Tempering */
  
  k = mt[state->mti];
  k ^= (k >> 11);
  k ^= (k << 7) & 0x9d2c5680UL;
  k ^= (k << 15) & 0xefc60000UL;
  k ^= (k >> 18);

  state->mti++;

  return k;    
}

static double
mt_rand (void * vstate)
{
  return mt_next (vstate) / 4294967296.0 ;
}

static const RngInfo mt_info =
  { "MT",    /* name */
    // 0xffffffffUL,                  /* RAND_MAX  */
    // 0,                             /* RAND_MIN  */ 
   sizeof (MtState),
   &mt_set_seed_1999,
   &mt_next,
   &mt_rand
};

static const RngInfo *p_mt_info = &mt_info;


/* **** Top-level interface implementation **** */

Rng *
rng_r_new(RngType type) {  
  Rng* r = (Rng *) malloc (sizeof (Rng));
  if (r == 0) {
    fprintf(stderr,"Failed to allocate space for rng struct\n");
    return r; //
  }
  switch(type) {
  case RNG_LCG:
    r->info = p_lcg_info;
    break;
  case RNG_MT:
    r->info = p_mt_info;
    break;    
  default:
    fprintf(stderr,"Unknown/Not-implemented Rng type: %d\n",type);
    return NULL;
  }  
  const RngInfo* info = r->info;
  r->state = malloc (info->size);
  if (r->state == 0) {
    free(r);
    fprintf(stderr,"Failed to allocate space for rng state\n");
    return 0;
  }
  rng_r_set_seed(r, default_seed);  /* seed the generator */  
  return r;
}

// r is set to null
void
rng_r_free(Rng* r) {
  if (r == NULL) return;
  free(r->state);
  free(r);
}

void
rng_r_set_seed(Rng* r, unsigned long seed) {
  (r->info->set_seed)(r->state, seed);
}

unsigned long int
rng_r_next(Rng* r) {
  return (r->info->next)(r->state);
}

double rng_r_rand(Rng* r) {
  return (r->info->rand)(r->state);
}

int
rng_set_type(RngType type) {
  if (rng_r0 != NULL) return 1;
  switch(type) {
  case RNG_LCG: break;
  case RNG_MT: break;
  default: return 1;
  }
  default_type = type;
  return 0;
}

//  Default rng
void rng_init() {
  rng_r0 = rng_r_new(default_type);
}


/*----------------------------------------------------------------------------*
REVERSE ORDER OF BITS

To convert slightly different times to largely different values, this function
reverses the order of bits in an integer.  Values of at least 32 bits are
assumed.

ENTRY: 'k' contains a value to be reversed.

EXIT:  'reverse' contains the value on entry with the low 32 bits in the
         opposite order. That is, bit 0 becomes bit 31, bit 1 becomes bit 30,
         and so forth.
*/

static unsigned long reverse(unsigned long k)
{
  int n;
  unsigned long h;

  for (h = n = 0; n < 32; n++)
  {
    h = (h << 1) + (k & 1);
    k >>= 1;
  }
  return (h);
}


unsigned long rng_random_seed(unsigned long offset)
{
  static unsigned long base = 1234567;

  base = base * 5 + 1;
  return base + offset + reverse(time((time_t *)0));
}
