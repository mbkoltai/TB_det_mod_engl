/*
  File: test_rng.c
  Author: Igor Siveroni
 */

#include <stdio.h>
#include "testing.h"

#include "testutil.h"  // rand.c related
#include "../rng.h"

void setUp(void)
{
}

void tearDown(void)
{
}

void test_rng_basic() {
  double d;
  Rng* r = rng_r_new(RNG_LCG);
  TEST_ASSERT(r != NULL);
  rng_r_free(r);
  r=NULL;
  r = rng_r_new(10);
  TEST_ASSERT(r == NULL);
  r = rng_r_new(RNG_MT);
  TEST_ASSERT(r != NULL);
  rng_r_free(r);
  r=NULL;
}

void test_rng_lcg() {
  double d;
  Rng* r = rng_r_new(RNG_LCG);
  RandStart(0);
  rng_r_set_seed(r,0);
  printf("Comparing generators / seed = 0 -----\n");
  for(int i=0; i<10; i++) {
    d = Rand();
    //printf("%f\n", d);
    TEST_ASSERT_EQUAL_DOUBLE(d, rng_r_rand(r));
  }
  printf("...passed\n");
  RandStart(117);
  rng_r_set_seed(r,117);
  printf("Comparing generators / seed = 117 -----\n");
  for(int i=0; i<10; i++) {
    d = Rand();
    //printf("%f\n", d);
    TEST_ASSERT_EQUAL_DOUBLE(d, rng_r_rand(r));
  }
  printf("...passed\n");
  rng_r_free(r);
  r = NULL;
  //TEST_PASS();
}

void test_rng_lcg_default() {
  printf("--- Testing default generator ---\n");
  double d;
  // can't catch segmentation fault - check for non NULL rng 
  // rng0_set_seed(0);
  int e = rng_set_type(10);
  TEST_ASSERT(e != 0);
  rng_set_type(RNG_LCG);
  rng_init();
  Rng* r = rng_r_new(RNG_LCG);    
  rng_r_set_seed(r,0);
  rng_set_seed(0);
  for(int i=0; i<10; i++) {
    d = rng_rand();
    //printf("%f %f\n",rng_uniform0(),rng_uniform(r));
    TEST_ASSERT_EQUAL_DOUBLE(d, rng_r_rand(r));
  }
  printf("... passed\n");
  rng_r_free(r);
  r = NULL;
  rng_free();
  //TEST_PASS();
}

/*
  Taken from:
  rng_test (gsl_rng_mt19937_1999, 4357, 1000, 1030650439);
*/
void test_rng_mt() {
  unsigned long int seed = 4357;
  unsigned int n = 1000;
  unsigned long int result = 1030650439;
  unsigned int i;
  unsigned long int k = 0;
  
  Rng* r = rng_r_new(RNG_MT);
  TEST_ASSERT(r != NULL);

  rng_r_set_seed(r,seed);
  for (i = 0; i < n; i++) {
    k = rng_r_next (r);
  }

  TEST_ASSERT_EQUAL(k,result);
  
  rng_r_free(r);
}

int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_rng_basic);  
  RUN_TEST(test_rng_lcg);
  RUN_TEST(test_rng_lcg_default);
  RUN_TEST(test_rng_mt);
  return UNITY_END();
}

