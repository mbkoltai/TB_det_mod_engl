/*
  File: test_dist.c
  Author: Igor Siveroni
 */

#include <stdio.h>
#include "testing.h"

#include "../rng.h"
#include "../dist.h"

void setUp(void)
{
}

void tearDown(void)
{
}

void test_uniform_one() {
  double d;
  Rng* r1 = rng_r_new(RNG_LCG);
  Rng* r2 = rng_r_new(RNG_LCG);
  // 0 is al
  rng_r_set_seed(r1,0);
  rng_r_set_seed(r2,0);
  printf("Comparing uniform wih rng_rand / seed = 0 -----\n");
  for(int i=0; i<10; i++) {
    d = dist_r_uniform(r1);
    //printf("%f\n", d);
    TEST_ASSERT_EQUAL_DOUBLE(d, rng_r_rand(r2));
  }
  printf("...passed\n");

  rng_r_free(r1);
  rng_r_free(r2);

   
  //TEST_PASS();
}

void test_xxx() {
  TEST_PASS();
}


int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_uniform_one);
  // RUN_TEST(test_rng_two);
  return UNITY_END();
}

