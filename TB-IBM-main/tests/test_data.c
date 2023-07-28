/*
  File: test_data.c
  Author: Igor Siveroni
 */

#include <stdio.h>
#include "testing.h"

#include "../data.h"

void setUp(void)
{
}

void tearDown(void)
{
}

void test_one() {
  TEST_PASS();
}

void test_two() {
  TEST_PASS();
}


int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_one);
  // RUN_TEST(test_rng_two);
  return UNITY_END();
}

