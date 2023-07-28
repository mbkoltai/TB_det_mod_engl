/*
  File: test_slist.c
  Author: Igor Siveroni
 */

#include <stdio.h>

#include "testing.h"

#include "slist.h"

void setUp(void)
{
}

void tearDown(void)
{
}

void test_slist_one() {
  slist l = slist_new();
  double t;
  int r;
  TEST_ASSERT_EQUAL(0,slist_count(l));
  
  slist_add(l,10,12.50);
  slist_add(l,20,7.5);
  slist_add(l,30,23.5);
  slist_print(l);
  r = slist_remove(l,20,&t);
  TEST_ASSERT_EQUAL(1,r);
 
  slist_print(l);

  slist_clear(l);
  slist_print(l);

  slist_free(&l);

  TEST_ASSERT(l == NULL);
  
  TEST_PASS();
}


int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_slist_one);
  return UNITY_END();
}

