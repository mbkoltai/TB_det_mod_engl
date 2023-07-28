/*
  File: test_misc.c
  Author: Igor Siveroni
  Used to check some C functionality
 */

#include <stdio.h>

#include "testing.h"
#include "../log.h"


void setUp(void)
{
}

void tearDown(void)
{
}

void test_one() {
  int x[4][5][6];
  int count;
  
  log_info("Testing static arrays");
  count = 0;
  for(int i=0; i < 4; i++)
    for(int j=0; j < 5; j++)
      for(int k=0; k < 6; k++) {
	count++;
	x[i][j][k] = count;
      }

  int* p = (int*)x;
  for(int i=0; i < 10; i++, p++)
    log_info("%d",*p);
  log_info("-------");
  
  log_info("new %d %d",((x[0])[1])[2], x[0][1][2]);

  size_t sx = sizeof(x);
  log_info(" sizeofx = %lu prod = %lu", sx, sizeof(int)*4*5*6);
	
  
  TEST_PASS();
}


int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_one);
  return UNITY_END();
}

