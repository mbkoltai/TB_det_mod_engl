/*
  Author: Igor Siveroni
  Description:
  Unit tests for reading of parameters using paramters.h/c.
*/

#include <stdio.h>

#include "../params.h"
#include "testing.h"


/* Run before each test */
void setUp(void)
{

}

void tearDown(void)
{
}

void test_parameters_basic() {

  int x=4,y=5;
  float fx=15,fy;
  bool b=true;
  int a[5];

  prm_set_all_required(true);
  
  prm_add_int_param(&x,"param_x");
  prm_add_float_param(&fx,"float_y");
  prm_add_int_param(&y,"param_y");
  prm_add_bool_param(&b,"flag");
  prm_add_inta_param(a,"a",5);

  prm_print();
  
  prm_read_file("input/params01.txt");

  prm_print();
}





int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_parameters_basic);
  return UNITY_END();
}

