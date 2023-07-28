/*
  Author: Igor Siveroni
  Description:
  Unit tests for reading of parameters using paramters.h/c.
*/

#include <stdio.h>
#include <stdlib.h>

#include "../parameters.h"
#include "testing.h"


/* Run before each test */
void setUp(void)
{

}

void tearDown(void)
{
}

void test_parameters_basic() {
  int status;
  ParameterTable* pt = param_read_file("input/parameters01.txt", true);
  if (pt==NULL) {
    printf("Couldn't open parameter file\n");
    return;
  }
  param_print(pt);

  int x = 500.00;
  status = param_read_i(pt,"x",&x);
  if (status > 0)
    printf("Couldn't read values for x\n");


  int n;
  int j_size = param_size_array(pt, "j");
  int* j_array = (int*)malloc(sizeof(int)*j_size);
  status = param_read_i_array(pt, "j", j_array, j_size, &n);
  if (status > 0) {
    printf("Couldn't read parameter %s\n","j");
  } else {
    printf("Array dimension %d\n", j_size);
    printf("Parameters read %d\n",n);
    for(int j=0; j < n; j++)
      printf("%d ",j_array[j]);
    printf("\n");
  }
  free(j_array);
  
  int array_size = param_size_array(pt, "z");
  double* array = (double*)malloc(sizeof(double)*array_size);
  status = param_read_d_array(pt, "z", array, array_size, &n);
  if (n < 1) {
    printf("Couldn't read parameter %s\n","z");
  } else {
    printf("Array dimension %d\n", array_size);
    printf("Parameters read %d\n", n); 
    for(int j=0; j < array_size; j++)
      printf("%f ",array[j]);
    printf("\n");
  }
  free(array);


  
  
  printf("---- before deallocation\n");
  param_print(pt);  
  param_free(pt);
  pt = NULL;

  
}





int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_parameters_basic);
  return UNITY_END();
}

