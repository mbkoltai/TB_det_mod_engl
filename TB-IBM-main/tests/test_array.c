/*
* File: test_events.c
*  Author: Igor Siveroni
*
* Tests dynamically allocated arrays.
* Data structure: Array_T, where T = { i, d, f}
*/

#include <stdio.h>

#include "../array.h"

#include "testing.h"


/* Run before each test */
void setUp(void)
{

}

void tearDown(void)
{

}

/*
  Testing: unit cases
 */

/*
 * Tests scheduling: basic error checking
 */
void test_array_double() {
  int N1 = 2, N2 = 3, N3 = 5, N4 = 4;
  int dim[5] = { N1, N2, N3, N4 };
  int i,j,k,l,m;
  double value;

  Array_d* a1  = array_d_new(dim+3, 1);

  double* data = a1->data;
  for(i = 0; i < N4; i++)
    data[i] = i+1;
  double* p = (double*)a1->array;
  for(i=0, value=1.0; i < N4; i++, value++) {
    TEST_ASSERT_EQUAL_DOUBLE(value, p[i]);
    //printf("%d,%d = %f\n",i,j,p[i]);
  }
  array_d_free(a1);

  Array_d* a2  = array_d_new(dim+2, 2);

  data = a2->data;
  for(i = 0; i < N3*N4; i++)
    data[i] = i+1;
  double** p2 = (double**)a2->array;
  value = 1.0;
  for(i=0; i < N3; i++)
    for(j=0; j < N4; j++) {
      TEST_ASSERT_EQUAL_DOUBLE(value, p2[i][j]);
      value++;
      //printf("%d,%d = %f\n",i,j,p2[i][j]);
    }
  array_d_free(a2);
  
  Array_d* a3 = array_d_new(dim+1,3);
  data = a3->data;
  for(i = 0; i < N2*N3*N4; i++)
    data[i] = i+1;
  double*** p3 = (double***)a3->array;
  value = 1.0;
  for(i=0; i < N2; i++)
    for(j=0; j < N3; j++)
      for(k=0; k < N4; k++) {
	TEST_ASSERT_EQUAL_DOUBLE(value, p3[i][j][k]);
	value++;	
	//printf("%d,%d,%d = %f\n",i,j,k,p3[i][j][k]);
      }
  array_d_free(a3);

  Array_d* a4 = array_d_new(dim, 4); 
  data = a4->data;
  for(i = 0; i < N1*N2*N3*N4; i++)
    data[i] = i+1;
  double**** p4 = (double****)a4->array;
  value = 1.0;
  for(i=0; i < N1; i++)
    for(j=0; j < N2; j++)
      for(k=0; k < N3; k++)
	for(l=0; l < N4; l++) {
	  TEST_ASSERT_EQUAL_DOUBLE(value, p4[i][j][k][l]);
	  value++;
	  //printf("%d,%d,%d,%d = %f\n", i, j, k, l, p4[i][j][k][l]);
	}
  array_d_free(a4);
  

  // TEST_PASS();
}

/*
 * Tests float multidimansional arrays
 */
void test_array_float() {
  int N1 = 2, N2 = 3, N3 = 5, N4 = 4;
  int dim[5] = { N1, N2, N3, N4 };
  int i,j,k,l,m;
  float value, *data;

  
  Array_f* a4 = array_f_new(dim, 4); 
  data = a4->data;
  for(i = 0; i < N1*N2*N3*N4; i++)
    data[i] = i+1;
  float**** p4 = (float****)a4->array;
  value = 1.0;
  for(i=0; i < N1; i++)
    for(j=0; j < N2; j++)
      for(k=0; k < N3; k++)
	for(l=0; l < N4; l++) {
	  TEST_ASSERT_EQUAL_DOUBLE(value, p4[i][j][k][l]);
	  value++;
	  //printf("%d,%d,%d,%d = %f\n", i, j, k, l, p4[i][j][k][l]);
	}
  array_f_free(a4);

  // TEST_ASSERT_EQUAL_DOUBLE(current, t_start);

  // TEST_ASSERT(n == e.indiv_id);


}



int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_array_double);
  RUN_TEST(test_array_float);
  return UNITY_END();
}


