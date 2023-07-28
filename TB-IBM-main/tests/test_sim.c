/*
  File: test_sim.c
  Author: Igor Siveroni
 */

#include <stdio.h>
#include "testing.h"

#include "../simulated_individuals.h"

void setUp(void)
{
}

void tearDown(void)
{
  sim_free();
}

/*
  One group
 */
void test_one() {
  int num_pseudo  = 1;
  int num_errors;
  int counter, rob, eth, sex;
  Individual* indiv;
  int increment = 5;
  
  sim_init(20,num_pseudo+1);
  
  num_errors = sim_check_lists();
  TEST_ASSERT_EQUAL(num_errors, 0);
  
  rob = 0; eth = 0; sex = 0;
  for(counter = 0; counter < 3; counter++) {
    indiv =  sim_next_individual(rob,eth,sex);
    num_errors = sim_check_lists();
    TEST_ASSERT_EQUAL(num_errors,0);
  }

  TEST_ASSERT_EQUAL(sim_num_active(rob,eth,sex), 3);

  rob = 1; eth = 2; sex = 1;
  for(counter = 0; counter < 5; counter++) {
    indiv =  sim_next_individual(rob,eth,sex);
    num_errors = sim_check_lists();
    TEST_ASSERT_EQUAL(num_errors,0);
  }
  // printf("Total %d %d %d = %d\n",rob,eth,sex,sim_num_active(rob,eth,sex));

  indiv = sim_get_individual(10);
  TEST_ASSERT_EQUAL(indiv,NULL);
  

  indiv = sim_get_individual(6);
  TEST_ASSERT(indiv != NULL);
  TEST_ASSERT_EQUAL(indiv->uniqID, 6);

  num_errors = sim_check_active(0, 0, 0);
  TEST_ASSERT_EQUAL(num_errors,0);
  //printf("Num errors %d\n", num_errors);
  
  num_errors = sim_check_active(rob, eth, sex);
  TEST_ASSERT_EQUAL(num_errors,0);
  //printf("Num errors %d\n", num_errors);
  
  // kill
  //printf("---- Kill 4\n");
  indiv = sim_get_individual(4);
  sim_id_death_emigrate(4, MS_DEAD);
  indiv = sim_get_individual(4);
  TEST_ASSERT_EQUAL(indiv->uniqID, 4);
  TEST_ASSERT_EQUAL(indiv->modelStatus, MS_DEAD);

  //printf("---- Kill 5\n");
  sim_id_death_emigrate(5, MS_DEAD);  
  indiv = sim_get_individual(5);
  TEST_ASSERT_EQUAL(indiv->uniqID, 5);
  TEST_ASSERT_EQUAL(indiv->modelStatus, MS_DEAD);

  //printf("---- Emigrate 9\n");
  sim_id_death_emigrate(9, MS_EMIGRATED);  
  indiv = sim_get_individual(9);
  TEST_ASSERT_EQUAL(indiv->uniqID, 9);
  TEST_ASSERT_EQUAL(indiv->modelStatus, MS_EMIGRATED);  

  num_errors = sim_check_lists();
  TEST_ASSERT_EQUAL(num_errors,0);

  num_errors = sim_check_active(0, 0, 0);
  TEST_ASSERT_EQUAL(num_errors,0);
  //printf("Num errors %d\n", num_errors);

  num_errors = sim_check_non_active(MS_DEAD);
  TEST_ASSERT_EQUAL(num_errors,0);
  //printf("Num errors %d\n", num_errors);
  
}

/*
  Test reallocation
 */
void test_two() {
  int num_pseudo  = 1;
  int id;
  Individual* indiv;
  int increment = 5;
  sim_init(10,num_pseudo+1);
  // 10 allocated, first 2 reserved
  for(id = 2; id < 10; id++) {
    indiv = sim_next_individual(0,0,0);
    TEST_ASSERT(indiv != NULL);
    TEST_ASSERT_EQUAL(indiv->uniqID, id);
  }
  indiv = sim_next_individual(0,0,0);
  TEST_ASSERT_EQUAL(indiv, NULL);

  sim_reallocate(increment);
  indiv = sim_next_individual(0,0,0); id++;
  TEST_ASSERT(indiv != NULL);
  TEST_ASSERT_EQUAL(indiv->uniqID, 10);

  // sim_get_total_instantiated()
  TEST_ASSERT_EQUAL(sim_num_allocated(), 15);
  TEST_ASSERT_EQUAL(sim_num_instantiated(), id);
}

/* iteration */
void test_three() {
  int num_pseudo  = 1;
  int id, n;
  Individual* indiv;
  int iterator5[5];
  int iterator30[30];
  int increment = 20;
  sim_init(50, num_pseudo+1);
  // 50 allocated, first 2 reserved

  for(int i=0; i < 10; i++) {
    indiv  = sim_next_individual(0,1,0);  // 2+3i
    TEST_ASSERT(indiv != NULL);  
    indiv  = sim_next_individual(1,3,1);  // 3+3i
    TEST_ASSERT(indiv != NULL);
    indiv  = sim_next_individual(0,2,0);  // 4+3i
    TEST_ASSERT(indiv != NULL);
  }
  
  TEST_ASSERT_EQUAL(sim_num_active(0,0,0), 0);
  TEST_ASSERT_EQUAL(sim_num_active(0,1,0), 10);
  TEST_ASSERT_EQUAL(sim_num_active(1,3,1), 10);
  TEST_ASSERT_EQUAL(sim_num_active(0,2,0), 10);

  n = sim_get_list_active(0,1,0,iterator5, 5);
  TEST_ASSERT_EQUAL(n, 5);
  id = 2;
  for(int i = 0; i < 5; i++) {
    TEST_ASSERT_EQUAL(iterator5[i], id); id += 3;
  }
  n = sim_get_list_active(0,1,0,iterator30, 20);
  TEST_ASSERT_EQUAL(n, 10);
  id = 2;
  for(int i = 0; i < n; i++) {
    TEST_ASSERT_EQUAL(iterator30[i], id); id += 3;
  }
    
  SimIterator it;
  int x = num_pseudo+1;
  sim_iterator_init(&it);
  for(; !sim_iterator_end(&it); sim_iterator_next(&it)) {
    indiv = sim_iterator_current(&it);
    TEST_ASSERT_EQUAL(indiv->uniqID, x++);
    // printf("id = %d (%d,%d,%d)\n", indiv->uniqID,
    //indiv->rob, indiv->ethnicity, indiv->sex);
  }

}


int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_one);
  RUN_TEST(test_two);
  RUN_TEST(test_three);
  return UNITY_END();
}

