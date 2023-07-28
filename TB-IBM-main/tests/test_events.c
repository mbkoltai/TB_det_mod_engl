/*
* File: test_events.c
*  Author: Igor Siveroni
*
* Note: Times now use date type Type but tests assume they are double's.
*/

#include <stdio.h>

// #include "../common.h"
#include "../events_scheduler.h"

#include "testing.h"

int sizeW;  // window size
int num_indiv, num_bins;
short num_etypes;

/* Run before each test */
void setUp(void)
{
  // default values
  num_indiv = num_bins = 100; 
  num_etypes = 10; // number of event types
  sizeW = 20;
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
void test_scheduler_zero() {
  bool is_scheduled;
  ScheduledEvent e;
  int n;
  Time t_start = 2011.0;


  events_allocate(num_indiv, num_etypes, num_bins, sizeW, t_start);

  events_schedule(1,0,2012.0);
  TEST_EXIT(events_schedule(0, 0, 2013.0));
  TEST_EXIT(events_schedule(num_indiv, 1, 2012.3));
  events_schedule(2,1,2012.5);
  TEST_EXIT(events_schedule(2, 10, 2013.0));
  events_schedule(2, 9, 2013.0);
  TEST_EXIT(events_schedule(1, 5, 2010.0));

  events_reallocate(num_indiv+10);
  events_schedule(num_indiv,7,2012.3);

  n = events_next(&e);
  TEST_ASSERT(e.indiv_id==1 && e.event_type==0);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2012.0);
  n = events_next(&e);
  TEST_ASSERT(e.indiv_id==100 && e.event_type==7);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2012.3);
  
  events_cancel_all(2);
  n = events_next(&e);
  TEST_ASSERT(n == 0);
  //while (n > 0) {
  //  printf("next: %d %d %f\n",e.indiv_id,e.event_type, e.event_time);
  //  n = events_next(&e);
  //}
  events_free();
}

/*
 * Tests scheduling only for a single individual
 */
void test_scheduler_one() {
  bool is_scheduled;
  ScheduledEvent e;
  int n;
  Time t_start = 2011.0;

  events_allocate(num_indiv, num_etypes, num_bins, sizeW, t_start);
  //events_allocate(sizeA, 10, sizeA, sizeW, t_start, t_end);

  double t0 = events_get_current_time();
  //printf("current time = %f\n",events_get_current_time());

  TEST_ASSERT_EQUAL_DOUBLE(t0, t_start);

  // schedule and dispatch -  same individual
  events_schedule(1,0,2012.0);
  events_schedule(1,3,2011.5);
  events_schedule(1,5,2014.0);

  is_scheduled = events_is_scheduled(1,3);
  TEST_ASSERT(is_scheduled);
  is_scheduled = events_is_scheduled(1,2);
  TEST_ASSERT(!is_scheduled);
  is_scheduled = events_is_scheduled(7,1);
  TEST_ASSERT(!is_scheduled);  
  
  n =events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 3);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2011.5);
  is_scheduled = events_is_scheduled(1,3);
  TEST_ASSERT(!is_scheduled);  
  n = events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 0);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2012.0);  
  n = events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 5);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2014.0);
  n = events_next(&e);
  TEST_ASSERT(n == 0);

  events_free();

  // TEST_PASS();
}

// test event_schedule - event_next - event-schedule


/*
 * Tests scheduling and cancelling all events for a single individual
 */
void test_scheduler_two() {
  ScheduledEvent e;
  int n;
  Time current;
  Time t_start = 2011.0;
  Time t_end = 2060.0;

  events_allocate(num_indiv, num_etypes, num_bins, sizeW, t_start);
  //events_allocate(sizeA, 10, sizeA, sizeW, t_start, t_end);

  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, t_start);

  events_schedule(1,0,2011.2);
  events_cancel_all(1);
  n = events_next(&e);
  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, t_start); 

  events_schedule(1,0,2011.2);
  n = events_next(&e);
  TEST_ASSERT(n == e.indiv_id && n == 1);  
  events_cancel_all(1);
  n = events_next(&e);
  TEST_ASSERT(n == 0);
  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, 2011.2); 
  
  events_schedule(1,0,2012.0);
  events_schedule(1,3,2011.5);
  events_schedule(1,5,2014.0);

  n =events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 3);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2011.5);

  events_cancel_all(1);
  
  n = events_next(&e);

  TEST_ASSERT(n == 0);

  events_free();

  // TEST_PASS();
}

/*
 * Tests scheduling and cancelling single events for a single individual
 */
void test_scheduler_three() {
  ScheduledEvent e;
  int n,num_cancelled;
  Time current;
  Time t_start = 2011.0;
  Time t_end = 2060.0;
  bool is_scheduled;

  events_allocate(num_indiv, num_etypes, num_bins, sizeW, t_start);
  //events_allocate(sizeA, 10, sizeA, sizeW, t_start, t_end);

  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, t_start);

  events_schedule(1,0,2011.2);
  num_cancelled = events_cancel(2,0);
  TEST_ASSERT(num_cancelled == 0);
  num_cancelled = events_cancel(1,1);
  TEST_ASSERT(num_cancelled == 0);
  num_cancelled = events_cancel(1,0);
  TEST_ASSERT(num_cancelled == 1);

  n = events_next(&e);
  TEST_ASSERT(n == 0);

  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, t_start);

  events_schedule(1,0,2012.0);
  events_schedule(1,3,2011.5);
  events_schedule(1,5,2014.0);
  is_scheduled = events_is_scheduled(1,3);
  TEST_ASSERT(is_scheduled);  
  num_cancelled = events_cancel(1,3);
  TEST_ASSERT(num_cancelled == 1);
  is_scheduled = events_is_scheduled(1,3);
  TEST_ASSERT(!is_scheduled);

  n =events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 0);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2012.0);
  
  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, 2012.0);

  n =events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 5);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2014.0);

  n = events_next(&e);

  TEST_ASSERT(n == 0);
  
  
  events_free();

  // TEST_PASS();
}


/*
 * Tests scheduling and cancelling lists of events for a single individual
 */
void test_scheduler_four() {
  ScheduledEvent e;
  int n, num_cancelled, num_scheduled;
  Time current;
  Time t_start = 2011.0;
  bool is_scheduled;
  short event_types[10];
  short event_types_cancel[10];
  Time event_times[10];
  

  events_allocate(num_indiv, num_etypes, num_bins, sizeW, t_start);
  //  events_allocate(sizeA, 10, sizeA, sizeW, t_start, t_end);

  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, t_start);

  event_types[0] = 3; event_times[0] = 2012.0;
  event_types[1] = 5; event_times[1] = 2011.0;
  event_types[2] = 7; event_times[2] = 2014.5;

  n= events_schedule_list(1, 3, event_types, event_times);

  TEST_ASSERT(n==3);
      
  TEST_ASSERT(events_is_scheduled(1,3));
  TEST_ASSERT( events_is_scheduled(1,5) );
  TEST_ASSERT( events_is_scheduled(1,7)  );

  n = events_next(&e);
  TEST_ASSERT(e.event_type == 5);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2011.0);  
  n = events_next(&e);
  TEST_ASSERT(e.event_type == 3);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2012.0);
  n = events_next(&e);
  TEST_ASSERT(e.event_type == 7);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2014.5);
  n = events_next(&e);
  TEST_ASSERT(e.indiv_id == 0);
  TEST_ASSERT(n == 0);

  events_cancel_all(1);

  event_types[0] = 3; event_times[0] = 2022.0;
  event_types[1] = 5; event_times[1] = 2021.0;
  event_types[2] = 9; event_times[2] = 2024.5;
  event_types[3] = 7; event_times[3] = 2023.5;

  n = events_schedule_list(1, 4, event_types, event_times);

  event_types_cancel[0] = 5; event_types_cancel[1] = 9;

  events_cancel_list(1, 2, event_types_cancel);

  n = events_next(&e);
  TEST_ASSERT(e.event_type == 3);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2022.0);  
  n = events_next(&e);
  TEST_ASSERT(e.event_type == 7);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2023.5);
  n = events_next(&e);
  TEST_ASSERT(e.indiv_id == 0);
  TEST_ASSERT(n == 0);

  event_types[0] = 3; event_times[0] = 2032.0;
  event_types[1] = 5; event_times[1] = 2031.0;
  event_types[2] = 9; event_times[2] = 2034.5;
  event_types[3] = 7; event_times[3] = 2033.5;
  
  n = events_schedule_list(1, 4, event_types, event_times);

  event_types_cancel[0] = 3; event_types_cancel[1] = 7; 

  events_cancel_list(1, 2, event_types_cancel);

  n = events_next(&e);
  TEST_ASSERT(e.event_type == 5);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2031.0);  
  n = events_next(&e);
  TEST_ASSERT(e.event_type == 9);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2034.5);
  n = events_next(&e);
  TEST_ASSERT(e.indiv_id == 0);
  TEST_ASSERT(n == 0);
 
  

  /*
  num_cancelled = events_cancel(1,3);
  TEST_ASSERT(num_cancelled == 1);
  is_scheduled = events_is_scheduled(1,3);
  TEST_ASSERT(!is_scheduled);

  events_schedule(1,0,2011.2);
  num_cancelled = events_cancel(2,0);
  TEST_ASSERT(num_cancelled == 0);
  num_cancelled = events_cancel(1,1);
  TEST_ASSERT(num_cancelled == 0);
  num_cancelled = events_cancel(1,0);
  TEST_ASSERT(num_cancelled == 1);

  n = events_next(&e);
  TEST_ASSERT(n == 0);

  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, t_start);


  n =events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 0);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2012.0);
  
  current = events_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(current, 2012.0);

  n =events_next(&e);
  TEST_ASSERT(n == e.indiv_id);
  TEST_ASSERT(e.indiv_id == 1);
  TEST_ASSERT(e.event_type == 5);
  TEST_ASSERT_EQUAL_DOUBLE(e.event_time, 2014.0);

  n = events_next(&e);

  TEST_ASSERT(n == 0);
  
  */  

  events_free();


}

int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_scheduler_zero);
  RUN_TEST(test_scheduler_one);
  RUN_TEST(test_scheduler_two);
  RUN_TEST(test_scheduler_three);
  RUN_TEST(test_scheduler_four);
  return UNITY_END();
}


