/*
  File: test_scheduler.c
  Author: Igor Siveroni
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>

// #include "../common.h"
#include "../schedule.h"

#include "testing.h"

/*
  Helper Functions
 */

int calc_bin(Time te, Time Qt0, int Qn, int Qw) {
  //Time Qt0 = get_Qt0();
  //int Qn = get_Qn();
  //Time Qw = get_Qw();
  Time tr = (te - Qt0) / Qw;
  tr -= (int)tr; //Convert the time to a bin number
  return tr * Qn;
}

/* 
   Testing general
 */

// need to initialize A because it's declared as extern in common.h
// struct Indiv *A = NULL;  -- not anymore
int PEMPTY = -1;
int sizeW = 20;  // window size
int indiv = 10000;
int NPSEUDO = 5;

/* Run before each test */
void setUp(void)
{
  static bool first = 1;
  int sizeA = indiv + NPSEUDO;
  sch_allocate(sizeA, sizeA, sizeW);
}

void tearDown(void)
{
  sch_free();
}

/*
  Testing: unit cases
 */

void test_scheduler_one() {
  int sizeA = indiv + NPSEUDO;
  
  /*
  Time Qt0 = get_Qt0();
  Time Qt1 = get_Qt1();
  int TW = get_TW(); 
  TEST_ASSERT_EQUAL_DOUBLE(0.0, Qt0);
  TEST_ASSERT_EQUAL_DOUBLE(TW, Qt1); 
  */
  
  Time t0, t1, t;
  t0 = 2011;
  t1 = 2060;
  sch_set_start_time(t0);

  int TW = sizeW;
  Time Qt0 = t0;
  Time Qt1 = t0 + sizeW;
  int Qn = sizeA;
  Time Qw = sizeW;
  
  // t=t0 should be at the middle of the first bin => Qt0 = t0 - (Qw/Qn)/2
  //TEST_ASSERT_EQUAL_DOUBLE(t0 -  (Qw/Qn)/2.0 , Qt0);
  //TEST_ASSERT_EQUAL_DOUBLE(Qt0+TW, Qt1);

  t = sch_get_current_time();
  TEST_ASSERT_EQUAL_DOUBLE(t0, t);
  
  Time delta_t = Qw/Qn; // bin size
  Time t5_0 = Qt0 + 5*(delta_t);
  
  
  // Can't schedule events prior to current time (t0 in this case)
  TEST_EXIT(sch_schedule_event(5, t0 - 0.1));

  sch_schedule_event(15, t5_0 + 5*delta_t);
  TEST_EXIT(sch_schedule_event(15, t5_0)); // repeated event  
  sch_schedule_event(10, t5_0 + - 2*delta_t);
  sch_schedule_event(11, t5_0);
  sch_schedule_event(12, t5_0 + 0.1*delta_t);
  sch_schedule_event(13, t5_0 + 0.3*delta_t);
  sch_schedule_event(14, t5_0 + 3*delta_t);

  Time last_time = sch_get_current_time(); 
  int next_event = sch_next_event();
  while (next_event > 0) {
    t = sch_get_current_time();      
    TEST_ASSERT(t >= last_time);
    // printf("event = %d\n", next_event);
    last_time = sch_get_current_time();
    next_event = sch_next_event();
  }

  t = sch_get_current_time();   
  TEST_ASSERT_EQUAL_DOUBLE(last_time,t);
  next_event = sch_next_event();
  sch_get_current_time(); 
  TEST_ASSERT_EQUAL(0,next_event);
  TEST_ASSERT_EQUAL_DOUBLE(last_time,t);
  
}


void test_scheduler_random_args(int num_events,int t0, int t1) {
  //TEST_IGNORE_MESSAGE("...come back");
  // this is testing the test arguments, not the code
  //TEST_ASSERT(num_events <= (PN-1));
  //TEST_ASSERT(num_events > 1);

  int* events = (int*)malloc(num_events*sizeof(int));
  int* scheduled_events = (int*)malloc(num_events*sizeof(int));
  Time* times = (Time*)malloc(num_events*sizeof(Time));
  Time* scheduled_times = (Time*)malloc(num_events*sizeof(Time));
  Time t;
    
  int i;
  double u;
  for(i=0; i < num_events;i++) {
    u = (double)rand() / ((double)RAND_MAX + 1);
    events[i] = i+1;  // note event id format
    times[i] = t0 + (t1-t0)*u;
  }

  // todo: add sorting for later comparison
  
  for(i=0; i<num_events;i++) {
    sch_schedule_event(events[i], times[i]);
    TEST_ASSERT_EQUAL_DOUBLE(times[i], sch_get_event_time(events[i])); // this is too low level
    // removed - P is not public
    //TEST_ASSERT(PEMPTY != P[events[i]]);
  }
  int next_event = sch_next_event();
  i = 0;
  while (next_event > 0) {
    scheduled_events[i] = next_event;
    t = sch_get_current_time();  
    TEST_ASSERT_EQUAL_DOUBLE(t,times[next_event-1]);
    scheduled_times[i] = sch_get_current_time();  
    i++;
    next_event = sch_next_event();
  }
  TEST_ASSERT_EQUAL(i,num_events);
  TEST_ASSERT_EQUAL_DOUBLE(scheduled_times[0], times[scheduled_events[0]-1]);
  for(i=1; i < num_events; i++) {
    // test events are dispatched in ascending time order
    TEST_ASSERT(scheduled_times[i] >= scheduled_events[i-1]);
    // times must match original event time
    TEST_ASSERT_EQUAL_DOUBLE(scheduled_times[i], times[scheduled_events[i]-1]);
  }


}

void test_scheduler_random1() {
  test_scheduler_random_args(10,2010,2030);
}

void test_scheduler_cancel() {

}


int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_scheduler_one);
  RUN_TEST(test_scheduler_random1);
  return UNITY_END();
}


