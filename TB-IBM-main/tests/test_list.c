/*
  Author: Igor Siveroni
  Description:
  Unit tests for linked list code extracted from scheduler.c.
  The extracted code has been organised into functions. This code is highly 
  dependent on data structures defined in scheduler.c.
*/

/*
   Review dependencies - new file project structure
 */

#include <stdio.h>

//#include "common.h"
#include "../schedule.c"

#include "testing.h"

/* 
   #include "list.h"
   Defining list functions in this file due to dependency to schedule.c
   which makes the proper use of include impossible
 */
int list_new();
int list_add(int list, int n, dec v);
int list_remove(int head, int n);
int list_length(int head);
void list_print(int head);
void list_error(char *s);
char buffer[80];

/* 
   list.c : function definitions
 */
int list_new() {
    //return PEMPTY;
    return 0;  // 0 is the empty list
}

/*
 P : Array with forward indexes (next pointer)
     P is also used to mark if an event (eid = index) has been scheduled
 T : array where values are stored (times)
 
 list_add(int list, int ele, dec v)
 Adds element to start of the list
 
 head: index to first element of the list. It can be PEMPTY
 */
int list_add(int head, int n, dec v) {
    if (n <= 0 || n >= PN) { 
        sprintf(buffer,"Invalid index %d",n);
        list_error(buffer);
    }
    if (P[n] != PEMPTY) {// to avoid erasing previous value
        sprintf(buffer,"element already used %d",n);
        list_error(buffer);
    }
    T[n] = v;
    P[n] = head;
    return n;
    
}

int list_remove(int head, int n) {
    int j, jp, new_head;
    
    if (head <= 0)  // empty
        return head;
    
    new_head = head;
    for (jp = 0, j = head; j > 0; jp = j, j = P[j]) //Scan the list of pending events
        if (j == n)                                   //in this bin and remove the
        {
            if (jp > 0) {
	      //printf("Middle jp %d j %d\n",jp,j);
	      P[jp] = P[j];
	      new_head = head;
            } else  {
	      //printf("first\n");
	      new_head = P[j];
            }
            P[j] = PEMPTY;
        }
    // not found
    return new_head;
}

int list_length(int head) {
  int l = 0;
  int i;
  for(i=head; i; i=P[i], l++);
  return l;
}

void list_print(int head) {
    int pcur = head;
    printf("List:\n");
    if (pcur < 0 || pcur >= PN) { // 0 is used as empty
      sprintf(buffer,"Invalid index %d",pcur);
      list_error(buffer);
    }
    while (pcur > 0) {
        if (pcur < 0 || pcur >= PN) {
            sprintf(buffer,"Invalid index %d",pcur);
            list_error(buffer);
        }
        printf(" element %d value %f\n",pcur,T[pcur]);
        pcur = P[pcur];
    }
    printf("End of List\n");
}


void list_error(char *s) {
    fprintf(stderr, "Error : %s\n", s);
    exit(-1);
}

/* 
   The testing part
 */

struct Indiv *A=NULL;

/* Run before each test */
void setUp(void)
{
  static bool first = 1;
  if (first) {
    int currentA_Size = indiv + NPSEUDO;
    A = (struct Indiv *) malloc(currentA_Size* sizeof(struct Indiv));
    first = 0;
  }
  sch_init();
}

void tearDown(void)
{
}

void test_list_add_length() {
  int list = list_new();
  
  TEST_ASSERT_EQUAL(0, list_length(list));
  list = list_add(list,1,4.5);
  TEST_ASSERT_EQUAL(1, list_length(list));
  list = list_add(list,1100,10);
  TEST_ASSERT_EQUAL(2, list_length(list));
  list = list_add(list,110,2.5);
  TEST_ASSERT_EQUAL(3, list_length(list));
  list = list_add(list,11,150);
  TEST_ASSERT_EQUAL(4, list_length(list));  
}

void test_list_add_wrong_input() {
  int list = list_new();

  list = list_add(list, 1, 12.0);
  //TEST_MESSAGE("list_add 333: Passed correct input");
  // this line -> list = list_add(list, 1, 14.0);
  // This line should exit()
  // but if uncaught makes the test fail -  but the other unit tests
  // will continue
  
  TEST_EXIT_START
    list = list_add(list, 1, 14.0);
  TEST_EXIT_END

  TEST_EXIT(list = list_add(list, 1, 14.0))

  exception_handled = 1;
  if (setjmp(exception_env)) { //  exception handler
    TEST_MESSAGE("ok - exception caught");
    exception_handled = 0;
  } else {
    list = list_add(list, 1, 14.0);
    TEST_FAIL_MESSAGE("call should've failed\n");
  }

  
}

  

/*
  Testing version of remove that removes entry that matches input
  and returns new list
 */
void test_list_add_remove() {
  int e;
  int list = list_new();
  
  list = list_add(list,1,4.5);
  list = list_add(list,1100,10.0);
  list = list_add(list,110,2.5);
  list = list_add(list,11,150.0);

  TEST_ASSERT_EQUAL(4, list_length(list));
  list = list_remove(list,1);
  TEST_ASSERT_EQUAL(3, list_length(list));
  list = list_remove(list,110);
  TEST_ASSERT_EQUAL(2, list_length(list));
  
}

void test_list_sort() {
  TEST_IGNORE_MESSAGE("Come back...");
}



int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_list_add_length);
  RUN_TEST(test_list_add_wrong_input);
  RUN_TEST(test_list_add_remove);
  RUN_TEST(test_list_sort);  
  return UNITY_END();
}


int old_main (int argc, char *argv[]) {
    
    int currentA_Size = indiv + NPSEUDO;
    A = (struct Indiv *) malloc(currentA_Size* sizeof(struct Indiv));
    
    printf("Testing list management\n");
    
    sch_init();
    
    int list = list_new();
    
    list = list_add(list,1,4.5);
    list = list_add(list,1100,10);
    list = list_add(list,110,2.5);
    list = list_add(list,11,150);
    
    printf("list = %d\n", list);
    list_print(list);
    
    list = sort(P, list, 0);
    
    printf("new list = %d\n", list);
    list_print(list);
    
    return 0;
    
    printf("Removing 1100\n");
    list = list_remove(list,1100);
    list_print(list);
    
    printf("Removing 110\n");
    list = list_remove(list,110);
    list_print(list);
    
    //list = list_add(list,-10,4.5);
    
    list_print(list);
    
    list = sort(P, list, 0);
    
    list_print(list);
}
