#ifndef TESTING_INCLUDED
#define TESTING_INCLUDED

#include "unity.h"
// #include <stdlib.h>
#include <unistd.h>

// Not working - using compiler flags instead
// Another option: use unity_config
//#define UNITY_DOUBLE_PRECISION 1e-12f

//#include "assert.h"
// not needed with my compiler
#include "setjmp.h"

/*
  Code used to catch 'exit()'
  Idea taken from
  https://stackoverflow.com/questions/64190847/how-to-catch-a-call-to-exit-for-unit-testing
 */

int exception_handled=0;
jmp_buf exception_env;

// 'exit' is a weak symbol - we can redefine it to add extra functionalty
void exit(int code) {
  //_exit(code);
  if (exception_handled)
    longjmp(exception_env, 1);
  //assert(0);
  TEST_FAIL_MESSAGE("exit(c) exception not handled ... leaving test");
  _exit(code);
}


#define TEST_EXIT_START exception_handled = 1; \
  if (setjmp(exception_env)) { \
    TEST_MESSAGE("ok - exception caught"); \
    exception_handled = 0; \
  } else {

#define TEST_EXIT_END  TEST_FAIL_MESSAGE("call should've failed\n"); }

#define TEST_EXIT(e) exception_handled = 1;	\
  if (setjmp(exception_env)) { \
    TEST_MESSAGE("ok - exception caught"); \
    exception_handled = 0; \
  } else { \
    (e);					  \
    TEST_FAIL_MESSAGE("call should've failed\n"); \
  }

#endif
