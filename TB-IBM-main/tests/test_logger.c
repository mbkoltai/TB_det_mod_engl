/*
  File: test_logger.c
  Author: Igor Siveroni
 */

#include <stdio.h>
#include <string.h>
#include "testing.h"

#include "testutil.h"
#include "../log.h"

void setUp(void)
{
}

void tearDown(void)
{
}

// Logger creation and basic logging
void test_logger_one() {
  char * line = NULL;
  size_t len = 0;
  ssize_t read;
  // NULL filename, logger logs to stderr
  Logger* logger1 = logger_new("Test1",0,LOG_WARNING);

  TEST_ASSERT(logger1 != NULL);
  TEST_ASSERT(strcmp("Test1",logger1->name) == 0);
  TEST_ASSERT(logger1->filename == NULL);
  TEST_ASSERT(logger1->fp == stderr);

  logger_log_info(logger1,"logger1:line1\n");

  logger_free(logger1);
  logger1 = NULL;
  
  Logger* logger2 = logger_new("Test2","log_test.txt",LOG_INFO);

  TEST_ASSERT(logger2 != NULL);

  logger_log_info(logger2,"logger2:line1\n");
  logger_log_info(logger2,"logger2:line2 %d\n",15);
  logger_log_info(logger2,"logger2:line3 %s %d\n","integer",51);
  logger_free(logger2);

  // file must exist
  FILE* fp = fopen("log_test.txt","r");
  TEST_ASSERT(fp != NULL);
  read = getline(&line, &len, fp);
  line[strlen(line)-1] = '\0';
  TEST_ASSERT(strcmp("logger2:line1",line)==0);
  read = getline(&line, &len, fp);
  read = getline(&line, &len, fp);
  read = getline(&line, &len, fp);
  TEST_ASSERT(read == -1);
  //while ((read = getline(&line, &len, fp)) != -1) {
  //  printf("Retrieved line of length %zu:\n", read);
  //  printf("%s", line);
  //}
  // inspect each line
  fclose(fp);
  if (line)
    free(line);
  // delate file
  
  //TEST_ASSERT(r == NULL);    
  //TEST_PASS();
}

void test_logger_two() {

  //TEST_ASSERT(r == NULL);    
  //TEST_PASS();
}


int main (void) {
  UNITY_BEGIN();
  RUN_TEST(test_logger_one);
  //RUN_TEST(test_rng_two);
  return UNITY_END();
}

