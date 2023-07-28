#ifndef UTIL_INCLUDED
#define UTIL_INCLUDED

// mainly for typedef dec
#include "base.h"

/* temporary header file for several .c files */

#include "rng.h"
#include "dist.h"
#include "error.h"

// will go to param code
double readParam(char* paramName, char* fileNameBuffer);
double readParamArray(char* paramName, int length, double* array, char* fileNameBuffer);


// from error.c
/*
int Error (dec);
int Error1(dec, char*,dec);
int Error2(dec, char*,dec, char*,dec);
int Error3(dec, char*,dec, char*,dec, char*,dec);
void Failure(int n);
int ErrorInit();
int ErrorTrace();
*/

#endif
