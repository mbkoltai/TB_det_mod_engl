#ifndef TESTUTIL_INCLUDED
#define TESTUTIL_INCLUDED

// mainly for typedef dec
//#include "../base.h"
#define dec double

// from rand.c
double Rand();
unsigned long RandStart(unsigned long k);
unsigned long RandStartArb(unsigned long offset);
int RandStartNext(char *s);
int RandStopNext(char *s);
//unsigned long RandInteger();
unsigned long RandEndingSeed();

// from randh.c
dec RandF(dec[], dec[], int, dec);


#endif

