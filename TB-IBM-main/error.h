#ifndef ERROR_INCLUDED
#define ERROR_INCLUDED

int Error (float);
int Error1(float, char*, float);
int Error2(float, char*, float, char*, float);
int Error3(float, char*, float, char*, float, char*,float);
void Failure(int n);
int ErrorInit();
int ErrorTrace();


#endif
