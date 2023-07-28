#include "util.h"


// MAX_PARAM_BUFFER -  move it to base.h?
#include "model.h"

// #include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <math.h>
#include <string.h>

#define PI 3.141592   


/*
 *
 * Parameter override functions...
 * Single value parameter (double) can be searched by name.
 * The file must contain a line:
 * paramName(tab)value(tab)Any comment you want to make...
 * Lines not starting with a-z or A-Z are ignored.
 *
 * Currently returns NAN if parameter not found or file path invalid.
 * */

double readParam(char* paramName, char* fileNameBuffer)
{
	char fileParamBuffer[MAX_PARAM_BUFFER];
	double output = NAN;
	FILE* paramPtr;
	char temp, *token, *eptr;
	char s[2] = "\t";
	int notFound = 1;

	// open the parameter file.
	paramPtr = fopen(fileNameBuffer, "r");
	if(!paramPtr)
		return NAN; // bad outcome.

	// loop through the lines of the file.
	while((fgets(fileParamBuffer, MAX_PARAM_BUFFER, paramPtr)!=NULL) && notFound)
	{
		temp = fileParamBuffer[0];
		if((temp>='a' && temp<='z')||(temp>='A' && temp<='Z'))
		{
			// It's a good line.
			token = strtok(fileParamBuffer, s);
			if(strcmp(paramName, token)==0)
			{
				// found the parameter name.
				token = strtok(NULL, s);
				output = strtod(token, &eptr);
				notFound = 0; // found it.
			}
		}
	}

	// close the parameter file.
	fclose(paramPtr);

	return output;
}

/*
 * A function to read in an array of double values.
 * The memory space is assumed to be already set up and a pointer to it passed.
 * Format:
 * name(tab)length(tab)v1(space)v2(space)v3(space)...(tab)comment...
 * If it fails it returns NAN, otherwise, 1.
 * */
double readParamArray(char* paramName, int length, double* array, char* fileNameBuffer)
{
	char fileParamBuffer[MAX_PARAM_BUFFER];
	double output = NAN;
	FILE* paramPtr;
	char temp, *token, *eptr, *valueToken;
	char s[2] = "\t";
	int i, dataLength, notFound = 1;

	// open the parameter file.
	paramPtr = fopen(fileNameBuffer, "r");
	if(!paramPtr)
		return NAN; // bad outcome.

	// loop through the lines of the file.
	while((fgets(fileParamBuffer, MAX_PARAM_BUFFER, paramPtr)!=NULL) && notFound)
	{
		temp = fileParamBuffer[0];
		if((temp>='a' && temp<='z')||(temp>='A' && temp<='Z'))
		{
			// It's a good line.
			token = strtok(fileParamBuffer, s);
			if(strcmp(paramName, token)==0)
			{// found the parameter name.
				// get length from data.
				token = strtok(NULL, s);
				dataLength = atoi(token);
				if(dataLength!=length)
				{
					// length mismatch.
					array[0] = NAN;
				} else
				{
					// length OK.
					token = strtok(NULL, s);
					for(i=0;i<length;i++)
					{
						if(i==0)
							valueToken = strtok(token, " ");
						else
							valueToken = strtok(NULL, " ");
						array[i] = strtod(valueToken, &eptr);
					}
					output = 1;
				}

				notFound = 0; // found it.
			}
		}
	} // end: datafile lines loop.

	// close the parameter file.
	fclose(paramPtr);

	return output;
}





