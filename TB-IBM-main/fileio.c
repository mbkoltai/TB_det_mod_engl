#include <stdio.h>
#include <stdlib.h>
#include "fileio.h"

#include "log.h"

#include <string.h>

/*
 * Read in data.
 * File format is as follows:
 * A data section delimited by 'Data:' and 'DataEnd'.
 * Each row contains tab-delimited entries. The first n are indices of the n-dim data and the last is the data value.
 * The first row of the data section contains the column headings and 'Value' for the value column.
 * An encoding section starts with 'Encoding:' and ends with 'End' and comes before the data section.
 * The ith line of the encoding section gives the index of the data column that contains the ith dimension for the value in the data array.
 * Example:
Encoding:
0	ModelYear (the string is a comment and not used)
2	Ethnicity
End

Data:
ModelYear	Year	Ethnicity	Value
0	2011	1	9522
1	2012	1	9434
(more rows...)
DataEnd

Here, ModelYear is the zeroth index of the data array and Ethnicity is the first index. The 'Year' column is not read in.

 * Takes:
 * A pointer to a filename
 * An arrayInfo structure which contains 2 bits of information about the array structure:
 *  - a pointer to the array.
 *  - an int array containing the sizes of the dimensions in order (up to 8, currently).
 * Returns: number of lines read or -1 if error.
 * */
int readDataFile_d(char* fileName, struct arrayInfo_d arrayDetails) // char* fileName, double* arrayPtr
{
	int nDim = 0, index2Columns[MAXDIM];
	int indexFactors[MAXDIM], cumulFactor, i, offset, nDataCols, currentColumn, dataCount;
	int dataLineIndices[MAXDIM];
	double dataValue, *currentAddress;
	FILE* dataPtr;
	char dataBuffer[DATALINEBUFFER], *token, *eptr;
	char delim[2] = "\t";
	bool Found = false;

	// number of dimensions of the array.
	for(;arrayDetails.dim[nDim]>0;nDim++);

	// calculate the indeFactors.
	cumulFactor = 1;
	for(i=nDim;i>0;i--)
	{
		indexFactors[i-1] = cumulFactor;
		cumulFactor *= arrayDetails.dim[i-1];
	}

	// open the parameter file.
	dataPtr = fopen(fileName, "r");
	if(!dataPtr)
	{
	  log_info("readDataFile(...):\nCouldn't open file. Filename = %s\n", fileName);
	  return -1;
	}

	while((fgets(dataBuffer, DATALINEBUFFER, dataPtr)!=NULL) && !Found)
	{
		if(strncmp(dataBuffer, "Encoding:", 9)==0)
			Found = true;
	}

	// No Encoding: section...
	if(!Found)
	{
	  log_warning( "readDataFile(...):\nNo encoding section found. Filename = %s\n", fileName);
	  return -1;
	}

	// Get the encoding information...
	i = 0;
	while(strncmp(dataBuffer, "End", 3)!=0)
	{
		token = strtok(dataBuffer, delim);
		index2Columns[i++] = atoi(token);
		fgets(dataBuffer, DATALINEBUFFER, dataPtr);
	}

	// no information in the Encoding section.
	if(i==0)
	{
	  log_warning("readDataFile(...):\nNo information in encoding section. Filename = %s\n", fileName);
	  return -1;
	}

	// Keep going to find the data...
	Found = false;
	while((fgets(dataBuffer, DATALINEBUFFER, dataPtr)!=NULL) && !Found)
	{
		if(strncmp(dataBuffer, "Data:", 5)==0)
			Found = true;
	}

	// No Data: section...
	if(!Found)
	{
	  log_warning("readDataFile(...):\nNo data section found. Filename = %s\n", fileName);
	  return -1;
	}

	// count the column headers.
	nDataCols = 0;
	token = strtok(dataBuffer, delim);
	while(token!=NULL)
	{
		nDataCols++;
		token = strtok(NULL, delim);
	}

	// Now read in the data...
	dataCount = 0;
	while(fgets(dataBuffer, DATALINEBUFFER, dataPtr)!=NULL)
	{
		if(strncmp(dataBuffer, "DataEnd", 7)==0)
			break;

		for(i=0;i<nDataCols-1;i++)
		{
			if(i==0)
				token = strtok(dataBuffer, delim);
			else
				token = strtok(NULL, delim);

			dataLineIndices[i] = atoi(token);
		}
		// and the value...
		token = strtok(NULL, delim);
		dataValue = strtod(token, &eptr);

		// get the offset...
		offset = 0;
		for(i=0;i<nDim;i++)
		{
			currentColumn = index2Columns[i];
			offset += dataLineIndices[currentColumn]*indexFactors[i];
		}

		// assign the value.
		currentAddress = arrayDetails.arrayPtr + offset;
		(*currentAddress) = dataValue;

		dataCount++;
	}

	return dataCount;
}



int readDataFile_f(char* fileName, struct arrayInfo_f arrayDetails) // char* fileName, double* arrayPtr
{
	int nDim = 0, index2Columns[MAXDIM];
	int indexFactors[MAXDIM], cumulFactor, i, offset, nDataCols, currentColumn, dataCount;
	int dataLineIndices[MAXDIM];
	float dataValue, *currentAddress;
	FILE* dataPtr;
	char dataBuffer[DATALINEBUFFER], *token, *eptr;
	char delim[2] = "\t";
	bool Found = false;

	// number of dimensions of the array.
	for(;arrayDetails.dim[nDim]>0;nDim++);

	// calculate the indexFactors.
	cumulFactor = 1;
	for(i=nDim;i>0;i--)
	{
		indexFactors[i-1] = cumulFactor;
		cumulFactor *= arrayDetails.dim[i-1];
	}


	// open the parameter file.
	dataPtr = fopen(fileName, "r");
	if(!dataPtr)
	{
	  log_warning("readDataFile(...):\nCouldn't open file. Filename = %s\n", fileName);
	  return -1; // file not found?
	}

	while((fgets(dataBuffer, DATALINEBUFFER, dataPtr)!=NULL) && !Found)
	{
		if(strncmp(dataBuffer, "Encoding:", 9)==0)
			Found = true;
	}

	// No Encoding: section...
	if(!Found)
	{
	  log_warning( "readDataFile(...):\nNo encoding section found. Filename = %s\n", fileName);
	  return -1;
	}

	// Get the encoding information...
	i = 0;
	while(strncmp(dataBuffer, "End", 3)!=0)
	{
		token = strtok(dataBuffer, delim);
		index2Columns[i++] = atoi(token);
		fgets(dataBuffer, DATALINEBUFFER, dataPtr);
	}

	// no information in the Encoding section.
	if(i==0)
	{
	  log_warning( "readDataFile(...):\nNo information in encoding section. Filename = %s\n", fileName);
	  return -1;
	}

	// Keep going to find the data...
	Found = false;
	while((fgets(dataBuffer, DATALINEBUFFER, dataPtr)!=NULL) && !Found)
	{
		if(strncmp(dataBuffer, "Data:", 5)==0)
			Found = true;
	}

	// No Data: section...
	if(!Found)
	{
	  log_warning("readDataFile(...):\nNo data section found. Filename = %s\n", fileName);
	  return -1;
	}

	// count the column headers.
	nDataCols = 0;
	token = strtok(dataBuffer, delim);
	while(token!=NULL)
	{
		nDataCols++;
		token = strtok(NULL, delim);
	}

	// Now read in the data...
	dataCount = 0;
	while(fgets(dataBuffer, DATALINEBUFFER, dataPtr)!=NULL)
	{
		if(strncmp(dataBuffer, "DataEnd", 7)==0)
			break;

		for(i=0;i<nDataCols-1;i++)
		{
			if(i==0)
				token = strtok(dataBuffer, delim);
			else
				token = strtok(NULL, delim);

			dataLineIndices[i] = atoi(token);
		}
		// and the value...
		token = strtok(NULL, delim);
		dataValue = strtof(token, &eptr);

		// get the offset...
		offset = 0;
		for(i=0;i<nDim;i++)
		{
			currentColumn = index2Columns[i];
			offset += dataLineIndices[currentColumn]*indexFactors[i];
		}

		// assign the value.
		currentAddress = arrayDetails.arrayPtr + offset;
		(*currentAddress) = dataValue;

		dataCount++;
	}

	return dataCount;
}


