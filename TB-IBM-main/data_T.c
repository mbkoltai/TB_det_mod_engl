

// A structure to convey array information into a function.
typedef struct {
  T* arrayPtr;	// Pointer to the array.
  int dim[MAXDIM];  // Size of each dimension, up to 7 dimensions. There should be zeros in the unneeded values (which seems to be the default).
} DATATYPE(arrayInfo, TSHORT);

// static int read_file_d(char* fileName, arrayInfo_d arrayDetails)
static int FUNCTION(read,file,TSHORT)(char* fileName,  DATATYPE(arrayInfo, TSHORT)arrayDetails);

// Array_d* data_d_read(char* fname, int dim[ARRAY_MAXDIM], int n) {
DATATYPE(Array,TSHORT) * FUNCTION(data,TSHORT,read)(char*fname, int *dim, int n) {
  // n <= ARRAY_MAXDIM
  int i, num_read;
  //log_info("*** Reading data file %s",fname);
  DATATYPE(Array,TSHORT) *a = FUNCTION(array,TSHORT,new)(dim,n);
  DATATYPE(arrayInfo, TSHORT) a_info;
  a_info.arrayPtr = a->data;
  for(i=0; i<n;i++) a_info.dim[i] = dim[i];
  for(; i < MAXDIM; i++) a_info.dim[i] = 0;
  // read_file_d(fname,a_info);
  num_read = FUNCTION(read,file,TSHORT)(fname,a_info);
  if (num_read < 0) {
    FUNCTION(array,TSHORT,free)(a);
    a = NULL;
  }
  return a;
}

int FUNCTION(data,TSHORT,read_to_array)(char* fname, T *data, int *dim, int n) {
    // n <= ARRAY_MAXDIM
  int num_read,i;
  //log_info("*** Reading data file %s",fname);
  DATATYPE(arrayInfo, TSHORT) a_info;
  a_info.arrayPtr = data;
  for(i=0; i<n;i++) a_info.dim[i] = dim[i];
  for(; i < MAXDIM; i++) a_info.dim[i] = 0;
  // read_file_d(fname,a_info)
  num_read = FUNCTION(read,file,TSHORT)(fname,a_info);
  return (num_read < 0) ? 0 : 1;
}


/* static functions */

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


static int FUNCTION(read,file,TSHORT)(char* fileName,  DATATYPE(arrayInfo, TSHORT)arrayDetails) {
  int nDim = 0, index2Columns[MAXDIM];
  int indexFactors[MAXDIM], cumulFactor, i, offset, nDataCols, currentColumn, dataCount;
  int dataLineIndices[MAXDIM];
  T dataValue, *currentAddress;
  FILE* fp;
  char dataBuffer[DATALINEBUFFER], *token, *eptr;
  char delim[2] = "\t";
  bool Found = false;

  // number of dimensions of the array.
  for(; arrayDetails.dim[nDim]>0; nDim++);
  
  // calculate the indeFactors.
  cumulFactor = 1;
  for(i=nDim; i>0; i--) {
    indexFactors[i-1] = cumulFactor;
    cumulFactor *= arrayDetails.dim[i-1];
  }

  /*
  log_info("nDim = %d", nDim);
  for(int i=0; i<nDim; i++) log_info("dim %d = %d",i,arrayDetails.dim[i]);
  log_info("cumul Factor: %d",cumulFactor);
  */
  
  // open the data file.
  fp = fopen(fileName, "r");
  if(!fp) {
    log_info("readDataFile(...):");
    log_info("Couldn't open file. Filename = %s\n", fileName);
    return -1;
  }
  
  while((fgets(dataBuffer, DATALINEBUFFER, fp)!=NULL) && !Found) {
    if(strncmp(dataBuffer, "Encoding:", 9)==0)
      Found = true;
  }
  
  // No Encoding: section...
  if(!Found) {
    log_warning( "readDataFile(...):\nNo encoding section found. Filename = %s\n", fileName);
    fclose(fp);
    return -1;
  }

  // Get the encoding information...
  i = 0;
  while(strncmp(dataBuffer, "End", 3)!=0) {
    token = strtok(dataBuffer, delim);
    index2Columns[i++] = atoi(token);
    fgets(dataBuffer, DATALINEBUFFER, fp);
  }
  
  // no information in the Encoding section.
  if(i==0) {
    log_warning("readDataFile(...):\nNo information in encoding section. Filename = %s\n", fileName);
    fclose(fp);
    return -1;
  }
  
  // Keep going to find the data...
  Found = false;
  while((fgets(dataBuffer, DATALINEBUFFER, fp)!=NULL) && !Found) {
    if(strncmp(dataBuffer, "Data:", 5)==0)
      Found = true;
  }
  
  // No Data: section...
  if(!Found) {
    log_warning("readDataFile(...):\nNo data section found. Filename = %s\n", fileName);
    fclose(fp);
    return -1;
  }
  
  // count the column headers.
  nDataCols = 0;
  token = strtok(dataBuffer, delim);
  while(token!=NULL) {
    nDataCols++;
    token = strtok(NULL, delim);
  }
  
  // Now read in the data...
  dataCount = 0;
  while(fgets(dataBuffer, DATALINEBUFFER, fp)!=NULL) {
    if(strncmp(dataBuffer, "DataEnd", 7)==0)
      break;
    
    for(i=0;i<nDataCols-1;i++) {
      if(i==0)
	token = strtok(dataBuffer, delim);
      else
	token = strtok(NULL, delim);
      
      dataLineIndices[i] = atoi(token);
    }
    // and the value...
    token = strtok(NULL, delim);
    
    //dataValue = strtod(token, &eptr);
    //dataValue = strtof(token, &eptr);
    dataValue = JOIN2(strto,TSHORT)(token, &eptr);
    
    // get the offset...
    offset = 0;
    for(i=0; i< nDim;i++) {
      currentColumn = index2Columns[i];
      if (dataLineIndices[currentColumn] >= arrayDetails.dim[i]) {
	log_info("Error while reading data table: index out of bounds");
	fclose(fp);
	return -1;
      }
      offset += dataLineIndices[currentColumn]*indexFactors[i];
    }

    if (offset >= cumulFactor) {
      log_info("Error while reading data table. Total index %d exceeds max index",offset, cumulFactor);
      fclose(fp);
      return -1;
    }
    
    // assign the value.
    currentAddress = arrayDetails.arrayPtr + offset;
    (*currentAddress) = dataValue;
    
    dataCount++;
  }
  fclose(fp);
  return dataCount;
}

