# TB-IBM-2021
TB individual based model, taken from original git repository LATB_IBM. 
Various aspects of the functionality of the IBM have changed a lot since the original project. 

## Input data formats
Data can be entered in two ways. For multidimensional data to be read into arrays, a flat format is used. Parameter values can be read in by name from parameter files. Parameters can be single value or array type. 

### Multidimensional data
These files are flat in format. The data-containing part of the file is sandwiched between lines starting `Data:` and `DataEnd` and should have a header row. The last column of data contains values and the previous ones contain the indices for that piece of data in the multidimensional arrays that will hold it. So for n-dimensional data,there must be at least n columns preceding the last column to contain the n indices required to place it. Additional columns are allowed to make the data file easier to read. Columns are tab-delimited. 

A typical data section of a data file could appear:
```
Data:
ModelYear	Year	Age	Sex	Ethnicity	Value
0	2011	0	1	1	0.0019320002
0	2011	0	0	1	0.0021890931
0	2011	0	1	2	0.0015568803
DataEnd
```
Here, the data is 4-dimensional. The indices for the data are in the zero-th column (ModelYear) and columns 2, 3, 4 have the other indices. The second column contains the calendar year referenced by the model year, but this information will not be stored. 

Before the data section of the code comes the encoding section. It is bookended by `Encoding:` and `End`. Between, each row give the column number that gives the index for that dimension of the storage array in the code. So 
```
Encoding:
0	Model year
4	Ethnicity
3	Sex
2	Age
End
```
refers to a 4-dimensional array in the code of the form 
```
double dataArray[modelYear][ethnicity][Sex][age]; 
```
The most significant index in the array in the code is for model year and that index comes from the zero-th column of the data. Ethnicity is the second index of the array in code and its indices come from the 4th column (zero-based counting) and so on. As a result, the raw data file has to be adapted to reflect the structure of the array that it's being read in to. The file is read in by the function: 
```
int readDataFile_d(char* fileName, struct arrayInfo_d arrayDetails)
```
where `arrayStruct_d` is a structure that takes a pointer to the array and its dimensions.   

Note: 
 - The column order is arbitrary, except for the value column which must be last. 
 - The row order is also arbitrary, except for the header row. 
 - Outside of the encoding and data sections of the data file, any text can be included anywhere. 

### Parameter values
Parameter values can be read in from a file using the function 
```
double readParam(char* paramName, char* fileNameBuffer)
```
for single parameter values and 
```
double readParamArray(char* paramName, int length, double* array, char* fileNameBuffer)
```
for arrays of parameters. The format within the file is
```
ParamName(tab)value(tab)Comments...
ParamArrayName(tab)length(tab)v1(space)v2(space)v3(space)...(tab)comment...
```
Values are read in as doubles. 

Note: 
 - All lines not starting with a letter are ignored. 

## Storage and handling of the population
Individuals are stored in the simulator as either **simulated** or **non-simulated**. Simulated individuals are those that are infected with TB or are scheduled to be tested for TB (whether they have it or not). 

### Simulated individuals
Simulated individuals are created in the following ways:
 - they are generated at initiatation as individuals in the general population that are infected and/or due for testing. See function `InitPop()`;
 - they immigrate into the population. See function `ImmigrateG3()`; 
 - they are created by transmission events from the inactive part of the population. See function `selectTarget(int n)`.

Instantiated individuals are stored in the array `Indiv* A`. The structure `Indiv` stores all information relevant to an individual's disease and treatment state, among other things. Individuals are allocated _en masse_ in advance and picked sequentially from the array and populated as needed. Since dead and emigrated individuals remain in the array athough don't participate in the model, their indices act as a unique IDs. The stratification of those still active are recorded in linked lists by rob, ethnicity and sex. There are also linked lists of the dead and emigrated. Additional tranches of individuals are allocated dynamically when required. The functionality is managed by code in the file `groups.c`. 
