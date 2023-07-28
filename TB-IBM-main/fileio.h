#ifndef FILEIO_INCLUDED
#define FILEIO_INCLUDED


/*----------------------------------------------------------------------------*
FILE INPUT/OUTPUT HEADERS
*/

#include "base.h"
#include <stdbool.h>

//#define MDIM     8                //Maximum number of dimensions in array.
//#define MLAB    26                //Maximum index label (actually only 'a'-'z').
//#define MCOL  1000                //Maximum number of columns in Centinel file.
//#define CRANGE 100                //Maximum number of ranges per index label.

//struct IO
//{ dec    *data;                   //Address of data array.
//  int     mm[MDIM*2];             //Structure in main memory.
//  int     sm[MDIM*4];             //Structure in secondary memory.
//};

//int FileIO(char*, struct IO, char*); //Function prototypes.



// JET stuff.
#define MAXDIM 8 	// Max number of dimensions in a data array.
#define DATALINEBUFFER 256	// length of buffer for line in data file.

// A structure to convey array information into a function.
struct arrayInfo_d {
	double* arrayPtr;	// Pointer to the array.
	int dim[8];			// Size of each dimension, up to 7 dimensions. There should be zeros in the unneeded values (which seems to be the default).
};

// A float version of the above to save on memory.
struct arrayInfo_f {
	float* arrayPtr;	// Pointer to the array.
	int dim[8];			// Size of each dimension, up to 7 dimensions. There should be zeros in the unneeded values (which seems to be the default).
};


int readDataFile_d(char* fileName, struct arrayInfo_d arrayDetails);
int readDataFile_f(char* fileName, struct arrayInfo_f arrayDetails);

#endif


