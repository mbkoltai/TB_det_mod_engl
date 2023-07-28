#ifndef EVENTS_INCLUDED
#define EVENTS_INCLUDED

typedef enum {
  EVENT_TRANSMISSION = 0,
  EVENT_RECOVER = 1,
  EVENT_DEATH,
  EVENT_EMIGRATE,
  EVENT_ACTIVE_TB,
  EVENT_IMM_TB_SCREEN,
  ETYPE_INDIV_TOTAL, // not a valid event type
  CLOCK_POP_EVOL = 0,
  CLOCK_REPORT = 1,
  ETYPE_CLOCK_TOTAL  // not a valid clock event type
} EventType;
  
#define INDIV_RESERVED 0
#define INDIV_CLOCK 1

#define ETYPE_TOTAL ((ETYPE_INDIV_TOTAL > ETYPE_CLOCK_TOTAL) ? ETYPE_INDIV_TOTAL : ETYPE_CLOCK_TOTAL)

#define NPSEUDO 1


/* Previous Events ids */

//TB TRANSITIONS:
//#define pHomeless  0   //Pending Homelessness
/*
#define pTransm    1   //Pending transmission of an infection
#define pPreclinical_Disease    2   //Pending transition to remote infection
#define pClinical_Disease   3   //Pending progression to disease
#define pRecover   4
#define pDeath     5   //Pending death
#define pMutate    6   //Pending TBstrain type mutation REMOVE!
#define pEmigrate  7   //Pending emigration
//TB treatment TRANSITIONS:
#define pTreat_LTBI     8  //Pending Treatment start
#define pStopTreat_ATB 9  //Pending Treatment stop
//#define pRehouse   10
#define pTriage    11   //pending visit Triage for TB diagnosis REMOVE!
#define pCulture   12   //Pending process individuals on getting culture results REMOVE!
#define pCulture_DST   13   //Pending process individuals on getting culture results REMOVE!
#define pChest_xray_screening 14 //pending process chest xray screening at hospital REMOVE!
#define pImmigrant_TB_screening 15  //pending log in if still on treatment What is this doing!?!
#define pReverttoLTBI 16
#define pSmearConversion 17
#define pTBDeath     18   //Pending death
#define pBCGVaccinate 19   //Pending BCG vaccination
#define MaxE       20  //Maximum pending event (non-clock)

*/

//Clocks 
//#define pPopEvolution  MaxE+1 // Evolve the aggregate population a year.
//#define pReport MaxE+2  // JET: Report event.
//#define pReallocate MaxE+3  // JET: Reallocation event.
//#define pNewMedPages MaxE+4  // JET: New med pages event.
//#define MaxC 4 //number of clocks.

/*  Interface */

char* events_name(int n, int event_id);


#endif
