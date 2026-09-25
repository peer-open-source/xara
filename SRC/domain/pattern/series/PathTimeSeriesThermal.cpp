/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                        
// $Revision: 1.12 $
// $Date: 2010-02-04 00:33:47 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/pattern/PathTimeSeriesThermal.cpp,v $
                                                                        
//This file is based on the pathtimeSeries
// Purpose: This file contains the class definition for PathTimeSeriesThermal.
// PathTimeSeriesThermal is a concrete class. A PathTimeSeriesThermal object provides
// a linear time series. the factor is given by the pseudoTime and 
// a constant factor provided in the constructor.
//
// What: "@(#) PathTimeSeriesThermal.C, revA"
                                                             
 //Modified by Liming Jiang [http://openseesforfire.github.io]

#include <PathTimeSeriesThermal.h>
#include <Vector.h>
#include <Matrix.h>
#include <Channel.h>
#include <math.h>

#include <fstream>
using std::ifstream;

#include <iomanip>
using std::ios;

PathTimeSeriesThermal::PathTimeSeriesThermal()	
  :TimeSeries(TSERIES_TAG_PathTimeSeriesThermal),CurrentFactors(0),
   thePath(0), time(0), currentTimeLoc(0),numCols(0),numRows(0), 
   cFactor(0.0), dbTag1(0), dbTag2(0), lastSendCommitTag(-1), TempOut(true)
{
  // does nothing
}



PathTimeSeriesThermal::PathTimeSeriesThermal(int tag,
			       const char *fileName, int DataNum, bool tempOut,
			       double theFactor)
  :TimeSeries(tag, TSERIES_TAG_PathTimeSeriesThermal),CurrentFactors(0),
   thePath(0), time(0), currentTimeLoc(0), numCols(DataNum),numRows(0), 
   cFactor(theFactor), dbTag1(0), dbTag2(0), lastChannel(0), TempOut(tempOut)
{


  // determine the number of data points
  int numDataPoints = 0;
  int numRows = 0;
  double dataPoint;

  
  ifstream theFile;
  
  // first open and go through file counting entries
  theFile.open(fileName, ios::in);
  if (theFile.bad() || !theFile.is_open()) {
    opserr << "WARNING - PathTimeSeriesThermal::PathTimeSeriesThermal()";
    opserr << " - could not open file " << fileName << endln;
  }
  else {
    while (theFile >> dataPoint) {
      numDataPoints++;
      //theFile >> dataPoint;	// Read in second value of pair
    }
  }

  if ((numDataPoints % (numCols+1)) != 0) {
    opserr << "WARNING - PathTimeSeriesThermal::PathTimeSeriesThermal()";
    opserr << " - num data entries in file NOT COMPATIBLE! " << fileName << endln;
  }
  numRows= numDataPoints/(numCols+1);


  theFile.close();

  // create a vector and read in the data
  if (numRows != 0) {
    
    // now create the two vector
    thePath = new Matrix(numRows,numCols);
    time = new Vector(numRows);
	CurrentFactors = new Vector(numCols);
    
    // ensure did not run out of memory creating copies
    if (thePath == 0 || thePath->noCols() == 0 || thePath->noRows() == 0 || time == 0 || time->Size() == 0) {
      
      opserr << "WARNING PathTimeSeriesThermal::PathTimeSeriesThermal() - out of memory\n ";
      if (thePath != 0)
	delete thePath;
      if (time != 0)
	delete time;
      thePath = 0;
      time = 0;
    }
    
    // first open the file and read in the data
    ifstream theFile1;
    theFile1.open(fileName, ios::in);
    if (theFile1.bad() || !theFile1.is_open()) {
      
      opserr << "WARNING - PathTimeSeriesThermal::PathTimeSeriesThermal()";
      opserr << " - could not open file " << fileName << endln;
      delete thePath;
      delete time;
      thePath = 0;
      time =0;
    }
    else { // read in the time and then read the value
      int RowCount = 0;
      while (theFile1 >> dataPoint) {
	(*time)(RowCount) = dataPoint;
	for(int j=0;j<numCols;j++){
	theFile1 >> dataPoint;
	if(TempOut)
	(*thePath)(RowCount,j) = dataPoint-20;
	else
	(*thePath)(RowCount,j) = dataPoint;

	}

	RowCount++;
      }
      
      // finally close the file
      theFile1.close();
    } 
  }
}


PathTimeSeriesThermal::PathTimeSeriesThermal(int tag,
                                             int DataNum, bool tempOut,
                                             double theFactor)
:TimeSeries(tag, TSERIES_TAG_PathTimeSeriesThermal),CurrentFactors(0),
thePath(0), time(0), currentTimeLoc(0),
cFactor(theFactor), dbTag1(0), dbTag2(0), lastChannel(0), TempOut(tempOut)
{
  
  numRows = 1;
  numCols = DataNum;

 
  
  
  // create a vector and read in the data
  if (numRows != 0) {
    
    // now create the two vector
    thePath = new Matrix(numRows,numCols);
    time = new Vector(numRows);
	CurrentFactors = new Vector(numCols);
    
    // ensure did not run out of memory creating copies
    if (thePath == 0 || thePath->noCols() == 0 || thePath->noRows() == 0 || time == 0 || time->Size() == 0) {
      
      opserr << "WARNING PathTimeSeriesThermal::PathTimeSeriesThermal() - out of memory\n ";
      if (thePath != 0)
	delete thePath;
      if (time != 0)
	delete time;
      thePath = 0;
      time = 0;
    }
  }

  (*time)(numRows-1) = 0;

  for (int i =0; i<numCols; i++) {
    (*thePath)(numRows-1, i) = 0.0;
  }
  
  //update it later
  
  
}



PathTimeSeriesThermal::~PathTimeSeriesThermal()
{
  if (thePath != 0)
    delete thePath;
  if (time != 0)
    delete time;
}


int
PathTimeSeriesThermal::WriteResults(double currentTime, const Vector& newData)
{
  numRows++;
 
  Vector BuffTime = *time;
  time->resize(numRows);
  for(int i=0;i<numRows;i++){
	  if(i<numRows-1)
		  (*time)(i)=BuffTime(i);
	  else
		  (*time)(i)= currentTime;
  }
#ifdef _DEBUG
 // opserr<<"PathTimeSeries   "<<newData<<endln;
#endif
  if (newData==0||newData.Size()<numCols) {
    opserr<<"WARNING::PathTimeSeriesThermal received incompatible data when attempring to write the results"<<endln;
    return -1;
  }
  
  Matrix BuffPath = (*thePath);
  thePath->resize(numRows,numCols);
  for(int j=0; j<numRows;j++){
	for (int i =0; i<numCols; i++) {
		if(j<numRows-1)
			(*thePath)(j, i) = BuffPath(j,i);
		else 
			(*thePath)(j, i) = newData(i);
	}
  }
  
  return 0;
}

TimeSeries *
PathTimeSeriesThermal::getCopy(void) 
{
opserr<<"PathTimeSeriesThermal::getCopy() should not be called"<<endln;  
return new PathTimeSeriesThermal();
}


double
PathTimeSeriesThermal::getTimeIncr (double pseudoTime)
{
  // NEED TO FILL IN, FOR NOW return 1.0
  return 1.0;
}

const Vector&
PathTimeSeriesThermal::getFactors(double pseudoTime)
{
#if 0 // cmp
  // check for a quick return
  if (thePath == 0)
    return 0.0;
#endif

  //opserr<<"PathTimeSeries Tag"<<this->getTag()<<endln;
  // determine indexes into the data array whose boundary holds the time
  double time1 = (*time)(currentTimeLoc);
  // check for another quick return
  if (pseudoTime == time1){
	  for(int j=0;j<numCols;j++){
		  (*CurrentFactors)(j)=cFactor * (*thePath)(currentTimeLoc,j);
	  }
	  return *CurrentFactors;
  }

  int size = time->Size();
  int sizem1 = size - 1;
  int sizem2 = size - 2;
  
  // check we are not at the end
  if (pseudoTime > time1 && currentTimeLoc == sizem1){
    for(int j=0;j<numCols;j++){
		  (*CurrentFactors)(j)=0.0;
	  }
	  return *CurrentFactors;
  }

  if (pseudoTime < time1 && currentTimeLoc == 0){
    for(int j=0;j<numCols;j++){
		  (*CurrentFactors)(j)=(*thePath)(currentTimeLoc,j)*pseudoTime/time1;
	  }
	  return *CurrentFactors;
  }

  // otherwise go find the current interval
  double time2 = (*time)(currentTimeLoc+1);
  if (pseudoTime > time2) {
    while ((pseudoTime > time2) && (currentTimeLoc < sizem2)) {
      currentTimeLoc++;
      time1 = time2;
      time2 = (*time)(currentTimeLoc+1);
    }
    // if pseudo time greater than ending time return 0
    if (pseudoTime > time2){
    for(int j=0;j<numCols;j++){
		  (*CurrentFactors)(j)=0.0;
	  }
	  return *CurrentFactors;
    }

  } else if (pseudoTime < time1) {
    while ((pseudoTime < time1) && (currentTimeLoc > 0)) {
      currentTimeLoc--;
      time2 = time1;	
      time1 = (*time)(currentTimeLoc);
    }
    // if starting time less than initial starting time return 0
    if (pseudoTime < time1){
	  for(int j=0;j<numCols;j++){
		//(*CurrentFactors)(j)=0.0;
		(*CurrentFactors)(j)= (*thePath)(currentTimeLoc,j)*pseudoTime/time1;
	  }
	  return *CurrentFactors;
    }
  }
  
  for(int j=0;j<numCols;j++){
   double value1 = (*thePath)(currentTimeLoc,j);
   double value2 = (*thePath)(currentTimeLoc+1,j);
  (*CurrentFactors)(j)= cFactor*(value1 + (value2-value1)*(pseudoTime-time1)/(time2 - time1));
  }
  return *CurrentFactors;
}

double
PathTimeSeriesThermal::getDuration()
{
  if (thePath == 0)
  {
    opserr << "WARNING -- PathTimeSeriesThermal::getDuration() on empty Vector" << endln;
	return 0.0;
  }

  int lastIndex = time->Size(); // index to last entry in time vector
  return ((*time)[lastIndex-1]);
}

double
PathTimeSeriesThermal::getPeakFactor()
{
  if (thePath == 0)
  {
    opserr << "WARNING -- PathTimeSeriesThermal::getPeakFactor() on empty Vector" << endln;
	return 0.0;
  }

  
  return 0.0;
}



void
PathTimeSeriesThermal::Print(OPS_Stream &s, int flag)
{
    s << "Path Time Series: constant factor: " << cFactor;
    if (flag == 1 && thePath != 0) {
      s << " specified path: " << *thePath;
      s << " specified time: " << *time;
    }
}
