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
//
// Written: fmk 
// Created: 11/99
//
// Description: This file contains the class implementation for FilePlotter
// FilePlotter is a class for building a Plane Frame model in an interpreted
// enviroment. The constructor is used to add new commands to the interpreter,
// these commands are also defined in this file.
//
// What: "@(#) FilePlotter.C, revA"



#include <ID.h>

#include "FilePlotter.h"

FilePlotter::FilePlotter(const char *_fileName1, 
			 const char *windowTitle, 
			 int xLoc, int yLoc, int width, int height, double dT)
  :Recorder(RECORDER_TAGS_FilePlotter)
{

}



FilePlotter::FilePlotter(const char *_fileName1, 
			 const char *_fileName2, 
			 const char *windowTitle, 
			 int xLoc, int yLoc, int width, int height, double dT)
  :Recorder(RECORDER_TAGS_FilePlotter)
{

}

FilePlotter::~FilePlotter()
{
}
    
int 
FilePlotter::record(int cTag, double timeStamp)
{

}

int 
FilePlotter::playback(int cTag)
{
  return 0;
}

int
FilePlotter::restart()
{
  return 0;
}

int
FilePlotter::setFile(char *newFileName)
{ 
  return 0;
}

int
FilePlotter::plotFile()
{
  return 0;
}



int
FilePlotter::plotFiles()
{
  return 0;
}


int
FilePlotter::setCol(const ID &theCols)
{    
  return 0;
}
