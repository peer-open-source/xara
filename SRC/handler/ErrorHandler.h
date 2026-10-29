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
//
// Written: fmk 
// Created: 11/99
// Revision: A
//
// Description: This file contains the class interface for ErrorHandler.
// An ErrorHandler is an object is used to process error information. The
// ErrorHandler class is an abstract class.
//
// What: "@(#) ErrorHandler.h, revA"
#pragma once
#include <iostream>

// class ostream;
#include <stdarg.h>

class ErrorHandler {
  public:
  
  ErrorHandler();
	virtual ~ErrorHandler();

	virtual void warning(const char *, ...) =0;
	virtual void fatal(const char *, ...) =0;

protected:
	void outputMessage(std::ostream &, const char *msg, va_list args);
  
private:

};
