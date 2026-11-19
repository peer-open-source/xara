/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 2001, The Regents of the University of California    **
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

#include <classTags.h>
#include <InitialStateParameter.h>

#include <Domain.h>
#include <Element.h>

InitialStateParameter::InitialStateParameter(bool stateFlag)
  :Parameter(0, PARAMETER_TAG_InitialStateParameter), theDomain(0)
{
  if (stateFlag == true)
    flag = 1;
  else
    flag = 0;
}

InitialStateParameter::InitialStateParameter()
  :Parameter(0, PARAMETER_TAG_InitialStateParameter), 
   flag(0)
{

}

InitialStateParameter::~InitialStateParameter()
{

}

void
InitialStateParameter::Print(OPS_Stream &s, int flag)  
{

}

void
InitialStateParameter::setDomain(Domain *theDomain)  
{
  if (flag == 1)
    ops_InitialStateAnalysis = true;
  else
    ops_InitialStateAnalysis = false;    

  return;
}
