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
#include <ElementStateParameter.h>
#include <Node.h>
#include <Domain.h>
#include <Element.h>
#include <ElementIter.h>

ElementStateParameter::ElementStateParameter(int tag, double value, 
					     const char **Argv, 
					     int Argc, 
					     int Flag, 
					     ID *theEle)
  : Parameter(tag, PARAMETER_TAG_ElementStateParameter),
   currentValue(value),
   flag(Flag),
   argc(Argc), fromFree(1)
{
  if (theEle != nullptr)
    theEleIDs = new ID(*theEle);

  argv = new char *[argc];
  for (int i=0; i<argc; i++) {
    int length = strlen(Argv[i])+1;
    argv[i] = new char[length];
    strcpy(argv[i], Argv[i]);
  }
}


ElementStateParameter::ElementStateParameter()
  :Parameter(0,PARAMETER_TAG_ElementStateParameter),
   currentValue(0.0),
   theEleIDs(0), flag(0),
   argv(0), argc(0), fromFree(1)
{

}


ElementStateParameter::~ElementStateParameter()
{
  if (fromFree == 0) {
    if (argc != 0) {
      for (int i=0; i<argc; i++)
        delete argv[i];

      delete [] argv;
      
      if (theEleIDs != nullptr)
        delete theEleIDs;
    }
  }
}

void
ElementStateParameter::Print(OPS_Stream &s, int flag)  
{
  s << "ElementStateParameter, tag = " << this->getTag() << endln;
}

void
ElementStateParameter::setDomain(Domain *theDomain)
{
  Parameter *theParameter = new Parameter(0, 0, 0, 0);

  Element *theEle;
  ElementIter &theEles = theDomain->getElements();

  if (flag == 0) {

    //
    // setParameter on all ele in the domain
    //

    while (((theEle = theEles()) != 0)) {
      int theResult = theEle->setParameter((const char **)argv, argc, *theParameter);
      if (theResult != -1) {
        theParameter->update(currentValue);
        theParameter->clean();
      }
    }    
  } else if (flag == 1) {

    //
    // setParameter on all ele whose tags in theELeIDs
    //
    
    int numEle = theEleIDs->Size();
    for (int i=0; i<numEle; i++) {
      int eleTag = (*theEleIDs)(i);
      theEle = theDomain->getElement(eleTag);
      if (theEle != 0) {
        int theResult = theEle->setParameter((const char **)argv, argc, *theParameter);
        if (theResult != -1) {
          theParameter->update(currentValue);
          theParameter->clean();
        }
      }
    }
  } else {
    
    //
    // setParameter on all ele whose tags in range given by 2 tags in theEleIDs
    //
    
    int startEle = (*theEleIDs)(0);
    int endEle = (*theEleIDs)(1);
    while (((theEle = theEles()) != 0)) {
      int eleTag = theEle->getTag();
      if (eleTag >= startEle && eleTag <= endEle) {
	int theResult = theEle->setParameter((const char **)argv, argc, *theParameter);
	if (theResult != -1) {
	  theParameter->update(currentValue);
	  theParameter->clean();
	}
      }      
    }
  }    

  delete theParameter;

  return;
}
