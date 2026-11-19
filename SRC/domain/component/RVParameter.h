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
                                                                        
// $Revision: 1.7 $
// $Date: 2008-08-26 15:38:37 $
// $Source: /usr/local/cvs/OpenSees/SRC/domain/component/Parameter.h,v $

#ifndef RVParameter_h
#define RVParameter_h

#include <Parameter.h>
#include <string.h>

class RandomVariable;
class MovableObject;
class Domain;
class DomainComponent;

class RVParameter : public Parameter
{
 public:
  RVParameter(int tag, RandomVariable *theRV, Parameter *theParam = 0);
  virtual ~RVParameter();
  
  virtual void Print(OPS_Stream &s, int flag);
  
  virtual int update(int newValue); 
  virtual int update(double newValue); 
  virtual int activate(bool active);
  virtual double getValue();
  virtual void setValue(double newValue);

  virtual bool isImplicit();
  virtual double getSensitivity(int index);
  virtual double getPerturbation();
  virtual const char *getType() {return "RandomVariable";}
  virtual int getPointerTag();

  virtual int addComponent(DomainComponent *theObject, const char **argv, int argc);  
  virtual int addComponent(int, const char **argv, int argc);  
  virtual int addObject(int parameterID, MovableObject *object);

  virtual void setDomain(Domain *theDomain);

 private:
  RandomVariable *myRV;
  Parameter *myParam;
  double currentValue;
};

#endif
