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
// Written: MHS
// Created: Aug 2000
//
// Description: This file contains the interface for HystereticBackbone,
// which represents a backbone curve for hysteretic models.

#pragma once
#include <TaggedObject.h>
#include <MovableObject.h>

class Information;
class Parameter;

class HystereticBackbone : public TaggedObject//, public MovableObject
{
 public:
  HystereticBackbone(int tag, int classTag);
  virtual ~HystereticBackbone();
  
  virtual double getStress(double strain) = 0;
  virtual double getTangent(double strain) = 0;
  virtual double getEnergy(double strain) = 0;
  
  virtual double getYieldStrain(void) = 0;
  
  virtual HystereticBackbone *getCopy() = 0;
  
  virtual int setVariable(char *argv) {return -1;}
  virtual int getVariable(int varID, double &theValue) {return -1;}

  virtual int setParameter(char **argv, int argc, Parameter &eleInformation);
  virtual int updateParameter(int responseID, Information &eleInformation);	
  
 // CMP: removed MovableObject inheritance to avoid shadowing of get/setVariable
 int sendSelf(int ctag, Channel &) {return 0;} // cmp
 int recvSelf(int ctag, Channel &, FEM_ObjectBroker &) {return 0;} // cmp
 int getDbTag() {return 0;} // cmp
 int setDbTag(int dbTag) {return 0;} // cmp  
 int getClassTag() {return 0;} // cmp
};

#define BACKBONE_TAG_Capped		1
#define BACKBONE_TAG_LinearCapped	2
#define BACKBONE_TAG_Material		3
#define BACKBONE_TAG_Arctangent		4
#define BACKBONE_TAG_Trilinear		5
#define BACKBONE_TAG_Multilinear	6
#define BACKBONE_TAG_Mander		7
#define BACKBONE_TAG_KentPark		8
#define BACKBONE_TAG_Raynor		9
#define BACKBONE_TAG_ReeseStiffClayBelowWS 10
#define BACKBONE_TAG_ReeseSoftClay      11
#define BACKBONE_TAG_ReeseSand          12
#define BACKBONE_TAG_ReeseStiffClayAboveWS 13
#define BACKBONE_TAG_VuggyLimestone 14
#define BACKBONE_TAG_CementedSoil 15
#define BACKBONE_TAG_WeakRock 16
#define BACKBONE_TAG_LiquefiedSand 17

extern bool OPS_addHystereticBackbone(HystereticBackbone *newComponent);
extern HystereticBackbone *OPS_getHystereticBackbone(int tag);
extern void OPS_clearAllHystereticBackbone();
