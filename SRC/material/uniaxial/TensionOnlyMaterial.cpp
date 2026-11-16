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
// $Revision: 1.6 $
// $Date: 2010-09-11 00:50:53 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/TensionOnlyMaterial.cpp,v $

// Written: MHS
// Created: Aug 2001
//
#include <stdlib.h>
#include <string.h>

#include <TensionOnlyMaterial.h>
#include <ID.h>

#include <OPS_Globals.h>

#include <elementAPI.h>

void *
OPS_ADD_RUNTIME_VPV(OPS_TensionOnlyMaterial)
{
  // Pointer to a uniaxial material that will be returned
  UniaxialMaterial *theMaterial = 0;
  UniaxialMaterial *theOtherMaterial = 0;
  int    iData[2];

  int argc = OPS_GetNumRemainingInputArgs();
  if (argc < 2) {
    opserr << "WARNING invalid uniaxialMaterial TensionOnly $tag $otherTag <-min $minStrain> <-max $maxStrain>" << endln;
    return 0;
  }

  int numData = 2;
  if (OPS_GetIntInput(&numData, iData) != 0) {
    opserr << "WARNING invalid uniaxialMaterial TensionOnly $tag $otherTag" << endln;
    return 0;
  }

  theOtherMaterial = OPS_GetUniaxialMaterial(iData[1]);
  if (theOtherMaterial == 0) {
    opserr << "WARNING invalid otherTag uniaxialMaterial TensionOnly tag: " << iData[0] << endln;
    return 0;	
  }

  // Parsing was successful, allocate the material
  theMaterial = new TensionOnlyMaterial(iData[0], *theOtherMaterial);

  if (theMaterial == 0) {
    opserr << "WARNING could not create uniaxialMaterial of type TensionOnlyMaterial\n";
    return 0;
  }

  return theMaterial;
}

TensionOnlyMaterial::TensionOnlyMaterial(int tag, UniaxialMaterial &material)
  :UniaxialMaterial(tag,MAT_TAG_TensionOnly), theMaterial(0)
{
  theMaterial = material.getCopy();

  if (theMaterial == 0) {
    opserr <<  "TensionOnlyMaterial::TensionOnlyMaterial -- failed to get copy of material\n";
    exit(-1);
  }
}

TensionOnlyMaterial::TensionOnlyMaterial()
  :UniaxialMaterial(0,MAT_TAG_TensionOnly), theMaterial(0)
{

}

TensionOnlyMaterial::~TensionOnlyMaterial()
{
  if (theMaterial)
    delete theMaterial;
}

int 
TensionOnlyMaterial::setTrialStrain(double strain, double strainRate)
{
  return theMaterial->setTrialStrain(strain, strainRate);
}


int 
TensionOnlyMaterial::setTrialStrain(double strain, double temp, double strainRate)
{
  return theMaterial->setTrialStrain(strain, temp, strainRate);
}


double 
TensionOnlyMaterial::getStress(void)
{
  double f = theMaterial->getStress();
  if (f < 0.0)
    return 0.0001*f;
  else
    return f;
}

double 
TensionOnlyMaterial::getTangent(void)
{
  double E = theMaterial->getTangent();
  double f = theMaterial->getStress();
  if (f < 0.0)
    return 0.0001*E;
  else
    return E;
}

double 
TensionOnlyMaterial::getDampTangent(void)
{
  double D = theMaterial->getDampTangent();
  double f = theMaterial->getStress();
  if (f < 0.0)
    return 0.0001*D;
  else
    return D;
}

double 
TensionOnlyMaterial::getStrain(void)
{
  return theMaterial->getStrain();
}

double 
TensionOnlyMaterial::getStrainRate(void)
{
  return theMaterial->getStrainRate();
}

int 
TensionOnlyMaterial::commitState(void)
{
  double f = theMaterial->getStress();
  if (f >= 0.0)
    return theMaterial->commitState();
  else
    return 0;
}

int 
TensionOnlyMaterial::revertToLastCommit(void)
{
  return theMaterial->revertToLastCommit();
}

int 
TensionOnlyMaterial::revertToStart(void)
{
  return theMaterial->revertToStart();
}

UniaxialMaterial *
TensionOnlyMaterial::getCopy(void)
{
  TensionOnlyMaterial *theCopy = 
    new TensionOnlyMaterial(this->getTag(), *theMaterial);
        
  return theCopy;
}


int
TensionOnlyMaterial::setParameter(const char **argv, int argc, Parameter &param)
{
  return theMaterial->setParameter(argv, argc, param);
}

int
TensionOnlyMaterial::updateParameter(int parameterID, Information &info)
{
  return 0;
}

double
TensionOnlyMaterial::getStressSensitivity(int gradIndex, bool conditional)
{
  double f = theMaterial->getStress();
  if (f < 0.0)
    return 0.0;
  else 
    return theMaterial->getStressSensitivity(gradIndex, conditional);
}

double
TensionOnlyMaterial::getStrainSensitivity(int gradIndex)
{
  return theMaterial->getStrainSensitivity(gradIndex);
}

double
TensionOnlyMaterial::getInitialTangentSensitivity(int gradIndex)
{
  return theMaterial->getInitialTangentSensitivity(gradIndex);
}

double
TensionOnlyMaterial::getDampTangentSensitivity(int gradIndex)
{
  double f = theMaterial->getStress();
  if (f < 0.0)
    return 0.0;
  else
    return theMaterial->getDampTangentSensitivity(gradIndex);
}

double
TensionOnlyMaterial::getRhoSensitivity(int gradIndex)
{
  return theMaterial->getRhoSensitivity(gradIndex);
}

int   
TensionOnlyMaterial::commitSensitivity(double strainGradient,
				       int gradIndex, int numGrads)
{
  double f = theMaterial->getStress();
  if (f >= 0.0)
    return theMaterial->commitSensitivity(strainGradient, gradIndex, numGrads);
  else
    return 0;
}


void 
TensionOnlyMaterial::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
    s << "TensionOnlyMaterial, tag: " << this->getTag() << "\n";
    s << "  material: " << theMaterial->getTag() << "\n";
  }
  
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": \"" << this->getTag() << "\", ";
    s << "\"type\": \"TensionOnlMaterial\", ";
    s << "\"material\": \"" << theMaterial->getTag() << "\", ";
  }
}
