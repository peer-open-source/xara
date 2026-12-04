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
// $Revision: 1.25 $                                                              
// $Date: 2009-01-29 00:42:03 $       
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/ElasticIsotropicMaterial.cpp,v $                                                                
// Written: MHS 
// Created: Feb 2000
// Revision: A
//
// Description: This file contains the class implementation for ElasticIsotropicMaterial.
//
// What: "@(#) ElasticIsotropicMaterial.C, revA"

#include <cstring>

#include <ElasticIsotropicMaterial.h>
#include <ElasticIsotropicPlaneStress2D.h>
#include <ElasticIsotropicPlaneStrain2D.h>
#include <ElasticIsotropicAxiSymm.h>
#include <ElasticIsotropicThreeDimensional.h>
#include <ElasticIsotropicPlateFiber.h>
#include "ElasticIsotropicBeamFiber.h"
#include "ElasticIsotropicBeamThread.h"
#include <ElasticIsotropicBeamFiber2d.h>

#include <Information.h>
#include <Parameter.h>

#include <assert.h>
#include <Logging.h>
#include <stdlib.h>

using namespace OpenSees;


ElasticIsotropicMaterial::ElasticIsotropicMaterial(int tag, int classTag, double e, double nu, double r)
  : NDMaterial(tag, classTag), 
  E(e), v(nu), rho(r), 
  parameterID(0)
{

}


ElasticIsotropicMaterial::~ElasticIsotropicMaterial()
{
	
}

double
ElasticIsotropicMaterial::getRho() 
{ 
  return rho;
}


NDMaterial*
ElasticIsotropicMaterial::getCopy(const char *type)
{
  if (strcmp(type,"PlaneStress2D") == 0 || strcmp(type,"PlaneStress") == 0) {
    ElasticIsotropicPlaneStress2D *theModel;
    theModel = new ElasticIsotropicPlaneStress2D(this->getTag(), E, v, rho);
    return theModel;
  } 

  else if (strcmp(type,"PlaneStrain2D") == 0 || strcmp(type,"PlaneStrain") == 0) {
    ElasticIsotropicPlaneStrain2D *theModel;
    theModel = new ElasticIsotropicPlaneStrain2D(this->getTag(), E, v, rho);
    return theModel;
  }

  else if (strcmp(type,"AxiSymmetric2D") == 0 || strcmp(type,"AxiSymmetric") == 0) {
    ElasticIsotropicAxiSymm *theModel;
    theModel = new ElasticIsotropicAxiSymm(this->getTag(), E, v, rho);
    return theModel;
  }
  
  else if (strcmp(type,"ThreeDimensional") == 0 || strcmp(type,"3D") == 0) {
    ElasticIsotropicThreeDimensional *theModel;
    theModel = new ElasticIsotropicThreeDimensional(this->getTag(), E, v, rho);
    return theModel;
  }

  else if (strcmp(type,"PlateFiber") == 0) {
    ElasticIsotropicPlateFiber *theModel;
    theModel = new ElasticIsotropicPlateFiber(this->getTag(), E, v, rho);
    return theModel;
  }

  else if (strcmp(type,"BeamFiber") == 0) {
    ElasticIsotropicBeamFiber *theModel;
    if (getenv("XARA_STATIC_MATERIALS") != nullptr)
      return new ElasticIsotropicBeamFiber(this->getTag(), E, v, rho);
    else
      return new ElasticIsotropicBeamThread(*this);
  }

  else if (strcmp(type,"BeamFiber2d") == 0) {
    return new ElasticIsotropicBeamFiber2d(this->getTag(), E, v, rho);
  }

  // Handle other cases
  else
    return NDMaterial::getCopy(type);
}



const Matrix&
ElasticIsotropicMaterial::getInitialTangent()
{
  return this->getTangent();
}



void
ElasticIsotropicMaterial::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
    s << "Elastic Isotropic Material Model" << "\n";
    s << "\tE:  " << E << "\n";
    s << "\tv:  " << v << "\n";
    s << "\trho:  " << this->getRho() << "\n";
    return;
  } 
  else if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": "   << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"E\": "   << E   << ", ";
    s << "\"nu\": "  << v   << ", ";
    s << "\"density\": " << this->getRho();
    s << "}";
    return;
  }
}


int
ElasticIsotropicMaterial::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 1)
    return -1;

  if ((std::strcmp(argv[0],"E") == 0) || std::strcmp(argv[0], "YoungModulus") == 0) {
    param.setValue(E);
    return param.addObject((int)MaterialParameters::YoungModulus, this);
  }
  else if (std::strcmp(argv[0], "nu") == 0 || 
           std::strcmp(argv[0], "PoissonRatio") == 0 ||
           std::strcmp(argv[0], "v") == 0) {
    param.setValue(v);
    return param.addObject((int)MaterialParameters::PoissonRatio, this);
  }
  else if (std::strcmp(argv[0],"rho") == 0) {
    param.setValue(rho);
    return param.addObject((int)MaterialParameters::Density, this);
  }

  return -1;
}


int
ElasticIsotropicMaterial::getParameter(MaterialParameters parameter, double& value) const
{
  switch (parameter) {
    case MaterialParameters::Density:
      value = this->rho; break;
    case MaterialParameters::YoungModulus:
      value = this->E; break;
    case MaterialParameters::PoissonRatio:
      value = this->v; break;
    default:
      return -1;
  }

  return 0;
}

int 
ElasticIsotropicMaterial::updateParameter(int parameterID, Information &info)
{ 
  switch (parameterID) {
  case (int)MaterialParameters::YoungModulus:
    E = info.theDouble;
    return 0;
  case (int)MaterialParameters::PoissonRatio:
    v = info.theDouble;
    return 0;
  case (int)MaterialParameters::Density:
    rho = info.theDouble;
    return 0;
  default:
    return -1;
  }
}


int
ElasticIsotropicMaterial::activateParameter(int paramID)
{
  parameterID = paramID;
  return 0;
}
