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
// Description: This file contains the class definition of ContinuumUniaxial.
// The ContinuumUniaxial class is a wrapper class that performs static
// condensation on a three-dimensional material model to give the 11
// uniaxial stress component.
//
// Written: MHS
// Created: June 2002
//
#include <ContinuumUniaxial.h>
#include <Logging.h>
#include <NDMaterial.h>
#include <VectorND.h>
#include <MatrixND.h>
#include <domain/DomainStatus.h>

using namespace OpenSees;


ContinuumUniaxial::ContinuumUniaxial(int tag, MaterialBuilder &theMat):
  UniaxialMaterial(tag, MAT_TAG_ContinuumUniaxial)
  , strain11(0.0)
  , Tstrain22(0.0),Tstrain33(0.0),Tgamma12(0.0),Tgamma23(0.0),Tgamma31(0.0)
  , Cstrain22(0.0),Cstrain33(0.0),Cgamma12(0.0),Cgamma23(0.0),Cgamma31(0.0)
  , initialTangent(0.0)
  , theMaterial(0)
{
  // Get a copy of the material
  theMaterial = theMat.getCopy("ThreeDimensional");

  if (theMaterial == nullptr)
    opserr << "ContinuumUniaxial: Failed to get copy of material" << "\n";

  this->setTrialStrain(0.0);
  initialTangent = this->getTangent();
}

ContinuumUniaxial::~ContinuumUniaxial() 
{ 
  if (theMaterial != nullptr)
    delete theMaterial;
} 

UniaxialMaterial*
ContinuumUniaxial::getCopy() 
{
  ContinuumUniaxial *theCopy =
    new ContinuumUniaxial(this->getTag(), *theMaterial);
  
  theCopy->Tstrain22 = Tstrain22;
  theCopy->Tstrain33 = Tstrain33;
  theCopy->Tgamma12  = Tgamma12;
  theCopy->Tgamma23  = Tgamma23;
  theCopy->Tgamma31  = Tgamma31;

  theCopy->Cstrain22 = Cstrain22;
  theCopy->Cstrain33 = Cstrain33;
  theCopy->Cgamma12  = Cgamma12;
  theCopy->Cgamma23  = Cgamma23;
  theCopy->Cgamma31  = Cgamma31;

  theCopy->initialTangent = initialTangent;
  
  return theCopy;
}


int 
ContinuumUniaxial::commitState()
{
  Cstrain22 = Tstrain22;
  Cstrain33 = Tstrain33;
  Cgamma12 = Tgamma12;
  Cgamma23 = Tgamma23;
  Cgamma31 = Tgamma31;

  return theMaterial->commitState();
}

int 
ContinuumUniaxial::revertToLastCommit()
{
  Tstrain22 = Cstrain22;
  Tstrain33 = Cstrain33;
  Tgamma12 = Cgamma12;
  Tgamma23 = Cgamma23;
  Tgamma31 = Cgamma31;
  
  return theMaterial->revertToLastCommit();
}

int
ContinuumUniaxial::revertToStart()
{
  Tstrain22 = 0.0;
  Tstrain33 = 0.0;
  Tgamma12  = 0.0;
  Tgamma23  = 0.0;
  Tgamma31  = 0.0;

  Cstrain22 = 0.0;
  Cstrain33 = 0.0;
  Cgamma12  = 0.0;
  Cgamma23  = 0.0;
  Cgamma31  = 0.0;

  return theMaterial->revertToStart();
}


int 
ContinuumUniaxial::setTrialStrain(double strain, double strainRate)
{
  static const double tolerance = 1.0e-08;
  static constexpr int max_iter = 25;

  strain11 = strain;

  static VectorND<5> condensedStress;
  static VectorND<6> threeDstrain;

  // newton loop to solve for out-of-plane strains
  double norm;
  int iter = 0;
  do {
    //set three dimensional strain
    threeDstrain(0) = strain11;
    threeDstrain(1) = Tstrain22;
    threeDstrain(2) = Tstrain33;
    threeDstrain(3) = Tgamma12;
    threeDstrain(4) = Tgamma23;
    threeDstrain(5) = Tgamma31;

    int status = theMaterial->setTrialStrain(threeDstrain);
    if (status < 0)
      return status;


    // three dimensional stress
    const Vector &threeDstress = theMaterial->getStress();

    const Matrix &threeDtangent = theMaterial->getTangent();

    // out of plane stress and tangents
    MatrixND<5,5> dd22{};
    for (int i=0; i<5; i++) {
      condensedStress(i) = threeDstress(i+1);

      for (int j=0; j<5; j++) 
        dd22(i,j) = threeDtangent(i+1,j+1);
    }

    // set norm
    norm = condensedStress.norm();

    // Condensation
    static VectorND<5> strainIncrement;
    if (dd22.rsolve(condensedStress, strainIncrement) != 0) {
      return static_cast<int>(DomainStatus::MaterialWrapperSingular);
    }

    // Update
    Tstrain22 -= strainIncrement(0);
    Tstrain33 -= strainIncrement(1);
    Tgamma12  -= strainIncrement(2);
    Tgamma23  -= strainIncrement(3);
    Tgamma31  -= strainIncrement(4);

    iter++;

  } while (norm > tolerance && iter < max_iter);

  if (norm > tolerance) {
    return static_cast<int>(DomainStatus::MaterialWrapperFailedToConverge);
  }

  return 0;
}


double
ContinuumUniaxial::getStrain()
{
  return strain11;
}


double
ContinuumUniaxial::getStress()
{
  const Vector &threeDstress = theMaterial->getStress();
  return threeDstress(0);
}


double
ContinuumUniaxial::getTangent()
{

  const Matrix &threeDtangent = theMaterial->getTangent();

  double dd11 = threeDtangent(0,0);

  VectorND<5> dd21{};
  VectorND<5> dd12{};
  MatrixND<5,5> dd22{};
  for (int i=0; i<5; i++) {
    dd12(i) = threeDtangent(0,i+1);
    dd21(i) = threeDtangent(i+1,0);
    for (int j=0; j<5; j++) {
      dd22(i,j) = threeDtangent(i+1,j+1);
    }
  }

  // condensation 
  VectorND<5> dd22invdd21{};
  dd22.rsolve(dd21, dd22invdd21);
  // dd11 -= (dd12*dd22invdd21);
  // dd11.addMatrixProduct(1.0, dd12, dd22invdd21, -1.0);
  dd11 -= dd12.dot(dd22invdd21);

  return dd11;
}


double
ContinuumUniaxial::getInitialTangent()
{
  return initialTangent;
}

void  
ContinuumUniaxial::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"material\": " << theMaterial->getTag() << "}";
    return;
  }
  else {
    s << "ContinuumUniaxial, tag: " << this->getTag() << "\n";
    s << "\tWrapped material: "<< theMaterial->getTag() << "\n";
    
    theMaterial->Print(s, flag);
  }
}


int
ContinuumUniaxial::setParameter(const char **argv, int argc, Parameter &param)
{
  return theMaterial->setParameter(argv, argc, param);
}

double 
ContinuumUniaxial::getStressSensitivity(int gradIndex, bool conditional)
{
  const Vector &threeDstress = theMaterial->getStressSensitivity(gradIndex, conditional);

  double stress = threeDstress(0);

  const Matrix &threeDtangent = theMaterial->getTangent();

  static Vector dd12(5);
  dd12(0) = threeDtangent(0,1);
  dd12(1) = threeDtangent(0,2);
  dd12(2) = threeDtangent(0,3);
  dd12(3) = threeDtangent(0,4);
  dd12(4) = threeDtangent(0,5);

  static Matrix dd22(5,5);
  dd22(0,0) = threeDtangent(1,1);
  dd22(1,0) = threeDtangent(2,1);
  dd22(2,0) = threeDtangent(3,1);
  dd22(3,0) = threeDtangent(4,1);
  dd22(4,0) = threeDtangent(5,1);
  
  dd22(0,1) = threeDtangent(1,2);
  dd22(1,1) = threeDtangent(2,2);
  dd22(2,1) = threeDtangent(3,2);
  dd22(3,1) = threeDtangent(4,2);
  dd22(4,1) = threeDtangent(5,2);
  
  dd22(0,2) = threeDtangent(1,3);
  dd22(1,2) = threeDtangent(2,3);
  dd22(2,2) = threeDtangent(3,3);
  dd22(3,2) = threeDtangent(4,3);
  dd22(4,2) = threeDtangent(5,3);

  dd22(0,3) = threeDtangent(1,4);
  dd22(1,3) = threeDtangent(2,4);
  dd22(2,3) = threeDtangent(3,4);
  dd22(3,3) = threeDtangent(4,4);
  dd22(4,3) = threeDtangent(5,4);
  
  dd22(0,4) = threeDtangent(1,5);
  dd22(1,4) = threeDtangent(2,5);
  dd22(2,4) = threeDtangent(3,5);
  dd22(3,4) = threeDtangent(4,5);
  dd22(4,4) = threeDtangent(5,5);

  static Vector sigma2(5);
  sigma2(0) = threeDstress(1);
  sigma2(1) = threeDstress(2);
  sigma2(2) = threeDstress(3);
  sigma2(3) = threeDstress(4);
  sigma2(4) = threeDstress(5);

  static Vector dd22sigma2(5);
  dd22.Solve(sigma2,dd22sigma2);

  stress -= dd12^ dd22sigma2;

  return stress;
}


int 
ContinuumUniaxial::commitSensitivity(double depsdh, int gradIndex, int numGrads)
{
  static Vector dstraindh(6);

  const Matrix &threeDtangent = theMaterial->getTangent();

  static Matrix dd22(5,5);
  dd22(0,0) = threeDtangent(1,1);
  dd22(1,0) = threeDtangent(2,1);
  dd22(2,0) = threeDtangent(3,1);
  dd22(3,0) = threeDtangent(4,1);
  dd22(4,0) = threeDtangent(5,1);
  
  dd22(0,1) = threeDtangent(1,2);
  dd22(1,1) = threeDtangent(2,2);
  dd22(2,1) = threeDtangent(3,2);
  dd22(3,1) = threeDtangent(4,2);
  dd22(4,1) = threeDtangent(5,2);
  
  dd22(0,2) = threeDtangent(1,3);
  dd22(1,2) = threeDtangent(2,3);
  dd22(2,2) = threeDtangent(3,3);
  dd22(3,2) = threeDtangent(4,3);
  dd22(4,2) = threeDtangent(5,3);

  dd22(0,3) = threeDtangent(1,4);
  dd22(1,3) = threeDtangent(2,4);
  dd22(2,3) = threeDtangent(3,4);
  dd22(3,3) = threeDtangent(4,4);
  dd22(4,3) = threeDtangent(5,4);
  
  dd22(0,4) = threeDtangent(1,5);
  dd22(1,4) = threeDtangent(2,5);
  dd22(2,4) = threeDtangent(3,5);
  dd22(3,4) = threeDtangent(4,5);
  dd22(4,4) = threeDtangent(5,5);

  static Vector dd21(5);
  dd21(0) = threeDtangent(1,0);
  dd21(1) = threeDtangent(2,0);
  dd21(2) = threeDtangent(3,0);
  dd21(3) = threeDtangent(4,0);
  dd21(4) = threeDtangent(5,0);
  
  static Vector sigma2(5);
  sigma2.addVector(0.0, dd21, -depsdh);

  const Vector &threeDstress = theMaterial->getStressSensitivity(gradIndex, true);

  sigma2(0) -= threeDstress(1);
  sigma2(1) -= threeDstress(2);
  sigma2(2) -= threeDstress(3);
  sigma2(3) -= threeDstress(4);
  sigma2(4) -= threeDstress(5);

  //const Vector &threeDstress2 = theMaterial->getStressSensitivity(gradIndex, false);
  //sigma2(0) += threeDstress2(1);
  //sigma2(1) += threeDstress2(2);
  //sigma2(2) += threeDstress2(4);
  //sigma2(3) += threeDstress2(5);


  static Vector strain2(5);
  dd22.Solve(sigma2,strain2);


  dstraindh(0) = depsdh;
  dstraindh(1) = strain2(0);
  dstraindh(2) = strain2(1);
  dstraindh(3) = strain2(2);
  dstraindh(4) = strain2(3);
  dstraindh(5) = strain2(4);

  return theMaterial->commitSensitivity(dstraindh, gradIndex, numGrads);
}
