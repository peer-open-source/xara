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
// Generic Plate Fiber Material
//
// Modified for SIF modelling by Liming Jiang [http://openseesforfire.github.io]
//
// Ed "C++" Love
//
#include <PlateFiberMaterialThermal.h>
#include <Logging.h>

//static vector and matrices
Vector PlateFiberMaterialThermal::stress(5);
Matrix PlateFiberMaterialThermal::tangent(5, 5);

//null constructor
PlateFiberMaterialThermal::PlateFiberMaterialThermal()
 : NDMaterial(0, ND_TAG_PlateFiberMaterialThermal), strain(5)
{
}


//full constructor
PlateFiberMaterialThermal::PlateFiberMaterialThermal(int tag, NDMaterial& the3DMaterial)
 : NDMaterial(tag, ND_TAG_PlateFiberMaterialThermal), strain(5)
{
  theMaterial = the3DMaterial.getCopy("3DThermal");

  Tstrain22 = 0.0;
  Cstrain22 = 0.0;
  Cstrain1  = 0.0;
  Cstrain2  = 0.0;
  Cstrain12 = 0.0;
  Ctemp     = 0.0;
  Ttemp     = 0.0;
}


//destructor
PlateFiberMaterialThermal::~PlateFiberMaterialThermal()
{
  delete theMaterial; 
}


NDMaterial*
PlateFiberMaterialThermal::getCopy()
{
  PlateFiberMaterialThermal* clone; //new instance of this class

  clone = new PlateFiberMaterialThermal(this->getTag(), *theMaterial); //make the copy

  clone->Tstrain22 = this->Tstrain22;
  clone->Cstrain22 = this->Cstrain22;
  clone->Cstrain1  = this->Cstrain1;
  clone->Cstrain2  = this->Cstrain2;
  clone->Ctemp     = this->Ctemp;
  clone->Ttemp     = this->Ttemp;
  return clone;
}


NDMaterial*
PlateFiberMaterialThermal::getCopy(const char* type)
{
  return this->getCopy();
}


int
PlateFiberMaterialThermal::getOrder() const
{
  return 5;
}


const char*
PlateFiberMaterialThermal::getType() const
{
  return "PlateFiber";
}


//swap history variables
int
PlateFiberMaterialThermal::commitState()
{
  Cstrain22 = Tstrain22;
  Ctemp     = Ttemp;
  return theMaterial->commitState();
}


int
PlateFiberMaterialThermal::revertToLastCommit()
{
  Tstrain22 = Cstrain22;
  Ttemp     = Ctemp;
  return theMaterial->revertToLastCommit();
}


int
PlateFiberMaterialThermal::revertToStart()
{
  this->Tstrain22 = 0.0;
  this->Cstrain22 = 0.0;

  return theMaterial->revertToStart();
}


//mass per unit volume
double
PlateFiberMaterialThermal::getRho()
{
  return theMaterial->getRho();
}


//receive the strain
int
PlateFiberMaterialThermal::setTrialStrain(const Vector& strainFromElement)
{
  static const double tolerance = 1.0e-08;
  double dd22stiff, Stress22, strain33incr, stress1, stress2;

  this->strain(0) = strainFromElement(0); //11
  this->strain(1) = strainFromElement(1); //22
  this->strain(2) = strainFromElement(2); //12
  this->strain(3) = strainFromElement(3); //23
  this->strain(4) = strainFromElement(4); //31
  double strain11 = this->strain(0);
  double strain22 = this->strain(1);
  double strain12 = this->strain(2);
  double strain23 = this->strain(3);
  double strain31 = this->strain(4);
  static Vector outOfPlaneStress(1);
  static Vector strainIncrement(1);
  static Vector threeDstress(6);
  static Vector threeDstrain(6);
  static Matrix threeDtangent(6, 6);
  static Vector threeDstressCopy(6);

  static Matrix threeDtangentCopy(6, 6);
  static Matrix dd22(1, 1);

  Ttemp = theMaterial->getTempAndElong()(0);

  double norm;
  int count = 0;
  // newton loop to solve for out-of-plane strains
  do {

    //set three dimensional strain
    threeDstrain(0) = this->strain(0);
    threeDstrain(1) = this->strain(1);

    threeDstrain(2) = this->Tstrain22;

    threeDstrain(3) = this->strain(2);
    threeDstrain(4) = this->strain(3);
    threeDstrain(5) = this->strain(4);

    //  if (threeDstrain(2)>0.005||strain2>0.01||strain2<-0.01){
    //         opserr<<threeDstrain(2)<<"  strain22 "<< strain2<<endln;
    //         threeDstrain(2) =Cstrain22;
    //  }

    if (theMaterial->setTrialStrain(threeDstrain) < 0) {
      // opserr << "PlateFiberMaterialThermal::setTrialStrain - material failed in setTrialStrain() with strain " << threeDstrain;
      return -1;
    }

    //three dimensional stress
    threeDstress = theMaterial->getStress();

    //three dimensional tangent
    threeDtangent = theMaterial->getTangent();

    //NDmaterial strain order          = 11, 22, 33, 12, 23, 31
    //PlateFiberMaterialThermal strain order =  11, 22, 12, 23, 31, 33

    //swap matrix indices to sort out-of-plane components
    for (int i = 0; i < 6; i++) {

      int ii = this->indexMap(i);

      threeDstressCopy(ii) = threeDstress(i);

      for (int j = 0; j < 6; j++) {

        int jj = this->indexMap(j);

        threeDtangentCopy(ii, jj) = threeDtangent(i, j);

      } //end for j

    } //end for i


    //partitioned stresses and tangent

    outOfPlaneStress(0) = threeDstress(2);

    dd22(0, 0) = threeDtangentCopy(5, 5);

    dd22stiff = dd22(0, 0);
    Stress22  = outOfPlaneStress(0);
    stress1   = threeDstress(0);
    stress2   = threeDstress(1);
    //set norm
    norm = outOfPlaneStress.Norm();

    //int Solve(const Vector &V, Vector &res) const;
    //int Solve(const Matrix &M, Matrix &res) const;
    //condensation
    //static PlaneStress(1);
    double deltaStrain1  = this->strain(0) - Cstrain1;
    double deltaStrain2  = this->strain(1) - Cstrain2;
    double deltaStrain12 = this->strain(1) - Cstrain12;
    //double Incrstrain22 = (threeDtangent(2,0)*deltaStrain1+threeDtangent(2,1)*deltaStrain2+threeDtangent(2,3)*deltaStrain12
    //+outOfPlaneStress(0))/threeDtangent(2,2);
    dd22.Solve(outOfPlaneStress, strainIncrement);

    // Update
    // if( (Ttemp-Ctemp)<tolerance){
    this->Tstrain22 -= strainIncrement(0);
    //this->Tstrain22 -= Incrstrain22;
    // if(count>5&&count<10){
    //this->Tstrain22 += strainIncrement(0);
    //}

    count++;
  } while (norm > tolerance && count < 10);

  Ctemp    = Ttemp;
  Cstrain1 = this->strain(0);
  Cstrain2 = this->strain(1);
  return 0;
}


const Vector&
PlateFiberMaterialThermal::getStrain()
{
  return this->strain;
}


const Vector&
PlateFiberMaterialThermal::getStress()
{
  const Vector& threeDstress = theMaterial->getStress();
  static Vector threeDstressCopy(6);

  //swap matrix indices to sort out-of-plane components
  int i, ii;
  for (i = 0; i < 6; i++) {

    ii = this->indexMap(i);

    threeDstressCopy(ii) = threeDstress(i);

  } //end for i

  for (i = 0; i < 5; i++)
    this->stress(i) = threeDstressCopy(i);

  return this->stress;
}

const Matrix&
PlateFiberMaterialThermal::getTangent()
{
  static Matrix dd11(5, 5);
  static Matrix dd12(5, 1);
  static Matrix dd21(1, 5);
  static Matrix dd22(1, 1);
  static Matrix dd22invdd21(1, 5);

  static Matrix threeDtangentCopy(6, 6);
  const Matrix& threeDtangent = theMaterial->getTangent();

  //swap matrix indices to sort out-of-plane components
  int i, j, ii, jj;
  for (i = 0; i < 6; i++) {

    ii = this->indexMap(i);

    for (j = 0; j < 6; j++) {

      jj = this->indexMap(j);

      threeDtangentCopy(ii, jj) = threeDtangent(i, j);

    } //end for j

  } //end for i

  dd22(0, 0) = threeDtangentCopy(5, 5);

  for (i = 0; i < 5; i++) {

    dd12(i, 0) = threeDtangentCopy(i, 5);
    dd21(0, i) = threeDtangentCopy(5, i);

    for (int j = 0; j < 5; j++)
      dd11(i, j) = threeDtangentCopy(i, j);

  } //end for i

  //int Solve(const Vector &V, Vector &res) const;
  //int Solve(const Matrix &M, Matrix &res) const;
  //condensation
  dd22.Solve(dd21, dd22invdd21);
  this->tangent = dd11;
  this->tangent -= (dd12 * dd22invdd21);

  return this->tangent;
}

double
PlateFiberMaterialThermal::getThermalTangentAndElongation(double& TempT, double& ET, double& Elong)
{

  theMaterial->setThermalTangentAndElongation(TempT, ET, Elong);
  return 0;
}

const Vector&
PlateFiberMaterialThermal::getTempAndElong()
{
  //return theMaterial->getTempAndElong( );
  static Vector returnedVec = Vector(2);
  returnedVec(0)            = theMaterial->getTempAndElong()(0);
  returnedVec(1)            = theMaterial->getTempAndElong()(1);
  return returnedVec;
}


const Matrix&
PlateFiberMaterialThermal::getInitialTangent()
{
  opserr << "PlateFiberMaterialThermal::getInitialTangent() - not yet implemented\n";
  return this->getTangent();
}


int
PlateFiberMaterialThermal::indexMap(int i)
{
  int ii;

  switch (i + 1) { //add 1 for standard vector indices

  case 1:  ii = 1; break;

  case 2:  ii = 2; break;

  case 3:  ii = 6; break;

  case 4:  ii = 3; break;

  case 5:  ii = 4; break;

  case 6:  ii = 5; break;

  default: ii = 1; break;

  } //end switch

  ii--;

  return ii;
}


void
PlateFiberMaterialThermal::Print(OPS_Stream& s, int flag)
{
  s << "General Plate Fiber Material \n";
  s << " Tag: " << this->getTag() << "\n";
  s << "using the 3D material : \n";

  theMaterial->Print(s, flag);

  return;
}

