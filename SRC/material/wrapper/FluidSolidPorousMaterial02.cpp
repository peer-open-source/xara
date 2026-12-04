//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//                                                                  
// Written: ZHY
//
//
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <FluidSolidPorousMaterial02.h>
#include <Information.h>
#include <MaterialResponse.h>
#include <ID.h>
#include <Parameter.h>
#include <MultiYieldSurface.h>
#include <cstring>

Vector FluidSolidPorousMaterial02::workV3(3);
Vector FluidSolidPorousMaterial02::workV6(6);
Matrix FluidSolidPorousMaterial02::workM3(3,3);
Matrix FluidSolidPorousMaterial02::workM6(6,6);


FluidSolidPorousMaterial02::FluidSolidPorousMaterial02 (int tag, int nd, NDMaterial &soilMat,
                            double combinedBulkModul, double atm)
 : NDMaterial(tag, ND_TAG_FluidSolidPorousMaterial)
 , m_data{}
{
  if (combinedBulkModul < 0) {
    opserr << "WARNING:FluidSolidPorousMaterial02::FluidSolidPorousMaterial02: combinedBulkModulus < 0" << endln;
    opserr << "Will reset to 0." <<endln;
    combinedBulkModul = 0.;
  }

  m_data.ndm = nd;
  m_data.loadStage = 0;  //default
  m_data.combinedBulkModulus = combinedBulkModul;
  m_data.pAtm = atm;

  theSoilMaterial = soilMat.getCopy();
  theSoilCommittedStress = theSoilMaterial->getStress();
  theSoilCommittedStrain = theSoilMaterial->getStrain();

  trialExcessPressure = currentExcessPressure = 0.;
  trialVolumeStrain = currentVolumeStrain = 0.;
  initMaxPress = 0.;
  e2p = 0;
}
   

FluidSolidPorousMaterial02::FluidSolidPorousMaterial02() 
 : NDMaterial(0,ND_TAG_FluidSolidPorousMaterial)
 , m_data{}
 , e2p(0)
 , theSoilMaterial(nullptr)
{
  trialExcessPressure = currentExcessPressure = 0.;
  trialVolumeStrain = currentVolumeStrain = 0.;
  initMaxPress = 0.;
}


FluidSolidPorousMaterial02::FluidSolidPorousMaterial02(const FluidSolidPorousMaterial02 & a)
 : NDMaterial(a.getTag(),ND_TAG_FluidSolidPorousMaterial), m_data(a.m_data)
{
  theSoilMaterial = a.theSoilMaterial->getCopy();
  trialExcessPressure = a.trialExcessPressure;
  currentExcessPressure = a.currentExcessPressure;
  trialVolumeStrain = a.trialVolumeStrain;
  currentVolumeStrain = a.currentVolumeStrain;
  initMaxPress = a.initMaxPress;
  e2p = a.e2p;
}


FluidSolidPorousMaterial02::~FluidSolidPorousMaterial02()
{
  if (theSoilMaterial != nullptr)
    delete theSoilMaterial;
}


int
FluidSolidPorousMaterial02::setTrialStrain(const Vector &strain)
{
  int ndm = m_data.ndm;
  assert((ndm==2 && strain.Size()==3) || (ndm==3 && strain.Size()==6));
  
  if (ndm==2 && strain.Size()==3)
    trialVolumeStrain = strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
    trialVolumeStrain = strain[0]+strain[1]+strain[2];

  return theSoilMaterial->setTrialStrain(strain);
}


int
FluidSolidPorousMaterial02::setTrialStrain(const Vector &strain, const Vector &rate)
{
  int ndm = m_data.ndm;

  if (ndm==2 && strain.Size()==3)
    trialVolumeStrain = strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
    trialVolumeStrain = strain[0]+strain[1]+strain[2];
  else {
    opserr << "Fatal:FluidSolidPorousMaterial02:: Material dimension is: " << ndm << endln;
    opserr << "But strain vector size is: " << strain.Size() << "\n";
    return -1;
  }

  return theSoilMaterial->setTrialStrain(strain);
}


int 
FluidSolidPorousMaterial02::setTrialStrainIncr(const Vector &strain)
{
  int ndm = m_data.ndm;

  if (ndm==2 && strain.Size()==3)
    trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
    trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1]+strain[2];
  else {
    opserr << "Fatal:FluidSolidPorousMaterial02:: Material dimension is: " << ndm << endln;
    opserr << "But strain vector size is: " << strain.Size() << endln;
    return -1;
  }

  return theSoilMaterial->setTrialStrainIncr(strain);
}


int
FluidSolidPorousMaterial02::setTrialStrainIncr(const Vector &strain, const Vector &rate)
{
  int ndm = m_data.ndm;

  if (ndm==2 && strain.Size()==3)
    trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
    trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1]+strain[2];
  else {
    opserr << "Fatal:FluidSolidPorousMaterial02:: Material dimension is: " << ndm << endln;
    opserr << "But strain vector size is: " << strain.Size() << endln;
    return -1;
  }

  return theSoilMaterial->setTrialStrainIncr(strain);
}


const Matrix & 
FluidSolidPorousMaterial02::getTangent()
{
  int ndm = m_data.ndm;
  int loadStage = m_data.loadStage;
  double combinedBulkModulus = m_data.combinedBulkModulus;

  Matrix *workM = (ndm == 2) ? &workM3 : &workM6;

  *workM = theSoilMaterial->getTangent();

  if (loadStage != 0) { 
    for (int i=0; i<ndm; i++) 
      for (int j=0; j<ndm; j++) 
        (*workM)(i,j) = (*workM)(i,j) + combinedBulkModulus;
  }

  return *workM;
}

const Matrix & 
FluidSolidPorousMaterial02::getInitialTangent()
{
  int ndm = m_data.ndm;

  Matrix *workM = (ndm == 2) ? &workM3 : &workM6;

  *workM = theSoilMaterial->getInitialTangent();

  return *workM;
}

double
FluidSolidPorousMaterial02::getRho()
{
  return theSoilMaterial->getRho();
}

const Vector &
FluidSolidPorousMaterial02::getStress()
{
  int ndm = m_data.ndm;
  int loadStage = m_data.loadStage;
  double combinedBulkModulus = m_data.combinedBulkModulus;
  
  Vector *workV = (ndm == 2) ? &workV3 : &workV6;
  
  *workV = theSoilMaterial->getStress();
  
  if (loadStage != 0) { 
    if (e2p==0) {
      e2p = 1;
      initMaxPress = ((*workV)[0] < (*workV)[1]) ? (*workV)[0] : (*workV)[1]; 
      if (ndm == 3)
        initMaxPress = (initMaxPress < (*workV)[2]) ? initMaxPress : (*workV)[2];
    }
    trialExcessPressure = currentExcessPressure;
    trialExcessPressure += (trialVolumeStrain - currentVolumeStrain) * combinedBulkModulus;
    if (trialExcessPressure > m_data.pAtm-initMaxPress) 
      trialExcessPressure = m_data.pAtm-initMaxPress;
    //if (trialExcessPressure < initMaxPress)
    //    trialExcessPressure = initMaxPress;
    for (int i=0; i<ndm; i++) 
      (*workV)[i] += trialExcessPressure;
  }
  
  return *workV;
}


int
FluidSolidPorousMaterial02::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 2)
    return theSoilMaterial->setParameter(argv, argc, param);
  
  int matTag = std::atoi(argv[1]);
  if (this->getTag() == matTag) {

    if (std::strcmp(argv[0],"updateMaterialStage") == 0) 
      return param.addObject(1, this);
    else if (std::strcmp(argv[0],"combinedBulkModulus") == 0) 
      return param.addObject(2, this);  
  }

  return theSoilMaterial->setParameter(argv, argc, param);
}

int
FluidSolidPorousMaterial02::updateParameter(int responseID, Information &info)
{
  if (responseID == 1) {
    m_data.loadStage = info.theInt;
  }
  else if (responseID == 2) {
    m_data.combinedBulkModulus=info.theDouble;
  }

  return 0;
}


const Vector &
FluidSolidPorousMaterial02::getCommittedStress()
{
  return theSoilCommittedStress;
}


const Vector &
FluidSolidPorousMaterial02::getCommittedStrain()
{
  return theSoilCommittedStrain;
}


const Vector & 
FluidSolidPorousMaterial02::getCommittedPressure()
{
  int ndm = m_data.ndm;

  static Vector temp(2);
  
  temp[0] = currentExcessPressure;
  temp[1] = temp[0]/initMaxPress;
  
  return temp;
}


const Vector & 
FluidSolidPorousMaterial02::getStrain()
{
  return theSoilMaterial->getStrain();
}


int 
FluidSolidPorousMaterial02::commitState()
{
  int loadStage = m_data.loadStage;

  currentVolumeStrain = trialVolumeStrain;
  if (loadStage != 0) 
      currentExcessPressure = trialExcessPressure;
  else
      currentExcessPressure = 0.;

  int res = theSoilMaterial->commitState();
  theSoilCommittedStress = theSoilMaterial->getStress();
  theSoilCommittedStrain = theSoilMaterial->getStrain();
  return res;
}


int FluidSolidPorousMaterial02::revertToLastCommit()
{
  return theSoilMaterial->revertToLastCommit();
}

int FluidSolidPorousMaterial02::revertToStart()
{
  return theSoilMaterial->revertToStart();
}

NDMaterial * 
FluidSolidPorousMaterial02::getCopy ()
{
  return new FluidSolidPorousMaterial02(*this);
}


NDMaterial * 
FluidSolidPorousMaterial02::getCopy(const char *code)
{
  if (std::strcmp(code,"FluidSolidPorous") == 0 || std::strcmp(code,"PlaneStrain") == 0 ||
      std::strcmp(code,"ThreeDimensional") == 0) {
    return new FluidSolidPorousMaterial02(*this);
  }

  return 0;
}


const char * 
FluidSolidPorousMaterial02::getType() const
{
  int ndm = m_data.ndm;

  return (ndm == 2) ? "PlaneStrain" : "ThreeDimensional";
}


int 
FluidSolidPorousMaterial02::getOrder() const
{
  int ndm = m_data.ndm;

  return (ndm == 2) ? 3 : 6;
}



Response*
FluidSolidPorousMaterial02::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  if (std::strcmp(argv[0],"stress") == 0 || std::strcmp(argv[0],"stresses") == 0)
    return new MaterialResponse(this, 1, this->getCommittedStress());
  
  else if (std::strcmp(argv[0],"strain") == 0 || std::strcmp(argv[0],"strains") == 0)
    return new MaterialResponse(this, 2, this->getCommittedStrain());
  
  else if (std::strcmp(argv[0],"tangent") == 0)
    return new MaterialResponse(this, 3, this->getTangent());
  
  else if (std::strcmp(argv[0],"backbone") == 0)
    return theSoilMaterial->setResponse(argv, argc, output);
  
  else if (std::strcmp(argv[0],"pressure") == 0)
    return new MaterialResponse(this, 5, this->getCommittedPressure());
  
  else
    return 0;
}


int FluidSolidPorousMaterial02::getResponse(int responseID, Information &matInfo)
{
  switch (responseID) {
  case 1:
    return matInfo.setVector(this->getCommittedStress());
    
  case 2:
    return matInfo.setVector(this->getCommittedStrain());
    
  case 3:
    return matInfo.setMatrix(this->getTangent());
    
  case 4:
    return theSoilMaterial->getResponse(responseID, matInfo);
    
  case 5:
    return matInfo.setVector(this->getCommittedPressure());
    
  default:
    return -1;
  }
}


void 
FluidSolidPorousMaterial02::Print(OPS_Stream &s, int flag )
{
  // TODO: impolement better JSON
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT
      << "{"
      << "\"name\": " << this->getTag() << ", "
      << "\"type\": \"" << this->getClassType() << "\", "
      << "\"stage\": " <<  m_data.loadStage
      << "}";
    return;
  }
  else
    s << "FluidSolidPorousMaterial02" << "\n";
}

