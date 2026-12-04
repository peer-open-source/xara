// $Revision: 1.26 $
// $Date: 2010-06-12 18:07:00 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/soil/FluidSolidPorousMaterial.cpp,v $
                                                                        
// Written: ZHY

//
// FluidSolidPorousMaterial.cpp
// -------------------
//
#include <math.h>
#include <stdlib.h>
#include <FluidSolidPorousMaterial.h>
#include <Information.h>
#include <MaterialResponse.h>
#include <ID.h>
#include <Parameter.h>
#include <MultiYieldSurface.h>

#include <string.h>

int* FluidSolidPorousMaterial::loadStagex = 0;
int* FluidSolidPorousMaterial::ndmx = 0;
double* FluidSolidPorousMaterial::combinedBulkModulusx = 0;
int FluidSolidPorousMaterial::matCount = 0;
double FluidSolidPorousMaterial::pAtm = 101;

Vector FluidSolidPorousMaterial::workV3(3);
Vector FluidSolidPorousMaterial::workV6(6);
Matrix FluidSolidPorousMaterial::workM3(3,3);
Matrix FluidSolidPorousMaterial::workM6(6,6);


FluidSolidPorousMaterial::FluidSolidPorousMaterial (int tag, int nd, NDMaterial &soilMat,
                            double combinedBulkModul, double atm)
 : NDMaterial(tag, ND_TAG_FluidSolidPorousMaterial)
{
  if (combinedBulkModul < 0) {
    opserr << "WARNING:FluidSolidPorousMaterial::FluidSolidPorousMaterial: combinedBulkModulus < 0" << endln;
    opserr << "Will reset to 0." <<endln;
    combinedBulkModul = 0.;
  }

  if (matCount%20 == 0) {
    int * temp1 = loadStagex;
    int * temp2 = ndmx;
    double * temp3 = combinedBulkModulusx;
    loadStagex = new int[matCount+20];
    ndmx = new int[matCount+20];
    combinedBulkModulusx = new double[matCount+20];
    for (int i=0; i<matCount; i++) {
      loadStagex[i] = temp1[i];
      ndmx[i] = temp2[i];
      combinedBulkModulusx[i] = temp3[i];
    }
    if (matCount > 0) {
      delete [] temp1; delete [] temp2; delete [] temp3;
    }
  }
  
  ndmx[matCount] = nd;
  loadStagex[matCount] = 0;  //default
  combinedBulkModulusx[matCount] = combinedBulkModul;
  matN = matCount;
  matCount ++;
  pAtm = atm;

  theSoilMaterial = soilMat.getCopy();
  theSoilCommittedStress = theSoilMaterial->getStress();
  theSoilCommittedStrain = theSoilMaterial->getStrain();

  trialExcessPressure = currentExcessPressure = 0.;
  trialVolumeStrain = currentVolumeStrain = 0.;
  initMaxPress = 0.;
  e2p = 0;
}
   

FluidSolidPorousMaterial::FluidSolidPorousMaterial () 
 : NDMaterial(0,ND_TAG_FluidSolidPorousMaterial), theSoilMaterial(0)
{
  trialExcessPressure = currentExcessPressure = 0.;
  trialVolumeStrain = currentVolumeStrain = 0.;
  initMaxPress = 0.;
  e2p = 0;
}


FluidSolidPorousMaterial::FluidSolidPorousMaterial (const FluidSolidPorousMaterial & a)
 : NDMaterial(a.getTag(),ND_TAG_FluidSolidPorousMaterial)
{
  matN = a.matN;
  theSoilMaterial = a.theSoilMaterial->getCopy();
  trialExcessPressure = a.trialExcessPressure;
  currentExcessPressure = a.currentExcessPressure;
  trialVolumeStrain = a.trialVolumeStrain;
  currentVolumeStrain = a.currentVolumeStrain;
  initMaxPress = a.initMaxPress;
  e2p = a.e2p;
}


FluidSolidPorousMaterial::~FluidSolidPorousMaterial()
{
  if (theSoilMaterial != nullptr)
    delete theSoilMaterial;
}


int
FluidSolidPorousMaterial::setTrialStrain (const Vector &strain)
{
  int ndm = ndmx[matN];
  assert((ndm==2 && strain.Size()==3) || (ndm==3 && strain.Size()==6));
  
  if (ndm==2 && strain.Size()==3)
    trialVolumeStrain = strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
    trialVolumeStrain = strain[0]+strain[1]+strain[2];

  return theSoilMaterial->setTrialStrain(strain);
}


int
FluidSolidPorousMaterial::setTrialStrain(const Vector &strain, const Vector &rate)
{
  int ndm = ndmx[matN];

  if (ndm==2 && strain.Size()==3)
    trialVolumeStrain = strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
    trialVolumeStrain = strain[0]+strain[1]+strain[2];
  else {
    opserr << "Fatal:FluidSolidPorousMaterial:: Material dimension is: " << ndm << endln;
    opserr << "But strain vector size is: " << strain.Size() << "\n";
    return -1;
  }

  return theSoilMaterial->setTrialStrain(strain);
}


int 
FluidSolidPorousMaterial::setTrialStrainIncr(const Vector &strain)
{
  int ndm = ndmx[matN];

  if (ndm==2 && strain.Size()==3)
      trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
      trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1]+strain[2];
  else {
      opserr << "Fatal:FluidSolidPorousMaterial:: Material dimension is: " << ndm << endln;
      opserr << "But strain vector size is: " << strain.Size() << endln;
      return -1;
  }

  return theSoilMaterial->setTrialStrainIncr(strain);
}


int
FluidSolidPorousMaterial::setTrialStrainIncr(const Vector &strain, const Vector &rate)
{
  int ndm = ndmx[matN];

  if (ndm==2 && strain.Size()==3)
    trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1];
  else if (ndm==3 && strain.Size()==6)
    trialVolumeStrain = currentVolumeStrain + strain[0]+strain[1]+strain[2];
  else {
    opserr << "Fatal:FluidSolidPorousMaterial:: Material dimension is: " << ndm << endln;
    opserr << "But strain vector size is: " << strain.Size() << endln;
    return -1;
  }

  return theSoilMaterial->setTrialStrainIncr(strain);
}


const Matrix & 
FluidSolidPorousMaterial::getTangent()
{
  int ndm = ndmx[matN];
  int loadStage = loadStagex[matN];
  double combinedBulkModulus = combinedBulkModulusx[matN];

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
FluidSolidPorousMaterial::getInitialTangent()
{
  int ndm = ndmx[matN];

  Matrix *workM = (ndm == 2) ? &workM3 : &workM6;

  *workM = theSoilMaterial->getInitialTangent();

  return *workM;
}

double FluidSolidPorousMaterial::getRho()
{
  return theSoilMaterial->getRho();
}

const Vector & FluidSolidPorousMaterial::getStress()
{
  int ndm = ndmx[matN];
  int loadStage = loadStagex[matN];
  double combinedBulkModulus = combinedBulkModulusx[matN];
  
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
    if (trialExcessPressure > pAtm-initMaxPress) 
      trialExcessPressure = pAtm-initMaxPress;
    //if (trialExcessPressure < initMaxPress)
    //    trialExcessPressure = initMaxPress;
    for (int i=0; i<ndm; i++) 
      (*workV)[i] += trialExcessPressure;
  }
  
  return *workV;
}


int FluidSolidPorousMaterial::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 2)
    return theSoilMaterial->setParameter(argv, argc, param);
  
  int matTag = atoi(argv[1]);
  if (this->getTag() == matTag) {

    if (strcmp(argv[0],"updateMaterialStage") == 0) 
        return param.addObject(1, this);
    else if (strcmp(argv[0],"combinedBulkModulus") == 0) 
      return param.addObject(2, this);  
  }

  return theSoilMaterial->setParameter(argv, argc, param);
}

int
FluidSolidPorousMaterial::updateParameter(int responseID, Information &info)
{
  if (responseID == 1) {
    loadStagex[matN] = info.theInt;
  }
  else if (responseID == 2) {
    combinedBulkModulusx[matN]=info.theDouble;
  }

  return 0;
}


const Vector & 
FluidSolidPorousMaterial::getCommittedStress()
{
  return theSoilCommittedStress;
}


const Vector & 
FluidSolidPorousMaterial::getCommittedStrain()
{
  return theSoilCommittedStrain;
}


const Vector & 
FluidSolidPorousMaterial::getCommittedPressure()
{
  int ndm = ndmx[matN];

  static Vector temp(2);
  
  temp[0] = currentExcessPressure;
  temp[1] = temp[0]/initMaxPress;
  
  return temp;
}


const Vector & 
FluidSolidPorousMaterial::getStrain()
{
  return theSoilMaterial->getStrain();
}


int 
FluidSolidPorousMaterial::commitState()
{
  int loadStage = loadStagex[matN];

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


int FluidSolidPorousMaterial::revertToLastCommit()
{
  return theSoilMaterial->revertToLastCommit();
}

int FluidSolidPorousMaterial::revertToStart()
{
  return theSoilMaterial->revertToStart();
}

NDMaterial * 
FluidSolidPorousMaterial::getCopy ()
{
  return new FluidSolidPorousMaterial(*this);
}


NDMaterial * 
FluidSolidPorousMaterial::getCopy(const char *code)
{
  if (strcmp(code,"FluidSolidPorous") == 0 || strcmp(code,"PlaneStrain") == 0 ||
      strcmp(code,"ThreeDimensional") == 0) {
    return new FluidSolidPorousMaterial(*this);
  }

  return 0;
}


const char * 
FluidSolidPorousMaterial::getType() const
{
  int ndm = ndmx[matN];

  return (ndm == 2) ? "PlaneStrain" : "ThreeDimensional";
}


int 
FluidSolidPorousMaterial::getOrder() const
{
  int ndm = ndmx[matN];

  return (ndm == 2) ? 3 : 6;
}



Response*
FluidSolidPorousMaterial::setResponse (const char **argv, int argc, OPS_Stream &output)
{
  if (strcmp(argv[0],"stress") == 0 || strcmp(argv[0],"stresses") == 0)
    return new MaterialResponse(this, 1, this->getCommittedStress());
  
  else if (strcmp(argv[0],"strain") == 0 || strcmp(argv[0],"strains") == 0)
    return new MaterialResponse(this, 2, this->getCommittedStrain());
  
  else if (strcmp(argv[0],"tangent") == 0)
    return new MaterialResponse(this, 3, this->getTangent());
  
  else if (strcmp(argv[0],"backbone") == 0)
    return theSoilMaterial->setResponse(argv, argc, output);
  
  else if (strcmp(argv[0],"pressure") == 0)
    return new MaterialResponse(this, 5, this->getCommittedPressure());
  
  else
    return 0;
}


int FluidSolidPorousMaterial::getResponse (int responseID, Information &matInfo)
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
FluidSolidPorousMaterial::Print(OPS_Stream &s, int flag )
{
  // TODO: impolement better JSON
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT
      << "{"
      << "\"name\": " << this->getTag() << ", "
      << "\"type\": \"" << this->getClassType() << "\", "
      << "\"stage\": " <<  loadStagex[matN] 
      << "}";
    return;
  }
  else
    s << "FluidSolidPorousMaterial" << "\n";
}

