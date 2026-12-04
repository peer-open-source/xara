//===----------------------------------------------------------------------===//
//
// MisesMultiyield01.cpp
// -------------------
//
// [1] Z. Yang, “Numerical modeling of earthquake site response including dilation and liquefaction,” Ph.D., Columbia University, United States -- New York, 2000. Accessed: Jul. 03, 2026. [Online]. Available: https://www.proquest.com/docview/304601363/abstract/91319D2FBA7B4EBAPQ/1
//
// [2] J.-H. Prévost, A. Asce, and R. Fellow, 
//     "Anisotropic Undrained Stress-Strain Behavior of Clays,” 1978.
//
// Written: ZHY
// Created: August 2000
// Last Modified: September 2009
//
//===----------------------------------------------------------------------===//
//
#include <cmath>
#include <stdlib.h>
#include "MisesMultiyield01.h"
#include <Information.h>
#include <ID.h>
#include <MaterialResponse.h>
#include <Parameter.h>
#include <string.h>
#include <MultiYieldSurface.h>
#include <material/ND_TAG.h>

Matrix MisesMultiyield01::theTangent(6,6);
T2Vector MisesMultiyield01::subStrainRate;


MisesMultiyield01::MisesMultiyield01(int tag, 
                int /*nd*/,
                double r,
                double Gref,
                double Kref,
                double cohesi,
                double peakShearStra,
                double frictionAng, double refPress, double pressDependCoe,
                int numberOfYieldSurf, 
                double * gredu
)
 : NDMaterial(tag, ND_TAG_MisesMultiyield01)
 , m_data{}
 , currentStress(), trialStress(), currentStrain(), strainRate()
{
  m_data.loadStage = 1;   // default; different from PressureIndependMultiYield
  m_data.frictionAngle    = frictionAng;
  m_data.peakShearStrain  = peakShearStra;
  m_data.refPressure      = -refPress;  // compression is negative
  m_data.cohesion         = cohesi;
  m_data.pressDependCoeff = pressDependCoe;
  m_data.numOfSurfaces    = numberOfYieldSurf;
  m_data.density = r;

  m_state.refShearModulus = Gref;
  m_state.refBulkModulus  = Kref;

  // record whether the material has already switched
  // from the elastic gravity stage to the plastic multi-yield stage.
  e2p = 0;

  m_pres.surfaces = new MultiYieldSurface[numberOfYieldSurf+1]; // first surface not used
  m_past.surfaces = new MultiYieldSurface[numberOfYieldSurf+1];
  m_pres.active_surface = m_past.active_surface = 0;

  mGredu = gredu;
  setUpSurfaces(gredu, cohesi);  // residualPress is calculated inside.
}


MisesMultiyield01::MisesMultiyield01(const MisesMultiyield01 & a)
 : NDMaterial(a.getTag(),ND_TAG_MisesMultiyield01), m_data(a.m_data),
   currentStress(a.currentStress), trialStress(a.trialStress),
  currentStrain(a.currentStrain), strainRate(a.strainRate)
{
  e2p = a.e2p;
  m_state = a.m_state;

  int numOfSurfaces = m_data.numOfSurfaces;

  m_past.active_surface = a.m_past.active_surface;
  m_pres.active_surface = a.m_pres.active_surface;

  m_pres.surfaces = new MultiYieldSurface[numOfSurfaces+1];  //first surface not used
  m_past.surfaces = new MultiYieldSurface[numOfSurfaces+1];
  for(int i=1; i<=numOfSurfaces; i++) {
    m_past.surfaces[i] = a.m_past.surfaces[i];
    m_pres.surfaces[i] = a.m_pres.surfaces[i];
  }
}


MisesMultiyield01::~MisesMultiyield01()
{
  if (m_pres.surfaces != 0) delete [] m_pres.surfaces;
  if (m_past.surfaces != 0) delete [] m_past.surfaces;
}


void 
MisesMultiyield01::elast2Plast()
{
  int loadStage = m_data.loadStage;
  double frictionAngle = m_data.frictionAngle;
  int numOfSurfaces = m_data.numOfSurfaces;

  if (loadStage != 1 || e2p == 1)
    return;

  e2p = 1;

  if (currentStress.volume() > 0. && frictionAngle > 0.) {
    currentStress.setData(currentStress.deviator(),0);
  }

  paramScaling();  // scale surface parameters corresponding to initial confinement

  // Active surface is 0, return
  if (currentStress.deviatorLength() == 0.) return;

  // Find active surface
  while (yieldFunc(currentStress, m_past.surfaces, ++m_past.active_surface) > 0) {
    if (m_past.active_surface == numOfSurfaces) {
      // opserr <<"WARNING: stress out of failure surface"<<endln;
      deviatorScaling(currentStress, m_past.surfaces, numOfSurfaces);
      initSurfaceUpdate();
      return;
    }
  }
  m_past.active_surface--;
  initSurfaceUpdate();
}


int
MisesMultiyield01::setTrialStrain(const Vector &strain)
{
  if (strain.Size() != 6) {
    opserr << "MisesMultiyield01::setTrialStrain requires a strain vector of size 6" << endln;
    return -1;
  }

  static Vector temp(6);
  temp = strain;
  //strainRate.setData(temp-currentStrain.t2Vector(1),1);
  temp -= currentStrain.t2Vector(1);
  strainRate.setData(temp, 1);

  return 0;
}


int
MisesMultiyield01::setTrialStrain(const Vector &strain, const Vector &rate)
{
  return setTrialStrain(strain);
}


int
MisesMultiyield01::setTrialStrainIncr(const Vector &strain)
{
  if (strain.Size() != 6) {
    opserr << "MisesMultiyield01::setTrialStrainIncr requires a strain vector of size 6" << endln;
    return -1;
  }

  static Vector temp(6);
  temp = strain;
  strainRate.setData(temp,1);
  return 0;
}


int
MisesMultiyield01::setTrialStrainIncr(const Vector &strain, const Vector &rate)
{
  return setTrialStrainIncr(strain);
}


const Matrix & 
MisesMultiyield01::getTangent()
{
  int loadStage = m_data.loadStage;

  if (loadStage == 1 && e2p == 0)
    elast2Plast();

  double Gref = m_state.refShearModulus;
  double Kref = m_state.refBulkModulus;

  if (loadStage != 1) {  //linear elastic
    for (int i=0;i<6;i++) {
      for (int j=0;j<6;j++) {
        theTangent(i,j) = 0.;
        if (i==j)
          theTangent(i,j) += Gref;
        if (i<3 && j<3 && i==j)
          theTangent(i,j) += Gref;
        if (i<3 && j<3)
          theTangent(i,j) += (Kref - 2.*Gref/3.);
      }
    }
  }
  else {
    double coeff;
    static Vector devia(6);

    /*if (m_past.active_surface > 0) {
      //devia = currentStress.deviator()-m_past.surfaces[m_past.active_surface].center();
      devia = currentStress.deviator();
      devia -= m_past.surfaces[m_past.active_surface].center();

      double size = m_past.surfaces[m_past.active_surface].size();
      double plastModul = m_past.surfaces[m_past.active_surface].modulus();
      coeff = 6.*Gref*Gref/(2.*Gref + plastModul)/size/size;
    }*/
  
    if (m_pres.active_surface > 0) {
      //devia = currentStress.deviator()-m_past.surfaces[m_past.active_surface].center();
      devia = trialStress.deviator();
      devia -= m_pres.surfaces[m_pres.active_surface].center();

      double Y          = m_pres.surfaces[m_pres.active_surface].size();
      double plastModul = m_pres.surfaces[m_pres.active_surface].modulus();
      coeff = 6.*Gref*Gref/(2.*Gref + plastModul)/(Y*Y);
    }
    else {
      coeff = 0.;
    }

    for (int i=0;i<6;i++) {
      for (int j=0;j<6;j++) {
        theTangent(i,j) = - coeff*devia[i]*devia[j];
        if (i==j)
          theTangent(i,j) += Gref;
        if (i<3 && j<3 && i==j)
          theTangent(i,j) += Gref;
        if (i<3 && j<3)
          theTangent(i,j) += (Kref - 2.*Gref/3.);
      }
    }
  }

  return theTangent;
}


const Matrix & 
MisesMultiyield01::getInitialTangent()
{
  const double Gref = m_state.refShearModulus;
  const double Kref = m_state.refBulkModulus;
  for (int i=0;i<6;i++) {
    for (int j=0;j<6;j++) {
      theTangent(i,j) = 0.;
      if (i==j)
        theTangent(i,j) += Gref;
      if (i<3 && j<3 && i==j)
        theTangent(i,j) += Gref;
      if (i<3 && j<3)
        theTangent(i,j) += (Kref - 2.*Gref/3.);
    }
  }
  return theTangent;
}


const Vector & 
MisesMultiyield01::getStress()
{
  const int loadStage = m_data.loadStage;
  const int nys = m_data.numOfSurfaces;

  if (loadStage == 1 && e2p == 0)
    elast2Plast();

  if (loadStage != 1) {
    // forced linear elastic

    //trialStrain.setData(currentStrain.t2Vector() + strainRate.t2Vector());
    getTangent();
    static Vector a(6);
    a = currentStress.t2Vector();
    a.addMatrixVector(1.0, theTangent, strainRate.t2Vector(1), 1.0);
    trialStress.setData(a);
  }

  else {
    for (int i=1; i<=nys; i++)
      m_pres.surfaces[i] = m_past.surfaces[i];

    m_pres.active_surface = m_past.active_surface;
    subStrainRate = strainRate;
    setTrialStress(currentStress);
    if (isLoadReversal()) {
      updateInnerSurface();
      m_pres.active_surface = 0;
    }
    int numSubIncre = setSubStrainRate();

    for (int i=0; i<numSubIncre; i++) {
      if (i==0)
        setTrialStress(currentStress);
      else
        setTrialStress(trialStress);
      if ((m_pres.active_surface==0) && !isCrossingNextSurface())
        continue;
      if (m_pres.active_surface==0)
        m_pres.active_surface++;
      stressCorrection(0);
      updateActiveSurface();
    }
    // volume stress change
    const double Kref = m_state.refBulkModulus;
    double volum = Kref*(strainRate.volume()*3.);
    volum += currentStress.volume();
     //if (volum > 0) volum = 0.;
    trialStress.setData(trialStress.deviator(),volum);
  }

  return trialStress.t2Vector();
}


const Vector & 
MisesMultiyield01::getStrain()
{
  return getCommittedStrain();
}


int
MisesMultiyield01::commitState()
{
  int loadStage     = m_data.loadStage;
  int numOfSurfaces = m_data.numOfSurfaces;

  currentStress = trialStress;

  //currentStrain = T2Vector(currentStrain.t2Vector() + strainRate.t2Vector());
  static Vector temp(6);
  temp = currentStrain.t2Vector();
  temp += strainRate.t2Vector();
  currentStrain.setData(temp);
  temp.Zero();
  strainRate.setData(temp);

  if (loadStage==1) {
    m_past.active_surface = m_pres.active_surface;
    for (int i=1; i<=numOfSurfaces; i++)
      m_past.surfaces[i] = m_pres.surfaces[i];
  }

  return 0;
}


int
MisesMultiyield01::revertToLastCommit()
{
  return 0;
}


NDMaterial * 
MisesMultiyield01::getCopy()
{
  MisesMultiyield01 * copy = new MisesMultiyield01(*this);
  return copy;
}


NDMaterial * 
MisesMultiyield01::getCopy(const char *code)
{
  if (strcmp(code,"MisesMultiyield01") == 0 || 
      strcmp(code,"ThreeDimensional") == 0) {
    MisesMultiyield01 * copy = new MisesMultiyield01(*this);
    return copy;
  }

  return this->NDMaterial::getCopy(code);
}


const char * 
MisesMultiyield01::getType() const
{
  return "ThreeDimensional";
}


int
MisesMultiyield01::getOrder() const
{
  return 6;
}


int 
MisesMultiyield01::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 2)
    return -1;

  int theMaterialTag = atoi(argv[1]);

  // check for material tag
  if (theMaterialTag == this->getTag()) {
    if (strcmp(argv[0],"updateMaterialStage") == 0) {
      return param.addObject(1, this);
    } else if (strcmp(argv[0],"shearModulus") == 0) {
      return param.addObject(10, this);
  }
  else if (strcmp(argv[0],"bulkModulus") == 0) {
      return param.addObject(11, this);
    } else if (strcmp(argv[0],"frictionAngle") == 0) {
      return param.addObject(12, this);
    } else if (strcmp(argv[0],"cohesion") == 0) {
      return param.addObject(13, this);
    }
  }
  return -1;
}


int
MisesMultiyield01::updateParameter(int responseID, Information &info)
{    
  if (responseID == 1) {
    m_data.loadStage = info.theInt;
  }
  else if (responseID==10) {
    m_state.refShearModulus = info.theDouble;
  } else if (responseID==11) {
    m_state.refBulkModulus = info.theDouble;
  }
  else if (responseID==12) {
    m_data.frictionAngle = info.theDouble;
    double *g = nullptr;
    setUpSurfaces(g, m_data.cohesion);
    paramScaling();
    initSurfaceUpdate();
  }
  else if (responseID==13) {
    m_data.cohesion = info.theDouble;
    double *g = nullptr;
    setUpSurfaces(g, m_data.cohesion);
    paramScaling();
    initSurfaceUpdate();
  }

  return 0;
}



Response*
MisesMultiyield01::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  // begin change by Alborz Ghofrani - UW --- get only 6 components of stress
  if (strcmp(argv[0],"stress") == 0 || strcmp(argv[0],"stresses") == 0) {
    if (argc > 1) {
      int numOutput = atoi(argv[1]);
      if (numOutput >= 3 && numOutput <= 5)
        return nullptr;
      if (numOutput == 6 || numOutput == 7)
        return new MaterialResponse(this, 2 + numOutput, this->getStressToRecord(numOutput));
    }
    return new MaterialResponse(this, 1, this->getCommittedStress());
  }
  // end change by Alborz Ghofrani - UW


  else if (strcmp(argv[0],"strain") == 0 || strcmp(argv[0],"strains") == 0)
    return new MaterialResponse(this, 2, this->getCommittedStrain());

  else if (strcmp(argv[0],"tangent") == 0)
    return new MaterialResponse(this, 3, this->getTangent());

  else if (strcmp(argv[0],"voigt_stress") == 0)
    return new MaterialResponse(this, 40, this->getStress());

  else if (strcmp(argv[0],"backbone") == 0) {
    int numOfSurfaces = m_data.numOfSurfaces;
    static Matrix curv(numOfSurfaces+1,(argc-1)*2);
    for (int i=1; i<argc; i++)
      curv(0,(i-1)*2) = atoi(argv[i]);
    return new MaterialResponse(this, 4, curv);
  }
  else
    return 0;
}


int
MisesMultiyield01::getResponse(int responseID, Information &matInfo)
{
  switch (responseID) {
  case -1:
    return -1;
  case 1:
    return matInfo.setVector(this->getCommittedStress());

  case 2:
    return matInfo.setVector(this->getCommittedStrain());

  case 3:
    return matInfo.setMatrix(this->getTangent());

  case 4:
    if (matInfo.theMatrix != 0)
      getBackbone(*(matInfo.theMatrix));
    return 0;
  // begin change by Alborz Ghofrani UW --- get 6 components of stress
  case 8:
    return matInfo.setVector(this->getStressToRecord(6));
  case 9:
    return matInfo.setVector(this->getStressToRecord(7));

  case 40:
    return matInfo.setVector(this->getStress());

  // end change by Alborz Ghofrani UW
  default:
    return -1;
  }
}


void
MisesMultiyield01::getBackbone(Matrix & bb) const
{
  double pr = m_data.residualPress;
  double po   = m_data.refPressure;
  double pressDependCoeff =m_data.pressDependCoeff;
  int numOfSurfaces = m_data.numOfSurfaces;

  double stress1, stress2, strain1, strain2, elast_plast, gre;

  for (int k=0; k<bb.noCols()/2; k++) {
    double vol = bb(0,k*2);
    if (vol<=0.) {
      opserr << k << "\nNDMaterial " << this->getTag()
        <<": invalid confinement for backbone recorder, " << vol << "\n";
      continue;
    }
    double conHeig = vol + pr;
    double scale  = -conHeig / (po-pr);
    double factor = std::pow(scale, pressDependCoeff);
    double G = factor*m_state.refShearModulus;

    for (int i=1; i<=numOfSurfaces; i++) {
      if (i==1) {
        stress2 = m_past.surfaces[i].size()*factor/std::sqrt(3.0);
        strain2 = stress2/G;
        bb(1,k*2) = strain2; bb(1,k*2+1) = G;
      }
      else {
        stress1 = stress2; strain1 = strain2;
        double Kp = factor*m_past.surfaces[i-1].modulus();
        elast_plast = 2*G*Kp/(2*G + Kp);
        stress2 = factor*m_past.surfaces[i].size()/std::sqrt(3.0);
        strain2 = 2*(stress2-stress1)/elast_plast + strain1;
        gre = stress2/strain2;
        bb(i,k*2) = strain2; bb(i,k*2+1) = gre;
      }
    }
  }
}


const Vector & 
MisesMultiyield01::getCommittedStress() const
{
  int numOfSurfaces = m_data.numOfSurfaces;

  double scale = std::sqrt(3./2.)*currentStress.deviatorLength()/m_past.surfaces[numOfSurfaces].size();
  if (m_data.loadStage != 1)
    scale = 0.;

  static Vector temp7(7), temp6(6);
  temp6 = currentStress.t2Vector();
  temp7[0] = temp6[0];
  temp7[1] = temp6[1];
  temp7[2] = temp6[2];
  temp7[3] = temp6[3];
  temp7[4] = temp6[4];
  temp7[5] = temp6[5];
  temp7[6] = scale;
  return temp7;
}

// begin change by Alborz Ghofrani - UW --- get 6 components of stress
const Vector & 
MisesMultiyield01::getStressToRecord(int numOutput) const
{
  static Vector temp7(7);
  temp7 = this->getCommittedStress();
  if (numOutput == 6) {
    static Vector temp6(6);
    temp6[0] = temp7[0];
    temp6[1] = temp7[1];
    temp6[2] = temp7[2];
    temp6[3] = temp7[3];
    temp6[4] = temp7[4];
    temp6[5] = temp7[5];
    return temp6;
  }
  else if (numOutput == 7) {
    return temp7;
  }
  else {
    opserr << "Wrong number of stress components to record!" << "\n";
    return temp7;
  }
}
// end change by Alborz Ghofrani - UW 

const Vector &
MisesMultiyield01::getCommittedStrain (void) const
{
  return currentStrain.t2Vector(1);
}


// NOTE: surfaces[0] is not used
void
MisesMultiyield01::setUpSurfaces(double * gredu, double cohesion)
{
  double p_res = m_data.residualPress;
  double p_ref = m_data.refPressure;
  int    numOfSurfaces = m_data.numOfSurfaces;
  double frictionAngle = m_data.frictionAngle;
  // double cohesion      = m_data.cohesion;
  double peakShearStrain = m_data.peakShearStrain;
  const double Kref = m_state.refBulkModulus;
  const double Gref = m_state.refShearModulus;

  static constexpr double pi = 3.14159265358979;

  if (gredu == nullptr) {
    // automatic generation of surfaces
    double refStrain, peakShear, coneHeight;
    if (frictionAngle > 0) {
      double sinPhi = std::sin(frictionAngle * pi/180.);
      double Mnys = 6.*sinPhi/(3.-sinPhi);
      p_res= 3.* cohesion/(std::sqrt(2.) * Mnys);
      coneHeight = - (p_ref - p_res);
      peakShear = std::sqrt(2.) * coneHeight * Mnys / 3.;
      refStrain = (peakShearStrain * peakShear)/ (Gref * peakShearStrain - peakShear);
    }
    else if (frictionAngle == 0.) {
      // cohesion = peakShearStrength
      peakShear = 2.0*std::sqrt(2.)*cohesion/3.0;
      refStrain = (peakShearStrain * peakShear)/(Gref*peakShearStrain - peakShear);
      p_res= 0.;
    }

    double stressInc = peakShear / numOfSurfaces;

    for (int ii=1; ii<=numOfSurfaces; ii++) {
      double stress1 = ii * stressInc;
      double stress2 = stress1 + stressInc;
      double strain1 = stress1 * refStrain /(Gref*refStrain - stress1);
      double strain2 = stress2 * refStrain /(Gref*refStrain - stress2);
      double size;
      if (frictionAngle > 0.)
        size = 3. * stress1 / std::sqrt(2.) / coneHeight;
      else if (frictionAngle == 0.)
        size = 3. * stress1 / std::sqrt(2.);

      double elasto_plast_modul = 2.*(stress2 - stress1)/(strain2 - strain1);

      double plast_modul;
      if ( (2.*Gref - elasto_plast_modul) <= 0)
        plast_modul = UP_LIMIT;
      else
        plast_modul = (2.*Gref * elasto_plast_modul)/(2.*Gref - elasto_plast_modul);
      if (plast_modul < 0) plast_modul = 0;
      if (plast_modul > UP_LIMIT) plast_modul = UP_LIMIT;
      if (ii==numOfSurfaces) plast_modul = 0;

      static Vector temp(6);
      m_past.surfaces[ii] = MultiYieldSurface(temp,size,plast_modul);
    } // ii
  }
  else {
    // user defined surfaces
    double refStrain, peakShear, coneHeight;
    if (frictionAngle > 0) {
      // ignore user defined frictionAngle
      int ii = 2*(numOfSurfaces-1);
      double tmax = Gref*gredu[ii]*gredu[ii+1];
      double Mnys = -(std::sqrt(3.) * tmax - 2. * cohesion) / p_ref;
      if (Mnys <= 0) {
        // also ignore user defined cohesion
        cohesion = std::sqrt(3.)/2 * tmax;
        frictionAngle = 0.;
        coneHeight = 1.;
        p_res= 0.;
      }
      else {
        double sinPhi = 3*Mnys /(6+Mnys);
        if (sinPhi<0. || sinPhi>1.) {
          opserr << "\nNDMaterial " 
                 << this->getTag()<<": Invalid friction angle, please modify ref. pressure or G/Gmax curve."<<endln;
          exit(-1);
        }
        p_res= 2. * cohesion / Mnys;
        if (p_res< 0.01*p_ref)
          p_res = 0.01*p_ref;
        coneHeight = - (p_ref - p_res);
        frictionAngle = std::asin(sinPhi)*180/pi;
      }
    }

    else if (frictionAngle == 0.) {   // ignore user defined cohesion
      int ii = 2*(numOfSurfaces-1);
      double tmax = Gref*gredu[ii]*gredu[ii+1];
      cohesion   = std::sqrt(3.)/2 * tmax;
      coneHeight = 1.;
      p_res= 0.;
    }

    for (int i=1; i<numOfSurfaces; i++) {
      int ii = 2*(i-1);
      double  stress1, stress2, strain1, strain2, elasto_plast_modul, plast_modul;
      strain1 = gredu[ii];
      stress1 = Gref*gredu[ii+1]*strain1;
      strain2 = gredu[ii+2];
      stress2 = Gref*gredu[ii+3]*strain2;

      double size = std::sqrt(3.) * stress1 / coneHeight;
      elasto_plast_modul = 2.*(stress2 - stress1)/(strain2 - strain1);
      if ( (2.*Gref - elasto_plast_modul) <= 0)
        plast_modul = UP_LIMIT;
      else
        plast_modul = (2.*Gref * elasto_plast_modul)/(2.*Gref - elasto_plast_modul);

      if (plast_modul <= 0) {
        opserr << "\nNDMaterial " << this->getTag() <<": Surface " << i
                << " has plastic modulus < 0.\n Please modify G/Gmax curve.\n"<<endln;
        exit(-1);
      }
      if (plast_modul > UP_LIMIT) plast_modul = UP_LIMIT;

      static Vector temp(6);
      m_past.surfaces[i] = MultiYieldSurface(temp,size,plast_modul);

      if (i==(numOfSurfaces-1)) {
        plast_modul = 0;
        size = std::sqrt(3.) * stress2 / coneHeight;
        m_past.surfaces[i+1] = MultiYieldSurface(temp,size,plast_modul);
      }
    }
  }

  m_data.residualPress = p_res;
  m_data.frictionAngle = frictionAngle;
  m_data.cohesion = cohesion;
}


double 
MisesMultiyield01::yieldFunc(const T2Vector & stress,
                             const MultiYieldSurface * surfaces, 
                             int surfaceNum) const
{
  static Vector temp(6);
  // temp = stress.deviator() - surfaces[surfaceNum].center();
  temp = stress.deviator();
  temp -= surfaces[surfaceNum].center();

  double sz = surfaces[surfaceNum].size();
  return (3./2.)*(temp && temp) - sz * sz;
}


void
MisesMultiyield01::deviatorScaling(T2Vector & stress, const MultiYieldSurface * surfaces,
                                  int surfaceNum, int count) const
{
  count++;
  int numOfSurfaces = m_data.numOfSurfaces;

  double diff = yieldFunc(stress, surfaces, surfaceNum);

  if ( surfaceNum < numOfSurfaces && diff < 0. ) {
    double sz = surfaces[surfaceNum].size();
    double deviaSz = std::sqrt(sz*sz + diff);
    static Vector devia(6);
    devia = stress.deviator();
    static Vector temp(6);
    temp = devia - surfaces[surfaceNum].center();
    double coeff = (sz-deviaSz) / deviaSz;
    if (coeff < 1.e-13) coeff = 1.e-13;
    devia.addVector(1.0, temp, coeff);
    stress.setData(devia, stress.volume());
    deviatorScaling(stress, surfaces, surfaceNum, count);  // recursive call
  }

  if (surfaceNum==numOfSurfaces && std::fabs(diff) > T2_LOW_LIMIT) {
    double sz = surfaces[surfaceNum].size();
    static Vector newDevia(6);
    newDevia.addVector(0.0, stress.deviator(), sz/std::sqrt(diff+sz*sz));
    stress.setData(newDevia, stress.volume());
  }
}


void
MisesMultiyield01::initSurfaceUpdate()
{
  if (m_past.active_surface == 0) return;

  int numOfSurfaces = m_data.numOfSurfaces;

  static Vector devia(6);
  devia = currentStress.deviator();
  double Ms = std::sqrt(3./2.*(devia && devia));
  static Vector newCenter(6);

  if (m_past.active_surface < numOfSurfaces) { // failure surface can't move
    //newCenter = devia * (1. - m_past.surfaces[m_pres.active_surface].size() / Ms);
    newCenter.addVector(0.0, devia, 1.0-m_past.surfaces[m_past.active_surface].size()/Ms);
    m_past.surfaces[m_past.active_surface].setCenter(newCenter);
  }

  for (int i=1; i<m_past.active_surface; i++) {
    newCenter = devia * (1. - m_past.surfaces[i].size() / Ms);
    m_past.surfaces[i].setCenter(newCenter);
  }
}


void
MisesMultiyield01::paramScaling()
{
  int numOfSurfaces    = m_data.numOfSurfaces;
  double frictionAngle = m_data.frictionAngle;
  double p_res = m_data.residualPress;
  double p_ref = m_data.refPressure;
  double expp  = m_data.pressDependCoeff;

  if (frictionAngle == 0.)
    return;

  double conHeig = -(currentStress.volume() - p_res);
  double scale = -conHeig / (p_ref - p_res);
  scale = std::pow(scale, expp);

  // use reference shear and bulk modulus to scale the surfaces
  double& Gref = m_state.refShearModulus;
  double& Kref = m_state.refBulkModulus;
  Gref *= scale;
  Kref *= scale;

  VectorND<6> zero{};
  for (int i=1; i<=numOfSurfaces; i++) {
    double Kp   = m_past.surfaces[i].modulus() * scale;
    double size = m_past.surfaces[i].size() * conHeig;
    m_past.surfaces[i] =  MultiYieldSurface(zero, size, Kp);
  }
}


void
MisesMultiyield01::setTrialStress(T2Vector & stress)
{
  const double Gref = m_state.refShearModulus;
  static Vector devia(6);
  //devia = stress.deviator() + subStrainRate.deviator()*2.*refShearModulus;
  devia = stress.deviator();
  devia.addVector(1.0, subStrainRate.deviator(), 2.*Gref);

  trialStress.setData(devia, stress.volume());
}


int
MisesMultiyield01::setSubStrainRate() const
{
  int numOfSurfaces = m_data.numOfSurfaces;

  //if (m_pres.active_surface==numOfSurfaces) return 1;

  //if (strainRate==T2Vector()) return 0;
  if (strainRate.isZero()) return 0;

  double Gref = m_state.refShearModulus;
  double Kref = m_state.refBulkModulus;

  double elast_plast_modulus;
  if (m_pres.active_surface==0)
    elast_plast_modulus = 2*Gref;
  else {
    double plast_modulus = m_pres.surfaces[m_pres.active_surface].modulus();
    elast_plast_modulus = 2*Gref*plast_modulus/(2*Gref+plast_modulus);
  }
  static Vector incre(6);
  //incre = strainRate.deviator()*elast_plast_modulus;
  incre.addVector(0.0, strainRate.deviator(),elast_plast_modulus);

  static T2Vector increStress;
  increStress.setData(incre, 0);
  double singleCross = m_pres.surfaces[numOfSurfaces].size() / numOfSurfaces;
  double totalCross = 3.*increStress.octahedralShear() / std::sqrt(2.);
  int numOfSub = totalCross/singleCross + 1;
  if (numOfSub > numOfSurfaces) numOfSub = numOfSurfaces;
  //incre = strainRate.t2Vector() / numOfSub;
  incre = strainRate.t2Vector();
  incre /= numOfSub;
  subStrainRate.setData(incre);

  return numOfSub;
}


void
MisesMultiyield01::getContactStress(T2Vector &contactStress) const
{
  static Vector center(6);
  center = m_pres.surfaces[m_pres.active_surface].center();
  static Vector devia(6);
  //devia = trialStress.deviator() - center;
  devia = trialStress.deviator();
  devia -= center;

  double Ms = std::sqrt(3./2.*(devia && devia));
  //devia = devia * m_pres.surfaces[m_pres.active_surface].size() / Ms + center;
  devia *= m_pres.surfaces[m_pres.active_surface].size() / Ms;
  devia += center;

  contactStress.setData(devia,trialStress.volume());
}


int
MisesMultiyield01::isLoadReversal() const
{
  if(m_pres.active_surface == 0) return 0;

  static Vector surfaceNormal(6);
  getSurfaceNormal(currentStress, surfaceNormal);

  //(((trialStress.deviator() - currentStress.deviator()) && surfaceNormal) < 0)
  // return 1;
  static Vector a(6);
  a = trialStress.deviator();
  a-= currentStress.deviator();
  if((a && surfaceNormal) < 0)
    return 1;

  return 0;
}


void
MisesMultiyield01::getSurfaceNormal(const T2Vector & stress, Vector &surfaceNormal) const
{
  //Q = stress.deviator() - m_pres.surfaces[m_pres.active_surface].center();
  // return Q / sqrt(Q && Q);

  surfaceNormal  = stress.deviator();
  surfaceNormal -= m_pres.surfaces[m_pres.active_surface].center();
  surfaceNormal /= std::sqrt(surfaceNormal && surfaceNormal);
}


double MisesMultiyield01::getLoadingFunc(const T2Vector & contactStress,
                   const Vector & surfaceNormal, int crossedSurface) const
{
  const double Gref = m_state.refShearModulus;
  const double Kref = m_state.refBulkModulus;
  double temp1 = 2. * Gref ;
  double temp2 = m_pres.surfaces[m_pres.active_surface].modulus();

  //for crossing first surface
  double temp = temp1 + temp2;
  //loadingFunc = (surfaceNormal && (trialStress.deviator()-contactStress.deviator()))/temp;
  static Vector tmp(6);
  tmp  = trialStress.deviator();
  tmp -= contactStress.deviator();

  double loadingFunc = (surfaceNormal && tmp)/temp;
  //for crossing more than one surface
  if(crossedSurface) {
    double temp3 = m_pres.surfaces[m_pres.active_surface-1].modulus();
    loadingFunc *= (temp3 - temp2)/temp3;
  }

  return loadingFunc;
}


void
MisesMultiyield01::stressCorrection(int crossedSurface)
{
  static T2Vector contactStress;
  this->getContactStress(contactStress);

  static Vector surfaceNormal(6);
  this->getSurfaceNormal(contactStress, surfaceNormal);

  double loadingFunc = getLoadingFunc(contactStress, surfaceNormal, crossedSurface);

  const double Gref = m_state.refShearModulus;
  static Vector devia(6);
  // devia = trialStress.deviator() - surfaceNormal * 2 * Gref * loadingFunc;
  devia.addVector(0.0, surfaceNormal, -2*Gref*loadingFunc);
  devia += trialStress.deviator();

  trialStress.setData(devia, trialStress.volume());
  deviatorScaling(trialStress, m_pres.surfaces, m_pres.active_surface);

  if (isCrossingNextSurface()) {
    m_pres.active_surface++;
    stressCorrection(1);  //recursive call
  }
}


void
MisesMultiyield01::updateActiveSurface()
{
  int numOfSurfaces = m_data.numOfSurfaces;

  if (m_pres.active_surface == numOfSurfaces) return;

  static T2Vector direction;
  static Vector t1(6);
  static Vector t2(6);
  static Vector temp(6);
  static Vector center(6);
  center = m_pres.surfaces[m_pres.active_surface].center();
  double size = m_pres.surfaces[m_pres.active_surface].size();
  static Vector outcenter(6);
  outcenter= m_pres.surfaces[m_pres.active_surface+1].center();
  double outsize = m_pres.surfaces[m_pres.active_surface+1].size();


  //t1 = trialStress.deviator() - center;
  //t2 = center - outcenter;
  t1 = trialStress.deviator();
  t1 -= center;
  t2 = center;
  t2 -= outcenter;

  double A = t1 && t1;
  double B = 2. * (t1 && t2);
  double C = (t2 && t2) - 2./3.* outsize * outsize;
  double X = secondOrderEqn(A,B,C,0);
  if ( std::fabs(X-1.) < T2_LOW_LIMIT )
    X = 1.;
  if (X < 1.){
    opserr << "FATAL:MisesMultiyield01::updateActiveSurface(): error in Direction of surface motion." 
         << endln;
    exit(-1);
  }

  //temp = (t1 * X + center) * (1. - size / outsize) - (center - outcenter * size / outsize);
  temp = center;
  temp.addVector(1.0, t1, X);
  temp *= (1.0 - size/outsize);
  t2 = center;
  t2.addVector(1.0, outcenter, -size/outsize);
  temp -= t2;

  direction.setData(temp);

  if (direction.deviatorLength() < T2_LOW_LIMIT) return;

  temp = direction.deviator();
  A = temp && temp;
  B = - 2 * (t1 && temp);
  if (std::fabs(B) < T2_LOW_LIMIT) B = 0.;
  C = (t1 && t1) - 2./3.* size * size;
  if ( std::fabs(C) < T2_LOW_LIMIT || std::fabs(C)/(t1 && t1) < T2_LOW_LIMIT ) return;

  // Added by Alborz Ghofrani UW to avoid solving quadratic equations with very small coefficients B and C
  if ( (std::fabs(B) < 1.0e-10) && (std::fabs(C) < 1.0e-10) ){
    return;
  }
  // End Alborz Ghofrani UW

  if (B > 0. || C < 0.) {
    opserr << "FATAL:MisesMultiyield01::updateActiveSurface(): error in surface motion.\n"
         << "A= " <<A <<" B= " <<B <<" C= "<<C <<" (t1&&t1)= "<<(t1&&t1) <<endln;
    exit(-1);
  }
  X = secondOrderEqn(A,B,C,1);

  //center += temp * X;
  center.addVector(1.0, temp, X);
  m_pres.surfaces[m_pres.active_surface].setCenter(center);
}


void
MisesMultiyield01::updateInnerSurface()
{
  if (m_pres.active_surface <= 1) return;

  static Vector devia(6);
  devia = currentStress.deviator();
  static Vector center(6);
  center = m_pres.surfaces[m_pres.active_surface].center();
  double size = m_pres.surfaces[m_pres.active_surface].size();
  static Vector newcenter(6);

  for (int i=1; i<m_pres.active_surface; i++) {
    //newcenter = devia - (devia - center) * m_pres.surfaces[i].size() / size;
    newcenter = center;
    newcenter -= devia;
    newcenter *= m_pres.surfaces[i].size()/size;
    newcenter += devia;

    m_pres.surfaces[i].setCenter(newcenter);
  }
}


int
MisesMultiyield01::isCrossingNextSurface() const
{
  int numOfSurfaces = m_data.numOfSurfaces;
  if (m_pres.active_surface == numOfSurfaces) return 0;

  if (yieldFunc(trialStress, m_pres.surfaces, m_pres.active_surface+1) > 0) return 1;

  return 0;
}

void
MisesMultiyield01::Print(OPS_Stream &s, int flag )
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
  s << "MisesMultiyield01 - loadStage: " <<  m_data.loadStage << "\n";
}
