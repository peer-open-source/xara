// $Revision: 1.16 $
// $Date: 2010-06-12 18:07:00 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/soil/FluidSolidPorousMaterial02.h,v $
                                                                        
// Written: ZHY
// Created: August 2000
// Revision: A
//
// Description: This file contains the class prototype for FluidSolidPorousMaterial02.
//
// What: "@(#) FluidSolidPorousMaterial02.h, revA"
//
#pragma once
#include <NDMaterial.h>
#include <Matrix.h>
#include "soil/T2Vector.h"

namespace OpenSees {

class FluidSolidPorousMaterial02 : public NDMaterial
{
public:
  // Initialization constructor
  FluidSolidPorousMaterial02(int tag, int nd, NDMaterial &soilMat,
          double combinedBulkModul, double atm=101.);

  // Default constructor
  FluidSolidPorousMaterial02();

  // Copy constructor
  FluidSolidPorousMaterial02(const FluidSolidPorousMaterial02 &);

  // Destructor: clean up memory storage space.
  virtual ~FluidSolidPorousMaterial02 ();

  const char *getClassType() const {return "FluidSolidPorous";}

  // Sets the values of the trial strain tensor.
  int setTrialStrain (const Vector &strain);

  // Sets the values of the trial strain and strain rate tensors.
  int setTrialStrain(const Vector &v, const Vector &r);

  int setTrialStrainIncr(const Vector &v);
  int setTrialStrainIncr(const Vector &v, const Vector &r);

  // Calculates current tangent stiffness.
  const Matrix &getTangent();
  const Matrix &getInitialTangent();

  double getRho();

  // Calculates the corresponding stress increment (rate), for a given strain increment. 
  const Vector &getStress();
  const Vector &getStrain();
  const Vector &getCommittedStress();
  const Vector &getCommittedStrain();
  const Vector &getCommittedPressure();

  // Accepts the current trial strain values as being on the solution path, and updates 
  // all model parameters related to stress/strain states. Return 0 on success.
  int commitState();
  int revertToLastCommit();
  int revertToStart();

  NDMaterial *getCopy();
  NDMaterial *getCopy(const char *code);
  const char *getType() const;
  int getOrder() const;


  Response *setResponse (const char **argv, int argc, OPS_Stream &s);
  int getResponse (int responseID, Information &matInformation);
  void Print(OPS_Stream &s, int flag);

  int setParameter(const char **argv, int argc, Parameter &param);
  int updateParameter(int responseID, Information &eleInformation);

  // RWB; PyLiq1 & TzLiq1 need to see the excess pore pressure and initial stresses.
  friend class PyLiq1;
  friend class TzLiq1;
  friend class QzLiq1;

private:
  struct MatData {
    int ndm;
    int loadStage;
    double combinedBulkModulus;
    double pAtm = 101.;
  } m_data;

  NDMaterial * theSoilMaterial;
  double trialExcessPressure;
  double currentExcessPressure;
  double trialVolumeStrain;
  double currentVolumeStrain;
  double initMaxPress;
  int e2p;

  Vector theSoilCommittedStress;
  Vector theSoilCommittedStrain;

  static Vector workV3;
  static Vector workV6;
  static Matrix workM3;
  static Matrix workM6;
};

}
