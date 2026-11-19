// $Revision: 1.16 $
// $Date: 2010-06-12 18:07:00 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/soil/FluidSolidPorousMaterial.h,v $
                                                                        
// Written: ZHY
// Created: August 2000
// Revision: A
//
// Description: This file contains the class prototype for FluidSolidPorousMaterial.
//
// What: "@(#) FluidSolidPorousMaterial.h, revA"
//
#pragma once
#include <NDMaterial.h>
#include <Matrix.h>
#include "soil/T2Vector.h"
class MultiYieldSurface;

class Response;

namespace OpenSees {

class FluidSolidPorousMaterial : public NDMaterial
{
  public:
     // Initialization constructor
     FluidSolidPorousMaterial(int tag, int nd, NDMaterial &soilMat,
			       double combinedBulkModul, double atm=101.);

     // Default constructor
     FluidSolidPorousMaterial();

     // Copy constructor
     FluidSolidPorousMaterial(const FluidSolidPorousMaterial &);

     // Destructor: clean up memory storage space.
     virtual ~FluidSolidPorousMaterial ();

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

     const Vector &getStress();
     const Vector &getStrain();
     const Vector &getCommittedStress();
     const Vector &getCommittedStrain();
     const Vector &getCommittedPressure();

     int commitState();
     int revertToLastCommit();
     int revertToStart();

     NDMaterial *getCopy();
     NDMaterial *getCopy(const char *code);
     const char *getType() const ;

     int getOrder() const ;


     Response *setResponse (const char **argv, int argc, OPS_Stream &s);
     int getResponse (int responseID, Information &minfo);
     void Print(OPS_Stream &s, int flag =0);

     int setParameter(const char **argv, int argc, Parameter &param);
     int updateParameter(int responseID, Information &einfo);

     // RWB; PyLiq1 & TzLiq1 need to see the excess pore pressure and initial stresses.
    friend class PyLiq1;
    friend class TzLiq1;
    friend class QzLiq1;

   private:
     static int matCount;
     static int* ndmx;
     static int* loadStagex;
     static double* combinedBulkModulusx;
     static double pAtm;
     int matN;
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
