//
// Description: This file contains the class prototype for MisesMultiyield02.
//
// $Revision: 1.1 $
// $Date: 2009-07-23 23:44:46 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/soil/MisesMultiyield02.h,v $
//
// Consistent tangent and Sensitivity Written: Quan Gu UCSD
// Created: Jul 2009
//
// refer to "Finite element response sensitivity analysis of multi-yield-surface J2 
// plasticity model by direct differentiation method", Quan Gu, Joel P. Conte, Ahmed Elgamal
// and Zhaohui Yangc, Computer Methods in Applied Mechanics and Engineering
// Volume 198, Issues 30-32, 1 June 2009, Pages 2272-2285 
//
#pragma once
#include <NDMaterial.h>
#include <Matrix.h>
#include "soil/T2Vector.h"

#define ND_TAG_MisesMultiyield02   10284765

namespace OpenSees {

class MultiYieldSurface;

class MisesMultiyield02 : public NDMaterial
{
public:
    // Initialization constructor
    MisesMultiyield02 (int tag, 
                int nd, // Ignored; this material always operates in 3D.
                double rho, 
                double refShearModul,
                double refBulkModul,
                double cohesi,
                double peakShearStra,
                double frictionAng = 0.,
                double refPress = 100, 
                double pressDependCoe = 0.0,
                int   numberOfYieldSurf = 20,
                double * gredu = 0);

     // Copy constructor
     MisesMultiyield02(const MisesMultiyield02 &);

     // Destructor: clean up memory storage space.
     virtual ~MisesMultiyield02();

     const char *getClassType() const final {return "MisesMultiyield02";}

     double getRho() {return m_data.density;}
     // Sets the values of the trial strain tensor.
     int setTrialStrain (const Vector &strain);

     // Sets the values of the trial strain and strain rate tensors.
     int setTrialStrain(const Vector &v, const Vector &r);
     int setTrialStrainIncr(const Vector &v);
     int setTrialStrainIncr(const Vector &v, const Vector &r);

     // Calculates current tangent stiffness.
     const Matrix &getTangent();
     const Matrix &getInitialTangent();


     // Calculates the corresponding stress increment (rate), for a given strain increment. 
     const Vector &getStress();
     const Vector &getStrain();
     const Vector &getCommittedStress() const;
     const Vector &getCommittedStrain() const;

     // Accepts the current trial strain values as being on the solution path, and updates 
     // all model parameters related to stress/strain states.
     int commitState();
     int revertToLastCommit();
     int revertToStart();

     // Return an exact copy of itself.
     NDMaterial *getCopy();
     NDMaterial *getCopy(const char *code) override;
     const char *getType() const override;
     int getOrder() const override;

     Response *setResponse (const char **argv, int argc, OPS_Stream &);
     int getResponse (int responseID, Information &);
     void Print(OPS_Stream &s, int flag);

     void getBackbone(Matrix &) const;
    
    friend class PyLiq1;
    friend class TzLiq1;
    friend class QzLiq1; // Sumeet

public:
    //
    // Sensitivity
    //
    int            setParameter             (const char **argv, int argc, Parameter &param);
    int            updateParameter          (int parameterID, Information &info);
    int            activateParameter        (int parameterID);
    const Vector & getStressSensitivity     (int gradNumber, bool conditional);
    int            commitSensitivity        (const Vector & strainGradient, int gradNumber, int numGrads);

    void       setUpSurfacesSensitivity(int GradNumber);
    void       setTrialStressSensitivity(T2Vector & stress,T2Vector & dStress);
    void       updateInnerSurfaceSensitivity();
    int        setSubStrainRateSensitivity() const;
    void       getContactStressSensitivity(T2Vector &contactStress) const;

    void       getSurfaceNormalSensitivity(const T2Vector & stress,const T2Vector & dStress1, 
                                         Vector &surfaceNormal,Vector &dSurfaceNormal) const;
    double     getLoadingFuncSensitivity(const T2Vector & contactStress, 
                                        const Vector & surfaceNormal,const Vector & dSurfaceNormal,
                                        int crossedSurface);
    void       updateActiveSurfaceSensitivity();
    void       stressCorrectionSensitivity(int crossedSurface);
    int        isSurfacesSensitivitySetUp(int gradNumber);
    void       setSurfacesSensitivitySetUpMark(int gradNumber);

    // new methods for recorder requested by Quan .. Feb 1 05
    const  Vector &getCommittedStressSensitivity(int GradientNumber) const;
    const  Vector &getCommittedStrainSensitivity(int GradientNumber) const;

private:
    // Material parameters are not altered by state determination.
    struct MatData {
        int loadStage;  // =0 if elastic; =1 if plastic
        double density;
        double frictionAngle;
        double peakShearStrain;
        double refPressure;
        double cohesion;
        double pressDependCoeff;
        int numOfSurfaces;
        double residualPress;
    } m_data;

    // internal
    int e2p;
    double refShearModulus;
    double refBulkModulus;
    MultiYieldSurface * theSurfaces; // NOTE: surfaces[0] is not used  
    MultiYieldSurface * committedSurfaces;  
    int    activeSurfaceNum;  
    int    committedActiveSurf;
    T2Vector currentStress;
    T2Vector trialStress;
    T2Vector currentStrain;
    T2Vector strainRate;
    static T2Vector subStrainRate;

    void elast2Plast();
    // Called by constructor
    void setUpSurfaces(double *);  

    double yieldFunc(const T2Vector & stress, const MultiYieldSurface * surfaces, int surface_num) const;

    void deviatorScaling(T2Vector & stress, const MultiYieldSurface * surfaces, 
                         int surfaceNum, int count=0) const;

    void initSurfaceUpdate();

    void paramScaling();

    // Return num_strain_subincre
    int setSubStrainRate() const;
    int isLoadReversal() const;
    void getContactStress(T2Vector &contactStress) const;
    void getSurfaceNormal(const T2Vector & stress, Vector &surfaceNormal) const;

    void setTrialStress(T2Vector & stress); 

    double getLoadingFunc(const T2Vector & contact, 
                  const Vector & surfaceNormal,int crossedSurface) const;

    void stressCorrection(int crossedSurface);
    
    void updateActiveSurface();
    void updateInnerSurface();

    // Return 1 if crossing the active surface; return 0 o/w
    int  isCrossingNextSurface() const;

private:
    static Matrix theTangent;  //classwise member
    // Sensitivity history variables
    Matrix *SHVs;
    // Parameter identification
    int parameterID;
    // define more sensitivity to store data
	int myNumGrads;
    int gradNumber;
    double dVolume;
    double dLoadingFunc;
    int debugMarks;               // NONclasswide int for debug only

    static T2Vector dCurrentStress;
    static T2Vector dTrialStress;
    static T2Vector dCurrentStrain;
    static T2Vector dSubStrainRate;
    static T2Vector dStrainRate;
    static T2Vector dContactStress;

// uncommitted conditional sensitivity
    double * dMultiSurfaceCenter;

// committed unconditional sensitivity

    double * dCommittedMultiSurfaceSize;
//    double * dCommittedMultiSurfaceElastPlastModul;
    double * dCommittedMultiSurfacePlastModul;
    double * dCommittedMultiSurfaceCenter;
    int    * surfacesSensitivityMark;
    


// for consistent tangent
private:
    static Matrix dTrialStressdStrain;   //classwide matrix
    Matrix consistentTangent;
    static Matrix dContactStressdStrain;  // classwide matrix
    static Matrix dSurfaceNormaldStrain;  // classwide matrix
    static Vector dXdStrain;              // classwide Vector

    static Vector     temp6;          // classwide Vector
    // static Vector     temp;           // classwide Vector
    static Vector     devia;          // classwide Vector

};

} // namespace OpenSees
