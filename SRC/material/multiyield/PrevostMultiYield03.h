// $Revision: 1.10 $
// $Date: 2009-01-16 19:40:36 $
// $Source: /usr/local/cvs/OpenSees/SRC/material/nD/soil/PrevostMultiYield03.h,v $

// Written: ZHY
// Created: May 2004


// Description: This file contains the class prototype for PrevostMultiYield03.
//
// What: "@(#) PrevostMultiYield03.h, revA"

#pragma once
#include <NDMaterial.h>
#include <Matrix.h>
#include "soil/T2Vector.h"


namespace OpenSees {

class MultiYieldSurface;

class PrevostMultiYield03 : public NDMaterial
{
public:
    // Initialization constructor
    PrevostMultiYield03(int tag,
        int nd, // Ignored; always 3D.
        double rho,
        double refShearModul,
        double refBulkModul,
        double frictionAng,
        double peakShearStra,
        double refPress,
        double pressDependCoe,
        double phaseTransformAngle,
        int mType,
        double ca,
        double cb,
        double cc,
        double cd,
        double ce,
        double da,
        double db,
        double dc,
        int   numberOfYieldSurf = 20,
        double * gredu = 0,
        double liquefactionParam1 = 1. ,
        double liquefactionParam2 = 0. ,
        double atm = 101.,
        double cohesi = 1.73);


    // Default constructor
    PrevostMultiYield03();

    // Copy constructor
    PrevostMultiYield03(const PrevostMultiYield03 &);

    // Destructor: clean up memory storage space.
    virtual ~PrevostMultiYield03 ();

    double getRho() {return m_data.density;} ;

    // Sets the values of the trial strain tensor.
    int setTrialStrain (const Vector &strain);

    // Sets the values of the trial strain and strain rate tensors.
    int setTrialStrain(const Vector &v, const Vector &r);

    int setTrialStrainIncr(const Vector &v);
    int setTrialStrainIncr(const Vector &v, const Vector &r);

    // Calculates current tangent stiffness.
    const Matrix &getTangent();
    const Matrix &getInitialTangent();

    void getBackbone (Matrix &) const;

    // Calculates the corresponding stress increment (rate), for a given strain increment.
    const Vector &getStress();
    const Vector &getStrain();
    const Vector &getCommittedStress() const;
    const Vector &getStressToRecord (int numOutput) const; // Added by Alborz Ghofrani - UW
    const Vector &getCommittedStrain() const;

    // Accepts the current trial strain values as being on the solution path, and updates
    // all model parameters related to stress/strain states. Return 0 on success.
    int commitState();

    // Revert the stress/strain states to the last committed states. Return 0 on success.
    int revertToLastCommit();

    int revertToStart(void) {return 0;}

    // Return an exact copy of itself.
    NDMaterial *getCopy();

    // Return a copy of itself if "code"="PrevostMultiYield03", otherwise return null.
    NDMaterial *getCopy (const char *code);

    // Return the string "ThreeDimensional".
    const char *getType () const ;

    // Return the number of strain components.
    int getOrder() const ;

    Response *setResponse (const char **argv, int argc, OPS_Stream &s);
    int getResponse (int responseID, Information &matInformation);
    void Print(OPS_Stream &s, int flag =0);
    //void setCurrentStress(const Vector stress) { currentStress=T2Vector(stress); }
    int setParameter(const char **argv, int argc, Parameter &param);
    int updateParameter(int responseID, Information &eleInformation);


    // RWB; PyLiq1 & TzLiq1 need to see the excess pore pressure and initial stresses.
    friend class PyLiq1;
    friend class TzLiq1;
    friend class QzLiq1; // Sumeet

private:
    // Material parameters are not altered by state determination.
    struct MatData {
        int loadStage;  //=0 if elastic; =1 or 2 if plastic
        double density;  //mass density
        double refShearModulus;
        double refBulkModulus;
        double frictionAngle;
        double peakShearStrain;
        double refPressure;
        double cohesion;
        double pressDependCoeff;
        int numOfSurfaces;
        double phaseTransfAngle;
        int mType;
        double contractParam1;
        double contractParam2;
        double contractParam3;
        double contractParam4;
        double contractParam5;
        double dilateParam1;
        double dilateParam2;
        double dilateParam3;
        double liquefyParam1;
        double liquefyParam2;
        double einit;    //initial void ratio
        double volLimit1;
        double volLimit2;
        double volLimit3;
        double pAtm = 101.;
        double Hv;
        double Pv;
        double residualPress;
        double stressRatioPT;
    } m_data;

    // internal
    static Matrix theTangent;
    double * mGredu;

    int e2p;
    MultiYieldSurface * theSurfaces; // NOTE: surfaces[0] is not used
    MultiYieldSurface * committedSurfaces;
    int    activeSurfaceNum;
    int    committedActiveSurf;
    double modulusFactor;
    double initPress;
    double damage;
    double check;
    T2Vector currentStress;
    T2Vector trialStress;
    T2Vector updatedTrialStress;
    T2Vector currentStrain;
    T2Vector strainRate;
    static T2Vector subStrainRate;

    double pressureD;
    int onPPZ; //=-1 never reach PPZ before; =0 below PPZ; =1 on PPZ; =2 above PPZ
    double strainPTOcta;
    double PPZSize;
    double cumuDilateStrainOcta;
    double maxCumuDilateStrainOcta;
    double cumuTranslateStrainOcta;
    double prePPZStrainOcta;
    double oppoPrePPZStrainOcta;
    static T2Vector trialStrain;
    T2Vector PPZPivot;
    T2Vector PPZCenter;
    Vector PivotStrainRate;

    double pressureDCommitted;
    int onPPZCommitted;
    double PPZSizeCommitted;
    double cumuDilateStrainOctaCommitted;
    double maxCumuDilateStrainOctaCommitted;
    double cumuTranslateStrainOctaCommitted;
    double prePPZStrainOctaCommitted;
    double oppoPrePPZStrainOctaCommitted;
    T2Vector PPZPivotCommitted;
    T2Vector PPZCenterCommitted;
    Vector PivotStrainRateCommitted;
    static Vector workV6;
    static T2Vector workT2V;
    double maxPress;

    void elast2Plast();
    // Called by constructor
    void setUpSurfaces(double *);
    double yieldFunc(const T2Vector & stress, const MultiYieldSurface * surfaces,
            int surface_num) const;
    void deviatorScaling(T2Vector & stress, const MultiYieldSurface * surfaces,
            int surfaceNum) const;
    void initSurfaceUpdate(void);
    void initStrainUpdate(void);

    // Return num_strain_subincre
    int setSubStrainRate(void) const;
    int isLoadReversal(const T2Vector &) const;
    int isCriticalState(const T2Vector & stress) const;
    void getContactStress(T2Vector &contactStress) const;
    void getSurfaceNormal(const T2Vector & stress, T2Vector &normal) const;
    double getModulusFactor(const T2Vector & stress) const;
    void updatePPZ(const T2Vector & stress);
    void PPZTranslation(const T2Vector & contactStress);
    double getPPZLimits(int which, const T2Vector & contactStress) const;
    double getPlasticPotential(const T2Vector & stress, const T2Vector & surfaceNormal);
    void setTrialStress(T2Vector & stress);
    double getLoadingFunc(const T2Vector & contact, const T2Vector & surfaceNormal,
            double * plasticPotential,int crossedSurface) const;
    //return 1 if stress locked; o/w return 0.
    int stressCorrection(int crossedSurface);
    void updateActiveSurface(void);
    void updateInnerSurface(void);

    // Return 1 if crossing the active surface; return 0 o/w
    int  isCrossingNextSurface() const;

    double ContractionFactorC() const; // new calibration for sand3
};

} // namespace OpenSees
