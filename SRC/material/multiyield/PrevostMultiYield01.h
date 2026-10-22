//
// Adapted from PressureDependMultiYield 
//
// Description: This file contains the class prototype for PrevostMultiYield01.
//
// What: "@(#) PrevostMultiYield01.h, revA"

#pragma once
#include <NDMaterial.h>
#include "soil/T2Vector.h"
#include <Matrix.h>


namespace OpenSees {
class MultiYieldSurface;


class PrevostMultiYield01 : public NDMaterial
{
public:
    // Always three-dimensional; nd is retained for source compatibility.
    // Initialization constructor
    PrevostMultiYield01 (int tag, 
                            int nd,
                            double rho,
                            double refShearModul,
                            double refBulkModul,
                            double frictionAng,
                            double peakShearStra,
                            double refPress,
                            double pressDependCoe,
                            double phaseTransformAngle, 
                            double contractionParam1,
                            double dilationParam1,
                            double dilationParam2,
                            double liquefactionParam1,
                            double liquefactionParam2,
                            double liquefactionParam4,
                            int   numberOfYieldSurf = 20,
                            double * gredu = 0,
                            double e = 0.6,
                            double volLimit1 = 0.9,
                            double volLimit2 = 0.02,
                            double volLimit3 = 0.7,
                            double atm = 101.,
                            double cohesi = 0.1,
                            double hv = 0.0,
                            double pv = 1.);

    // Default constructor
    PrevostMultiYield01();

    // Copy constructor
    PrevostMultiYield01(const PrevostMultiYield01 &);

    // Destructor: clean up memory storage space.
    virtual ~PrevostMultiYield01();

    const char *getClassType() const {return "PrevostMultiYield01";}  
    double getRho() {return m_data.density;}

    // Sets the values of the trial strain tensor.
    int setTrialStrain (const Vector &strain);

    // Sets the values of the trial strain and strain rate tensors.
    int setTrialStrain(const Vector &v, const Vector &r);

    int setTrialStrainIncr(const Vector &v);
    int setTrialStrainIncr(const Vector &v, const Vector &r);

    // Calculates current tangent stiffness.
    const Matrix &getTangent();
    const Matrix &getInitialTangent ();


    // Calculates the corresponding stress increment (rate), for a given strain increment. 
    const Vector &getStress();
    const Vector &getStrain();
    const Vector &getCommittedStress() const;
    const Vector &getStressToRecord(int numOutput) const; // Added by Alborz Ghofrani - UW
    const Vector &getCommittedStrain() const;

    // Accepts the current trial strain values as being on the solution path, and updates 
    // all model parameters related to stress/strain states. Return 0 on success.
    int commitState();
    int revertToLastCommit();
    int revertToStart() {return 0;}

    // Return an exact copy of itself.
    NDMaterial *getCopy();

    NDMaterial *getCopy(const char *code);

    const char *getType() const ;

    // Return the number of strain components (6).
    int getOrder() const ;

    Response *setResponse (const char **argv, int argc, OPS_Stream &s);
    int getResponse (int responseID, Information &);
    void Print(OPS_Stream &s, int flag);
    //void setCurrentStress(const Vector stress) { currentStress=T2Vector(stress); }
    int setParameter(const char **argv, int argc, Parameter &param);
    int updateParameter(int responseID, Information &);

    // RWB; PyLiq1 & TzLiq1 need to see the excess pore pressure and initial stresses.    
    // friend class PyLiq1;
    // friend class TzLiq1;
private:
    void getBackbone(Matrix &) const;
    // Material parameters are not altered by state determination.
    struct MatData {
        int loadStage;  // =0 if elastic; =1 or 2 if plastic
        double density;
        double refShearModulus;
        double refBulkModulus;
        double frictionAngle;
        double peakShearStrain;
        double refPressure;
        double cohesion;
        double pressDependCoeff;
        int numOfSurfaces;
        double phaseTransfAngle;
        double contractParam1;
        double dilateParam1;
        double dilateParam2;
        double liquefyParam1;
        double liquefyParam2;
        double liquefyParam4;
        double einit;  // initial void ratio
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

    int e2p;
    MultiYieldSurface * theSurfaces; // NOTE: surfaces[0] is not used  
    MultiYieldSurface * committedSurfaces;  
    int    activeSurfaceNum;  
    int    committedActiveSurf;
    double modulusFactor;
    double initPress;
    T2Vector currentStress;
    T2Vector trialStress;
    T2Vector currentStrain;
    T2Vector strainRate;
    static T2Vector subStrainRate;

    double pressureD;
    T2Vector reversalStress;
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
    T2Vector lockStress;

    double pressureDCommitted;
    T2Vector reversalStressCommitted;
    int onPPZCommitted;
    double PPZSizeCommitted;
    double cumuDilateStrainOctaCommitted;
    double maxCumuDilateStrainOctaCommitted;
    double cumuTranslateStrainOctaCommitted;
    double prePPZStrainOctaCommitted;
    double oppoPrePPZStrainOctaCommitted;
    T2Vector PPZPivotCommitted;
    T2Vector PPZCenterCommitted;
    T2Vector lockStressCommitted;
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
    void initSurfaceUpdate();
    void initStrainUpdate();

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
                        double plasticPotential,int crossedSurface) const;
    //return 1 if stress locked; o/w return 0.
    int stressCorrection(int crossedSurface);
    void updateActiveSurface();
    void updateInnerSurface();

    // Return 1 if crossing the active surface; return 0 o/w
    int  isCrossingNextSurface() const;
};

} // namespace OpenSees
