//
// Adapted from PressureIndependMultiYield
//
// Created: October 2026
//
#pragma once

#include <NDMaterial.h>
#include "soil/T2Vector.h"
#include <Matrix.h>
#include "SoilStage.h"


namespace OpenSees {
class MultiYieldSurface;

class MisesMultiyield01 : public NDMaterial
{
public:
    // Initialization constructor
    MisesMultiyield01 (int tag, 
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
    MisesMultiyield01(const MisesMultiyield01 &);

    // Destructor: clean up memory storage space.
    virtual ~MisesMultiyield01();

    const char *getClassType() const {return "MisesMultiyield01";}

    double getRho() {return m_data.density;} ;

    // Sets the values of the trial strain tensor.
    int setTrialStrain (const Vector &strain);
    int setTrialStrain(const Vector &v, const Vector &r);
    int setTrialStrainIncr(const Vector &v);
    int setTrialStrainIncr(const Vector &v, const Vector &r);

    // Calculates current tangent stiffness.
    const Matrix &getTangent();
    const Matrix &getInitialTangent ();
    
    void getBackbone(Matrix &) const;

    // Calculates the corresponding stress increment (rate), for a given strain increment. 
    const Vector &getStress();
    const Vector &getStrain();
    const Vector &getCommittedStress () const;
    const Vector &getStressToRecord (int numOutput) const; // Added by Alborz Ghofrani - UW
    const Vector &getCommittedStrain() const;

    // Accepts the current trial strain values as being on the solution path, and updates 
    // all model parameters related to stress/strain states. Return 0 on success.
    int commitState();
    int revertToLastCommit();
    int revertToStart() {return 0;}

    // Return an exact copy of itself.
    NDMaterial *getCopy();

    NDMaterial *getCopy(const char *code);

    const char *getType() const;

    // Return the number of strain components (6).
    int getOrder() const ;  

    Response *setResponse (const char **argv, int argc, OPS_Stream &s);
    int getResponse (int responseID, Information &matInformation);
    void Print(OPS_Stream &s, int flag);

    int setParameter(const char **argv, int argc, Parameter &param);
    int updateParameter(int responseID, Information &eleInformation);	

    // RWB; PyLiq1 & TzLiq1 need to see the excess pore pressure and initial stresses.
    friend class PyLiq1;
    friend class TzLiq1;
    friend class QzLiq1; // Sumeet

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

    struct MatHist {
      int active_surface;
      MultiYieldSurface * surfaces; // NOTE: surfaces[0] is not used
    } m_past, m_pres;

    struct MatState {
        // int e2p;
        double refShearModulus;
        double refBulkModulus;
    } m_state;

	// internal
	static Matrix theTangent;
	int e2p;
	T2Vector currentStress;
	T2Vector trialStress;
	T2Vector currentStrain;
	T2Vector strainRate;
	static T2Vector subStrainRate;
    double * mGredu;

	void elast2Plast();
	// Called by constructor
	void setUpSurfaces(double *, double cohesion);

	double yieldFunc(const T2Vector &stress, const MultiYieldSurface * surfaces, int i) const;

	void deviatorScaling(T2Vector &stress, const MultiYieldSurface * surfaces, int i, int count=0) const;

	void initSurfaceUpdate();
	void paramScaling();
	// Return num_strain_subincre
	int setSubStrainRate() const;

	int isLoadReversal() const;
	void getContactStress(T2Vector &contactStress) const;
	void getSurfaceNormal(const T2Vector & stress, Vector &surfaceNormal) const;
	void setTrialStress(T2Vector & stress); 
	double getLoadingFunc(const T2Vector & contact, const Vector & surfaceNormal,int crossedSurface) const;
	void stressCorrection(int crossedSurface);
	void updateActiveSurface();
	void updateInnerSurface();

	// Return 1 if crossing the active surface; return 0 o/w
	int  isCrossingNextSurface() const;
};

} // namespace OpenSees
