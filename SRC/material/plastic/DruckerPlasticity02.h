/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright for this material model is by Quan Gu  Xiamen Unv.   **
**                                                                    **
** Commercial use of this program without express permission of the   **
** Authors is strictly prohibited.                                    **
**                                                                    **
** ****************************************************************** */
//
//
// Implements the formulation with associated plastic flow and nonassociative hardening from Sections 2–3.
//
// From the abstract of [1]:
//
//   An application of the return mapping algorithm for the inviscid two 
//   invariant cap model, originally proposed by DiMaggio and Sandler, is presented. 
//   This cap model serves as an example for nonsmooth multisurface plasticity. 
//   Precise conditions for discrete loading in all possible modes are derived from 
//   the discrete Kuhn-Tucker conditions and new unconditionally stable 
//   closest point projection algorithms are presented. 
//   These are characterized by reducing local iterations on the constitutive equations 
//   to the solution of one nonlinear scalar equation for each of the different modes of the cap model. 
//   It is shown that the original cap model does not obey the principle 
//   of maximum plastic dissipation, because the hardening law for the cap 
//   is nonassociative, which leads to the undesirable feature of unsymmetric consistent tangent moduli. To overcome this drawback an associative hardening law is proposed for a restricted class of problems.
//
// Developed by:
//   Quan Gu (quangu@xmu.edu.cn)
//
// Reference: 
//
// [1] Hofstetter, G., J.C. Simo and R.L. Taylor, 
//     A modified cap-model: Closest point solution algorithms, 
//     Computers & Structures, 46 (1993),203-214.                                   
//
#pragma once
#include <stdlib.h>

#include <Vector.h>
#include <Matrix.h>
#include <NDMaterial.h>


class DruckerPlasticity02 : public NDMaterial {
public:
  enum class HardeningType {
    NonAssociative = 0,
    Associative    = 1
  };
  enum class FlowType {
    NonAssociative = 0,
    Associative    = 1
  };

  DruckerPlasticity02(int tag,
                  double G,
                  double K,
                  double rho,
                  double X,
                  double D,
                  double W,
                  double R,
                  double lambda,
                  double theta,
                  double beta,
                  double alpha,
                  double T,
                  double pTol_k
  );

  DruckerPlasticity02(const DruckerPlasticity02 & a);

  ~DruckerPlasticity02();
  
  double getRho();
  int setTrialStrain(const Vector &v);
  int setTrialStrain(const Vector &v, const Vector &r);
  int setTrialStrainIncr(const Vector &v);
  int setTrialStrainIncr(const Vector &v, const Vector &r);
  const Matrix &getTangent();
  const Matrix &getInitialTangent();
  
  const Vector &getStress();
  const Vector &getStrain();
  
  int commitState();
  int revertToLastCommit();
  int revertToStart();
  
  NDMaterial *getCopy();
  NDMaterial *getCopy(const char *code) ;
  
  const char *getType() const;
  int getOrder() const;

  
  Response* setResponse (const char **argv, int argc, OPS_Stream &output);
  int getResponse(int responseID, Information &matInformation);
  
  void Print(OPS_Stream &s, int flag);	

  // Sensitivity
public:
  int            setParameter             (const char **argv, int argc, Information &info);
  int            updateParameter          (int parameterID, Information &info);
  int            activateParameter        (int parameterID);


private:

  double CapBoundL(double k);
  double CapBoundX(double k); 
  double failureEnvelop(double I1);                           // Fe
  double CapSurface(double normS,double I1, double k);        // Fc
  double failureEnvelopDeriv(double I);
  double hardeningParameter_H(double k1, double k2); 
  int    Newton_k (double tol, int mode, double& solution /*, double normS, double I1, double k*/); // mode = 1,or 2, or 5-2)
  double Newton_I1(double tol, int mode, double normTS, double I1_trial ); // mode =5-1, or 3
  double Bisection(double tol, double normTS, double I1_trial ); // mode = 3
  
  int    findMode(double normS, double I1, double k);
  
  //  for consistent tangent modulus ---------------
  Matrix & dF2dSigma( int mode);
  Vector & dFdSigma(int mode);
  double dFdk(int OrderOfDerivative);  // order one or two, depending on OrderOfDerivative
  Vector dF2dSigmadk ();
  double dHdk(double k2); 
  double dFdIdk();
  
  int computeConsistentTangent(double gammar1, double gammar2, double gammar3, int mode);
  double tripleTensorProduct (Vector &A, Matrix &B, Vector &C);  // result = A:B:C
  
private:

  double shearModulus;
  double bulkModulus;
  double rho;
  double X;
  double D;
  double W;
  double R;
  double lambda;
  double theta;
  double beta;
  double alpha;
  double T;
  double deltPlastStrainI1;
  
  
  int theMode; // mode =1-6:  
  /* (1) the tension curoff mode: f3
     (2) the tension corner
     (3) the cap mode:  f2
     (4) the compressive corner mode
     (5) the failure mode:   f1
     (6) the elastic region
  */

  double tol_k;
  int flag; // show whether Newton is converged in mode =3
  
  // ---- history variables ---
  
  Vector CStrain;
  Vector CPlastStrain;
  Vector CStress;
  double CHardening_k;  // hardening parameter
  
  // --- trial variables ---
  
  Vector strain;
  Vector plastStrain;
  Vector stress;

  double stressI1;     // trace of stress at n+1 step
  Vector stressDev;    // stress at n+1 step
  Matrix theTangent;   
  
  double hardening_k;


// ---  classwide variables --

  static Matrix tempMatrix;
  static Vector tempVector;

  static constexpr bool ApplyCorrections = true;

private:
	Matrix *SHVs;
	int parameterID;
}; 
