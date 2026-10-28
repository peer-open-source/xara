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
#include <VectorND.h>
#include <MatrixND.h>

#include <Vector.h>
#include <Matrix.h>
#include <NDMaterial.h>

class DruckerPlasticity02 : public NDMaterial {
public:
  enum class HardeningType { NonAssociative = 0, Associative = 1 };
  enum class FlowType { NonAssociative = 0, Associative = 1 };
  enum class CapType {
    Original,
    Modified
  };

  DruckerPlasticity02(
      int tag, 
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
      bool restrict_kappa,
      CapType cap_type,
      double pTol_k);

  DruckerPlasticity02(const DruckerPlasticity02 &a);
  // Equal-sized API views copy values into their existing backing arrays.
  DruckerPlasticity02 &operator=(const DruckerPlasticity02 &other) = default;

  ~DruckerPlasticity02();

  const char *getClassType() const override { return "DruckerPlasticity02"; }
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
  NDMaterial *getCopy(const char *code);

  const char *getType() const;
  int getOrder() const;

  Response *setResponse(const char **argv, int argc, OPS_Stream &);
  int getResponse(int responseID, Information &);

  void Print(OPS_Stream &s, int flag);

  // Sensitivity
public:
  int setParameter(const char **argv, int argc, Information &);
  int updateParameter(int parameterID, Information &);
  int activateParameter(int parameterID);

private:
  double CapBoundL(double k) const;
  double CapBoundX(double k) const;
  double EvaluateFe(double I1) const;                     // Fe
  double EvaluateFc(double normS, double I1, double k) const; // Fc
  double failureEnvelopDeriv(double I) const;
  double hardeningParameter_H(double k1, double k2) const;
  int    Newton_k(double tol, int mode, double &solution) const; // mode = 1,or 2, or 5-2)
  double Newton_I1(double tol, int mode, double normTS, double I1_trial); // mode =5-1, or 3
  double Bisection(double tol, double normTS, double I1_trial);           // mode = 3

  int findMode(double normS, double I1, double k) const;

  // For tangent
  OpenSees::MatrixND<6,6> dF2dSigma(int mode) const;
  OpenSees::VectorND<6>   dFdSigma(int mode) const;
  double dFdk(int order) const;
  OpenSees::VectorND<6> dF2dSigmadk() const;
  double dHdk(double k2) const;
  double dFdIdk() const;

  int formTangent(double gammar1, double gammar2, double gammar3, int mode);

private:
  struct MatData {
    double G;
    double K;
    double density;
    //
    double Po; // was this->T
    CapType cap_type;
    //
    double Xo;
    FlowType      flow_type = FlowType::Associative;
    HardeningType hard_type = HardeningType::NonAssociative;
  } m_data;

  double D;
  double W;
  double R;
  double lambda;
  double theta;
  double beta;
  double alpha;
  double tol_k;
  bool restrict_kappa = false;
  static constexpr bool ApplyCorrections = false;

  double deltPlastStrainI1 = 0.0;

  int theMode = -10; // mode =1-6:
  /* (1) the tension curoff mode: f3
     (2) the tension corner
     (3) the cap mode:  f2
     (4) the compressive corner mode
     (5) the failure mode:   f1
     (6) the elastic region
  */

  int flag; // show whether Newton is converged in mode =3

  // ---- history variables ---

  OpenSees::VectorND<6> CStrain{};
  OpenSees::VectorND<6> CPlastStrain{};
  OpenSees::VectorND<6> CStress{};
  double CHardening_k = 0.0; // hardening parameter

  // --- trial variables ---

  OpenSees::VectorND<6> strain{};
  OpenSees::VectorND<6> plastStrain{};
  OpenSees::VectorND<6> stress{};

  double stressI1;                   // trace of stress at n+1 step
  OpenSees::VectorND<6> stressDev{}; // stress at n+1 step
  OpenSees::MatrixND<6, 6> theTangent{};

  double hardening_k = 0.0;

  // API return storage

  OpenSees::MatrixND<6,6> elastic3D{};
  OpenSees::VectorND<6>   outputStress{};
  OpenSees::VectorND<6>   outputStrain{};

  // Non-owning API views follow their backing storage. Assignment copies
  // values only, so these always remain bound to this instance.
  Matrix retTangent;
  Matrix retInitialTangent;
  Vector retStress;
  Vector retStrain;


private:
  int parameterID;
};
