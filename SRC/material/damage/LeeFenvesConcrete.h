//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
//===----------------------------------------------------------------------===//
//
//
// Plastic–damage concrete (Lee–Fenves 1998)
//
//  the function describes the triaxial stress-strain relation of the concrete
//  material model with damage plasticity by Lee/Fenves [1] and Lee [2] 
//  excluding viscous strain-rate effects;
//
//  REFERENCES
//  [1] Lee, Jeeho, and Gregory L. Fenves. 
//      "Plastic-Damage Model for Cyclic Loading of Concrete Structures."
//      Journal of Engineering Mechanics 124, no. 8 (August 1, 1998): 892–900.
//      https://doi.org/10.1061/(ASCE)0733-9399(1998)124:8(892).
//  [2] Lee, Jeeho.
//      "Theory and Implementation of Plastic-Damage Model for Concrete 
//      Structures under Cyclic and Dynamic Loading." 
//      Thesis Ph.D. in Civil and Environmental Engineering-University of California, Berkeley, 
//      May 1996.
//  [3] Lubliner, J., J. Oliver, S. Oller, and E. Oñate. 
//      "A Plastic-Damage Model for Concrete." 
//      International Journal of Solids and Structures 25, no. 3 (January 1, 1989): 299–326. 
//      https://doi.org/10.1016/0020-7683(89)90050-4.
//
//===----------------------------------------------------------------------===//
//
//  MATDATA is a data structure with material property information in fields (default values)
//  - E      = initial modulus
//  - nu     = Poisson ratio              
//  - fc0    = compressive strength
//  - ft0    = tensile     strength
//  - Gc     = compressive fracture energy
//  - Gt     = tensile fracture energy
//  - Lc     = finite element characteristic length in compression
//  - Lt     = finite element characteristic length in tension
//  - fb0_fc0= ratio of biaxial to uniaxial concrete compressive strength             (1.16)
//  - YFtol  = tolerance for the yield function                                   (1000*eps)
//  - RWtol  = tolerance for the relative work increment during return mapping       (1e-16)
//  - MaxIter= maximum number of iterations for the return map algorithm                (10)
//  - Ftype  = yield function option                                             ('BarcaJL')
//    -----    'DP'       - Drucker-Prager  
//    -----    'BarcaOne' - as described in [3]
//    -----    'BarcaJL'  - as described in [1],[2]
//    alpha  = yield function pressure coefficient               ((fb0_fc0-1)/(2*fb0_fc0-1))
//    Gtype  = plasic potential function option                                       ('DP')
//    -----    'DP'  - Drucker-Prager, as described in [1],[2]
//    -----    'HDP' - hyperbolic Drucker-Prager
//    alphap = plastic dilatancy parameter                                             (0.2)
//    epsil  = eccentricity parameter for HDP potential surface             (0.1/alphap/ft0)
//    dTobT  = damage parameter for tension                                           (1.05)
//    Dt     = damage parameter for tension                                            (0.5)
//    aC     = damage parameter for compression                                       (7.87)
//    Dc     = damage parameter for compression                                        (0.4)
//  ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
//  MATSTATE is a data structure with information about the current material state in fields
//  -- eps    = total strain
//  -- Deps   = strain increments from last convergence
//  -- DDeps  = strain increments from last iteration
//  -- epsdot = strain rate
//  -- km     = material (tangent) modulus
//  -- sig    = stress
//  -- Past   = material history variables at last converged state
//  -- Pres   = current values of material history variables
//
// Past and Pres contain the following history variable(s):
//     -------- eps_p = plastic strains                             (6x1)                          
//     -------- kappa = damage evolution variables                  (2x1)              
//     -------- dc    =     tensile/positive scalar damage variable (scalar)
//     -------- dt    = compressive/negative scalar damage variable (scalar)
//     -------- d     =                total scalar damage variable (scalar) 
//     -------- sig   = stress (for energy calculations)            (6x1)
//     -------- Estr  = strain     energy                           (scalar)
//     -------- Ehst  = hysteretic energy                           (scalar)
//
//
// Notes for Nikolay about C++:
//
// - Functions below are sometimes marked with 'override' or 'const':
//   - 'override' tells you that the function implements a virtual class method,
//     which means that it is part of the interface
//   - 'const' (when added at the *end* of a function signature as opposed to just an argument) 
//     tells you that the function does not modify the object's state. 
//     In a way this is optional, but I like to add it because (1) it helps readers
//     of the code understand where the state is modified, and (2) it allows the compiler 
//     to make optimizations
//
#pragma once
#include <NDMaterial.h>
#include <MatrixND.h>
#include <Vector3D.h>
#include <ID.h>

#include <array>

class Vector;
class Matrix;

namespace OpenSees {

class LeeFenvesConcrete : public NDMaterial
{
public:
  enum class YieldType {
    DruckerPrager,
    BarcaOne,
    BarcaJL,
  };

  enum class PotentialType {
    Associated,
    DruckerPrager,
    HyperbolicDruckerPrager,
  };

  LeeFenvesConcrete(int    tag,
                    double E,
                    double nu,
                    double fc0, 
                    double ft0,
                    double Gc,  
                    double Gt,
                    double Lc,
                    double Lt,
                    double fb0_fc0,
                    double YFtol,
                    double RWtol,
                    int    MaxIter,
                    YieldType     Ftype,
                    PotentialType Gtype,
                    double alphap,
                    double epsil,     // 0.1/(alphap*ft0) is set in ctor if 0
                    double dTobT,
                    double Dt,
                    double aC,
                    double Dc,
                    double density);

  ~LeeFenvesConcrete() override = default;

  bool threadSafe() const override { return true; }

  // state update
  int   setTrialStrain(const Vector &v) override;
  int   setTrialStrainIncr(const Vector &dv) override;

  // state accessors
  const Vector &getStress()            override;
  const Vector &getStrain()            override;
  const Matrix &getTangent()           override;
  const Matrix &getInitialTangent()    override;

  // state-management
  int commitState()             override;
  int revertToLastCommit()      override;
  int revertToStart()           override;

  // standard NDMaterial boiler-plate
  double getRho() override { return MatData.density; }
  NDMaterial *getCopy(const char *type) override;
  NDMaterial *getCopy()                 override;
  const char *getType()           const override { return "ThreeDimensional"; }
  int         getOrder()          const override { return 6; }
  const char *getClassType() const override { return "LeeFenvesConcrete"; }


  void Print(OPS_Stream &s, int flag) override;

private:
  //
  // material constants
  //
  struct {
    double E, nu;
    double fc0, ft0;
    double Gc,  Gt;
    double Lc,  Lt;
    // double fb0_fc0;
    double alpha;          // alpha = (fb0_fc0-1)/(2*fb0_fc0-1)
    double YFtol, RWtol;
    int    MaxIter;
    YieldType Ftype;
    PotentialType potentialType;
    double alphap;
    double epsil;
    double dTobT, Dt, aC, Dc;
    double density;
  } MatData;

  //
  // current/committed state
  //
  struct {
    struct {
      VectorND<6> eps{};
      VectorND<6> sig{};
      VectorND<6> sigE{};
      VectorND<6> eps_p{};
      // Damage
      VectorND<2> kappa{};
      double      dc = 0.0;
      double      dt = 0.0;
      double      d  = 0.0;
      // energy
      double      Estr = 0.0;
      double      Ehst = 0.0;
    } Past, Pres;
  } MatState;

  //   algorithmic tangents
  MatrixND<6,6> Ce;    // elastic
  MatrixND<6,6> Ct;    // consistent (current)
  MatrixND<6,6> CtC;   // committed

  // wrappers for OpenSees interface
  Vector  retStrain,  retStress;
  Matrix  retTangent, retInitialTangent;

  //
  // helper methods
  //
  // Cohesion
  struct CohesionState {
    double ftbar, ft, dt,  dftbar_dkt, dft_dkt, dDt_dkt;
    double fcbar, fc, dc,  dfcbar_dkc, dfc_dkc, dDc_dkc;
  };
  struct CohesionFnResult {
    double fbar, f, d, dftbar_dkappa, df_dkappa, dD_dkappa;
  };
  CohesionFnResult CohesionFn(double f0,
                              double kappa,
                              double a,
                              double d_over_b) const;

  CohesionState  CohesionFunction(const VectorND<2>& kappa) const;
  // Yield surface
  struct YieldState {
    double f;                 // yield function value
    VectorND<3> df_dsig;      // ∂f/∂σ_I
    VectorND<2> df_dkappa;    // ∂f/∂κ
  };
  YieldState     yield(const CohesionState&, const VectorND<3>&) const;
  // Damage
  struct DamageEvo {
    VectorND<2>    H;         // hardening
    MatrixND<2,3> dH_dsig;    // ∂H/∂σ_I
    MatrixND<2,2> dH_dkappa;  // ∂H/∂κ
    VectorND<3>   dG_dsig;    // ∂g/∂σ_I
    MatrixND<3,3> d2G_dsig2;  // ∂²g/∂σ_I²
  };
  DamageEvo     DamageEvolution(const CohesionState& Cohesion,
                                const VectorND<3>& sigI) const;
  double        TotalDamage(const CohesionState& Cohesion,
                            const VectorND<3>& sigI,
                            VectorND<2>* dD_dkappa=nullptr,
                            VectorND<3>* dD_dsigI=nullptr) const;

  // algorithmic tangent, principal-space closest-point
  MatrixND<6,6> ComputeTangent(
        const CohesionState& Cohesion,
        const YieldState& YldFun,
        const DamageEvo& DmgEvo,
        const VectorND<3>& sigI,
        double d,
        double Dgamma,
        const std::array<Vector3D,3>& V) const;
};

}
