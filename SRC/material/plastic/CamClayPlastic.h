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
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Cam-Clay plasticity with nonlinear volumetric elasticity, integrated with
// the cutting-plane return mapping algorithm of Ortiz and Simo [1].
//
// The material is the one used in Section 3 of [1] (eqs. 19-22 therein):
//
// - Volumetric elastic response is nonlinear (eq. 19 of [1]):
//
//       theta_e = p/k + lambda/(1+e0) * log( c/(c-p) ) ,     p < c
//
//   where theta_e = tr(eps_e), p = tr(sig)/3 (tension positive), k is the
//   bulk modulus of the particles, c the cohesion and e0 the initial void
//   ratio. The response is asymptotic to p = c in tension (the material loses
//   all volumetric stiffness when the cohesion is exceeded), and tends to the
//   linear particle response p = k*theta_e in compression. The tangent bulk
//   modulus is
//
//       K(p) = dp/dtheta_e = 1 / ( 1/k + lambda/((1+e0)(c-p)) )
//
// - Deviatoric elastic response is linear, s = 2G e_e, with G the shear
//   modulus of the particles. 
//
// - The yield function is (eq. 21 of [1])
//
//       f(sig, pi) = sqrt( (p - pc)^2 + (q/M)^2 ) - a
//   where:
//       a  = (pi + c)/2 ,   
//       pc = (c - pi)/2 ,
//       q  = sqrt(3/2 s:s)
//
//   with M the critical-state (friction) coefficient and pi the
//   preconsolidation pressure, which is the only internal variable. 
//   The elastic domain spans -pi <= p <= c; the critical state line q = M(c - p)
//   passes through the apex of the ellipse, where d(phi)/dp = 0.
//
// - Plastic flow is associated, r = nu = d(phi)/d(sig).
//
// - The hardening law (eq. 22 of [1]) is
//
//       dpi/dgamma = h(sig, pi) = -(1+e0)(pi + c)/(lambda - kappa) * d(phi)/dp
//
//   so that pi grows under plastic compaction (wet side, p < pc) and decays
//   under plastic dilation (dry side, p > pc). Softening is therefore
//   obtained for stress paths on the dry side of the critical state line.
//
//   NOTE: the roles of lambda and kappa in [1] are the reverse of the usual
//   Cam-Clay convention (where kappa is the elastic swelling index and
//   lambda the virgin compression index). The equations are implemented
//   here exactly as written in [1]; lambda > kappa is required for the
//   hardening modulus to be positive on the wet side.
//
// Integration algorithm:
//
// The return map is the cutting-plane scheme of Table I in [1], which only
// requires the yield function, its gradients, the hardening function and the
// tangent elastic moduli (no second derivatives). 
// The elastic predictor is obtained by inverting the volumetric law above 
// for the pressure (Newton on u = log(c - p), which is globally convergent 
// since the residual is concave and monotone in u). 
// Each plastic corrector step projects the stress onto the
// linearization of the yield surface using the tangent elastic moduli at the
// current iterate as the metric:
//
//       dgamma = phi / ( nu:D:nu - xi*h ) ,     xi = d(phi)/d(pi)
//       sig   <- sig - dgamma * D:nu
//       pi    <- pi  + dgamma * h
//
// and the iteration terminates when |phi| is below tolerance. The plastic
// strain is then recovered from the elastic law at the converged stress
// (step (v) of Table I in [1]), so that the stress-strain relation is
// satisfied exactly at commit.
//
// The following are not part of [1] and are controlled by compile-time
// parameters below:
//
// 1) Tangent. The cutting-plane algorithm does not lend itself to a closed
//    form consistent tangent. By default the continuum elastoplastic tangent
//
//       C = D - (D:nu) (x) (D:nu) / ( nu:D:nu - xi*h )
//
//    evaluated at the converged state is returned (TangentType::Continuum).
//    This is symmetric (associated flow) and yields linear, rather than
//    quadratic, convergence of the global Newton iteration for large steps.
//    A forward-difference tangent obtained by re-integrating perturbed
//    strain states is available (TangentType::Numerical); it costs six
//    additional return maps per state determination. For elastic steps the
//    continuum tangent D(sig) is exact.
//
// 2) Sub-incrementation. If a return map fails (no convergence, loss of
//    convexity of the cut, or an iterate leaving the admissible range
//    p < c, pi > -c), the strain increment is bisected and the halves are
//    integrated in sequence, recursively up to max_subdivisions levels.
//    Failure after that is reported by returning -1 from setTrialStrain.
//
// 3) Integration of each cut. CutIntegration::Explicit is the stress-space
//    update of Table I in [1]; each cut is an explicit Euler step of the
//    relaxation equations (8) of [1], and reaches the linearized yield
//    surface exactly. Because the deviatoric stress is scaled by (1 - x)
//    where the relaxation over the cut is exp(-x), large volumetric
//    overshoots on the wet side with a small deviatoric component relax the
//    deviatoric stress much too far (and would reverse it for x > 1; this
//    case is detected and sub-incremented). CutIntegration::Exponential
//    instead integrates the relaxation equations exactly over each cut with
//    the flow direction frozen: the deviatoric stress decays as exp(-x),
//    the pressure follows the elastic law at the updated elastic volumetric
//    strain, and pi follows the exact solution of dpi/dgamma = h. The cuts
//    then reach the yield surface only in the limit, but the iteration is
//    still quadratically convergent (one or two more iterations), the
//    reversal cannot occur, pi + c > 0 is guaranteed, and hydrostatic paths
//    are integrated exactly for any step size. On the isoerror grids of
//    Figs. 4-6 of [1] (increments up to five times the characteristic
//    strains at yield) the maximum error in the norm (23) of [1] is roughly
//    halved: 16% -> 9% from the hydrostatic point A, 8% -> 4% from the
//    critical point B and 27% -> 21% from the shear yield point C. The
//    default reproduces [1]; CutIntegration::Exponential is recommended for
//    production use.
//
// Parameters of [1] (Section 3): E = 1000, nu = 0.2, lambda = 0.1,
// kappa = 0.01, c = 0.5, M = 1.2, e0 = 2, pi0 = 5. With these, the
// characteristic strains at yield are theta_y = pi0/k = 0.009 and
// gamma_y = tau_y/G = 0.0026 (tau_y = M sqrt(pi0 c/3) in pure shear).
//
// TODO:
// - Consistent tangent via closest-point projection.
// - Viscoplastic extension (Table II of [1]).
// - Response/recorder support for the internal variable pi.
//
// References:
//
//  [1] Ortiz, M. and Simo, J.C. (1986)
//      "An analysis of a new class of integration algorithms for
//      elastoplastic constitutive relations"
//      International Journal for Numerical Methods in Engineering,
//      Vol. 23, pp. 353-366.
//  [2] Simo, J.C. and Ortiz, M. (1985)
//      "A unified approach to finite deformation elastoplastic analysis
//      based on the use of hyperelastic constitutive equations"
//      Computer Methods in Applied Mechanics and Engineering, Vol. 49,
//      pp. 221-245.
//  [3] Simo, Hughes (1998), Computational Inelasticity, Springer
//
//===----------------------------------------------------------------------===//
//
//
#pragma once
#include <NDMaterial.h>
#include <Voigt.hpp>
#include <MatrixND.h>
#include <VectorND.h>
#include <cmath>
#include <algorithm>
#include <limits>

class Vector;
class Matrix;
class OPS_Stream;
//
namespace OpenSees {


class CamClayPlastic : public NDMaterial
{
public:
  CamClayPlastic(int tag,
                 double E, double nu,         // elasticity of the particles
                 double lambda,               // logarithmic compressibility indices
                 double kappa,
                 double c, double M,          // cohesion, critical state coefficient
                 double e0,                   // initial void ratio
                 double pi0,                  // initial preconsolidation pressure
                 double density,
                 double YFtol = 1e-16,
                 int    MaxIter = 15);

  ~CamClayPlastic();

  const char *getClassType() const override {return "CamClayPlastic";}
  const char *getType() const override {return "ThreeDimensional";}

  // Copies
  NDMaterial *getCopy() override;
  NDMaterial *getCopy(const char *type) override;

  int getOrder() const override { return 6; }
  double getRho() override { return density_; }

  // State setting
  int setTrialStrain (const Vector &v) override;
  int setTrialStrainIncr (const Vector &dv) override;

  // Accessors
  const Matrix &getTangent() override;
  const Matrix &getInitialTangent() override;
  const Vector &getStress() override;
  const Vector &getStrain() override;
  bool threadSafe() const override {return true;}

  // History management
  int commitState() override;
  int revertToLastCommit() override;
  int revertToStart() override;

  // TaggedObject interface
  void Print(OPS_Stream &s, int flag) override;

private:
  // Parameters
  double E, nu, G, k;
  // Logarithmic compressibility indices (notation of [1])
  double lambda_, kappa_;
  // Cohesion and critical state coefficient
  double c_, M_;
  // Initial void ratio and preconsolidation pressure
  double e0_, pi0_;
  // Mass density
  double density_;
  // Solver control
  double newton_tolerance;
  int    MaxIter_;
  // Derived
  double beta_;   // lambda/(1+e0), coefficient of the logarithmic elastic term
  double Hpi_;    // (1+e0)/(lambda-kappa), hardening coefficient

  // History
  struct State {
    OpenSees::VectorND<6> sig;     // Cauchy stress
    OpenSees::VectorND<6> eps;     // total strain at commit
    OpenSees::VectorND<6> eps_p;   // plastic strain tensor
    double pi;                     // preconsolidation pressure
    double Estr;                   // strain energy
    double Ehst;                   // hysteretic energy
  } past, pres;

  // Tangent tensors
  OpenSees::MatrixND<6,6> Ce, C;

  // Trial/total strain & wrappers for OpenSees API
  OpenSees::VectorND<6>   eps;   // current total strain
  Matrix                  retInitialTangent, retTangent;
  Vector                  retStress, retStrain;

private:
  //
  // Compile-time algorithm parameters
  //
  enum class TangentType {
    Continuum,   // continuum elastoplastic tangent at the converged state
    Numerical    // forward differences on the stress update
  };
  static constexpr TangentType tangent_type = TangentType::Continuum;

  enum class CutIntegration {
    Explicit,    // stress-space update of Table I in [1]
    Exponential  // exact integration of the relaxation equations over each
                 // cut with the flow direction frozen
  };
  static constexpr CutIntegration cut_integration = CutIntegration::Explicit;

  // Maximum number of recursive bisections of the strain increment
  static constexpr int max_subdivisions = 4;
  // Perturbation for the numerical tangent (strain units)
  static constexpr double fd_perturbation = 1.0e-8;
  // Newton control for the inversion of the volumetric elastic law
  static constexpr int    MaxIterElastic = 50;
  static constexpr double tol_elastic    = 1.0e-12;


  // Core update
  int updateState(const VectorND<6> &eps);

  // Integrate the state from `past` to total strain `eps`, bisecting the
  // increment on failure. Returns 0 (elastic), 1 (plastic) or < 0 (failure).
  int integrate(const State& past, const VectorND<6>& eps, State& pres, int depth) const noexcept;

  // Cutting-plane return map (Table I of [1]) for one strain increment.
  // Returns 0 (elastic), 1 (plastic) or < 0 (failure).
  int returnMap(const State& past, const VectorND<6>& eps, State& pres, int& iter) const noexcept;

  // Continuum tangent at state `s`
  void tangent(const State& s, bool plastic, MatrixND<6,6>& C) const noexcept;

  inline void scale_tolerance(double phi_tr, double pi, double& gtol, double& ftol) const noexcept;

  //
  // Yield surface
  //
  struct Yield {
    double p, q;              // stress invariants
    VectorND<6> s;            // deviatoric stress
    double R;                 // sqrt( (p - pc)^2 + (q/M)^2 )
    double phi;               // yield function, eq. (21) of [1]
    double phi_p;             // d(phi)/dp
    double phi_s;             // d(phi)/ds = phi_s * s
    double xi;                // d(phi)/d(pi)

    // Normal to the yield surface: nu = phi_p/3 * 1 + phi_s * s
    static inline Yield 
    evaluate(const CamClayPlastic& m,
             const VectorND<6>& sig,
             double pi) noexcept {
      Yield Y;
      Y.p = Voigt::Trace(sig)/3.0;
      Y.s = Voigt::Dev(sig);
      Y.q = std::sqrt(1.5*Voigt::Dot(Y.s, Y.s, 1));

      const double a  = 0.5*(pi + m.c_);
      const double pc = 0.5*(m.c_ - pi);
      const double qM = Y.q/m.M_;
      Y.R   = std::sqrt((Y.p - pc)*(Y.p - pc) + qM*qM);
      Y.phi = Y.R - a;
      if (Y.R > 0.0) {
        Y.phi_p = (Y.p - pc)/Y.R;
        Y.phi_s = 1.5/(m.M_*m.M_*Y.R);
      } else {
        // center of the ellipse; only reached in the elastic domain
        Y.phi_p = 0.0;
        Y.phi_s = 0.0;
      }
      Y.xi = 0.5*(Y.phi_p - 1.0);
      return Y;
    }
  };

  //
  // Volumetric elastic law, eq. (19) of [1]
  //
  struct Elastic {
    // Volumetric strain as a function of pressure
    static inline double theta(const CamClayPlastic& m, double p) noexcept {
      double th = p/m.k;
      if (m.beta_ != 0.0)
        th += m.beta_*std::log(m.c_/(m.c_ - p));
      return th;
    }

    // Tangent bulk modulus dp/dtheta
    static inline double bulk(const CamClayPlastic& m, double p) noexcept {
      double compliance = 1.0/m.k;
      if (m.beta_ != 0.0)
        compliance += m.beta_/(m.c_ - p);
      return 1.0/compliance;
    }

    // Pressure as a function of volumetric strain (inverse of theta);
    // p0 is a starting guess. Returns 0 on success.
    static inline int pressure(const CamClayPlastic& m, double theta, double p0, double& p) noexcept {
      if (m.beta_ == 0.0) {
        p = m.k*theta;
        return 0;
      }
      // Newton on u = log(c - p). The residual
      //   f(u) = (c - exp(u))/k + beta*(log(c) - u) - theta
      // is concave and strictly decreasing, so the iteration is monotone
      // from any starting point to the right of the root; the first step
      // from the left is clamped by a lower bound p_lo <= p, for which
      // f(p_lo) <= 0 in the pressure variable.
      const double p_lo  = std::min(0.0, m.k*theta);
      const double u_max = std::log(m.c_ - p_lo);
      const double log_c = std::log(m.c_);
      const double ftol  = 4.0*std::numeric_limits<double>::epsilon()*std::max(1.0, std::fabs(theta));

      if (!(p0 < m.c_))
        p0 = p_lo;
      double u = std::log(m.c_ - p0);

      for (int i=0; i<MaxIterElastic; i++) {
        const double x  = std::exp(u);                           // c - p
        const double f  = (m.c_ - x)/m.k + m.beta_*(log_c - u) - theta;
        if (std::fabs(f) <= ftol) {
          p = m.c_ - x;
          return 0;
        }
        const double df = -x/m.k - m.beta_;
        const double du = -f/df;
        u += du;
        if (u > u_max)
          u = u_max;
        // quadratic convergence: a step of this size leaves an error at roundoff
        else if (std::fabs(du) <= tol_elastic*(1.0 + std::fabs(u))) {
          p = m.c_ - std::exp(u);
          return 0;
        }
      }
      p = m.c_ - std::exp(u);
      return -1;
    }
  };

  //
  // Hardening law, eq. (22) of [1]
  //
  struct Hardening {
    // h = dpi/dgamma
    static inline double h(const CamClayPlastic& m, double pi, double phi_p) noexcept {
      return -m.Hpi_*(pi + m.c_)*phi_p;
    }

    // Update pi over a corrector step of size dgamma
    static inline double update(const CamClayPlastic& m, double pi, double phi_p, double dgamma) noexcept {
      switch (cut_integration) {
        case CutIntegration::Exponential:
          return (pi + m.c_)*std::exp(-m.Hpi_*phi_p*dgamma) - m.c_;
        case CutIntegration::Explicit:
        default:
          return pi + dgamma*h(m, pi, phi_p);
      }
    }
  };
};

} // namespace OpenSees
