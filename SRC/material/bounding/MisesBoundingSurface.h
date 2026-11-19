//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// J2 bounding-surface plasticity with Prager's translation rule
//
// This is an implementation of the "virtual bounding surface" model of
// Montans and Borja [1]. The yield surface
//
//     f(s) = || s - alpha || - r = 0,        r = p^e R
//
// (s deviatoric stress, || || Frobenius norm) translates according to Prager's
// rule, d(alpha) = d(lambda) n, exactly as in classical kinematically hardening
// J2 plasticity, and the stress update is the usual radial return. All of the
// nonlinearity enters through the effective hardening modulus, which is
// obtained from an infinite family of nested "hardening surfaces" of
// normalized radius p in [p^e, 1] (radius pR) that lie between the yield
// surface (p = p^e) and the bounding surface (p = 1, center beta). The surfaces
// are positioned by a homology (unloading stress sigma_0, bounding center beta)
//
//     alpha_p = sigma_0 + p (beta - sigma_0),
//
// and each carries a hardening modulus H_p(p) (a "density" over p), so that in
// proportional loading
//
//     1/H = 1/H_y + int_{p^e}^{p} dp'/H_p(p')  =  1/H_y + 1/H_b(p),       (73)
//
// where H_y is the kinematic hardening modulus of the yield surface and H_b(p)
// is the uniaxial-type hardening function (p = ||s||/R on the virgin curve).
// When the loading direction turns against the contact direction between the
// yield surface and the last hardened surface, a new homology is generated
// with sigma_0 at the contact point and beta at the *virtual* position
// beta = sigma_0 - R m, which gives Masing's rules (homological ratio 2) for
// any reversal stress. The positions of the surfaces that were not reached
// before the reversal are retained through a list of "memory" surfaces
// (Section 5.3 of [1]); when a memory surface is crossed again, the old
// homology is recovered and the virgin curve is rejoined.
//
// Integration is fully implicit (backward Euler), Section 5 of [1]. The step
// reduces to a scalar equation in the normalized radius p_{n+1} of the
// smallest surface that is not pushed by the yield surface, which is solved
// by a bracketed Newton iteration. The algorithmic tangent (Section 5.5 of
// [1]) is linearized consistently with the discrete integrals.
//
// Hardening curve
// ---------------
// The hardening curve enters the algorithm only through the compliance
// 1/H_b(p) and its derivative 1/H_p(p) = d(1/H_b)/dp, see hardening(). The
// exponential curve of [1] is provided,
//
//     H_b(p) = h (1/pt - 1)^m + H_0,     pt = (p - p^e)/(1 - p^e),       (74),(83)
//
// where h, m, H_0 already include the 2/3 factor of the uniaxial comparison
// (i.e. they are Frobenius-norm moduli, as R and r are Frobenius norms of the
// deviatoric stress: ||s|| = sqrt(2/3) sigma_11 in uniaxial tension and
// sqrt(2) tau_12 in simple shear). Other curves can be added by adding a case
// to Hardening::Curve and to hardening(); a curve given as H_b(p) only needs
// H_b and dH_b/dp. H_b must decrease from +infinity at p = p^e to H_0 >= 0 at
// p = 1.
//
// With H_0 > 0 the compliance 1/H_b(1) is finite, stresses may leave the
// bounding surface (p > 1) which then translates with the yield surface
// (Box VII of [1]), and the effective modulus saturates at (1/H_y + 1/H_0)^-1.
// With H_0 = 0 the compliance is singular at p = 1; the stress then never
// reaches the bounding surface, but the quadrature of the first moment of
// 1/H_p (see below) loses accuracy very close to it. H_0 > 0 is recommended,
// as in the examples of [1].
//
// Memory surfaces
// ---------------
// The number of stored memory surfaces is the compile-time constant
// MaxMemorySurfaces (L in [1]). With MaxMemorySurfaces = 0 no reversal history
// is kept: at a reversal the bounding surface itself is moved to the virtual
// position, so each unloading branch is the Masing branch of the virgin curve
// but the virgin curve is never rejoined (the classical overshooting of
// Masing-type models without memory). With MaxMemorySurfaces >= 1 the bounding
// surface is only moved when it is reached (p > 1), reversals store the last
// hardened surface, and when the storage is full the least significant surface
// is eliminated, Eq. (133) of [1].
//
// Notes on the implementation vs. [1]
// -----------------------------------
// - Integrals over p. On every homology piece the back-stress increment
//   Delta alpha_p of (62) is linear in p, so the integrals of (69) reduce to
//   the moments M0 = int 1/H_p dp and M1 = int p/H_p dp over each piece.
//   Integrating by parts, M0 is the exact difference of 1/H_b (so that (73)
//   holds exactly), and only M1 requires a quadrature, which is a composite
//   Simpson rule applied to the smooth function 1/H_b rather than to its
//   derivative as in Boxes IV-VI of [1]. The consistent tangent accounts for
//   the dependence of the Simpson nodes of the last segment on p_{n+1}, as in
//   [1]. The integration is always split at p_n (the "Option" of Box IV).
// - Box II "save" is read as: the last hardened surface (p_n, alpha_{b,n})
//   becomes the new memory surface and the yield surface becomes the new last
//   hardened surface (p_n <- p^e), so that Box III recovers both the new
//   contact homology below the old p_n and the old homology above it, as
//   Section 5.3 and Figure 4 of [1] require. Taken literally, the last line of
//   Box II ("p^u <- p^e, alpha^u <- alpha") would overwrite the promoted
//   surface with the yield surface and lose the old homology. MaxMemorySurfaces
//   counts memory surfaces only (Table II of [1] counts the yield and bounding
//   surfaces as well).
// - The compliance density is 1/H_p = -H_b'/H_b^2 from (74a); for H_0 = 0 it
//   equals 1/H_p of (74b) times (1 - p^e), a factor (74b) omits and that
//   makes (73) exact. This only matters when p^e is not small.
// - The Macaulay brackets on m^:Delta alpha_p of (69) are dropped as in Boxes
//   I and VI of [1]; only C_mn = <m^:n^> is kept.
// - Not implemented: the explicit relaxation of the contact direction with the
//   parameter tau, Eqs. (134)-(135) (tau -> infinity here), and viscosity.
//
// State at a Gauss point
// ----------------------
//   eps_p     plastic strain
//   alpha     yield surface center
//   beta      bounding surface center (alpha^0 of [1])
//   mem_p[i], mem_a[i], i < nmem   memory surfaces, decreasing p (alpha^i)
//   p_b, alpha_b   last hardened surface (alpha^{u+1} of [1]) and its radius
// The yield surface (p^e, alpha) closes the list used by Box III.
//
// References:
//
//  [1] Montans, F.J., Borja, R.I. (2002)
//      "Implicit J2-bounding surface plasticity using Prager's translation rule"
//      Int. J. Numer. Meth. Engng, 55:1129-1166
//  [2] Montans, F.J. (2000)
//      "Bounding surface plasticity model with extended Masing behaviour"
//      Comput. Methods Appl. Mech. Engrg., 182:135-162
//  [3] Simo, Hughes (1998), Computational Inelasticity, Springer
//
//===----------------------------------------------------------------------===//
//
// Written: Claudio M. Perez
//
#pragma once
#include <NDMaterial.h>
#include <Voigt.hpp>
#include <MatrixND.h>
#include <VectorND.h>
#include <array>

class Vector;
class Matrix;
class OPS_Stream;
//
namespace OpenSees {


class MisesBoundingSurface : public NDMaterial
{
public:
  //
  // Compile-time configuration
  //
  // Number of stored reversal (memory) surfaces, L in [1]. Zero keeps no
  // reversal history (see the header comment).
  static constexpr int MaxMemorySurfaces = 0;
  // Composite Simpson rule with 2n intervals per integration segment (n in [1]).
  static constexpr int SimpsonN = 2;

  enum class CurveType {
    Exponential      // H_b = h (1/pt - 1)^m + H0, Eqs. (74), (83)
  };
  MisesBoundingSurface(int tag,
                       double E, double nu,
                       double R,                   // bounding surface radius, ||s||
                       double r,                   // yield surface radius,    ||s||
                       double Hy,                  // yield surface hardening modulus (<= 0: infinite)
                       CurveType curve,
                       double h, double m,         // exponential hardening curve
                       double H0,                  // bounding surface hardening modulus
                       double density = 0.0,
                       double tol = 1e-10,         // local Newton tolerance, relative to R
                       int    MaxIter = 50);

  ~MisesBoundingSurface();

  const char *getClassType() const override {return "MisesBoundingSurface";}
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
  double E, nu, G, K;
  double R_, r_, pe_;          // bounding radius, yield radius, p^e = r/R
  double Hy_inv_;              // 1/H_y (zero for an infinitely hard yield surface)
  // Mass density
  double density_;

  // Hardening curve
  struct Hardening {
    CurveType curve;
    double h, m, H0;
  } hard_;
  // Solver control
  double newton_tolerance;
  int    MaxIter_;

  // Tangent tensors
  OpenSees::MatrixND<6,6> Ce, C;

  // Trial/total strain & wrappers for OpenSees API
  OpenSees::VectorND<6>   eps;   // current total strain
  Matrix                  retInitialTangent, retTangent;
  Vector                  retStress, retStrain;

  // History
  struct State {
    OpenSees::VectorND<6> sig;      // Cauchy stress
    OpenSees::VectorND<6> eps;      // total strain at commit
    OpenSees::VectorND<6> eps_p;    // plastic strain tensor
    OpenSees::VectorND<9> alpha;    // yield surface center (deviatoric)
    OpenSees::VectorND<9> beta;     // bounding surface center
    OpenSees::VectorND<9> alpha_b;  // center of the last hardened surface
    double                p_b;      // normalized radius of the last hardened surface
    std::array<double,                MaxMemorySurfaces> mem_p;  // memory surfaces, decreasing p
    std::array<OpenSees::VectorND<9>, MaxMemorySurfaces> mem_a;
    int                   nmem;
  } past, pres;

private:
  // Quantities that are fixed during the local iteration
  struct Step {
    OpenSees::VectorND<9> nhat;     // trial normal n^_{n+1}
    OpenSees::VectorND<9> mhat_n;   // contact direction m^_n at the last commit
    double ntr;                     // ||n^tr||
  };

  // Quantities evaluated for a trial p_{n+1} (Box I of [1])
  struct Iterate {
    double p, pbar;                 // p_{n+1}, min(p_{n+1}, 1)
    double dlam;                    // consistency parameter Delta lambda
    OpenSees::VectorND<9> alpha_b;  // alpha_{b,n+1}
    OpenSees::VectorND<9> bvec;     // b_{n+1} = beta_b - sigma_0b
    OpenSees::VectorND<9> alpha;    // alpha_{n+1}
    OpenSees::VectorND<9> m, mhat;  // m_{n+1} and its direction
    double mnorm, Cmn;              // ||m_{n+1}||, <m^:n^>
    double asc, bsc;                // a, b of Eqs. (91), (92)
    double Cs1;                     // int_{pe}^{pbar} dp/H_p = 1/H_b(pbar)
    OpenSees::VectorND<9> ab;       // int_{pe}^{pbar} Delta alpha_p/H_p dp
    double dgam_b;                  // Delta gamma_b
    double error, derror;           // Error and dError/dp
    double Xi, phi_b, zeta2_inv;    // partials of Delta gamma_b, (2 zeta)^-1
  };

  // Core update
  int updateState(const VectorND<6> &eps);

  // Hardening curve: compliance Cb = 1/H_b(p) and its derivative Cp = 1/H_p(p).
  // Returns nonzero when the compliance is not finite at p.
  int hardening(double p, double& Cb, double& Cp) const;

  int integrate_hardening(double& Cs1, VectorND<9>& ab, bool& last,
                          double& dCmt,
                          const Step& st,
                          const State& s,
                          const Iterate& it,
                          double pe, bool moving) const;
                                        
  // Homology in which the surface of normalized radius p lives (Box III):
  // alpha_p = sig0 + p*b. For p >= 1 both the unloading stress and the
  // bounding center coincide with beta (b = 0).
  void homology(const State& s, double p, VectorND<9>& sig0, VectorND<9>& b) const;

  // New homology at a reversal (Box I, Box II "save")
  void reversal(State& s, const VectorND<9>& mhat_n) const;

  // Evaluation of the scalar residual and its derivative for a given p (Box I)
  int evaluate(const State& s, const Step& st, double p, Iterate& it) const;

  // Solution of the scalar equation Error(p) = 0 for p in [p_b, ...)
  int solve(const State& s, const Step& st, Iterate& it) const;

  inline void scale_tolerance(double ntr, double& gtol, double& ftol) const noexcept;
};

} // namespace OpenSees
