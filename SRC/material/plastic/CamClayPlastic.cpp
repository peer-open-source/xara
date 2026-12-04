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
// the cutting-plane return mapping of Ortiz and Simo (1986).
//
// material CamClayPlastic tag {2 isotropic parameters} 
//    -clamda lambda 
//    -ckappa kappa 
//    -c c 
//    -M M 
//    -e0 e0 
//    -pi0 pi0
//    -YFtol tol -maxIter n -density rho
//===----------------------------------------------------------------------===//
//
//
#include "CamClayPlastic.h"
#include <VectorND.h>
#include <Voigt.hpp>
#include <MatrixND.h>
#include <Logging.h>
#include <cmath>
#include <limits>
#include <cstring>
#include <algorithm>

using namespace OpenSees;

static const double EPS_DBL = std::numeric_limits<double>::epsilon();

CamClayPlastic::CamClayPlastic(int tag,
                     double E_, double nu_,
                     double lambda,
                     double kappa,
                     double c, double M,
                     double e0, double pi0,
                     double density,
                     double YFtol,
                     int MaxIter)
: NDMaterial(tag, 0),
  E(E_), nu(nu_),
  lambda_(lambda), kappa_(kappa),
  c_(c), M_(M),
  e0_(e0), pi0_(pi0),
  density_(density),
  newton_tolerance(YFtol), MaxIter_(MaxIter),
  past{}, pres{}, Ce{}, C{}, eps{},
  retInitialTangent(Ce), retTangent(C),
  retStress(pres.sig), retStrain(eps)
{
  G = E/2./(1. +    nu);
  k = E/3./(1. - 2.*nu);

  beta_ = lambda_/(1.0 + e0_);
  Hpi_  = (lambda_ != kappa_) ? (1.0 + e0_)/(lambda_ - kappa_) : 0.0;

  this->revertToStart();
  this->commitState();
}

CamClayPlastic::~CamClayPlastic() = default;

//
// Core state determination
//
int
CamClayPlastic::updateState(const VectorND<6> &eps)
{
  const int status = this->integrate(past, eps, pres, 0);

  if (status < 0) {
    // Currently cannot print since opserr is not thread safe.
    return -1;
  }

  const bool plastic = (status == 1);

  //
  // Tangent
  //
  bool done = false;
  if constexpr (tangent_type == TangentType::Numerical) {
    // Forward differences on the stress update from the committed state
    State tmp;
    done = true;
    for (int j=0; j<6; j++) {
      VectorND<6> eps_j = eps;
      eps_j[j] += fd_perturbation;
      if (this->integrate(past, eps_j, tmp, 0) < 0) {
        // fall back to the continuum tangent
        done = false;
        break;
      }
      for (int i=0; i<6; i++)
        C(i,j) = (tmp.sig[i] - pres.sig[i])/fd_perturbation;
    }
  }
  if (!done)
    this->tangent(pres, plastic, C);

  // Currently not computing energy
  if (false) {
    // Energy computations (use avg stress with Deps)
    const VectorND<6> sigav = (pres.sig + past.sig) * 0.5;
    const VectorND<6> Deps  = pres.eps - past.eps;
    const VectorND<6> Deps_p = pres.eps_p - past.eps_p;
    pres.Estr = past.Estr + sigav.dot(Deps);
    pres.Ehst = past.Ehst + sigav.dot(Deps_p);
  }

  return 0;
}


int
CamClayPlastic::integrate(const State& past,
                          const VectorND<6>& eps,
                          State& pres,
                          int depth) const noexcept
{
  int iter = 0;
  const int status = this->returnMap(past, eps, pres, iter);

  if (status >= 0 || depth >= max_subdivisions)
    return status;

  //
  // Bisect the strain increment and integrate the halves in sequence
  //
  State mid;
  VectorND<6> eps_mid = past.eps;
  eps_mid.addVector(0.5, eps, 0.5);

  if (this->integrate(past, eps_mid, mid, depth+1) < 0)
    return -1;

  return this->integrate(mid, eps, pres, depth+1);
}


int
CamClayPlastic::returnMap(const State& past,
                          const VectorND<6>& eps,
                          State& pres,
                          int& iter) const noexcept
{
  //
  // (ii) Elastic predictor
  //
  const VectorND<6> eps_e   = eps - past.eps_p;
  const double      theta_e = Voigt::Trace(eps_e);
  const VectorND<6> e_dev   = Voigt::Dev(eps_e);

  // Pressure from the volumetric law, warm-started at the committed pressure
  double p;
  if (Elastic::pressure(*this, theta_e, Voigt::Trace(past.sig)/3.0, p) != 0)
    return -1;

  // sig = 2G e_dev + p 1  (engineering shear strains)
  VectorND<6> sig;
  for (int i=0; i<3; i++)
    sig[i] = 2.0*G*e_dev[i] + p;
  for (int i=3; i<6; i++)
    sig[i] =     G*e_dev[i];

  double pi = past.pi;

  //
  // (iii) Check for yielding
  //
  Yield Y = Yield::evaluate(*this, sig, pi);
  if (!std::isfinite(Y.phi))
    return -6;

  double g_tol, f_tol;
  this->scale_tolerance(Y.phi, pi, g_tol, f_tol);

  iter = 0;
  if (Y.phi <= f_tol) {
    pres.sig   = sig;
    pres.eps   = eps;
    pres.eps_p = past.eps_p;
    pres.pi    = pi;
    pres.Estr  = past.Estr;
    pres.Ehst  = past.Ehst;
    return 0;
  }

  //
  // (iv) Plastic corrector
  //
  double theta = theta_e;   // elastic volumetric strain (CutIntegration::Exponential)
  while (std::fabs(Y.phi) > g_tol) {

    if (iter >= MaxIter_)
      return -1;

    const double Kt  = Elastic::bulk(*this, Y.p);
    const double h   = Hardening::h(*this, pi, Y.phi_p);

    // nu:D:nu = K phi_p^2 + 2G phi_s^2 (s:s)
    const double ss  = Voigt::Dot(Y.s, Y.s, 1);
    const double nDn = Kt*Y.phi_p*Y.phi_p + 2.0*G*Y.phi_s*Y.phi_s*ss;
    const double den = nDn - Y.xi*h;
    if (!(den > 0.0))
      return -2;

    const double dgamma = Y.phi/den;

    switch (cut_integration) {
      case CutIntegration::Exponential: {
        // Integrate d(sig)/d(gamma) = -D:nu over the cut with nu frozen:
        // the deviatoric stress decays exponentially, s <- s exp(-2G dgamma phi_s),
        // and the pressure follows the elastic law at theta <- theta - dgamma phi_p
        theta -= dgamma*Y.phi_p;
        if (Elastic::pressure(*this, theta, p, p) != 0)
          return -1;
        sig = Y.s * std::exp(-2.0*G*dgamma*Y.phi_s);
        Voigt::AddVol(sig, p);
        break;
      }
      case CutIntegration::Explicit:
      default: {
        // sig <- sig - dgamma * D:nu,  D:nu = K phi_p 1 + 2G phi_s s
        double fdev = 2.0*G*dgamma*Y.phi_s;
        if (fdev > 1.0) {
          // The cut would reverse the deviatoric stress. This can only occur for
          // trial states far outside the surface on the wet side with a small
          // deviatoric component; sub-incrementation is requested unless the
          // deviatoric stress is negligible, in which case it is simply zeroed.
          if (Y.q > f_tol)
            return -3;
          fdev = 1.0;
        }
        sig.addVector(1.0, Y.s, -fdev);
        Voigt::AddVol(sig, -dgamma*Kt*Y.phi_p);
        break;
      }
    }

    // pi <- pi + dgamma * h
    pi = Hardening::update(*this, pi, Y.phi_p, dgamma);
    if (!(pi + c_ > 0.0))
      return -4;

    Y = Yield::evaluate(*this, sig, pi);
    iter++;

    // the logarithmic elastic law is only defined for p < c
    if (beta_ != 0.0 && !(Y.p < c_))
      return -5;
    if (!std::isfinite(Y.phi))
      return -6;
  }

  //
  // (v) Plastic updates at converged stress
  //

  // Elastic strain from the elastic law: eps_e = s/(2G) + theta(p)/3 * 1
  VectorND<6> eps_e_new;
  const double theta_n1 = Elastic::theta(*this, Y.p);
  for (int i=0; i<3; i++)
    eps_e_new[i] = Y.s[i]/(2.0*G) + theta_n1/3.0;
  for (int i=3; i<6; i++)
    eps_e_new[i] = Y.s[i]/G;   // engineering shear

  pres.sig   = sig;
  pres.eps   = eps;
  pres.eps_p = eps - eps_e_new;
  pres.pi    = pi;
  pres.Estr  = past.Estr;
  pres.Ehst  = past.Ehst;
  return 1;
}


void
CamClayPlastic::tangent(const State& s, bool plastic, MatrixND<6,6>& C) const noexcept
{
  const Yield  Y  = Yield::evaluate(*this, s.sig, s.pi);
  const double Kt = Elastic::bulk(*this, Y.p);

  // Elastic tangent D = K 1(x)1 + 2G IIdev
  C.zero();
  Voigt::AddVol(C, Kt);
  Voigt::AddDev(C, 2.0*G);
  // C.addMatrix(Voigt::IIdevCon, 2.0*G);

  if (!plastic)
    return;

  //
  // Continuum elastoplastic tangent
  //
  const double h   = Hardening::h(*this, s.pi, Y.phi_p);
  const double ss  = Voigt::Dot(Y.s, Y.s, 1);
  const double nDn = Kt*Y.phi_p*Y.phi_p + 2.0*G*Y.phi_s*Y.phi_s*ss;
  const double den = nDn - Y.xi*h;
  if (!(den > 0.0))
    return;

  // D:nu
  VectorND<6> Dn = Y.s * (2.0*G*Y.phi_s);
  Voigt::AddVol(Dn, Kt*Y.phi_p);

  C.addTensorProduct(Dn, Dn, -1.0/den);
}


void
CamClayPlastic::scale_tolerance(double phi_tr, double pi, double& gtol, double& ftol) const noexcept
{
  // Semi-axis of the yield surface sets the stress scale
  const double yieldRadius = 0.5*(pi + c_);

  const double yieldScale = std::max(
      1.0,
      std::max(std::fabs(phi_tr), std::fabs(yieldRadius))
  );

  double round_tol = 256.0*EPS_DBL*yieldScale;

  gtol = std::max(
      newton_tolerance,
      round_tol
  );
  ftol = std::max(1e-10*yieldScale, round_tol);
}

//
// NDMaterial API
//

int
CamClayPlastic::setTrialStrain(const Vector &v)
{
  for (int i=0;i<6;i++)
    eps[i] = v(i);
  return updateState(eps);
}

int
CamClayPlastic::setTrialStrainIncr(const Vector &dv)
{
  for (int i=0;i<6;i++)
    eps[i] += dv(i);
  return updateState(eps);
}


int
CamClayPlastic::commitState()
{
  past = pres;
  return 0;
}


int
CamClayPlastic::revertToLastCommit()
{
  pres = past;
  eps  = past.eps;
  // Elastic tangent at the committed stress
  this->tangent(past, false, C);
  return 0;
}


int
CamClayPlastic::revertToStart()
{
  // Zero present/past
  eps.zero();

  pres.sig.zero();
  pres.eps.zero();
  pres.eps_p.zero();
  pres.pi    = pi0_;
  pres.Estr  = 0.0;
  pres.Ehst  = 0.0;

  past = pres;

  // Elastic stiffness at zero stress
  this->tangent(pres, false, Ce);
  C = Ce;

  return 0;
}


const Matrix &
CamClayPlastic::getTangent()
{
  // return wrapper around C
  return retTangent;
}

const Matrix &
CamClayPlastic::getInitialTangent()
{
  return retInitialTangent;
}

const Vector &
CamClayPlastic::getStress()
{
  return retStress;
}

const Vector &
CamClayPlastic::getStrain()
{
  return retStrain;
}


NDMaterial *
CamClayPlastic::getCopy()
{
  auto *m = new CamClayPlastic(this->getTag(),
                               E, nu,
                               lambda_, kappa_,
                               c_, M_,
                               e0_, pi0_,
                               density_,
                               newton_tolerance, MaxIter_);
  m->Ce   = this->Ce;
  m->C    = this->C;
  m->eps  = this->eps;
  m->past = this->past;
  m->pres = this->pres;
  return m;
}


NDMaterial *
CamClayPlastic::getCopy(const char *type)
{
  if (type && std::strcmp(type, "ThreeDimensional") == 0)
    return this->getCopy();

  return NDMaterial::getCopy(type);
}



void
CamClayPlastic::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"E\": " << E << ", ";
    s << "\"nu\": " << nu << ", ";
    s << "\"lambda\": " << lambda_ << ", ";
    s << "\"kappa\": " << kappa_ << ", ";
    s << "\"c\": " << c_ << ", ";
    s << "\"M\": " << M_ << ", ";
    s << "\"e0\": " << e0_ << ", ";
    s << "\"pi0\": " << pi0_ << ", ";
    s << "\"gtol\": " << newton_tolerance << ", ";
    s << "\"MaxIter\": " << MaxIter_ << ", ";
    s << "\"density\": " << this->getRho();
    s << "}";
  }
  else {
    s << "CamClayPlastic tag: " << this->getTag()
      << " E: " << E << " nu: " << nu
      << " lambda: " << lambda_ << " kappa: " << kappa_
      << " c: " << c_ << " M: " << M_
      << " e0: " << e0_ << " pi0: " << pi0_
      << " tol: " << newton_tolerance << " iters: " << MaxIter_
      << " rho: " << density_ << "\n";
  }
}
