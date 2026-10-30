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

// Written: Diego Turello(*), Alborz Ghofrani and Pedro Arduino
//            Sep 2017, University of Washington
//          (*) Universidad Nacional de C�rdoba, FCEFyN. Depto Estructuras.
//              Universidad Tecnol�gica Nacional, GIMNI.
//              CONICET
// 
// Description: This file contains the implementation for the Borja material class.
//
// See also MultiaxialCyclicPlasticity.
//
// Borja R.I, Amies, A.P.Multiaxial Cyclic Plasticity Model for Clays,
//   ASCE J.Geotech.Eng.Vol 120, No 6, 1051 - 1070
//

#include "BorjaAmies.h"
#include "BorjaAmies3D.h"
#include <Information.h>
#include <Parameter.h>
#include <cmath>
#include <string.h>
#include <assert.h> 
#include <limits>
#include <plastic/Voigt.hpp>

using namespace OpenSees;

// parameters

char  unsigned      BorjaAmies::m_ElastFlag = 1;  // --> default visco-elasto -plastic   
//char  unsigned      BorjaAmies::m_ElastFlag = 2; // default visco-elastic


// full constructor
BorjaAmies::BorjaAmies(int  tag, int classTag,
    double G,
    double K,
    double su,
    double rho,
    double h,
    double m,
    double chi,
    double beta)
: NDMaterial(tag, classTag)
, m_data{
    .K = K,
    .G = G,
    .density = rho
  }
, m_sigma0_n{}, m_sigma0_np1{}, m_stress_n{}, m_stress_np1{}, 
  m_strain_np1{}, m_strain_n{}, m_strainRate_n{}, m_strainRate_n1{}, 
  m_Cep(6, 6), m_Ce(6, 6), 
  m_D(6, 6),
  m_stress_vis_n{}, m_stress_vis_n1{}, m_stress_t_n1{}
{

  double m_poiss = (3.*K - 2.*G) / 2. / (3. * K + G);

  if (m_poiss > 0.5) {
    opserr << "\n ERROR! BorjaAmies Poiss can not be grater than 0.50!" << "\n";
    exit(-1);
    return;
  }

  m_su = su;
  m_bulk  = K;  // E / 3 / (1-2*nu)
  m_shear = G;  // E / 2 / (1 + nu);

  m_R = std::sqrt(8./3.)*su;
  m_kappa_inf = 1.0e10;

  m_data.curve_power.H = h;
  m_data.curve_power.m = m;
  m_data.curve_type = HardeningType::Exponential;
  m_data.beta = beta;

  m_kappa_n = m_kappa_inf;
  m_kappa_np1 = m_kappa_inf;
  m_psi_n = 2.*m_shear;
  m_chi = chi;

  //
  m_isElast2Plast = false;

  calcInitialTangent();
}


// destructor
BorjaAmies::~BorjaAmies()
{

}


//------------------- Plasticity ------------------------------------

void 
BorjaAmies::zero()
{

}

int
BorjaAmies::integrate()
{
  if (m_ElastFlag == 0) // Force elastic response
    elastic_integrator();
  else if (m_ElastFlag == 1) {  // ElastoPlastic response
    return plastic_integrator();
  }
  else if (m_ElastFlag == 2)
    viscoElastic_integrator();
  return 0;
}

void
BorjaAmies::elastic_integrator()
{
  VectorND<6> deps = m_strain_np1 - m_strain_n; // delta strain for the step
  m_stress_np1  = m_stress_n + m_Ce*deps;
  m_stress_t_n1 = m_stress_np1;
}

void
BorjaAmies::viscoElastic_integrator()
{
  // Update using strain rate from element
  //Vector dStrain = m_strain_np1 - m_strain_n; //delta strain for the step
  //m_stress_vis_n1 = m_D * (m_beta * m_strainRate_n1 + (1.0 - m_beta) * m_strainRate_n);
  //m_stress_np1 = m_stress_n + m_Ce * dStrain + m_D * ((1 - m_beta) * m_strainRate_n + m_beta * m_strainRate_n1);

  // Update using strain rate approx as dStrain/dt
  VectorND<6> dStrain = m_strain_np1 - m_strain_n; //delta strain for the step
  //m_stress_vis_n1 = m_D * (m_beta * m_strainRate_n1 + (1.0 - m_beta) * m_strainRate_n);
  double dt = 0.0;
  if (this->getTimeStep(dt) == 0) { 
    m_stress_vis_n1 = m_D * (dStrain) / dt;
  }
  else {
    m_stress_vis_n1 = m_stress_vis_n;
  }
  //m_stress_np1 = m_stress_n + m_Ce * dStrain + (m_stress_vis_n1 - m_stress_vis_n);
  //m_stress_t_n1 = m_stress_np1;
  m_stress_np1 = m_stress_n + m_Ce * dStrain;
  m_stress_t_n1 = m_stress_np1 + m_stress_vis_n1;
}


// plastic integration routine
int
BorjaAmies::plastic_integrator()
{
  const double tol_material = 1.0e-10;

  const double m_beta = m_data.beta;

  VectorND<6> dStrain     = m_strain_np1 - m_strain_n;
  VectorND<6> dStrain_dev = Voigt::Dev(dStrain);
  VectorND<6> devStrain   = convert_to_stressLike(dStrain_dev);
  double dStrain_vol      = Voigt::Trace(dStrain);
  double devStrainNorm    = vector_norm(dStrain_dev, 2);

  // Keep the committed response if the local solve fails.
  m_stress_np1 = m_stress_n;
  m_stress_vis_n1 = m_stress_vis_n;
  m_stress_t_n1 = m_stress_n + m_stress_vis_n;
  m_sigma0_np1 = m_sigma0_n;
  m_kappa_np1 = m_kappa_n;
  m_psi_np1 = m_psi_n;

  if (m_R <= 0.0 || m_beta < 0.0 || m_beta > 1.0 || m_kappa_n < 0.0) {
    opserr << "WARNING: BorjaAmies::plastic_integrator_v2 - invalid parameters or kappa\n";
    return -1;
  }

  VectorND<6> dev_stress_n = Voigt::Dev(m_stress_n);
  VectorND<6> sigma0 = m_sigma0_n;
  VectorND<6> dev_sigma0 = Voigt::Dev(sigma0);
  double loadingCond = Voigt::Dot(m_kappa_n/(1.0 + m_kappa_n)*dev_sigma0
                                  - dev_stress_n, dStrain_dev, 3);
  if (loadingCond > 0.0) {
    sigma0     = m_stress_n;
    dev_sigma0 = dev_stress_n;
  }

  VectorND<6> ds = dev_stress_n - dev_sigma0;
  bool restart = (vector_norm(ds, 1) == 0.0);
  double kappa = m_kappa_n;
  double psi   = m_psi_n;

  if (devStrainNorm >= small) {
    double radius2 = m_R*m_R;
    double gap     = radius2 - Voigt::Dot(dev_stress_n, dev_stress_n, 1);
    if (gap < -tol_material*radius2) {
      opserr << "WARNING: BorjaAmies::plastic_integrator_v2 - committed stress outside bounding surface\n";
      return -1;
    }

    double lambda = 0.0;
    if (restart) {
      // s_n == s_0: the image lies on s_n + lambda*devStrain.
      // Choose the forward intersection, including reversal from the bound.
      double se = Voigt::Dot(dev_stress_n, devStrain, 1);
      double ee = Voigt::Dot(devStrain, devStrain, 1);
      double rayGap = gap > 0.0 ? gap : 0.0;
      double root = std::sqrt(se*se + ee*rayGap);
      if (se > 0.0)
        lambda = rayGap/(root + se);
      else
        lambda = (root - se)/ee;
    }

    // Continuing loading is bracketed by 0 and kappa_n. On restart,
    // expand the upper endpoint until (1+kappa)*psi reaches lambda.
    double kappa_lo = 0.0;
    double kappa_hi = restart ? 1.0 : m_kappa_n;
    bool bracketed = false;
    bool converged = false;
    double res = 0.0;
    kappa = 0.0;

    for (int iteration_counter = 0; iteration_counter < max_iterations; iteration_counter++) {
      double dpsi;
      if (compute_psi(kappa, restart, psi, dpsi) != 0)
        break;

      double dres;
      if (restart) {
        res  = 2.0*((1.0 + kappa)*psi - lambda)*devStrainNorm/m_R;
        dres = 2.0*(psi + (1.0 + kappa)*dpsi)*devStrainNorm/m_R;
      }
      else {
        VectorND<6> dq = kappa*ds + (1.0 + kappa)*psi*devStrain;
        VectorND<6> q  = dev_stress_n + dq;
        VectorND<6> qprime = ds + (psi + (1.0 + kappa)*dpsi)*devStrain;
        // Expand the squared norm to retain small stress increments.
        res = (-gap + 2.0*Voigt::Dot(dev_stress_n, dq, 1) + Voigt::Dot(dq, dq, 1))/radius2;
        dres = 2.0*Voigt::Dot(q, qprime, 1)/radius2;
      }

      if (!std::isfinite(res))
        break;
      if (std::fabs(res) <= tol_material) {
        converged = true;
        break;
      }

      if (iteration_counter == 0) {
        // At beta == 0 the explicit stress increment can already exceed
        // the bound. Such a step has no admissible nonnegative kappa.
        if (res > 0.0 || kappa_hi <= 0.0)
          break;
        kappa = kappa_hi;
        continue;
      }

      if (res > 0.0) {
        kappa_hi = kappa;
        bracketed = true;
      }
      else {
        kappa_lo = kappa;
      }

      if (!bracketed) {
        kappa_hi *= 2.0;
        kappa = kappa_hi;
        continue;
      }

      // Newton within the bracket; otherwise take a bisection step.
      double next_kappa = 0.5*(kappa_lo + kappa_hi);
      if (std::isfinite(dres) && dres != 0.0)
        next_kappa = kappa - res/dres;
      if (!std::isfinite(next_kappa) || next_kappa <= kappa_lo || next_kappa >= kappa_hi)
        next_kappa = 0.5*(kappa_lo + kappa_hi);
      kappa = next_kappa;
    }

    if (!converged) {
      opserr << "WARNING: BorjaAmies scalar solve failed, residual = "
             << res << "\n";
      return -1;
    }
  }

  VectorND<6> eye{}; // TODO
  eye(0) = 1.0;
  eye(1) = 1.0;
  eye(2) = 1.0;

  m_sigma0_np1 = sigma0;
  m_kappa_np1  = kappa;
  m_psi_np1    = psi;
  m_stress_np1 = m_stress_n + m_bulk*dStrain_vol*eye + psi*devStrain;

  double dt = 0.0;
  if (this->getTimeStep(dt) == 0 && dt > 0.0)
    m_stress_vis_n1 = m_D*dStrain/dt;

  m_stress_t_n1 = m_stress_np1 + m_stress_vis_n1;
  return 0;
}


// Inner product
double 
BorjaAmies::inner_product(const VectorND<6> &x, const VectorND<6> &y, int type)
{
  double modifier = 1.0;
  double inner = 0.0;
  switch (type)
  {
  case 1: // stress : stress
      modifier = 2.0;
      break;
  case 2: // strain : strain
      modifier = 0.5;
      break;
  case 3: // stress : strain
      modifier = 1.0;
      break;
  default:
      break;
  }

  for (int i = 0; i < x.size(); i++)
    inner += x(i)*y(i) + (i > 2) * (modifier - 1.0) * x(i) * y(i);

  return inner;
}

// Norm of a vector
double
BorjaAmies::vector_norm(const VectorND<6>& x, int type)
{
  return std::sqrt(inner_product(x, x, type));
}

VectorND<6>
BorjaAmies::convert_to_stressLike(const VectorND<6>& v)
{
  VectorND<6> res = v;
  for (int ii = 3; ii < 6; ii++)
    res(ii) *= 0.5;

  return res;
}

const Matrix &
BorjaAmies::getDampTangent()
{
  return m_D;
}


// set up for initial elastic
void
BorjaAmies::calcInitialTangent()
{
  mn_Cep.zero();
  Voigt::AddDev(mn_Cep, m_shear);
  Voigt::AddVol(mn_Cep, m_bulk);
  for (int i = 0; i < 6; i++)
    for (int j = 0; j < 6; j++)
      m_Ce(i, j) = mn_Cep(i, j);

  m_D  = m_chi*m_Ce;

  return;
}


// hardening function
int
BorjaAmies::hardening(double kappa, double kappa_ref,
                      double& H, double& dH, double& ratio) const
{
  if (kappa < 0.0 || !std::isfinite(kappa) || !(kappa_ref > 0.0))
    return -1;

  if (m_data.curve_type == HardeningType::Exponential) {
    const auto &c_data = m_data.curve_power;
    double h = c_data.H;
    double m = c_data.m;
    if (!(h > 0.0) || !std::isfinite(h) || !(m > 0.0) || !std::isfinite(m))
      return -1;

    H  = h * std::pow(kappa, m);
    dH = h * m * std::pow(kappa, m - 1.0);
    ratio = std::pow(kappa/kappa_ref, m);

    if (kappa > 0.0) {
      // Recover representable products when an intermediate power over/underflows.
      double logk = std::log(kappa);
      if (H == 0.0 || !std::isfinite(H))
        H = std::exp(std::log(h) + m*logk);
      if (dH == 0.0 || !std::isfinite(dH))
        dH = std::exp(std::log(h) + std::log(m) + (m - 1.0)*logk);
      if (std::isfinite(kappa_ref) &&
          (kappa/kappa_ref == 0.0 || !std::isfinite(kappa/kappa_ref)))
        ratio = std::exp(m*(logk - std::log(kappa_ref)));
    }
    else {
      // Avoid an overflowing h*m multiplying zero at the bounding surface.
      if (m > 1.0)
        dH = 0.0;
      else if (m == 1.0)
        dH = h;
      else
        dH = std::numeric_limits<double>::infinity();
    }
  }
  else if (m_data.curve_type == HardeningType::Hyperbolic) {
    // H = 3G*kappa^2/(1 + 2*kappa), Borja-Amies Eq. (24).
    const double G = m_shear;
    double t = kappa/(kappa + 0.5);
    H  = (1.5*G*t)*kappa;
    dH =  1.5*G*t*(2.0 - t);
    ratio = 0.0;
    if (std::isfinite(kappa_ref)) {
      double t_ref = kappa_ref/(kappa_ref + 0.5);
      ratio = (kappa/kappa_ref)*(t/t_ref);
    }
  }
  else {
    return -1;
  }

  return !std::isnan(H) && !std::isnan(dH) && std::isfinite(ratio) ? 0 : -1;
}


// Stiffness from the original beta-weighted compliance equation.
// restart omits the old compliance (H_n = infinity); it is distinct from H_n = 0.
int
BorjaAmies::compute_psi(double kappa, bool restart, double& psi, double& dpsi) const
{
  if (kappa < 0.0 || !std::isfinite(kappa))
    return -1;

  const double beta = m_data.beta;
  const double infinity = std::numeric_limits<double>::infinity();
  dpsi = 0.0;
  if (beta == 0.0) {
    // Explicit integration: psi depends only on the old hardening.
    psi = 2.0*m_shear;
    if (!restart) {
      double Hn, dHn, ratio;
      if (hardening(m_kappa_n, infinity, Hn, dHn, ratio) != 0)
        return -1;
      if (Hn > 3.0*m_shear)
        psi /= 1.0 + 3.0*m_shear/Hn;
      else {
        double x = Hn/(3.0*m_shear);
        psi *= x/(x + 1.0);
      }
    }
    return std::isfinite(psi) ? 0 : -1;
  }

  if (!restart && beta < 1.0 && m_kappa_n == 0.0) {
    // Both supported laws have H(0) = 0. Avoid the undefined ratio 0/0.
    psi = 0.0;
    return 0;
  }

  double Hk, dHk, ratio;
  double kappa_ref = restart || beta == 1.0 ? infinity : m_kappa_n;
  if (hardening(kappa, kappa_ref, Hk, dHk, ratio) != 0 || !std::isfinite(Hk))
    return -1;

  double B = beta + (1.0 - beta)*ratio;
  if (Hk > 3.0*m_shear) {
    // Divide D by H/(3G) before forming psi or its derivative.
    double y = 3.0*m_shear/Hk;
    double D = 1.0 + B*y;
    psi = 2.0*m_shear/D;
    dpsi = psi*(beta/D)*(dHk/Hk)*y;
  }
  else {
    double x = Hk/(3.0*m_shear);
    double D = x + B;
    psi  = 2.0*m_shear*(x/D);
    dpsi = (2.0/3.0)*(beta/D)*(dHk/D);
  }

  // A singular derivative at kappa = 0 is valid for power exponents below one;
  // the bracketed solver then uses bisection. Reject other unrepresentable results.
  return std::isfinite(psi) && !std::isnan(dpsi) &&
         (std::isfinite(dpsi) || kappa == 0.0) ? 0 : -1;
}


NDMaterial*
BorjaAmies::getCopy(const char* type)
{
  if (strcmp(type, "ThreeDimensional") == 0 || strcmp(type, "3D") == 0) {
    BorjaAmies3D* clone = new BorjaAmies3D(
                  this->getTag(), m_shear, m_bulk, m_su, 
                  m_data.density, 
                  m_data.curve_power.H, m_data.curve_power.m, 
                  m_chi,
                  m_data.beta);
    clone->setDomain(*this);
    return clone;
  }
  else {
    return this->NDMaterial::getCopy(type);
  }
}



int
BorjaAmies::commitState()
{
  m_sigma0_n = m_sigma0_np1;
  m_stress_n = m_stress_np1;
  m_kappa_n  = m_kappa_np1;
  m_psi_n    = m_psi_np1;
  m_strain_n = m_strain_np1;
  m_strainRate_n = m_strainRate_n1;
  m_stress_vis_n = m_stress_vis_n1;

  return 0;
}

int
BorjaAmies::revertToLastCommit()
{
  return 0;
}


int
BorjaAmies::revertToStart() 
{
  // added: C.McGann, U.Washington for InitialStateAnalysis
  if (ops_InitialStateAnalysis) {
    // do nothing, keep state variables from last step
  }
  else {
    // normal call for revertToStart (not initialStateAnalysis)
    this->zero();
  }

  return 0;
}

int
BorjaAmies::setParameter(const char **argv, int argc, Parameter &param)
{
  int theMaterialTag;
  theMaterialTag = atoi(argv[1]);

  if (theMaterialTag == this->getTag()) {
    if (strcmp(argv[0], "updateMaterialStage") == 0) {
      // enforce elastic/elastoplastic response
      return param.addObject(1, this);
    }
    else if (strcmp(argv[0], "materialState") == 0) {
      // enforce elastic/elastoplastic response
      return param.addObject(2, this);
    }
  }
  return -1;
}


int
BorjaAmies::updateParameter(int responseID, Information &info)
{
  // called updateMaterialStage
  if (responseID == 1) {
    m_ElastFlag = info.theInt;
    m_isElast2Plast = true;
    return 0;
  }
  // called materialState in tcl file
  else if (responseID == 2) {
    m_ElastFlag = (int)info.theDouble;
    m_isElast2Plast = true;
    return 0;
  }
  return -1;
}

int
BorjaAmies::activateParameter(int paramID)
{
  // TODO : implement this
  return -1;
}



// send back the tangent 
const Matrix&
BorjaAmies::calcTangent()
{
  // Force elastic response
  if (m_ElastFlag == 0) {
    return m_Ce;
  }
  // ElastoPlastic response
  else if (m_ElastFlag == 1) {
    mn_Cep.zero();
    Voigt::AddVol(mn_Cep, m_bulk);
    Voigt::AddDev(mn_Cep, m_psi_np1);
    //
    VectorND<6> e  = Voigt::Dev(m_strain_np1);
    VectorND<6> de = e - Voigt::Dev(m_strain_n); // incremental deviatoric strain
    VectorND<6> ds = Voigt::Dev(m_stress_np1 - m_sigma0_np1);
    VectorND<6> n  = Voigt::Dev(m_stress_np1) + m_kappa_np1 * ds;

    double nn = vector_norm(n, 1);
    if (nn > small && ((m_psi_np1 > 0.0 && vector_norm(de, 2) >= small))) {
      n /= nn;
      const double psi   = m_psi_np1;
      const double kappa = m_kappa_np1;

      double a;
      bool restart = (vector_norm(Voigt::Dev(m_stress_n - m_sigma0_np1), 1) == 0.0);
      double step_psi;
      int status = compute_psi(kappa, restart, step_psi, a);

      if (status == 0 && a != 0.0) {
        const double denom = Voigt::Dot(n, ds, 1) + (1.0 + kappa)*a*Voigt::Dot(n, de, 3);

        const double zeta = (1.0 + kappa) * psi * a / denom;

        auto TP = Voigt::IIcon*Voigt::IIdevMix; // == Voigt::IIdevCon ?
        mn_Cep.addTensorProduct(TP*de, n, -zeta);
      }
    }

    //
    double dt = 0.0;
    if (this->getTimeStep(dt) == 0) {
      mn_Cep.addMatrix(m_D, 1.0/dt); // Adding viscous damping contribution to Cep
    }
    m_Cep.setData(mn_Cep);
    return m_Cep;
  }
  // ViscoElastic response
  else if (m_ElastFlag == 2) {
    m_Cep = m_Ce;
    double dt = 0.0;   
    if (this->getTimeStep(dt) == 0) {
      m_Cep += (1.0 / dt) * m_D; // Adding viscous damping contribution to Cep
    }
    return m_Cep;
  }
  else {
    opserr << "\n ERROR! BorjaAmies m_ElastFlag not valid - returning Ce" << "\n";
    return    m_Ce;
  }
}


void
BorjaAmies::Print(OPS_Stream & s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"G\": " << m_shear << ", ";
    s << "\"K\": " << m_bulk << ", ";
    s << "\"Su\": "      << m_su << ", ";
    s << "\"density\": " << m_data.density << ", ";
    s << "\"H\": "       << m_data.curve_power.H << ", ";
    s << "\"m\": "       << m_data.curve_power.m << ", ";
    s << "\"eta\": "     << m_chi << ", ";
    s << "\"beta\": "    << m_data.beta;
    s << "}";
  }
}

