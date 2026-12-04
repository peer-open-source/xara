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
// Lee-Fenves plastic-damage concrete.  This is a direct translation of
// ConcPlasDmg_LeeFenves3dMat.m in FEDEASLab.
//
#include "LeeFenvesConcrete.h"

#include <OPS_Stream.h>
#include <Voigt.hpp>
#include <eigen/SymEigDirect3D.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

using namespace OpenSees;

namespace {

constexpr double StressTolerance = 1.0e-16;

template <typename T>
inline int
signum(T value)
{
  return (T(0) < value) - (value < T(0));
}

// Full symmetric-tensor representation is
// [11, 22, 33, 12, 21, 23, 32, 31, 13].
VectorND<9>
principalTensor(const VectorND<3>& sigI,
                const std::array<Vector3D, 3>& V)
{
  MatrixND<3, 3> sig{};
  for (int i = 0; i < 3; ++i)
    sig.addTensorProduct(V[i], V[i], sigI[i]);

  return {
    sig(0, 0), sig(1, 1), sig(2, 2),
    sig(0, 1), sig(1, 0), sig(1, 2),
    sig(2, 1), sig(2, 0), sig(0, 2)
  };
}

struct FullPotential {
  VectorND<9> dG_dsig{};
  MatrixND<9, 9> d2G_dsig2{};
};



// Calculate derivatives of the potential function.
FullPotential
plasticPotential(const VectorND<9>& sig,
                 LeeFenvesConcrete::PotentialType Gtype,
                 double ft0,
                 double epsil,
                 double alphap)
{
  MatrixND<9, 9> I{};
  I.addDiagonal(1.0);

  const VectorND<9> Iv9{1.0, 1.0, 1.0, 0.0, 0.0,
                         0.0, 0.0, 0.0, 0.0};
  MatrixND<9, 9> Pdev = I;
  Pdev.addTensorProduct(Iv9, Iv9, -1.0/3.0);

  const VectorND<9> sig_d = Pdev*sig;
  double norm_sigd = sig_d.norm();

  FullPotential PlPotFun{};
  if (Gtype == LeeFenvesConcrete::PotentialType::DruckerPrager) {
    // G = sqrt(2*J2) + alphap*Ione.
    // This needs special attention in the apex region; it is not currently handled.
    norm_sigd = std::max(norm_sigd, std::sqrt(2.0e-16));
  }
  else if (Gtype == LeeFenvesConcrete::PotentialType::HyperbolicDruckerPrager) {
    // Hyperbolic form of the Drucker-Prager potential.
    norm_sigd = std::sqrt(std::pow(epsil*ft0*alphap, 2.0) + norm_sigd*norm_sigd);
  }

  const VectorND<9> n = sig_d/norm_sigd;
  PlPotFun.dG_dsig = n + Iv9*alphap;
  PlPotFun.d2G_dsig2 = Pdev*(I - n.bun(n));
  PlPotFun.d2G_dsig2 /= norm_sigd;
  return PlPotFun;
}

} // namespace


LeeFenvesConcrete::LeeFenvesConcrete(int tag,
                                     double E,
                                     double nu,
                                     double fc0,
                                     double ft0,
                                     double Gc,
                                     double Gt,
                                     double Lc,
                                     double Lt,
                                     double alpha,
                                     double YFtol,
                                     double RWtol,
                                     int    MaxIter,
                                     YieldType Ftype,
                                     PotentialType potentialType,
                                     double alphap,
                                     double epsil,
                                     double dTobT,
                                     double Dt,
                                     double aC,
                                     double Dc,
                                     double density)
  : NDMaterial(tag, ND_TAG_PlasticDamageConcrete3d),
    MatData{.E = E,
            .nu = nu,
            .fc0 = fc0,
            .ft0 = ft0,
            .Gc = Gc,
            .Gt = Gt,
            .Lc = Lc,
            .Lt = Lt,
            // .alpha = (fb0_fc0 - 1.0)/(2.0*fb0_fc0 - 1.0),
            .alpha = alpha,
            .YFtol = YFtol,
            .RWtol = RWtol,
            .MaxIter = MaxIter,
            .Ftype = Ftype,
            .potentialType = potentialType,
            .alphap = alphap,
            .epsil = epsil == 0.0 ? 0.1/(alphap*ft0) : epsil,
            .dTobT = dTobT,
            .Dt = Dt,
            .aC = aC,
            .Dc = Dc,
            .density = density},
    // Wrappers to return OpenSees types
    retStrain(MatState.Pres.eps),
    retStress(MatState.Pres.sig),
    retTangent(Ct),
    retInitialTangent(Ce)
{
  double G = E/(2.0*(1.0 + nu));
  double K = E/(3.0*(1.0 - 2.0*nu));
  Ce.zero();
  Ce.addMatrix(Voigt::IoI,          K);
  Ce.addMatrix(Voigt::IIdevCon, 2.0*G);

  //
  revertToStart();
  commitState();
}


LeeFenvesConcrete::CohesionFnResult
LeeFenvesConcrete::CohesionFn(double f0,
                              double kappa,
                              double a,
                              double d_over_b) const
{
  double phi = 1.0 + a*(2.0 + a)*kappa;
  double sqrt_phi = std::sqrt(phi);
  double const1 = (1.0 + a - sqrt_phi)/a;
  double dphi_dkappa = a*(2.0 + a);

  double fbar = f0*std::pow(const1, 1.0 - d_over_b)*sqrt_phi;
  double f = f0*((1.0 + a)*sqrt_phi - phi)/a;
  double d = 1.0 - std::pow(const1, d_over_b);
  double dftbar_dkappa = (f0*(1.0 - d_over_b)*std::pow(const1, -d_over_b)/(-2.0*a) + fbar/(2.0*phi))*dphi_dkappa;
  double df_dkappa = f0/a*((1.0 + a)/(2.0*sqrt_phi) - 1.0)*dphi_dkappa;
  double dD_dkappa = d_over_b/(2.0*a*sqrt_phi)*std::pow(const1, d_over_b - 1.0)*dphi_dkappa;
  return {fbar, f, d, dftbar_dkappa, df_dkappa, dD_dkappa};
}


LeeFenvesConcrete::CohesionState
LeeFenvesConcrete::CohesionFunction(const VectorND<2>& kappa) const
{
  // using the notation of Lee-Fenves, ASCE Journal of Engineeering Mechanics, August 1998

  CohesionState Cohesion{};

  double dt_over_bt = MatData.dTobT;
  double Dt = MatData.Dt;
  double at = (2.0*std::pow(1.0 - Dt, 1.0/dt_over_bt) - 1.0)
            /(2.0*std::pow(1.0 - Dt, 1.0/dt_over_bt)
              *(std::pow(1.0 - Dt, 1.0/dt_over_bt) - 1.0));

  // Tensile.
  {
    auto [ftbar, ft, dt, dftbar_dkappa, df_dkappa, dD_dkappa] = CohesionFn(MatData.ft0, kappa[0], at, dt_over_bt);
    Cohesion.ftbar = ftbar;
    Cohesion.ft = ft;
    Cohesion.dt = dt;
    Cohesion.dftbar_dkt = dftbar_dkappa;
    Cohesion.dft_dkt = df_dkappa;
    Cohesion.dDt_dkt = dD_dkappa;
  }

  double ac = MatData.aC;
  double Dc = MatData.Dc;
  double dc_over_bc = std::log(1.0 - Dc)/std::log((1.0 + ac)/(2.0*ac));

  // Compressive.
  // Convention: fcbar and fc, and their derivatives are negative.
  {
    auto [fcbar, fc, dc, dftbar_dkappa, df_dkappa, dD_dkappa] = CohesionFn(MatData.fc0, kappa[1], ac, dc_over_bc);
    Cohesion.fcbar = fcbar;
    Cohesion.fc = fc;
    Cohesion.dc = dc;
    Cohesion.dfcbar_dkc = dftbar_dkappa;
    Cohesion.dfc_dkc = df_dkappa;
    Cohesion.dDc_dkc = dD_dkappa;
  }
  return Cohesion;
}


LeeFenvesConcrete::YieldState
LeeFenvesConcrete::yield(const CohesionState& Cohesion,
                         const VectorND<3>& sigI) const
{
  // Calculate derivatives of the yield function in principal stress space.
  YieldState YldFun{};

  double Ione = sigI.sum();
  double J2 = (std::pow(sigI[0] - sigI[1], 2.0)
               + std::pow(sigI[1] - sigI[2], 2.0)
               + std::pow(sigI[2] - sigI[0], 2.0))/6.0;
  double invJ2 = J2 == 0.0 ? 1.0 : 1.0/J2;

  const VectorND<3> dIone_dsigI {1.0, 1.0, 1.0};
  const VectorND<3> dJ2_dsigI {
      sigI[0] - Ione/3.0,
      sigI[1] - Ione/3.0,
      sigI[2] - Ione/3.0
  };
  double alpha = MatData.alpha;

  // TODO: Make this a switch
  if (MatData.Ftype == YieldType::DruckerPrager) {
    double cC = -Cohesion.fcbar;
    double dfcbar_dkappac = Cohesion.dfcbar_dkc;
    YldFun.f = alpha*Ione + std::sqrt(3.0*J2) - (1.0 - alpha)*cC;
    YldFun.df_dsig = alpha*dIone_dsigI + (0.5*std::sqrt(3.0*invJ2))*dJ2_dsigI;
    YldFun.df_dkappa[0] = 0.0;
    YldFun.df_dkappa[1] = (1.0 - alpha)*dfcbar_dkappac;
  }
  else if (MatData.Ftype == YieldType::BarcaOne) {
    double fc0 = MatData.fc0;
    double ft0 = MatData.ft0;
    double cC = -Cohesion.fcbar;
    double dfcbar_dkappac = Cohesion.dfcbar_dkc;
    double beta = fc0/ft0*(alpha - 1.0) - (1.0 + alpha);
    double sigI_max = std::max({sigI[0], sigI[1], sigI[2]});
    VectorND<3> dsigI_max_dsigI{};
    for (int i = 0; i < 3; ++i)
      dsigI_max_dsigI[i] = sigI[i] == sigI_max ? 1.0 : 0.0;

    VectorND<3> betaHdsig{};
    double H_sigI_max = std::max(sigI_max, 0.0);
    if (sigI_max > 0.0)
      betaHdsig = dsigI_max_dsigI*beta;

    YldFun.f = alpha*Ione + std::sqrt(3.0*J2) + beta*H_sigI_max  - (1.0 - alpha)*cC;
    YldFun.df_dsig = alpha*dIone_dsigI + (0.5*std::sqrt(3.0*invJ2))*dJ2_dsigI
                      + betaHdsig;
    YldFun.df_dkappa[0] = 0.0;
    YldFun.df_dkappa[1] = (1.0 - alpha)*dfcbar_dkappac;
  }
  else { // BarcaJL
    double cC = -Cohesion.fcbar;
    double cT = Cohesion.ftbar;
    double dftbar_dkappat = Cohesion.dftbar_dkt;
    double dfcbar_dkappac = Cohesion.dfcbar_dkc;
    double beta = cC/cT*(1.0 - alpha) - (1.0 + alpha);
    double H_sigI_max = std::max(sigI[0], 0.0);

    VectorND<3> betaHdsig{};
    if (sigI[0] >= StressTolerance)
      betaHdsig[0] = beta;

    YldFun.f = alpha*Ione
               + std::sqrt(3.0*J2)
               + beta*H_sigI_max
               - (1.0 - alpha)*cC;
    YldFun.df_dsig = alpha*dIone_dsigI + (0.5*std::sqrt(3.0*invJ2))*dJ2_dsigI + betaHdsig;
    YldFun.df_dkappa[0] = -(1.0 - alpha)*cC/(cT*cT)*H_sigI_max*dftbar_dkappat;
    if (std::isnan(YldFun.df_dkappa[0]))
      YldFun.df_dkappa[0] = 0.0;
    YldFun.df_dkappa[1]  = (1.0 - alpha)*(1.0 - H_sigI_max/cT)*dfcbar_dkappac;
  }

  return YldFun;
}


LeeFenvesConcrete::DamageEvo
LeeFenvesConcrete::DamageEvolution(const CohesionState& Cohesion,
                                   const VectorND<3>& sigI) const
{
  // Calculate values required by the plastic-damage model.
  double Gt = MatData.Gt;
  double Lt = MatData.Lt;
  double Gc = MatData.Gc;
  double Lc = MatData.Lc;
  double gt = Gt/Lt;
  double gc = Gc/Lc;
  double ft = Cohesion.ft;
  double fc = Cohesion.fc;

  double sum_sigI = 0.0;
  double sum_abssigI = 0.0;
  for (int i = 0; i < 3; ++i) {
    sum_sigI += std::max(sigI[i], 0.0);
    sum_abssigI += std::fabs(sigI[i]);
  }
  if (std::fabs(sum_abssigI) < StressTolerance)
    sum_abssigI = 1.0;

  double r_sigI = sum_sigI/sum_abssigI;
  VectorND<3> dr_dsigI{};
  for (int i = 0; i < 3; ++i) {
    dr_dsigI[i] = ((sigI[i] > StressTolerance ? 1.0 : 0.0)*sum_abssigI
                   - sum_sigI*signum(sigI[i]))/(sum_abssigI*sum_abssigI);
  }

  double Ione = sigI.sum();
  double J2 = (std::pow(sigI[0] - sigI[1], 2.0)
               + std::pow(sigI[1] - sigI[2], 2.0)
               + std::pow(sigI[2] - sigI[0], 2.0))/6.0;
  double invJ2 = J2 == 0.0 ? 1.0e16 : 1.0/J2;

  const VectorND<3> dIone_dsigI{1.0, 1.0, 1.0};
  const VectorND<3> dJ2_dsigI{
      sigI[0] - Ione/3.0,
      sigI[1] - Ione/3.0,
      sigI[2] - Ione/3.0
  };
  MatrixND<3, 3> d2J2_dsigI2{};
  d2J2_dsigI2.addDiagonal(2.0/3.0);
  d2J2_dsigI2(0, 1) = d2J2_dsigI2(1, 0) = -1.0/3.0;
  d2J2_dsigI2(0, 2) = d2J2_dsigI2(2, 0) = -1.0/3.0;
  d2J2_dsigI2(1, 2) = d2J2_dsigI2(2, 1) = -1.0/3.0;

  VectorND<3> dG_dsigI{};
  MatrixND<3, 3> d2G_dsigI2{};
  if (MatData.potentialType == PotentialType::DruckerPrager) {
    // G = sqrt(2*J2) + alphap*Ione.
    // This may need special attention in the apex region; it is not currently handled.
    double alphap = MatData.alphap;
    dG_dsigI = dJ2_dsigI*(0.5*std::sqrt(2.0*invJ2)) + alphap*dIone_dsigI;
    d2G_dsigI2 = d2J2_dsigI2*(0.5*std::sqrt(2.0*invJ2))
                  - dJ2_dsigI.bun(dJ2_dsigI, 0.25*std::sqrt(2.0)*std::pow(invJ2, 1.5));
  }
  else {
    // Hyperbolic form of the Drucker-Prager potential.
    double ft0 = MatData.ft0;
    double epsil = MatData.epsil;
    double tanpsi = MatData.alphap;
    double denom = std::sqrt(std::pow(epsil*ft0*tanpsi, 2.0) + 2.0*J2);
    dG_dsigI = dJ2_dsigI/denom + tanpsi*dIone_dsigI;
    d2G_dsigI2 = d2J2_dsigI2/denom
                  - dJ2_dsigI.bun(dJ2_dsigI, 1.0/(denom*denom*denom));
  }

  MatrixND<2, 3> h{};
  h(0, 0) = r_sigI*ft/gt;
  h(1, 2) = (1.0 - r_sigI)*fc/gc;
  const VectorND<2> H = h*dG_dsigI;

  MatrixND<2, 3> dH_dsigI{};
  for (int i = 0; i < 3; ++i) {
    MatrixND<2, 3> dh_dsig{};
    dh_dsig(0, 0) = dr_dsigI[i]*ft/gt;
    dh_dsig(1, 2) = -dr_dsigI[i]*fc/gc;
    const VectorND<3> d2G_dsigI2_column{
        d2G_dsigI2(0, i), d2G_dsigI2(1, i), d2G_dsigI2(2, i)};
    const VectorND<2> dH_dsigI_column = dh_dsig*dG_dsigI + h*d2G_dsigI2_column;
    dH_dsigI(0, i) = dH_dsigI_column[0];
    dH_dsigI(1, i) = dH_dsigI_column[1];
  }

  // Calculate derivatives with respect to kappa.
  double dft_dkappat = Cohesion.dft_dkt;
  double dfc_dkappac = Cohesion.dfc_dkc;
  MatrixND<2, 3> dh_dkappat{};
  dh_dkappat(0, 0) = r_sigI*dft_dkappat/gt;
  MatrixND<2, 3> dh_dkappac{};
  dh_dkappac(1, 2) = (1.0 - r_sigI)*dfc_dkappac/gc;
  const VectorND<2> dH_dkappat = dh_dkappat*dG_dsigI;
  const VectorND<2> dH_dkappac = dh_dkappac*dG_dsigI;
  MatrixND<2, 2> dH_dkappa{};
  dH_dkappa(0, 0) = dH_dkappat[0];
  dH_dkappa(1, 0) = dH_dkappat[1];
  dH_dkappa(0, 1) = dH_dkappac[0];
  dH_dkappa(1, 1) = dH_dkappac[1];

  DamageEvo DmgEvo{};
  DmgEvo.H = H;
  DmgEvo.dH_dsig   = dH_dsigI;
  DmgEvo.dH_dkappa = dH_dkappa;
  DmgEvo.dG_dsig   = dG_dsigI;
  DmgEvo.d2G_dsig2 = d2G_dsigI2;
  return DmgEvo;
}


double
LeeFenvesConcrete::TotalDamage(const CohesionState& Cohesion,
                               const VectorND<3>& sigI,
                               VectorND<2>* dD_dkappa,
                               VectorND<3>* dD_dsigI) const
{
  double DT = Cohesion.dt;
  double DC = Cohesion.dc;

  // Calculate the tension/compression weight factor.
  double sum_sigI = 0.0;
  double sum_abssigI = 0.0;
  for (int i = 0; i < 3; ++i) {
    sum_sigI    += std::max(sigI[i], 0.0);
    sum_abssigI += std::fabs(sigI[i]);
  }

  double r_sigI = 0.0;
  VectorND<3> dr_dsigI{};
  if (std::fabs(sum_abssigI) >= StressTolerance) {
    r_sigI = sum_sigI/sum_abssigI;
    for (int i = 0; i < 3; ++i) {
      dr_dsigI[i] = ((sigI[i] > StressTolerance ? 1.0 : 0.0)*sum_abssigI
                     - sum_sigI*signum(sigI[i]))/(sum_abssigI*sum_abssigI);
    }
  }

  // ABAQUS
  double wt = 0.0;
  double wc = 1.0;
  double st = 1.0 - wt*r_sigI;
  double sc = 1.0 - wc*(1.0 - r_sigI);
  double D = 1.0 - (1.0 - st*DC)*(1.0 - sc*DT);

  if (dD_dkappa != nullptr) {
    double dDt_dkappat = Cohesion.dDt_dkt;
    double dDc_dkappac = Cohesion.dDc_dkc;

    (*dD_dkappa)[0] = sc*dDt_dkappat*(1.0 - st*DC);
    (*dD_dkappa)[1] = st*dDc_dkappac*(1.0 - sc*DT);
  }
  if (dD_dsigI != nullptr) {
    *dD_dsigI = dr_dsigI*(-DC*wt*(1.0 - DT*(1.0 - wc*(1.0 - r_sigI)))
                          +DT*wc*(1.0 - DC*(1.0 - wt*r_sigI)));
  }
  return D;
}


int
LeeFenvesConcrete::revertToStart()
{
  MatState = {};
  Ct  = Ce;
  CtC = Ce;
  return 0;
}


int
LeeFenvesConcrete::commitState()
{
  MatState.Past = MatState.Pres;
  CtC = Ct;
  return 0;
}


int
LeeFenvesConcrete::revertToLastCommit()
{
  MatState.Pres = MatState.Past;
  Ct = CtC;
  return 0;
}


int
LeeFenvesConcrete::setTrialStrain(const Vector& strain)
{
  MatState.Pres = MatState.Past;
  auto& Pres = MatState.Pres;
  const auto& Past = MatState.Past;
  Pres.eps = strain;
  Ct = CtC;

  // Retrieve history variables from the last converged state.
  VectorND<6> eps_p = Past.eps_p;
  VectorND<2> kappa = Past.kappa;
  double d = Past.d;

  // Update strain and compute the trial elastic stress.
  VectorND<6> sigE = Ce*(Pres.eps - eps_p);

  // Check the trial state in principal stress space.
  Vector3D eigenvalues{};
  std::array<Vector3D, 3> V{};
  SymEigDirect3D<double, -1> eigensystem;
  eigensystem(sigE[0], sigE[3], sigE[5], sigE[1], sigE[4], sigE[2],
              eigenvalues, V);
  const VectorND<3> sigI_tr{
      eigenvalues(0), eigenvalues(1), eigenvalues(2)
  };

  VectorND<3> sigI = sigI_tr;
  CohesionState Cohesion = CohesionFunction(kappa);
  YieldState YldFun = yield(Cohesion, sigI);
  double yf_tr = YldFun.f;
  double setunity = 1.0 - std::numeric_limits<double>::epsilon();
  VectorND<6> sig{};

  if (yf_tr <= MatData.YFtol) {
    // Trial state is admissible.
    d = std::min(TotalDamage(Cohesion, sigI), setunity);
    Ct = Ce*(1.0 - d);
    sig = sigE;
  }
  else {
    DamageEvo DmgEvo = DamageEvolution(Cohesion, sigI);
    // Extract derivatives.
    // TODO: can these not be references to avoid copies?
    // we gotta be careful, idk if that would change the behavior of the code, 
    // but it would be more efficient
    VectorND<2> H = DmgEvo.H;
    VectorND<3> df_dsig = YldFun.df_dsig;
    VectorND<2> df_dkappa = YldFun.df_dkappa;
    MatrixND<2, 3> dH_dsig = DmgEvo.dH_dsig;
    MatrixND<2, 2> dH_dkappa = DmgEvo.dH_dkappa;
    VectorND<3> dG_dsig = DmgEvo.dG_dsig;
    MatrixND<3, 3> d2G_dsig2 = DmgEvo.d2G_dsig2;

    // Initialize the residual.
    VectorND<6> R{};
    R[5] = yf_tr;
    double W0 = yf_tr;
    double Dgamma = 0.0;
    const MatrixND<3, 3> Cprin = Ce.template extract<0, 3, 0, 3>();

    // Start the general closest-point projection algorithm in principal stress space.
    for (int iterGCPP = 1; iterGCPP <= MatData.MaxIter; ++iterGCPP) {
      // Construct the GCPP Jacobian.
      MatrixND<6, 6> J{};

      MatrixND<3, 3> J11 = Cprin*d2G_dsig2;
      J11 *= Dgamma;
      J11.addDiagonal(1.0);
      J.template insert<0, 0, 3, 3>(J11);

      const VectorND<3> J13 = Cprin*dG_dsig;
      for (int i = 0; i < 3; ++i)
        J(i, 5) = J13[i];

      const MatrixND<2, 3> J21 = -Dgamma*dH_dsig;
      J.template insert<3, 0, 2, 3>(J21);

      MatrixND<2, 2> J22 = -Dgamma*dH_dkappa;
      J22.addDiagonal(1.0);
      J.template insert<3, 3, 2, 2>(J22);

      J(3, 5) = -H[0];
      J(4, 5) = -H[1];
      for (int i = 0; i < 3; ++i)
        J(5, i) = df_dsig[i];
      for (int i = 0; i < 2; ++i)
        J(5, 3 + i) = df_dkappa[i];

      VectorND<6> dr{};
      if (J.solve(R*-1.0, dr) != 0)
        return -1;

      // Update values.
      const VectorND<3> Dsig = dr.template extract<3>(0);
      const VectorND<2> Dkappa = dr.template extract<2>(3);
      double DDgamma = dr[5];
      sigI += Dsig;
      kappa += Dkappa;
      Dgamma = std::max(Dgamma + DDgamma, 0.0);
      // Kappa should be monotonically increasing and should not exceed unity.
      for (int i = 0; i < 2; ++i)
        kappa[i] = std::clamp(kappa[i], Past.kappa[i], setunity);

      // Get cohesion values for kappa; the first component is tensile.
      Cohesion = CohesionFunction(kappa);

      // Calculate updated derivatives.
      YldFun = yield(Cohesion, sigI);
      double f_n1 = YldFun.f;
      df_dsig = YldFun.df_dsig;
      df_dkappa = YldFun.df_dkappa;

      DmgEvo = DamageEvolution(Cohesion, sigI);
      H = DmgEvo.H;
      dH_dsig = DmgEvo.dH_dsig;
      dH_dkappa = DmgEvo.dH_dkappa;
      dG_dsig = DmgEvo.dG_dsig;
      d2G_dsig2 = DmgEvo.d2G_dsig2;

      // Calculate the residual.
      R.zero();
      R.template insert<0, 3>(sigI + Dgamma*(Cprin*dG_dsig) - sigI_tr);
      R.template insert<3, 2>(kappa - Dgamma*H - Past.kappa);
      R[5] = f_n1;

      double work = std::fabs(R.dot(dr));
      if (iterGCPP == 1)
        W0 = std::max(work, 1.0e-10);
      if (work/W0 < MatData.RWtol)
        break;
    }

    const VectorND<3> DepsI_p = Dgamma*dG_dsig;
    const VectorND<9> Deps_p = principalTensor(DepsI_p, V);
    // Update plastic strain.
    eps_p += Voigt::IIco*Voigt::ReduceVector(Deps_p);

    // Return stress to vector form.
    d = std::min(TotalDamage(Cohesion, sigI), setunity);
    sigE = Voigt::ReduceVector(principalTensor(sigI, V));
    sig = sigE;

    // Calculate the consistent algorithmic tangent.
    Ct = ComputeTangent(Cohesion, YldFun, DmgEvo, sigI, d, Dgamma, V);
  }

  sig *= 1.0 - d;

  // Update the current state.
  Pres.sig = sig;
  Pres.sigE = sigE;
  Pres.eps_p = eps_p;
  Pres.kappa = kappa;
  Pres.dc = Cohesion.dc;
  Pres.dt = Cohesion.dt;
  Pres.d = d;
  return 0;
}


MatrixND<6, 6>
LeeFenvesConcrete::ComputeTangent(
    const CohesionState& Cohesion,
    const YieldState& YldFun,
    const DamageEvo& DmgEvo,
    const VectorND<3>& sigI,
    double d,
    double Dgamma,
    const std::array<Vector3D, 3>& V) const
{
  // dsigI/dsig in full nine-component tensor order.
  MatrixND<3, 9> dsigI_dsig{};
  for (int i = 0; i < 3; ++i) {
    const Vector3D& v = V[i];
    dsigI_dsig(i, 0) = v(0)*v(0);
    dsigI_dsig(i, 1) = v(1)*v(1);
    dsigI_dsig(i, 2) = v(2)*v(2);
    dsigI_dsig(i, 3) = v(0)*v(1);
    dsigI_dsig(i, 4) = v(1)*v(0);
    dsigI_dsig(i, 5) = v(1)*v(2);
    dsigI_dsig(i, 6) = v(2)*v(1);
    dsigI_dsig(i, 7) = v(2)*v(0);
    dsigI_dsig(i, 8) = v(0)*v(2);
  }

  const VectorND<3> df_dsig = YldFun.df_dsig;
  const VectorND<2> df_dkappa = YldFun.df_dkappa;
  const MatrixND<2,3> dH_dsig = DmgEvo.dH_dsig;
  const MatrixND<2,2> dH_dkappa = DmgEvo.dH_dkappa;
  const VectorND<2> H = DmgEvo.H;

  MatrixND<2, 2> dQ_dkappa = Dgamma*dH_dkappa;
  dQ_dkappa.addDiagonal(-1.0);
  const MatrixND<2, 3> dQ_dsig = Dgamma*dH_dsig;
  const VectorND<2> dQ_dDgamma = H;

  MatrixND<2, 2> inv_dQ_dkappa{};
  if (dQ_dkappa.invert(inv_dQ_dkappa) != 0)
    return Ce*(1.0 - d);

  const MatrixND<2,3> dQinv_dQ_dsig = inv_dQ_dkappa*dQ_dsig;

  // Calculate the necessary expressions.
  const VectorND<3> numerator = df_dsig - dQinv_dQ_dsig.transpose()*df_dkappa;
  double denominator = df_dkappa.dot(inv_dQ_dkappa*dQ_dDgamma);
  if (std::fabs(denominator) < StressTolerance)
    denominator = StressTolerance;

  const VectorND<9> dDgamma_dsig = dsigI_dsig.transpose()*numerator/denominator;
  const MatrixND<2,9> dkappa_dsig = inv_dQ_dkappa*(dQ_dsig*dsigI_dsig + dQ_dDgamma.bun(dDgamma_dsig))*-1.0;

  VectorND<2> dD_dkappa{};
  VectorND<3> dD_dsigI{};
  TotalDamage(Cohesion, sigI, &dD_dkappa, &dD_dsigI);
  const VectorND<9> dD_dsig =
      dkappa_dsig.transpose()*dD_dkappa + dsigI_dsig.transpose()*dD_dsigI;

  const VectorND<9> sig = principalTensor(sigI, V);
  const PotentialType Gtype = MatData.potentialType;
  double ft0 = MatData.ft0;
  double epsil  = MatData.epsil;
  double alphap = MatData.alphap;

  // Calculate the derivatives of the potential in full stress space.
  const FullPotential PlPotFun = plasticPotential(sig, Gtype, ft0, epsil, alphap);

  double E = MatData.E;
  double nu = MatData.nu;
  double G = E/(2.0*(1.0 + nu));
  double K = E/(3.0*(1.0 - 2.0*nu));
  const VectorND<9> Iv9{1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; // TODO

  MatrixND<9,9> I{};
  I.addDiagonal(1.0);
  MatrixND<9,9> C09 = I;
  C09.addTensorProduct(Iv9, Iv9, -1.0/3.0);
  C09 *= 2.0*G;
  C09.addTensorProduct(Iv9, Iv9, K);

  MatrixND<9, 9> invC09{};
  if (C09.solve(I, invC09) != 0)
    return Ce*(1.0 - d);

  MatrixND<9,9> J = invC09;
  J += PlPotFun.dG_dsig.bun(dDgamma_dsig);
  J += PlPotFun.d2G_dsig2*Dgamma;

  // Calculate the tangent.
  MatrixND<9,9> dsig_deps{};
  if (J.solve(I, dsig_deps) != 0)
    return Ce*(1.0 - d);

  MatrixND<9, 9> damageOperator = I*(1.0 - d);
  damageOperator -= sig.bun(dD_dsig);
  const MatrixND<9,9> Ct9 = damageOperator*dsig_deps;

  // Ct6 = P' * Ct9 * P.
  MatrixND<6,6> Ct6{};
  for (int column = 0; column < 6; ++column) {
    const VectorND<9> expanded =
        Voigt::ExpandVector(VectorND<6>::Basis(column));
    const VectorND<6> reduced = Voigt::ReduceVector(Ct9*expanded);
    for (int row = 0; row < 6; ++row)
      Ct6(row, column) = reduced(row);
  }
  return Ct6;
}


int
LeeFenvesConcrete::setTrialStrainIncr(const Vector& strainIncrement)
{
  Vector trial = getStrain();
  trial += strainIncrement;
  return setTrialStrain(trial);
}


const Vector&
LeeFenvesConcrete::getStress()
{
  retStress.setData(MatState.Pres.sig);
  return retStress;
}


const Vector&
LeeFenvesConcrete::getStrain()
{
  retStrain.setData(MatState.Pres.eps);
  return retStrain;
}


const Matrix&
LeeFenvesConcrete::getTangent()
{
  retTangent.setData(Ct);
  return retTangent;
}


const Matrix&
LeeFenvesConcrete::getInitialTangent()
{
  retInitialTangent.setData(Ce);
  return retInitialTangent;
}


NDMaterial*
LeeFenvesConcrete::getCopy(const char* type)
{
  if (std::strcmp(type, "ThreeDimensional") == 0)
    return getCopy();
  return NDMaterial::getCopy(type);
}


NDMaterial*
LeeFenvesConcrete::getCopy()
{
  auto* copy = new LeeFenvesConcrete(
      getTag(),
      MatData.E, MatData.nu,
      MatData.fc0, MatData.ft0, MatData.Gc,
      MatData.Gt, MatData.Lc, MatData.Lt,
      MatData.alpha,
      MatData.YFtol,
      MatData.RWtol,
      MatData.MaxIter, MatData.Ftype,
      MatData.potentialType, MatData.alphap, MatData.epsil, MatData.dTobT,
      MatData.Dt, MatData.aC, MatData.Dc, MatData.density);
  copy->setDomain(*this);
  return copy;
}



void
LeeFenvesConcrete::Print(OPS_Stream& stream, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    stream << OPS_PRINT_JSON_MATE_INDENT << "{"
           << "\"name\": " << getTag()
           << ", \"type\": \"" << getClassType() << "\""
           << ", \"E\": "   << MatData.E
           << ", \"nu\": "  << MatData.nu
           << ", \"Fc\": " << MatData.fc0
           << ", \"Ft\": " << MatData.ft0
           << ", \"Gc\": " << MatData.Gc
           << ", \"Gt\": " << MatData.Gt
           << ", \"Lc\": " << MatData.Lc
           << ", \"Lt\": " << MatData.Lt
           << ", \"alpha\": " << MatData.alpha
           << ", \"alphap\": " << MatData.alphap
           << ", \"density\": " << MatData.density
           << "}";
  }
}
