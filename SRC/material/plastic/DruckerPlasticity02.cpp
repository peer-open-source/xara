/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
** (C) Copyright for this material model is by Quan Gu  Xiamen Unv.   **  
**                                                                    **
** Commercial use of this program without express permission of the   **  
** Authors is strictly prohibited.                                    **
**                                                                    **
** Developed by:                                                      **
**   Quan Gu (quangu@xmu.edu.cn)                                      ** 
** ****************************************************************** */
//
// Adapted from CapPlasticity.cpp.
//
// To represent the two cap models of [1] and [2], represent the surfaces
// as:
//
// f1 = Feq - Fe
// f2 = Fcq - Fcc
// f3 = T   - I1
// 
// where
// Fcq = sqrt(q^2 + (I1 - L(k))^2/R^2)             ... Modified [1]
//     = q                                         ... Original [2]
//
// Fcc = Fe(k)                                     ... Modified [1]
//     = sqrt((X - L(k))^2 - (J1 - L(k))^2)/ R     ... Original [2]
//
//
// stress and strain all defined as: elongation is negative; compression is positive (+)
//
// TODO(dont do these just yet):
// - remove lambdas
// - fix scaling in getStrain/Stress
//
#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>
#include <Vector.h>
#include <Matrix.h>
#include <DruckerPlasticity02.h>
#include <Information.h>
#include <Parameter.h>

#include "Voigt.hpp"
#include <MaterialResponse.h>

#define ND_TAG_DruckerPlasticity02 -1

using namespace OpenSees;

DruckerPlasticity02::DruckerPlasticity02(
  int pTag,
  double G, double K,
  double density,
  double pX, double pD, double pW, double pR, double pLambda,
  double pTheta, double pBeta, double pAlpha, double pT,
  bool restrict_kappa,
  HardeningType hard_type,
  CapType cap_type,
  double pTol_k)
: NDMaterial(pTag, ND_TAG_DruckerPlasticity02)
, m_data {
      .G  = G,
      .K  = K,
      .density = density,
      .Po = -1.0*std::fabs(pT),
      .cap_type = cap_type,
      .Xo = pX,
      .hard_type = hard_type,
  }
, retTangent(theTangent), retInitialTangent(elastic3D)
, retStress(outputStress), retStrain(outputStrain)
{
  D = pD;
  W = pW;
  R = pR;
  lambda = pLambda;
  theta = pTheta;
  beta = pBeta;
  alpha = pAlpha;

  tol_k = pTol_k;
  stressI1 = 0.0;

  flag = 1;
  // --
  revertToStart();
  hardening_k = CHardening_k;

  parameterID = 0;

  // -- theMode
  theMode = -10;
}

// Copy construction intentionally resets history, as does getCopy().
DruckerPlasticity02::DruckerPlasticity02(const DruckerPlasticity02 &a)
 : NDMaterial(a.getTag(), ND_TAG_DruckerPlasticity02)
 , retTangent(theTangent)
 , retInitialTangent(elastic3D)
 , retStress(outputStress), retStrain(outputStrain)
{
  m_data = a.m_data;
  D = a.D;
  W = a.W;
  R = a.R;
  lambda = a.lambda;
  theta = a.theta;
  beta = a.beta;
  alpha = a.alpha;

  tol_k = a.tol_k;
  stressI1 = 0.0;

  flag = 1;
  // --
  revertToStart();
  hardening_k = CHardening_k;

  parameterID = 0;
}


DruckerPlasticity02::~DruckerPlasticity02()
{
  return;
}


double
DruckerPlasticity02::getRho()
{
  return m_data.density;
}


int
DruckerPlasticity02::setTrialStrain(const Vector &pStrain)
{
  // strain from element is eng. strain!

  if (pStrain.Size() != 6)
    return -1;
  strain = pStrain;
  strain *= -1.0;

  // change to real strain instead of eng. strain

  for (int i = 3; i < 6; i++)
    strain[i] /= 2.0;

  return 0;
}

int
DruckerPlasticity02::setTrialStrain(const Vector &pStrain, const Vector &r)
{
  return setTrialStrain(pStrain);
}

int
DruckerPlasticity02::setTrialStrainIncr(const Vector &pStrainRate)
{
  if (pStrainRate.Size() != 6)
    return -1;

  for (int i = 0; i < 3; ++i) {
    strain(i) = CStrain(i) - pStrainRate(i);
    strain(i + 3) = CStrain(i + 3) - 0.5*pStrainRate(i + 3);
  }
  return 0;
}


int
DruckerPlasticity02::setTrialStrainIncr(const Vector &pStrainRate, const Vector &r)
{
  return setTrialStrainIncr(pStrainRate);
}


const Vector &
DruckerPlasticity02::getStrain()
{
  outputStrain = -1.0*strain;
  return retStrain;
}


int
DruckerPlasticity02::commitState()
{
  CStrain = strain;
  CStress = stress;
  CPlastStrain = plastStrain;
  CHardening_k = hardening_k;

  return 0;
}

int
DruckerPlasticity02::revertToLastCommit()
{
  return 0;
}


int
DruckerPlasticity02::revertToStart()
{
  CStrain.zero();
  CPlastStrain.zero();
  CStress.zero();
  strain.zero();
  plastStrain.zero();
  stress.zero();
  return solve_k(tol_k, 0, 0.0, CHardening_k);
}

NDMaterial *
DruckerPlasticity02::getCopy()
{
  DruckerPlasticity02 *copy = new DruckerPlasticity02(*this);
  copy->setDomain(*this);
  return copy;
}

NDMaterial *
DruckerPlasticity02::getCopy(const char *code)
{
  if (code && strcmp(code, this->getType()) == 0) {
    DruckerPlasticity02 *copy = new DruckerPlasticity02(*this);
    return copy;
  }
  else
    return this->NDMaterial::getCopy(code);
}

const char *
DruckerPlasticity02::getType() const
{
  return "ThreeDimensional";
}


int
DruckerPlasticity02::getOrder() const
{
  return 6;
}


Response *
DruckerPlasticity02::setResponse(const char **argv, int argc, OPS_Stream &output)
{

  if (strcmp(argv[0], "stress") == 0 || strcmp(argv[0], "stresses") == 0)
    return new MaterialResponse(this, 1, Vector(stress));

  else if (strcmp(argv[0], "strain") == 0 || strcmp(argv[0], "strains") == 0)
    return new MaterialResponse(this, 2, Vector(strain));

  else if (strcmp(argv[0], "tangent") == 0 || strcmp(argv[0], "Tangent") == 0)
    return new MaterialResponse(this, 3, Matrix(theTangent));

  else if (strcmp(argv[0], "plasticStrain") == 0 || strcmp(argv[0], "plasticStrains") == 0)
    return new MaterialResponse(this, 4, Vector(plastStrain));

  else if (strcmp(argv[0], "k") == 0)
    return new MaterialResponse(this, 5, hardening_k);

  else if (strcmp(argv[0], "stress_and_k") == 0) {
    VectorND<7> dummy{};
    return new MaterialResponse(this, 6, Vector(dummy));
  }

  else
    return NDMaterial::setResponse(argv, argc, output);
}

int
DruckerPlasticity02::getResponse(int responseID, Information &matInfo)
{

  switch (responseID) {
  case -1:
    return -1;
  case 1:
    return matInfo.setVector(Vector(stress));

  case 2:
    return matInfo.setVector(Vector(strain));

  case 3:
    return matInfo.setMatrix(Matrix(theTangent));

  case 4:
    return matInfo.setVector(Vector(plastStrain));

  case 5:
    matInfo.setDouble(this->hardening_k);
    return 0;

  case 6: {
    VectorND<7> dummy{};
    for (int i = 0; i < 6; i++)
      dummy(i) = stress(i);
    dummy(6) = this->hardening_k;
    return matInfo.setVector(Vector(dummy));
  }
  }

  return NDMaterial::getResponse(responseID, matInfo);
}

double
DruckerPlasticity02::CapBoundL(double k) const
{
  if (ApplyCorrections) {
    // TODO
    // Experimental continuation for the sand data: X(0) = 0.25 ksi,
    // whereas Table 2 specifies X(k0) = 0.175 ksi. Using the actual
    // center keeps X(k) equal to the hydrostatic cap intercept for k < 0.
    return k;
  }
  else {
    if (k > 0)
      return k;
    return 0.0;
  }
}

double
DruckerPlasticity02::CapBoundX(double k) const
{
  // function of X
  return k + R*EvaluateFe(k);
}


double
DruckerPlasticity02::EvaluateFe(double I) const
{
  return alpha - lambda*std::exp(-beta*I) + theta*I;
}

double
DruckerPlasticity02::EvaluateFcq(double normS, double I, double k) const
{
  if (m_data.cap_type == CapType::Original)
    return normS;

  const double distance = I - CapBoundL(k);
  return std::hypot(normS, distance/R);
}


double
DruckerPlasticity02::failureEnvelopDeriv(double I) const
{
  return lambda*beta*std::exp(-beta*I) + theta;
}

double
DruckerPlasticity02::hardeningParameter_H(double k2, double k1) const
{
  // Equation (35)
  //
  // Avoid subtracting nearly equal exponentials when the cap increment is small.
  const double dk = k2 - k1;
  const double dX = (1.0 + R*theta)*dk - R*lambda*std::exp(-beta*k1)*std::expm1(-beta*dk);
  return -W*std::exp(-D*CapBoundX(k1))*std::expm1(-D*dX);
}


double
DruckerPlasticity02::evaluateSurface(int m, double q, double p, double k) const noexcept
{
  const double I1 = -3.0*p;
  
  const double G = m_data.G;
  const double K = m_data.K;
  const double T = m_data.Po;

  switch (m) {
    case TensionCutoff:
      return m_data.Po - I1;
    case Cap:
      return EvaluateFcq(q, I1, k) - EvaluateFcc(I1,k);
    case Drucker:
      return q - EvaluateFe(I1);

    default:
      return 0.0;
  }
}

double
DruckerPlasticity02::EvaluateFcc(double I1, double k) const
{
  if (m_data.cap_type == CapType::Original)  {
    double X = CapBoundX(k);
    return std::sqrt(std::pow(X  - CapBoundL(k), 2)
                   - std::pow(I1 - CapBoundL(k), 2))/R;
  }
  else {
    return this->EvaluateFe(k);
  }
}

int
DruckerPlasticity02::findMode(double normS, double I1, double k) 
  const noexcept
{
  const double G = m_data.G;
  const double K = m_data.K;
  const double T = m_data.Po;

  int mode = -1;

  if ((I1 <= T) && (normS <= EvaluateFe(T)))
    // the tension curoff mode: f3
    mode = TensionCutoff;
  else if ((I1 <= T) && (normS >= EvaluateFe(T)) &&
           (normS <= EvaluateFe(T) + 2.0*G/(9.0*K)*(T - I1)/failureEnvelopDeriv(T)))
    mode = TensionCorner;
  else if ((I1 >= k) && (EvaluateFe(k) <= EvaluateFcq(normS, I1, k)))
    mode = Cap;
  else if ((I1 <= k) &&
           (normS >= EvaluateFe(k) + 2.0*G/(9.0*K)*(k - I1)/failureEnvelopDeriv(k)))
    mode = CompressiveCorner;
  else if (((normS <= EvaluateFe(I1)) && (I1 >= T) && (I1 < k)) ||
           ((I1 >= k) && (EvaluateFe(k) >= EvaluateFcq(normS, I1, k))))
    mode = Elastic;
  else if ((normS <= EvaluateFe(k) + 2.0*G/(9.0*K)*(k - I1)/failureEnvelopDeriv(k)) &&
           (normS >= EvaluateFe(T) + 2.0*G/(9.0*K)*(T - I1)/failureEnvelopDeriv(T)))
    mode = Drucker;
  return mode;
}

int
DruckerPlasticity02::solve_k(double tol, int mode, double dep_vol, double &solution)
  const noexcept
{

  const int maxIter = 200;

  if (mode == 0) {
    // called from revertToStart
    // very initial step, get kn for the next step
    const double Xo = m_data.Xo;
    double k = 0;
    double f = CapBoundX(k) - Xo;
    int i = 1;
    while ((i <= maxIter) && (std::fabs(f) > tol)) {
      double dfdk = 1.0 + R*failureEnvelopDeriv(k);
      k = k - f/dfdk;
      f = CapBoundX(k) - Xo;
      i++;
    }

    if (std::fabs(f) > tol) {
      opserr << "Failed to converge in DruckerPlasticity02, mode = 0.\n";
      return -1;
      // return 0;
    }
    solution = k;
  } // mode ==0

  else if (mode == 1 || mode == 2 || mode == 5) {

    double k = CHardening_k;
    double f = dep_vol - hardeningParameter_H(k, CHardening_k);
    int i = 1;
    while ((i <= maxIter) && (std::fabs(f) > tol)) {
      double dfdk = -W*D*(1.0 + R*failureEnvelopDeriv(k))*std::exp(-D*CapBoundX(k));
      k = k - f/dfdk;
      f = dep_vol - hardeningParameter_H(k, CHardening_k);
      i++;
    }

    if (std::fabs(f) > tol) {
      opserr << " Newton algorithm does not converge, in DruckerPlasticity02, mode = " << " " << mode << "\n";
    }
    solution = k;

  } // mode = 1,2,5-2

  if (ApplyCorrections) {
    if (mode == 1 || mode == 2 || mode == 5) {
      // Experimental extension of Section 3.2.6: lower its zero floor
      // only when the initial center is negative. Prevent overtaking
      // the returned stress on the failure envelope.
      double initial_k = 0.0;
      solve_k(tol, 0, dep_vol, initial_k);
      const double contractionFloor = std::min(0.0, initial_k);
      solution = std::max(solution, std::max(contractionFloor, stressI1));
    }
  } else {
    if (restrict_kappa) {
      if (mode == 1 || mode == 2 || mode == 5) {
        // Section 3.2.6: contraction stops at zero or at the returned
        // stress on the failure envelope, whichever is greater.
        solution = std::max(solution, std::max(0.0, stressI1));
      } else if (solution < 0.0) {
        solution = CHardening_k;
        return -1;
      }
    } else {
      if (solution < 0) {
        opserr << "Warning: DruckerPlasticity02:: solve_k, solution <0! mode is " << mode
               << "! k should be adjusted to CHardening_k! " << "\n";
        solution = CHardening_k; // change to stress I1 according to the definition of I1_p, 2013-6-14
        return -1;
      }
    }
  }

  return 0;
}


double
DruckerPlasticity02::solve_p(double tol, int mode, double normS, double I1_trial)
{
  const double G = m_data.G;
  const double K = m_data.K;

  int maxIter = 200;
  double relative_tol = tol*std::fabs(I1_trial);
  if (relative_tol < tol)
    relative_tol = tol;

  double relative_tol_2 = relative_tol;
  if (relative_tol_2 > 1.0e-7)
    relative_tol_2 = 1.0e-7;

  double solution;
  if (mode == 5) {
    // get I1, that is the first step of mode 5
    double I1 = I1_trial;
    double deltGammar = (normS - EvaluateFe(I1))/(2.0*G);
    double f = 9.0*K*failureEnvelopDeriv(I1)*deltGammar + I1_trial - I1;

    int i = 1;
    while ((i <= maxIter) && (std::fabs(f) >= tol)) {
      double dfdI1 = 9.0*K*(-deltGammar*lambda*beta*beta*std::exp(-beta*I1) -
                          1.0/(2.0*G)*failureEnvelopDeriv(I1)*failureEnvelopDeriv(I1)) - 1.0;
      I1 = I1 - f/dfdI1;
      i++;
      deltGammar = (normS - EvaluateFe(I1))/(2.0*G);
      f = 9.0*K*failureEnvelopDeriv(I1)*deltGammar + I1_trial - I1;
    }

    if (std::fabs(f) > relative_tol) {
      opserr << "mode =5. Newton algorithm does not converge, in DruckerPlasticity02, solve_p "
                "mode =5! ";
      //exit(-1);
    }
    solution = I1;
  } // mode ==5
  //
  else if (mode == 3) {

    int i = 1;
    double k = CHardening_k;
    double deltGammar = 0;
    double f = 0;
    double I1 = I1_trial - 3.0*K*hardeningParameter_H(k, CHardening_k);
    if (k > I1 + relative_tol_2)
      flag = 0;
    else { // flag =1
      if (std::fabs(k - I1) < relative_tol_2)
        deltGammar = (normS - EvaluateFe(CHardening_k))/(2.0*G);
      else
        deltGammar = R*R*hardeningParameter_H(k, CHardening_k)*EvaluateFe(k)/(3.0*(I1 - k));

      double tmp1 = normS/(1 + 2.0*G*deltGammar/EvaluateFe(k));
      double tmp2 = (I1_trial - k)/(R + 9.0*K*deltGammar/(R*EvaluateFe(k)));
      f = std::hypot(tmp1, tmp2) - EvaluateFe(k);
    } // else flag =1

    // TODO: can these be declared where they're defined?
    double dHdk;
    double dIdk;
    double temp1;
    double ddeltGammardk;
    double temp2;
    double temp3;
    double temp4;
    double temp5;
    double dfdk;
    double relative_tol = tol*EvaluateFe(CHardening_k);

    while ((i <= maxIter) && (flag == 1) && (std::fabs(f) > tol)) {
      double Fe = EvaluateFe(k);

      dHdk = W*D*(1.0 + R*failureEnvelopDeriv(k))*std::exp(-D*CapBoundX(k));
      dIdk = -3.0*K*dHdk;
      temp1 = (dHdk*Fe + failureEnvelopDeriv(k)*hardeningParameter_H(k, CHardening_k))*(I1 - k);

      if (std::fabs(k - I1) < relative_tol_2)
        ddeltGammardk = 0.0;
      else
        ddeltGammardk = R*R*(temp1 - (dIdk - 1)*hardeningParameter_H(k, CHardening_k)*Fe)/
                        (3*(I1 - k)*(I1 - k));

      double dFe = failureEnvelopDeriv(k);
      temp2 = 1.0 + 2.0*G*deltGammar/Fe;
      temp3 = R + 9.0*K*deltGammar/(R*EvaluateFe(k));
      temp4 = 2.0*G*(ddeltGammardk*EvaluateFe(k) - deltGammar*dFe)/
              (EvaluateFe(k)*EvaluateFe(k));
      temp5 = -R - 9.0*K*deltGammar/(R*Fe) - 9.0*K*(I1_trial - k)*
                  (ddeltGammardk*Fe - deltGammar*dFe)/R/Fe/Fe;
      dfdk = (-1.0*normS*normS*temp4/(temp2*temp2*temp2) + (I1_trial - k)*temp5/(temp3*temp3*temp3))/
                 std::hypot(normS/temp2, (I1_trial - k)/temp3) - dFe;
      k = k - f/dfdk;
      i++;
      I1 = I1_trial - 3.0*K*hardeningParameter_H(k, CHardening_k);
      if (k > I1 + relative_tol_2)
        flag = 0;
      else { // flag =1
        if (std::fabs(k - I1) < relative_tol_2)
          deltGammar = (normS - EvaluateFe(CHardening_k))/(2.0*G);
        else
          deltGammar = R*R*hardeningParameter_H(k, CHardening_k)*EvaluateFe(k)/(3.0*(I1 - k));

        double tmp1 = normS/(1 + 2.0*G*deltGammar/EvaluateFe(k));
        double tmp2 = (I1_trial - k)/(R + 9.0*K*deltGammar/(R*EvaluateFe(k)));
        f = std::hypot(tmp1, tmp2) - EvaluateFe(k);
      } // else flag =1
    } // end while

    const double residualTolerance = std::max(tol, 16.0*std::numeric_limits<double>::epsilon()*
                          std::max(std::fabs(I1_trial), std::max(normS, EvaluateFe(CHardening_k))));
    
    // Fallback on an exhausted or non-finite Newton iteration.
    if (!std::isfinite(k) || !std::isfinite(f) || k < CHardening_k || std::fabs(f) > residualTolerance)
      flag = 0;
    solution = k;

  } // if mode ==3

  return solution;
}

double
DruckerPlasticity02::Bisection(double tol, double normS, double I1_trial, int& flag) const
{
  const double G = m_data.G;
  const double K = m_data.K;

  double x_low = CHardening_k;
  double x_up = I1_trial;
  const double residualTolerance = std::max(tol, 16.0*std::numeric_limits<double>::epsilon()*
                        std::max(std::fabs(I1_trial), std::max(normS, EvaluateFe(x_low))));

  // Equations (35)--(39), eliminating the multiplier before evaluation.
  // This avoids dividing by I1-k at the upper end of the bracket.
  const auto residual = [&](double k) {
    const double H = hardeningParameter_H(k, CHardening_k);
    const double distance = I1_trial - 3.0*K*H - k;
    const double Fe = EvaluateFe(k);
    // Beyond I1=k the physical root has already been bracketed: on
    // approaching that endpoint from below the residual tends to -Fe.
    if (distance <= 0.0)
      return -Fe;
    const double q = normS*distance/(distance + (2.0*G*R*R/3.0)*H);
    return std::hypot(q, distance/R) - Fe;
  };

  flag = 0;
  const double f_low = residual(x_low);
  const double f_up  = residual(x_up);
  if (std::isfinite(f_low) && std::fabs(f_low) <= residualTolerance) {
    flag = 1;
    return x_low;
  }
  if (!(x_up > x_low && std::isfinite(f_low) && f_low > 0.0 && std::isfinite(f_up) && f_up < 0.0)) {
    opserr << "DruckerPlasticity02::Bisection: could not bracket cap return\n";
    return CHardening_k;
  }

  double k = x_low;
  for (int i = 0; i < 500; ++i) {
    k = x_low + 0.5*(x_up - x_low);
    const double f = residual(k);
    if (std::isfinite(f) && std::fabs(f) <= residualTolerance) {
      flag = 1;
      return k;
    }
    if (!std::isfinite(f))
      break;
    if (k == x_low || k == x_up) {
      // The root is bracketed by adjacent representable values. A steep
      // residual can exceed the stress tolerance even at the best k.
      flag = 1;
      return std::fabs(residual(x_low)) <= std::fabs(residual(x_up)) ? x_low : x_up;
    }
    if (f > 0.0)
      x_low = k;
    else
      x_up = k;
  }
  opserr << "DruckerPlasticity02::Bisection: cap return did not converge\n";
  return k;
}


const Matrix &
DruckerPlasticity02::getTangent()
{
  return retTangent;
}


const Matrix &
DruckerPlasticity02::getInitialTangent()
{
  // Keep the initial elastic stiffness independent of the current trial
  // tangent, including before the first call to getStress().

  const double G = m_data.G;
  const double K = m_data.K;
  elastic3D.zero();
  Voigt::AddVol(elastic3D, K);
  Voigt::AddDev(elastic3D, 2.0*G);
  return retInitialTangent;
}


const Vector &
DruckerPlasticity02::getStress()
{
  this->plastic_integrator();
  return retStress;
}


int 
DruckerPlasticity02::plastic_integrator()
{

  const double Ge = m_data.G;
  const double Ke = m_data.K;
  const double T  = m_data.Po;

  const double strainI1 = Voigt::Trace(strain);
  const VectorND<6> eps_dev = Voigt::Dev(strain);
  const double CPlastStrainI1 = Voigt::Trace(CPlastStrain);
  const VectorND<6> CPlastStrainDev = Voigt::Dev(CPlastStrain);
  ///
  // (ii) Elastic predictor
  //
  const VectorND<6> TStressDev = 2.0*Ge*(eps_dev - CPlastStrainDev);
  const double TStressI1 = 3.0*Ke*(strainI1 - CPlastStrainI1);

  // Both internal stress and strain store tensor shear components.
  const double normTS = std::sqrt(Voigt::Dot(TStressDev, TStressDev));

  // (iii) Check modes
  const int mode = findMode(normTS, TStressI1, CHardening_k);

  //
  // (iv) Plastic corrector
  //

  // Initialize
  int status = 0;
  VectorND<6> Deps_dev{};
  double dL_1 = 0.0;
  double dL_2 = 0.0;
  double dL_3 = 0.0;
  double normS = 0.0;
  double deltPlastStrainI1 = 0.0;

  if (mode == Mode::Elastic) {
    // Elastic
    normS = normTS;
    stressDev = TStressDev;
    stressI1 = TStressI1;
    Deps_dev.zero();
    deltPlastStrainI1 = 0.0;
    hardening_k = CHardening_k;
    status = 0;
  }
  //
  else if (mode == Mode::TensionCutoff) {
    // tension curoff mode: f3
    dL_3 = (T - TStressI1)/(9.0*Ke);
    this->stressI1 = T;
    stressDev = TStressDev;
    Deps_dev.zero();
    deltPlastStrainI1 = -3.0*dL_3;

    status = solve_k(tol_k, mode, deltPlastStrainI1, hardening_k);
  }
  //
  else if (mode == Mode::TensionCorner) {
    dL_1 = (normTS - EvaluateFe(T))/(2.0*Ge);
    dL_3 = (T - TStressI1)/(9.0*Ke) - dL_1*failureEnvelopDeriv(T);
    this->stressI1 = T;
    normS = EvaluateFe(T);

    stressDev.addVector(0.0, TStressDev, normS/normTS);
    Deps_dev.addVector(0.0, TStressDev, dL_1/normTS);
    deltPlastStrainI1 = -3.0*(dL_1*failureEnvelopDeriv(T) + dL_3);

    status = solve_k(tol_k, mode, deltPlastStrainI1, hardening_k);
  }
  //
  else if (mode == 3) {
    // Cap
    const double junctionTolerance = std::max(tol_k, 16.0*std::numeric_limits<double>::epsilon()*
                            std::max(std::fabs(TStressI1), std::fabs(CHardening_k)));
    if (std::fabs(TStressI1 - CHardening_k) <= junctionTolerance) {
      // Equation (40): preserve the special multiplier instead of
      // overwriting it with the indeterminate expression in (38).
      hardening_k = CHardening_k;
      stressI1 = CHardening_k;
      dL_2 = (normTS - EvaluateFe(CHardening_k))/(2.0*Ge);
    }
    else {
      flag = 1;
      hardening_k = solve_p(tol_k, mode, normTS, TStressI1);

      if (flag == 0) // ?? if solve_p is setting this then it should return it
        hardening_k = Bisection(tol_k, normTS, TStressI1, flag);
      
      const double Kp = hardeningParameter_H(hardening_k, CHardening_k);
      stressI1 = TStressI1 - 3.0*Ke*Kp;
      dL_2 = R*R*Kp*EvaluateFe(hardening_k)/(3.0*(stressI1 - hardening_k));
    }
  
    normS = normTS/(1.0 + 2.0*Ge*dL_2/EvaluateFe(hardening_k));
    stressDev.addVector(0.0, TStressDev, normTS ? normS/normTS : 0.0);
    this->stressI1 = hardening_k + (TStressI1 - hardening_k)/
                                       (1.0 + 9.0*Ke*dL_2/(R*R*EvaluateFe(hardening_k)));

    const double Fqc = EvaluateFcq(normS, stressI1, hardening_k);
    Deps_dev.addVector(0.0, stressDev, dL_2/Fqc);
    deltPlastStrainI1 = 3.0*dL_2*(stressI1 - hardening_k)/(R*R*Fqc);
  }
  //
  else if (mode == 4) {
    // Compressive corner
    dL_1 = (CHardening_k - TStressI1)/(9.0*Ke*failureEnvelopDeriv(CHardening_k));
    dL_2 = (normTS - EvaluateFe(CHardening_k))/(2.0*Ge) - dL_1;
    this->stressI1 = CHardening_k;
    normS = EvaluateFe(CHardening_k);
    stressDev.addVector(0.0, TStressDev, normS/normTS);
    Deps_dev.addVector(0.0, stressDev, (dL_1 + dL_2)/normS);
    deltPlastStrainI1 = -3.0*dL_1*failureEnvelopDeriv(CHardening_k);
    hardening_k = CHardening_k;
    status = 0;
  }
  //
  else if (mode == 5) {
    // Drucker?
    double tol_I1 = tol_k;
    stressI1 = solve_p(tol_I1,mode,normTS,TStressI1);

    const double failureMultiplier = (normTS - EvaluateFe(stressI1))/(2.0*Ge);
    if (ApplyCorrections) {
      dL_1 = failureMultiplier;
    } else {
      // Preserve the legacy shadowed multiplier passed to formTangent.
      dL_1 = 0.0;
    }
    normS = normTS - 2.0*Ge*failureMultiplier;
    stressDev.addVector(0.0, TStressDev, normS/normTS);
    Deps_dev.addVector(0.0, stressDev, failureMultiplier/normS);

    deltPlastStrainI1 = -3.0*failureMultiplier*failureEnvelopDeriv(stressI1);

    static constexpr double alpha_D = 0;
    if (m_data.flow_type == FlowType::NonAssociative) {
      // deltPlastStrainI1 += 3.0*alpha_D*dL_1;
    }
    status = solve_k(tol_k, mode, deltPlastStrainI1, hardening_k);
  }

  //
  // compute strain and stress
  //
  double ep_vol = CPlastStrainI1 + deltPlastStrainI1;
  VectorND<6> plastStrainDev = CPlastStrainDev + Deps_dev;

  plastStrain.addVector(0.0, plastStrainDev, 1.0);
  Voigt::AddVol(plastStrain,  ep_vol/3.0);

  stress.addVector(0.0, stressDev, 1.0);
  Voigt::AddVol(stress, stressI1/3.0);

  formTangent(dL_1,dL_2,dL_3,  mode);

  theMode = mode;

  outputStress = -1.0*stress;
  return status;
}


//  for consistent tangent modulus
MatrixND<6, 6>
DruckerPlasticity02::dF2dSigma(int mode) const
{
  MatrixND<6, 6> result{};
  if (mode == 5) {
    const VectorND<6> s_dev = Voigt::Dev(stress);
    const double normS  = std::sqrt(Voigt::Dot(s_dev, s_dev));
    const VectorND<6> N = s_dev/normS;
    Voigt::AddDev(result, 1.0/normS);
    result.addTensorProduct(N, N, -1.0/normS);
    Voigt::AddVol(result, lambda*beta*beta*std::exp(-beta*Voigt::Trace(stress)));
  }
  else if (mode == 3) {
    const VectorND<6> gradient = this->dFdSigma(3);
    const double Fe = EvaluateFe(hardening_k);
    Voigt::AddDev(result, 1.0/Fe);
    result.addTensorProduct(gradient, gradient, -1.0/Fe);
    // Sequential divisions avoid forming an overflowing R*R.
    Voigt::AddVol(result, 1.0/Fe/R/R);
  }
  else if (mode != 1) {
    opserr << "warning: DruckerPlasticity02::dF2dSigma() should not be called! mode is " << mode << "\n";
  }

  // AddDev supplies contravariant components; the Hessian is a mixed operator.
  for (int i = 0; i < 6; ++i)
    for (int j = 3; j < 6; ++j)
      result(i, j) *= 2.0;
  return result;
}


VectorND<6>
DruckerPlasticity02::dFdSigma(int mode) const
{
  VectorND<6> tempVector{};

  const VectorND<6> stressDev = Voigt::Dev(stress);
  const double I1 = Voigt::Trace(stress);

  const double normS = std::sqrt(Voigt::Dot(stressDev, stressDev));

  if (mode == 5) {
    tempVector.addVector(0.0, stressDev, 1.0/normS);
    Voigt::AddVol(tempVector, -1.0*failureEnvelopDeriv(I1));
  }
  else if (mode == 3) {
    double Fcq = this->EvaluateFcq(normS, I1, hardening_k);
    tempVector.addVector(0.0, stressDev, 1.0/Fcq);
    Voigt::AddVol(tempVector, (I1 - CapBoundL(hardening_k))/Fcq/R/R);
  }
  else if (mode == 1) {
    Voigt::AddVol(tempVector, -1.0);
  }
  else {
    opserr << "warning: DruckerPlasticity02::dFdSigma() should not be called! mode is " << mode << endln;
  }
  return tempVector;
}


double
DruckerPlasticity02::dFdk(int OrderOfDerivative) const
{
  const VectorND<6> s_dev = Voigt::Dev(stress);

  const double normSquared = Voigt::Dot(s_dev, s_dev);
  if (OrderOfDerivative == 1) {
    const double I1 = Voigt::Trace(stress);
    const double Fcq = this->EvaluateFcq(std::sqrt(normSquared), I1, hardening_k);
    return -(I1 - CapBoundL(hardening_k))/R/R/Fcq - failureEnvelopDeriv(hardening_k);
  }
  else if (OrderOfDerivative == 2) {
    return normSquared/R/R/EvaluateFe(hardening_k) + lambda*beta*beta*std::exp(-beta*hardening_k);
  }
  return 0.0;
}


VectorND<6>
DruckerPlasticity02::dF2dSigmadk() const
{

  const VectorND<6> s_dev = Voigt::Dev(stress);
  const double I1 = Voigt::Trace(stress);

  const double normSquared = Voigt::Dot(s_dev, s_dev);

  const double denominator = R*R*std::pow(EvaluateFe(hardening_k), 3);

  VectorND<6> tempVector{};
  tempVector.addVector(0.0, s_dev, I1 - hardening_k);
  Voigt::AddVol(tempVector, -normSquared);

  tempVector /= denominator;

  return tempVector;
}


double
DruckerPlasticity02::dHdk(double k) const
{
  return D*W*std::exp(-D*CapBoundX(k))*(1.0 + R*failureEnvelopDeriv(k));
}


double
DruckerPlasticity02::dFdIdk() const
{
  // TODO: WTF is this for?
  const auto derivative = [&]() {
    const VectorND<6> s_dev = Voigt::Dev(stress);
    const double I1 = Voigt::Trace(stress);

    const double normS = std::sqrt(Voigt::Dot(s_dev, s_dev));

    const double Fcq = this->EvaluateFcq(normS, I1, hardening_k);
    const double distance = I1 - CapBoundL(hardening_k);
    double result = -R*R*Fcq*Fcq + distance*distance;
    result /= std::pow(R, 4)*std::pow(Fcq, 3);
    return result;
  };

  if (ApplyCorrections) {
    return derivative();
  } else {
    return hardening_k >= 0 ? derivative() : 0.0;
  }
}


int
DruckerPlasticity02::formTangent(double dL_1, double dL_2, double dL_3, int mode)
{
  const double Ge = m_data.G;
  const double Ke = m_data.K;
  MatrixND<6, 6> elasticTangent{};
  Voigt::AddVol(elasticTangent, Ke);
  Voigt::AddDev(elasticTangent, 2.0*Ge);

  // Convert from engineering to tensor shear components for the internal map.
  for (int i = 3; i < 6; ++i)
    elasticTangent(i, i) *= 2.0;
  MatrixND<6, 6> invElastMatrix{};
  elasticTangent.invert(invElastMatrix);

  // ---------------------------------
  if ((mode == 6) || ((dL_1 == 0) && (dL_2 == 0) && (dL_3 == 0))) {
    theTangent = elasticTangent;
  }

  else if (mode == 3) {
    MatrixND<6, 6> Zig = invElastMatrix;
    Zig.addMatrix(dF2dSigma(3), dL_2);
    Zig.invert(Zig);


    const VectorND<6> dFds = this->dFdSigma(mode);

    MatrixND<2, 2> a{};
    a(0, 0) = Voigt::Dot(dFds, Zig*dFds);

    const VectorND<6> ddFdsdk = dF2dSigmadk();

    a(0, 1) = Voigt::Dot(dFds, Zig*ddFdsdk) - 1.0/dL_2*dFdk(1);

    // ---
    const VectorND<6> s_dev = Voigt::Dev(stress);
    const double I1 = Voigt::Trace(stress);

    const double normS = std::sqrt(Voigt::Dot(s_dev, s_dev));

    double Fcq = this->EvaluateFcq(normS, I1, hardening_k);
    double dFdI1 = (I1 - CapBoundL(hardening_k))/Fcq/R/R;

    a(1, 0) = Voigt::Dot(ddFdsdk, Zig*dFds) + 1.0/dL_2*dFdI1;

    a(1, 1) = Voigt::Dot(ddFdsdk, Zig*ddFdsdk)
            + 1.0/dL_2*dFdIdk()
            - 1.0/3.0/dL_2/dL_2*dHdk(hardening_k);

    MatrixND<2, 2> invA{};
    a.invert(invA);

    const VectorND<6> N0 = Zig*dFds;
    const VectorND<6> N1 = Zig*ddFdsdk;

    theTangent.zero();

    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) += invA(0, 0)*N0(m)*N0(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) += invA(0, 0)*N0(m)*N0(n)*2.0;
    }

    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) += invA(0, 1)*N0(m)*N1(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) += invA(0, 1)*N0(m)*N1(n)*2.0;
    }
    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) += invA(1, 0)*N1(m)*N0(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) += invA(1, 0)*N1(m)*N0(n)*2.0;
    }
    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) += invA(1, 1)*N1(m)*N1(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) += invA(1, 1)*N1(m)*N1(n)*2.0;
    }

    theTangent = Zig - theTangent;
  }
  //----------------------------------
  else if (mode == 1) {

    MatrixND<6, 6> Zig{};
    invElastMatrix.invert(Zig);

    const VectorND<6> thedFdSigma = dFdSigma(mode);

    const VectorND<6> N3 = Zig*thedFdSigma;

    const double g33 = Voigt::Dot(thedFdSigma, Zig*thedFdSigma);

    theTangent = Zig;

    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= 1.0/g33*N3(m)*N3(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= 1.0/g33*N3(m)*N3(n)*2.0;
    }
  }
  //----------------------------------
  else if (mode == 5) {

    MatrixND<6,6> Zig = invElastMatrix;
    Zig.addMatrix(this->dF2dSigma(mode), dL_1);
    Zig.invert(Zig);

    const VectorND<6> thedFdSigma = dFdSigma(mode);

    const VectorND<6> N1 = Zig*thedFdSigma;

    double g11 = Voigt::Dot(thedFdSigma, Zig*thedFdSigma);

    theTangent = Zig;

    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= 1.0/g11*N1(m)*N1(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= 1.0/g11*N1(m)*N1(n)*2.0;
    }
  }
  //----------------------------------
  else if (mode == 2) {

    const VectorND<6> thedFdSigma1 = dFdSigma(5); // dF1/dSigma  --- mode 5
    const VectorND<6> thedFdSigma3 = dFdSigma(1); // dF3/dSigma  --- mode 1

    MatrixND<6, 6> Zig = invElastMatrix;
    Zig.addMatrix(this->dF2dSigma(5), dL_1);

    Zig.addMatrix(this->dF2dSigma(1), dL_3);

    Zig.invert(Zig);

    double g11 = Voigt::Dot(thedFdSigma1, Zig*thedFdSigma1);
    double g13 = Voigt::Dot(thedFdSigma1, Zig*thedFdSigma3);
    double g31 = Voigt::Dot(thedFdSigma3, Zig*thedFdSigma1);
    double g33 = Voigt::Dot(thedFdSigma3, Zig*thedFdSigma3);

    const double det = g11*g33 - g13*g31;

    const double invG11 =  g33/det;
    const double invG13 = -g13/det;
    const double invG31 = -g31/det;
    const double invG33 =  g11/det;

    const VectorND<6> N1 = Zig*thedFdSigma1;
    const VectorND<6> N3 = Zig*thedFdSigma3;

    theTangent = Zig;

    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG11*N1(m)*N1(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG11*N1(m)*N1(n)*2.0;
    }

    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG13*N1(m)*N3(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG13*N1(m)*N3(n)*2.0;
    }
    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG31*N3(m)*N1(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG31*N3(m)*N1(n)*2.0;
    }
    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG33*N3(m)*N3(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG33*N3(m)*N3(n)*2.0;
    }
  }
  //----------------------------------
  else if (mode == 4) {

    const VectorND<6> thedFdSigma1 = dFdSigma(5); // dF1/dSigma  --- mode 5
    const VectorND<6> thedFdSigma2 = dFdSigma(3); // dF2/dSigma  --- mode 3

    MatrixND<6, 6> Zig = invElastMatrix;
    Zig.addMatrix(this->dF2dSigma(5), dL_1);

    Zig.addMatrix(this->dF2dSigma(3), dL_2);
    Zig.invert(Zig);


    double g11 = Voigt::Dot(thedFdSigma1, Zig*thedFdSigma1);
    double g12 = Voigt::Dot(thedFdSigma1, Zig*thedFdSigma2);
    double g21 = Voigt::Dot(thedFdSigma2, Zig*thedFdSigma1);
    double g22 = Voigt::Dot(thedFdSigma2, Zig*thedFdSigma2);

    double det = g11*g22 - g12*g21;

    double invG11 =  g22/det;
    double invG12 = -g12/det;
    double invG21 = -g21/det;
    double invG22 =  g11/det;

    const VectorND<6> N1 = Zig*thedFdSigma1;
    const VectorND<6> N2 = Zig*thedFdSigma2;

    theTangent = Zig;

    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG11*N1(m)*N1(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG11*N1(m)*N1(n)*2.0;
    }
    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG12*N1(m)*N2(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG12*N1(m)*N2(n)*2.0;
    }
    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG21*N2(m)*N1(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG21*N2(m)*N1(n)*2.0;
    }
    for (int m = 0; m < 6; m++) {
      for (int n = 0; n < 3; n++)
        theTangent(m, n) -= invG22*N2(m)*N2(n);
      for (int n = 3; n < 6; n++)
        theTangent(m, n) -= invG22*N2(m)*N2(n)*2.0;
    }
  }

  for (int i = 0; i < 6; i++)
    for (int j = 3; j < 6; j++)
      theTangent(i, j) /= 2.0;

  return 0;
}

//
// Sensitivity methods
//
int
DruckerPlasticity02::setParameter(const char **argv, int argc, Parameter &p)
{
  if (argc < 1)
    return -1;

  if (strcmp(argv[0], "G") == 0) {
    return p.addObject(1, this);
  }

  if (strcmp(argv[0], "K") == 0) {
    return p.addObject(2, this);
  }

  if (strcmp(argv[0], "rho") == 0) {
    return p.addObject(3, this);
  }

  if (strcmp(argv[0], "X") == 0) {
    return p.addObject(4, this);
  }

  if (strcmp(argv[0], "D") == 0) {
    return p.addObject(5, this);
  }

  if (strcmp(argv[0], "W") == 0) {
    return p.addObject(6, this);
  }

  if (strcmp(argv[0], "R") == 0) {
    return p.addObject(7, this);
  }

  if (strcmp(argv[0], "gamma") == 0) {
    return p.addObject(8, this);
  }

  if (strcmp(argv[0], "theta") == 0) {
    return p.addObject(9, this);
  }

  if (strcmp(argv[0], "beta") == 0) {
    return p.addObject(10, this);
  }

  if (strcmp(argv[0], "alpha") == 0) {
    return p.addObject(11, this);
  }

  if (strcmp(argv[0], "T") == 0) {
    return p.addObject(12, this);
  }
  else
    opserr << "WARNING: Could not set parameter in DruckerPlasticity02. " << "\n";

  return -1;
}

int
DruckerPlasticity02::updateParameter(int passedParameterID, Information &info)
{

  switch (passedParameterID) {
  case -1:
    return -1;

  case 1:
    this->m_data.G = info.theDouble; //
    break;

  case 2:
    this->m_data.K = info.theDouble;
    break;

  case 3:
    this->m_data.density = info.theDouble; //
    break;

  case 4:
    this->m_data.Xo = info.theDouble;
    break;

  case 5:
    this->D = info.theDouble; //
    break;

  case 6:
    this->W = info.theDouble;
    break;

  case 7:
    this->R = info.theDouble; //
    break;

  case 8:
    this->lambda = info.theDouble;
    break;

  case 9:
    this->theta = info.theDouble; //
    break;

  case 10:
    this->beta = info.theDouble;
    break;

  case 11:
    this->alpha = info.theDouble; //
    break;

  case 12:
    this->m_data.Po = -1.0*std::fabs(info.theDouble);


    break;

  default:
    return -1;
  }

  return 0;
}

int
DruckerPlasticity02::activateParameter(int passedParameterID)
{
  parameterID = passedParameterID;
  return 0;
}

void
DruckerPlasticity02::Print(OPS_Stream &s, int flag)
{
  const double G = this->m_data.G;
  const double K = this->m_data.K;
  const double E = 9.0*K*G/(3.0*K + G);
  const double nu = (3.0*K - 2.0*G)/(2.0*(3.0*K + G));

  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT << "{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"" << this->getClassType() << "\"";
    s << ", \"G\": " << this->m_data.G;
    s << ", \"K\": " << this->m_data.K;
    s << ", \"density\": " << this->m_data.density;
    s << ", \"X\": " << this->m_data.Xo;
    s << ", \"D\": " << this->D;
    s << ", \"W\": " << this->W;
    s << ", \"R\": " << this->R;
    s << ", \"lambda\": " << this->lambda;
    s << ", \"theta\": "  << this->theta;
    s << ", \"beta\": "   << this->beta;
    s << ", \"alpha\": "  << this->alpha;
    s << ", \"T\": "      << this->m_data.Po;
    s << "}";
  }
}
