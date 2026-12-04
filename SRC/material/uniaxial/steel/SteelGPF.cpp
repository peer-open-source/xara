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
// Hardening Models:
// - PowerRange: implemented in Steel02.cpp, and used in Steel2.f90 from FEDEASLab
// - MaxAbs: Described by Filippou 1983; implemented in GMPOrig1dMat.m, generalizes SteelMP
//
//
// cmp
// Oct. 2026
//
#include <cmath>
#include <SteelGPF.h>
#include <float.h>
#include <Information.h>
#include <Parameter.h>


SteelGPF::SteelGPF(int tag,
     double _Fy, double _E0,
     double _b,
     double _R0, double _cR1, double _cR2,
     double _a1, double _a2, 
     double _a3, double _a4, 
     Hardening _HM,
     double sigInit,
     double density
  )
: UniaxialMaterial(tag, -1),
  Fy(_Fy), E0(_E0), b(_b), 
  R0(_R0), cR1(_cR1), cR2(_cR2), 
  a1(_a1), a2(_a2), a3(_a3), a4(_a4), 
  HM(_HM),
  sigini(sigInit), 
  density(density)
{
  this->revertToStart();
}


SteelGPF::SteelGPF()
: UniaxialMaterial(0, -1)
{
  EnergyP = 0;
  konP = 0;
}

SteelGPF::~SteelGPF()
{
  // Does nothing
}


int 
SteelGPF::revertToStart()
{
  EnergyP = 0;
  eP = E0;
  epsP = 0.0;
  sigP = 0.0;
  sig  = 0.0;
  eps  = 0.0;
  e = E0;  

  konP = 0;
  epsmaxP = Fy/E0;
  epsminP = -epsmaxP;
  epsplP = 0.0;
  epss0P = 0.0;
  sigs0P = 0.0;
  epssrP = 0.0;
  sigsrP = 0.0;

  if (sigini != 0.0) {
    epsP = sigini/E0;
    sigP = sigini;
  } 

  return 0;
}


UniaxialMaterial*
SteelGPF::getCopy()
{
  return new SteelGPF(this->getTag(), 
                     Fy, E0, b, 
                     R0, cR1, cR2, 
                     a1, a2, a3, a4, 
                     HM,
                     sigini, density);
}

double
SteelGPF::getInitialTangent()
{
  return E0;
}


int
SteelGPF::setTrialStrain(double trialStrain, double strainRate)
{
  double epsy = Fy/E0;

  if (sigini != 0.0) {
    eps = trialStrain + sigini/E0;
  } else
    eps = trialStrain;

  double deps = eps - epsP;
  
  epsmax = epsmaxP;
  epsmin = epsminP;
  epspl  = epsplP;
  epss0  = epss0P;  
  sigs0  = sigs0P;
  epsr   = epssrP;
  sigr   = sigsrP;
  kon    = konP;

  // Material is virgin
  if (kon == 0 || kon == 3) {
    if (std::fabs(deps) < 10.0*DBL_EPSILON) {
      e   = E0;
      sig = sigini;
      kon = 3;
      return 0;
    }
    else {
      epsmax =  epsy;
      epsmin = -epsy;
      if (deps < 0.0) {
        kon = NEGATIVE;
        epss0 = epsmin;
        sigs0 = -Fy;
        epspl = epsmin;
      } else {
        kon = POSITIVE;
        epss0 = epsmax;
        sigs0 = Fy;
        epspl = epsmax;
      }
    }
  }

  //
  // Reversals
  //
  if ((kon == NEGATIVE && deps > 0.0) || (kon == POSITIVE && deps < 0.0)) {
    // - update the min [max] previous strain, 
    // - store the last load reversal point and 
    // - calculate the stress and strain (sigs0 and epss0) at the 
    //   new intersection between elastic and strain hardening asymptote
    // - To include isotropic strain hardening shift the strain hardening 
    //   asymptote by sigsft before calculating the intersection point 
    epsr = epsP;
    sigr = sigP;
    double norm;
    if (deps > 0.0) {
      kon = POSITIVE;
      norm = 1.0;
      if (epsP < epsmin)  epsmin = epsP;
      epspl = epsmax;
    }
    else {
      kon = NEGATIVE;
      norm = -1.0;
      if (epsP > epsmax)  epsmax = epsP;
      epspl = epsmin;
    }
    //
    // Hardening
    //
    double shft = 0;
    if (HM == Hardening::PowerRange) {
      if (deps > 0.0)
        shft = this->hardening(epsmax, epsmin, a3, a4);
      else if (deps < 0.0)
        shft = this->hardening(epsmax, epsmin, a1, a2);
    }
    else {
      double epm = std::max(std::fabs(epsmax), std::fabs(epsmin));
      if (deps < 0.0)
        shft = Fy + std::max(0.0, Fy*a1*(epm/epsy - a2))/(1.0-b);
      else
        shft = Fy + std::max(0.0, Fy*a3*(epm/epsy - a4))/(1.0-b);
    }

    //
    // Calculate the new asymptote
    //
    this->asymptote(shft, norm, epsr, sigr, epss0, sigs0);
  }

  //
  // calculate current stress sig and tangent modulus E
  //
  double xi     = std::fabs((epspl - epss0)/epsy);
  double R      = R0*(1.0 - (cR1*xi)/(cR2 + xi));
  double epsrat = (eps-epsr)/(epss0 - epsr);
  double dum1   = 1.0 + pow(std::fabs(epsrat),R);
  double dum2   = std::pow(dum1, (1.0/R));

  sig   = b*epsrat + (1.0-b)*epsrat/dum2;
  sig   = sig*(sigs0-sigr) + sigr;

  e = b + (1.0-b)/(dum1*dum2);
  e = e*(sigs0-sigr)/(epss0-epsr);

  return 0;
}


double
SteelGPF::hardening(double epsmax, double epsmin, double a3, double a4) 
{
  double epsy = Fy / E0;

  double d1 = (epsmax - epsmin) / (2.0*(a4 * epsy));
  double shft = 1.0 + a3 * std::pow(d1, 0.8);
  return Fy*shft;
}

void
SteelGPF::asymptote(double shft, double n, 
                double epsr, double sigr,
                double& epss0, double& sigs0) 
{
  double Hk = b*E0/(1.0 - b);
  double eps_pr = epsr - sigr/E0;
  double delta = n * (Hk * eps_pr + n*shft - sigr);
  epss0 = epsr + n*delta / E0;
  sigs0 = sigr + n*delta;
}

double 
SteelGPF::getStrain()
{
  return eps;
}


double 
SteelGPF::getStress()
{
  return sig;
}

double 
SteelGPF::getTangent()
{
  return e;
}

int 
SteelGPF::commitState()
{
  epsminP = epsmin;
  epsmaxP = epsmax;
  epsplP = epspl;
  epss0P = epss0;
  sigs0P = sigs0;
  epssrP = epsr;
  sigsrP = sigr;
  konP = kon;


  EnergyP += 0.5*(sig + sigP)*(eps - epsP);

  eP = e;
  sigP = sig;
  epsP = eps;

  return 0;
}


int 
SteelGPF::revertToLastCommit()
{
  epsmin = epsminP;
  epsmax = epsmaxP;
  epspl = epsplP;
  epss0 = epss0P;
  sigs0 = sigs0P;
  epsr = epssrP;
  sigr = sigsrP;
  kon = konP;
  
  e = eP;
  sig = sigP;
  eps = epsP;
  return 0;
}


int
SteelGPF::setParameter(const char **argv, int argc, Parameter &param)
{

  if (strcmp(argv[0],"sigmaY") == 0 || strcmp(argv[0],"fy") == 0 || strcmp(argv[0],"Fy") == 0) {
    param.setValue(Fy);
    return param.addObject(1, this);
  }
  if (strcmp(argv[0],"E") == 0) {
    param.setValue(E0);
    return param.addObject(2, this);
  }
  if (strcmp(argv[0],"b") == 0) {
    param.setValue(b);
    return param.addObject(3, this);
  }
  if (strcmp(argv[0],"a1") == 0) {
    param.setValue(a1);
    return param.addObject(4, this);
  }
  if (strcmp(argv[0],"a2") == 0) {
    param.setValue(a2);
    return param.addObject(5, this);
  }
  if (strcmp(argv[0],"a3") == 0) {
    param.setValue(a3);
    return param.addObject(6, this);
  }
  if (strcmp(argv[0],"a4") == 0) {
    param.setValue(a4);
    return param.addObject(7, this);
  }
    if (strcmp(argv[0],"R0") == 0) {
    param.setValue(R0);
    return param.addObject(8, this);
  }
  if (strcmp(argv[0],"cR1") == 0) {
    param.setValue(cR1);
    return param.addObject(9, this);
  }
  if (strcmp(argv[0],"cR2") == 0) {
    param.setValue(cR2);
    return param.addObject(10, this);
  }
  if (strcmp(argv[0],"sig0") == 0) {
    param.setValue(sigini);
    return param.addObject(11, this);
  }

  return -1;
}



int
SteelGPF::updateParameter(int parameterID, Information &info)
{
  switch (parameterID) {
  case -1:
    return -1;
  case 1:
    this->Fy = info.theDouble;
    break;
  case 2:
    this->E0 = info.theDouble;
    break;
  case 3:
    this->b = info.theDouble;
    break;
  case 4:
    this->a1 = info.theDouble;
    break;
  case 5:
    this->a2 = info.theDouble;
    break;
  case 6:
    this->a3 = info.theDouble;
    break;
  case 7:
    this->a4 = info.theDouble;
    break;
  case 8:
    this->R0 = info.theDouble;
    break;
  case 9:
    this->cR1 = info.theDouble;
    break;
  case 10:
    this->cR2 = info.theDouble;
    break;
  case 11:
    this->sigini = info.theDouble;
    break;
  default:
    return -1;
  } 
  return 0;
}


void 
SteelGPF::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
    s << "SteelGPF tag: " << this->getTag() << "\n";
    s << "  fy: " << Fy << ", ";
    s << "  E0: " << E0 << ", ";
    s << "   b: " << b << ", ";
    s << "  R0: " << R0 << ", ";
    s << " cR1: " << cR1 << ", ";
    s << " cR2: " << cR2 << ", ";    
    s << "  a1: " << a1 << ", ";
    s << "  a2: " << a2 << ", ";
    s << "  a3: " << a3 << ", ";
    s << "  a4: " << a4 << "\n";
  }
  
  else if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << OPS_PRINT_JSON_MATE_INDENT  << "{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"SteelGPF\", ";
    s << "\"E\": " << E0 << ", ";
    s << "\"fy\": " << Fy << ", ";
    s << "\"b\": " << b << ", ";
    s << "\"R0\": " << R0 << ", ";
    s << "\"cR1\": " << cR1 << ", ";
    s << "\"cR2\": " << cR2 << ", ";
    s << "\"a1\": " << a1 << ", ";
    s << "\"a2\": " << a2 << ", ";
    s << "\"a3\": " << a3 << ", ";
    s << "\"a4\": " << a4 << ", ";    
    s << "\"sigini\": " << sigini;
    s << "}";
    return;
  }
}
