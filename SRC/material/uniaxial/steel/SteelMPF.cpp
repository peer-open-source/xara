// Code written/implemented by:  Kristijan Kolozvari (kkolozvari@fullerton.edu)
//                California State University, Fullerton
//                Kutay Orakcal
//                Bogazici University, Istanbul, Turkey
//                John Wallace
//                University of California, Los Angeles
//
// Created: 10/2015
//
// Description: This file contains the class implementation for uniaxialMaterial
// SteelMPF, which represents the well-known uniaxial constitutive nonlinear
// hysteretic material model for steel proposed by Menegotto and Pinto (1973),
// and extended by Filippou et al. (1983) to include isotropic strain hardening
// effects.
//
// References:
// 1) Menegotto, M., and Pinto, P.E. (1973). Method of analysis of cyclically
// loaded RC plane frames including changes in geometry and non-elastic behavior
// of elements under normal force and bending. Preliminary Report IABSE, vol 13.
// 2) Filippou F.C., Popov, E.P., and Bertero, V.V. (1983). "Effects of Bond
// Deterioration on Hysteretic Behavior of Reinforced Concrete Joints". Report
// EERC 83-19, Earthquake Engineering Research Center, University of California, Berkeley.
//
// Source: /usr/local/cvs/OpenSees/SRC/material/uniaxial/SteelMPF.cpp
//
// Rev: 3


#include <SteelMPF.h>
#include <Vector.h>
#include <Matrix.h>
#include <Information.h>
#include <math.h>
#include <float.h>

#include <elementAPI.h>
#define OPS_Export

// Read input parameters and build the material
OPS_Export void * OPS_ADD_RUNTIME_VPV(OPS_SteelMPF)
{
  // Pointer to a uniaxial material that will be returned
  UniaxialMaterial *theMaterial = 0;

  int numArgs = OPS_GetNumRemainingInputArgs();

  // Parse the script for material parameters
  if (numArgs != 9 && numArgs != 13) {
    opserr << "Incorrect # args, Want: uniaxialMaterial SteelMPF tag? sigyieldp? sigyieldn? E0? bp? bn? R0? cR1? cR2? <a1? a2? a3? a4?>";
    return 0;
  }

  int iData[1];
  double dData[12];
  dData[8] = 0.0;    // set a3 to constructor default
  dData[9] = 1.0;    // set a4 to constructor default
  dData[10] = 0.0;  // set a5 to constructor default
  dData[11] = 1.0;    // set a6 to constructor default

  int numData = 1;
  if (OPS_GetIntInput(&numData, iData) != 0) {
    opserr << "WARNING invalid uniaxialMaterial SteelMPF tag" << endln;
    return 0;
  }

  numData = numArgs-1;
  if (OPS_GetDoubleInput(&numData, dData) != 0) {
    opserr << "Invalid data for uniaxialMaterial SteelMPF " << dData[0] << endln;
    return 0;
  }

  theMaterial = new SteelMPF(iData[0], dData[0], dData[1], dData[2], dData[3], dData[4],
    dData[5], dData[6], dData[7], dData[8], dData[9], dData[10], dData[11]);

  return theMaterial;
}

// Default Constructor
SteelMPF::SteelMPF
  (int tag, double FYp, double FYn, double E, double Bp, double Bn, double Rr, double A1, double A2):
UniaxialMaterial(tag,MAT_TAG_SteelMPF),
  sigyieldp(FYp), sigyieldn(FYn), E0(E), bp(Bp), bn(Bn), R0(Rr), aa1(A1), a2(A2),
  a3(0.0), a4(1.0), a5(0.0), a6(1.0) // default values for strain hardening

{
  // Sets all history and state variables to initial values

  // TRIAL History variables
  inc = 0;

  Rptwoprev = 0.0;
  Rntwoprev = 0.0;

  outp = 0;
  outn = 0;

  erp = 0.0;
  sigrp = 0.0;

  ern = 0.0;
  sigrn = 0.0;

  erpmaxmax = 0.0;
  ernmaxmax = 0.0;

  e0p = 0.0;
  sig0p = 0.0;

  e0n = 0.0;
  sig0n = 0.0;

  erntwoprev = 0.0;
  sigrntwoprev = 0.0;
  e0ntwoprev = 0.0;
  sig0ntwoprev = 0.0;

  erptwoprev = 0.0;
  sigrptwoprev = 0.0;
  e0ptwoprev = 0.0;
  sig0ptwoprev = 0.0;

  Rp = 0.0;
  Rn = 0.0;

  nloop = 0;

  // CONVERGED History variables
  incold = 0;

  Rptwoprevold = 0.0;
  Rntwoprevold = 0.0;

  outpold = 0;
  outnold = 0;

  erpold = 0.0;
  sigrpold = 0.0;

  ernold = 0.0;
  sigrnold = 0.0;

  erpmaxmaxold = 0.0;
  ernmaxmaxold = 0.0;

  e0pold = 0.0;
  sig0pold = 0.0;

  e0nold = 0.0;
  sig0nold = 0.0;

  erntwoprevold = 0.0;
  sigrntwoprevold = 0.0;
  e0ntwoprevold = 0.0;
  sig0ntwoprevold = 0.0;

  erptwoprevold = 0.0;
  sigrptwoprevold = 0.0;
  e0ptwoprevold = 0.0;
  sig0ptwoprevold = 0.0;

  Rpold = R0;
  Rnold = R0;

  nloopold = 0;

  a1 = aa1*R0;

  // TRIAL State variables
  def = 0.0;
  F = 0.0;
  stif = E0;

  // CONVERGED State variables
  defold = 0.0;
  Fold = 0.0;
  stifold = E0;

  // Yield Strain
  eyieldp = sigyieldp/E0;
  eyieldn = sigyieldn/E0;

}

// Constructor with optional strain hardening parameters a3, a4, a5 and a6
SteelMPF::SteelMPF
  (int tag, double FYp, double FYn, double E, double Bp, double Bn, double Rr, double A1, double A2, double A3, double A4, double A5, double A6) :
UniaxialMaterial(tag, MAT_TAG_SteelMPF),
  sigyieldp(FYp), sigyieldn(FYn), E0(E), bp(Bp), bn(Bn), R0(Rr), aa1(A1), a2(A2), a3(A3), a4(A4), a5(A5), a6(A6)

{
  // Sets all history and state variables to initial values

  // TRIAL History variables
  inc = 0;

  Rptwoprev = 0.0;
  Rntwoprev = 0.0;

  outp = 0;
  outn = 0;

  erp = 0.0;
  sigrp = 0.0;

  ern = 0.0;
  sigrn = 0.0;

  erpmaxmax = 0.0;
  ernmaxmax = 0.0;

  e0p = 0.0;
  sig0p = 0.0;

  e0n = 0.0;
  sig0n = 0.0;

  erntwoprev = 0.0;
  sigrntwoprev = 0.0;
  e0ntwoprev = 0.0;
  sig0ntwoprev = 0.0;

  erptwoprev = 0.0;
  sigrptwoprev = 0.0;
  e0ptwoprev = 0.0;
  sig0ptwoprev = 0.0;

  Rp = 0.0;
  Rn = 0.0;

  nloop = 0;

  // CONVERGED History variables
  incold = 0;

  Rptwoprevold = 0.0;
  Rntwoprevold = 0.0;

  outpold = 0;
  outnold = 0;

  erpold = 0.0;
  sigrpold = 0.0;

  ernold = 0.0;
  sigrnold = 0.0;

  erpmaxmaxold = 0.0;
  ernmaxmaxold = 0.0;

  e0pold = 0.0;
  sig0pold = 0.0;

  e0nold = 0.0;
  sig0nold = 0.0;

  erntwoprevold = 0.0;
  sigrntwoprevold = 0.0;
  e0ntwoprevold = 0.0;
  sig0ntwoprevold = 0.0;

  erptwoprevold = 0.0;
  sigrptwoprevold = 0.0;
  e0ptwoprevold = 0.0;
  sig0ptwoprevold = 0.0;

  Rpold = R0;
  Rnold = R0;

  nloopold = 0;

  a1 = aa1*R0;

  // TRIAL State variables
  def = 0.0;
  F = 0.0;
  stif = E0;

  // CONVERGED State variables
  defold = 0.0;
  Fold = 0.0;
  stifold = E0;

  // Yield Strain
  eyieldp = sigyieldp/E0;
  eyieldn = sigyieldn/E0;

}

// blank constructor
SteelMPF::SteelMPF() :UniaxialMaterial(0, MAT_TAG_SteelMPF),
  sigyieldp(0.0), sigyieldn(0.0), E0(0.0), bp(0.0), bn(0.0), R0(0.0), aa1(0.0), a2(0.0), a3(0.0), a4(0.0), a5(0.0), a6(0.0)
{

}

// Destructor
SteelMPF::~SteelMPF ()
{

}

int SteelMPF::setTrialStrain(double strain, double strainRate)
{
  // Reset history variables to last converged state
  inc = incold;

  Rptwoprev = Rptwoprevold;
  Rntwoprev = Rntwoprevold;

  outp = outpold;
  outn = outnold;

  erp = erpold;
  sigrp = sigrpold;

  ern = ernold;
  sigrn = sigrnold;

  erpmaxmax = erpmaxmaxold;
  ernmaxmax = ernmaxmaxold;

  e0p = e0pold;
  sig0p = sig0pold;

  e0n = e0nold;
  sig0n = sig0nold;

  erntwoprev = erntwoprevold;
  sigrntwoprev = sigrntwoprevold;
  e0ntwoprev = e0ntwoprevold;
  sig0ntwoprev = sig0ntwoprevold;

  erptwoprev = erptwoprevold;
  sigrptwoprev = sigrptwoprevold;
  e0ptwoprev = e0ptwoprevold;
  sig0ptwoprev = sig0ptwoprevold;

  Rp = Rpold;
  Rn = Rnold;

  nloop = nloopold;

  // Set trial strain
  def = strain;

  // Calculate the trial state given the trial strain
  this->determineTrialState(def);

  return 0;
}


int SteelMPF::setTrial (double strain, double &stress, double &tangent, double strainRate)
{
  // Reset history variables to last converged state
  inc = incold;

  Rptwoprev = Rptwoprevold;
  Rntwoprev = Rntwoprevold;

  outp = outpold;
  outn = outnold;

  erp = erpold;
  sigrp = sigrpold;

  ern = ernold;
  sigrn = sigrnold;

  erpmaxmax = erpmaxmaxold;
  ernmaxmax = ernmaxmaxold;

  e0p = e0pold;
  sig0p = sig0pold;

  e0n = e0nold;
  sig0n = sig0nold;

  erntwoprev = erntwoprevold;
  sigrntwoprev = sigrntwoprevold;
  e0ntwoprev = e0ntwoprevold;
  sig0ntwoprev = sig0ntwoprevold;

  erptwoprev = erptwoprevold;
  sigrptwoprev = sigrptwoprevold;
  e0ptwoprev = e0ptwoprevold;
  sig0ptwoprev = sig0ptwoprevold;

  Rp = Rpold;
  Rn = Rnold;

  nloop = nloopold;

  // Set trial strain
  def = strain;

  // Calculate the trial state given the trial strain
  this->determineTrialState(def);

  stress = F;
  tangent = stif;

  return 0;
}

// Calculate trial stress and stiffness
void SteelMPF::determineTrialState(double def)
{

  double e = def;
  double eold = defold;
  double sigold = Fold;

  // Determine initial loading condition
  if (incold == 0) {

    static constexpr double strainTol = 1.0e-14;

    Rptwoprev = R0;
    Rntwoprev = R0;
    outp = 1;
    outn = 1;

    if (e < -strainTol) {
      inc = -1;
    } else if (e > strainTol) {
      inc = 1;
    } else {
      inc = 0;
    }

    erp=0.0;
    sigrp=0.0;
    ern=0.0;
    sigrn=0.0;

    erptwoprev=0.0;
    sigrptwoprev=0.0;
    erntwoprev=0.0;
    sigrntwoprev=0.0;

    erpmaxmax=0.0;
    ernmaxmax=0.0;

    e0p=eyieldp;
    sig0p=sigyieldp;
    e0ptwoprev=e0p;
    sig0ptwoprev=sig0p;

    e0n=-eyieldn;
    sig0n=-sigyieldn;
    e0ntwoprev=e0n;
    sig0ntwoprev=sig0n;

    Rp = R0;
    Rn = R0;

    if (inc == 0) {

      F = 0.0;
      stif = E0;
      nloop = 0;

    } else {

      nloop = 1;

      if (inc == 1) {

        e0p=eyieldp;
        sig0p=sigyieldp;
        e0ptwoprev=e0p;
        sig0ptwoprev=sig0p;

        double estp=(e-erp)/(e0p-erp);
        double sigstp=bp*estp+((1.0-bp)/pow((1.0+pow(estp,Rp)),(1.0/Rp)))*estp;
        double sig=sigrp+sigstp*(sig0p-sigrp);
        double Et=((sig0p-sigrp)/(e0p-erp))*(bp+((1.0-bp)/pow((1.0+pow(estp,Rp)),(1.0/Rp)))*(1.0-pow(estp,Rp)/(1.0+pow(estp,Rp))));

        F = sig;
        stif = Et;

      } else {

        e0n=-eyieldn;
        sig0n=-sigyieldn;
        e0ntwoprev=e0n;
        sig0ntwoprev=sig0n;

        double estn=(e-ern)/(e0n-ern);
        double sigstn=bn*estn+((1.0-bn)/pow((1.0+pow(estn,Rn)),(1.0/Rn)))*estn;
        double sig=sigrn+sigstn*(sig0n-sigrn);
        double Et=((sig0n-sigrn)/(e0n-ern))*(bn+((1.0-bn)/pow((1.0+pow(estn,Rn)),(1.0/Rn)))*(1.0-pow(estn,Rn)/(1.0+pow(estn,Rn))));

        F = sig;
        stif = Et;

      }

    }

  }

  else {

    // Cyclic Stress - Strain model for Steel derived from Menegotto - Pinto Equation

    outp=outpold;
    outn=outnold;
    Rptwoprev=Rptwoprevold;
    Rntwoprev=Rntwoprevold;

    if (def > defold) {
      inc = 1;
    } else if (def < defold) {
      inc = -1;
    } else {
      inc = incold;
    }

    erp=erpold;
    sigrp=sigrpold;

    ern=ernold;
    sigrn=sigrnold;

    erpmaxmax=erpmaxmaxold;
    ernmaxmax=ernmaxmaxold;

    e0p=e0pold;
    sig0p=sig0pold;

    e0n=e0nold;
    sig0n=sig0nold;

    erntwoprev=erntwoprevold;
    sigrntwoprev=sigrntwoprevold;
    e0ntwoprev=e0ntwoprevold;
    sig0ntwoprev=sig0ntwoprevold;

    erptwoprev=erptwoprevold;
    sigrptwoprev=sigrptwoprevold;
    e0ptwoprev=e0ptwoprevold;
    sig0ptwoprev=sig0ptwoprevold;

    Rp=Rpold;
    Rn=Rnold;

    nloop=nloopold;

    if (incold == 1) {

      if (e < eold) {

        Rntwoprev=Rnold;
        erntwoprev=ernold;
        sigrntwoprev=sigrnold;
        e0ntwoprev=e0nold;
        sig0ntwoprev=sig0nold;

        ern=eold;
        sigrn=sigold;
        nloop=nloopold+1;

        double sigy = -sigyieldn;

        if (ern > ernmaxmaxold) {
          ernmaxmax=ern;
        } else {
          ernmaxmax=ernmaxmaxold;
        }

        double sigstar=-sigy*a3*(abs(ernmaxmax)/eyieldp-a4);

        if (abs(ernmaxmax) < eyieldp) {
          sigstar = 0.0;
        }

        if (sigstar < 0.0) {
          sigstar = 0.0;
        }

        sigy = sigy - sigstar;

        e0n=(sigy*(1.0-bn)+E0*ern-sigrn)/(E0*(1.0-bn));
        sig0n=sigrn+E0*(e0n-ern);

        double em;

        if (nloop==1) {
          em=e0n;
        } else if (nloop==2) {
          em=-eyieldn;
        } else {
          em=erp;
        }

        double ksi=abs((em-e0n)/eyieldn);

        Rn = R0 - a1*ksi/(a2+ksi);

        if (Rn > Rnold) {
          Rn = Rnold;
        }

        double estn=(e-ern)/(e0n-ern);
        double sigstn=bn*estn+((1.0-bn)/pow((1+pow(estn,Rn)),(1.0/Rn)))*estn;

        double sig=sigrn+sigstn*(sig0n-sigrn);
        double Et=((sig0n-sigrn)/(e0n-ern))*(bn+((1.0-bn)/pow((1+pow(estn,Rn)),(1.0/Rn)))*(1.0-pow(estn,Rn)/(1+pow(estn,Rn))));

        double estnlimit=(e-erntwoprev)/(e0ntwoprev-erntwoprev);
        double sigstnlimit=bn*estnlimit+((1.0-bn)/pow((1+pow(estnlimit,Rntwoprev)),(1.0/Rntwoprev)))*estnlimit;

        double siglimit=sigrntwoprev+sigstnlimit*(sig0ntwoprev-sigrntwoprev);
        double Etlimit=((sig0ntwoprev-sigrntwoprev)/(e0ntwoprev-erntwoprev))*(bn+((1.0-bn)/pow((1+pow(estnlimit,Rntwoprev)),(1.0/Rntwoprev)))*(1.0-pow(estnlimit,Rntwoprev)/(1+pow(estnlimit,Rntwoprev))));

        double Rcontrol=Rntwoprev;
        double estcontrol=(ern-erntwoprev)/(e0ntwoprev-erntwoprev);
        double sigstcontrol=bn*estcontrol+((1-bn)/pow((1.0+pow(estcontrol,Rcontrol)),(1.0/Rcontrol)))*estcontrol;
        double sigcontrol=sigrntwoprev+sigstcontrol*(sig0ntwoprev-sigrntwoprev);

        if (sigrn < sigcontrol) {
          outn=1;
        } else {
          outn=0;
        }

        if (ern < erntwoprev && outn==0) {

          if (sig < siglimit) {

            sig=siglimit;
            Et=Etlimit;
            ern=erntwoprev;
            sigrn=sigrntwoprev;
            e0n=e0ntwoprev;
            sig0n=sig0ntwoprev;
            Rn=Rntwoprev;

          }

        }

        F = sig;
        stif = Et;

      } else {

        Rp=Rpold;

        double estp=(e-erp)/(e0p-erp);
        double sigstp=bp*estp+((1.0-bp)/pow((1+pow(estp,Rp)),(1.0/Rp)))*estp;

        double sig=sigrp+sigstp*(sig0p-sigrp);
        double Et=((sig0p-sigrp)/(e0p-erp))*(bp+((1.0-bp)/pow((1+pow(estp,Rp)),(1.0/Rp)))*(1.0-pow(estp,Rp)/(1+pow(estp,Rp))));

        double estplimit=(e-erptwoprev)/(e0ptwoprev-erptwoprev);
        double sigstplimit=bp*estplimit+((1.0-bp)/pow((1+pow(estplimit,Rptwoprev)),(1.0/Rptwoprev)))*estplimit;

        double siglimit=sigrptwoprev+sigstplimit*(sig0ptwoprev-sigrptwoprev);
        double Etlimit=((sig0ptwoprev-sigrptwoprev)/(e0ptwoprev-erptwoprev))*(bp+((1.0-bp)/pow((1+pow(estplimit,Rptwoprev)),(1.0/Rptwoprev)))*(1.0-pow(estplimit,Rptwoprev)/(1+pow(estplimit,Rptwoprev))));

        if (erp>erptwoprev && outp==0) {

          if (sig>siglimit) {

            sig=siglimit;
            Et=Etlimit;
            erp=erptwoprev;
            sigrp=sigrptwoprev;
            e0p=e0ptwoprev;
            sig0p=sig0ptwoprev;
            Rp=Rptwoprev;

          }

        }

        F = sig;
        stif = Et;

      }
    }

    if (incold == -1) {

      if (e > eold) {

        Rptwoprev=Rpold;
        erptwoprev=erpold;
        sigrptwoprev=sigrpold;
        e0ptwoprev=e0pold;
        sig0ptwoprev=sig0pold;

        erp=eold;
        sigrp=sigold;
        nloop=nloopold+1;
        double sigy = sigyieldp;

        if (erp < erpmaxmaxold) {
          erpmaxmax=erp;
        } else {
          erpmaxmax=erpmaxmaxold;
        }

        double sigstar=sigy*a5*(abs(erpmaxmax)/eyieldn-a6);

        if (abs(erpmaxmax) < eyieldn) {
          sigstar = 0.0;
        }

        if (sigstar < 0.0) {
          sigstar = 0.0;
        }

        sigy = sigy + sigstar;

        e0p = (sigy*(1.0-bp)+E0*erp-sigrp)/(E0*(1.0-bp));
        sig0p = sigrp+E0*(e0p-erp);

        double em;

        if (nloop==1) {
          em=e0p;
        } else if (nloop==2) {
          em=eyieldp;
        } else {
          em=ern;
        }

        double ksi = abs((em-e0p)/eyieldp);

        Rp = R0 - a1*ksi/(a2+ksi);

        if (Rp > Rpold) {
          Rp = Rpold;
        }

        double estp=(e-erp)/(e0p-erp);
        double sigstp=bp*estp+((1.0-bp)/pow((1+pow(estp,Rp)),(1.0/Rp)))*estp;

        double sig=sigrp+sigstp*(sig0p-sigrp);
        double Et=((sig0p-sigrp)/(e0p-erp))*(bp+((1.0-bp)/pow((1.0+pow(estp,Rp)),(1.0/Rp)))*(1.0-pow(estp,Rp)/(1.0+pow(estp,Rp))));

        double estplimit=(e-erptwoprev)/(e0ptwoprev-erptwoprev);
        double sigstplimit=bp*estplimit+((1.0-bp)/pow((1+pow(estplimit,Rptwoprev)),(1.0/Rptwoprev)))*estplimit;

        double siglimit=sigrptwoprev+sigstplimit*(sig0ptwoprev-sigrptwoprev);
        double Etlimit=((sig0ptwoprev-sigrptwoprev)/(e0ptwoprev-erptwoprev))*(bp+((1.0-bp)/pow((1+pow(estplimit,Rptwoprev)),(1.0/Rptwoprev)))*(1.0-pow(estplimit,Rptwoprev)/(1+pow(estplimit,Rptwoprev))));

        double Rcontrol=Rptwoprev;
        double estcontrol=(erp-erptwoprev)/(e0ptwoprev-erptwoprev);
        double sigstcontrol=bp*estcontrol+((1-bp)/pow((1.0+pow(estcontrol,Rcontrol)),(1.0/Rcontrol)))*estcontrol;
        double sigcontrol=sigrptwoprev+sigstcontrol*(sig0ptwoprev-sigrptwoprev);

        if (sigrp > sigcontrol) {
          outp=1;
        } else {
          outp=0;
        }

        if (erp > erptwoprev && outp == 0) {
          if (sig>siglimit){
            sig=siglimit;
            Et=Etlimit;
            erp=erptwoprev;
            sigrp=sigrptwoprev;
            e0p=e0ptwoprev;
            sig0p=sig0ptwoprev;
            Rp=Rptwoprev;
          }
        }

        F = sig;
        stif = Et;

      }

      else {

        Rn=Rnold;

        double estn=(e-ern)/(e0n-ern);
        double sigstn=bn*estn+((1.0-bn)/pow((1+pow(estn,Rn)),(1.0/Rn)))*estn;

        double sig=sigrn+sigstn*(sig0n-sigrn);
        double Et=((sig0n-sigrn)/(e0n-ern))*(bn+((1.0-bn)/pow((1.0+pow(estn,Rn)),(1.0/Rn)))*(1.0-pow(estn,Rn)/(1.0+pow(estn,Rn))));

        double estnlimit=(e-erntwoprev)/(e0ntwoprev-erntwoprev);
        double sigstnlimit=bn*estnlimit+((1.0-bn)/pow((1+pow(estnlimit,Rntwoprev)),(1.0/Rntwoprev)))*estnlimit;

        double siglimit=sigrntwoprev+sigstnlimit*(sig0ntwoprev-sigrntwoprev);
        double Etlimit=((sig0ntwoprev-sigrntwoprev)/(e0ntwoprev-erntwoprev))*(bn+((1.0-bn)/pow((1+pow(estnlimit,Rntwoprev)),(1.0/Rntwoprev)))*(1.0-pow(estnlimit,Rntwoprev)/(1+pow(estnlimit,Rntwoprev))));

        if (ern < erntwoprev && outn == 0) {

          if (sig < siglimit) {

            sig=siglimit;
            Et=Etlimit;
            ern=erntwoprev;
            sigrn=sigrntwoprev;
            e0n=e0ntwoprev;
            sig0n=sig0ntwoprev;
            Rn=Rntwoprev;

          }

        }

        F = sig;
        stif = Et;

      }

    }

  }

}

double SteelMPF::getStrain()
{
  return def;
}

double SteelMPF::getStress()
{
  return F;
}

double SteelMPF::getTangent()
{
  return stif;
}

int SteelMPF::commitState()
{

  // History variables
  incold = inc;

  Rptwoprevold = Rptwoprev;
  Rntwoprevold = Rntwoprev;

  outpold = outp;
  outnold = outn;

  erpold = erp;
  sigrpold = sigrp;

  ernold = ern;
  sigrnold = sigrn;

  erpmaxmaxold = erpmaxmax;
  ernmaxmaxold = ernmaxmax;

  e0pold = e0p;
  sig0pold = sig0p;

  e0nold = e0n;
  sig0nold = sig0n;

  erntwoprevold = erntwoprev;
  sigrntwoprevold = sigrntwoprev;
  e0ntwoprevold = e0ntwoprev;
  sig0ntwoprevold = sig0ntwoprev;

  erptwoprevold = erptwoprev;
  sigrptwoprevold = sigrptwoprev;
  e0ptwoprevold = e0ptwoprev;
  sig0ptwoprevold = sig0ptwoprev;

  Rpold = Rp;
  Rnold = Rn;

  nloopold = nloop;

  // State variables
  defold = def;
  Fold = F;
  stifold = stif;

  return 0;
}

int SteelMPF::revertToLastCommit()
{
  // Reset trial history variables to last committed state
  inc = incold;

  Rptwoprev = Rptwoprevold;
  Rntwoprev = Rntwoprevold;

  outp = outpold;
  outn = outnold;

  erp = erpold;
  sigrp = sigrpold;

  ern = ernold;
  sigrn = sigrnold;

  erpmaxmax = erpmaxmaxold;
  ernmaxmax = ernmaxmaxold;

  e0p = e0pold;
  sig0p = sig0pold;

  e0n = e0nold;
  sig0n = sig0nold;

  erntwoprev = erntwoprevold;
  sigrntwoprev = sigrntwoprevold;
  e0ntwoprev = e0ntwoprevold;
  sig0ntwoprev = sig0ntwoprevold;

  erptwoprev = erptwoprevold;
  sigrptwoprev = sigrptwoprevold;
  e0ptwoprev = e0ptwoprevold;
  sig0ptwoprev = sig0ptwoprevold;

  Rp = Rpold;
  Rn = Rnold;

  nloop = nloopold;

  // Reset trial state variables to last committed state
  def = defold;
  F = Fold;
  stif = stifold;

  return 0;
}

int SteelMPF::revertToStart()
{
  // TRIAL History variables
  inc = 0;

  Rptwoprev = 0.0;
  Rntwoprev = 0.0;

  outp = 0;
  outn = 0;

  erp = 0.0;
  sigrp = 0.0;

  ern = 0.0;
  sigrn = 0.0;

  erpmaxmax = 0.0;
  ernmaxmax = 0.0;

  e0p = 0.0;
  sig0p = 0.0;

  e0n = 0.0;
  sig0n = 0.0;

  erntwoprev = 0.0;
  sigrntwoprev = 0.0;
  e0ntwoprev = 0.0;
  sig0ntwoprev = 0.0;

  erptwoprev = 0.0;
  sigrptwoprev = 0.0;
  e0ptwoprev = 0.0;
  sig0ptwoprev = 0.0;

  Rp = R0;
  Rn = R0;

  nloop = 0;

  // CONVERGED History variables
  incold = 0;

  Rptwoprevold = 0.0;
  Rntwoprevold = 0.0;

  outpold = 0;
  outnold = 0;

  erpold = 0.0;
  sigrpold = 0.0;

  ernold = 0.0;
  sigrnold = 0.0;

  erpmaxmaxold = 0.0;
  ernmaxmaxold = 0.0;

  e0pold = 0.0;
  sig0pold = 0.0;

  e0nold = 0.0;
  sig0nold = 0.0;

  erntwoprevold = 0.0;
  sigrntwoprevold = 0.0;
  e0ntwoprevold = 0.0;
  sig0ntwoprevold = 0.0;

  erptwoprevold = 0.0;
  sigrptwoprevold = 0.0;
  e0ptwoprevold = 0.0;
  sig0ptwoprevold = 0.0;

  Rpold = R0;
  Rnold = R0;

  nloopold = 0;

  // TRIAL State variables
  def = 0.0;
  F = 0.0;
  stif = E0;

  // CONVERGED State variables
  defold = 0.0;
  Fold = 0.0;
  stifold = E0;

  eyieldp = sigyieldp/E0;
  eyieldn = sigyieldn/E0;

  return 0;
}

UniaxialMaterial* SteelMPF::getCopy()
{
  SteelMPF* theCopy = new SteelMPF(this->getTag(), sigyieldp, sigyieldn, E0, bp, bn, R0, aa1, a2, a3, a4, a5, a6);

  // CONVERGED History variables
  theCopy-> incold = incold;

  theCopy-> Rptwoprevold = Rptwoprevold;
  theCopy-> Rntwoprevold = Rntwoprevold;

  theCopy-> outpold = outpold;
  theCopy-> outnold = outnold;

  theCopy-> erpold = erpold;
  theCopy-> sigrpold = sigrpold;

  theCopy-> ernold = ernold;
  theCopy-> sigrnold = sigrnold;

  theCopy-> erpmaxmaxold = erpmaxmaxold;
  theCopy-> ernmaxmaxold = ernmaxmaxold;

  theCopy-> e0pold = e0pold;
  theCopy-> sig0pold = sig0pold;

  theCopy-> e0nold = e0nold;
  theCopy-> sig0nold = sig0nold;

  theCopy-> erntwoprevold = erntwoprevold;
  theCopy-> sigrntwoprevold = sigrntwoprevold;
  theCopy-> e0ntwoprevold = e0ntwoprevold;
  theCopy-> sig0ntwoprevold = sig0ntwoprevold;

  theCopy-> erptwoprevold = erptwoprevold;
  theCopy-> sigrptwoprevold = sigrptwoprevold;
  theCopy-> e0ptwoprevold = e0ptwoprevold;
  theCopy-> sig0ptwoprevold = sig0ptwoprevold;

  theCopy-> Rpold = Rpold;
  theCopy-> Rnold = Rnold;

  theCopy-> nloopold = nloopold;

  // TRIAL History variables
  theCopy-> inc = inc;

  theCopy-> Rptwoprev = Rptwoprev;
  theCopy-> Rntwoprev = Rntwoprev;

  theCopy-> outp = outp;
  theCopy-> outn = outn;

  theCopy-> erp = erp;
  theCopy-> sigrp = sigrp;

  theCopy-> ern = ern;
  theCopy-> sigrn = sigrn;

  theCopy-> erpmaxmax = erpmaxmax;
  theCopy-> ernmaxmax = ernmaxmax;

  theCopy-> e0p = e0p;
  theCopy-> sig0p = sig0p;

  theCopy-> e0n = e0n;
  theCopy-> sig0n = sig0n;

  theCopy-> erntwoprev = erntwoprev;
  theCopy-> sigrntwoprev = sigrntwoprev;
  theCopy-> e0ntwoprev = e0ntwoprev;
  theCopy-> sig0ntwoprev = sig0ntwoprev;

  theCopy-> erptwoprev = erptwoprev;
  theCopy-> sigrptwoprev = sigrptwoprev;
  theCopy-> e0ptwoprev = e0ptwoprev;
  theCopy-> sig0ptwoprev = sig0ptwoprev;

  theCopy-> Rp = Rp;
  theCopy-> Rn = Rn;

  theCopy-> nloop = nloop;

  // CONVERGED State variables
  theCopy->defold = defold;
  theCopy->Fold = Fold;
  theCopy->stifold = stifold;

  // TRIAL State variables
  theCopy->def = def;
  theCopy->F = F;
  theCopy->stif = stif;

  return theCopy;
}


void SteelMPF::Print (OPS_Stream& s, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
        s << "SteelMPF tag: " << this->getTag() << endln;
        s << "fyp = " << sigyieldp << "\n";
        s << "fyn = " << sigyieldn << "\n";
        s << " E0 = " << E0 << "\n";
        s << " bp = " << bp << "\n";
        s << " bn = " << bn << "\n";
        s << "  R = " << R0 << "\n";
        s << "cR1 = " << aa1 << "\n";
        s << "cR2 = " << a2 << "\n";
        s << " a1 = " << a3 << "\n";
        s << " a2 = " << a4 << "\n";
        s << " a3 = " << a5 << "\n";
        s << " a4 = " << a6 << "\n\n";
    }

    if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << OPS_PRINT_JSON_MATE_INDENT << "{";
        s << "\"name\": \"" << this->getTag() << "\", ";
        s << "\"type\": \"SteelMPF\", ";
        s << "\"E\": " << E0 << ", ";
        s << "\"fyp\": " << sigyieldp << ", ";
        s << "\"fyn\": " << sigyieldn << ", ";
        s << "\"bp\": " << bp << ", ";
        s << "\"bn\": " << bn << ", ";
        s << "\"R0\": " << R0 << ", ";
        s << "\"cR1\": " << aa1 << ", ";
        s << "\"cR2\": " << a2 << ", ";
        s << "\"a1\": " << a3 << ", ";
        s << "\"a2\": " << a4 << ", ";
        s << "\"a3\": " << a5 << ", ";
        s << "\"a4\": " << a6 << "}";
    }
}
