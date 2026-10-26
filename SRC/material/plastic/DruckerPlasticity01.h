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
// Written: Kathryn Petek, Peter Mackenzie-Helnwein, and Pedro Arduino
// Created: 12/04
//
// Description: This file contains the class definition for DruckerPlasticity01.
//
#pragma once
#include <assert.h>
#include <stdlib.h>

#include <ID.h>
#include <Matrix.h>
#include <NDMaterial.h>
#include <Vector.h>

class DruckerPlasticity01 : public NDMaterial {
public:
  // Full Constructor
  DruckerPlasticity01(int tag, double bulk, double shear, double s_y, double r,
                      double r_bar, double Kinfinity, double Kinit, double d1,
                      double d2, double H, double t, double massDen = 0.0,
                      double atm = 101.0);

  DruckerPlasticity01();
  ~DruckerPlasticity01();

  NDMaterial *getCopy() override;
  NDMaterial *getCopy(const char *type) override;
  const char *getType() const override { return "ThreeDimensional"; }

  int getOrder() const override { return 6; }

  const char *getClassType() const { return "DruckerPlasticity01"; }

  int setTrialStrain(const Vector &strain) override;
  int setTrialStrain(const Vector &strain, const Vector &rate);
  const Vector &getStrain() override;
  const Vector &getStress() override;
  const Matrix &getTangent() override;
  const Matrix &getInitialTangent() override;

  int commitState() override;
  int revertToLastCommit() override;
  int revertToStart() override;

  Response *setResponse(const char **argv, int argc,
                        OPS_Stream &output) override;
  int getResponse(int responseID, Information &matInformation) override;

  void Print(OPS_Stream &s, int flag) override;
  int setParameter(const char **argv, int argc, Parameter &param);
  int updateParameter(int responseID, Information &eleInformation);

  double getRho() override { return massDen; }

protected:
  // material parameters
  double mKref;    // reference Bulk Modulus
  double mGref;    // reference Shear Modulus
  double mPatm;    // reference stress first invariant (pressure)
  double mK;       // bulk modulus
  double mG;       // shear modulus
  double msigma_y; // yield strength
  double mrho;     // volumetric term
  double mrho_bar; // nonassociative flow term
  double mKinf;    // nonlinear isotropic hardening term
  double mKo;      // nonlinear isotropic hardening term
  double mdelta1;  // exponential hardening term for drucker prager surface
  double mdelta2;  // exponential hardening term for tension cutoff surface
  double mHard;    // hardening constant
  double mtheta;   // hardening constant
  double mTo;      // initial tension cutoff strength

  double massDen;

  // internal variables
  Vector mEpsilon;
  Vector mEpsilon_n_p;  // plastic strain vector at step n, trail e_p
  Vector mEpsilon_n1_p; // plastic strain vector at step n+1
  Vector mSigma;

  Vector mBeta_n;  // backstress at step n, beta_np1_trial = beta_n
  Vector mBeta_n1; // backstress at step n+1

  double mHprime; // derivative of linear kinematic hardening term

  double mAlpha1_n;  // alpha1_n
  double mAlpha1_n1; // alpha1_n+1
  double mAlpha2_n;  // alpha2_n
  double mAlpha2_n1; // alpha2_n+1

  int mElastFlag; // Flag to determine elastic behavior
  int mFlag;

  Matrix mCe;    // elastic tangent stiffness matrix
  Matrix mCep;   // elastoplastic tangent stiffness matrix
  Vector mI1;    // 2nd Order Identity Tensor
  Matrix mIIvol; // IIvol = I1 tensor I1
  Matrix mIIdev; // 4th Order Deviatoric Tensor

  Vector mState; // state vector for output

  // functions
  void initialize();        // initializes variables
  int updateElasticParam(); // updated Elastic Parameters based on mean stress

  // plasticity integration routine
  int plastic_integrator();

  double Kiso(double alpha1) const;      // isotropic hardening function
  double Kisoprime(double alpha1) const; //
  double T(double alpha2) const;
  double deltaH(double dGamma) const;

  Vector getState() const; // fills vector of state variables for output

  // parameters
  static const double one3;
  static const double two3;
  static const double root23;
};
