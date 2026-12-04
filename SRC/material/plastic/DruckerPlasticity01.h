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
#include <Matrix.h>
#include <MatrixND.h>
#include <NDMaterial.h>
#include <Vector.h>
#include <VectorND.h>


class DruckerPlasticity01 : public NDMaterial {
public:
  // Full Constructor
  DruckerPlasticity01(int tag, 
                      double bulk,
                      double shear,
                      double s_y,
                      double r,
                      double r_bar,
                      double Kinfinity,
                      double Kinit,
                      double d1,
                      double d2,
                      double H,
                      double t,
                      double massDen,
                      double atm = 101.0);

  ~DruckerPlasticity01();

  const char *getClassType() const { return "DruckerPlasticity01"; }
  const char *getType() const override { return "ThreeDimensional"; }
  int getOrder() const override { return 6; }
  NDMaterial *getCopy() override;
  NDMaterial *getCopy(const char *type) override;

  int setTrialStrain(const Vector &strain) override;
  int setTrialStrain(const Vector &strain, const Vector &rate);
  const Vector &getStrain() override;
  const Vector &getStress() override;
  const Matrix &getTangent() override;
  const Matrix &getInitialTangent() override;

  int commitState() override;
  int revertToLastCommit() override;
  int revertToStart() override;

  Response *setResponse(const char **argv, int argc, OPS_Stream &output) override;
  int getResponse(int responseID, Information &matInformation) override;

  void Print(OPS_Stream &s, int flag) override;
  int setParameter(const char **argv, int argc, Parameter &);
  int updateParameter(int responseID, Information &);

  double getRho() override { return m_data.density; }

protected:
  // material parameters
  struct MatData {
    // double G;       // shear modulus
    // double K;       // bulk modulus
    double density; // density
    //
    double alpha;   // volumetric yield term
    double alpha_p; // nonassociative flow term
  } m_data;
  double mKref;    // reference Bulk Modulus
  double mGref;    // reference Shear Modulus
  double mPatm;    // reference stress first invariant (pressure)
  double msigma_y; // yield strength
  double mKinf;    // nonlinear isotropic hardening term
  double mKo;      // nonlinear isotropic hardening term
  double mdelta1;  // exponential hardening term for drucker prager surface
  double mdelta2;  // exponential hardening term for tension cutoff surface
  double mHard;    // hardening constant
  double mtheta;   // hardening constant
  double mTo;      // initial tension cutoff strength
  double mK;       // bulk modulus
  double mG;       // shear modulus

  // internal variables
  OpenSees::VectorND<6> mEpsilon{};
  OpenSees::VectorND<6> mSigma{};
  double mHprime; // derivative of linear kinematic hardening term
  OpenSees::VectorND<6> mEpsilon_n_p{};  // plastic strain vector at step n, trail e_p
  OpenSees::VectorND<6> mEpsilon_n1_p{}; // plastic strain vector at step n+1

  OpenSees::VectorND<6> mBeta_n{};  // backstress at step n, beta_np1_trial = beta_n
  OpenSees::VectorND<6> mBeta_n1{}; // backstress at step n+1

  // TODO: rename this to something more consistent with our other materials.
  double mAlpha1_n;  // alpha1_n
  double mAlpha1_n1; // alpha1_n+1
  double mAlpha2_n;  // alpha2_n
  double mAlpha2_n1; // alpha2_n+1

  int mElastFlag; // Flag to determine elastic behavior
  int mFlag;

  OpenSees::MatrixND<6,6> mCe{};  // elastic tangent stiffness matrix
  OpenSees::MatrixND<6,6> mCep{}; // elastoplastic tangent stiffness matrix
  OpenSees::VectorND<5> mState{};  // state vector for output

  // functions
  void initialize();        // initializes variables
  int updateElasticParam(); // updated Elastic Parameters based on mean stress

  // plasticity integration routine
  int plastic_integrator();
  // isotropic hardening
  double Kiso(double alpha1) const;
  double Kisoprime(double alpha1) const;
  // Tension cutoff
  double T(double alpha2) const;
  double deltaH(double dGamma) const;
  const Vector &getState() const; // fills vector of state variables for output

  // parameters
  static constexpr double one3 = 1.0/3.0;
  static constexpr double two3 = 2.0/3.0;
  static const double root23;

private:
  Matrix retInitialTangent;
  Matrix retTangent;
  Vector retStress;
  Vector retStrain;
  Vector retState;
};
