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
                                                                       
// Written: UW Computational Geomechanics Group
//          Pedro Arduino (*), ALborz Ghofrani(*)
//			(*)  University of Washington
//          March 2020
//
// Description: This file contains the class definition for BorjaAmies3D.
//
#pragma once
#include "BorjaAmies.h"

class BorjaAmies3D : public BorjaAmies
{
public:
  BorjaAmies3D(int tag,
              double G, 
              double K, 
              double su, 
              double rho,
              double h,
              double m,
              double chi, 
              double beta);

  ~BorjaAmies3D();

  NDMaterial *getCopy() override;
  const char *getType() const override;
  int getOrder() const override { return 6; }

  int setTrialStrain(const Vector &);

  // Unused trialStrain functions
  int setTrialStrain(const Vector &v, const Vector &r);

  const Vector& getStrain() override;
  const Vector& getStress() override;
  // const Vector& getStressToRecord();

  const Matrix& getTangent();
  const Matrix& getInitialTangent();

  Response *setResponse (const char **argv, int argc, OPS_Stream &);
  int getResponse (int responseID, Information &);

private:
};
