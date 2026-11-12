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
// Description: NewtonLineSearch is a class which performs a Newton-Raphson 
// with line search solution algorithm in solving the equations as outline in
// Crissfields book [1].
//
#pragma once
#include <EquiSolnAlgo.h>
#include <LineSearch.h>
#include <Vector.h>

class NewtonLineSearch: public EquiSolnAlgo
{
  public:
    NewtonLineSearch(LineSearch *theLineSearch,
                     IncrementalIntegrator::TangentFlagType prediction_tangent,
                     IncrementalIntegrator::TangentFlagType correction_tangent);
    ~NewtonLineSearch();

    int solveCurrentStep();

    void Print(OPS_Stream &, int flag) const final;    
    
  private:
    LineSearch *theLineSearch;
    IncrementalIntegrator::TangentFlagType
      correction_tangent, 
      prediction_tangent;
    Vector Go, Gn, dX, dXs;
};
