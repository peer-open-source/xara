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
#pragma once



enum class MaterialParameters: int {
  Density         = 1<<0, // rho
  YoungModulus    = 1<<1, // E
  PoissonRatio    = 1<<2, // nu
  ShearModulus    = 1<<3, // G
  BulkModulus     = 1<<4, // K
  //
  YieldStress     = 1<<10, // Fy
  HardenLinearIso = 1<<11,
  HardenLinearKin = 1<<12,
};

#if 0
#include <cstring>

inline static 
int
MatchMaterialParameter(const char* name)
{
  if ((std::strcmp(name,"E") == 0) || 
       std::strcmp(name, "YoungModulus") == 0) {
    return (int)MaterialParameters::YoungModulus;
  }
  else if (std::strcmp(name, "nu") == 0 || 
           std::strcmp(name, "PoissonRatio") == 0 ||
           std::strcmp(name, "v") == 0) {
    return (int)MaterialParameters::PoissonRatio;
  }
  else if (std::strcmp(name,"rho") == 0) {
    return (int)MaterialParameters::Density;
  }

  return -1;
}
#endif 
