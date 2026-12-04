//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, Claudio M. Perez
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
//
// Author: cmp
//
#pragma once
#include <cmath>
#include <limits>

namespace Xara
{
namespace Constants
{
  inline constexpr double        inf = std::numeric_limits<double>::infinity();
  inline const double            nan = std::nan("1");


  inline constexpr double          e = 2.718281828459045235360287471352662498L;
  inline constexpr double      log2e = 1.442695040888963407359924681001892137L;
  inline constexpr double        ln2 = 0.693147180559945309417232121458176568L;

  inline constexpr double         pi = 3.141592653589793238462643383279502884L;
  inline constexpr double     inv_pi = 0.318309886183790671537767526745028724L;

  inline constexpr double      sqrt3 = 1.732050807568877293527446341505872367L;
  inline constexpr double  inv_sqrt3 = 0.577350269189625764509148780501957456L;

  inline constexpr double      sqrt2 = 1.414213562373095048801688724209698079L;
}
}
