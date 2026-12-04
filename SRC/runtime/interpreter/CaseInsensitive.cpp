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
#include <string>
#include <algorithm>

namespace  Xara::Parse::Internal {

std::string 
toLower(const std::string & s)
{
  std::string copy = s;
  transform( copy.begin( ), copy.end( ), copy.begin( ), 
      [](unsigned char c) { return std::tolower(c); });
  return copy;
}

bool 
equalsIgnoreCase(const std::string & lhs, const std::string & rhs)
{
  return toLower(lhs) == toLower(rhs);
}

}
