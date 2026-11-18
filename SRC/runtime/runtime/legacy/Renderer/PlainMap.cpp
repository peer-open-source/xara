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
#include "PlainMap.h"

PlainMap::PlainMap()
{
}


float 
PlainMap::getRed(float value)
{
  return 0.0;
}
      

float 
PlainMap::getGreen(float value)
{
  return 0.0;
}

float 
PlainMap::getBlue(float value)
{
  return 0.0;
}

int
PlainMap::getRGB(float value, float &red, float &blue, float &green)
{
  red = this->getRed(value);
  green = this->getGreen(value);
  blue = this->getBlue(value);
  return 0;
}

int
PlainMap::startImage()
{
  return 0;
}
