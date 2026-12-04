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
#pragma once
#include "ColorMap.h"

class PlainMap: public ColorMap
{
public:
  PlainMap();
  float getRed(float value);
  float getGreen(float value);
  float getBlue(float value);
  int   getRGB(float value, float &red, float &green, float &blue);
  int   startImage();
};
