#===----------------------------------------------------------------------===//
#
#                                   xara
#                              https://xara.so
#
#===----------------------------------------------------------------------===//
#
# Copyright (c) 2025, OpenSees/Xara Developers
# All rights reserved.  No warranty, explicit or implicit, is provided.
#
# This source code is licensed under the BSD 2-Clause License.
# See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
#
#===----------------------------------------------------------------------===//

target_sources(OPS_Matrix
  PRIVATE
    shp3d.cpp
    shp3dv.cpp
    nurbs.cpp
  PUBLIC
    cbdi.h
    shp3d.h
    shp3dv.h
    nurbs.h
)

target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_include_directories(OPS_Matrix PUBLIC ${CMAKE_CURRENT_LIST_DIR})
