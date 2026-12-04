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

target_sources(OPS_Material
  PRIVATE
    FrameFiberSection3d.cpp
    FrameSolidSection3d.cpp
    FrameTraceSection3d.cpp
    MultiaxialFiberSection.cpp
    ElasticLinearFrameSection3d.cpp
  PUBLIC
    FrameFiberSection3d.h
    ElasticLinearFrameSection3d.h
)

target_include_directories(OPS_Material PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})
