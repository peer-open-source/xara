#===----------------------------------------------------------------------===//
#
#                                   xara
#                              https://xara.so
#
#===----------------------------------------------------------------------===//
#
# Copyright (c) 2026, OpenSees/Xara Developers
# All rights reserved.  No warranty, explicit or implicit, is provided.
#
# This source code is licensed under the BSD 2-Clause License.
# See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
#
#===----------------------------------------------------------------------===//

target_sources(OPS_Material 
  PRIVATE
    J2Plasticity.cpp
    J2ThreeDimensional.cpp
    J2AxiSymm.cpp
    J2BeamFiber2d.cpp
    J2BeamFiber3d.cpp
    J2BeamThread3d.cpp
    J2PlateFiber.cpp
    J2PlateFibre.cpp
    UVCmultiaxial.cpp
    UVCplanestress.cpp
    SimplifiedJ2.cpp
    NonlinearJ2.cpp
    DruckerPlasticity01.cpp
    DruckerPlasticity02.cpp
    CamClayPlastic.cpp
  PUBLIC
    J2Plasticity.h
    SimplifiedJ2.h
    J2BeamFiber2d.h
    J2BeamFiber3d.h
    DruckerPlasticity01.h
)

target_include_directories(OPS_Material PUBLIC ${CMAKE_CURRENT_LIST_DIR})

if (EXISTS "${CMAKE_CURRENT_LIST_DIR}/GeneralizedJ2.cpp")
  target_sources(OPS_Material
    PRIVATE
      GeneralizedJ2.cpp
    PUBLIC
      GeneralizedJ2.h
  )
  target_compile_definitions(XaraCmds_Modeling PRIVATE XARA_HAVE_GENERALIZEDJ2)
endif()
