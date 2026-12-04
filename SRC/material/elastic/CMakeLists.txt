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
    ElasticIsotropicPlaneStrain2D.cpp
    ElasticIsotropicThreeDimensional.cpp
    ElasticIsotropicPlaneStress2D.cpp
    ElasticIsotropicBeamFiber2d.cpp
    ElasticIsotropicBeamFiber.cpp
    ElasticIsotropicBeamThread.cpp
    ElasticIsotropicAxiSymm.cpp
    ElasticIsotropicMaterial.cpp
    ElasticIsotropicPlateFiber.cpp
    ElasticIsotropic3DThermal.cpp
    ElasticIsotropicMaterialThermal.cpp
    # Orthotropic
    ElasticOrthotropicMaterial.cpp
    ElasticOrthotropicPlaneStress.cpp
    ElasticOrthotropicThreeDimensional.cpp
    # 
    PressureDependentElastic3D.cpp

  PUBLIC
    ElasticIsotropicPlaneStrain2D.h
    ElasticIsotropicPlaneStress2D.h
    ElasticIsotropicBeamFiber2d.h
    ElasticIsotropicBeamFiber.h
)

target_include_directories(OPS_Material
  PUBLIC
    ${CMAKE_CURRENT_LIST_DIR}
)
