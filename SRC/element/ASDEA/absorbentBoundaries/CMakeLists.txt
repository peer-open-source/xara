#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

target_sources(OPS_Element
  PRIVATE
    ASDAbsorbingBoundary2D.cpp
    ASDAbsorbingBoundary3D.cpp
    LysmerTriangle.cpp
    FSIFluidBoundaryElement2D.cpp
    FSIFluidElement2D.cpp
    FSIInterfaceElement2D.cpp
  PUBLIC
    ASDAbsorbingBoundary2D.h
    ASDAbsorbingBoundary3D.h
    LysmerTriangle.h
    FSIFluidBoundaryElement2D.h
    FSIFluidElement2D.h
    FSIInterfaceElement2D.h
)

target_sources(XaraCmds_Modeling PRIVATE 
  commands.cpp
)
target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})

