#pragma once

#define ND_TAG_WrapperNDMaterial		9
#define ND_TAG_ElasticIsotropic			10
#define ND_TAG_ElasticIsotropicPlaneStrain2d	11
#define ND_TAG_ElasticIsotropicPlaneStress2d	12
#define ND_TAG_ElasticIsotropicAxiSymm          13
#define ND_TAG_ElasticIsotropicPlateFiber	14
#define ND_TAG_ElasticIsotropicBeamFiber	15
#define ND_TAG_ElasticIsotropicThreeDimensional 16
#define ND_TAG_ElasticCrossAnisotropic3D        17
#define ND_TAG_ElasticIsotropicBeamFiber2d	18
#define ND_TAG_CycLiqCP3D                       19
#define ND_TAG_CycLiqCPPlaneStrain              20
#define ND_TAG_PressureDependentElastic3D       22
#define ND_TAG_Damage2p 			23
#define ND_TAG_Damage2p3D 			24
#define ND_TAG_Damage2ppstress 			25
#define ND_TAG_SimplifiedJ2                     26
#define ND_TAG_CapPlasticity                    27
#define ND_TAG_PlaneStressUserMaterial          28
#define ND_TAG_PlateFromPlaneStressMaterial     29
#define ND_TAG_PlateRebarMaterial               30
#define ND_TAG_ElasticOrthotropic		  31
#define ND_TAG_ElasticOrthotropicPlaneStrain2d	  32
#define ND_TAG_ElasticOrthotropicPlaneStress2d	  33
#define ND_TAG_ElasticOrthotropicAxiSymm          34
#define ND_TAG_ElasticOrthotropicPlateFiber	      35
#define ND_TAG_ElasticOrthotropicBeamFiber	      36
#define ND_TAG_ElasticOrthotropicThreeDimensional 37
#define ND_TAG_ElasticOrthotropicBeamFiber2d	  38
#define ND_TAG_CycLiqCPSP3D                       39
#define ND_TAG_CycLiqCPSPPlaneStrain              40
#define ND_TAG_ConcreteS                          41
#define ND_TAG_MaterialCMM                        42
#define ND_TAG_FSAM                               43
#define ND_TAG_PlasticDamageConcrete3d            44
#define ND_TAG_PlaneStressLayeredMaterial         45
#define ND_TAG_PlaneStressRebarMaterial           46
#define ND_TAG_Faria1998PlaneStrain               48
#define ND_TAG_Faria1998PlaneStress               49
#define ND_TAG_Faria1998PlaneStress2d               50
#define ND_TAG_Faria1998                          51
#define ND_TAG_Faria1998ThreeDimensional               52
#define ND_TAG_CPlaneStress   53
#define ND_TAG_CPlaneStrain   54
#define ND_TAG_CPlaneStress2d   55
#define ND_TAG_CThreeDimensional   55
#define ND_TAG_StressDensityModel2D 56
#define ND_TAG_StressDensityModel3D 57
#define ND_TAG_UVCmultiaxial  58
#define ND_TAG_UVCplanestress 59
#define ND_TAG_LinearCap 60

#define ND_TAG_LowTension 65
#define ND_TAG_LowTensionPlaneStress 66
#define ND_TAG_ExponentialTS 67
#define ND_TAG_ExponentialTS2D 68
#define ND_TAG_ElasticTS    69
#define ND_TAG_ElasticTS2D  70
#define ND_TAG_BilinearTS   71
#define ND_TAG_BilinearTS2D 72

#define ND_TAG_FluidSolidPorousMaterial         100
#define ND_TAG_PressureDependMultiYield		    101
#define ND_TAG_PressureIndependMultiYield		102
#define ND_TAG_PressureDependMultiYield02		103
#define ND_TAG_ReinforcedConcretePlaneStress  104
#define ND_TAG_FAReinforcedConcretePlaneStress  105
#define ND_TAG_FAFourSteelRCPlaneStress  106
#define ND_TAG_RAFourSteelRCPlaneStress  107
#define ND_TAG_PrestressedConcretePlaneStress  108
#define ND_TAG_FAPrestressedConcretePlaneStress  109
#define ND_TAG_FAFourSteelPCPlaneStress  110
#define ND_TAG_RAFourSteelPCPlaneStress  111
#define ND_TAG_PressureDependMultiYield03		112


#define ND_TAG_FeapMaterial                   1000
#define ND_TAG_FeapMaterial01                 1001
#define ND_TAG_FeapMaterial02                 1002
#define ND_TAG_FeapMaterial03                 1003

#define ND_TAG_PlaneStressMaterial                            2'000
#define ND_TAG_PlateFiberMaterial                             2'001
#define ND_TAG_PlaneStrainMaterial                            2'003
#define ND_TAG_BeamFiberMaterial		                      2'002
#define ND_TAG_BeamFiberMaterial2d		                      2'004
#define ND_TAG_BeamFiberMaterial2dPS		                  2'005
#define ND_TAG_OrthotropicMaterial		                      2'006
#define ND_TAG_Series3DMaterial		                          2'007
#define ND_TAG_Parallel3DMaterial                             2'008
#define ND_TAG_PlaneStressSimplifiedJ2                        2'626

#define ND_TAG_CompressibleFluid		                      3'001
#define ND_TAG_GeneralizedPlasticity                          3'002
#define ND_TAG_J2Plasticity02                                 3'003
#define ND_TAG_J2PlaneStrain                                  3'005
#define ND_TAG_J2PlaneStress                                  3'006
#define ND_TAG_J2AxiSymm                                      3'007
#define ND_TAG_J2ThreeDimensional                             3'009
#define ND_TAG_J2PlateFiber		                              3'010
#define ND_TAG_J2BeamFiber		                              3'011

#define ND_TAG_PlasticDamageConcretePlaneStress               4'444


#define ND_TAG_ElasticIsotropicThermal	      7000
#define ND_TAG_ElasticIsotropic3DThermal      7001
#define ND_TAG_J2ThreeDimensionalThermal      7002
#define ND_TAG_DruckerPragerThermal	          7003
#define ND_TAG_DruckerPrager3DThermal         7004
#define ND_TAG_PlasticDamageConcrete3dThermal 7005
#define ND_TAG_PlateFiberMaterialThermal      7006
#define ND_TAG_PlateRebarMaterialThermal      7007
#define ND_TAG_PlateFromPlaneStressMaterialThermal            7'008

#define ND_TAG_InitStressNDMaterial                           7'009
#define ND_TAG_IncrementalElasticIsotropicThreeDimensional    7'010
//
#define ND_TAG_SAniSandMS                                     7'011
#define ND_TAG_SAniSandMSPlaneStrain                          7'012
#define ND_TAG_SAniSandMS3D                                   7'013
//
#define ND_TAG_ElasticPlaneStress                             7'014
#define ND_TAG_ElasticOrthotropicPlaneStress                  7'015
#define ND_TAG_VonPapaDamage                                  7'016
#define ND_TAG_ASDConcrete3DMaterial                          7'017
#define ND_TAG_OrthotropicRotatingAngleConcreteT2DMaterial01  7'018
#define ND_TAG_SmearedSteelDoubleLayerT2DMaterial01           7'019
#define ND_TAG_InitStrainNDMaterial                           7'020
#define ND_TAG_ConcreteMcftNonLinear5                         7'601
#define ND_TAG_ConcreteMcftNonLinear7                         7'602
//
#define ND_TAG_FiniteDeformationElastic3D	     8'002
#define ND_TAG_NeoHookeanCompressible3D	         8'003
#define ND_TAG_FDdecoupledElastic3D	             8'004
#define ND_TAG_FiniteDeformationEP3D	         8'005
//
#define ND_TAG_ASDPlasticMaterial                            10'000
#define ND_TAG_ASDPlasticMaterial3D                          10'000

#define ND_TAG_MultiaxialCyclicPlasticity                    10'031
#define ND_TAG_MultiaxialCyclicPlasticity3D                  10'032
#define ND_TAG_MultiaxialCyclicPlasticityAxiSymm             10'033
#define ND_TAG_MultiaxialCyclicPlasticityPlaneStrain         10'034

//
#define ND_TAG_ContactMaterial2D				14'001
#define ND_TAG_ContactMaterial3D				14'002
#define ND_TAG_DruckerPrager					14'003
#define ND_TAG_DruckerPragerThreeDimensional	14'004
#define ND_TAG_DruckerPragerTensionCutoff		14'005
#define ND_TAG_DruckerPrager3D	                14'006
#define ND_TAG_DruckerPragerPlaneStrain         14'007
#define ND_TAG_BoundingCamClay                  14'008
#define ND_TAG_BoundingCamClay3D                14'009
#define ND_TAG_BoundingCamClayPlaneStrain       14'010
#define ND_TAG_InitialStateAnalysisWrapper      14'011

#define ND_TAG_ManzariDafalias                  14'012
#define ND_TAG_ManzariDafalias3D                14'013
#define ND_TAG_ManzariDafaliasPlaneStrain       14'014
#define ND_TAG_ManzariDafaliasRO                14'015
#define ND_TAG_ManzariDafalias3DRO              14'016
#define ND_TAG_ManzariDafaliasPlaneStrainRO     14'017

#define ND_TAG_stressDensity                    14018
#define ND_TAG_PM4Sand                          14021
#define ND_TAG_PM4Silt                          14022
#define ND_TAG_J2CyclicBoundingSurface            14023
#define ND_TAG_J2CyclicBoundingSurface3D          14024
#define ND_TAG_J2CyclicBoundingSurfacePlaneStrain 14025

#define ND_TAG_J2PlateFibre		                  30'101
#define ND_TAG_MinMaxNDMaterial                   70'091
#define ND_TAG_J2BeamFiber2d                      91'625
#define ND_TAG_J2BeamFiber3d                      92'516

#define ND_TAG_ExternalNDMaterial 999'901

//
//
//
#define ND_TAG_NonlinearJ2          100'102
#define ND_TAG_GeneralizedJ2        100'103
#define ND_TAG_DruckerPlasticity02  -1
#define ND_TAG_J2BeamThread3d        92'516
#define ND_TAG_BorjaAmies3D         100'400
#define ND_TAG_PrevostMultiYield01 -1
#define ND_TAG_PrevostMultiYield02 -1
#define ND_TAG_PrevostMultiYield03 -1
#define ND_TAG_MisesMultiyield01   -1

#define ND_TAG_MultiYieldSurfaceClay   10'284'765
