set(WCSPH_HEADER_FILES
	Pressure/WCSPH/SimulationDataWCSPH.h
	Pressure/WCSPH/TimeStepWCSPH.h
	)
	
set(WCSPH_SOURCE_FILES
	Pressure/WCSPH/SimulationDataWCSPH.cpp
	Pressure/WCSPH/TimeStepWCSPH.cpp
	)		
	
set(PCISPH_HEADER_FILES
	Pressure/PCISPH/SimulationDataPCISPH.h
	Pressure/PCISPH/TimeStepPCISPH.h
	)
	
set(PCISPH_SOURCE_FILES
	Pressure/PCISPH/SimulationDataPCISPH.cpp
	Pressure/PCISPH/TimeStepPCISPH.cpp
	)

set(PBF_HEADER_FILES
	Pressure/PBF/SimulationDataPBF.h
	Pressure/PBF/TimeStepPBF.h
	Pressure/PBF/TimeIntegration.h
	)
	
set(PBF_SOURCE_FILES
	Pressure/PBF/SimulationDataPBF.cpp
	Pressure/PBF/TimeStepPBF.cpp
	Pressure/PBF/TimeIntegration.cpp
	)	
	
set(IISPH_HEADER_FILES
	Pressure/IISPH/SimulationDataIISPH.h
	Pressure/IISPH/TimeStepIISPH.h
	)
	
set(IISPH_SOURCE_FILES
	Pressure/IISPH/SimulationDataIISPH.cpp
	Pressure/IISPH/TimeStepIISPH.cpp
	)		
	
set(DFSPH_HEADER_FILES
	Pressure/DFSPH/SimulationDataDFSPH.h
	Pressure/DFSPH/TimeStepDFSPH.h
	)
	
set(DFSPH_SOURCE_FILES
	Pressure/DFSPH/SimulationDataDFSPH.cpp
	Pressure/DFSPH/TimeStepDFSPH.cpp
	)	
	
set(PF_HEADER_FILES
	Pressure/PF/SimulationDataPF.h
	Pressure/PF/TimeStepPF.h
	)
	
set(PF_SOURCE_FILES
	Pressure/PF/SimulationDataPF.cpp
	Pressure/PF/TimeStepPF.cpp
	)
	
set(ICSPH_HEADER_FILES
	Pressure/ICSPH/SimulationDataICSPH.h
	Pressure/ICSPH/TimeStepICSPH.h
	)
	
set(ICSPH_SOURCE_FILES
	Pressure/ICSPH/SimulationDataICSPH.cpp
	Pressure/ICSPH/TimeStepICSPH.cpp
	)	
	
set(SURFACETENSION_HEADER_FILES
	SurfaceTension/SurfaceTension_Becker2007.h
	SurfaceTension/SurfaceTension_Akinci2013.h
	SurfaceTension/SurfaceTension_He2014.h
	SurfaceTension/SurfaceTension_Jeske2023.h
	)
	
set(SURFACETENSION_SOURCE_FILES
	SurfaceTension/SurfaceTension_Becker2007.cpp
	SurfaceTension/SurfaceTension_Akinci2013.cpp
	SurfaceTension/SurfaceTension_He2014.cpp
	SurfaceTension/SurfaceTension_Jeske2023.cpp
	)	

set(VISCOSITY_HEADER_FILES
	Viscosity/Viscosity_Standard.h
	Viscosity/Viscosity_Bender2017.h
	Viscosity/Viscosity_Peer2015.h
	Viscosity/Viscosity_Peer2016.h
	Viscosity/Viscosity_Takahashi2015.h
	Viscosity/Viscosity_Weiler2018.h
	)
	
set(VISCOSITY_SOURCE_FILES
	Viscosity/Viscosity_Standard.cpp
	Viscosity/Viscosity_Bender2017.cpp
	Viscosity/Viscosity_Peer2015.cpp
	Viscosity/Viscosity_Peer2016.cpp
	Viscosity/Viscosity_Takahashi2015.cpp
	Viscosity/Viscosity_Weiler2018.cpp
	)	
	
set(VORTICITY_HEADER_FILES
	Vorticity/MicropolarModel_Bender2017.h
	Vorticity/VorticityConfinement.h
	Vorticity/VorticityRefinement_Liu2021.h
	)
	
set(VORTICITY_SOURCE_FILES
	Vorticity/MicropolarModel_Bender2017.cpp
	Vorticity/VorticityConfinement.cpp
	Vorticity/VorticityRefinement_Liu2021.cpp
	)	

set(DRAG_HEADER_FILES
	Drag/DragForce_Gissler2017.h
	Drag/DragForce_Macklin2014.h
	)
	
set(DRAG_SOURCE_FILES
	Drag/DragForce_Gissler2017.cpp
	Drag/DragForce_Macklin2014.cpp
	)	
	
set(ELASTICITY_HEADER_FILES
	Elasticity/Elasticity_Becker2009.h	
	Elasticity/Elasticity_Peer2018.h
	Elasticity/Elasticity_Kugelstadt2021.h
	)
	
set(ELASTICITY_SOURCE_FILES
	Elasticity/Elasticity_Becker2009.cpp
	Elasticity/Elasticity_Peer2018.cpp
	Elasticity/Elasticity_Kugelstadt2021.cpp
	)
	
set(UTILS_HEADER_FILES
	Utilities/AVX_math.h
	Utilities/CholeskyAVXSolver.h	
	Utilities/DebugTools.h
	Utilities/MathFunctions.h
	Utilities/GaussQuadrature.h
	Utilities/MatrixFreeSolver.h
	Utilities/MeshImport.h
	Utilities/SurfaceSampling.h
	Utilities/PoissonDiskSampling.h
	Utilities/RegularTriangleSampling.h
	Utilities/RegularSampling2D.h
	Utilities/SceneLoader.h
	Utilities/SceneParameterObjects.h
	Utilities/SceneWriter.h
	Utilities/VolumeSampling.h
	Utilities/SDFFunctions.h
	Utilities/SimpleQuadrature.h
	Utilities/WindingNumbers.h
	)
	
set(UTILS_SOURCE_FILES
	Utilities/CholeskyAVXSolver.cpp
	Utilities/DebugTools.cpp
	Utilities/MathFunctions.cpp
	Utilities/GaussQuadrature.cpp
	Utilities/MeshImport.cpp
	Utilities/PoissonDiskSampling.cpp
	Utilities/RegularTriangleSampling.cpp
	Utilities/RegularSampling2D.cpp
	Utilities/SceneLoader.cpp
	Utilities/SceneParameterObjects.cpp
	Utilities/SceneWriter.cpp
	Utilities/VolumeSampling.cpp
	Utilities/SDFFunctions.cpp
	Utilities/SimpleQuadrature.cpp
	Utilities/WindingNumbers.cpp
	)	
	
set(SPLISHSPLASH_HEADER_FILES
	Common.h
	NeighborhoodSearch.h
	AnimationField.h
	AnimationFieldSystem.h
	BoundaryModel.h
	BoundaryModel_Akinci2012.h
	BoundaryModel_Bender2019.h
	BoundaryModel_Koschier2017.h
	Emitter.h
	EmitterSystem.h
	FluidModel.h
	RigidBodyObject.h
	SPHKernels.h
	StaticRigidBody.h
	Simulation.h
	TimeManager.h	
	TimeStep.h
	TriangleMesh.h
	NonPressureForceBase.h
	XSPH.h
	)	
	
set(SPLISHSPLASH_SOURCE_FILES
	AnimationField.cpp
	AnimationFieldSystem.cpp
	BoundaryModel.cpp
	BoundaryModel_Akinci2012.cpp
	BoundaryModel_Bender2019.cpp
	BoundaryModel_Koschier2017.cpp
	Emitter.cpp
	EmitterSystem.cpp
	FluidModel.cpp
	NonPressureForceRegistration.cpp
	SPHKernels.cpp
	Simulation.cpp
	TimeManager.cpp
	TimeStep.cpp
	TriangleMesh.cpp
	NonPressureForceBase.cpp
	XSPH.cpp
	)	
	
if (USE_THIRD_PARTY_METHODS)
	list(APPEND SURFACETENSION_HEADER_FILES 
		SurfaceTension/SurfaceTension_ZorillaRitter2020_haltonVec323.h
		SurfaceTension/SurfaceTension_ZorillaRitter2020.h
	)
	
	list(APPEND SURFACETENSION_SOURCE_FILES
		SurfaceTension/SurfaceTension_ZorillaRitter2020.cpp
	)

	list(APPEND ELASTICITY_HEADER_FILES 
		Elasticity/Elasticity_Kee2023.h
	)

	list(APPEND ELASTICITY_SOURCE_FILES 
		Elasticity/Elasticity_Kee2023.cpp
	)

	list(APPEND UTILS_HEADER_FILES 
		Utilities/TubeMapDensity.h
	)

	list(APPEND UTILS_SOURCE_FILES 
		Utilities/TubeMapDensity.cpp
	)
	
	list(APPEND SPLISHSPLASH_HEADER_FILES
		BoundaryModel_NoginaSellan2026.h
	)
	
endif()
	
add_library(SPlisHSPlasH
	${SPLISHSPLASH_HEADER_FILES}
	${SPLISHSPLASH_SOURCE_FILES}
	
	${WCSPH_HEADER_FILES}
	${WCSPH_SOURCE_FILES}
	
	${PCISPH_HEADER_FILES}
	${PCISPH_SOURCE_FILES}
	
	${PBF_HEADER_FILES}
	${PBF_SOURCE_FILES}
	
	${IISPH_HEADER_FILES}
	${IISPH_SOURCE_FILES}
	
	${DFSPH_HEADER_FILES}
	${DFSPH_SOURCE_FILES}
	
	${PF_HEADER_FILES}
	${PF_SOURCE_FILES}
	
	${ICSPH_HEADER_FILES}
	${ICSPH_SOURCE_FILES}
	
	${VISCOSITY_HEADER_FILES}
	${VISCOSITY_SOURCE_FILES}
	
	${SURFACETENSION_HEADER_FILES}
	${SURFACETENSION_SOURCE_FILES}
	
	${VORTICITY_HEADER_FILES}
	${VORTICITY_SOURCE_FILES}
	
	${DRAG_HEADER_FILES}
	${DRAG_SOURCE_FILES}

	${ELASTICITY_HEADER_FILES}
	${ELASTICITY_SOURCE_FILES}

	${UTILS_HEADER_FILES}
	${UTILS_SOURCE_FILES}
)

add_dependencies(SPlisHSPlasH
	Utilities
	tinyexpr
	MD5
	Ext_NeighborhoodSearch
	Ext_GenericParameters
	Ext_Discregrid
)

target_include_directories(SPlisHSPlasH PUBLIC
	${EIGEN3_INCLUDE_DIR}
	${NEIGHBORHOOD_SEARCH_INCLUDE_DIR}
	${GENERICPARAMETERS_INCLUDE_DIR}
	${DISCREGRID_INCLUDE_DIR}
)

target_link_libraries(SPlisHSPlasH
	PUBLIC Utilities tinyexpr
	INTERFACE
	${NEIGHBORHOOD_SEARCH_LIBRARIES}
	${DISCREGRID_LIBRARIES}
)

source_group("Header Files\\Pressure\\WCSPH" FILES ${WCSPH_HEADER_FILES})
source_group("Source Files\\Pressure\\WCSPH" FILES ${WCSPH_SOURCE_FILES})
source_group("Header Files\\Pressure\\PCISPH" FILES ${PCISPH_HEADER_FILES})
source_group("Source Files\\Pressure\\PCISPH" FILES ${PCISPH_SOURCE_FILES})
source_group("Header Files\\Pressure\\PBF" FILES ${PBF_HEADER_FILES})
source_group("Source Files\\Pressure\\PBF" FILES ${PBF_SOURCE_FILES})
source_group("Header Files\\Pressure\\IISPH" FILES ${IISPH_HEADER_FILES})
source_group("Source Files\\Pressure\\IISPH" FILES ${IISPH_SOURCE_FILES})
source_group("Header Files\\Pressure\\DFSPH" FILES ${DFSPH_HEADER_FILES})
source_group("Source Files\\Pressure\\DFSPH" FILES ${DFSPH_SOURCE_FILES})
source_group("Header Files\\Pressure\\PF" FILES ${PF_HEADER_FILES})
source_group("Source Files\\Pressure\\PF" FILES ${PF_SOURCE_FILES})
source_group("Header Files\\Pressure\\ICSPH" FILES ${ICSPH_HEADER_FILES})
source_group("Source Files\\Pressure\\ICSPH" FILES ${ICSPH_SOURCE_FILES})
source_group("Header Files\\Viscosity" FILES ${VISCOSITY_HEADER_FILES})
source_group("Source Files\\Viscosity" FILES ${VISCOSITY_SOURCE_FILES})
source_group("Header Files\\SurfaceTension" FILES ${SURFACETENSION_HEADER_FILES})
source_group("Source Files\\SurfaceTension" FILES ${SURFACETENSION_SOURCE_FILES})
source_group("Header Files\\Vorticity" FILES ${VORTICITY_HEADER_FILES})
source_group("Source Files\\Vorticity" FILES ${VORTICITY_SOURCE_FILES})
source_group("Header Files\\Drag" FILES ${DRAG_HEADER_FILES})
source_group("Source Files\\Drag" FILES ${DRAG_SOURCE_FILES})
source_group("Header Files\\Elasticity" FILES ${ELASTICITY_HEADER_FILES})
source_group("Source Files\\Elasticity" FILES ${ELASTICITY_SOURCE_FILES})
source_group("Header Files\\Utils" FILES ${UTILS_HEADER_FILES})
source_group("Source Files\\Utils" FILES ${UTILS_SOURCE_FILES})

