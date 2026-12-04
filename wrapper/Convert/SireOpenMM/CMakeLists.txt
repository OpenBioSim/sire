###########################################
#
# CMake file for Python wrapper:_SireOpenMM
#
###########################################

if (${SIRE_USE_OPENMM})
  # look for OpenMM in the system
  set(OpenMM_ROOT_DIR "${ANACONDA_BASE}")
  set(OPENMM_ROOT_DIR "${ANACONDA_BASE}")
  FIND_PACKAGE( OpenMM )

  if ( ${OpenMM_FOUND} )
    message ( STATUS "Adding in OpenMM support to SireConvert using OpenMM ${OpenMM_ROOT_DIR}" )
    message ( STATUS "${OpenMM_LIBRARIES} | ${OpenMM_INCLUDE_DIR}" )

    # Third Party dependencies of this module
    include_directories( ${BOOST_INCLUDE_DIR}
                         ${PYTHON_INCLUDE_DIR}
                         ${OpenMM_INCLUDE_DIR} )
    add_definitions("-DSIRE_USE_OPENMM")
    add_definitions("-DQT_NO_SIGNALS_SLOTS_KEYWORDS")

    # Sire include paths
    include_directories( BEFORE ${SIRE_INCLUDE_DIR} )

    # Other python wrapping directories
    include_directories(${CMAKE_SOURCE_DIR})

    # We're only building against OpenMM 8.1+, so include CustomCPPForce support.
    add_definitions("-DSIRE_USE_CUSTOMCPPFORCE")

    # CustomVolumeForce was introduced in OpenMM 8.3. Guard its use so that
    # older versions can still build (LJ dispersion correction will be unavailable).
    if(EXISTS "${OpenMM_INCLUDE_DIR}/openmm/CustomVolumeForce.h")
        message(STATUS "OpenMM CustomVolumeForce found - LJ dispersion correction support enabled")
        add_definitions("-DSIRE_USE_CUSTOMVOLUMEFORCE")
    else()
        message(STATUS "OpenMM CustomVolumeForce not found (requires OpenMM >= 8.3) - LJ dispersion correction support disabled")
    endif()

    # Optional NVIDIA cuPotential support. SIRE_CUPOTENTIAL_DIR is the plugins/openmm
    # directory of a cuPotential source tree in which the plugin has been built.
    # Clear cached results, so reconfiguring without SIRE_CUPOTENTIAL_DIR disables support.
    unset(CUPOTENTIAL_INCLUDE_DIR CACHE)
    unset(CUPOTENTIAL_LIBRARY CACHE)
    if (DEFINED ENV{SIRE_CUPOTENTIAL_DIR})
        set(CUPOTENTIAL_DIR "$ENV{SIRE_CUPOTENTIAL_DIR}")
        find_path(CUPOTENTIAL_INCLUDE_DIR nvopenmm/NonbondedForce.h
                  PATHS "${CUPOTENTIAL_DIR}/cpp/openmmapi/include" NO_DEFAULT_PATH)
        find_library(CUPOTENTIAL_LIBRARY OpenMMNvidia
                     PATHS "${CUPOTENTIAL_DIR}/build/cpp" "${CUPOTENTIAL_DIR}/python/nv_openmm_plugin/lib"
                     NO_DEFAULT_PATH)
        if (CUPOTENTIAL_INCLUDE_DIR AND CUPOTENTIAL_LIBRARY)
            message(STATUS "cuPotential support enabled: ${CUPOTENTIAL_LIBRARY}")
            include_directories(${CUPOTENTIAL_INCLUDE_DIR})
            add_definitions("-DSIRE_USE_CUPOTENTIAL")
            set(CUPOTENTIAL_LIBRARIES "${CUPOTENTIAL_LIBRARY}")
            get_filename_component(CUPOTENTIAL_LIBRARY_DIR "${CUPOTENTIAL_LIBRARY}" DIRECTORY)
        else()
            message(FATAL_ERROR "SIRE_CUPOTENTIAL_DIR is set, but the cuPotential headers or "
                                "libOpenMMNvidia could not be found under ${CUPOTENTIAL_DIR}. "
                                "It should be the absolute path of the plugins/openmm directory "
                                "of a cuPotential tree in which the plugin has been built.")
        endif()
    endif()

    # Optional GPU-resident QM library and CUDA context shim (needs only headers).
    # Set SIRE_NO_OPENMM_CUDA to skip them, or SIRE_REQUIRE_OPENMM_CUDA to fail if they can't be built.
    unset(OPENMM_CUDA_INCLUDE_DIR CACHE)
    unset(CUDA_DRIVER_INCLUDE_DIR CACHE)
    unset(OPENMM_CUDA_LIBRARY CACHE)
    if (UNIX AND NOT APPLE AND NOT DEFINED ENV{SIRE_NO_OPENMM_CUDA})
        find_path(OPENMM_CUDA_INCLUDE_DIR CudaContext.h
                  PATHS "${OpenMM_INCLUDE_DIR}/openmm/cuda" NO_DEFAULT_PATH)
        find_path(CUDA_DRIVER_INCLUDE_DIR cuda.h
                  PATHS "${ANACONDA_BASE}/targets/x86_64-linux/include"
                        "${ANACONDA_BASE}/targets/sbsa-linux/include" "$ENV{CUDA_HOME}/include"
                        "/usr/local/cuda/include" "/opt/cuda/include"
                  NO_DEFAULT_PATH)
        find_library(OPENMM_CUDA_LIBRARY OpenMMCUDA
                     PATHS "${OpenMM_ROOT_DIR}/lib/plugins" NO_DEFAULT_PATH)
        if (OPENMM_CUDA_INCLUDE_DIR AND CUDA_DRIVER_INCLUDE_DIR AND OPENMM_CUDA_LIBRARY)
            message(STATUS "OpenMM CUDA support enabled for device QM callbacks: ${OPENMM_CUDA_LIBRARY}")
            set(SIRE_BUILD_OPENMM_CUDA TRUE)
            get_filename_component(OPENMM_CUDA_LIBRARY_DIR "${OPENMM_CUDA_LIBRARY}" DIRECTORY)
        elseif (DEFINED ENV{SIRE_REQUIRE_OPENMM_CUDA})
            message(FATAL_ERROR "SIRE_REQUIRE_OPENMM_CUDA is set, but the OpenMM CUDA headers "
                                "(${OPENMM_CUDA_INCLUDE_DIR}), cuda.h (${CUDA_DRIVER_INCLUDE_DIR}) "
                                "or libOpenMMCUDA (${OPENMM_CUDA_LIBRARY}) weren't found")
        else()
            message(STATUS "OpenMM CUDA headers, cuda.h or libOpenMMCUDA not found - "
                           "device QM callbacks disabled")
        endif()
    endif()

    # Check to see if Torch support has been disabled.
    if (NOT DEFINED ENV{SIRE_NO_TORCH})
        find_package(Torch)
        if (TORCH_FOUND)
            message(STATUS "Torch found")
            add_definitions("-DSIRE_USE_TORCH")
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${TORCH_CXX_FLAGS}")
        else()
            message(STATUS "Torch not found")
        endif()
    endif()

    # Get the list of autogenerated files
    include(CMakeAutogenFile.txt)

    # Define the sources in SireOpenMM
    set ( SIREOPENMM_SOURCES

          cupotential.cpp
          deviceqm.cpp
          pyqm.cpp
          torchqm.cpp
          lambdalever.cpp
          openmmminimise.cpp
          openmmmolecule.cpp
          qmmm.cpp
          lambdalever.cpp
          openmmminimise.cpp
          openmmmolecule.cpp
          register_extras.cpp
          sire_openmm.cpp
          sire_to_openmm_system.cpp

          lbgfs/lbfgs.cpp

          _SireOpenMM.main.cpp

          ${PYPP_SOURCES}
      )

    # Create the library that holds all of the class wrappers
    add_library (SireOpenMM ${SIREOPENMM_SOURCES})

    # The libtorch headers require C++20. Pass the flag explicitly elsewhere,
    # since CMake omits it when C++20 is the compiler default (e.g. GCC 16).
    if (TORCH_FOUND)
        if (MSVC)
            set_target_properties(SireOpenMM PROPERTIES CXX_STANDARD 20)
        else()
            target_compile_options(SireOpenMM PRIVATE -std=c++20)
        endif()
    endif()

    set_target_properties(SireOpenMM
                          PROPERTIES
                          VERSION ${SIRE_VERSION}
                          SOVERSION ${SIRE_VERSION_MAJOR}
                          OUTPUT_NAME "SireOpenMM"
                          PREFIX "_"
                          SUFFIX ${PYTHON_MODULE_EXTENSION}
                          )

    target_link_libraries(SireOpenMM
                          SirePython
                          SIRE_SireMol
                          SIRE_SireMM
                          SIRE_SireSystem
                          SIRE_SireCAS
                          SIRE_SireBase
                          SIRE_SireStream
                          SIRE_SireError
                          ${Boost_LIBRARIES}
                          ${OpenMM_LIBRARIES}
                          ${TORCH_LIBRARIES}
                          ${CUPOTENTIAL_LIBRARIES}
                          ${CMAKE_DL_LIBS}
                          )

    # Find the cuPotential plugin library without needing LD_LIBRARY_PATH.
    if (CUPOTENTIAL_LIBRARY_DIR)
        set_property(TARGET SireOpenMM APPEND PROPERTY INSTALL_RPATH "${CUPOTENTIAL_LIBRARY_DIR}")
    endif()


    include( LimitSirePythonExportSymbols )
    export_this_symbol_only( "init_SireOpenMM" "_init_SireOpenMM" )

    # installation
    set( INSTALLDIR ${SIRE_PYTHON}/sire/legacy/Convert )

    install( TARGETS SireOpenMM
          LIBRARY DESTINATION ${INSTALLDIR}
          ARCHIVE DESTINATION ${INSTALLDIR}
          RUNTIME DESTINATION ${INSTALLDIR}
          )

    install( FILES _sommcontext.py _perturbablemol.py
         DESTINATION ${INSTALLDIR}
       )

    if (SIRE_BUILD_OPENMM_CUDA)
        add_library(SireOpenMMCUDA SHARED deviceqm_cuda.cpp)
        target_include_directories(SireOpenMMCUDA PRIVATE ${OPENMM_CUDA_INCLUDE_DIR} ${CUDA_DRIVER_INCLUDE_DIR})
        target_link_libraries(SireOpenMMCUDA ${OpenMM_LIBRARIES} ${OPENMM_CUDA_LIBRARY} ${CMAKE_DL_LIBS})
        set_target_properties(SireOpenMMCUDA PROPERTIES
                              INSTALL_RPATH "$ORIGIN/../../../../../lib;$ORIGIN/../../../../../lib/plugins;${OPENMM_CUDA_LIBRARY_DIR}")

        add_library(SireCudaContextShim SHARED cuda_context_shim.cpp)
        target_include_directories(SireCudaContextShim PRIVATE ${CUDA_DRIVER_INCLUDE_DIR})
        target_link_libraries(SireCudaContextShim ${CMAKE_DL_LIBS})

        install( TARGETS SireOpenMMCUDA SireCudaContextShim
                 LIBRARY DESTINATION ${INSTALLDIR}
               )
    endif()

    # The cuPotential support, loaded by _SireOpenMM only when cuPotential is used.
    if (CUPOTENTIAL_INCLUDE_DIR AND CUPOTENTIAL_LIBRARY)
        add_library(SireOpenMMNvidia SHARED cupotential_nvidia.cpp)
        target_include_directories(SireOpenMMNvidia PRIVATE ${CUPOTENTIAL_INCLUDE_DIR})
        target_link_libraries(SireOpenMMNvidia ${OpenMM_LIBRARIES} ${CUPOTENTIAL_LIBRARY})
        set_target_properties(SireOpenMMNvidia PROPERTIES
                              INSTALL_RPATH "$ORIGIN/../../../../../lib;${CUPOTENTIAL_LIBRARY_DIR}")

        install( TARGETS SireOpenMMNvidia
                 LIBRARY DESTINATION ${INSTALLDIR}
               )
    endif()
  else()
    message ( STATUS "OpenMM not found, so OpenMM support is disabled." )
  endif()
else()
  message( STATUS "OpenMM support disabled by user" )
endif()
