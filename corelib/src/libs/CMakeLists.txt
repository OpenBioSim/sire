###############################
#
# CMake file to compile the
# Sire libraries
#
###############################

# List of each subdirectory
set ( SUBDIRS SireAnalysis
              SireBase
              SireCAS
              SireCluster
              SireError
              SireFF
              SireID
              SireIO
              SireMaths
              SireMM
              SireMol
              SireMove
              SireSearch
              SireStream
              SireSystem
              SireUnits
              SireVol
              Squire
            )

foreach (DIR ${SUBDIRS})
    add_subdirectory( ${DIR} )
endforeach (DIR)

# Precompile the Qt and Sire headers that most source files include
foreach (DIR ${SUBDIRS})
    target_precompile_headers( ${DIR} PRIVATE
                               "$<$<COMPILE_LANGUAGE:CXX>:${CMAKE_CURRENT_SOURCE_DIR}/sireglobal.h>"
                               "$<$<COMPILE_LANGUAGE:CXX>:${CMAKE_CURRENT_SOURCE_DIR}/SireError/errors.h>"
                             )

    # SireError is below SireStream, which these headers need at link time
    if (NOT DIR STREQUAL "SireError")
        target_precompile_headers( ${DIR} PRIVATE
                                   "$<$<COMPILE_LANGUAGE:CXX>:${CMAKE_CURRENT_SOURCE_DIR}/SireStream/datastream.h>"
                                   "$<$<COMPILE_LANGUAGE:CXX>:${CMAKE_CURRENT_SOURCE_DIR}/SireStream/shareddatastream.h>"
                                 )
    endif()
endforeach (DIR)

set ( SIRE_HEADERS
      sireglobal.h
      sireqmetatype.h
      tostring.h
    )

install( FILES ${SIRE_HEADERS}
         DESTINATION ${SIRE_INCLUDES} )

install( EXPORT SireLibraries
         NAMESPACE SIRE_
         DESTINATION ${SIRE_CMAKEFILES} )
