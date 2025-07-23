option(ENABLE_TENSOR_CLASS        "Enable building and testing of the new tesor class struct"     ON  )
option(ENABLE_REQUEST_BASED_MPI3  "Use request based one-sided MPI routines of the MPI3 standard" OFF )
option(USE_MPIF_H                 "Force using mpif.h instead of the mpi modules"                 OFF )
option(ENABLE_BRUTE_FORCE_FLUSH   "Brute force flush the window instead of being more selective"  OFF )
option(ENABLE_SHARED_LIBS         "Build shared object libraries for language interoperability"   OFF )

#This is a workaround for a CMake bug
if(NOT CMAKE_Fortran_COMPILER_ID MATCHES GNU)
   string(REPLACE "-rdynamic" ""  CMAKE_SHARED_LIBRARY_LINK_Fortran_FLAGS "${CMAKE_SHARED_LIBRARY_LINK_Fortran_FLAGS}")
endif()
if(CMAKE_Fortran_COMPILER_ID MATCHES CRAY)
   string(REPLACE "-lFALSE" ""  CMAKE_SHARED_LIBRARY_LINK_Fortran_FLAGS "${CMAKE_SHARED_LIBRARY_LINK_Fortran_FLAGS}")
endif()

# directories which hold included cmake modules
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake/downloaded ${PROJECT_SOURCE_DIR}/cmake)

#set include directories for compilation
include_directories(${PROJECT_SOURCE_DIR}/src/inc)

include(Definitions)

include(Sources)

add_custom_command(
    OUTPUT
    ${AUTO_GENERATED_FILES}
    COMMAND
    python ${PROJECT_SOURCE_DIR}/src/autogen/generate_man_reord.py --SOURCE_DIR=${PROJECT_SOURCE_DIR}/src --CMAKE_BUILD=${PROJECT_BINARY_DIR}/manual_reordering ${reorder_definitions}
    DEPENDS
    ${PROJECT_SOURCE_DIR}/src/autogen/generate_man_reord.py
    )

# Perform source code and documentation checking
add_custom_command(
   OUTPUT ${PROJECT_BINARY_DIR}/DeployAlgorithm # this is just a dummy
   COMMAND ${CMAKE_COMMAND} -P ${PROJECT_SOURCE_DIR}/cmake/custom/CheckScaTe.cmake
   WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
   )
add_custom_target(
   CheckScaTe
   ALL DEPENDS ${PROJECT_BINARY_DIR}/DeployAlgorithm
   )


#build the library
set(LIB_TYPE STATIC)
if(ENABLE_SHARED_LIBS)
  set(LIB_TYPE SHARED)
endif()

add_library(
  ScaTeLib ${LIB_TYPE}
    ${MANUAL_REORDERING_SOURCES}
    ${COMMON_SOURCES}
    )

#######################################################
#---NEW LINE FOR LINKING TO OPENBLAS IF AVAILABLE---
target_link_libraries(ScaTeLib PUBLIC ${BLAS_LIBRARIES})

#build an executable for testing the framework
if(NOT BUILT_AS_SUBMODULE)
   add_executable( ScaTeLib.x ${EXE_SOURCES} )
   target_link_libraries(ScaTeLib.x ScaTeLib ${BLAS_LIBRARIES})
   SET_TARGET_PROPERTIES(ScaTeLib.x PROPERTIES LINKER_LANGUAGE Fortran)
endif()

install(TARGETS ScaTeLib
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
  RUNTIME DESTINATION bin
  )
