# directories which hold included cmake modules
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake/downloaded ${PROJECT_SOURCE_DIR}/cmake)

#Use automatic BLAS detection
find_package(BLAS)

if(ENABLE_64BIT_INTEGER)
   add_definitions(-DVAR_INT64)
endif()
if(ENABLE_OMP)
   add_definitions(-DVAR_OMP)
endif()

if(ENABLE_MPI)
   add_definitions(-DVAR_MPI)
   add_definitions(-DCOMPILER_UNDERSTANDS_FORTRAN_2003)
   if(ENABLE_MPI_32BIT_INT)
      add_definitions(-DVAR_MPI_32BIT_INT)
   endif()
endif()

#set include directories for compilation
include_directories(${PROJECT_SOURCE_DIR}/src/inc)


#automatically generate some source files
if(ENABLE_GPU)
   set(reorder_definitions "--acc ${reorder_definitions}")
endif()
if(ENABLE_REAL_SP)
   set(reorder_definitions "--real_sp ${reorder_definitions}")
endif()

include(Sources)

add_custom_command(
    OUTPUT
    ${AUTO_GENERATED_FILES}
    COMMAND
    python ${PROJECT_SOURCE_DIR}/src/autogen/generate_man_reord.py --SOURCE_DIR=${PROJECT_SOURCE_DIR}/src --CMAKE_BUILD=${PROJECT_BINARY_DIR}/manual_reordering ${reorder_definitions}
    DEPENDS
    ${PROJECT_SOURCE_DIR}/src/autogen/generate_man_reord.py
    )

#build the library
add_library(
    TENSOR_LIB
    ${MANUAL_REORDERING_SOURCES}
    ${COMMON_SOURCES}
    )

#build an executable for testing the framework
add_executable(
    TENSOR_LIB.x
    ${EXE_SOURCES}
    )

target_link_libraries(TENSOR_LIB.x TENSOR_LIB ${BLAS_LIBRARIES})

SET_TARGET_PROPERTIES(TENSOR_LIB.x PROPERTIES LINKER_LANGUAGE Fortran)

#include testing
#include(ConfigTesting)

install(TARGETS TENSOR_LIB ARCHIVE DESTINATION lib)
