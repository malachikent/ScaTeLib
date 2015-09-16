set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${PROJECT_SOURCE_DIR}/cmake/custom/mpi ${PROJECT_SOURCE_DIR}/cmake/custom/fortran_standard)

#Use automatic BLAS detection
if(NOT ENABLE_CRAY_WRAPPERS)
   find_package(BLAS)
endif()

#check fortran standard
include(check_fortran_standard)

#check mpi lib
include(check_mpi)

if(ENABLE_64BIT_INTEGERS)
   add_definitions(-DVAR_INT64)
endif()

if(ENABLE_OMP)
   add_definitions(-DVAR_OMP)
endif()


#enable dil backend
if(COMPILER_UNDERSTANDS_FORTRAN03 AND PTR_RESHAPE_WORKS AND ENABLE_MPI3_FEATURES)
   add_definitions(-DDIL_ACTIVE)
   add_definitions(-DDIL_DEBUG_ON)
   set(ENABLE_DIL_BACKEND ON)
endif()


#Set the definitions for the automatically generated source files
if(ENABLE_GPU)
   set(reorder_definitions "--acc ${reorder_definitions}")
endif()
if(ENABLE_REAL_SP)
   set(reorder_definitions "--real_sp ${reorder_definitions}")
endif()
