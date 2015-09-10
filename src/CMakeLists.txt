find_package(BLAS)

if(ENABLE_MPI)
   add_definitions(-DVAR_MPI)
   add_definitions(-DCOMPILER_UNDERSTANDS_FORTRAN_2003)
endif()

include_directories(${PROJECT_SOURCE_DIR}/src/inc)

if(ENABLE_GPU)
   set(reorder_definitions "--acc ${reorder_definitions}")
endif()
if(ENABLE_REAL_SP)
   set(reorder_definitions "--real_sp ${reorder_definitions}")
endif()

include(Sources)

add_custom_command(
    OUTPUT
    ${MANUAL_REORDERING_SOURCES}
    COMMAND
    python ${PROJECT_SOURCE_DIR}/src/autogen/generate_man_reord.py --CMAKE_BUILD=${PROJECT_BINARY_DIR}/manual_reordering ${reorder_definitions}
    DEPENDS
    ${PROJECT_SOURCE_DIR}/src/autogen/generate_man_reord.py
    )

#in the long run only the lib should be built, no necessity for the executable
add_library(
    TENSOR_LIB
    ${MANUAL_REORDERING_SOURCES}
    ${COMMON_SOURCES}
    )

add_executable(
    TENSOR_LIB.x
    ${EXE_SOURCES}
    )

target_link_libraries(TENSOR_LIB.x TENSOR_LIB ${BLAS_LIBRARIES})

SET_TARGET_PROPERTIES(TENSOR_LIB.x PROPERTIES LINKER_LANGUAGE Fortran)

include(ConfigTesting)
