cmake_minimum_required(VERSION 2.8 FATAL_ERROR)

project(TENSOR_LIB Fortran)

find_package(BLAS)
#find_package(LAPACK)

#add_executable(tensor.x tensor_main.F90)

if(ENABLE_MPI)
   add_definitions(-DVAR_MPI)
   add_definitions(-DCOMPILER_UNDERSTANDS_FORTRAN_2003)
endif()


include_directories(${CMAKE_SOURCE_DIR}/inc)

# automatially generate the manual_reorderdings.F90
set(MANUAL_REORDERING_SOURCES
   ${CMAKE_BINARY_DIR}/manual_reordering/reorder_frontend.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reorder_tester.F90

   ${CMAKE_BINARY_DIR}/manual_reordering/reord2d_1_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord2d_2_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_1_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_2_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_3_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_4_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_5_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_6_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_1_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_2_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_3_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_4_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_5_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_6_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_7_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_8_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_9_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_10_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_11_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_12_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_13_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_14_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_15_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_16_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_17_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_18_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_19_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_20_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_21_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_22_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_23_reord.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_24_reord.F90

   ${CMAKE_BINARY_DIR}/manual_reordering/reord2d_1_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord2d_2_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_1_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_2_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_3_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_4_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_5_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_6_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_1_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_2_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_3_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_4_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_5_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_6_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_7_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_8_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_9_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_10_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_11_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_12_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_13_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_14_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_15_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_16_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_17_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_18_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_19_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_20_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_21_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_22_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_23_utils_f2t.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_24_utils_f2t.F90

   ${CMAKE_BINARY_DIR}/manual_reordering/reord2d_1_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord2d_2_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_1_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_2_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_3_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_4_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_5_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord3d_6_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_1_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_2_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_3_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_4_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_5_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_6_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_7_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_8_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_9_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_10_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_11_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_12_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_13_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_14_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_15_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_16_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_17_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_18_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_19_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_20_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_21_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_22_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_23_utils_t2f.F90
   ${CMAKE_BINARY_DIR}/manual_reordering/reord4d_24_utils_t2f.F90
   )

if(ENABLE_GPU)
   set(reorder_definitions "acc ${reorder_definitions}")
endif()
if(ENABLE_REAL_SP)
   set(reorder_definitions "real_sp ${reorder_definitions}")
endif()

add_custom_command(
    OUTPUT
    ${MANUAL_REORDERING_SOURCES}
    COMMAND
    python ${CMAKE_SOURCE_DIR}/autogen/generate_man_reord.py CMAKE_BUILD=${CMAKE_BINARY_DIR}/manual_reordering ${reorder_definitions}
    DEPENDS
    ${CMAKE_SOURCE_DIR}/autogen/generate_man_reord.py
    )

set(COMMON_SOURCES
    ${CMAKE_SOURCE_DIR}/get_idx.F90
    ${CMAKE_SOURCE_DIR}/lspdm_basic.F90
    ${CMAKE_SOURCE_DIR}/lspdm_slave.F90
    ${CMAKE_SOURCE_DIR}/lspdm_tensor_operations.F90
    ${CMAKE_SOURCE_DIR}/tensor_algebra_dil.F90
    ${CMAKE_SOURCE_DIR}/tensor_bg_buf.F90
    ${CMAKE_SOURCE_DIR}/tensor_allocator.F90
    ${CMAKE_SOURCE_DIR}/tensor_basic.F90
    ${CMAKE_SOURCE_DIR}/tensor_error_handler.F90
    ${CMAKE_SOURCE_DIR}/tensor_interface.F90
    ${CMAKE_SOURCE_DIR}/tensor_mpi_binding.F90
    ${CMAKE_SOURCE_DIR}/tensor_mpi_interface.F90
    ${CMAKE_SOURCE_DIR}/tensor_mpi_operations.F90
    ${CMAKE_SOURCE_DIR}/tensor_parameters.F90
    ${CMAKE_SOURCE_DIR}/tensor_tester.F90
    ${CMAKE_SOURCE_DIR}/tensor_type_def.F90
    )

#in the long run only the lib should be built, no necessity for the executable
add_library(
    TENSOR_LIB
    ${MANUAL_REORDERING_SOURCES}
    ${COMMON_SOURCES}
    )

add_executable(
    TENSOR_LIB.x
    ${MANUAL_REORDERING_SOURCES}
    ${COMMON_SOURCES}
    ${CMAKE_SOURCE_DIR}/tensor_main.F90
    )


target_link_libraries(TENSOR_LIB.x ${BLAS_LIBRARIES})

SET_TARGET_PROPERTIES(TENSOR_LIB.x PROPERTIES LINKER_LANGUAGE Fortran)
