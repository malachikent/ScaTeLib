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

#build the library
add_library(
    TENSOR_LIB
    ${MANUAL_REORDERING_SOURCES}
    ${COMMON_SOURCES}
    )

#build an executable for testing the framework
if(NOT BUILT_AS_SUBMODULE)
   add_executable( TENSOR_LIB.x ${EXE_SOURCES} )
   target_link_libraries(TENSOR_LIB.x TENSOR_LIB ${BLAS_LIBRARIES})
   SET_TARGET_PROPERTIES(TENSOR_LIB.x PROPERTIES LINKER_LANGUAGE Fortran)
endif()

install(TARGETS TENSOR_LIB ARCHIVE DESTINATION lib)
