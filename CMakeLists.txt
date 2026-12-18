# SPDX-License-Identifier: Apache-2.0
cmake_minimum_required(VERSION 3.25)
cmake_policy(SET CMP0141 NEW)

project(cxxinterp
    VERSION 0.1.0
    DESCRIPTION "High-performance 1D and N-D scattered interpolation library in C++23"
    LANGUAGES C CXX)

include(CTest)
include(GNUInstallDirs)
option(CXXINTERP_BUILD_TESTS "Build cxxinterp unit, allocation, and golden verification tests" ${PROJECT_IS_TOP_LEVEL})
option(CXXINTERP_BUILD_BENCHMARKS "Build Google Benchmark targets" OFF)
option(CXXINTERP_BUILD_EXAMPLES "Build documentation example programs under docs/examples" OFF)
option(CXXINTERP_INSTALL "Generate CMake install targets for cxxinterp" ${PROJECT_IS_TOP_LEVEL})

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(CompilerPolicy)
include(ProjectOptions)
include(Dependencies)
include(AllocationAudit)

# Public headers under include/cxxinterp/ must never expose Qhull, OpenMP, or nlohmann/json.
add_library(cxxinterp STATIC
    src/core/error.cpp
    src/core/parallel.cpp
    src/scattered/qhull_delaunay.cpp
)
add_library(cxxinterp::cxxinterp ALIAS cxxinterp)
cxxinterp_configure_target(cxxinterp)

target_include_directories(cxxinterp
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)

target_compile_options(cxxinterp
    PUBLIC
        $<$<CXX_COMPILER_ID:MSVC>:/utf-8>
)

target_link_libraries(cxxinterp
    PRIVATE
        Qhull::qhull_r
)
if(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(cxxinterp PRIVATE OpenMP::OpenMP_CXX)
endif()

if(CXXINTERP_BUILD_TESTS AND BUILD_TESTING)
    add_subdirectory(tests)
endif()

if(CXXINTERP_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

if(CXXINTERP_BUILD_EXAMPLES)
    add_subdirectory(docs/examples)
endif()

if(CXXINTERP_INSTALL)
    include(CMakePackageConfigHelpers)

    install(TARGETS cxxinterp
        EXPORT cxxinterpTargets
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
        INCLUDES DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    )

    install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/cxxinterp"
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
        FILES_MATCHING PATTERN "*.hpp"
    )

    install(EXPORT cxxinterpTargets
        FILE cxxinterpTargets.cmake
        NAMESPACE cxxinterp::
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/cxxinterp"
    )

    set(CXXINTERP_HAS_OPENMP OFF)
    if(TARGET OpenMP::OpenMP_CXX)
        set(CXXINTERP_HAS_OPENMP ON)
    endif()

    configure_package_config_file(
        "${CMAKE_CURRENT_SOURCE_DIR}/cmake/cxxinterpConfig.cmake.in"
        "${CMAKE_CURRENT_BINARY_DIR}/cxxinterpConfig.cmake"
        INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/cxxinterp"
    )

    write_basic_package_version_file(
        "${CMAKE_CURRENT_BINARY_DIR}/cxxinterpConfigVersion.cmake"
        VERSION "${PROJECT_VERSION}"
        COMPATIBILITY SameMinorVersion
    )

    install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/cxxinterpConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/cxxinterpConfigVersion.cmake"
        DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/cxxinterp"
    )

    install(FILES
        "${CMAKE_CURRENT_SOURCE_DIR}/LICENSE"
        "${CMAKE_CURRENT_SOURCE_DIR}/THIRD_PARTY_NOTICES.md"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/cxxinterp"
    )
endif()
