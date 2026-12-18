# SPDX-License-Identifier: Apache-2.0
find_package(GTest CONFIG REQUIRED)
find_package(nlohmann_json 3.12 CONFIG REQUIRED)
find_package(Threads REQUIRED)

add_library(cxxinterp_test_support STATIC
    support/allocation_audit.cpp
)
cxxinterp_configure_target(cxxinterp_test_support)
cxxinterp_configure_allocation_audit_target(cxxinterp_test_support)
target_include_directories(cxxinterp_test_support
    PUBLIC
        "${CMAKE_CURRENT_SOURCE_DIR}/support"
)
target_link_libraries(cxxinterp_test_support
    PUBLIC
        GTest::gtest
        Threads::Threads
)

function(cxxinterp_add_test test_name)
    cmake_parse_arguments(ARG "" "" "SOURCES;LABELS;LIBRARIES;DEFINITIONS" ${ARGN})
    if(NOT ARG_SOURCES)
        message(FATAL_ERROR "cxxinterp_add_test(${test_name}): SOURCES is required")
    endif()
    if(NOT ARG_LABELS)
        message(FATAL_ERROR "cxxinterp_add_test(${test_name}): LABELS is required")
    endif()

    string(REPLACE "." "_" _target_suffix "${test_name}")
    set(_target "cxxinterp_test_${_target_suffix}")

    add_executable("${_target}" ${ARG_SOURCES})
    cxxinterp_configure_target("${_target}")
    cxxinterp_configure_allocation_audit_target("${_target}")
    if(ARG_DEFINITIONS)
        target_compile_definitions("${_target}" PRIVATE ${ARG_DEFINITIONS})
    endif()
    target_link_libraries("${_target}" PRIVATE
        GTest::gtest_main
        cxxinterp::cxxinterp
        cxxinterp_test_support
        ${ARG_LIBRARIES}
    )
    if(TARGET OpenMP::OpenMP_CXX)
        target_link_libraries("${_target}" PRIVATE OpenMP::OpenMP_CXX)
    endif()

    add_test(NAME "${test_name}" COMMAND $<TARGET_FILE:${_target}>)
    set_tests_properties("${test_name}" PROPERTIES LABELS "${ARG_LABELS}")
    if(WIN32)
        if(CXXINTERP_WINDOWS_DEBUG_DLL_DIRS)
            foreach(_dll_dir IN LISTS CXXINTERP_WINDOWS_DEBUG_DLL_DIRS)
                set_property(TEST "${test_name}" APPEND PROPERTY
                    ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<$<CONFIG:Debug>:${_dll_dir}>"
                )
            endforeach()
        endif()
        if(CXXINTERP_WINDOWS_RELEASE_DLL_DIRS)
            foreach(_dll_dir IN LISTS CXXINTERP_WINDOWS_RELEASE_DLL_DIRS)
                set_property(TEST "${test_name}" APPEND PROPERTY
                    ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<$<NOT:$<CONFIG:Debug>>:${_dll_dir}>"
                )
            endforeach()
        endif()
    endif()
endfunction()

cxxinterp_add_test(core.all
    SOURCES core/core_test.cpp
    LABELS unit property negative
)

cxxinterp_add_test(oned.all
    SOURCES oned/oned_test.cpp
    LABELS unit property negative
)

cxxinterp_add_test(scattered.nearest_nd
    SOURCES scattered/nearest_nd_test.cpp
    LABELS unit property negative
)

cxxinterp_add_test(scattered.linear_nd
    SOURCES scattered/linear_nd_test.cpp
    LABELS unit property negative
)

cxxinterp_add_test(scattered.subspace_linear_nd
    SOURCES scattered/subspace_linear_nd_test.cpp
    LABELS unit property negative verification
)

cxxinterp_add_test(verification.golden
    SOURCES verification/golden_test.cpp
    LABELS verification integration
    DEFINITIONS CXXINTERP_GOLDEN_DIR="${CMAKE_CURRENT_SOURCE_DIR}/verification/goldens"
    LIBRARIES nlohmann_json::nlohmann_json
)

cxxinterp_add_test(verification.allocation
    SOURCES verification/allocation_test.cpp
    LABELS verification property
)

add_test(NAME toolchain.public_headers
    COMMAND "${CMAKE_COMMAND}"
        "-DINCLUDE_DIR=${CMAKE_SOURCE_DIR}/include"
        -P "${CMAKE_SOURCE_DIR}/cmake/CheckPublicHeaders.cmake"
)
set_tests_properties(toolchain.public_headers PROPERTIES
    LABELS "unit;verification"
)

if(CXXINTERP_INSTALL)
    set(_pkg_dll_dir "")
    if(WIN32 AND CXXINTERP_WINDOWS_RELEASE_DLL_DIRS)
        list(GET CXXINTERP_WINDOWS_RELEASE_DLL_DIRS 0 _pkg_dll_dir)
    endif()
    add_test(NAME integration.package_install
        COMMAND "${CMAKE_COMMAND}"
            "-DCXXINTERP_BUILD_DIR=${CMAKE_BINARY_DIR}"
            "-DCXXINTERP_CONFIG=$<CONFIG>"
            "-DCXXINTERP_GENERATOR=${CMAKE_GENERATOR}"
            "-DCXXINTERP_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
            "-DCXXINTERP_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
            "-DCXXINTERP_TOOLCHAIN_FILE=${CMAKE_TOOLCHAIN_FILE}"
            "-DCXXINTERP_VCPKG_TARGET_TRIPLET=${VCPKG_TARGET_TRIPLET}"
            "-DCXXINTERP_VCPKG_INSTALLED_DIR=${VCPKG_INSTALLED_DIR}"
            "-DCXXINTERP_DLL_DIR=$<IF:$<CONFIG:Debug>,${CXXINTERP_WINDOWS_DEBUG_DLL_DIRS},${CXXINTERP_WINDOWS_RELEASE_DLL_DIRS}>"
            -P "${CMAKE_SOURCE_DIR}/cmake/VerifyPackage.cmake"
    )
    set_tests_properties(integration.package_install PROPERTIES
        LABELS "integration"
    )
endif()
