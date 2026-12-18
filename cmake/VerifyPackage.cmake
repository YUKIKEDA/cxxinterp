# SPDX-License-Identifier: Apache-2.0
foreach(_var IN ITEMS CXXINTERP_BUILD_DIR CXXINTERP_CONFIG CXXINTERP_GENERATOR)
    if(NOT DEFINED "${_var}" OR "${${_var}}" STREQUAL "")
        message(FATAL_ERROR "VerifyPackage.cmake requires ${_var}")
    endif()
endforeach()

set(_pkg_root "${CXXINTERP_BUILD_DIR}/_pkg_verify/${CXXINTERP_CONFIG}")
set(_install_dir "${_pkg_root}/install")
set(_consumer_src "${_pkg_root}/consumer_src")
set(_consumer_bld "${_pkg_root}/consumer_bld")

file(REMOVE_RECURSE "${_pkg_root}")
file(MAKE_DIRECTORY "${_consumer_src}")

execute_process(
    COMMAND "${CMAKE_COMMAND}"
        --install "${CXXINTERP_BUILD_DIR}"
        --config "${CXXINTERP_CONFIG}"
        --prefix "${_install_dir}"
    RESULT_VARIABLE _install_rc
)
if(NOT _install_rc EQUAL 0)
    message(FATAL_ERROR "cmake --install failed with ${_install_rc}")
endif()

foreach(_hdr IN ITEMS
    "include/cxxinterp/cxxinterp.hpp"
    "include/cxxinterp/oned/linear.hpp"
    "include/cxxinterp/oned/nearest.hpp"
    "include/cxxinterp/scattered/linear_nd.hpp"
    "include/cxxinterp/scattered/nearest_nd.hpp"
    "include/cxxinterp/scattered/subspace_linear_nd.hpp"
)
    if(NOT EXISTS "${_install_dir}/${_hdr}")
        message(FATAL_ERROR "Missing installed header ${_hdr}")
    endif()
endforeach()

foreach(_doc IN ITEMS "share/cxxinterp/LICENSE" "share/cxxinterp/THIRD_PARTY_NOTICES.md")
    if(NOT EXISTS "${_install_dir}/${_doc}")
        message(FATAL_ERROR "Missing installed ${_doc}")
    endif()
endforeach()

file(WRITE "${_consumer_src}/CMakeLists.txt" [=[
cmake_minimum_required(VERSION 3.25)
project(cxxinterp_consumer_verify LANGUAGES CXX)
if(MSVC AND NOT DEFINED CMAKE_CXX23_STANDARD_COMPILE_OPTION)
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag("/std:c++23" _cxxinterp_consumer_has_std_cxx23)
    if(_cxxinterp_consumer_has_std_cxx23)
        set(CMAKE_CXX23_STANDARD_COMPILE_OPTION "/std:c++23")
        set(CMAKE_CXX23_EXTENSION_COMPILE_OPTION "/std:c++23")
    else()
        set(CMAKE_CXX23_STANDARD_COMPILE_OPTION "/std:c++23preview")
        set(CMAKE_CXX23_EXTENSION_COMPILE_OPTION "/std:c++23preview")
    endif()
endif()
find_package(cxxinterp 0.1.0 CONFIG REQUIRED)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE cxxinterp::cxxinterp)
]=])

file(WRITE "${_consumer_src}/main.cpp" [=[
#include <cxxinterp/cxxinterp.hpp>
#include <array>
#include <cmath>
#include <iostream>

int main() {
    const std::array<double, 3> x{0.0, 1.0, 3.0};
    const std::array<double, 3> y{0.0, 10.0, 30.0};
    auto lin = cxxinterp::Linear1D<double>::create(x, y);
    if (!lin || !lin->eval(0.5).has_value()) {
        std::cerr << "Linear1D failed\n";
        return 1;
    }

    const std::array<std::array<double, 2>, 4> pts{
        std::array<double, 2>{0.0, 0.0},
        std::array<double, 2>{1.0, 0.0},
        std::array<double, 2>{0.0, 1.0},
        std::array<double, 2>{1.0, 1.0},
    };
    const std::array<double, 4> vals{1.0, 3.0, 4.0, 6.0};
    auto nd = cxxinterp::LinearNDInterpolator<2>::create(pts, vals);
    if (!nd) {
        std::cerr << "LinearND failed: " << nd.error().message() << '\n';
        return 2;
    }
    auto res = nd->eval(std::array<double, 2>{0.25, 0.5});
    if (!res || std::abs(*res - 3.0) > 1e-12) {
        std::cerr << "LinearND eval mismatch\n";
        return 3;
    }

    const std::array<std::array<double, 3>, 4> coplanar{
        std::array<double, 3>{0.0, 0.0, 2.0},
        std::array<double, 3>{1.0, 0.0, 2.0},
        std::array<double, 3>{0.0, 1.0, 2.0},
        std::array<double, 3>{1.0, 1.0, 2.0},
    };
    auto sub = cxxinterp::SubspaceLinearNDInterpolator<3>::create(coplanar, vals);
    if (!sub || sub->affine_dim() != 2U) {
        std::cerr << "SubspaceLinearND failed\n";
        return 4;
    }
    auto sub_res = sub->eval(std::array<double, 3>{0.25, 0.5, 2.0});
    if (!sub_res || std::abs(*sub_res - 3.0) > 1e-12) {
        std::cerr << "SubspaceLinearND eval mismatch\n";
        return 5;
    }
    return 0;
}
]=])

set(_cfg_args
    -S "${_consumer_src}"
    -B "${_consumer_bld}"
    -G "${CXXINTERP_GENERATOR}"
    "-DCMAKE_PREFIX_PATH=${_install_dir}"
    "-DCMAKE_BUILD_TYPE=${CXXINTERP_CONFIG}"
    "-DCMAKE_CONFIGURATION_TYPES=${CXXINTERP_CONFIG}"
)
if(DEFINED CXXINTERP_CXX_COMPILER AND NOT "${CXXINTERP_CXX_COMPILER}" STREQUAL "")
    list(APPEND _cfg_args "-DCMAKE_CXX_COMPILER=${CXXINTERP_CXX_COMPILER}")
endif()
if(DEFINED CXXINTERP_CXX_FLAGS AND NOT "${CXXINTERP_CXX_FLAGS}" STREQUAL "")
    list(APPEND _cfg_args "-DCMAKE_CXX_FLAGS=${CXXINTERP_CXX_FLAGS}")
endif()
if(DEFINED CXXINTERP_TOOLCHAIN_FILE AND NOT "${CXXINTERP_TOOLCHAIN_FILE}" STREQUAL "")
    list(APPEND _cfg_args
        "-DCMAKE_TOOLCHAIN_FILE=${CXXINTERP_TOOLCHAIN_FILE}"
        "-DVCPKG_MANIFEST_MODE=OFF"
    )
    if(DEFINED CXXINTERP_VCPKG_INSTALLED_DIR AND NOT "${CXXINTERP_VCPKG_INSTALLED_DIR}" STREQUAL "")
        list(APPEND _cfg_args "-DVCPKG_INSTALLED_DIR=${CXXINTERP_VCPKG_INSTALLED_DIR}")
    endif()
    if(DEFINED CXXINTERP_VCPKG_TARGET_TRIPLET AND NOT "${CXXINTERP_VCPKG_TARGET_TRIPLET}" STREQUAL "")
        list(APPEND _cfg_args "-DVCPKG_TARGET_TRIPLET=${CXXINTERP_VCPKG_TARGET_TRIPLET}")
    endif()
elseif(DEFINED CXXINTERP_VCPKG_INSTALLED_DIR AND NOT "${CXXINTERP_VCPKG_INSTALLED_DIR}" STREQUAL ""
       AND DEFINED CXXINTERP_VCPKG_TARGET_TRIPLET AND NOT "${CXXINTERP_VCPKG_TARGET_TRIPLET}" STREQUAL "")
    list(APPEND _cfg_args "-DCMAKE_FIND_ROOT_PATH=${CXXINTERP_VCPKG_INSTALLED_DIR}/${CXXINTERP_VCPKG_TARGET_TRIPLET}")
endif()

execute_process(
    COMMAND "${CMAKE_COMMAND}" ${_cfg_args}
    RESULT_VARIABLE _cfg_rc
)
if(NOT _cfg_rc EQUAL 0)
    message(FATAL_ERROR "Consumer configure failed with ${_cfg_rc}")
endif()

execute_process(
    COMMAND "${CMAKE_COMMAND}" --build "${_consumer_bld}" --config "${CXXINTERP_CONFIG}"
    RESULT_VARIABLE _bld_rc
)
if(NOT _bld_rc EQUAL 0)
    message(FATAL_ERROR "Consumer build failed with ${_bld_rc}")
endif()

set(_exe "${_consumer_bld}/consumer")
if(WIN32)
    if(EXISTS "${_consumer_bld}/${CXXINTERP_CONFIG}/consumer.exe")
        set(_exe "${_consumer_bld}/${CXXINTERP_CONFIG}/consumer.exe")
    else()
        set(_exe "${_consumer_bld}/consumer.exe")
    endif()
endif()

if(WIN32 AND DEFINED CXXINTERP_DLL_DIR AND NOT "${CXXINTERP_DLL_DIR}" STREQUAL "")
    set(ENV{PATH} "${CXXINTERP_DLL_DIR};$ENV{PATH}")
endif()

execute_process(
    COMMAND "${_exe}"
    RESULT_VARIABLE _run_rc
)
if(NOT _run_rc EQUAL 0)
    message(FATAL_ERROR "Consumer run failed with ${_run_rc}")
endif()
