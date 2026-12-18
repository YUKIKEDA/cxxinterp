# SPDX-License-Identifier: Apache-2.0
include(CheckCXXCompilerFlag)
include(CheckCXXSourceCompiles)

if(PROJECT_IS_TOP_LEVEL)
    set(CMAKE_CXX_STANDARD 23)
    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    set(CMAKE_CXX_EXTENSIONS OFF)
endif()

if(MSVC)
    if(MSVC_VERSION LESS 1944)
        message(FATAL_ERROR
            "MSVC 19.44+ (Visual Studio 17.14+) is required for C++23 std::expected support; found ${MSVC_VERSION}")
    endif()
    check_cxx_compiler_flag("/std:c++23" CXXINTERP_MSVC_HAS_STD_CXX23)
    if(CXXINTERP_MSVC_HAS_STD_CXX23)
        set(_cxxinterp_msvc_cxx23_flag "/std:c++23")
    else()
        set(_cxxinterp_msvc_cxx23_flag "/std:c++23preview")
    endif()
    set(CMAKE_CXX23_STANDARD_COMPILE_OPTION "${_cxxinterp_msvc_cxx23_flag}")
    set(CMAKE_CXX23_EXTENSION_COMPILE_OPTION "${_cxxinterp_msvc_cxx23_flag}")
    set(CMAKE_MSVC_DEBUG_INFORMATION_FORMAT "$<$<CONFIG:Debug,RelWithDebInfo>:Embedded>")
endif()

if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(AMD64|x86_64|amd64)$")
    set(CXXINTERP_ARCH_KEY "x64")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "^(ARM64|aarch64|arm64)$")
    set(CXXINTERP_ARCH_KEY "arm64")
else()
    string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" CXXINTERP_ARCH_KEY)
endif()

if(CXXINTERP_ARCH_KEY STREQUAL "x64")
    set(CXXINTERP_X86_ISA "AVX2" CACHE STRING "Target x86-64 SIMD instruction set (AVX512, AVX2, or SSE2)")
    set_property(CACHE CXXINTERP_X86_ISA PROPERTY STRINGS "AVX512" "AVX2" "SSE2")
    if(NOT CXXINTERP_X86_ISA MATCHES "^(AVX512|AVX2|SSE2)$")
        message(FATAL_ERROR "Unsupported CXXINTERP_X86_ISA='${CXXINTERP_X86_ISA}'. Choose AVX512, AVX2, or SSE2.")
    endif()
endif()

set(_cxxinterp_saved_flags "${CMAKE_REQUIRED_FLAGS}")
if(MSVC)
    set(CMAKE_REQUIRED_FLAGS "${_cxxinterp_msvc_cxx23_flag} /EHsc")
else()
    set(CMAKE_REQUIRED_FLAGS "-std=c++23")
endif()
check_cxx_source_compiles("
#include <expected>
static_assert(__cpp_lib_expected >= 202211L);
int main() {
    std::expected<int, int> val(21);
    auto doubled = val.transform([](int x) { return x * 2; });
    return doubled.value_or(0) == 42 ? 0 : 1;
}
" CXXINTERP_HAS_STD_EXPECTED)
set(CMAKE_REQUIRED_FLAGS "${_cxxinterp_saved_flags}")

if(NOT CXXINTERP_HAS_STD_EXPECTED)
    message(FATAL_ERROR "C++23 std::expected with monadic transform is required")
endif()
