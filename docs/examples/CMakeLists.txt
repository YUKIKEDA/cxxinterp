# SPDX-License-Identifier: Apache-2.0
# Example programs included verbatim by the user documentation (docs/ja).
#
# Two ways to build:
#   1. In-tree:     cmake ... -DCXXINTERP_BUILD_EXAMPLES=ON   (registers CTest example.* tests)
#   2. Stand-alone: cmake -S docs/examples -B <dir> -DCMAKE_PREFIX_PATH=<install prefix>
if(NOT PROJECT_NAME STREQUAL "cxxinterp")
    cmake_minimum_required(VERSION 3.25)
    project(cxxinterp_examples LANGUAGES CXX)
    include(CTest)
    if(MSVC AND NOT DEFINED CMAKE_CXX23_STANDARD_COMPILE_OPTION)
        include(CheckCXXCompilerFlag)
        check_cxx_compiler_flag("/std:c++23" _cxxinterp_ex_has_std_cxx23)
        if(_cxxinterp_ex_has_std_cxx23)
            set(CMAKE_CXX23_STANDARD_COMPILE_OPTION "/std:c++23")
            set(CMAKE_CXX23_EXTENSION_COMPILE_OPTION "/std:c++23")
        else()
            set(CMAKE_CXX23_STANDARD_COMPILE_OPTION "/std:c++23preview")
            set(CMAKE_CXX23_EXTENSION_COMPILE_OPTION "/std:c++23preview")
        endif()
    endif()
    find_package(cxxinterp CONFIG REQUIRED)
    set(CMAKE_CXX_STANDARD 23)
    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    set(CMAKE_CXX_EXTENSIONS OFF)
endif()

file(GLOB CXXINTERP_EXAMPLE_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")
foreach(_src IN LISTS CXXINTERP_EXAMPLE_SOURCES)
    get_filename_component(_name "${_src}" NAME_WE)
    add_executable(cxxinterp_example_${_name} "${_src}")
    set_target_properties(cxxinterp_example_${_name} PROPERTIES OUTPUT_NAME "${_name}")
    target_compile_features(cxxinterp_example_${_name} PRIVATE cxx_std_23)
    target_link_libraries(cxxinterp_example_${_name} PRIVATE cxxinterp::cxxinterp)
    if(MSVC)
        target_compile_options(cxxinterp_example_${_name} PRIVATE /W4 /WX /permissive- /utf-8 /EHsc)
    else()
        target_compile_options(cxxinterp_example_${_name} PRIVATE
            -Wall -Wextra -Wpedantic -Werror
            $<$<CXX_COMPILER_ID:Clang>:-Wno-defaulted-function-deleted>
        )
    endif()
    add_test(NAME example.${_name} COMMAND $<TARGET_FILE:cxxinterp_example_${_name}>)
    set_tests_properties(example.${_name} PROPERTIES LABELS "integration" TIMEOUT 120
        WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
    if(WIN32)
        if(CXXINTERP_WINDOWS_DEBUG_DLL_DIRS)
            foreach(_dll_dir IN LISTS CXXINTERP_WINDOWS_DEBUG_DLL_DIRS)
                set_property(TEST example.${_name} APPEND PROPERTY
                    ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<$<CONFIG:Debug>:${_dll_dir}>"
                )
            endforeach()
        endif()
        if(CXXINTERP_WINDOWS_RELEASE_DLL_DIRS)
            foreach(_dll_dir IN LISTS CXXINTERP_WINDOWS_RELEASE_DLL_DIRS)
                set_property(TEST example.${_name} APPEND PROPERTY
                    ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:$<$<NOT:$<CONFIG:Debug>>:${_dll_dir}>"
                )
            endforeach()
        endif()
    endif()
endforeach()
