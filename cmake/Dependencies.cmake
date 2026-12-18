# SPDX-License-Identifier: Apache-2.0
find_package(Qhull CONFIG REQUIRED)
find_package(OpenMP COMPONENTS CXX)

set(CXXINTERP_WINDOWS_RUNTIME_DLL_DIRS "")
set(CXXINTERP_WINDOWS_DEBUG_DLL_DIRS "")
set(CXXINTERP_WINDOWS_RELEASE_DLL_DIRS "")

if(WIN32 AND DEFINED VCPKG_INSTALLED_DIR AND NOT "${VCPKG_INSTALLED_DIR}" STREQUAL ""
   AND DEFINED VCPKG_TARGET_TRIPLET AND NOT "${VCPKG_TARGET_TRIPLET}" STREQUAL "")
    set(_vcpkg_rel_bin "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/bin")
    set(_vcpkg_dbg_bin "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/debug/bin")
    if(EXISTS "${_vcpkg_rel_bin}")
        get_filename_component(_real_rel "${_vcpkg_rel_bin}" REALPATH)
        list(APPEND CXXINTERP_WINDOWS_RELEASE_DLL_DIRS "${_real_rel}")
    endif()
    if(EXISTS "${_vcpkg_dbg_bin}")
        get_filename_component(_real_dbg "${_vcpkg_dbg_bin}" REALPATH)
        list(APPEND CXXINTERP_WINDOWS_DEBUG_DLL_DIRS "${_real_dbg}")
    endif()
endif()
