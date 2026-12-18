# SPDX-License-Identifier: Apache-2.0
if(NOT DEFINED INCLUDE_DIR OR "${INCLUDE_DIR}" STREQUAL "")
    message(FATAL_ERROR "CheckPublicHeaders.cmake requires INCLUDE_DIR")
endif()

file(GLOB_RECURSE _headers "${INCLUDE_DIR}/*.hpp")
if(NOT _headers)
    message(FATAL_ERROR "No public headers found under ${INCLUDE_DIR}")
endif()

set(_forbidden_patterns
    "#include[ \t]*[<\"][^>\"]*(libqhull|qhull_r|qhull_ra|nlohmann|omp\\.h|gtest|benchmark)"
)

foreach(_hdr IN LISTS _headers)
    file(READ "${_hdr}" _content)
    foreach(_pat IN LISTS _forbidden_patterns)
        if(_content MATCHES "${_pat}")
            message(FATAL_ERROR "Public header '${_hdr}' matched forbidden third-party pattern '${_pat}'")
        endif()
    endforeach()
endforeach()
