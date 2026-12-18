# SPDX-License-Identifier: Apache-2.0
function(cxxinterp_configure_allocation_audit_target target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /GL-)
    else()
        target_compile_options(${target} PRIVATE -fno-lto)
    endif()
endfunction()
