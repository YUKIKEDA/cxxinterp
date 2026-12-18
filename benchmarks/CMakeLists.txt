# SPDX-License-Identifier: Apache-2.0
find_package(benchmark CONFIG REQUIRED)

add_executable(cxxinterp_bench
    interp_bench.cpp
)
cxxinterp_configure_target(cxxinterp_bench)
target_link_libraries(cxxinterp_bench PRIVATE
    cxxinterp::cxxinterp
    benchmark::benchmark
)
if(TARGET OpenMP::OpenMP_CXX)
    target_link_libraries(cxxinterp_bench PRIVATE OpenMP::OpenMP_CXX)
endif()
