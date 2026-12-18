# Third-Party Notices

`cxxinterp` is licensed under the Apache License, Version 2.0 (see [LICENSE](LICENSE)). Third-party libraries and toolchains used by `cxxinterp` remain under their respective licenses:

| Dependency | Pinned Version | License | Scope |
|---|---|---|---|
| Qhull | 8.0.2#6 | Qhull License (permissive BSD-like) | Runtime `PRIVATE` dependency (`Qhull::qhull_r`) for N-D Delaunay triangulation in `LinearNDInterpolator`. Not exposed in public headers (`include/cxxinterp/`). |
| OpenMP | Toolchain runtime | Toolchain license | Runtime `PRIVATE` dependency for adaptive parallel batch evaluation. Not exposed in public headers (`include/cxxinterp/`). |
| GoogleTest | 1.18.0 | BSD-3-Clause | `tests` feature only. Not linked into the `cxxinterp` product library. |
| nlohmann/json | 3.12.0 | MIT | `tests` feature only (SciPy 1.18 golden JSON verification). Not linked into the `cxxinterp` product library. |
| Google Benchmark | 1.9.5 | Apache-2.0 | `benchmarks` feature only. Not linked into the `cxxinterp` product library. |

At CMake configure time, the Qhull copyright file from `share/qhull/copyright` in the active vcpkg tree (when available) can be inspected alongside this notice. Public headers under `include/cxxinterp/` are verified by CMake test `toolchain.public_headers` to contain zero `#include` references to Qhull, OpenMP, or `nlohmann/json`.
