# cxxinterp

High-performance C++23 interpolation library providing 1D and N-D interpolators with zero hot-path heap allocations, compile-time dimension and multi-output specialization, Qhull-backed Delaunay triangulation, a cache-optimal SoA bucketed k-d tree, and adaptive OpenMP parallel batch evaluation.

## Features

- **`Linear1D<T, V>`**: 1D piecewise linear interpolation (`float` / `double`, scalar or `std::array<T, M>` outputs) with O(1) evenly-spaced interval guessing, hinted sequential evaluation, and `PPoly<T, V>` conversion (`derivative`, `antiderivative`, `eval_derivative`, `integrate`). Defaults to `Extrapolate::Clamp` (matching `numpy.interp`).
- **`Nearest1D<T, V>`**: 1D nearest (`Nearest`, `NearestUp`, `Previous`, `Next`) interpolation with exact endpoint preservation and four extrapolation modes (`Forbid`, `Clamp`, `Extend`, `Periodic`).
- **`LinearNDInterpolator<D, V>`**: Scattered N-D linear interpolation over Qhull (`libqhull_r`) Delaunay triangulations, using explicit inverse barycentric transforms (`A^-1` with closed-form 1D/2D/3D specialization), snake-ordered jump cells, and hinted coherent simplex walks (`eval_hinted`).
- **`SubspaceLinearNDInterpolator<D, V>`**: Rank-adaptive scattered N-D linear interpolation that extracts an orthonormal affine basis via `R-SVD` (exponent-shifted Householder QR + one-sided Jacobi SVD), projects degenerate coplanar/collinear/coincident point sets onto `K in {0, ..., D}` dimensions without hot-path heap allocations, and gates off-subspace queries via `with_normal_tolerance` (`+infinity` for orthogonal extrusion).
- **`NearestNDInterpolator<D, V>`**: Scattered N-D nearest-neighbor interpolation backed by a custom flat immutable SoA-bucketed k-d tree (16-point leaves, zero-allocation stack traversal, subtree distance-bound pruning), with axis rescaling and optional distance upper bound.
- **Non-throwing API**: All validation and triangulation failures return `std::expected<T, InterpolateError>`; out-of-domain or NaN queries return `std::nullopt` (or caller-provided `fill` in `eval_or` / `eval_batch_into`).
- **Adaptive OpenMP parallelism**: `eval_batch_par` and `eval_batch_into_par` measure leading query cost and dispatch OpenMP chunks only when remaining work justifies thread wake-up, producing results bit-for-bit identical to serial evaluation.
- **Clean public headers**: `include/cxxinterp/` never exposes Qhull, OpenMP, or test/benchmark headers.

## Requirements

- C++23 compiler with `std::expected` (`__cpp_lib_expected >= 202211L`): MSVC 19.44+ (Visual Studio 17.14+), GCC 14+, or Clang 18+
- CMake 3.25+ and Ninja
- vcpkg (`VCPKG_ROOT` set) managing `qhull` (`8.0.2#6`)

## Quickstart

```cpp
#include <cxxinterp/cxxinterp.hpp>

#include <array>
#include <vector>

int main()
{
    // 1D linear and nearest interpolation
    const std::vector<double> x{0.0, 1.0, 3.0};
    const std::vector<double> y{0.0, 10.0, 30.0};
    auto lin1d = cxxinterp::Linear1D<double>::create(x, y).value();
    auto nr1d = cxxinterp::Nearest1D<double>::create(x, y, cxxinterp::NearestKind::Nearest).value();

    const auto v1 = lin1d.eval(0.5);  // 5.0
    const auto v2 = nr1d.eval(2.0);   // 10.0

    // N-D scattered linear and nearest interpolation
    const std::vector<std::array<double, 2>> pts{
        {0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}, {1.0, 1.0},
    };
    const std::vector<double> vals{1.0, 3.0, 4.0, 6.0};
    auto lin_nd = cxxinterp::LinearNDInterpolator<2>::create(pts, vals).value();
    auto nr_nd = cxxinterp::NearestNDInterpolator<2>::create(pts, vals).value();

    const auto v3 = lin_nd.eval({0.25, 0.5});  // 3.0
    const auto v4 = nr_nd.eval({0.9, 0.8});    // 6.0

    // Adaptive parallel batch evaluation
    std::vector<double> batch_out(pts.size());
    (void)lin_nd.eval_batch_into_par(pts, batch_out, 0.0);
    return (v1 && v2 && v3 && v4) ? 0 : 1;
}
```

## Building, Testing, and Benchmarking

Using `just` and CMake Presets (Windows MSVC + Ninja Multi-Config + vcpkg):

```powershell
# Configure, build Debug & Release, and run all tests (unit, allocation-zero, SciPy 1.18 goldens, package install)
just gate

# Format check and clang-tidy static analysis
just format-check
just lint

# Build and run Google Benchmarks
just bench
```

Or with CMake directly:

```powershell
cmake --preset windows-msvc
cmake --build --preset windows-release
ctest --preset windows-release
```

To consume `cxxinterp` from another CMake project after `cmake --install`:

```cmake
find_package(cxxinterp 0.1.0 CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE cxxinterp::cxxinterp)
```

## Benchmarks

Measured with `cxxinterp_bench.exe` (`windows-benchmark` Release build, MSVC 19.52, `/arch:AVX2`, `/fp:precise`, OpenMP enabled) on a 16-logical-core 2.50 GHz x86-64 CPU:

| Benchmark | Setup | Wall Time | Throughput |
|---|---|---:|---:|
| `Linear1D::create` (`N = 10,000`) | 10k points | 47.7 µs | 216.2M pts/s |
| `Linear1D::eval_batch_into` (random) | `N = 10k`, 100k queries | 589 µs (5.89 ns/pt) | 168.4M q/s |
| `Linear1D::eval_batch_into` (sorted) | `N = 10k`, 100k queries | 557 µs (5.57 ns/pt) | 177.8M q/s |
| `Nearest1D::eval_batch_into` (random) | `N = 10k`, 100k queries | 639 µs (6.39 ns/pt) | 155.8M q/s |
| `NearestNDInterpolator<2>::create` | `N = 100,000` | 26.9 ms | 3.70M pts/s |
| `NearestNDInterpolator<2>::eval_batch_into` (serial) | `N = 100k`, 100k queries | 26.7 ms (267 ns/pt) | 3.78M q/s |
| `NearestNDInterpolator<2>::eval_batch_into_par` | `N = 100k`, 100k queries | 2.67 ms (26.7 ns/pt) | 39.3M q/s |
| `NearestNDInterpolator<3>::eval_batch_into` (serial) | `N = 100k`, 100k queries | 38.0 ms (380 ns/pt) | 2.64M q/s |
| `NearestNDInterpolator<3>::eval_batch_into_par` | `N = 100k`, 100k queries | 3.71 ms (37.1 ns/pt) | 29.7M q/s |
| `LinearNDInterpolator<2>::create` (Qhull) | `N = 10,000` | 23.1 ms | 468k pts/s |
| `LinearNDInterpolator<2>::eval_batch_into` (serial) | `N = 10k`, 100k queries | 5.24 ms (52.4 ns/pt) | 18.9M q/s |
| `LinearNDInterpolator<2>::eval_batch_into_par` | `N = 10k`, 100k queries | 574 µs (5.74 ns/pt) | 179.2M q/s |
| `LinearNDInterpolator<3>::create` (Qhull) | `N = 10,000` | 119.4 ms | 87.3k pts/s |
| `LinearNDInterpolator<3>::eval_batch_into` (serial) | `N = 10k`, 100k queries | 16.0 ms (160 ns/pt) | 6.25M q/s |
| `LinearNDInterpolator<3>::eval_batch_into_par` | `N = 10k`, 100k queries | 1.51 ms (15.1 ns/pt) | 66.4M q/s |

## Documentation

Japanese user documentation structured along [Diátaxis](https://diataxis.fr/) (Tutorials, How-To Guides, API & Technical Reference, and Explanations) lives under [`docs/ja/`](docs/ja/index.md) and is built with **Doxygen + Breathe + Sphinx (Furo + MyST)**:

```bash
python -m pip install -r docs/requirements.txt
doxygen docs/Doxyfile
python tools/docs/gen_api_reference.py
python -X utf8 tools/qa/doc_api_coverage.py
python -m sphinx -b html -W --keep-going -c docs -D language=ja docs/ja out/docs/html/ja
```

Every code snippet included from [`docs/examples/`](docs/examples/CMakeLists.txt) is compiled and executed as an automated CTest target (`-DCXXINTERP_BUILD_EXAMPLES=ON`).

## License

Apache-2.0. See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
