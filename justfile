set windows-shell := ["powershell.exe", "-NoLogo", "-NoProfile", "-Command"]

msvc_cmd := "powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/msvc.ps1"

# Configure, build, and run tests for the current OS.
[windows]
gate: format-check
    {{msvc_cmd}} cmake --preset windows-msvc
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    {{msvc_cmd}} cmake --build --preset windows-debug
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    {{msvc_cmd}} cmake --build --preset windows-release
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    {{msvc_cmd}} ctest --preset windows-debug
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    {{msvc_cmd}} ctest --preset windows-release
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    {{msvc_cmd}} powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/cpp_checks.ps1 lint
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

[unix]
gate: format-check
    cmake --preset linux-debug
    cmake --build --preset linux-debug
    ctest --preset linux-debug
    find src tests -type f -name '*.cpp' | xargs -r clang-tidy -p out/build/linux-debug
    cmake --preset linux-release
    cmake --build --preset linux-release
    ctest --preset linux-release
    cmake --preset linux-sanitize
    cmake --build --preset linux-sanitize
    ctest --preset linux-sanitize

# Check C++ formatting with clang-format.
[windows]
format-check:
    {{msvc_cmd}} powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/cpp_checks.ps1 format-check

[unix]
format-check:
    find include src tests benchmarks -type f \( -name '*.hpp' -o -name '*.cpp' \) | xargs -r clang-format --dry-run --Werror

# Format C++ sources.
[windows]
format:
    {{msvc_cmd}} powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/cpp_checks.ps1 format

[unix]
format:
    find include src tests benchmarks -type f \( -name '*.hpp' -o -name '*.cpp' \) | xargs -r clang-format -i

# Run clang-tidy on compiled C++ translation units.
[windows]
lint:
    {{msvc_cmd}} powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/cpp_checks.ps1 lint

[unix]
lint:
    test -f out/build/linux-debug/compile_commands.json || cmake --preset linux-debug
    find src tests -type f -name '*.cpp' | xargs -r clang-tidy -p out/build/linux-debug

# Build and run benchmarks.
[windows]
bench:
    {{msvc_cmd}} cmake --preset windows-benchmark
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    {{msvc_cmd}} cmake --build --preset windows-benchmark
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    {{msvc_cmd}} out/build/windows-benchmark/benchmarks/Release/cxxinterp_bench.exe

[unix]
bench:
    cmake --preset linux-benchmark
    cmake --build --preset linux-benchmark
    out/build/linux-benchmark/benchmarks/cxxinterp_bench
