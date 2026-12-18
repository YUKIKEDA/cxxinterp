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
    find src tests docs/examples -type f -name '*.cpp' | xargs -r clang-tidy -p out/build/linux-debug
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
    find include src tests benchmarks docs/examples -type f \( -name '*.hpp' -o -name '*.cpp' \) | xargs -r clang-format --dry-run --Werror

# Format C++ sources.
[windows]
format:
    {{msvc_cmd}} powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/cpp_checks.ps1 format

[unix]
format:
    find include src tests benchmarks docs/examples -type f \( -name '*.hpp' -o -name '*.cpp' \) | xargs -r clang-format -i

# Run clang-tidy on compiled C++ translation units.
[windows]
lint:
    {{msvc_cmd}} powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/cpp_checks.ps1 lint

[unix]
lint:
    test -f out/build/linux-debug/compile_commands.json || cmake --preset linux-debug
    find src tests docs/examples -type f -name '*.cpp' | xargs -r clang-tidy -p out/build/linux-debug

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

# Verify public header Doxygen hygiene, path cleanliness, and relative Markdown links.
doc-check:
    python -X utf8 tools/qa/doc_check.py

# Generate Doxygen XML for public headers (consumed by Breathe and doc_api_coverage.py).
docs-xml:
    python -X utf8 -c "import pathlib; pathlib.Path('out/docs/doxygen').mkdir(parents=True, exist_ok=True)"
    doxygen docs/Doxyfile

# Regenerate the Breathe-backed API reference pages under docs/ja/reference/api/.
docs-api:
    python -X utf8 tools/docs/gen_api_reference.py

# Build the Japanese Sphinx documentation site with warnings treated as errors.
[windows]
docs: docs-xml docs-api
    if (Test-Path 'out/docs-venv/Scripts/python.exe') { out/docs-venv/Scripts/python.exe -m sphinx -b html -W --keep-going -c docs -D language=ja docs/ja out/docs/html/ja } else { python -m sphinx -b html -W --keep-going -c docs -D language=ja docs/ja out/docs/html/ja }

[unix]
docs: docs-xml docs-api
    python3 -m sphinx -b html -W --keep-going -c docs -D language=ja docs/ja out/docs/html/ja

# Verify every public API symbol and header is covered by the Japanese documentation.
docs-coverage: docs-xml
    python -X utf8 tools/qa/doc_api_coverage.py

# Build and run documentation example programs against an installed cxxinterp package.
[windows]
docs-examples:
    powershell.exe -NoLogo -NoProfile -ExecutionPolicy Bypass -File tools/dev/build_examples.ps1
