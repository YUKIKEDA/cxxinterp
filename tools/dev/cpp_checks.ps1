# SPDX-License-Identifier: Apache-2.0
param(
    [Parameter(Mandatory = $true)]
    [ValidateSet('format-check', 'format', 'lint')]
    [string]$Mode
)

$ErrorActionPreference = 'Stop'

function Get-CppFiles {
    param([string[]]$Roots)
    $collected = @()
    foreach ($root in $Roots) {
        if (Test-Path $root) {
            $collected += Get-ChildItem -Path $root -Recurse -File -Include *.hpp, *.cpp |
                Select-Object -ExpandProperty FullName
        }
    }
    return $collected
}

if ($Mode -eq 'format-check') {
    $files = Get-CppFiles -Roots @('include', 'src', 'tests', 'benchmarks', 'docs/examples')
    if ($files.Count -eq 0) {
        exit 0
    }
    clang-format --dry-run --Werror @files
    exit $LASTEXITCODE
}

if ($Mode -eq 'format') {
    $files = Get-CppFiles -Roots @('include', 'src', 'tests', 'benchmarks', 'docs/examples')
    if ($files.Count -gt 0) {
        clang-format -i @files
        if ($LASTEXITCODE -ne 0) {
            exit $LASTEXITCODE
        }
    }
    exit 0
}

if ($Mode -eq 'lint') {
    $cc = 'out/build/windows-msvc/compile_commands.json'
    if (-not (Test-Path $cc)) {
        cmake --preset windows-msvc
        if ($LASTEXITCODE -ne 0) {
            exit $LASTEXITCODE
        }
    }
    $tidyDir = 'out/build/windows-msvc/tidy'
    New-Item -ItemType Directory -Force $tidyDir | Out-Null
    $entries = Get-Content -Raw $cc | ConvertFrom-Json
    $filtered = @($entries | Where-Object { $_.output -match '[\\/]Release[\\/]' })
    if ($filtered.Count -eq 0) {
        $filtered = @($entries)
    }
    $filtered | ConvertTo-Json -Depth 4 | Set-Content -Encoding utf8 (Join-Path $tidyDir 'compile_commands.json')

    $sources = Get-ChildItem -Path @('src', 'tests', 'docs/examples') -Recurse -File -Filter *.cpp |
        Select-Object -ExpandProperty FullName
    if ($sources.Count -eq 0) {
        exit 0
    }
    clang-tidy -p $tidyDir --quiet --extra-arg=-Wno-unused-command-line-argument --extra-arg=/std:c++latest @sources
    exit $LASTEXITCODE
}
