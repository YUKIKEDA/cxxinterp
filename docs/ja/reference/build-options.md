# ビルドオプション

cxxinterp をソースからビルドするときに設定できる項目の一覧である。必要な環境、CMake オプションとプリセット、固定された依存ライブラリ、コンパイラフラグ、SIMD 命令セット、OpenMP、インストール生成物を取り上げる。利用側プロジェクトへの組み込み手順は {doc}`../how-to/install-and-link` を参照。

## 必要な環境

| 要件 | 版 | 備考 |
|---|---|---|
| C++ コンパイラ | C++23（`std::expected` のモナド操作 `transform` を含む） | MSVC 19.44 以降（Visual Studio 17.14 以降）、または GCC 14 以降 |
| CMake | 3.25 以降 | `CMP0141 NEW`（MSVC 埋め込みデバッグ情報対応） |
| ビルドツール | Ninja | Linux は `Ninja`、Windows は `Ninja Multi-Config` |
| vcpkg | 環境変数 `VCPKG_ROOT` が指すチェックアウト | マニフェストモード（`vcpkg.json` の `builtin-baseline` と `overrides` で版を固定） |

構成時に `cmake/CompilerPolicy.cmake` が `__cpp_lib_expected >= 202211L` と `std::expected::transform` のコンパイル検査を行い、満たさないツールチェーンは即座にエラーで停止する。

## CMake オプション

| オプション | 既定値 | 効果 |
|---|---|---|
| `CXXINTERP_BUILD_TESTS` | トップレベルプロジェクトなら `ON`、それ以外は `OFF` | GoogleTest による単体・ゼロアロケーション・SciPy ゴールデン検証テストをビルドする（`BUILD_TESTING=ON` と vcpkg フィーチャー `tests` も必要） |
| `CXXINTERP_BUILD_BENCHMARKS` | `OFF` | Google Benchmark ベンチマーク実行ファイル `cxxinterp_bench` をビルドする（vcpkg フィーチャー `benchmarks` が必要） |
| `CXXINTERP_BUILD_EXAMPLES` | `OFF`（テスト用プリセットでは `ON`） | `docs/examples/*.cpp` のドキュメントサンプルをビルドし、CTest の `example.*` として登録する |
| `CXXINTERP_INSTALL` | トップレベルなら `ON`、それ以外は `OFF` | `cmake --install` 規則と `cxxinterpConfig.cmake` パッケージ一式を生成する |
| `CXXINTERP_X86_ISA` | `AVX2` | x86-64 での SIMD 命令セット階層。`AVX512`、`AVX2`、`SSE2` のいずれか |

## プリセット一覧

`CMakePresets.json` は次の構成・ビルド・テストプリセットを定義している。

| 構成プリセット | OS | ジェネレーター / コンパイラ | 内容 |
|---|---|---|---|
| `windows-msvc` | Windows | `Ninja Multi-Config` / `cl` | `Debug` と `Release` のマルチ構成。ビルド・テストプリセットは `windows-debug` と `windows-release` |
| `windows-benchmark` | Windows | `Ninja Multi-Config` / `cl` | `CXXINTERP_BUILD_BENCHMARKS=ON`、`BUILD_TESTING=OFF` |
| `linux-debug` | Linux | `Ninja` / `g++-14` | `Debug` 構成 + `compile_commands.json` 出力 |
| `linux-release` | Linux | `Ninja` / `g++-14` | `Release` 構成 |
| `linux-sanitize` | Linux | `Ninja` / `g++-14` | `RelWithDebInfo` + `-fsanitize=address,undefined -fno-omit-frame-pointer` |
| `linux-benchmark` | Linux | `Ninja` / `g++-14` | `Release` + `CXXINTERP_BUILD_BENCHMARKS=ON` |

## 依存ライブラリ

依存ライブラリはすべて静的ライブラリ `cxxinterp` の `PRIVATE` リンク依存またはテスト・ベンチマーク専用であり、公開ヘッダには一切露出しない。

| 依存ライブラリ | 固定版 (`vcpkg.json`) | スコープ | 用途 |
|---|---|---|---|
| Qhull（`Qhull::qhull_r`） | `8.0.2#6` | 本体 `PRIVATE`（必須） | リエントラントな $D$ 次元 Delaunay 単体分割 |
| OpenMP（`OpenMP::OpenMP_CXX`） | コンパイラ付属 | 本体 `PRIVATE`（任意） | `eval_batch_par` / `eval_batch_into_par` の適応的並列チャンク評価 |
| GoogleTest（`gtest`） | `1.18.0` | `tests` フィーチャーのみ | 単体・境界・アロケーション・ゴールデンテスト |
| nlohmann/json（`nlohmann-json`） | `3.12.0` | `tests` フィーチャーのみ | SciPy / NumPy ゴールデン JSON フィクスチャの読込 |
| Google Benchmark（`benchmark`） | `1.9.5` | `benchmarks` フィーチャーのみ | `benchmarks/interp_bench.cpp` のスループット計測 |

## コンパイラフラグと浮動小数点ポリシー

| コンパイラ | 適用オプション（`PRIVATE`） |
|---|---|
| MSVC | `/std:c++23`（または `/std:c++23preview`） `/W4 /WX /permissive- /utf-8 /EHsc /fp:precise /bigobj`（`/utf-8` は `PUBLIC`） |
| GCC / Clang | `-std=c++23 -Wall -Wextra -Wpedantic -Werror -Wconversion -Wsign-conversion -fno-fast-math -ffp-contract=fast` |

`NaN`・`±Infinity` の検出と IEEE-754 の丸め規則を守るため、MSVC では `/fp:precise`、GCC/Clang では `-fno-fast-math` を強制している。

## SIMD 命令セット（`CXXINTERP_X86_ISA`）

| 設定値 | MSVC | GCC / Clang |
|---|---|---|
| `AVX512` | `/arch:AVX512` | `-mavx512f -mavx512dq -mavx512vl -mfma` |
| `AVX2`（既定） | `/arch:AVX2` | `-mavx2 -mfma` |
| `SSE2` | 追加フラグなし（x86-64 ベースライン） | 追加フラグなし |

## `cmake --install` の生成物

| インストール先パス | 内容 |
|---|---|
| `include/cxxinterp/` | 全公開ヘッダ（`*.hpp`） |
| `lib/cxxinterp.lib` または `lib/libcxxinterp.a` | 静的ライブラリ |
| `lib/cmake/cxxinterp/` | `cxxinterpConfig.cmake`、`cxxinterpConfigVersion.cmake`（`SameMinorVersion`）、`cxxinterpTargets.cmake` |
| `share/cxxinterp/` | `LICENSE`（Apache-2.0）と `THIRD_PARTY_NOTICES.md` |
