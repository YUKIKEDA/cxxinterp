# cxxinterp をインストールしてプロジェクトにリンクする

cxxinterp をソースからビルドしてインストールし、自分の CMake プロジェクトから使う手順を示す。インストール済みパッケージを `find_package` で使う方法と、`FetchContent` でソースから直接取り込む方法の両方を扱う。

## 必要なもの

| 必要なもの | バージョン | 備考 |
|---|---|---|
| C++ コンパイラ | `std::expected` を備えた C++23 | MSVC 19.44 以降（Visual Studio 17.14）、または GCC 14 以降 |
| CMake | 3.25 以降 | `CMakePresets.json` は version 6 形式 |
| Ninja | 最近のもの | Linux は `Ninja`、Windows は `Ninja Multi-Config` |
| vcpkg | `VCPKG_ROOT` を設定済み | マニフェストモードで依存ライブラリの版を固定 |
| Qhull (`libqhull_r`) | 8.0.2 | 必須のリエントラント Delaunay 分割バックエンド。公開ヘッダには現れない |
| OpenMP | 任意 | 見つかれば `eval_batch_par` / `eval_batch_into_par` の適応並列評価で使用 |

cxxinterp は**静的ライブラリ**である。`libqhull_r` と OpenMP（およびテスト専用の GoogleTest・nlohmann/json）は実装の詳細であり、`include/cxxinterp/` 以下のどの公開ヘッダもこれらをインクルードしない（CI の `CheckPublicHeaders.cmake` で常時検証している）。

## ソースからビルドしてインストールする

::::{tab-set}

:::{tab-item} Linux（GCC 14）
```{code-block} sh
cmake --preset linux-release
cmake --build --preset linux-release
ctest --preset linux-release
cmake --install out/build/linux-release --prefix /path/to/prefix
```
:::

:::{tab-item} Windows（MSVC）
通常の PowerShell からリポジトリ同梱の `tools/dev/msvc.ps1` を経由するか、Developer PowerShell で実行する。

```{code-block} powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File tools/dev/msvc.ps1 cmake --preset windows-msvc
powershell.exe -NoProfile -ExecutionPolicy Bypass -File tools/dev/msvc.ps1 cmake --build --preset windows-release
powershell.exe -NoProfile -ExecutionPolicy Bypass -File tools/dev/msvc.ps1 ctest --preset windows-release
powershell.exe -NoProfile -ExecutionPolicy Bypass -File tools/dev/msvc.ps1 cmake --install out/build/windows-msvc --config Release --prefix C:\path\to\prefix
```
:::

::::

インストールすると、`libcxxinterp.a`（または `cxxinterp.lib`）、`include/cxxinterp/` 以下の全ヘッダ、`cxxinterpConfig.cmake` / `cxxinterpConfigVersion.cmake` / `cxxinterpTargets.cmake`、および `LICENSE` と `THIRD_PARTY_NOTICES.md` が配置される。CMake オプションの全一覧は {doc}`../reference/build-options` にある。

## インストール済みパッケージを `find_package` で使う

自分のプロジェクトの `CMakeLists.txt` に次のように書く。

```{code-block} cmake
cmake_minimum_required(VERSION 3.25)
project(my_app LANGUAGES CXX)

find_package(cxxinterp 0.1.0 CONFIG REQUIRED)

add_executable(my_app main.cpp)
target_compile_features(my_app PRIVATE cxx_std_23)
target_link_libraries(my_app PRIVATE cxxinterp::cxxinterp)
```

構成時には、cxxinterp をインストールしたプレフィックスと `Qhull` が見つかるパスを渡す。vcpkg のツールチェーンファイルを併用するのが最も簡単である。

```{code-block} sh
cmake -S . -B build -G Ninja \
  -DCMAKE_TOOLCHAIN_FILE="$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" \
  -DCMAKE_PREFIX_PATH=/path/to/prefix
```

## `FetchContent` で取り込む

外部への事前インストールなしにサブプロジェクトとして組み込む場合は `FetchContent` を使う。

```{code-block} cmake
include(FetchContent)
FetchContent_Declare(
    cxxinterp
    GIT_REPOSITORY https://github.com/YUKIKEDA/cxxinterp.git
    GIT_TAG main
)
FetchContent_MakeAvailable(cxxinterp)

add_executable(my_app main.cpp)
target_link_libraries(my_app PRIVATE cxxinterp::cxxinterp)
```

サブプロジェクトとして取り込まれた場合、`CXXINTERP_BUILD_TESTS`・`CXXINTERP_BUILD_BENCHMARKS`・`CXXINTERP_BUILD_EXAMPLES`・`CXXINTERP_INSTALL` はすべて既定で `OFF` になり、`cxxinterp::cxxinterp` 本体だけがビルドされる。

## ヘッダをインクルードする

全機能を一括で使うなら `cxxinterp/cxxinterp.hpp` をインクルードする。コンパイル時間を最小にしたい場合は必要なヘッダだけを個別にインクルードできる。

```{code-block} cpp
#include <cxxinterp/cxxinterp.hpp>                     // 全公開ヘッダを一括インクルード

#include <cxxinterp/oned/linear.hpp>                   // Linear1D
#include <cxxinterp/oned/nearest.hpp>                  // Nearest1D, NearestKind
#include <cxxinterp/oned/ppoly.hpp>                    // PPoly (微分・積分)
#include <cxxinterp/scattered/linear_nd.hpp>           // LinearNDInterpolator, SimplexHint
#include <cxxinterp/scattered/nearest_nd.hpp>          // NearestNDInterpolator
#include <cxxinterp/scattered/subspace_linear_nd.hpp>  // SubspaceLinearNDInterpolator, SubspaceHint
```

## トラブルシューティング

`Could NOT find Qhull (missing: Qhull_DIR)`
: vcpkg のツールチェーンファイル（`-DCMAKE_TOOLCHAIN_FILE=...`）を指定するか、Qhull のインストール先を `CMAKE_PREFIX_PATH` に追加する。Windows で共有ライブラリ版の `qhull_r.dll` を使う場合は、実行時に `vcpkg_installed/x64-windows/bin` が `PATH` に入っていることも確認する。

`MSVC 19.44+ (Visual Studio 17.14+) is required for C++23 std::expected support`
: Visual Studio 2022 17.14 以降へ更新する。通常の PowerShell からビルドするときに `C1083: Cannot open include file: 'array'` が出る場合は、`cl.exe` の環境変数が未設定なので `tools/dev/msvc.ps1` 経由で CMake を呼び出す。
