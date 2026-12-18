# 互換性

cxxinterp がサポートするツールチェーン、バージョン番号と API 安定性の方針、ABI と数値再現性の契約、およびライセンスについてまとめる。

## 対応ツールチェーンと CI 検証環境

| 項目 | 対応・CI 常時検証済み | 非対応または未検証 |
|---|---|---|
| C++ 言語標準 | C++23（`std::expected` のモナド操作、`std::span`、`std::format`、`std::ranges::iota`） | C++20 以前 |
| Windows コンパイラ | MSVC 19.44 以降（Visual Studio 2022 17.14 以降、`windows-2025` で Debug / Release 検証） | MSVC 19.43 以前（構成時に拒否） |
| Linux コンパイラ | GCC 14 以降（`ubuntu-24.04` で Debug / Release / ASan+UBSan / `clang-tidy` 検証） | GCC 12 以前 |
| Clang | `libc++` 20+ または `libstdc++` 14+ と組み合わせればビルド可能 | 公式 CI マトリクス外 |
| アーキテクチャ | x86-64（既定 `AVX2`、`AVX512` / `SSE2` 選択可） | ARM64（CMake 上の分岐は存在するが CI 未検証） |
| ビルドシステム | CMake 3.25 以降 + Ninja + vcpkg マニフェストモード | その他ジェネレーターは未検証 |

## バージョニングと API 安定性

cxxinterp はセマンティックバージョニング `MAJOR.MINOR.PATCH` を採用している。現在のリリース系列は `0.1.x` である。

:::{important}
バージョン `1.0.0` 未満（`0.x` 系列）はプレ 1.0 リリースであり、マイナーバージョン更新時に API や既定パラメータを見直す可能性がある。CMake の `cxxinterpConfigVersion.cmake` は `SameMinorVersion` 互換に設定されているため、`find_package(cxxinterp 0.1.0 CONFIG REQUIRED)` は `0.1.x` のみを受け入れ、`0.2.0` や `1.0.0` を誤ってリンクしないよう保護する。
:::

バージョン `0.x` の段階でも、次の基本契約は維持される。

- **例外を投げない公開境界**：構築・バッチ書き込みエラーは `std::expected<..., InterpolateError>`、クエリ定義域外は `std::optional<V>` で返す。
- **ホットパスのヒープ確保ゼロ**：評価関数群（`eval`・`eval_hinted`・`eval_or`・`eval_batch_into`・`eval_batch_into_par`）は動的メモリ確保を行わない。
- **公開ヘッダのサードパーティ完全隔離**：`include/cxxinterp/` は C++ 標準ライブラリ以外のヘッダを一切インクルードしない。

## ABI に関する注意

cxxinterp は C++ テンプレートを中心とする**静的ライブラリ**であり、コンパイラバージョンや Debug/Release 構成をまたぐバイナリ ABI 互換性は提供しない。利用側のアプリケーションと同じコンパイラ・同じ C++ 標準ライブラリ・同じランタイム構成（Windows の `/MD` vs `/MDd` 等）でビルドしてリンクすること。また、OpenMP 有効でビルドした `cxxinterp` をリンクする場合は、`cxxinterpConfig.cmake` が自動で `find_dependency(OpenMP COMPONENTS CXX)` を要求する。

## 数値互換性と決定性

- **直列と並列のビット完全一致**：同一ビルド・同一入力に対して、`eval_batch_into`（直列）と `eval_batch_into_par`（OpenMP 並列）はスレッド数によらずビット単位で同一の IEEE-754 浮動小数点値を出力する。
- **SciPy / NumPy とのゴールデン検証**：`tests/verification/golden_test.cpp` により、NumPy `interp` および SciPy `interp1d` / `PPoly` / `LinearNDInterpolator` / `NearestNDInterpolator` の基準出力との数値一致（機械イプシロン定数倍以内）を全プラットフォームの CI で常時検証している。

## ライセンスと第三者ソフトウェア

cxxinterp 本体は **Apache License 2.0** で提供される。内部リンクする `libqhull_r`（Qhull ライセンス）およびテスト・ベンチマーク依存ライブラリの著作権表示と許諾条件は、リポジトリ直下およびインストール先 `share/cxxinterp/` の `LICENSE` と `THIRD_PARTY_NOTICES.md` に収録されている。
