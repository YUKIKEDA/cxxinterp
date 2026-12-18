# 設計原則

このページでは、cxxinterp の公開 API と内部アーキテクチャを貫く設計原則と、それぞれの選択に伴うトレードオフを説明する。

## 1. エラーは例外ではなく値で返す

cxxinterp のすべての関数は、API 境界を越えて C++ 例外を投げない。

- 入力データの不備や幾何的な単体分割失敗は `std::expected<T, InterpolateError>` で理由つきで返す。
- クエリ評価時の定義域外（凸包外・法線許容外・`Extrapolate::Forbid`・`NaN` クエリ）は `std::optional<V>` の `std::nullopt`（または `eval_or` / `eval_batch_into` の `fill` 値）で返す。

数値計算ライブラリにおいて「センサー値に `NaN` が混じっていた」「点群がたまたま一直線に並んでいた」「クエリが凸包の外に出た」というのは異常事態ではなく、通常のデータ処理フローの一部である。戻り値の型にそれが明示され `[[nodiscard]]` が付いていることで、検査漏れはコンパイル時に検出でき、`-fno-exceptions` 環境やホットループでもゼロコストで扱える。

## 2. 不正な状態の補間器を作らせない

どの補間器クラスもデフォルトコンストラクタや未検証の生コンストラクタを公開せず、検証つき静的ファクトリ（`create`・`from_owned`・`rescaled`・`rescaled_from_owned`）だけを公開している。

- **構築できた時点で不変条件が成立している**：存在する `Linear1D` は必ず 2 点以上の狭義単調増加節点と有限な傾きを持ち、存在する `LinearNDInterpolator` は必ず有効な Delaunay メッシュと有限な重心変換行列を持つ。したがって `eval` の中で毎回「初期化済みか」「節点が空でないか」を検査する必要がない。
- **設定変更は非破壊コピー（または右辺値ムーブ）**：`with_extrapolate`・`with_simplex_tolerance`・`with_normal_tolerance`・`with_distance_bound` は元のインスタンスを書き換えず、新しい設定を持つインスタンスを返す（右辺値 `&&` オーバーロードでは内部バッファをムーブしてコピーを省く）。
- **閉じた型集合を C++20/23 コンセプトで制約**：座標スカラーは `Scalar`（`float` または `double`）、出力値は `Value`（`T` または `std::array<T, M>`）で制約されており、非対応の型を渡すとテンプレート内部の深いエラーではなく呼び出し箇所のコンセプト制約エラーとして即座に報告される。

## 3. 所有権とメモリ確保を呼び出し側が選べる

| パターン | 用いる API | メモリ確保の振る舞い |
|---|---|---|
| スパンを渡して安全にコピー構築 | `create(x, y)` / `rescaled(pts, vals)` | 入力 `std::span` を読み取り、内部の `std::vector` へ 1 回コピーする。呼び出し直後に元バッファを破棄してよい |
| 既存の `std::vector` の所有権を移す | `from_owned(std::move(x), std::move(y))` | 検証を通過したベクタをそのままムーブ格納し、配列コピーを省く |
| 手軽にバッチ結果を受け取る | `eval_batch(queries)` / `eval_batch_par(queries)` | 結果の `std::vector<std::optional<Output>>` を 1 回確保して返す |
| ループ内で確保ゼロで評価する | `eval_batch_into(queries, out, fill)` / `eval_batch_into_par(...)` | 呼び出し側が用意した `out` スパンへ直接書き込み、ヒープ確保を一切行わない |

## 4. 公開ヘッダからサードパーティ依存を完全に隔離する

`include/cxxinterp/` 以下の公開ヘッダは、C++ 標準ライブラリと `cxxinterp` 自身のヘッダしかインクルードしない。

```{mermaid}
flowchart LR
  subgraph app ["利用者のアプリケーション"]
    H["include/cxxinterp/*.hpp<br/>(C++23 標準ライブラリの型のみ)"]
  end
  subgraph lib ["libcxxinterp (静的ライブラリ)"]
    API["内部ブリッジ (delaunay.hpp / parallel.cpp)"] --> Q["Qhull (libqhull_r)"]
    API --> O["OpenMP ランタイム"]
  end
  H --> API
```

C 言語マクロやグローバルな型定義を多数持つ `<libqhull_r/qhull_ra.h>` や `<omp.h>` は `src/scattered/qhull_delaunay.cpp` と `src/core/parallel.cpp` の翻訳単位内に完全に閉じ込められている。これにより、利用側のコードでマクロ衝突やコンパイル時間増大が起きず、将来バックエンド実装を差し替えても公開ソース互換性が保たれる。この隔離ルールは `cmake/CheckPublicHeaders.cmake` によって毎回のテストと CI で自動検査される。

## 5. モジュール構成と単方向の依存関係

ライブラリは 3 つの論理レイヤに分かれており、上位モジュールから下位モジュールへの単方向依存のみを持つ（循環依存はない）。

```{mermaid}
flowchart LR
  core["core<br/>InterpolateError, Extrapolate,<br/>Scalar, Value, Hint,<br/>InterpolatorConcept / Base"]
  oned["oned<br/>PPoly, Linear1D, Nearest1D"]
  scattered["scattered<br/>LinearNDInterpolator,<br/>NearestNDInterpolator,<br/>SubspaceLinearNDInterpolator"]

  core --> oned
  core --> scattered
  oned -->|"1D 射影バックエンド (K = 1)"| scattered
```

| モジュール | 役割 | 対応リファレンス |
|---|---|---|
| `cxxinterp/core` | エラー値、外挿列挙型、スカラー／多出力コンセプト、1D 探索エンジン、CRTP バッチ評価基底 | {doc}`../reference/api/core` |
| `cxxinterp/oned` | 1D 区分多項式 `PPoly`（微積分）、区分線形 `Linear1D`、最近傍・階段 `Nearest1D` | {doc}`../reference/api/oned` |
| `cxxinterp/scattered` | $D$ 次元 Delaunay 線形補間、SoA バケット k-d 木最近傍補間、`R-SVD` ランク適応部分空間線形補間 | {doc}`../reference/api/scattered` |

## 設計上のトレードオフ

| 設計判断 | 得られる利点 | 利用者にとっての代償 |
|---|---|---|
| `std::expected` / `std::optional` による非例外 API | 例外無効環境対応、失敗経路が型に現れる、ホットパスが軽量 | 構築時に `*res` 取り出し前の検査が必要 |
| 構築時の明示逆行列 $[A^{-1}, x_0]$ と k-d 木前計算 | クエリ評価が積和演算のみで極めて速く、完全にスレッドセーフ | 1 回しかクエリしない使い捨て用途では構築コストの比重が高い |
| 出力値型 `V` を `T` と `std::array<T, M>` に封印 | ヒープ確保ゼロのまま複数チャンネルを単一探索で SIMD 親和的に補間できる | 実行時にチャンネル数が変わる `std::vector<T>` 出力は直接 `V` に指定できない（チャンネルごとのバッチか固定長チャンクに分ける） |
| 静的ライブラリ＋サードパーティ非公開 | マクロ汚染ゼロ、インライン最適化が効く | バージョン更新やコンパイラ変更時は再ビルドが必要 |
