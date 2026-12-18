# エラーを処理する

cxxinterp は公開 API の境界で例外を一切投げない。構築やバッチ書き込みなど失敗しうる操作は `std::expected<T, InterpolateError>`（または `std::expected<void, InterpolateError>`）を返し、単点評価で定義域外や `NaN` になった場合は `std::optional<V>` の `std::nullopt` を返す。このガイドでは、失敗の検査、構造化ペイロードの読み出し、モナド演算による退化ジオメトリからの自動フォールバック手順を示す。全コードの一覧は {doc}`../reference/error-codes` にある。

## `std::expected` と `std::optional` の役割分担

cxxinterp では、2 種類の「値が存在しない結果」を明確に使い分けている。

- **`std::expected<T, InterpolateError>`**：前提条件違反や幾何的な構築失敗（点数不足、配列長不一致、`NaN`/`Inf` 混入、未ソート、重複節点、不正パラメータ、単体分割不能）。理由を表す `InterpolateError` を伴う。
- **`std::optional<V>`**：正常に構築された補間器に対するクエリ単位の定義域外（`Extrapolate::Forbid`、Delaunay 凸包外、法線許容幅外、距離上限超過、またはクエリ座標の `NaN`）。ホットパスで何百万回も起こりうる通常の分岐であり、エラー生成コストゼロで `std::nullopt` を返す（既定値で埋めたい場合は `eval_or(pt, fill)` を使う）。

:::{warning}
失敗した `std::expected` に対して `.value()` を呼ぶと、C++ 標準ライブラリが `std::bad_expected_access<InterpolateError>` 例外を投げる。例外を使わないコードでは必ず `if (!res)` で検査してから `*res` で値を取り出すこと。
:::

## エラーコードで分岐する

`InterpolateError::code()` は `ErrorCode` 列挙型を返す。ログ出力用の文字列は `message()`（`std::string` を都度フォーマットして返すため、寿命切れによるダングリングビューの心配はない）で取得し、プログラム上の分岐は必ず `code()` や構造化アクセサで行う。

```{literalinclude} /../examples/handle_errors.cpp
:language: cpp
:start-after: // [switch_code]
:end-before: // [end]
```

## よくある入力エラーと構造化ペイロードの取得

`InterpolateError` はヒープ確保を持たない `constexpr` 値型であり、エラー種別に応じた問題箇所のインデックスや期待サイズを `std::optional` アクセサで保持している。

```{literalinclude} /../examples/handle_errors.cpp
:language: cpp
:start-after: // [common_errors]
:end-before: // [end]
:dedent: 4
```

- `InsufficientPoints`：`required()` で必要最小点数、`actual()` で渡された点数が読める。
- `LengthMismatch`：`expected()` と `actual()` で長さが食い違った 2 つのバッファ長が読める。
- `NonFinite` / `NotSorted`：`index()` で問題が見つかった最初の要素添字が読める。
- `DuplicatePoints`：`first()` と `second()` で重複していた節点の添字ペアが読める。
- `InvalidParameter`：`param_name()`・`param_reason()`（`ParamReasonKind`：`TooLarge`・`TooSmall`・`NonFinite`・`Unsupported`・`NotPositive`・`Negative`）・および境界超過時は `param_bound()` が読める。
- `DegenerateGeometry`：`degeneracy()`（`DegeneracyKind::LowerDimensional` または `NumericalLimit`）と、低次元退化時は `affine_dim()` が読める。

## `DegenerateGeometry` を判別して部分空間補間へ自動回復する

エラーコード `code()` と退化種別 `degeneracy()` を検査することで、想定された退化ケースだけを安全にフォールバックし、それ以外の入力不備（`NonFinite` や `LengthMismatch` など）は `std::unexpected` でそのまま呼び出し元へ伝播できる（`std::expected::or_else` / `transform` を使ったモナディックな連鎖も同じ条件分岐で記述できる）。たとえば `LinearNDInterpolator<3>` が `DegenerateGeometry`（`LowerDimensional`）を返したときだけ `SubspaceLinearNDInterpolator<3>` にフォールバックする処理は次のように書ける。

```{literalinclude} /../examples/handle_errors.cpp
:language: cpp
:start-after: // [fallback_coplanar]
:end-before: // [end]
:dedent: 4
```

## 静的ファクトリで独自の検証エラーを返す

自分のラッパー関数で `InterpolateError` を返したい場合は、ライブラリ内部と同じ `constexpr` 静的ファクトリをそのまま利用できる。

```{literalinclude} /../examples/handle_errors.cpp
:language: cpp
:start-after: // [factories]
:end-before: // [end]
:dedent: 4
```

実行すると次の出力が得られる。

```{code-block} text
InsufficientPoints: insufficient points: required 2, got 1
NotSorted at index 2
recovered coplanar eval = 2.5
```

## 完全なプログラム

:::{dropdown} ファイル全体を表示する
```{literalinclude} /../examples/handle_errors.cpp
:language: cpp
:linenos:
```
:::
