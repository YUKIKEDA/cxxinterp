# エラーコード

失敗しうる cxxinterp の構築関数・バッチ書き込み関数は、すべて `std::expected<T, InterpolateError>`（または `std::expected<void, InterpolateError>`）を返す。このページは、各 `ErrorCode`、下位分類（`ParamReasonKind`・`DegeneracyKind`）、および `InterpolateError` の全インターフェースと診断メッセージ文面を列挙する。定義ヘッダは `cxxinterp/core/error.hpp`。実践的な分岐・回復パターンは {doc}`../how-to/handle-errors` を参照。

## `ErrorCode`

列挙型の基底型は `std::uint8_t` である。数値そのものを外部ファイルへ永続化してはならない。

| コード | 発生条件 | 有効なペイロードのアクセサ | 静的ファクトリ |
|---|---|---|---|
| `InsufficientPoints` | 補間器が要求する最小点数より少ない点しか渡されなかった（1D は 2 点未満、`LinearNDInterpolator<D>` は一意点 $D+1$ 点未満、`NearestNDInterpolator` / `SubspaceLinearNDInterpolator` は 1 点未満）。 | `required()`、`actual()` | `insufficient_points(required, actual)` |
| `LengthMismatch` | 対になる 2 つの入力（座標と値、クエリと出力バッファ、または節点と区分多項式係数）の長さが一致しない。 | `expected()`、`actual()` | `length_mismatch(expected, actual)` |
| `NonFinite` | 入力座標、出力値、または導出された傾き・多項式係数に `NaN` または `±Infinity` が含まれる。 | `index()` | `non_finite(index)` |
| `NotSorted` | 1D 節点座標が狭義単調増加順になっていない（$x_i > x_{i+1}$）。 | `index()` | `not_sorted(index)` |
| `DuplicatePoints` | 隣接する 1D 節点座標が等しい（$x_i == x_{i+1}$）。 | `first()`、`second()` | `duplicate_points(first, second)` |
| `InvalidParameter` | 許容誤差、ランク閾値、微分階数、または点数上限などの設定引数が許容範囲外。 | `param_name()`、`param_reason()`、`param_bound()`（上限・下限超過時） | `invalid_parameter_too_large`、`invalid_parameter_too_small`、`invalid_parameter_non_finite`、`invalid_parameter_not_positive`、`invalid_parameter_negative` |
| `AllocationFailed` | Qhull などのバックエンドでメモリ確保に失敗した。 | `bytes()` | `allocation_failed(bytes)` |
| `DegenerateGeometry` | 散布点群が低次元アフィン部分空間に退化しているか、数値限界によりフル次元 Delaunay 単体分割を構成できない。 | `degeneracy()`、`affine_dim()`（`LowerDimensional` 時） | `lower_dimensional(affine_dim)`、`numerical_limit()` |

## 下位分類

| 列挙型 | 列挙子 | 意味 |
|---|---|---|
| `ParamReasonKind` | `TooLarge`、`TooSmall`、`NonFinite`、`Unsupported`、`NotPositive`、`Negative` | `ErrorCode::InvalidParameter` の失敗理由（基底型 `std::uint8_t`）。 |
| `DegeneracyKind` | `LowerDimensional`、`NumericalLimit` | `ErrorCode::DegenerateGeometry` の内訳。点群のアフィンランクが環境次元 $D$ 未満（同一平面・同一直線など）か、Qhull の数値精度限界かを表す（基底型 `std::uint8_t`）。 |

## `InterpolateError`

`InterpolateError` はヒープ確保を持たない `constexpr` トリビアルコピー可能な値型である。

| メンバ | 戻り値 | 備考 |
|---|---|---|
| `code()` | `ErrorCode` | `constexpr noexcept`。 |
| `required()` | `std::optional<std::size_t>` | `InsufficientPoints` の必要最小点数。それ以外は `std::nullopt`。 |
| `expected()` | `std::optional<std::size_t>` | `LengthMismatch` の期待要素数。 |
| `actual()` | `std::optional<std::size_t>` | `InsufficientPoints` または `LengthMismatch` の実際の要素数。 |
| `index()` | `std::optional<std::size_t>` | `NonFinite` または `NotSorted` が検出された最初の要素添字。 |
| `first()`、`second()` | `std::optional<std::size_t>` | `DuplicatePoints` で等しかった節点添字の組。 |
| `param_name()` | `std::optional<std::string_view>` | `InvalidParameter` を起こした引数名。 |
| `param_reason()` | `std::optional<ParamReasonKind>` | `InvalidParameter` の理由分類。 |
| `param_bound()` | `std::optional<std::size_t>` | `TooLarge` または `TooSmall` の境界値。 |
| `bytes()` | `std::optional<std::size_t>` | `AllocationFailed` が記録した要求バイト数。 |
| `degeneracy()` | `std::optional<DegeneracyKind>` | `DegenerateGeometry` の退化種別。 |
| `affine_dim()` | `std::optional<std::size_t>` | `DegeneracyKind::LowerDimensional` で推定されたアフィン次元。 |
| `message()` | `std::string` | 人間向けの診断文字列を生成して返す。 |
| `operator==` | `bool` | 全フィールドの構造的等価性を比較する（`constexpr noexcept`）。 |

## 診断メッセージ一覧

`message()` の文面は人間・ログ向けであり、将来変更される可能性がある。現在の出力形式は次のとおり。

| ファクトリ呼び出し | `message()` の出力例 |
|---|---|
| `insufficient_points(4, 2)` | `insufficient points: required 4, got 2` |
| `length_mismatch(10, 9)` | `length mismatch: expected 10, got 9` |
| `non_finite(3)` | `non-finite value at index 3` |
| `not_sorted(2)` | `coordinates are not strictly increasing at index 2` |
| `duplicate_points(1, 2)` | `duplicate points at indices 1 and 2` |
| `invalid_parameter_too_large("nu", 64)` | ``invalid parameter `nu`: larger than 64`` |
| `invalid_parameter_too_small("degree", 1)` | ``invalid parameter `degree`: smaller than 1`` |
| `invalid_parameter_non_finite("tolerance")` | ``invalid parameter `tolerance`: not finite`` |
| `invalid_parameter_not_positive("rank_tolerance")` | ``invalid parameter `rank_tolerance`: not above zero`` |
| `invalid_parameter_negative("normal_tolerance")` | ``invalid parameter `normal_tolerance`: negative`` |
| `allocation_failed(4096)` | `an allocation of 4096 bytes failed` |
| `lower_dimensional(2)` | `the points cannot be triangulated: the points lie in an affine subspace of dimension 2` |
| `numerical_limit()` | `the points cannot be triangulated: the exact arithmetic could not be carried out` |
