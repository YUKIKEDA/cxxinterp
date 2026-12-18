# 退化した 3D 点群（同一平面・同一直線）の自動射影補間

CAD の断面メッシュ、平面スライス上の計測点、1 本の軌道に沿った 3D プローブ点など、環境空間は 3 次元（$D = 3$）でありながら点群の実効アフィン次元 $K$ が $2$（同一平面）・$1$（同一直線）・$0$（1 点集中）に退化しているデータは実務で頻繁に現れる。このチュートリアルでは、`SubspaceLinearNDInterpolator<3>` を使って退化次元 $K \in \{0, 1, 2, 3\}$ を自動検出し、主成分の正規直交基底へ射影してシームレスに線形補間するプログラムを作る。

背後の `R-SVD`（指数シフト付き Householder QR ＋ 片側 Jacobi SVD）の数理は {doc}`../explanation/subspace-projection` で詳しく解説している。

## 作るもの

`degenerate_subspace_3d.cpp` で次の 4 つを確かめる。

1. 3D 空間内の斜め平面 $z = 0.5x + 0.25y + 1$ 上の 4 点に対し、通常の `LinearNDInterpolator<3>` が `ErrorCode::DegenerateGeometry` を返すことを確認する。
2. 同じ点群を `SubspaceLinearNDInterpolator<3>` に渡すと `affine_dim() == 2` が自動検出され、平面上のクエリが厳密に 2D 線形補間される一方、平面から外れた点が既定の法線許容幅（`normal_tolerance()`）で棄却されることを確認する。
3. `with_normal_tolerance(+infinity)` を使うと、平面に垂直な方向へ値を一定に保つ**直交押し出し**（orthogonal extrusion）として全空間で評価できることを確認する。
4. 同一直線上の 3D 点群（`affine_dim() == 1`）と同一座標の重複点群（`affine_dim() == 0`）でも同じ型・同じ呼び出しのまま 1D 線形補間・定数補間へフォールバックすることを確認する。

## ステップ 1：斜め平面上の 3D 点群と `LinearNDInterpolator<3>` の挙動

```{literalinclude} /../examples/degenerate_subspace_3d.cpp
:language: cpp
:start-after: // [coplanar_data]
:end-before: // [end]
:dedent: 4
```

```{literalinclude} /../examples/degenerate_subspace_3d.cpp
:language: cpp
:start-after: // [linear_nd_fails]
:end-before: // [end]
:dedent: 4
```

4 点すべてが同一平面上にあるため、3 次元の四面体（体積 $> 0$）は 1 つも作れず、`LinearNDInterpolator<3>::create` は `ErrorCode::DegenerateGeometry`（`DegeneracyKind::LowerDimensional`）で失敗する。

## ステップ 2：`SubspaceLinearNDInterpolator<3>` で 2D 射影と法線ゲートを使う

```{literalinclude} /../examples/degenerate_subspace_3d.cpp
:language: cpp
:start-after: // [subspace_2d]
:end-before: // [end]
:dedent: 4
```

- `SubspaceLinearNDInterpolator<3>::create` は `R-SVD` で点群の重心 `origin()` と直交行列 `frame()`（先頭 `K` 行が部分空間の正規直交基底、残り `D - K` 行が直交補空間＝法線基底）を抽出し、`affine_dim() == 2` を検出して内部で `LinearNDInterpolator<2>` を構築する。
- 既定では、平面からの垂直距離が `normal_tolerance()`（入力点の法線残差と広がり・原点丸め誤差から自動算出される薄いスラブ厚）を超える点 `{1.0, 2.0, 2.5}` は `std::nullopt` として安全に棄却される。
- 断面プロファイルを法線方向へ押し出して使いたい場合は、`with_normal_tolerance(std::numeric_limits<double>::infinity())` を呼ぶと法線距離ゲートが無効化され、平面法線 `(-0.5, -0.25, 1.0)` 方向へ大きく離れた `{-9.0, -3.0, 22.0}` でも平面への正射影点 `{1.0, 2.0, 2.0}` の補間値 `25.0` が返る（任意の有限スラブ厚 `with_normal_tolerance(0.05)` なども指定できる）。

## ステップ 3：同一直線（1D）と 1 点集中（0D）への自動フォールバック

点群が 3D 直線上に並んでいる場合（2 点だけの線分を含む）は `affine_dim() == 1` となり、内部で自動的に `Linear1D<double, V>`（定義域外 `Extrapolate::Forbid`）へフォールバックする。すべての点が同一座標に重なっている場合は `affine_dim() == 0` となり、先頭出現点の値を返す。

```{literalinclude} /../examples/degenerate_subspace_3d.cpp
:language: cpp
:start-after: // [collinear_1d]
:end-before: // [end]
:dedent: 4
```

```{literalinclude} /../examples/degenerate_subspace_3d.cpp
:language: cpp
:start-after: // [coincident_0d]
:end-before: // [end]
:dedent: 4
```

もちろん、点群が非退化の 3D 立体分布（`affine_dim() == 3`）であれば、余分な射影を介さず直接 `LinearNDInterpolator<3>` に委譲される。また、`eval_hinted` 用のカーソル `SubspaceHint` は 1D 区間ヒント（`interval`）と N-D 単体ヒント（`simplex`）を 1 つの構造体に統合しているため、実行時にどのランク `K` に落ちても呼び出し側のコードを変える必要がなく、ホットパスでのヒープ確保も常にゼロである。

実行出力は次のようになる。

```{code-block} text
plane affine_dim = 2, val = 25, extruded = 25
line  affine_dim = 1, val = 150
point affine_dim = 0, val = 77
```

## 完全なプログラム

:::{dropdown} ファイル全体を表示する
```{literalinclude} /../examples/degenerate_subspace_3d.cpp
:language: cpp
:linenos:
```
:::

## 学んだこと

退化しうる多次元散布点群に対して `SubspaceLinearNDInterpolator<D, V>` を使うことで、`K = D`（フルランク）から `K = 2`（平面）・`K = 1`（直線）・`K = 0`（1 点）まで単一の API で安全に線形補間でき、`with_normal_tolerance` で「薄いスライス上のみ許可」と「法線方向への直交押し出し」を自在に切り替えられることを確認した。

目的別の実践手順は {doc}`../how-to/index` に進み、{doc}`../how-to/choose-interpolator` や {doc}`../how-to/optimize-performance` を参照してほしい。
