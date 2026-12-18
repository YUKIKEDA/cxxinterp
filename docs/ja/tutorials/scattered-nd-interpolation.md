# 多次元の散布点補間

このチュートリアルでは、不規則に配置された 2 次元センサー点群に対して Delaunay 三角形分割上の区分線形補間（`LinearNDInterpolator`）と k-d 木による最近傍補間（`NearestNDInterpolator`）を構築し、凸包内外の判定、空間的に連続したクエリのヒント付き高速評価（`SimplexHint`）、軸ごとの物理単位が大きく異なる異方性データの自動スケーリング（`rescaled`）、距離上限付き最近傍探索（`with_distance_bound`）を動かす。

## 作るもの

`scattered_nd_interpolation.cpp` で次の流れを実装する。

1. 平面上の 5 個のセンサー位置 $(x_i, y_i)$ と圧力値 $p_i = 2x_i + 3y_i + 1$ から `LinearNDInterpolator<2>` を構築する。
2. `SimplexHint` を使って凸包内部のクエリを評価し、凸包外の点が `std::nullopt` になることを確認する。
3. 横軸が `[0, 1000]`（m）、縦軸が `[0, 0.001]`（m）のように 6 桁スケールの異なる異方性点群に `rescaled` を適用する。
4. `NearestNDInterpolator<2>` に `with_distance_bound` を組み合わせ、近傍にデータ点がある領域だけを補間する。

## ステップ 1：2D Delaunay 線形補間を構築する

```{literalinclude} /../examples/scattered_nd_interpolation.cpp
:language: cpp
:start-after: // [mesh_2d]
:end-before: // [end]
:dedent: 4
```

`LinearNDInterpolator<D, V>::create(points, values)` は、構築時に `libqhull_r` で $D$ 次元 Delaunay 単体分割を計算し、各単体（2D なら三角形、3D なら四面体）の重心座標変換を明示逆行列 $[A^{-1}, x_0]$ として事前計算する。`with_simplex_tolerance(1.5)` は凸包境界での丸め誤差許容倍率（既定 `1.0`）を調整したコピーを返す。

## ステップ 2：ヒント付き評価と凸包外の扱い

```{literalinclude} /../examples/scattered_nd_interpolation.cpp
:language: cpp
:start-after: // [query_2d]
:end-before: // [end]
:dedent: 4
```

- Delaunay 線形補間は入力点群の**凸包**（convex hull）の内部でのみ定義される。凸包の外側（`{2.0, 2.0}`）では外挿せず `std::nullopt` を返す。凸包外も埋めたい場合は `eval_or(pt, fill)` で既定値を指定するか、後述の `NearestNDInterpolator` と組み合わせる。
- `eval_hinted(pt, hint)` は前回ヒットした単体番号を `SimplexHint` に記録し、次回の単体ウォークをその単体から開始する。軌跡追跡や格子スキャンのように隣接クエリが近い場所を動く場面で探索歩数を大幅に削減でき、複数スレッドから同じ補間器を並列評価するときもスレッドごとにローカルな `SimplexHint` を持つだけでロックなしに安全に動作する。

## ステップ 3：異方性スケールには `rescaled` を使う

座標軸ごとに単位やレンジが何桁も異なると、そのままのユークリッド空間での Delaunay 分割は極端に細長い単体を作りやすくなる。`rescaled`（および所有権移動版の `rescaled_from_owned`）は、SciPy の `rescale=True` と同様に各軸を平均とレンジで正規化してから分割・探索を行う。

```{literalinclude} /../examples/scattered_nd_interpolation.cpp
:language: cpp
:start-after: // [rescaled_aniso]
:end-before: // [end]
:dedent: 4
```

## ステップ 4：距離上限付きの最近傍補間（`NearestNDInterpolator`）

`NearestNDInterpolator<D, V>` は重複点を先頭優先で統合したうえで、キャッシュ効率の高いフラット SoA 16 点バケット k-d 木を構築する。

```{literalinclude} /../examples/scattered_nd_interpolation.cpp
:language: cpp
:start-after: // [nearest_nd]
:end-before: // [end]
:dedent: 4
```

既定では全空間 $\mathbb{R}^D$ のどのクエリにも最近傍点の値を返すが、`with_distance_bound(bound)` を設定すると最近傍点までの距離が `bound` 未満のときだけ値を返し、離れた空白領域では k-d 木の部分木を早期枝刈りして `std::nullopt` を返す（`rescaled` で構築した場合は正規化座標系での距離上限になる）。

実行すると次の出力が得られる。

```{code-block} text
simplices = 4, points = 5
field(0.25, 0.5) = 3, aniso(500, 5e-4) = 25
nearest(0.48, 0.52) = 3.5
```

## 完全なプログラム

:::{dropdown} ファイル全体を表示する
```{literalinclude} /../examples/scattered_nd_interpolation.cpp
:language: cpp
:linenos:
```
:::

## 学んだこと

`LinearNDInterpolator` と `NearestNDInterpolator` で多次元散布点を補間し、`SimplexHint`・`rescaled`・`with_distance_bound` を使い分けた。

ところで、3 次元空間の入力点群がたまたま**同一平面**や**同一直線**の上に乗っていた場合、`LinearNDInterpolator<3>` は体積を持つ四面体を作れず `ErrorCode::DegenerateGeometry` を返す。次のチュートリアル {doc}`degenerate-subspace-3d` では、そうした退化点群を自動で 2D・1D・0D 部分空間へ射影して線形補間する `SubspaceLinearNDInterpolator` を使う。
