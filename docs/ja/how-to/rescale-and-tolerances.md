# 異方性データの軸スケーリングと許容誤差を調整する

実世界の物理・計測データでは、座標軸ごとに単位が異なったり（例：$x$ は km、$y$ は mm）、浮動小数点の丸め誤差でクエリ点が凸包や平面から $10^{-15}$ だけ外れたりすることがある。このガイドでは、軸スケーリング（`rescaled`）と 3 種類の許容誤差（`with_simplex_tolerance`・`with_normal_tolerance`・`with_distance_bound`）の設定指針を示す。

## 軸ごとのスケールが大きく違うときは `rescaled` を使う

`LinearNDInterpolator`・`NearestNDInterpolator`・`SubspaceLinearNDInterpolator` の 3 クラスはいずれも、`create` / `from_owned` に加えて **`rescaled`** と **`rescaled_from_owned`** ファクトリを備えている。

```{code-block} cpp
// 各座標軸を (x[d] - mean[d]) / range[d] で無次元化してから構築する
auto lin = cxxinterp::LinearNDInterpolator<3>::rescaled(points, values);
auto sub = cxxinterp::SubspaceLinearNDInterpolator<3>::rescaled(points, values);
auto near = cxxinterp::NearestNDInterpolator<3>::rescaled(points, values);
```

- 各軸 $d$ について平均 $\mu_d$ と最大最小幅 $R_d = \max_i x_{i,d} - \min_i x_{i,d}$ を計算し、$R_d > 0$ の軸を $(x_d - \mu_d) / R_d$ で無次元化する（$R_d = 0$ の定数軸はスケール `1.0` のまま中心化する）。
- クエリ評価時（`eval` / `eval_hinted` / `eval_batch_into`）も同じアフィン変換が自動で適用されるため、呼び出し側は**元の物理単位の座標**をそのまま渡せばよい。

:::{important}
`rescaled` で構築したインスタンスでは、`NearestNDInterpolator::with_distance_bound(bound)` や `SubspaceLinearNDInterpolator::with_normal_tolerance(tol)` に渡す距離閾値も**正規化後の無次元座標系**での距離として評価される。物理単位での厳密なユークリッド距離（たとえば「半径 5 m 以内」）で打ち切りたい場合は、`rescaled` ではなく通常の `create` を使うこと。
:::

## 凸包・線分端点の丸め誤差許容幅を調整する（`with_simplex_tolerance`）

`LinearNDInterpolator` と `SubspaceLinearNDInterpolator` は、単体の重心座標 $\lambda_k$ に対して既定で $\lambda_k \ge -100\,\varepsilon_{\text{mach}}$（倍率 `1.0`）の境界許容幅を持つ。前段の座標変換で丸め誤差が蓄積し、凸包境界上の点がわずかに外側と判定されて `std::nullopt` になる場合は、`with_simplex_tolerance(multiplier)` で許容倍率を広げる。

```{code-block} cpp
// 境界許容幅を既定の 10 倍 (1000 * DBL_EPSILON) に広げる
auto widened = interp.with_simplex_tolerance(10.0);
if (!widened) {
    // multiplier <= 0 または非有限のときは ErrorCode::InvalidParameter
}
```

- `SubspaceLinearNDInterpolator` で `affine_dim() == 1`（同一直線）にフォールバックしている場合も、`with_simplex_tolerance` は線分両端の許容幅 `edge_eps` を線分長 `span` に比例して同じ倍率でスケールする。

## 退化部分空間からの法線距離を制御する（`with_normal_tolerance`）

`SubspaceLinearNDInterpolator<D, V>` が $K < D$（たとえば 3D 内の 2D 平面や 1D 直線）を検出したとき、クエリ点 $x$ の直交補空間成分 $\|P_\perp(x - \text{origin})\|_2$ が `normal_tolerance()` 以下であるかが検査される。

| 設定値 | 意味と用途 |
|---|---|
| 既定値（構築時自動算出） | 入力点の最大法線残差の 2 倍、点群スプレッドの $10^{-9}$ 倍、および原点座標の丸めジッタ $100\,\varepsilon\|\text{origin}\|_2$ から決まる薄いスラブ厚。数値誤差だけを吸収して平面・直線外の点を弾く |
| `with_normal_tolerance(0.0)` | 法線成分が厳密に `0.0` の点のみを許可する |
| `with_normal_tolerance(slab_half_width)` | 平面から片側 `slab_half_width` 以内の厚みを持つ板状領域（または直線周りの円柱領域）のクエリを受け入れる |
| `with_normal_tolerance(std::numeric_limits<double>::infinity())` | 法線距離の検査を無効化し、部分空間へ正射影した位置の値で全空間 $\mathbb{R}^D$ に**直交押し出し**（extrusion）する |

また、構築時の第 3 引数 `rank_tolerance`（既定 `1.0e-12`）は、最大特異値 $\sigma_0$ に対するランク打ち切り比 $\sigma_r > \text{rank\_tolerance} \cdot \sigma_0$ を制御する。測定ノイズが乗った「ほぼ同一平面」の 3D 点群（たとえば平面厚みが広がりの $10^{-4}$ 程度）を意図的に 2D 平面へ射影して滑らかに補間したい場合は、`rank_tolerance = 1.0e-3` のように引き上げたうえで、`with_normal_tolerance(1.0e-2)` のようにスラブ厚を合わせて設定するとよい。

## 最近傍補間の最大探索距離を制限する（`with_distance_bound`）

`NearestNDInterpolator<D, V>::with_distance_bound(bound)` は、最近傍点までのユークリッド距離が厳密に `bound` 未満（$d < \text{bound}$）のクエリだけを通す。

- 正の有限値 `bound > 0`：k-d 木探索中に距離二乗上限で遠い部分木を早期枝刈りするため、空白領域が多いクエリバッチでは探索自体も高速化される。境界付近では 1 ULP の丸め誤差も取りこぼさないよう安全側の二乗閾値と厳密な `std::sqrt` 判定を併用している。
- `+infinity`：距離上限を解除し、`distance_bound()` は `std::nullopt` に戻る。
- `0.0`・負値・`NaN`：厳密不等号 $d < \text{bound}$ を満たす点が存在しないため、すべてのクエリが `std::nullopt` になる。
