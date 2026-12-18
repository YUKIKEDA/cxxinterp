# 退化点群に対する R-SVD 部分空間射影の数理

3 次元以上の環境空間 $\mathbb{R}^D$ に置かれた点群が、実際には平面（$K = 2$）や直線（$K = 1$）の上に分布しているとき、$D$ 次元の単体体積はゼロになり、通常の Delaunay 分割（`LinearNDInterpolator<D>`）は原理的に破綻する。このページでは、`SubspaceLinearNDInterpolator<D, V>` が外部の線形代数ライブラリ（BLAS/LAPACK や Eigen）に一切依存せず、極端なスケール（$10^{-180}$ から $10^{+308}$ 近傍）まで安定にアフィン部分空間を抽出・射影する仕組みを説明する。

## 全体の処理パイプライン

```{mermaid}
flowchart LR
  Pts["入力点群<br/>p_0, ..., p_{n-1} in R^D"] --> Scale["2 べき指数シフト<br/>2^(-exp_shift) で [-2, 2] 正規化"]
  Scale --> QR["Householder QR<br/>m x D 行列を D x D 上三角 R へ圧縮"]
  QR --> Jacobi["片側 Hestenes Jacobi SVD<br/>特異値 sigma と直交枠 frame in O(D)"]
  Jacobi --> Rank["ランク判定 K in {0..D}<br/>+ Qhull 準退化時の段階降格"]
  Rank --> Eval["クエリ評価 (確保ゼロ)<br/>法線残差ゲート + K 次元補間"]
```

## なぜ共分散行列 $X^\top X$ ではなく `R-SVD` なのか

点群の主成分軸を求める最も手軽な方法は、中心化行列 $X \in \mathbb{R}^{m \times D}$ の共分散行列 $C = X^\top X \in \mathbb{R}^{D \times D}$ を作って固有値分解することである。しかし $X^\top X$ を明示的に作ると条件数が $\kappa(X)^2$ に**二乗**される。

たとえば広がり $1$ の平面に対して法線方向に $10^{-8}$ の厚みがある場合、$X$ 自体の特異値比は $\sigma_2 / \sigma_0 = 10^{-8}$ で倍精度（機械イプシロン $\approx 2.22 \times 10^{-16}$）なら十分に分離できるが、$X^\top X$ の固有値比は $10^{-16}$ に潰れて丸め誤差に埋もれてしまう。

`SubspaceLinearNDInterpolator` は共分散行列を作らず、次の **2 段階 `R-SVD`** を行う。

1. **2 のべき乗による指数シフト正規化**：バウンディングボックス中点からの最大半幅 `max_half_span` の 2 進指数 `exp_shift = std::ilogb(max_half_span)` を取り、`std::scalbn(..., -exp_shift)` で全座標を仮数部の丸め誤差ゼロのまま $[-2, 2]$ に収める。これにより $10^{-180}$ の微小座標でのアンダーフローも、$10^{+180}$〜`DBL_MAX` 近傍での二乗和オーバーフローも同時に防ぐ。
2. **Householder QR 圧縮（$m \times D \to D \times D$）**：中心化した $m \times D$ 行列に $D$ 回の Householder 鏡映変換を適用し、同じ特異値と右特異空間を持つ $D \times D$ 上三角行列 $R$（点数に依存しないよう $1/\sqrt{m}$ で正規化）へ $O(m D^2)$ で圧縮する。
3. **片側 Hestenes Jacobi SVD（$D \times D$）**：小さな $D \times D$ 行列 $R$ の列ペアに対して直交 Givens 回転を最大 24 スイープ反復し、列を直交化する。収束後の各列のノルムが特異値 $\sigma_0 \ge \sigma_1 \ge \dots \ge \sigma_{D-1}$、蓄積した回転行列の転置が完全な正規直交フレーム $Q \in O(D)$（`frame()`）になる。

## 正規直交フレーム `frame()` の構造と桁落ちのない法線距離ゲート

得られた $D \times D$ 直交行列 $Q = \text{frame}()$ は、先頭 $K$ 行と残り $D - K$ 行に明確な幾何学的役割を持つ。

$$
Q = \begin{bmatrix} Q_\parallel \\ Q_\perp \end{bmatrix}, \qquad
Q_\parallel \in \mathbb{R}^{K \times D}\text{（部分空間の基底）}, \quad
Q_\perp \in \mathbb{R}^{(D - K) \times D}\text{（直交補空間＝法線基底）}
$$

クエリ点 $x \in \mathbb{R}^D$ の重心 $\mu = \text{origin}()$ からの変位 $\delta = x - \mu$ に対し、部分空間からの垂直距離 $d_\perp(x)$ をもしピタゴラスの差 $\sqrt{\|\delta\|_2^2 - \|Q_\parallel \delta\|_2^2}$ で計算すると、平面ごく近傍（$\|\delta\|_2 \approx \|Q_\parallel \delta\|_2$）で壊滅的な**桁落ち**（catastrophic cancellation）を起こし、約半分の有効桁（$10^{-8}$ 程度）しか精度が出ない。

一方、`frame()` は法線基底 $Q_\perp$ を明示的に保持しているため、直交射影成分を直接内積で計算できる。

$$
d_\perp(x) = \|Q_\perp (x - \mu)\|_2 = \sqrt{\sum_{r=K}^{D-1} \bigl(q_r \cdot (x - \mu)\bigr)^2}
$$

この式には減算による桁落ちがなく、倍精度の限界（$\sim 10^{-16}\|\delta\|_2$）まで正確に法線距離を評価できる。また、微小スケール（例：$10^{-180}$）の平面に対して `with_normal_tolerance(+infinity)` で法線方向へ $z = 10^{150}$ のように大きく離れたクエリを評価する場合でも、`shifted` が `DBL_MAX` を超えたときだけ指数シフト前に $Q$ との内積をとるフォールバック経路を備えており、`0.0 * (+inf) = NaN` を起こさずに正確な射影座標を復元する。

## ランク適応フォールバック階層（$K \in \{0, \dots, D\}$）

特異値比 $\sigma_r > \text{rank\_tolerance} \cdot \sigma_0$（既定 `1.0e-12`）で初期ランク $K$ を決めたあと、境界的な準退化配置で `libqhull_r` が単体分割を拒否した場合も自動的に $K \to K - 1 \to \dots \to 1 \to 0$ と段階降格して必ず有効な補間器を構築する。

| 確定ランク `affine_dim()` | 内部バックエンド | 動作 |
|---|---|---|
| $K = D \ge 2$（通常スケール・非 `rescaled`） | `LinearNDInterpolator<D, V>`（直接パス） | 射影計算をバイパスし、`LinearNDInterpolator<D, V>` とビット単位で同一の評価を行う（大オフセット等で未中心化 Qhull が失敗した場合のみ `origin` 中心の直交座標系 $D$ 次元分割へ自動切り替え） |
| $2 \le K < D$ | `LinearNDInterpolator<K, V>` | $u = Q_\parallel(x - \mu) \in \mathbb{R}^K$ へ正射影し、$K$ 次元 Delaunay 重心座標で線形補間する |
| $K = 1$ | `Linear1D<double, V>`（`Extrapolate::Forbid`） | 主軸 $u = q_0 \cdot (x - \mu)$ 上へ射影してソートし、相対距離 $10^{-14} \cdot \text{span}$ 以内の近接重複点を先頭入力優先で統合したうえで 1D 線形補間する（両端には線分長比例の `edge_eps` 許容を適用） |
| $K = 0$ | 定数バックエンド | 全点が 1 点に集中しているため、`normal_tolerance()` 球内で先頭入力点の値を定数として返す |
