# 用語集

このドキュメント全体で使う用語と記号の定義をまとめる。

## 記法

| 記号 | 意味 |
|---|---|
| $D$ | 散布点データの環境空間次元（`std::array<double, D>` の要素数） |
| $K$ | 点群が実際に張るアフィン部分空間の実効次元（$0 \le K \le D$、`affine_dim()`） |
| $M$ | 多出力補間 `std::array<T, M>` の出力チャンネル数 |
| $n$ | 入力データ点（または 1D 節点）の個数 |
| $m$ | バッチ評価に渡すクエリ点の個数 |
| $\lambda_0, \dots, \lambda_D$ | $D$ 次元単体の重心座標（$\sum_{k=0}^D \lambda_k = 1$、単体内部では各 $\lambda_k \ge 0$） |
| $\sigma_0 \ge \sigma_1 \ge \dots \ge \sigma_{D-1}$ | 中心化・正規化した点群行列に対する `R-SVD` の特異値 |
| $\varepsilon_{\text{mach}}$ | 浮動小数点型の機械イプシロン（`double` では $2^{-52} \approx 2.22 \times 10^{-16}$） |

## 用語

アフィン次元（affine dimension, `affine_dim`）
: 点群 $\{p_i\}$ の差分ベクトル $\{p_i - p_0\}$ が張る線形部分空間の次元 $K$。3D 空間内で全点が 1 枚の平面にあれば $K = 2$、1 本の直線にあれば $K = 1$、1 点に重なっていれば $K = 0$ となる。{doc}`../explanation/subspace-projection` を参照。

重心座標（barycentric coordinates）
: 単体の $D + 1$ 個の頂点 $v_0, \dots, v_D$ の重み付き平均 $x = \sum_{k=0}^D \lambda_k v_k$（$\sum \lambda_k = 1$）として点 $x$ を表す座標。すべての $\lambda_k \ge 0$（丸め許容込み）なら点 $x$ はその単体の内部または境界にあり、線形補間値は $\sum_{k=0}^D \lambda_k y_k$ で一意に定まる。

凸包（convex hull）
: 入力点群をすべて含む最小の凸集合。Delaunay 三角形分割の単体群は凸包を隙間なく分割するため、`LinearNDInterpolator` の定義域は入力点群の凸包と一致する。

Delaunay 単体分割（Delaunay triangulation）
: どの単体の外接球の内部にも他の入力点が含まれないような単体分割。細長い（sliver）単体を可能な限り避け、区分線形補間の数値的条件を良好に保つ。cxxinterp は構築時にリエントラントな `libqhull_r` を使用する。

外挿モード（`Extrapolate`）
: 1 次元補間器（`Linear1D`・`Nearest1D`・`PPoly`）において、クエリが定義域 $[x_0, x_{n-1}]$ の外に出たときの振る舞い（`Forbid`・`Clamp`・`Extend`・`Periodic`）。{doc}`../how-to/choose-interpolator` を参照。

フラット SoA バケット k-d 木（`FlatKdTree`）
: `NearestNDInterpolator` が内部で用いる不変の空間探索木。ポインタ追跡を排した連続配列上に中間ノードを配置し、葉ノードには最大 16 点の座標を Structure-of-Arrays（軸ごとの連続配列）で格納してキャッシュミスと SIMD 距離計算の効率を高めている。

ヒントカーソル（`Hint`, `SimplexHint`, `SubspaceHint`）
: 前回のクエリがヒットした 1D 区間番号や単体番号を呼び出し側スタックに保持する軽量構造体。補間器本体を一切書き換えないため、`const` な補間器を複数スレッドで共有したままロックなしで高速な局所探索ができる。

ホットパス・ゼロアロケーション（zero hot-path heap allocation）
: 補間器の構築完了後、`eval`・`eval_hinted`・`eval_or`・`eval_derivative`・`integrate`・`eval_batch_into`・`eval_batch_into_par` の実行中に `operator new` や `malloc` が 1 回も呼ばれないという設計保証。{doc}`../explanation/determinism-and-performance` を参照。

法線許容幅（`normal_tolerance`）
: `SubspaceLinearNDInterpolator` で $K < D$ の部分空間に射影する際、クエリ点がその部分空間から垂直方向にどれだけ離れてよいかを定める上限距離。`+infinity` を指定すると直交押し出しになる。

直交押し出し（orthogonal extrusion）
: 低次元部分空間（たとえば 3D 内の 2D 平面）上の補間関数 $f(u)$ を、法線方向の変位に依存せず $F(x) = f(P_\parallel(x - \text{origin}))$ として環境空間全体へ拡張する評価モード。`with_normal_tolerance(+infinity)` で有効になる。

区分多項式（piecewise polynomial, `PPoly`）
: 狭義単調増加の節点列 $x_0 < x_1 < \dots < x_{m}$ で区切られた各区間 $[x_i, x_{i+1})$ 上で、局所座標 $(x - x_i)$ の $k$ 次多項式として定義される関数。解析的な高階微分と定積分をサポートする。

`R-SVD`（Householder QR + 片側 Hestenes Jacobi SVD）
: $m \times D$（$m \gg D$）の中心化点群行列を、まず Householder QR 分解で $D \times D$ 上三角行列 $R$ に圧縮してから、片側 Jacobi 回転で特異値と右特異ベクトル（正規直交フレーム `O(D)`）を求める手法。共分散行列 $X^\top X$ を作らないため条件数が二乗されず、外部 BLAS/LAPACK 依存なしで高精度に退化ランクを判定できる。
