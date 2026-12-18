# データの性質から補間器と外挿モードを選ぶ

入力データの次元・配置・連続性の要件から、cxxinterp の 5 つの補間器クラスと設定オプションを迷わず選ぶための判断基準をまとめる。

## 補間器の選定フロー

```{mermaid}
flowchart TD
  Start["入力データの次元は？"] --> D1["1 次元 (スカラー座標 T)"]
  Start --> DN["多次元 (std::array&lt;double, D&gt;)"]

  D1 --> D1Kind{"必要な滑らかさ・演算は？"}
  D1Kind -->|"連続な折れ線 / numpy.interp 互換"| Lin1D["Linear1D&lt;T, V&gt;"]
  D1Kind -->|"階段関数 / 最近傍ホールド"| Near1D["Nearest1D&lt;T, V&gt;"]
  D1Kind -->|"任意の区分多項式 / 高次導関数・定積分"| PPoly["PPoly&lt;T, V&gt;"]

  DN --> DNKind{"凸包内の連続線形補間か、最近傍か？"}
  DNKind -->|"全空間 / 距離上限つき最近傍"| NearND["NearestNDInterpolator&lt;D, V&gt;"]
  DNKind -->|"区分線形 (重心座標)"| Degen{"入力点群が同一平面・同一直線に<br/>退化する可能性があるか？"}
  Degen -->|"いいえ (常にフルランク単体分割可能)"| LinND["LinearNDInterpolator&lt;D, V&gt;"]
  Degen -->|"はい / 断面・軌道・ランク不明データ"| SubND["SubspaceLinearNDInterpolator&lt;D, V&gt;"]
```

## 5 つの補間器の比較

| クラス | 入力座標型 `Point` | 出力値型 `Output` | 必要最小点数 | 定義域外の既定動作 | 主な特徴 |
|---|---|---|---|---|---|
| `Linear1D<T, V>` | `float` または `double` | `T` または `std::array<T, M>` | 2 点（狭義単調増加） | `Extrapolate::Clamp` | 等間隔グリッド $O(1)$ 推定、`as_ppoly()` で微積分可能 |
| `Nearest1D<T, V>` | `float` または `double` | `T` または `std::array<T, M>` | 2 点（狭義単調増加） | `Extrapolate::Forbid` | `Nearest`・`NearestUp`・`Previous`・`Next` の 4 規則 |
| `PPoly<T, V>` | `float` または `double` | `T` または `std::array<T, M>` | 節点 2 点以上 | `Extrapolate::Extend` | 任意次数 $k$、`derivative`・`antiderivative`・`eval_derivative`・`integrate` |
| `LinearNDInterpolator<D, V>` | `std::array<double, D>` | `double` または `std::array<double, M>` | 一意点 $D + 1$ 点（非退化） | 凸包外 `std::nullopt` | Qhull Delaunay 分割＋明示逆行列 $[A^{-1}, x_0]$＋`SimplexHint` |
| `NearestNDInterpolator<D, V>` | `std::array<double, D>` | `double` または `std::array<double, M>` | 1 点以上 | 全空間で有効（上限設定可） | フラット SoA 16 点バケット k-d 木、`with_distance_bound` 枝刈り |
| `SubspaceLinearNDInterpolator<D, V>` | `std::array<double, D>` | `double` または `std::array<double, M>` | 1 点以上 | 凸包外・法線許容外 `std::nullopt` | `R-SVD` で $K \in \{0, \dots, D\}$ へ自動射影、直交押し出し対応 |

:::{tip}
`LinearNDInterpolator<D, V>` と `SubspaceLinearNDInterpolator<D, V>` で迷った場合：入力点群が外部ファイルやユーザー操作から与えられ、同一平面（$K = 2$）や同一直線（$K = 1$）に退化する可能性が少しでもあるなら `SubspaceLinearNDInterpolator<D, V>` を選ぶのが安全である。非退化（$K = D$）で通常スケールのデータに対しては、構築時に自動で直接 `LinearNDInterpolator<D, V>` パスへバイパスされるため、評価ホットパスのオーバーヘッドも最小に抑えられている。
:::

## 1 次元の外挿モード（`Extrapolate`）を選ぶ

`Linear1D`・`Nearest1D`・`PPoly` はすべて `.with_extrapolate(mode)` で定義域 $[x_0, x_{n-1}]$ 外の振る舞いを切り替えられる。

| 列挙子 | $[x_0, x_{n-1}]$ 外の動作 | 適した場面 | 微積分での継承規則 |
|---|---|---|---|
| `Extrapolate::Forbid` | `std::nullopt` を返す | 定義域外への暗黙の外挿を禁止し、範囲外アクセスを検出したいとき | `derivative`・`antiderivative` ともに `Forbid` |
| `Extrapolate::Clamp` | 左端 $y_0$ または右端 $y_{n-1}$ に飽和させる | センサー較正表やルックアップテーブルで端の値を維持したいとき（`Linear1D` 既定） | `eval_derivative` は定義域外で `0`、`derivative` は `Forbid`、`integrate` は定数延長面積を加算 |
| `Extrapolate::Extend` | 端の区間の多項式をそのまま延長する | 端の傾きを保って線形・多項式外挿したいとき（`PPoly` 既定） | `derivative`・`antiderivative` ともに `Extend` |
| `Extrapolate::Periodic` | 周期 $P = x_{n-1} - x_0$ で $[x_0, x_{n-1})$ に折り返す（右端 $x_{n-1}$ は $x_0$ に折り返る） | 角度・位相・周期波形データ | `derivative` は `Periodic`、`antiderivative` は非周期項が出るため `Forbid` |

## 凸包外を最近傍で補完する（ハイブリッド評価）

多次元の散布点データで「凸包の内側は滑らかな `LinearNDInterpolator` を使い、凸包の外側だけ `NearestNDInterpolator` にフォールバックしたい」という場合は、`std::optional` を組み合わせて 2 行で書ける。

```{code-block} cpp
const auto val = linear_nd.eval(query).or_else([&] {
    return nearest_nd.eval(query);
});
```

どちらの `eval` もヒープ確保を一切行わない `noexcept` 関数であるため、ホットパスでも高速に動作する。
