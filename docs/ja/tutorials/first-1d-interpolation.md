# はじめての 1 次元補間と微積分

このチュートリアルでは、時刻ごとの温度計測列に対して 1 次元の線形補間（`Linear1D`）と最近傍・階段補間（`Nearest1D`）を構築し、外挿モードの切り替え、多出力ベクトル値の同時補間、さらに区分多項式（`PPoly`）による微分と定積分を行う。終わるころには、動くプログラムが 1 本手元に残り、cxxinterp の基本パターンがひととおり身につく。

cxxinterp がビルドできる状態であることが前提である。まだなら先に {doc}`../how-to/install-and-link` を済ませてほしい。

## 作るもの

次の処理を行うプログラム `first_1d_interpolation.cpp` を作る。

1. 5 点の時刻 $t_i \in [0, 4]$ と温度 $y_i$ から `Linear1D<double>` を構築し、区間内の値と定義域外のクランプ動作を確認する。
2. `with_extrapolate(Extrapolate::Forbid)` で定義域外クエリを `std::nullopt` として拒否する派生インスタンスを作る。
3. `Nearest1D<double>` で直前値保持（`NearestKind::Previous`）や中点丸め規則（`NearestUp`・`Next`）を切り替える。
4. `as_ppoly()` で基底の `PPoly<double>` を取り出し、瞬間変化率（1 階微分）と累積温度時間面積（定積分・不定積分）を求める。
5. 2 次元座標 `std::array<double, 2>` を値に持つ平面曲線を 1 回の探索で補間する。

## ステップ 1：データを用意する

1 次元補間器の節点座標 `x` は**狭義単調増加**（$x_0 < x_1 < \dots < x_{n-1}$）で、すべて有限値でなければならない。

```{literalinclude} /../examples/first_1d_interpolation.cpp
:language: cpp
:start-after: // [data]
:end-before: // [end]
:dedent: 4
```

## ステップ 2：区分線形補間（`Linear1D`）を構築・評価する

```{literalinclude} /../examples/first_1d_interpolation.cpp
:language: cpp
:start-after: // [linear]
:end-before: // [end]
:dedent: 4
```

ポイントを順に見ていく。

- `Linear1D<double>::create(x, y)` は入力のソート順・重複・非有限値・要素数（2 点以上）を検査し、`std::expected<Linear1D<double>, InterpolateError>` を返す。例外は投げない。
- `Linear1D` の既定の外挿モードは `Extrapolate::Clamp`（`numpy.interp` と同じ端点クランプ）である。そのため定義域 `[0.0, 4.0]` の外である `5.0` を評価すると右端の値 `26.0` が返る。
- `with_extrapolate(Extrapolate::Forbid)` は元の補間器を変更せず、外挿モードを変えた**新しい**補間器を返す。`Forbid` では定義域外のクエリは `std::nullopt` になる。
- `domain()` は定義域の両端 `(x_min, x_max)` を `std::pair<double, double>` で返す。

## ステップ 3：最近傍・階段補間（`Nearest1D`）を使う

ゼロ次ホールド（サンプル＆ホールド）や最近傍選択には `Nearest1D` を使う。`Nearest1D` の既定の外挿モードは SciPy の `interp1d` に合わせて `Extrapolate::Forbid` である。

```{literalinclude} /../examples/first_1d_interpolation.cpp
:language: cpp
:start-after: // [nearest]
:end-before: // [end]
:dedent: 4
```

`NearestKind` は区間 `[x_i, x_{i+1}]` 内の選択規則を 4 通りから選ぶ。

- `NearestKind::Nearest`（既定）：最も近い節点を選び、ちょうど中点では左側（`x <= midpoint`）を採る。
- `NearestKind::NearestUp`：最も近い節点を選び、ちょうど中点では右側（`x < midpoint` でなければ右）を採る。
- `NearestKind::Previous`：`x` 以下の最後の節点値を保持する階段関数。
- `NearestKind::Next`：`x` 以上の最初の節点値を返す階段関数。

すでに `std::vector` を持っている場合は、`from_owned` を使うと配列のコピーなしに所有権を移せる。

## ステップ 4：区分多項式（`PPoly`）で微分・積分する

`Linear1D` は内部表現として 1 次の区分多項式 `PPoly<T, V>` を保持しており、`as_ppoly()` で参照を取得できる。

```{literalinclude} /../examples/first_1d_interpolation.cpp
:language: cpp
:start-after: // [calculus]
:end-before: // [end]
:dedent: 4
```

- `eval_derivative(x, nu)` は新しい多項式を確保せずに `x` での `nu` 階微分をその場で評価する。区間 `[1.0, 2.0]` では温度が `24.0` から `30.0` へ変化するため、傾きは `6.0` である。
- `integrate(a, b)` は $\int_a^b p(t)\,\mathrm{d}t$ を解析的に計算する（$a > b$ のときは符号が反転する）。台形公式の厳密和と一致し、`[0, 4]` で `105.0` が得られる。
- 導関数や原始関数そのものを補間器オブジェクトとして繰り返し評価したいときは、`derivative(nu)` や `antiderivative(nu)` で新しい `PPoly` を生成できる（原始関数は左端 `breakpoints().front()` で `0` に正規化される）。

## ステップ 5：多出力（ベクトル値）を同時に補間する

第 2 テンプレート引数 `V` には、スカラー `T` だけでなく固定長配列 `std::array<T, M>` を渡せる（`Value` コンセプト）。区間探索は 1 回だけ行われ、全成分が同時に線形結合される。

```{literalinclude} /../examples/first_1d_interpolation.cpp
:language: cpp
:start-after: // [multi_output]
:end-before: // [end]
:dedent: 4
```

実行すると次の出力が得られる。

```{code-block} text
domain = [0, 4]
linear(1.5) = 27, clamp(5.0) = 26
slope(1.5) = 6, integral[0,4] = 105
curve(0.5) = (1, 2)
```

## 完全なプログラム

:::{dropdown} ファイル全体を表示する
```{literalinclude} /../examples/first_1d_interpolation.cpp
:language: cpp
:linenos:
```
:::

## 学んだこと

`Linear1D` と `Nearest1D` の構築、`Extrapolate` の切り替え、`as_ppoly()` による解析的な微分・積分、そして `std::array<T, M>` によるベクトル値補間を確認した。次は {doc}`scattered-nd-interpolation` に進み、格子に乗らない 2D・3D 散布点データの補間を扱う。
