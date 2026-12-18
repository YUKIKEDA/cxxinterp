# ホットパスの性能を最大化する

cxxinterp の評価ルーチンは、単点でも数十万点のバッチでも**ホットパスでのヒープ確保ゼロ**で動作するよう設計されている。このガイドでは、事前確保バッファへの書き込み（`eval_batch_into`）、空間・順序の局所性を活かすカーソルヒント（`Hint`・`SimplexHint`・`SubspaceHint`）、適応的 OpenMP 並列評価（`eval_batch_into_par`）、および等間隔グリッドや事前検証済みデータの高速経路を使いこなす手順を示す。

## 1. 事前確保バッファと `_into` 系 API でヒープ確保をゼロにする

`eval_batch` や `eval_batch_par` は戻り値として毎回 `std::vector<std::optional<Output>>` を新規確保する。シミュレーションのタイムステップループやリアルタイム処理では、出力用の `std::vector<Output>` をループの外で 1 回だけ確保し、**`eval_batch_into`**（または並列版の **`eval_batch_into_par`**）で再利用する。

```{literalinclude} /../examples/zero_alloc_and_parallel.cpp
:language: cpp
:start-after: // [batch_and_hint]
:end-before: // [end]
:dedent: 4
```

定義域外のクエリには第 3 引数 `fill`（たとえば `std::numeric_limits<double>::quiet_NaN()` や `0.0`）が書き込まれ、1 バイトの動的メモリ確保も発生しない（CI の `verification.allocation` でグローバル `operator new` をフックして厳密に検査している）。

## 2. クエリ列をソートまたは空間コヒーレント順に並べる

- **1 次元（`Linear1D`・`Nearest1D`・`PPoly`）**：
  - `eval_batch_into` は内部で 64 点ずつのチャンクを調べ、単調増加または単調減少のクエリ列を自動検出すると二分探索（$O(\log n)$）から区間カーソル走査（償却 $O(1)$）へ切り替える。クエリを昇順に並べて渡すだけで約 **2 倍**のスループット（実機で 400M〜470M items/s 超）が出る。
  - ストリーミングで 1 点ずつ順に評価する場合は、呼び出し側で `Hint hint{};` を保持して `eval_hinted(x, hint)` を呼ぶ。
  - 節点 `breakpoints` が平均間隔の $1/16$ 以内でほぼ等間隔であれば、構築時に `evenly_spaced()` が自動で `true` になり、逆スパン `inv_span()` の乗算 1 回でランダムクエリも $O(1)$ 初期推定される。
- **多次元（`LinearNDInterpolator`・`SubspaceLinearNDInterpolator`）**：
  - クエリ点を格子スキャン順や空間曲線（Morton / Hilbert 順や連続軌跡）で評価するときは、`SimplexHint` または `SubspaceHint` を使って `eval_hinted(pt, hint)` を呼ぶ。前回の単体から隣接単体をたどるため、ジャンプセル探索とウォーク歩数が最小になる。

## 3. 適応的 OpenMP 並列バッチ（`eval_batch_into_par`）を使う

`eval_batch_into_par`（および自由関数版の `cxxinterp::eval_batch_into_par` / `cxxinterp::eval_batch_par`）は、先頭の少数サンプルを直列で計測して残り仕事量を見積もり、スレッド起動コストを上回る十分な負荷があるときだけ OpenMP チャンク並列へディスパッチする。

- 小さなバッチ（数十〜数百点）を誤って `_par` に渡しても、スレッド起床オーバーヘッドで遅くならない。
- 各並列チャンクは内部でその型の `eval_batch_into` に委譲されるため、1D の単調ヒント走査などの最適化を維持したまま、**直列評価とビット単位で完全一致**する結果を返す。
- OpenMP のスレッドプール初回起動時だけはランタイム内部の初期化が生じるため、厳密なゼロアロケーション区間に入る前にダミーバッチで 1 回ウォームアップしておくとよい。

## 4. `InterpolatorConcept` で補間器をジェネリックに受け取る

すべての補間器は `InterpolatorBase` を継承し、`InterpolatorConcept` を満たす。アルゴリズム側を `InterpolatorConcept` でテンプレート化しておくと、仮想関数テーブル（`virtual`）の間接呼び出しコストなしにインライン展開される。

```{literalinclude} /../examples/zero_alloc_and_parallel.cpp
:language: cpp
:start-after: // [generic_concept]
:end-before: // [end]
```

## 5. 所有権移動（`from_owned`）と検証済み構築（`PPoly::from_checked`）

- 呼び出し側ですでに `std::vector` に座標や値を構築している場合は、`Nearest1D::from_owned`・`PPoly::from_owned`・`LinearNDInterpolator::from_owned`・`SubspaceLinearNDInterpolator::from_owned` を使うことで構築時の配列コピーを省ける。
- 自前のスプライン生成器などで節点の狭義単調増加性と係数の有限性がすでに保証されている場合は、`PPoly::from_checked(std::move(bp), std::move(coeffs), degree, extrapolate)` を使うと入力検証パス自体もスキップできる（前提条件を満たさないデータを渡した場合は契約外となるため、検証済み内部パイプラインでのみ使うこと）。

```{literalinclude} /../examples/zero_alloc_and_parallel.cpp
:language: cpp
:start-after: // [ppoly_direct]
:end-before: // [end]
:dedent: 4
```

また、多出力型 `V` に対してスカラーと固定長配列を統一的に線形結合したい場合は、`ValueOps<V, T>`（`zero()`・`axpy(self, k, x)`・`all_finite(v)`）を直接利用できる。

```{literalinclude} /../examples/zero_alloc_and_parallel.cpp
:language: cpp
:start-after: // [value_ops]
:end-before: // [end]
:dedent: 4
```

## 完全なプログラム

:::{dropdown} ファイル全体を表示する
```{literalinclude} /../examples/zero_alloc_and_parallel.cpp
:language: cpp
:linenos:
```
:::
