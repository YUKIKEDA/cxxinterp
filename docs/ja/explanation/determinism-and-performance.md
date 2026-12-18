# 数値決定性とホットパス性能

シミュレーションループや最適化ソルバの内側で呼ばれる補間ライブラリでは、「速いこと」と同じくらい「毎回ビット単位で同じ値が出ること」と「メモリアロケータのロック競合を起こさないこと」が重要になる。このページでは、cxxinterp がどのようにしてホットパス・ゼロアロケーションと直列・並列のビット完全一致を両立しているかを説明する。

## ホットパスでのヒープ確保ゼロ保証

cxxinterp では、補間器の構築（`create` / `from_owned` / `rescaled` / `rescaled_from_owned`）と評価（`eval` / `eval_hinted` / `eval_or` / `eval_derivative` / `integrate` / `eval_batch_into` / `eval_batch_into_par`）のフェーズが完全に分離されている。

- 構築フェーズでは、節点検証、重複除去、Qhull による Delaunay 分割、明示逆行列 $[A^{-1}, x_0]$ や k-d 木バケット配列の構築をすべて済ませ、以降は**完全に不変（immutable）**なデータ構造として保持する。
- 評価フェーズの作業領域はすべて**固定サイズのスタック配列**（たとえば `SubspaceLinearNDInterpolator` の座標配列 `std::array<double, D>`、k-d 木探索の固定深さスタック、`PPoly::integrate` の 16 次以下スタック逆数表）だけで完結する。
- `SubspaceLinearNDInterpolator` のランク別ディスパッチも、仮想関数やヒープ上の `std::unique_ptr` ではなくインプレースな `std::variant`（`ConstantBackend`・`Line1DBackend`・`LinearNDInterpolator<2..D>`）で保持しているため、間接ポインタ追跡もヒープ確保も発生しない。

この性質は単なる設計目標ではなく、`tests/verification/allocation_test.cpp` と `tests/scattered/subspace_linear_nd_test.cpp` においてグローバル `operator new`（配列・アラインメント指定・`nothrow` を含む全オーバーロード）をスレッドローカルカウンタでフックし、評価スコープ（`NoAllocationScope`）内の確保回数が厳密に **0 回**であることを全 CI 構成（Debug / Release / ASan+UBSan）で強制検査している。

## 直列評価と OpenMP 並列評価のビット完全一致

並列計算で数値が微妙にずれる主な原因は、スレッド数やスケジュールによって浮動小数点加算の結合順序が変わることや、スレッド間で共有される可変キャッシュの状態が競合することである。cxxinterp の並列バッチ評価（`eval_batch_par` / `eval_batch_into_par`）は次の 3 点により、スレッド数によらず直列評価（`eval_batch` / `eval_batch_into`）と**ビット単位で完全一致**する。

1. **補間器本体の完全不変性**：すべての評価メンバ関数は `const` であり、`mutable` メンバや内部キャッシュ書き換えを一切持たない。ヒントカーソル（`Hint`・`SimplexHint`・`SubspaceHint`）は呼び出し側またはチャンクごとのスタック変数に閉じている。
2. **クエリ間のデータ独立性**：出力要素 `out[i]` はクエリ `points[i]` と不変の補間器だけから決定的に計算され、クエリ間での並列リダクション（総和など）を行わない。また 1D のチャンク走査でも、ヒットした区間番号 `i` に対する評価式 `segment(bp, hi, i, x)` / `horner(i, x)` は探索経路（ヒント経由か二分探索か）によらず同一の区間添字 `i` に到達するため、演算順序まで完全に一致する。
3. **適応的コスト計測によるチャンク分割**：`src/core/parallel.cpp` の `execute_adaptive_parallel_batch` は、先頭の少数クエリをその場で直列実行して 1 点あたりの所要時間を実測し、残りの推定仕事量がスレッド起床の損益分岐点を超えるときだけ OpenMP 並列領域を起動する。これにより、軽量な 1D 小バッチではスレッド起動オーバーヘッドをゼロに抑えつつ、重い 3D Delaunay / k-d 木バッチではマルチコアで線形にスケールする。

## コンパイラ最適化と丸め規則の境界

| 観点 | 保証されること | 注意点 |
|---|---|---|
| 同一バイナリ・同一マシン内の再現性 | 直列と並列、スレッド数変更、ヒント有無によらずビット単位で一致（1D 全補間器および重複面上の境界点を除く単体内クエリ） | Delaunay 分割で複数の単体が共有する境界ファセット上の点は、丸め誤差レベルで隣接単体間の補間値が一致する |
| 浮動小数点モード | MSVC `/fp:precise`、GCC/Clang `-fno-fast-math` により `NaN` / `±Inf` 判定が常に有効 | 利用側プロジェクトでヘッダをインクルードする翻訳単位に `-ffast-math`（特に `-ffinite-math-only`）を付けると `std::isnan` / `std::isfinite` が無効化されるため避けること |
| プラットフォーム・ISA 間の差 | GCC / Clang の `-ffp-contract=fast`（FMA 融合積和）や `AVX2` / `SSE2` の違いにより、最終 1〜数 ULP の差が生じうる | プラットフォーム間の一致は機械イプシロンの定数倍（ゴールデンテスト基準 $10^{-13}$〜$10^{-14}$）で検証する |
