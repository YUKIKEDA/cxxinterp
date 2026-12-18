# cxxinterp

**C++23 のための高速な 1 次元・多次元散布点補間ライブラリ。** 例外を投げず `std::expected` と `std::optional` で値を返す API、ホットパスでのヒープ確保ゼロ保証、1D の線形・最近傍・区分多項式（微積分対応）、多次元散布点の Delaunay 重心座標補間・フラット k-d 木最近傍補間・退化点群（同一平面・同一直線）の `R-SVD` 自動部分空間射影を備えた静的ライブラリです。

```{code-block} cpp
#include <cxxinterp/cxxinterp.hpp>
// 1D・多次元散布点・退化 3D 点群を、例外なし・ホットパス確保ゼロで補間する。
```

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} チュートリアル
:link: tutorials/index
:link-type: doc

手を動かして学びます。1 次元の補間と微積分から始め、多次元の散布点補間、退化 3D 点群の自動射影まで進みます。
:::

:::{grid-item-card} ハウツーガイド
:link: how-to/index
:link-type: doc

目的別の手順です。インストールとリンク、補間器の選び方、異方性スケーリングと許容誤差、エラー処理、性能最適化。
:::

:::{grid-item-card} リファレンス
:link: reference/index
:link-type: doc

調べるための資料です。全公開クラス・コンセプト・関数・列挙子、エラーコード、ビルドオプション、用語集、互換性。
:::

:::{grid-item-card} 解説
:link: explanation/index
:link-type: doc

理由を理解します。補間アルゴリズム、R-SVD 部分空間射影の数理、数値決定性と性能、API の設計原則を説明します。
:::
::::

## どこから読むか

- はじめて触るなら、{doc}`how-to/install-and-link` でビルド環境を整え、{doc}`tutorials/first-1d-interpolation` から順に進んでください。
- 2D・3D の不規則な点群を補間したいなら、{doc}`tutorials/scattered-nd-interpolation` と {doc}`tutorials/degenerate-subspace-3d` を参照してください。
- データの性質からどのクラスを使うか迷ったら、{doc}`how-to/choose-interpolator` の選定表を確認してください。

```{toctree}
:hidden:
:maxdepth: 2

tutorials/index
how-to/index
reference/index
explanation/index
```
