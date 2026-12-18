# SPDX-License-Identifier: Apache-2.0
"""Generate the Breathe-backed API reference pages (one page per module).

Every public header under include/cxxinterp/ that declares public symbols gets
exactly one ``doxygenfile`` directive, so the reference is complete by construction.
``tools/qa/doc_api_coverage.py`` verifies that.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INCLUDE = ROOT / "include" / "cxxinterp"

MODULES: dict[str, str] = {
    "core": (
        "エラー型（`InterpolateError`・`ErrorCode`）、外挿モード（`Extrapolate`）、"
        "補間器コンセプトと基底クラス（`InterpolatorConcept`・`InterpolatorBase`）、"
        "スカラー・出力値コンセプト（`Scalar`・`Value`・`ValueOps`）、1D 区間探索ヒント（`Hint`）。"
    ),
    "oned": (
        "1 次元の区分線形補間（`Linear1D`）、最近傍・階段補間（`Nearest1D`・`NearestKind`）、"
        "および微分・不定積分・定積分を備えた区分多項式（`PPoly`）。"
    ),
    "scattered": (
        "多次元散布点の Delaunay 重心座標線形補間（`LinearNDInterpolator`・`SimplexHint`）、"
        "フラット SoA バケット k-d 木による最近傍補間（`NearestNDInterpolator`）、"
        "および退化点群（同一平面・同一直線・一致点）を `R-SVD` で正規直交基底へ自動射影する"
        "ランク適応線形補間（`SubspaceLinearNDInterpolator`・`SubspaceHint`）。"
    ),
}

# Top-level umbrella header and detail-only implementation headers carry no public declarations of their own.
UMBRELLA = {"cxxinterp.hpp"}
DETAIL_ONLY = {"validate.hpp", "delaunay.hpp", "kdtree.hpp", "scaling.hpp"}

INTRO_JA = (
    "# API リファレンス\n\n"
    "`include/cxxinterp/` の公開ヘッダにある Doxygen コメントから生成しています。"
    "全モジュールを一括で取り込むアンブレラヘッダとして `cxxinterp/cxxinterp.hpp` も提供しています。"
    "公開宣言はすべてここに載ります。目的別の使い方は"
    "[ハウツーガイド](../../how-to/index.md)を参照してください。\n"
)


def render(module: str) -> str:
    """Render one module reference page in Japanese."""
    lead = MODULES[module]
    names = sorted(p.name for p in (INCLUDE / module).glob("*.hpp"))
    headers = [n for n in names if n not in UMBRELLA and n not in DETAIL_ONLY]
    out = [f"# `cxxinterp/{module}`", "", lead, ""]
    for name in headers:
        out += [
            f"## `cxxinterp/{module}/{name}`",
            "",
            f"```{{doxygenfile}} {name}",
            ":project: cxxinterp",
            "```",
            "",
        ]
    return "\n".join(out)


def main() -> None:
    """Write the module pages and API reference index."""
    target = ROOT / "docs" / "ja" / "reference" / "api"
    target.mkdir(parents=True, exist_ok=True)
    for module in MODULES:
        (target / f"{module}.md").write_text(render(module), encoding="utf-8", newline="\n")
    toc = "\n".join(MODULES)
    index = INTRO_JA + "\n```{toctree}\n:maxdepth: 1\n\n" + toc + "\n```\n"
    (target / "index.md").write_text(index, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
