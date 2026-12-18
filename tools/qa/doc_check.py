# SPDX-License-Identifier: Apache-2.0
"""Verify public header Doxygen hygiene, path cleanliness, and relative Markdown links."""

from __future__ import annotations

import argparse
from pathlib import Path
import re
import tempfile
from urllib.parse import unquote

HEADER_ROOT = Path("include/cxxinterp")
CPP_SCAN_ROOTS = (Path("include"), Path("src"), Path("tests"), Path("benchmarks"), Path("docs/examples"))

CJK_RE = re.compile(r"[\u3040-\u30ff\u3400-\u4dbf\u4e00-\u9fff\uff00-\uffef]")
MD_LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
LOCAL_ABS_PATH_RE = re.compile(
    r"(?<![A-Za-z])[A-Za-z]:(?:\\\\|\\)(?:Users|home)(?:\\\\|\\)", re.IGNORECASE
)


def check_public_headers(header_root: Path = HEADER_ROOT) -> list[str]:
    """Check SPDX, @file/@brief Doxygen banner, /// style, and English-only comments in public headers."""
    errors: list[str] = []
    if not header_root.exists():
        return errors
    for path in sorted(header_root.rglob("*.hpp")):
        rel = path.as_posix()
        text = path.read_text(encoding="utf-8")
        lines = text.splitlines()
        if not lines or "SPDX-License-Identifier: Apache-2.0" not in lines[0]:
            errors.append(f"{rel}:1: missing leading SPDX-License-Identifier: Apache-2.0 comment")
        if not re.search(r"^///\s+@file\s+\S+", text, re.MULTILINE) or not re.search(
            r"^///\s+@brief\b", text, re.MULTILINE
        ):
            errors.append(f"{rel}:1: missing top-level '/// @file <name>' and '/// @brief' Doxygen block")
        for line_no, line in enumerate(lines, start=1):
            stripped = line.lstrip()
            if stripped.startswith(("/**", "/*!")) and not stripped.startswith("/**/"):
                errors.append(f"{rel}:{line_no}: use '///' Doxygen comments instead of '/**' or '/*!'")
            if CJK_RE.search(line):
                errors.append(f"{rel}:{line_no}: non-ASCII CJK text found in public C++ header")
    return errors


def check_cpp_no_local_paths(roots: tuple[Path, ...] = CPP_SCAN_ROOTS) -> list[str]:
    """Ensure no developer-specific absolute Windows user paths leak into C++ sources."""
    errors: list[str] = []
    for root in roots:
        if not root.exists():
            continue
        for path in sorted(root.rglob("*")):
            if path.is_file() and path.suffix in {".hpp", ".cpp"}:
                rel = path.as_posix()
                for line_no, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
                    if LOCAL_ABS_PATH_RE.search(line):
                        errors.append(f"{rel}:{line_no}: local machine path found in C++ file")
    return errors


def check_markdown_links(repo_root: Path = Path()) -> list[str]:
    """Verify all relative Markdown links resolve to existing files in the repository."""
    errors: list[str] = []
    for doc in sorted(repo_root.rglob("*.md")):
        if not doc.is_file():
            continue
        rel_parts = doc.relative_to(repo_root).parts
        if any(p.startswith(".") and p != ".github" for p in rel_parts):
            continue
        if any(p in {"out", "build"} for p in rel_parts):
            continue
        rel = doc.relative_to(repo_root).as_posix()
        in_fence = False
        for line_no, line in enumerate(doc.read_text(encoding="utf-8").splitlines(), start=1):
            if line.lstrip().startswith(("```", ":::")):
                if line.lstrip().startswith("```"):
                    in_fence = not in_fence
                continue
            if in_fence:
                continue
            if LOCAL_ABS_PATH_RE.search(line):
                errors.append(f"{rel}:{line_no}: local machine path found in documentation")
            for raw_target in MD_LINK_RE.findall(line):
                target = raw_target.strip().strip("<>")
                if not target or target.startswith(("http://", "https://", "mailto:", "#")):
                    continue
                path_part = unquote(target.split("#", 1)[0])
                if not path_part:
                    continue
                resolved = (doc.parent / path_part).resolve()
                if not resolved.exists():
                    errors.append(f"{rel}:{line_no}: broken relative link '{raw_target}'")
    return errors


def _run_self_test() -> int:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        hdr_dir = root / "include" / "cxxinterp"
        hdr_dir.mkdir(parents=True)
        bad_hpp = hdr_dir / "bad.hpp"
        bad_hpp.write_text("/** Legacy block */\nint x = 0;\n", encoding="utf-8")
        good_hpp = hdr_dir / "good.hpp"
        good_hpp.write_text(
            "// SPDX-License-Identifier: Apache-2.0\n"
            "/// @file good.hpp\n"
            "/// @brief Clean public header.\n"
            "#pragma once\n",
            encoding="utf-8",
        )
        md = root / "README.md"
        md.write_text("[missing](docs/does_not_exist.md)\n", encoding="utf-8")

        hdr_errs = check_public_headers(hdr_dir)
        md_errs = check_markdown_links(root)
        if len(hdr_errs) < 3 or any("good.hpp" in e for e in hdr_errs):
            print(f"Unexpected header check result: {hdr_errs}")
            return 1
        if len(md_errs) != 1:
            print(f"Unexpected markdown link check result: {md_errs}")
            return 1
    print("Doc check self-test passed.")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="Run built-in documentation check self-test.")
    args = parser.parse_args()
    if args.self_test:
        return _run_self_test()

    errors = [*check_public_headers(), *check_cpp_no_local_paths(), *check_markdown_links()]
    for err in errors:
        print(err)
    if not errors:
        print("Documentation check passed.")
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
