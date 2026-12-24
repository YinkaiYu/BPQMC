#!/usr/bin/env python3
"""Verify Markdown documentation links, bilingual parity, and public sanitization."""
from __future__ import annotations

import argparse
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
LINK_RE = re.compile(r"\[[^\]]*\]\(([^)]+)\)")
FENCE_RE = re.compile(r"```.*?```", re.DOTALL)
FORBIDDEN_PRIVATE_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("hardcoded /home/<user>/ path", re.compile(r"/home/(?!path/to)[A-Za-z0-9._-]+/")),
    ("hardcoded Windows user path", re.compile(r"[A-Za-z]:\\Users\\[A-Za-z0-9._-]+\\")),
    ("private SSH host command", re.compile(r"\bssh\s+(?!user@host\b|example\b)[A-Za-z0-9._-]+(?=\s|$|`)", re.IGNORECASE)),
    ("site-specific Slurm batch directive", re.compile(r"#SBATCH\s+-J\s+")),
)
FORBIDDEN_CUSTOM_MACROS = re.compile(r"\\(ii|ee|dd|mc|bb|hc|trans|Tr|diag)\b")
REQUIRED_DOCS = (
    "index.md",
    "getting-started.md",
    "algorithm.md",
    "observables.md",
    "notation-migration.md",
    "hmc-guide.md",
    "model-development.md",
    "agent-workflows.md",
    "testing.md",
    "development.md",
    "releases.md",
)


def collect_markdown_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for path in root.rglob("*.md"):
        rel = path.relative_to(root)
        if any(part in {".git", "build", ".build", "runs", "output", "__pycache__"} for part in rel.parts):
            continue
        files.append(path)
    return sorted(files)


def check_links_and_content(root: Path) -> list[str]:
    errors: list[str] = []
    for doc_name in REQUIRED_DOCS:
        en = root / "docs" / doc_name
        zh = root / "docs" / "zh" / doc_name
        if not en.is_file():
            errors.append(f"Missing English doc page: docs/{doc_name}")
        if not zh.is_file():
            errors.append(f"Missing Chinese doc page: docs/zh/{doc_name}")

    for path in collect_markdown_files(root):
        text = path.read_text(encoding="utf-8")
        rel = path.relative_to(root)
        for label, pattern in FORBIDDEN_PRIVATE_PATTERNS:
            match = pattern.search(text)
            if match:
                errors.append(f"{rel}: contains forbidden {label} ({match.group(0)!r})")
        macro_match = FORBIDDEN_CUSTOM_MACROS.search(text)
        if macro_match:
            errors.append(f"{rel}: contains non-standard LaTeX macro {macro_match.group(0)!r} (unsupported by KaTeX)")

        stripped = FENCE_RE.sub("", text)
        for match in LINK_RE.finditer(stripped):
            target = match.group(1).strip()
            if not target or target.startswith(("http://", "https://", "mailto:", "#")):
                continue
            target_path = target.split("#", 1)[0]
            if not target_path:
                continue
            resolved = (path.parent / target_path).resolve()
            if not resolved.exists():
                errors.append(f"{rel}: broken link target {target!r}")
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    errors = check_links_and_content(args.root.resolve())
    if errors:
        for err in errors:
            print(f"ERROR: {err}", file=sys.stderr)
        return 1
    files = collect_markdown_files(args.root.resolve())
    print(f"OK: verified {len(files)} Markdown files, bilingual doc parity, and all relative links.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
