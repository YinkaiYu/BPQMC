"""Unit tests for Markdown documentation checker."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from scripts.check_docs import REQUIRED_DOCS, check_links_and_content


class DocsCheckTests(unittest.TestCase):
    def test_detects_broken_link_missing_zh_and_private_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "docs" / "zh").mkdir(parents=True)
            for name in REQUIRED_DOCS:
                (root / "docs" / name).write_text("# Doc\n", encoding="utf-8")
                if name != "testing.md":
                    (root / "docs" / "zh" / name).write_text("# Doc\n", encoding="utf-8")
            (root / "README.md").write_text(
                "[broken](docs/missing.md)\n/home/private_user/work\n$\\ii$\n",
                encoding="utf-8",
            )
            errors = check_links_and_content(root)
            self.assertTrue(any("docs/zh/testing.md" in e for e in errors))
            self.assertTrue(any("docs/missing.md" in e for e in errors))
            self.assertTrue(any("/home/private_user/" in e for e in errors))
            self.assertTrue(any("\\ii" in e for e in errors))


if __name__ == "__main__":
    unittest.main()
