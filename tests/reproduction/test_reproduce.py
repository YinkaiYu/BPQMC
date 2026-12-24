"""Reproduction CLI tests for BPQMC."""
from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]


class ReproductionTests(unittest.TestCase):
    def test_plan_mode(self):
        res = subprocess.run(
            [sys.executable, "reproduce.py", "--plan"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertIn("BPQMC benchmark suite:", res.stdout)
        self.assertIn("1d_chain_u1", res.stdout)

    def test_check_and_plot_modes_on_archived_data(self):
        archived = ROOT / "benchmarks/data/archived_results.json"
        self.assertTrue(archived.is_file(), f"Missing committed benchmark archive: {archived}")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            subprocess.run(
                [sys.executable, "reproduce.py", "--mode", "check", "--output", str(out)],
                cwd=ROOT,
                check=True,
                capture_output=True,
                text=True,
            )
            self.assertTrue((out / "benchmark_summary.json").is_file())
            self.assertTrue((out / "benchmark_table.md").is_file())

            out_plot = Path(tmp) / "plot"
            subprocess.run(
                [sys.executable, "reproduce.py", "--mode", "plot", "--output", str(out_plot)],
                cwd=ROOT,
                check=True,
                capture_output=True,
                text=True,
            )
            self.assertTrue((out_plot / "figures/bpqmc_ed_benchmarks.pdf").is_file())


if __name__ == "__main__":
    unittest.main()
