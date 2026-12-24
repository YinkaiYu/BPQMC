"""Unit tests for blocking statistics and benchmark table generation."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

import numpy as np

from benchmarks.analysis import blocking_stats, compare_to_ed, save_tables


class AnalysisTests(unittest.TestCase):
    def test_blocking_stats_mean_and_sem(self):
        samples = np.array([1.0, 3.0, 2.0, 4.0])
        mean, sem = blocking_stats(samples, block_size=2)
        self.assertAlmostEqual(mean, 2.5)
        self.assertAlmostEqual(sem, 0.5)

    def test_compare_to_ed_tolerance(self):
        qmc = {"energy": {"mean": -2.01, "sem": 0.01, "n_bins": 20}}
        ed = {"energy": -2.0}
        rows = compare_to_ed(qmc, ed, z_limit=4.0, abs_floor=0.005)
        self.assertTrue(rows[0]["ok"])

    def test_save_tables_creates_json_and_markdown(self):
        cases = [
            {
                "id": "c1",
                "lattice_type": "1d_chain",
                "trial_type": "rank2_product",
                "updater": "local",
                "qmc": {"energy": {"mean": -3.0, "sem": 0.01}},
                "ed": {"observables": {"energy": -3.005}},
                "all_ok": True,
            }
        ]
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            save_tables(cases, out)
            self.assertTrue((out / "benchmark_summary.json").is_file())
            md = (out / "benchmark_table.md").read_text(encoding="utf-8")
            self.assertIn("c1", md)
            self.assertIn("PASS", md)


if __name__ == "__main__":
    unittest.main()
