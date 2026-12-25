"""Unit tests for legacy paramC_sets.txt -> bpqmc.nml conversion and RU1/RU2 swapping."""
from __future__ import annotations

from pathlib import Path
import tempfile
import unittest

from scripts.convert_legacy_input import convert_confin, parse_legacy_param_file, render_namelist


class LegacyConverterTests(unittest.TestCase):
    def test_kagome_main_branch_swaps_ru1_and_ru2(self):
        text = (
            "1.0 -0.3 5.0 216\n"
            "6 6 160 16.0\n"
            "6 6 160\n"
            "5 5 10 5.0\n"
            ".false. 0\n"
            ".false. 500 1.2 2.4\n"
            "2 0.1 -0.5 0.7\n"
            "3 0.05 0.2\n"
            "RT RU1 RU2 Nbos\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "paramC_sets.txt"
            p.write_text(text, encoding="utf-8")
            cfg = parse_legacy_param_file(p)
            self.assertEqual(cfg["lattice_type"], "kagome")
            self.assertAlmostEqual(cfg["U1"], 5.0)
            self.assertAlmostEqual(cfg["U2"], -0.3)
            self.assertEqual(cfg["shiftWarm"], [2.4, 1.2])
            self.assertEqual(cfg["iniBias"], [0.7, -0.5])
            self.assertEqual(cfg["iniHam"], 3)
            self.assertAlmostEqual(cfg["imbalance"], 0.2)
            nml = render_namelist(cfg)
            self.assertIn("schema = 'bpqmc_v1'", nml)
            self.assertIn("U1 = 5d0", nml)
            self.assertIn("U2 = -0.3d0", nml)

    def test_1d_chain_branch_format(self):
        text = (
            "-1.0 2.5 18\n"
            "6 1 10 1.0\n"
            "6 1 10\n"
            "5 2 1 0.3\n"
            ".false. 0\n"
            ".false. 500 1.0 2.0\n"
            "2 0.1 0.0 0.0\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "paramC_sets.txt"
            p.write_text(text, encoding="utf-8")
            cfg = parse_legacy_param_file(p)
            self.assertEqual(cfg["lattice_type"], "1d_chain")
            self.assertAlmostEqual(cfg["t_hop"], 1.0)
            self.assertAlmostEqual(cfg["U1"], 2.5)
            self.assertAlmostEqual(cfg["U2"], -1.0)
            self.assertEqual(cfg["Nbos"], 18)

    def test_hmc_branch_format(self):
        text = (
            "triangular\n"
            "1.0 -0.2 4.0 36\n"
            "6 6 80 8.0\n"
            "6 6 80\n"
            "5 5 10 5.0\n"
            ".false. 0\n"
            ".true. 20 1.0 2.0\n"
            ".true. 8 0.006 2 1.5\n"
            "2 0.1 0.0 0.0\n"
            "0 0.0 0.0\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "paramC_sets.txt"
            p.write_text(text, encoding="utf-8")
            cfg = parse_legacy_param_file(p)
            self.assertEqual(cfg["lattice_type"], "triangular")
            self.assertEqual(cfg["updater"], "hmc")
            self.assertEqual(cfg["hmc"]["Nfrog"], 8)
            self.assertAlmostEqual(cfg["hmc"]["hmc_dt"], 0.006)
            self.assertEqual(cfg["hmc"]["NfrogJitter"], 2)
            self.assertAlmostEqual(cfg["hmc"]["hmc_mass"], 1.5)
            self.assertAlmostEqual(cfg["U1"], 4.0)
            self.assertAlmostEqual(cfg["U2"], -0.2)

    def test_confin_swaps_nf1_and_nf2(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "confin_old.txt"
            dst = Path(tmp) / "confin_new.txt"
            src.write_text("999\n0.1\n0.2\n-0.3\n0.4\n", encoding="utf-8")
            convert_confin(src, dst)
            tokens = dst.read_text(encoding="utf-8").split()
            self.assertEqual(tokens, ["999", "0.2", "0.1", "0.4", "-0.3"])

    def test_scientific_notation_small_couplings_avoid_double_exponent(self):
        text = (
            "1.0 -0.00001 0.00005 432\n"
            "12 12 10240 1024.0\n"
            "12 12 10240\n"
            "4 100 1 5.0\n"
            ".false. 0\n"
            ".false. 500 1.0 1.0\n"
            "3 0.00005 0.0 0.0\n"
            "0 0.00001 0.0\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "paramC_sets.txt"
            p.write_text(text, encoding="utf-8")
            cfg = parse_legacy_param_file(p)
            nml = render_namelist(cfg)
            self.assertNotIn("e-05d0", nml)
            self.assertIn("U1 = 5d-05", nml)
            self.assertIn("U2 = -1d-05", nml)
            self.assertIn("iniAmpl = 5d-05", nml)
            self.assertIn("iniTwist = 1d-05", nml)


if __name__ == "__main__":
    unittest.main()
