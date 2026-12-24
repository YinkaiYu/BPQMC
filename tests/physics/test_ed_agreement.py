"""Live BPQMC vs QuSpin Exact Diagonalization tests across lattices and trial states."""
from __future__ import annotations

import os
from pathlib import Path
import platform
import shutil
import sys
import tempfile
import unittest

from benchmarks.smoke import run_case

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "src/bpqmc/build/bpqmc.out"


@unittest.skipUnless(
    platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
    "requires built bpqmc.out and mpirun on Linux/WSL",
)
class EDAgreementTests(unittest.TestCase):
    def _assert_case(self, case: dict) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            res = run_case(case, Path(tmp) / case["id"], sys.executable, np_ranks=1)
            for row in res["checks"]:
                with self.subTest(case=case["id"], observable=row["observable"]):
                    self.assertTrue(
                        row["ok"],
                        f"{case['id']} {row['observable']}: bpqmc={row['bpqmc_mean']:.6f}±{row['bpqmc_sem']:.6f}, ed={row['ed']:.6f}",
                    )

    def test_1d_chain_matches_ed(self):
        self._assert_case(
            {
                "id": "ed_1d_chain",
                "lattice_type": "1d_chain",
                "trial_type": "rank2_product",
                "updater": "local",
                "t_hop": 1.0,
                "U1": 1.0,
                "U2": 0.0,
                "Nbos": 4,
                "imbalance": 0.0,
                "Nlx": 4,
                "Nly": 1,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 1.5,
                "seed_base": 14001,
            }
        )

    def test_triangular_u1_u2_matches_ed(self):
        self._assert_case(
            {
                "id": "ed_triangular_u1_u2",
                "lattice_type": "triangular",
                "trial_type": "rank2_product",
                "updater": "local",
                "t_hop": 1.0,
                "U1": 1.5,
                "U2": -0.2,
                "Nbos": 3,
                "imbalance": 0.0,
                "Nlx": 2,
                "Nly": 2,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 1.5,
                "seed_base": 24001,
            }
        )

    def test_kagome_u1_u2_imbalance_matches_ed(self):
        self._assert_case(
            {
                "id": "ed_kagome_u1_u2",
                "lattice_type": "kagome",
                "trial_type": "rank2_product",
                "updater": "local",
                "t_hop": 1.0,
                "U1": 1.5,
                "U2": -0.1,
                "Nbos": 2,
                "imbalance": 0.3,
                "Nlx": 2,
                "Nly": 1,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 1.5,
                "seed_base": 34001,
            }
        )

    def test_rank1_u2_matches_ed(self):
        self._assert_case(
            {
                "id": "ed_rank1_u2",
                "lattice_type": "triangular",
                "trial_type": "rank1",
                "updater": "local",
                "t_hop": 1.0,
                "U1": 0.0,
                "U2": -0.25,
                "Nbos": 4,
                "imbalance": 0.0,
                "Nlx": 2,
                "Nly": 2,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 1.5,
                "seed_base": 44001,
            }
        )


if __name__ == "__main__":
    unittest.main()
