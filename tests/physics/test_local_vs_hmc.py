"""Statistical consistency check between local Metropolis and HMC updaters."""
from __future__ import annotations

import math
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
class LocalVsHmcTests(unittest.TestCase):
    def test_local_and_hmc_agree_on_triangular_lattice(self):
        base = {
            "lattice_type": "triangular",
            "trial_type": "rank2_product",
            "t_hop": 1.0,
            "U1": 1.5,
            "U2": 0.0,
            "Nbos": 3,
            "imbalance": 0.0,
            "Nlx": 3,
            "Nly": 2,
            "Ltrot": 80,
            "Beta": 8.0,
            "Nwrap": 5,
            "Nwarm": 30,
            "Nbin": 40,
            "Nsweep": 25,
            "discard_bins": 8,
            "shiftLoc": 1.5,
        }
        local_case = {**base, "id": "cmp_local", "updater": "local", "seed_base": 55001}
        hmc_case = {
            **base,
            "id": "cmp_hmc",
            "updater": "hmc",
            "Nsweep": 15,
            "hmc": {
                "Nfrog": 8,
                "NfrogJitter": 1,
                "hmc_hybrid_local_sweeps": 1,
                "hmc_dt": 0.07,
                "hmc_mass": 1.0,
                "hmc_mass_spatial_uniform": 2.0,
            },
            "seed_base": 65001,
        }
        with tempfile.TemporaryDirectory() as tmp:
            res_loc = run_case(local_case, Path(tmp) / "loc", sys.executable, np_ranks=1)
            res_hmc = run_case(hmc_case, Path(tmp) / "hmc", sys.executable, np_ranks=1)

        for obs in ("energy", "kinetic", "doubleOcc", "squareOcc", "SF_Gamma"):
            m1, s1 = res_loc["qmc"][obs]["mean"], res_loc["qmc"][obs]["sem"]
            m2, s2 = res_hmc["qmc"][obs]["mean"], res_hmc["qmc"][obs]["sem"]
            comb_err = math.sqrt(s1 * s1 + s2 * s2)
            tol = max(0.06, 4.0 * comb_err)
            with self.subTest(observable=obs):
                self.assertLessEqual(
                    abs(m1 - m2),
                    tol,
                    f"{obs}: local={m1:.6f}±{s1:.6f}, hmc={m2:.6f}±{s2:.6f}",
                )


if __name__ == "__main__":
    unittest.main()
