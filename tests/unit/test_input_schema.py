"""Unit tests for BPQMC keyed namelist schema validation."""
from __future__ import annotations

import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "src/bpqmc/build/bpqmc.out"


def _run_solver(work: Path) -> subprocess.CompletedProcess:
    env = os.environ.copy()
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(k, "1")
    return subprocess.run(
        ["mpirun", "-np", "1", str(EXE)],
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
    )


@unittest.skipUnless(
    platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
    "requires built bpqmc.out and mpirun on Linux/WSL",
)
class InputSchemaTests(unittest.TestCase):
    def _prep_base(self, directory: Path) -> None:
        (directory / "confin.txt").write_text("0\n", encoding="utf-8")
        (directory / "seeds.txt").write_text("12345\n", encoding="utf-8")

    def test_rejects_legacy_param_file_without_namelist(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            self._prep_base(d)
            (d / "paramC_sets.txt").write_text("1.0 0.0 1.0 4\n", encoding="utf-8")
            res = _run_solver(d)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("convert_legacy_input.py", res.stdout + res.stderr)

    def test_rejects_wrong_schema_version(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            self._prep_base(d)
            (d / "bpqmc.nml").write_text(
                "&bpqmc_meta\n schema='legacy'\n/\n"
                "&model\n lattice_type='1d_chain'\n trial_type='rank2_product'\n updater='local'\n"
                " t_hop=1.0d0\n U1=1.0d0\n U2=0.0d0\n Nbos=2\n/\n"
                "&lattice\n Nlx=2\n Nly=1\n Ltrot=4\n Beta=0.4d0\n NlxTherm=2\n NlyTherm=1\n LtrotTherm=4\n/\n"
                "&sampling\n Nwrap=2\n Nbin=1\n Nsweep=1\n shiftLoc=1.0d0\n/\n",
                encoding="utf-8",
            )
            res = _run_solver(d)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("bpqmc_v1", res.stdout + res.stderr)

    def test_rejects_1d_chain_with_nly_gt_1(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            self._prep_base(d)
            (d / "bpqmc.nml").write_text(
                "&bpqmc_meta\n schema='bpqmc_v1'\n/\n"
                "&model\n lattice_type='1d_chain'\n trial_type='rank2_product'\n updater='local'\n"
                " t_hop=1.0d0\n U1=1.0d0\n U2=0.0d0\n Nbos=2\n/\n"
                "&lattice\n Nlx=2\n Nly=2\n Ltrot=4\n Beta=0.4d0\n NlxTherm=2\n NlyTherm=2\n LtrotTherm=4\n/\n"
                "&sampling\n Nwrap=2\n Nbin=1\n Nsweep=1\n shiftLoc=1.0d0\n/\n",
                encoding="utf-8",
            )
            res = _run_solver(d)
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("Nly = 1", res.stdout + res.stderr)


if __name__ == "__main__":
    unittest.main()
